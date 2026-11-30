#!/usr/bin/env python3
"""
Phase 2 — Track 1: Zero-Shot PPI Binding Affinity Benchmark (SKEMPI 2.0 Wild-Type)
Evaluates frozen UniPPI-OWL v1.0 (unippi_cli.py) with strict temporal leakage audit
(Pre-2011 vs Post-2011 Unseen) and 3-way ablation (dG_PRODIGY vs dG_phys vs dG_uni).
"""
import csv
import glob
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

# ---------------------------------------------------------------------------
# Configuration & Constants
# ---------------------------------------------------------------------------
ROOT_DIR = Path(__file__).resolve().parents[2]
CLI_PATH = ROOT_DIR / "unippi_cli.py"
WORK_DIR = Path(__file__).resolve().parent
RAW_PDB_DIR = WORK_DIR / "raw_pdbs"
PREP_PDB_DIR = WORK_DIR / "prepared_pdbs"
CACHE_DIR = WORK_DIR / "cache"
SKEMPI_CSV = WORK_DIR / "skempi_v2.csv"
DATES_JSON = CACHE_DIR / "rcsb_deposit_dates.json"
SCORES_CACHE = CACHE_DIR / "unippi_v10_scores.json"
OUT_CSV = WORK_DIR / "track1_skempi_wt_results.csv"
OUT_SUMMARY = WORK_DIR / "track1_skempi_wt_summary.json"

R_GAS_KCAL = 1.98720425864083e-3
CHAIN_GAP = 100          # Minimum residue-number gap between merged chains in a partner
N_BOOT = 10000           # Bootstrap resamples for 95% CIs
BOOT_SEED = 42
PRODIGY_CUTOFF_YEAR = 2011  # Kastritis 2011 / Vangone 2015 training structures deposited <= 2010

SKEMPI_URLS = [
    "https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv",
]

for d in [RAW_PDB_DIR, PREP_PDB_DIR, CACHE_DIR]:
    d.mkdir(parents=True, exist_ok=True)


# ---------------------------------------------------------------------------
# Step 1: Download & Curate SKEMPI 2.0 Wild-Type Complex Table
# ---------------------------------------------------------------------------
def download_file(url: str, dest: Path, timeout: int = 30) -> bool:
    req = urllib.request.Request(url, headers={"User-Agent": "UniPPI-OWL-Benchmark/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
    if not data or len(data) < 100:
        return False
    dest.write_bytes(data)
    return True


def ensure_skempi_csv() -> Path:
    if SKEMPI_CSV.exists() and SKEMPI_CSV.stat().st_size > 10000:
        print(f"[CACHE] Using existing {SKEMPI_CSV.name} ({SKEMPI_CSV.stat().st_size:,} bytes)")
        return SKEMPI_CSV
    for url in SKEMPI_URLS:
        try:
            print(f"[DL] Downloading SKEMPI 2.0 from {url} ...")
            if download_file(url, SKEMPI_CSV, timeout=45):
                print(f"[OK] Saved {SKEMPI_CSV.name} ({SKEMPI_CSV.stat().st_size:,} bytes)")
                return SKEMPI_CSV
        except Exception as e:
            print(f"[WARN] Failed {url}: {e}")
    raise RuntimeError(
        "Could not download skempi_v2.csv automatically. "
        "Download it manually from https://life.bsc.es/pid/skempi2/database/download/skempi_v2.csv "
        f"and place it at: {SKEMPI_CSV}"
    )


def parse_temp_k(val: str) -> float:
    if not val:
        return 298.15
    m = re.search(r"(\d+(?:\.\d+)?)", str(val))
    if not m:
        return 298.15
    t = float(m.group(1))
    return t if 260.0 <= t <= 350.0 else 298.15


def curate_skempi_wt(csv_path: Path):
    """
    Aggregates SKEMPI 2.0 rows into unique wild-type (PDB, Partner1, Partner2) entries.
    Excludes censored inequalities (<, >) and non-finite Kd values.
    Uses median dG_exp across replicate WT assays for outlier robustness.
    """
    grouped = {}
    n_rows = 0
    n_censored = 0
    n_missing = 0

    with open(csv_path, "r", encoding="utf-8", errors="replace") as f:
        reader = csv.DictReader(f, delimiter=";")
        for row in reader:
            n_rows += 1
            pdb_spec = (row.get("#Pdb") or row.get("Pdb") or "").strip()
            parts = pdb_spec.split("_")
            if len(parts) != 3:
                continue
            pdb_id, g1, g2 = parts[0].upper(), parts[1].strip(), parts[2].strip()
            if len(pdb_id) != 4 or not g1 or not g2:
                continue

            raw_aff = (row.get("Affinity_wt (M)") or "").strip()
            parsed_aff = (row.get("Affinity_wt_parsed") or "").strip()
            if raw_aff.startswith(">") or raw_aff.startswith("<"):
                n_censored += 1
                continue
            try:
                kd = float(parsed_aff) if parsed_aff else float(raw_aff)
            except ValueError:
                n_missing += 1
                continue
            if not math.isfinite(kd) or kd <= 0.0:
                n_missing += 1
                continue

            t_k = parse_temp_k(row.get("Temperature", ""))
            dg_exp = R_GAS_KCAL * t_k * math.log(kd)
            key = (pdb_id, g1, g2)
            if key not in grouped:
                grouped[key] = {
                    "complex_key": f"{pdb_id}_{g1}_{g2}",
                    "pdb_id": pdb_id,
                    "group1": g1,
                    "group2": g2,
                    "dgs": [],
                    "kds": [],
                    "temps": [],
                    "hold_out_type": (row.get("Hold_out_type") or "Other").strip() or "Other",
                    "protein_1": (row.get("Protein 1") or "").strip(),
                    "protein_2": (row.get("Protein 2") or "").strip(),
                }
            grouped[key]["dgs"].append(dg_exp)
            grouped[key]["kds"].append(kd)
            grouped[key]["temps"].append(t_k)

    entries = []
    for rec in grouped.values():
        dgs = np.array(rec["dgs"], dtype=float)
        entries.append({
            "complex_key": rec["complex_key"],
            "pdb_id": rec["pdb_id"],
            "group1": rec["group1"],
            "group2": rec["group2"],
            "n_assays": len(dgs),
            "dG_exp_kcal": float(np.median(dgs)),
            "dG_exp_iqr": float(np.percentile(dgs, 75) - np.percentile(dgs, 25)) if len(dgs) > 1 else 0.0,
            "Kd_exp_M": float(np.median(rec["kds"])),
            "temp_K": float(np.median(rec["temps"])),
            "hold_out_type": rec["hold_out_type"],
            "protein_1": rec["protein_1"],
            "protein_2": rec["protein_2"],
        })
    entries.sort(key=lambda x: x["complex_key"])
    print(
        f"[CURATE] Parsed {n_rows:,} SKEMPI rows -> {len(entries)} unique WT complexes "
        f"(excluded {n_censored} censored, {n_missing} missing/invalid Kd rows)."
    )
    return entries


# ---------------------------------------------------------------------------
# Step 2: Fetch RCSB PDB Files & Deposition Dates (Cached, Concurrent)
# ---------------------------------------------------------------------------
def fetch_one_pdb_and_date(pdb_id: str, existing_dates: dict):
    pdb_file = RAW_PDB_DIR / f"{pdb_id}.pdb"
    ok_pdb = pdb_file.exists() and pdb_file.stat().st_size > 500
    if not ok_pdb:
        try:
            ok_pdb = download_file(f"https://files.rcsb.org/download/{pdb_id}.pdb", pdb_file, timeout=30)
        except Exception:
            ok_pdb = False

    dep_date = existing_dates.get(pdb_id)
    if not dep_date:
        try:
            req = urllib.request.Request(
                f"https://data.rcsb.org/rest/v1/core/entry/{pdb_id}",
                headers={"User-Agent": "UniPPI-OWL-Benchmark/1.0"},
            )
            with urllib.request.urlopen(req, timeout=20) as resp:
                meta = json.loads(resp.read().decode("utf-8"))
            dep_date = meta.get("rcsb_accession_info", {}).get("deposit_date", "")[:10]
        except Exception:
            dep_date = ""
    return pdb_id, ok_pdb, dep_date


def fetch_rcsb_assets(entries):
    dates = json.loads(DATES_JSON.read_text()) if DATES_JSON.exists() else {}
    unique_pdbs = sorted({e["pdb_id"] for e in entries})
    missing_pdb = sum(1 for p in unique_pdbs if not (RAW_PDB_DIR / f"{p}.pdb").exists())
    missing_date = sum(1 for p in unique_pdbs if not dates.get(p))
    if missing_pdb or missing_date:
        print(f"[RCSB] Fetching {missing_pdb} PDB files and {missing_date} deposition dates (8 threads)...")
        ok_cnt = 0
        with ThreadPoolExecutor(max_workers=8) as ex:
            futs = [ex.submit(fetch_one_pdb_and_date, p, dates) for p in unique_pdbs]
            for i, fut in enumerate(as_completed(futs), 1):
                pid, ok, dd = fut.result()
                if ok:
                    ok_cnt += 1
                if dd:
                    dates[pid] = dd
                if i % 50 == 0 or i == len(unique_pdbs):
                    print(f"  [RCSB] Progress: {i}/{len(unique_pdbs)} (PDBs ready: {ok_cnt})")
        DATES_JSON.write_text(json.dumps(dates, indent=2))
    else:
        print(f"[CACHE] All {len(unique_pdbs)} RCSB PDBs & deposition dates already cached.")
    for e in entries:
        dd = dates.get(e["pdb_id"], "")
        e["deposit_date"] = dd
        e["deposit_year"] = int(dd[:4]) if dd and dd[:4].isdigit() else 0


# ---------------------------------------------------------------------------
# Step 3: Prepare Standardized Binary-Partner PDBs (Partner 1 -> A, Partner 2 -> B)
# ---------------------------------------------------------------------------
def prepare_binary_partner_pdb(entry: dict):
    """
    Extracts Partner 1 chains -> Chain A and Partner 2 chains -> Chain B.
    Offsets residue numbers across merged subunits by >= CHAIN_GAP so:
      (1) residue keys never collide,
      (2) free-partner SASA reflects the true multi-chain partner, and
      (3) isHelical() never bridges across two merged polypeptide chains.
    Keeps MODEL 1, primary altLoc (' ', 'A', '1'), protein ATOM records + EXPDTA header.
    """
    src_pdb = RAW_PDB_DIR / f"{entry['pdb_id']}.pdb"
    if not src_pdb.exists():
        return None, "missing_raw_pdb"
    dst_pdb = PREP_PDB_DIR / f"{entry['complex_key']}.pdb"

    g1_chains = list(entry["group1"])
    g2_chains = list(entry["group2"])
    wanted = set(g1_chains) | set(g2_chains)

    expdta = "EXPDTA    X-RAY DIFFRACTION"
    chain_lines = {c: [] for c in wanted}
    chain_res_range = {}
    in_model_1 = True

    with open(src_pdb, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("EXPDTA"):
                expdta = line.rstrip("\n")
            elif line.startswith("MODEL "):
                mnum = line[10:14].strip()
                in_model_1 = (mnum in ("", "1"))
            elif line.startswith("ENDMDL"):
                if in_model_1:
                    break
            elif in_model_1 and line.startswith("ATOM  "):
                ch = line[21:22]
                if ch not in wanted:
                    continue
                alt = line[16:17]
                if alt not in (" ", "A", "1"):
                    continue
                try:
                    rseq = int(line[22:26].strip())
                except ValueError:
                    continue
                chain_lines[ch].append((rseq, line))
                if ch not in chain_res_range:
                    chain_res_range[ch] = [rseq, rseq]
                else:
                    chain_res_range[ch][0] = min(chain_res_range[ch][0], rseq)
                    chain_res_range[ch][1] = max(chain_res_range[ch][1], rseq)

    # Verify both partners have atoms
    if not any(chain_lines[c] for c in g1_chains) or not any(chain_lines[c] for c in g2_chains):
        return None, "missing_partner_chain"

    out_lines = [
        f"HEADER    SKEMPI_WT {entry['complex_key']} ({entry['group1']} vs {entry['group2']})",
        expdta,
    ]
    serial = 1
    for target_ch, src_chains in [("A", g1_chains), ("B", g2_chains)]:
        next_min = 1
        for idx, ch in enumerate(src_chains):
            if not chain_lines[ch]:
                continue
            lo, hi = chain_res_range[ch]
            if idx == 0 and lo >= 1:
                offset = 0
            else:
                # Shift so minimum residue of this subunit starts at next_min
                offset = next_min - lo
            new_hi = hi + offset
            if new_hi > 9999:
                return None, "resseq_overflow_9999"
            for rseq, line in chain_lines[ch]:
                nr = rseq + offset
                # Clean altLoc to space, remap chain ID, rewrite serial & resSeq
                new_line = (
                    f"ATOM  {serial:5d}"
                    f"{line[11:16]} "
                    f"{line[17:21]}"
                    f"{target_ch}"
                    f"{nr:4d}"
                    f"{line[26:].rstrip()}"
                )
                out_lines.append(new_line)
                serial = (serial + 1) % 100000
                if serial == 0:
                    serial = 1
            # Advance next_min by at least CHAIN_GAP, aligned to a clean multiple of 100
            next_min = ((new_hi // 100) + 2) * 100
            if next_min - new_hi < CHAIN_GAP:
                next_min += 100
        out_lines.append("TER")
    out_lines.append("END")
    dst_pdb.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return dst_pdb, "ok"


# ---------------------------------------------------------------------------
# Step 4: Score Each Prepared Complex Using Frozen unippi_cli.py (Parallel)
# ---------------------------------------------------------------------------
def score_single_complex_worker(args):
    complex_key, pdb_path_str, temp_k = args
    with tempfile.TemporaryDirectory(prefix="unippi_t1_") as td:
        cmd = [
            sys.executable, str(CLI_PATH),
            "--input", pdb_path_str,
            "--output", td,
            "--temp", f"{temp_k:.2f}",
            "--ph", "7.2",
            "--ionic-strength", "150",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            # Retry without --temp if CLI flag name differs; surface stderr cleanly
            cmd_fallback = [sys.executable, str(CLI_PATH), "--input", pdb_path_str, "--output", td]
            proc = subprocess.run(cmd_fallback, capture_output=True, text=True)
            if proc.returncode != 0:
                return complex_key, None, f"cli_error: {proc.stderr.strip()[:200]}"
        csvs = sorted(glob.glob(os.path.join(td, "**", "*master*.csv"), recursive=True))
        if not csvs:
            csvs = sorted(glob.glob(os.path.join(td, "**", "*.csv"), recursive=True))
        if not csvs:
            return complex_key, None, "no_csv_output"
        with open(csvs[0], "r", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        if not rows:
            return complex_key, None, "empty_csv"
        # Pick the A-B row (or first row)
        best = next((r for r in rows if r.get("chain_pair") in ("A-B", "B-A")), rows[0])
        return complex_key, best, "ok"


# ---------------------------------------------------------------------------
# Step 5: Publication-Grade Statistical Analysis (Bootstrap CIs & Paired Diff)
# ---------------------------------------------------------------------------
def pearson_r(x, y):
    if len(x) < 3 or np.std(x) == 0 or np.std(y) == 0:
        return float("nan")
    return float(np.corrcoef(x, y)[0, 1])


def spearman_rho(x, y):
    if len(x) < 3:
        return float("nan")
    def rankdata(a):
        order = np.argsort(a, kind="mergesort")
        ranks = np.empty(len(a), dtype=float)
        sorted_a = a[order]
        i = 0
        while i < len(a):
            j = i
            while j + 1 < len(a) and sorted_a[j + 1] == sorted_a[i]:
                j += 1
            avg_rank = 0.5 * (i + j) + 1.0
            ranks[order[i:j + 1]] = avg_rank
            i = j + 1
        return ranks
    return pearson_r(rankdata(x), rankdata(y))


def eval_metrics(y_true, y_pred, n_boot=N_BOOT, seed=BOOT_SEED):
    x = np.asarray(y_true, dtype=float)
    y = np.asarray(y_pred, dtype=float)
    n = len(x)
    if n < 5:
        return {"n": n, "r": None, "rho": None, "rmse": None, "mae": None, "bias": None}
    r_val = pearson_r(x, y)
    rho_val = spearman_rho(x, y)
    err = y - x
    rmse = float(np.sqrt(np.mean(err ** 2)))
    mae = float(np.mean(np.abs(err)))
    bias = float(np.mean(err))

    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    xb = x[idx]
    yb = y[idx]
    xm = xb - xb.mean(axis=1, keepdims=True)
    ym = yb - yb.mean(axis=1, keepdims=True)
    denom = np.sqrt((xm ** 2).sum(axis=1) * (ym ** 2).sum(axis=1))
    rb = np.where(denom > 0, (xm * ym).sum(axis=1) / denom, np.nan)
    rmse_b = np.sqrt(np.mean((yb - xb) ** 2, axis=1))
    r_lo, r_hi = np.nanpercentile(rb, [2.5, 97.5])
    rm_lo, rm_hi = np.nanpercentile(rmse_b, [2.5, 97.5])

    return {
        "n": int(n),
        "r": round(r_val, 4),
        "r_ci95": [round(float(r_lo), 4), round(float(r_hi), 4)],
        "rho": round(rho_val, 4),
        "rmse": round(rmse, 3),
        "rmse_ci95": [round(float(rm_lo), 3), round(float(rm_hi), 3)],
        "mae": round(mae, 3),
        "bias": round(bias, 3),
    }


def paired_delta_r_bootstrap(y_true, pred_a, pred_b, n_boot=N_BOOT, seed=BOOT_SEED):
    """Tests whether Pearson r(pred_a, y_true) - r(pred_b, y_true) is significantly != 0."""
    y = np.asarray(y_true, dtype=float)
    a = np.asarray(pred_a, dtype=float)
    b = np.asarray(pred_b, dtype=float)
    n = len(y)
    if n < 5:
        return None
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    yb, ab, bb = y[idx], a[idx], b[idx]

    def batch_r(u, v):
        um = u - u.mean(axis=1, keepdims=True)
        vm = v - v.mean(axis=1, keepdims=True)
        d = np.sqrt((um ** 2).sum(axis=1) * (vm ** 2).sum(axis=1))
        return np.where(d > 0, (um * vm).sum(axis=1) / d, np.nan)

    diffs = batch_r(yb, ab) - batch_r(yb, bb)
    lo, hi = np.nanpercentile(diffs, [2.5, 97.5])
    # Two-sided bootstrap p-value
    p_two = float(2.0 * min(np.mean(diffs <= 0), np.mean(diffs >= 0)))
    return {
        "delta_r": round(pearson_r(y, a) - pearson_r(y, b), 4),
        "ci95": [round(float(lo), 4), round(float(hi), 4)],
        "p_boot_two_sided": round(min(1.0, p_two), 4),
    }


def print_block(title, subset):
    print(f"\n=== {title} (N = {len(subset)}) ===")
    if len(subset) < 5:
        print("  [Too few complexes for reliable statistics]")
        return {}
    y = [r["dG_exp_kcal"] for r in subset]
    p_uni = [r["dG_uni_kcal"] for r in subset]
    p_phys = [r["dG_phys_kcal"] for r in subset]
    p_prod = [r["dG_prodigy_kcal"] for r in subset]

    res = {}
    print(f"  {'Model':<16} {'Pearson r (95% CI)':<26} {'Spearman rho':<14} {'RMSE (95% CI)':<22} {'MAE':<8} {'Bias':<8}")
    print("  " + "-" * 96)
    for label, preds in [("dG_uni (Blend)", p_uni), ("dG_phys (Zero-Shot)", p_phys), ("dG_PRODIGY", p_prod)]:
        m = eval_metrics(y, preds)
        res[label] = m
        r_s = f"{m['r']:+.3f} [{m['r_ci95'][0]:+.3f}, {m['r_ci95'][1]:+.3f}]"
        rm_s = f"{m['rmse']:.2f} [{m['rmse_ci95'][0]:.2f}, {m['rmse_ci95'][1]:.2f}]"
        print(f"  {label:<16} {r_s:<26} {m['rho']:+.3f}         {rm_s:<22} {m['mae']:<8.2f} {m['bias']:>+7.2f}")

    cmp_uni_prod = paired_delta_r_bootstrap(y, p_uni, p_prod)
    cmp_phys_prod = paired_delta_r_bootstrap(y, p_phys, p_prod)
    res["paired_uni_minus_prodigy"] = cmp_uni_prod
    res["paired_phys_minus_prodigy"] = cmp_phys_prod
    print(
        f"  Paired Δr (dG_uni − dG_PRODIGY):  {cmp_uni_prod['delta_r']:+.4f} "
        f"95% CI [{cmp_uni_prod['ci95'][0]:+.4f}, {cmp_uni_prod['ci95'][1]:+.4f}] (p={cmp_uni_prod['p_boot_two_sided']:.4f})"
    )
    print(
        f"  Paired Δr (dG_phys − dG_PRODIGY): {cmp_phys_prod['delta_r']:+.4f} "
        f"95% CI [{cmp_phys_prod['ci95'][0]:+.4f}, {cmp_phys_prod['ci95'][1]:+.4f}] (p={cmp_phys_prod['p_boot_two_sided']:.4f})"
    )
    return res


def main():
    t0 = time.time()
    assert CLI_PATH.exists(), f"unippi_cli.py not found at {CLI_PATH}"
    print(f"[INIT] Frozen CLI: {CLI_PATH}")

    ensure_skempi_csv()
    entries = curate_skempi_wt(SKEMPI_CSV)
    fetch_rcsb_assets(entries)

    # Prepare binary partner PDBs
    prep_ok = []
    prep_fail = {}
    for e in entries:
        p, status = prepare_binary_partner_pdb(e)
        if p is not None:
            e["prep_pdb"] = str(p)
            prep_ok.append(e)
        else:
            prep_fail[status] = prep_fail.get(status, 0) + 1
    print(f"[PREP] Prepared {len(prep_ok)}/{len(entries)} binary-partner PDBs (skipped: {prep_fail})")

    # Load score cache & run missing complexes in parallel
    scores_cache = json.loads(SCORES_CACHE.read_text()) if SCORES_CACHE.exists() else {}
    todo = [(e["complex_key"], e["prep_pdb"], e["temp_K"]) for e in prep_ok if e["complex_key"] not in scores_cache]
    n_workers = max(1, min(os.cpu_count() or 2, 8))
    if todo:
        print(f"[RUN] Scoring {len(todo)} complexes with frozen unippi_cli.py ({n_workers} workers)...")
        cli_errors = 0
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            futs = [ex.submit(score_single_complex_worker, item) for item in todo]
            for i, fut in enumerate(as_completed(futs), 1):
                ckey, row, st = fut.result()
                if row is not None:
                    scores_cache[ckey] = row
                else:
                    cli_errors += 1
                    if cli_errors <= 5:
                        print(f"  [WARN] {ckey}: {st}")
                if i % 25 == 0 or i == len(todo):
                    SCORES_CACHE.write_text(json.dumps(scores_cache))
                    print(f"  [RUN] Progress: {i}/{len(todo)} scored (errors: {cli_errors}, elapsed: {time.time()-t0:.1f}s)")
        SCORES_CACHE.write_text(json.dumps(scores_cache))
    else:
        print(f"[CACHE] All {len(prep_ok)} complex scores already cached in {SCORES_CACHE.name}.")

    # Merge experimental + predicted records
    merged = []
    for e in prep_ok:
        sc = scores_cache.get(e["complex_key"])
        if not sc:
            continue
        try:
            dg_uni = float(sc["dG_uni_kcal"])
            dg_phys = float(sc["dG_phys_kcal"])
            dg_prod = float(sc["dG_prodigy_kcal"])
            uis = float(sc["UIS"])
            wbsa = float(sc.get("wBSA_A2", 0.0))
        except (KeyError, ValueError):
            continue
        rec = {
            **{k: e[k] for k in ["complex_key", "pdb_id", "group1", "group2", "deposit_date", "deposit_year", "hold_out_type", "n_assays", "temp_K", "dG_exp_kcal", "dG_exp_iqr", "Kd_exp_M"]},
            "split_temporal": "POST_2011_STRICT_ZEROSHOT" if e["deposit_year"] >= PRODIGY_CUTOFF_YEAR else "PRE_2011_PRODIGY_OVERLAP_RISK",
            "UIS": uis,
            "dG_uni_kcal": dg_uni,
            "dG_phys_kcal": dg_phys,
            "dG_prodigy_kcal": dg_prod,
            "err_uni": round(dg_uni - e["dG_exp_kcal"], 3),
            "err_phys": round(dg_phys - e["dG_exp_kcal"], 3),
            "err_prodigy": round(dg_prod - e["dG_exp_kcal"], 3),
            "wBSA_A2": wbsa,
            "SB": int(float(sc.get("salt_bridges", 0))),
            "HB": int(float(sc.get("h_bonds", 0))),
            "HP": int(float(sc.get("hydrophobic_contacts", 0))),
            "NIS": int(float(sc.get("nis_total", 0))),
            "pattern_id": sc.get("pattern_id", ""),
        }
        merged.append(rec)

    # Save full CSV
    if merged:
        with open(OUT_CSV, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(merged[0].keys()))
            w.writeheader()
            w.writerows(merged)
        print(f"\n[SAVED] Detailed results -> {OUT_CSV} ({len(merged)} complexes)")

    # Print stratified evaluation
    summary = {}
    summary["all_skempi_wt"] = print_block("ALL SKEMPI 2.0 WILD-TYPE COMPLEXES", merged)
    pre2011 = [r for r in merged if r["deposit_year"] > 0 and r["deposit_year"] < PRODIGY_CUTOFF_YEAR]
    post2011 = [r for r in merged if r["deposit_year"] >= PRODIGY_CUTOFF_YEAR]
    summary["pre_2011_overlap_risk"] = print_block("PRE-2011 SUBSET (Contains PRODIGY/Kastritis Overlap)", pre2011)
    summary["post_2011_strict_zeroshot"] = print_block("POST-2011 STRICT ZERO-SHOT SUBSET (100% Unseen by PRODIGY)", post2011)

    # Class breakdown
    ab_ag = [r for r in merged if "AB/AG" in r["hold_out_type"].upper()]
    pr_pi = [r for r in merged if "PR/PI" in r["hold_out_type"].upper()]
    other = [r for r in merged if r not in ab_ag and r not in pr_pi]
    summary["antibody_antigen"] = print_block("CLASS: ANTIBODY–ANTIGEN (AB/AG)", ab_ag)
    summary["protease_inhibitor"] = print_block("CLASS: PROTEASE–INHIBITOR (PR/PI)", pr_pi)
    summary["other_ppi"] = print_block("CLASS: OTHER PPIs", other)

    # Outlier Forensics: 10 worst errors for dG_uni
    print("\n=== OUTLIER FORENSICS: TOP 10 LARGEST |dG_uni - dG_exp| ERRORS ===")
    worst = sorted(merged, key=lambda r: abs(r["err_uni"]), reverse=True)[:10]
    print(f"  {'Complex':<16} {'Year':<5} {'Class':<8} {'dG_exp':>7} {'dG_uni':>7} {'dG_phys':>8} {'dG_PROD':>8} {'Err':>7} {'wBSA':>7} {'SB/HB/HP':<12}")
    print("  " + "-" * 96)
    for r in worst:
        cls_s = r["hold_out_type"][:7]
        ch_s = f"{r['SB']}/{r['HB']}/{r['HP']}"
        print(
            f"  {r['complex_key']:<16} {r['deposit_year']:<5} {cls_s:<8} "
            f"{r['dG_exp_kcal']:>7.2f} {r['dG_uni_kcal']:>7.2f} {r['dG_phys_kcal']:>8.2f} "
            f"{r['dG_prodigy_kcal']:>8.2f} {r['err_uni']:>+7.2f} {r['wBSA_A2']:>7.1f} {ch_s:<12}"
        )

    OUT_SUMMARY.write_text(json.dumps(summary, indent=2))
    print(f"\n[SAVED] Summary JSON -> {OUT_SUMMARY} (Total elapsed: {time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
