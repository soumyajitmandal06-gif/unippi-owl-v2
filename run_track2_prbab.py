#!/usr/bin/env python3
"""
Phase 2 — Track 2: Zero-Shot Protein-RNA Binding Affinity Benchmark (PRBABv2)
Evaluates frozen UniPPI-OWL v1.0 (unippi_cli.py) 9-channel Protein-RNA physics
with bootstrap 95% CIs, single-channel correlations, SSI audit, and outlier forensics.
"""
import argparse
import csv
import glob
import io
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

ROOT_DIR = Path(__file__).resolve().parents[2]
CLI_PATH = ROOT_DIR / "unippi_cli.py"
WORK_DIR = Path(__file__).resolve().parent
RAW_DIR = WORK_DIR / "raw_structures"
PREP_DIR = WORK_DIR / "prepared_pdbs"
CACHE_DIR = WORK_DIR / "cache"
DATASET_CSV = WORK_DIR / "prbabv2_curated.csv"
SCORES_CACHE = CACHE_DIR / "unippi_v10_rna_scores.json"
OUT_CSV = WORK_DIR / "track2_prbab_results.csv"
OUT_SUMMARY = WORK_DIR / "track2_prbab_summary.json"

R_GAS_KCAL = 1.98720425864083e-3
CHAIN_GAP = 100
N_BOOT = 10000
BOOT_SEED = 42

# Known public endpoints for PRBABv2 / Protein-RNA Binding Affinity Benchmark tables
PRBAB_SOURCES = [
    "https://raw.githubusercontent.com/GromihaLab/PRA-Pred/main/PRBABv2.csv",
    "https://raw.githubusercontent.com/GromihaLab/PRA-Pred/master/PRBABv2.csv",
    "https://raw.githubusercontent.com/GromihaLab/PRBABv2/main/PRBABv2.csv",
    "https://raw.githubusercontent.com/denglab/PredPRBA/master/dataset/dataset.csv",
    "https://web.iitm.ac.in/bioinfo2/prbabv2/dataset.csv",
    "https://web.iitm.ac.in/bioinfo2/prbabv2/PRBABv2.csv",
    "https://web.iitm.ac.in/bioinfo2/prbabv2/browse.php",
]

STANDARD_AA = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
    "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL",
    "SEP","TPO","PTR","MSE","CSO","HIP","HID","HIE","MLY","M3L","ALY","HYP",
}
RNA_RES = {
    "A","C","G","U","ADE","CYT","GUA","URA",
    "I","INO","PSU","H2U","5MU","4SU","OMU","6MA","1MA","A2M","M6A","MIA","T6A",
    "5MC","OMC","4AC","3MC","OMG","7MG","G7M","2MG","M2G","1MG","YYG",
    "DA","DC","DG","DT","DI","5CM","BRU",
}

for d in [RAW_DIR, PREP_DIR, CACHE_DIR]:
    d.mkdir(parents=True, exist_ok=True)


def fetch_url_text(url: str, timeout: int = 25):
    req = urllib.request.Request(url, headers={"User-Agent": "UniPPI-OWL-Benchmark/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def try_parse_prbab_table(text: str):
    """Flexible parser for PRBABv2 CSV/TSV or HTML table."""
    entries = []
    # Case 1: HTML table (e.g., browse.php)
    if "<table" in text.lower() and "<tr" in text.lower():
        tr_blocks = re.findall(r"<tr[^>]*>(.*?)</tr>", text, flags=re.I | re.S)
        rows = []
        for tr in tr_blocks:
            cells = [re.sub(r"<[^>]+>", "", c).strip() for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", tr, flags=re.I | re.S)]
            if cells:
                rows.append(cells)
        if len(rows) > 10:
            header = [h.lower() for h in rows[0]]
            dict_rows = [dict(zip(header, r)) for r in rows[1:] if len(r) == len(header)]
        else:
            dict_rows = []
    else:
        # Case 2: Delimited CSV / TSV
        sample = text[:2000]
        delim = "\t" if sample.count("\t") > sample.count(",") else (";" if sample.count(";") > sample.count(",") else ",")
        reader = csv.DictReader(io.StringIO(text), delimiter=delim)
        dict_rows = [{(k or "").strip().lower(): (v or "").strip() for k, v in r.items()} for r in reader]

    for row in dict_rows:
        # Locate PDB ID
        pdb_id = ""
        for k, v in row.items():
            if "pdb" in k and re.match(r"^[0-9][A-Za-z0-9]{3}$", v.strip()):
                pdb_id = v.strip().upper()
                break
        if not pdb_id:
            for v in row.values():
                if re.match(r"^[0-9][A-Za-z0-9]{3}$", v.strip()):
                    pdb_id = v.strip().upper()
                    break
        if not pdb_id:
            continue

        # Locate dG (kcal/mol) or Kd (M / nM)
        dg_val = None
        for k, v in row.items():
            if any(tok in k for tok in ("dg", "delta", "affinity", "free energy", "binding")):
                if "kd" in k or "ki" in k:
                    continue
                m = re.search(r"(-?\d+(?:\.\d+)?)", v)
                if m:
                    cand = float(m.group(1))
                    if -25.0 <= cand <= -1.0:
                        dg_val = cand
                        break
        if dg_val is None:
            for k, v in row.items():
                if "kd" in k:
                    if v.startswith(">") or v.startswith("<"):
                        continue
                    try:
                        kd = float(v)
                        if 1e-16 < kd < 1.0:
                            dg_val = R_GAS_KCAL * 298.15 * math.log(kd)
                            break
                    except ValueError:
                        pass
        if dg_val is None:
            continue

        # Optional partner chain columns & RNA class
        p_chains = ""
        r_chains = ""
        rna_cls = "Other"
        for k, v in row.items():
            if "protein" in k and "chain" in k:
                p_chains = re.sub(r"[^A-Za-z0-9]", "", v)
            elif ("rna" in k or "nucleic" in k) and "chain" in k:
                r_chains = re.sub(r"[^A-Za-z0-9]", "", v)
            elif "class" in k or "type" in k or "category" in k:
                if v and len(v) < 40:
                    rna_cls = v

        entries.append({
            "pdb_id": pdb_id,
            "prot_chains": p_chains,
            "rna_chains": r_chains,
            "dG_exp_kcal": round(dg_val, 3),
            "rna_class": rna_cls,
        })

    # Deduplicate by (pdb_id, prot_chains, rna_chains) taking median dG
    grouped = {}
    for e in entries:
        key = (e["pdb_id"], e["prot_chains"], e["rna_chains"])
        grouped.setdefault(key, []).append(e)
    out = []
    for (pid, pc, rc), grp in sorted(grouped.items()):
        out.append({
            "complex_key": f"{pid}_{pc or 'AUTO'}_{rc or 'AUTO'}",
            "pdb_id": pid,
            "prot_chains": pc,
            "rna_chains": rc,
            "dG_exp_kcal": float(np.median([x["dG_exp_kcal"] for x in grp])),
            "rna_class": grp[0]["rna_class"],
        })
    return out


def ensure_dataset(user_csv: str = None):
    if user_csv:
        p = Path(user_csv)
        assert p.exists(), f"Provided CSV not found: {p}"
        entries = try_parse_prbab_table(p.read_text(encoding="utf-8", errors="replace"))
        assert len(entries) >= 10, f"Parsed only {len(entries)} valid Protein-RNA entries from {p}."
        print(f"[DATA] Loaded {len(entries)} Protein-RNA complexes from {p}")
        return entries

    if DATASET_CSV.exists() and DATASET_CSV.stat().st_size > 500:
        entries = list(csv.DictReader(open(DATASET_CSV, encoding="utf-8")))
        for e in entries:
            e["dG_exp_kcal"] = float(e["dG_exp_kcal"])
        print(f"[CACHE] Using {len(entries)} curated Protein-RNA complexes from {DATASET_CSV.name}")
        return entries

    for url in PRBAB_SOURCES:
        try:
            print(f"[DL] Probing {url} ...")
            txt = fetch_url_text(url, timeout=20)
            entries = try_parse_prbab_table(txt)
            if len(entries) >= 30:
                with open(DATASET_CSV, "w", newline="", encoding="utf-8") as f:
                    w = csv.DictWriter(f, fieldnames=list(entries[0].keys()))
                    w.writeheader()
                    w.writerows(entries)
                print(f"[OK] Downloaded & curated {len(entries)} Protein-RNA complexes from {url}")
                return entries
            else:
                print(f"  [SKIP] Parsed {len(entries)} rows from {url}")
        except Exception as e:
            print(f"  [MISS] {url}: {e}")

    raise RuntimeError(
        "Could not auto-fetch PRBABv2 from public mirrors.\n"
        "Download the PRBABv2 CSV table (PDB ID, Protein chains, RNA chains, dG kcal/mol) "
        "from https://web.iitm.ac.in/bioinfo2/prbabv2/ or PDBbind-CN and run:\n"
        "  python3 benchmarks/track2_rna/run_track2_prbab.py --csv <path_to_prbabv2.csv>"
    )


def fetch_structure(pdb_id: str):
    pdb_f = RAW_DIR / f"{pdb_id}.pdb"
    if pdb_f.exists() and pdb_f.stat().st_size > 500:
        return pdb_id, True
    try:
        req = urllib.request.Request(
            f"https://files.rcsb.org/download/{pdb_id}.pdb",
            headers={"User-Agent": "UniPPI-OWL-Benchmark/1.0"},
        )
        with urllib.request.urlopen(req, timeout=30) as resp:
            data = resp.read()
        if len(data) > 500:
            pdb_f.write_bytes(data)
            return pdb_id, True
    except Exception:
        pass
    return pdb_id, False


def prepare_protein_rna_pdb(entry: dict):
    """
    Merges Protein chains -> Chain A and RNA chains -> Chain B (with CHAIN_GAP=100).
    Preserves ATOM lines plus modified protein/RNA HETATM residues (PSU, 5MC, MSE, etc.).
    If chain IDs are unspecified in the CSV, automatically detects all Protein chains
    and all RNA chains present in MODEL 1 of the PDB.
    """
    src = RAW_DIR / f"{entry['pdb_id']}.pdb"
    if not src.exists():
        return None, "missing_pdb"
    dst = PREP_DIR / f"{entry['complex_key']}.pdb"

    expdta = "EXPDTA    X-RAY DIFFRACTION"
    chains_prot = {}
    chains_rna = {}
    in_m1 = True

    with open(src, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("EXPDTA"):
                expdta = line.rstrip("\n")
            elif line.startswith("MODEL "):
                in_m1 = line[10:14].strip() in ("", "1")
            elif line.startswith("ENDMDL"):
                if in_m1:
                    break
            elif not in_m1:
                continue
            elif line.startswith("ATOM  ") or line.startswith("HETATM"):
                if line[16:17] not in (" ", "A", "1"):
                    continue
                rname = line[17:20].strip().upper()
                ch = line[21:22]
                try:
                    rseq = int(line[22:26].strip())
                except ValueError:
                    continue
                if rname in STANDARD_AA:
                    chains_prot.setdefault(ch, []).append((rseq, line))
                elif rname in RNA_RES:
                    chains_rna.setdefault(ch, []).append((rseq, line))

    p_sel = [c for c in entry["prot_chains"] if c in chains_prot] if entry["prot_chains"] else sorted(chains_prot.keys())
    r_sel = [c for c in entry["rna_chains"] if c in chains_rna] if entry["rna_chains"] else sorted(chains_rna.keys())
    if not p_sel or not r_sel:
        return None, "missing_protein_or_rna_chain"

    out_lines = [
        f"HEADER    PRBAB_TRACK2 {entry['complex_key']} (PROT:{''.join(p_sel)} vs RNA:{''.join(r_sel)})",
        expdta,
    ]
    serial = 1
    for target_ch, src_dict, ch_list in [("A", chains_prot, p_sel), ("B", chains_rna, r_sel)]:
        next_min = 1
        for idx, ch in enumerate(ch_list):
            recs = src_dict[ch]
            lo = min(r for r, _ in recs)
            hi = max(r for r, _ in recs)
            offset = 0 if (idx == 0 and lo >= 1) else (next_min - lo)
            new_hi = hi + offset
            if new_hi > 9999:
                return None, "resseq_overflow"
            for rseq, line in recs:
                nr = rseq + offset
                rec_kw = line[:6]
                out_lines.append(
                    f"{rec_kw}{serial:5d}{line[11:16]} {line[17:21]}{target_ch}{nr:4d}{line[26:].rstrip()}"
                )
                serial = (serial + 1) % 100000 or 1
            next_min = ((new_hi // 100) + 2) * 100
            if next_min - new_hi < CHAIN_GAP:
                next_min += 100
        out_lines.append("TER")
    out_lines.append("END")
    dst.write_text("\n".join(out_lines) + "\n", encoding="utf-8")
    return dst, "ok"


def score_worker(args):
    ckey, pdb_path = args
    with tempfile.TemporaryDirectory(prefix="unippi_t2_") as td:
        cmd = [sys.executable, str(CLI_PATH), "--input", pdb_path, "--out", td, "--ph", "7.2", "--salt", "150"]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            return ckey, None, proc.stderr.strip()[:200]
        csvs = sorted(glob.glob(os.path.join(td, "**", "*master*.csv"), recursive=True)) or sorted(
            glob.glob(os.path.join(td, "**", "*.csv"), recursive=True)
        )
        if not csvs:
            return ckey, None, "no_csv"
        rows = list(csv.DictReader(open(csvs[0], encoding="utf-8")))
        if not rows:
            return ckey, None, "empty_csv"
        best = next((r for r in rows if r.get("chain_pair") in ("A-B", "B-A")), rows[0])
        return ckey, best, "ok"


def eval_boot(y_true, y_pred):
    x, y = np.asarray(y_true, float), np.asarray(y_pred, float)
    n = len(x)
    r = float(np.corrcoef(x, y)[0, 1])
    def rnk(a):
        o = np.argsort(a, kind="mergesort")
        rk = np.empty(len(a), float)
        sa = a[o]
        i = 0
        while i < len(a):
            j = i
            while j + 1 < len(a) and sa[j + 1] == sa[i]:
                j += 1
            rk[o[i:j + 1]] = 0.5 * (i + j) + 1.0
            i = j + 1
        return rk
    rho = float(np.corrcoef(rnk(x), rnk(y))[0, 1])
    err = y - x
    rmse, mae, bias = float(np.sqrt(np.mean(err ** 2))), float(np.mean(np.abs(err))), float(np.mean(err))
    rng = np.random.default_rng(BOOT_SEED)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    xb, yb = x[idx], y[idx]
    xm, ym = xb - xb.mean(axis=1, keepdims=True), yb - yb.mean(axis=1, keepdims=True)
    den = np.sqrt((xm ** 2).sum(axis=1) * (ym ** 2).sum(axis=1))
    rb = np.where(den > 0, (xm * ym).sum(axis=1) / den, np.nan)
    rmb = np.sqrt(np.mean((yb - xb) ** 2, axis=1))
    return {
        "n": int(n), "r": round(r, 4),
        "r_ci95": [round(float(np.nanpercentile(rb, 2.5)), 4), round(float(np.nanpercentile(rb, 97.5)), 4)],
        "rho": round(rho, 4), "rmse": round(rmse, 3),
        "rmse_ci95": [round(float(np.nanpercentile(rmb, 2.5)), 3), round(float(np.nanpercentile(rmb, 97.5)), 3)],
        "mae": round(mae, 3), "bias": round(bias, 3),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--csv", default=None, help="Optional local PRBABv2 CSV file path")
    args = ap.parse_args()

    t0 = time.time()
    entries = ensure_dataset(args.csv)

    unique_pdbs = sorted({e["pdb_id"] for e in entries})
    missing = [p for p in unique_pdbs if not (RAW_DIR / f"{p}.pdb").exists()]
    if missing:
        print(f"[RCSB] Downloading {len(missing)} Protein-RNA PDB files...")
        with ThreadPoolExecutor(max_workers=8) as ex:
            futs = [ex.submit(fetch_structure, p) for p in missing]
            ok = sum(1 for fut in as_completed(futs) if fut.result()[1])
        print(f"[RCSB] Downloaded {ok}/{len(missing)} PDBs.")

    prep_ok, fails = [], {}
    for e in entries:
        p, st = prepare_protein_rna_pdb(e)
        if p:
            e["prep_pdb"] = str(p)
            prep_ok.append(e)
        else:
            fails[st] = fails.get(st, 0) + 1
    print(f"[PREP] Prepared {len(prep_ok)}/{len(entries)} Protein-RNA complexes (skipped: {fails})")

    scores = json.loads(SCORES_CACHE.read_text()) if SCORES_CACHE.exists() else {}
    todo = [(e["complex_key"], e["prep_pdb"]) for e in prep_ok if e["complex_key"] not in scores]
    if todo:
        n_w = max(1, min(os.cpu_count() or 2, 8))
        print(f"[RUN] Scoring {len(todo)} Protein-RNA complexes with frozen unippi_cli.py ({n_w} workers)...")
        errs = 0
        with ProcessPoolExecutor(max_workers=n_w) as ex:
            futs = [ex.submit(score_worker, t) for t in todo]
            for i, fut in enumerate(as_completed(futs), 1):
                ck, row, st = fut.result()
                if row:
                    scores[ck] = row
                else:
                    errs += 1
                    if errs <= 5:
                        print(f"  [WARN] {ck}: {st}")
                if i % 25 == 0 or i == len(todo):
                    SCORES_CACHE.write_text(json.dumps(scores))
                    print(f"  [RUN] Progress: {i}/{len(todo)} (errors: {errs}, elapsed: {time.time()-t0:.1f}s)")
        SCORES_CACHE.write_text(json.dumps(scores))

    merged = []
    for e in prep_ok:
        sc = scores.get(e["complex_key"])
        if not sc:
            continue
        dg_pred = float(sc["dG_uni_kcal"])
        merged.append({
            "complex_key": e["complex_key"],
            "pdb_id": e["pdb_id"],
            "rna_class": e["rna_class"],
            "modality": sc.get("modality", ""),
            "dG_exp_kcal": e["dG_exp_kcal"],
            "dG_rna_pred": dg_pred,
            "err": round(dg_pred - e["dG_exp_kcal"], 3),
            "UIS": float(sc.get("UIS", 0.0)),
            "wBSA_A2": float(sc.get("wBSA_A2", 0.0)),
            "SB": int(float(sc.get("salt_bridges", 0))),
            "HB": int(float(sc.get("h_bonds", 0))),
            "HB_base": int(float(sc.get("hb_base", 0))),
            "HB_2oh": int(float(sc.get("hb_2oh", 0))),
            "HB_bb": int(float(sc.get("hb_backbone", 0))),
            "HP": int(float(sc.get("hydrophobic_contacts", 0))),
            "PI": int(float(sc.get("pi_stacking", 0))),
            "CatPI": int(float(sc.get("cation_pi", 0))),
            "SSI": float(sc.get("rna_specificity_idx", 0.0)),
        })

    if not merged:
        raise RuntimeError("No Protein-RNA complexes were successfully scored.")

    with open(OUT_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(merged[0].keys()))
        w.writeheader()
        w.writerows(merged)

    y_exp = [r["dG_exp_kcal"] for r in merged]
    y_pred = [r["dG_rna_pred"] for r in merged]
    st = eval_boot(y_exp, y_pred)

    print(f"\n=== TRACK 2: ZERO-SHOT PROTEIN-RNA BENCHMARK (N = {st['n']}) ===")
    print(f"  UniPPI-v1.0 dG_RNA : r = {st['r']:+.3f} 95% CI [{st['r_ci95'][0]:+.3f}, {st['r_ci95'][1]:+.3f}] | rho = {st['rho']:+.3f}")
    print(f"                       RMSE = {st['rmse']:.2f} [{st['rmse_ci95'][0]:.2f}, {st['rmse_ci95'][1]:.2f}] | MAE = {st['mae']:.2f} | Bias = {st['bias']:+.2f} kcal/mol")
    print(f"  Recall at UIS>=0.5 : {100.0 * np.mean([r['UIS'] >= 0.5 for r in merged]):.1f}% | Mean SSI = {np.mean([r['SSI'] for r in merged]):.3f}")

    print("\n=== SINGLE-CHANNEL CORRELATIONS WITH dG_exp (Negative r = Stronger binding) ===")
    y_arr = np.asarray(y_exp, float)
    for col in ["wBSA_A2", "SB", "HB", "HB_base", "HB_2oh", "HB_bb", "PI", "CatPI", "HP", "SSI"]:
        v = np.asarray([r[col] for r in merged], float)
        rv = float(np.corrcoef(v, y_arr)[0, 1]) if np.std(v) > 0 else float("nan")
        print(f"  {col:<10}: r = {rv:+.3f}  (mean = {np.mean(v):.2f})")

    print("\n=== TOP 8 LARGEST |Err| PROTEIN-RNA OUTLIERS ===")
    worst = sorted(merged, key=lambda r: abs(r["err"]), reverse=True)[:8]
    print(f"  {'Complex':<16} {'dG_exp':>7} {'dG_pred':>8} {'Err':>7} {'wBSA':>7} {'SB/HB(B,2O,BB)/PI/CatP':<24} {'SSI':>5}")
    print("  " + "-" * 82)
    for r in worst:
        ch = f"{r['SB']}/{r['HB']}({r['HB_base']},{r['HB_2oh']},{r['HB_bb']})/{r['PI']}/{r['CatPI']}"
        print(f"  {r['complex_key']:<16} {r['dG_exp_kcal']:>7.2f} {r['dG_rna_pred']:>8.2f} {r['err']:>+7.2f} {r['wBSA_A2']:>7.1f} {ch:<24} {r['SSI']:>5.2f}")

    OUT_SUMMARY.write_text(json.dumps({"overall": st}, indent=2))
    print(f"\n[SAVED] {OUT_CSV} & {OUT_SUMMARY} ({time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
