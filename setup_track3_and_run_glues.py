#!/usr/bin/env python3
"""
Phase 2 — Track 3 Setup & Track 3B Execution:
  Part 1 (Track 3B): Runs unmodified frozen unippi_cli.py directly on 8 landmark
         Ternary Molecular Glue crystal structures + 1 binary negative control (4WNP).
  Part 2 (Track 3A): Discovers & verifies the official CASF-2016 CoreSet.dat (N=285,
         57 target clusters x 5 ligands) via GitHub API, printing exact schema & checks.
"""
import csv
import glob
import gzip
import json
import os
import re
import subprocess
import sys
import tempfile
import time
import urllib.parse
import urllib.request
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parents[2]
CLI_PATH = ROOT_DIR / "unippi_cli.py"
WORK_DIR = Path(__file__).resolve().parent
GLUE_DIR = WORK_DIR / "glue_cifs"
CAND_DIR = WORK_DIR / "raw_candidates"
GLUE_OUT_CSV = WORK_DIR / "track3b_ternary_glues_results.csv"
CASF_CURATED = WORK_DIR / "casf2016_curated.csv"

for d in [GLUE_DIR, CAND_DIR]:
    d.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "UniPPI-OWL-Benchmark/1.0", "Accept": "application/vnd.github+json"}
RT_LN10 = 1.98720425864083e-3 * 298.15 * 2.302585092994046  # 1.36426 kcal/mol per log10 unit

# Landmark clinical & biological ternary molecular glues + 1 binary negative control
GLUE_PANEL = [
    ("5ZC9", "RCG", "eIF4A1 + RNA + Rocaglamide A (+ ANP/Mg)", "TERNARY_GLUE"),
    ("1FAP", "RAP", "FKBP12 + Rapamycin + mTOR FRB", "TERNARY_GLUE"),
    ("5FQD", "LVY", "DDB1-CRBN + Lenalidomide + CK1alpha", "TERNARY_GLUE"),
    ("6H0F", "Y70", "DDB1-CRBN + Pomalidomide + IKZF1 ZF2", "TERNARY_GLUE"),
    ("6UD7", "E78", "DDB1-DCAF15 + Indisulam + RBM39", "TERNARY_GLUE"),
    ("2P1Q", "IAC", "TIR1 + Auxin (IAA) + IAA7 degron", "TERNARY_GLUE"),
    ("1TCO", "FK5", "FKBP12 + FK506 + Calcineurin", "TERNARY_GLUE"),
    ("6TD3", "V2Q", "DDB1 + CR8 + CDK12-Cyclin K", "TERNARY_GLUE"),
    ("4WNP", "3RJ", "ULK1 + 3RJ (Binary Kinase Control — NOT a glue)", "BINARY_CONTROL"),
]


def http_get_bytes(url: str, timeout: int = 30) -> bytes:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


def fetch_glue_cif(pdb_id: str) -> Path:
    out_cif = GLUE_DIR / f"{pdb_id}.cif"
    if out_cif.exists() and out_cif.stat().st_size > 1000:
        return out_cif
    for url in [
        f"https://files.rcsb.org/download/{pdb_id}-assembly1.cif.gz",
        f"https://files.rcsb.org/download/{pdb_id}.cif.gz",
    ]:
        try:
            raw_gz = http_get_bytes(url, timeout=30)
            out_cif.write_bytes(gzip.decompress(raw_gz))
            return out_cif
        except Exception:
            continue
    raise RuntimeError(f"Failed to download {pdb_id} from RCSB.")


def run_track3b_glues():
    print("========================================================================================")
    print("PART 1 (TRACK 3B): CURATED TERNARY MOLECULAR GLUE & METAL-BRIDGE AUDIT (UNMODIFIED CLI)")
    print("========================================================================================")
    results_out = []
    print(f"  {'PDB':<5} {'Expected':<14} {'Glue Detected?':<16} {'Chain Pair':<20} {'UIS':>6} {'dG':>7} {'Bur%':>6} {'Bal':>5} {'MetalBr':>7} {'System'}")
    print("  " + "-" * 116)

    for pdb_id, lig_hint, desc, exp_cls in GLUE_PANEL:
        try:
            cif_p = fetch_glue_cif(pdb_id)
        except Exception as e:
            print(f"  {pdb_id:<5} [DL ERROR] {e}")
            continue

        with tempfile.TemporaryDirectory(prefix="unippi_t3b_") as td:
            cmd = [
                sys.executable, str(CLI_PATH),
                "--input", str(cif_p),
                "--output", td,
                "--ph", "7.2",
                "--ionic-strength", "150",
            ]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode != 0:
                print(f"  {pdb_id:<5} [CLI ERR] {proc.stderr.strip()[:120]}")
                continue
            csvs = sorted(glob.glob(os.path.join(td, "**", "*master*.csv"), recursive=True)) or sorted(
                glob.glob(os.path.join(td, "**", "*.csv"), recursive=True)
            )
            rows = list(csv.DictReader(open(csvs[0], encoding="utf-8"))) if csvs else []

        glues = [r for r in rows if r.get("modality") == "TERNARY-GLUE"]
        metals = [r for r in rows if r.get("modality") == "METAL-BRIDGE"]
        # Prefer glue row matching lig_hint if multiple exist, else highest-UIS glue, else highest-UIS ligand row
        chosen = next((r for r in glues if lig_hint in r.get("chain_pair", "")), None)
        if not chosen and glues:
            chosen = max(glues, key=lambda r: float(r.get("UIS", 0.0)))
        if not chosen:
            lig_rows = [r for r in rows if "LIGAND" in r.get("modality", "")]
            chosen = next((r for r in lig_rows if lig_hint in r.get("chain_pair", "")), None) or (
                max(lig_rows, key=lambda r: float(r.get("UIS", 0.0))) if lig_rows else (rows[0] if rows else None)
            )

        detected_glue = len(glues) > 0
        verdict = (
            "PASS (GLUE)" if (exp_cls == "TERNARY_GLUE" and detected_glue)
            else ("PASS (NO GLUE)" if (exp_cls == "BINARY_CONTROL" and not detected_glue)
                  else ("MISS (BINARY)" if exp_cls == "TERNARY_GLUE" else "FALSE POSITIVE"))
        )
        cp = chosen.get("chain_pair", "—") if chosen else "—"
        uis = float(chosen.get("UIS", 0.0)) if chosen else 0.0
        dg = float(chosen.get("dG_uni_kcal", 0.0)) if chosen else 0.0
        bur = float(chosen.get("lig_burial_pct", 0.0)) if chosen else 0.0
        bal = float(chosen.get("cooperativity_balance", 0.0) or 0.0) if chosen else 0.0
        print(
            f"  {pdb_id:<5} {exp_cls:<14} {verdict:<16} {cp[:20]:<20} "
            f"{uis:>6.3f} {dg:>7.2f} {bur:>5.1f}% {bal:>5.2f} {len(metals):>7d} {desc}"
        )
        results_out.append({
            "pdb_id": pdb_id, "lig_hint": lig_hint, "expected": exp_cls, "verdict": verdict,
            "n_glues_detected": len(glues), "n_metal_bridges": len(metals),
            "selected_pair": cp, "modality": chosen.get("modality", "") if chosen else "",
            "UIS": uis, "dG_uni_kcal": dg, "lig_burial_pct": bur, "cooperativity_balance": bal,
            "system": desc,
        })

    if results_out:
        with open(GLUE_OUT_CSV, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(results_out[0].keys()))
            w.writeheader()
            w.writerows(results_out)
        n_pos = sum(1 for r in results_out if r["expected"] == "TERNARY_GLUE")
        n_tp = sum(1 for r in results_out if r["verdict"] == "PASS (GLUE)")
        n_tn = sum(1 for r in results_out if r["verdict"] == "PASS (NO GLUE)")
        print(f"\n  [TRACK 3B SUMMARY] True Glues Detected: {n_tp}/{n_pos} | Negative Control Clean: {n_tn}/1 -> saved {GLUE_OUT_CSV.name}")


def parse_coreset_dat(text: str):
    """Parses official CASF-2016 CoreSet.dat format: #code res year logKa Ka/Ki target"""
    entries = []
    for line in text.splitlines():
        s = line.strip()
        if not s or s.startswith("#"):
            continue
        parts = s.split()
        if len(parts) < 4:
            continue
        code = parts[0].upper()
        if not re.match(r"^[0-9][A-Z0-9]{3}$", code):
            continue
        try:
            res = float(parts[1])
            yr = int(parts[2])
            log_ka = float(parts[3])
        except ValueError:
            continue
        if not (1.5 <= log_ka <= 14.0):
            continue
        raw_kd = parts[4] if len(parts) >= 5 else ""
        target_id = parts[5] if len(parts) >= 6 else ""
        entries.append({
            "pdb_id": code,
            "resolution_A": res,
            "year": yr,
            "logKa": round(log_ka, 3),
            "dG_exp_kcal": round(-RT_LN10 * log_ka, 3),
            "raw_affinity": raw_kd,
            "target_cluster": target_id,
        })
    return entries


def discover_casf2016():
    print("\n========================================================================================")
    print("PART 2 (TRACK 3A): DISCOVERING & VERIFYING OFFICIAL CASF-2016 CoreSet.dat (N = 285)")
    print("========================================================================================")
    if CASF_CURATED.exists() and CASF_CURATED.stat().st_size > 2000:
        rows = list(csv.DictReader(open(CASF_CURATED, encoding="utf-8")))
        print(f"  [CACHE] {CASF_CURATED.name} already ready ({len(rows)} complexes).")
        return

    # Search GitHub repositories for CASF-2016 CoreSet.dat
    cand_urls = []
    try:
        q = urllib.parse.quote("CASF-2016 CoreSet.dat")
        raw = http_get_bytes(f"https://api.github.com/search/repositories?q={q}&sort=stars&per_page=8", timeout=20)
        items = json.loads(raw.decode("utf-8")).get("items", [])
        for it in items:
            repo = it["full_name"]
            br = it.get("default_branch", "main")
            try:
                t_raw = http_get_bytes(f"https://api.github.com/repos/{repo}/git/trees/{br}?recursive=1", timeout=20)
                for node in json.loads(t_raw.decode("utf-8")).get("tree", []):
                    if node.get("type") == "blob" and node["path"].lower().endswith("coreset.dat"):
                        cand_urls.append(f"https://raw.githubusercontent.com/{repo}/{br}/{urllib.parse.quote(node['path'])}")
            except Exception:
                continue
    except Exception as e:
        print(f"  [WARN] GitHub search note: {e}")

    # Also test known public CASF-2016 repo paths if search returned none
    cand_urls.extend([
        "https://raw.githubusercontent.com/zhenglz/CASF-2016/master/power_scoring/CoreSet.dat",
        "https://raw.githubusercontent.com/Valdes-Tresanco-MS/CASF-2016/master/power_scoring/CoreSet.dat",
        "https://raw.githubusercontent.com/oddt/oddt/master/tests/data/casf2016/CoreSet.dat",
    ])

    seen = set()
    for url in cand_urls:
        if url in seen:
            continue
        seen.add(url)
        try:
            txt = http_get_bytes(url, timeout=20).decode("utf-8", errors="replace")
            entries = parse_coreset_dat(txt)
            if len(entries) >= 250:
                (CAND_DIR / "CoreSet.dat").write_text(txt, encoding="utf-8")
                with open(CASF_CURATED, "w", newline="", encoding="utf-8") as f:
                    w = csv.DictWriter(f, fieldnames=list(entries[0].keys()))
                    w.writeheader()
                    w.writerows(entries)
                n_clusters = len({e["target_cluster"] for e in entries if e["target_cluster"]})
                dgs = [e["dG_exp_kcal"] for e in entries]
                print(f"  [OK] Verified CASF-2016 CoreSet.dat from: {url}")
                print(f"       Complexes: {len(entries)} | Target clusters: {n_clusters} | dG_exp range: [{min(dgs):.2f}, {max(dgs):.2f}] kcal/mol")
                print("       First 5 curated rows:")
                for row in entries[:5]:
                    print(f"         {row}")
                return
        except Exception:
            continue

    print("  [FALLBACK NEEDED] Could not auto-fetch CoreSet.dat from GitHub mirrors.")
    print("  Next step can automatically build a verified N=285 high-res Protein-Ligand benchmark directly from data.rcsb.org/graphql.")


if __name__ == "__main__":
    t0 = time.time()
    run_track3b_glues()
    discover_casf2016()
    print(f"\n[DONE] Track 3B + Track 3A discovery finished in {time.time()-t0:.1f}s")
