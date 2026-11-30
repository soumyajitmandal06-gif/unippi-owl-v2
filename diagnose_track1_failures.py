#!/usr/bin/env python3
"""
Read-only forensics on Track 1 SKEMPI 2.0 results (zero internal CLI symbol dependencies).
Verifies:
  1. Exact 0.38100 PRODIGY coefficient presence in unippi_cli.py
  2. Worst B-factor damped crystal structures (mean_w_intf < 0.90)
  3. Exact analytical effect of 0.38100 -> 0.13810 across ALL 345 complexes
     (All, Pre-2011, Post-2011 Strict Zero-Shot, AB/AG, PR/PI, Other)
"""
import csv
import json
import math
import os
import re
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WORK = Path(__file__).resolve().parent
CLI_FILE = ROOT / "unippi_cli.py"

VDW_RADII = {
    "H": 1.20, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80,
    "F": 1.47, "CL": 1.75, "BR": 1.85, "I": 1.98, "SE": 1.90,
}
WATER_PROBE = 1.40
MODIFIED_AA_MAP = {
    "SEP": "SER", "TPO": "THR", "PTR": "TYR", "MSE": "MET", "CSO": "CYS",
    "HIP": "HIS", "HID": "HIS", "HIE": "HIS", "MLY": "LYS", "M3L": "LYS",
    "ALY": "LYS", "HYP": "PRO",
}
STANDARD_AA = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}
MAX_ASA_TIEN2013 = {
    "ALA": 129, "ARG": 274, "ASN": 195, "ASP": 193, "CYS": 167,
    "GLU": 223, "GLN": 225, "GLY": 104, "HIS": 224, "ILE": 197,
    "LEU": 201, "LYS": 236, "MET": 224, "PHE": 240, "PRO": 159,
    "SER": 155, "THR": 172, "TRP": 285, "TYR": 263, "VAL": 174,
}
CHARGED_RES = {"ARG", "LYS", "ASP", "GLU", "SEP", "TPO", "PTR"}

# 64-point Golden-Spiral unit sphere (exact match to UniPPI-OWL v1.0)
UNIT_SPHERE_64 = []
_ga = math.pi * (1.0 + math.sqrt(5.0))
for _i in range(64):
    _idx = _i + 0.5
    _phi = math.acos(1.0 - 2.0 * _idx / 64.0)
    _theta = _ga * _idx
    _sp = math.sin(_phi)
    UNIT_SPHERE_64.append((math.cos(_theta) * _sp, math.sin(_theta) * _sp, math.cos(_phi)))


def compute_pct_nis_ch_for_pdb(args):
    """Self-contained exact %NIS_charged calculator matching UniPPI-OWL v1.0."""
    ckey, pdb_path_str = args
    residues = {}
    ordered_keys = []
    with open(pdb_path_str, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if not line.startswith("ATOM  "):
                continue
            rname = line[17:20].strip().upper()
            canon = MODIFIED_AA_MAP.get(rname, rname)
            if canon not in STANDARD_AA:
                continue
            aname = line[12:16].strip()
            if canon == "GLY" and aname == "CB":
                continue
            el = (line[76:78].strip().upper() if len(line) >= 78 else "")
            if not el:
                clean = re.sub(r"[^A-Za-z]", "", aname).upper()
                el = "C" if clean == "CA" else (clean[:1] or "C")
            if el == "H":
                continue
            ch = line[21:22].strip() or "A"
            rseq = int(line[22:26].strip())
            ins = line[26:27].strip()
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            key = (ch, rseq, ins)
            if key not in residues:
                residues[key] = {"chain": ch, "rname": rname, "canon": canon, "atoms": []}
                ordered_keys.append(key)
            residues[key]["atoms"].append((aname, el, x, y, z))

    # Residue centroids (CA or mean) for fast 16A culling
    res_a, res_b = [], []
    for key in ordered_keys:
        r = residues[key]
        ca = next(((x, y, z) for nm, _, x, y, z in r["atoms"] if nm == "CA"), None)
        if ca is None:
            n_a = len(r["atoms"])
            ca = (
                sum(a[2] for a in r["atoms"]) / n_a,
                sum(a[3] for a in r["atoms"]) / n_a,
                sum(a[4] for a in r["atoms"]) / n_a,
            )
        r["centroid"] = ca
        r["key"] = key
        if r["chain"] == "A":
            res_a.append(r)
        elif r["chain"] == "B":
            res_b.append(r)

    # Identify 5.5A heavy-atom interface residues using 14A voxel grid
    grid_b = {}
    for rb in res_b:
        cx, cy, cz = rb["centroid"]
        vk = (math.floor(cx / 14.0), math.floor(cy / 14.0), math.floor(cz / 14.0))
        grid_b.setdefault(vk, []).append(rb)

    intf_keys = set()
    for ra in res_a:
        ax, ay, az = ra["centroid"]
        vx, vy, vz = math.floor(ax / 14.0), math.floor(ay / 14.0), math.floor(az / 14.0)
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for rb in grid_b.get((vx + dx, vy + dy, vz + dz), ()):
                        bx, by, bz = rb["centroid"]
                        if (ax - bx) ** 2 + (ay - by) ** 2 + (az - bz) ** 2 > 256.0:
                            continue
                        hit = False
                        for _, _, x1, y1, z1 in ra["atoms"]:
                            for _, _, x2, y2, z2 in rb["atoms"]:
                                if (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2 <= 30.25:
                                    hit = True
                                    break
                            if hit:
                                break
                        if hit:
                            intf_keys.add(ra["key"])
                            intf_keys.add(rb["key"])

    # 64-point Shrake-Rupley SASA on bound complex (exact match to UniPPI-OWL)
    coords = []
    radii = []
    rkeys = []
    sasa_map = {k: 0.0 for k in ordered_keys}
    for k in ordered_keys:
        for _, el, x, y, z in residues[k]["atoms"]:
            coords.append((x, y, z))
            radii.append(VDW_RADII.get(el, 1.70) + WATER_PROBE)
            rkeys.append(k)

    cell = 8.0
    sgrid = {}
    voxels = []
    for i, (x, y, z) in enumerate(coords):
        vk = (math.floor(x / cell), math.floor(y / cell), math.floor(z / cell))
        voxels.append(vk)
        sgrid.setdefault(vk, []).append(i)

    factor = (4.0 * math.pi) / 64.0
    for i, (cx, cy, cz) in enumerate(coords):
        ri = radii[i]
        vx, vy, vz = voxels[i]
        nbrs = []
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for j in sgrid.get((vx + dx, vy + dy, vz + dz), ()):
                        if j == i:
                            continue
                        nx, ny, nz = coords[j]
                        rj = radii[j]
                        if (cx - nx) ** 2 + (cy - ny) ** 2 + (cz - nz) ** 2 < (ri + rj) ** 2:
                            nbrs.append((nx, ny, nz, rj * rj))
        if not nbrs:
            sasa_map[rkeys[i]] += 4.0 * math.pi * ri * ri
            continue
        exposed = 0
        for ux, uy, uz in UNIT_SPHERE_64:
            px, py, pz = cx + ri * ux, cy + ri * uy, cz + ri * uz
            buried = False
            for nx, ny, nz, rj2 in nbrs:
                if (px - nx) ** 2 + (py - ny) ** 2 + (pz - nz) ** 2 < rj2:
                    buried = True
                    break
            if not buried:
                exposed += 1
        if exposed:
            sasa_map[rkeys[i]] += factor * exposed * ri * ri

    nis_tot = 0
    nis_ch = 0
    for k in ordered_keys:
        if k in intf_keys:
            continue
        r = residues[k]
        max_asa = MAX_ASA_TIEN2013.get(r["canon"], 180.0)
        if (sasa_map[k] / max_asa) >= 0.05:
            nis_tot += 1
            if r["rname"] in CHARGED_RES or r["canon"] in CHARGED_RES:
                nis_ch += 1

    pct_ch = (100.0 * nis_ch / nis_tot) if nis_tot else 25.0
    return ckey, nis_tot, pct_ch


def corr_stats(y_true, y_pred):
    x = np.asarray(y_true, dtype=float)
    y = np.asarray(y_pred, dtype=float)
    r = float(np.corrcoef(x, y)[0, 1])
    # Exact tie-aware Spearman
    def rankdata(a):
        order = np.argsort(a, kind="mergesort")
        ranks = np.empty(len(a), dtype=float)
        sa = a[order]
        i = 0
        while i < len(a):
            j = i
            while j + 1 < len(a) and sa[j + 1] == sa[i]:
                j += 1
            ranks[order[i:j + 1]] = 0.5 * (i + j) + 1.0
            i = j + 1
        return ranks
    rho = float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])
    err = y - x
    return r, rho, float(np.sqrt(np.mean(err ** 2))), float(np.mean(np.abs(err))), float(np.mean(err))


def print_split(title, subset):
    print(f"\n--- {title} (N = {len(subset)}) ---")
    y = [r["y_exp"] for r in subset]
    print(f"  {'Model':<32} {'Pearson r':>9} {'Spearman':>9} {'RMSE':>7} {'MAE':>7} {'Bias':>8}")
    print("  " + "-" * 76)
    for lbl, key in [
        ("dG_PRODIGY (Current 0.38100 BUG)", "prod_old"),
        ("dG_PRODIGY (Fixed   0.13810)", "prod_fix"),
        ("dG_phys    (Unchanged)", "phys"),
        ("dG_uni     (Current BUG)", "uni_old"),
        ("dG_uni     (With 0.13810 Fix)", "uni_fix"),
    ]:
        r, rho, rmse, mae, bias = corr_stats(y, [x[key] for x in subset])
        print(f"  {lbl:<32} {r:>+9.3f} {rho:>+9.3f} {rmse:>7.2f} {mae:>7.2f} {bias:>+8.2f}")


def main():
    t0 = time.time()
    # 1. Confirm exact 0.38100 typo line in unippi_cli.py
    cli_text = CLI_FILE.read_text(encoding="utf-8")
    hits = [(idx + 1, ln.strip()) for idx, ln in enumerate(cli_text.splitlines()) if "0.381" in ln]
    print("=== 1. VERIFY PRODIGY COEFFICIENT IN unippi_cli.py ===")
    for lno, txt in hits:
        print(f"  Line {lno}: {txt}")

    rows = list(csv.DictReader(open(WORK / "track1_skempi_wt_results.csv", encoding="utf-8")))
    scores = json.loads((WORK / "cache" / "unippi_v10_scores.json").read_text())

    # 2. Show worst 5 B-factor damped crystal PDBs
    damped = sorted(
        [(float(scores[r["complex_key"]].get("mean_w_intf", 1.0)), r) for r in rows],
        key=lambda t: t[0],
    )[:5]
    print("\n=== 2. MOST B-FACTOR DAMPED CRYSTAL STRUCTURES (MODE_C_EXP_CRYSTAL) ===")
    for w, r in damped:
        print(f"  {r['complex_key']:<14} mean_w_intf={w:.3f} | dG_exp={float(r['dG_exp_kcal']):>6.2f} | dG_phys={float(r['dG_phys_kcal']):>6.2f} | wBSA={float(r['wBSA_A2']):>6.1f}")

    # 3. Compute exact %NIS_ch in parallel across ALL 345 complexes
    tasks = [(r["complex_key"], str(WORK / "prepared_pdbs" / f"{r['complex_key']}.pdb")) for r in rows]
    n_workers = max(1, min(os.cpu_count() or 2, 8))
    print(f"\n=== 3. COMPUTING EXACT %NIS_ch ACROSS ALL {len(tasks)} PDBs ({n_workers} workers) ===")
    nis_results = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        futs = [ex.submit(compute_pct_nis_ch_for_pdb, t) for t in tasks]
        for i, fut in enumerate(as_completed(futs), 1):
            ckey, nis_tot, pct_ch = fut.result()
            nis_results[ckey] = (nis_tot, pct_ch)
            if i % 75 == 0 or i == len(tasks):
                print(f"  Progress: {i}/{len(tasks)} ({time.time() - t0:.1f}s)")

    # 4. Evaluate exact analytical fix of 0.38100 -> 0.13810
    records = []
    for r in rows:
        ckey = r["complex_key"]
        nis_tot, pct_ch = nis_results[ckey]
        y_exp = float(r["dG_exp_kcal"])
        dg_p_old = float(r["dG_prodigy_kcal"])
        dg_p_fix = dg_p_old - (0.38100 - 0.13810) * pct_ch
        dg_ph = float(r["dG_phys_kcal"])
        dg_u_old = float(r["dG_uni_kcal"])
        sc = scores[ckey]
        if "w_prodigy_blend" in sc and sc["w_prodigy_blend"] != "":
            w_p = float(sc["w_prodigy_blend"])
        else:
            w_p = (dg_u_old - dg_ph) / (dg_p_old - dg_ph) if abs(dg_p_old - dg_ph) > 1e-4 else 0.45
            w_p = max(0.0, min(0.50, w_p))
        dg_u_fix = max(-22.0, min(5.0, w_p * dg_p_fix + (1.0 - w_p) * dg_ph))
        records.append({
            "complex_key": ckey,
            "year": int(r["deposit_year"]),
            "cls": r["hold_out_type"].upper(),
            "y_exp": y_exp,
            "prod_old": dg_p_old,
            "prod_fix": dg_p_fix,
            "phys": dg_ph,
            "uni_old": dg_u_old,
            "uni_fix": dg_u_fix,
            "pct_ch": pct_ch,
        })

    print(f"\n=== 4. EXACT IMPACT OF FIXING ONLY 0.38100 -> 0.13810 (Mean %NIS_ch = {np.mean([x['pct_ch'] for x in records]):.1f}%) ===")
    print_split("ALL SKEMPI 2.0 WILD-TYPE", records)
    print_split("PRE-2011 SUBSET", [x for x in records if 0 < x["year"] < 2011])
    print_split("POST-2011 STRICT ZERO-SHOT", [x for x in records if x["year"] >= 2011])
    print_split("CLASS: ANTIBODY-ANTIGEN (AB/AG)", [x for x in records if "AB/AG" in x["cls"]])
    print_split("CLASS: PROTEASE-INHIBITOR (PR/PI)", [x for x in records if "PR/PI" in x["cls"]])
    print_split("CLASS: OTHER PPIs", [x for x in records if "AB/AG" not in x["cls"] and "PR/PI" not in x["cls"]])
    print(f"\n[DONE] Finished in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
