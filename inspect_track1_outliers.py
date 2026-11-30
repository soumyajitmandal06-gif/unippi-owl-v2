#!/usr/bin/env python3
"""
Read-only forensics on official Track 1 SKEMPI 2.0 results:
  1. Top 10 Under-Predicted (Err > 0) AND Top 10 Over-Predicted (Err < 0) complexes
  2. Raw-PDB structural audit for each outlier:
       - Exact biological protein names from skempi_v2.csv
       - Bridging crystallographic waters (HOH <= 3.5 A to BOTH partners)
       - Stripped interfacial/bridging HETATMs (metals/cofactors/glycans/PTMs <= 4.5 A)
       - Missing residue count (REMARK 465) & Chain lengths
  3. Regime stratification (Ultra-tight < -15 vs Physiological [-15, -5] vs Weak > -5)
  4. Non-redundant protein-pair deduplication check (collapsing duplicate crystals)
"""
import csv
import math
from pathlib import Path
import numpy as np

WORK = Path(__file__).resolve().parent
RES_CSV = WORK / "track1_skempi_wt_results.csv"
SKEMPI_CSV = WORK / "skempi_v2.csv"
RAW_DIR = WORK / "raw_pdbs"

WATER_BRIDGE_CUTOFF = 3.5
HET_INTF_CUTOFF = 4.5
WATER_NAMES = {"HOH", "WAT", "DOD"}
BUFFER_JUNK = {"GOL", "EDO", "PEG", "PGE", "SO4", "PO4", "CL", "NA", "K", "ACT", "DMS", "MES", "TRS", "FMT", "MPD"}


def load_skempi_names():
    meta = {}
    with open(SKEMPI_CSV, "r", encoding="utf-8", errors="replace") as f:
        for row in csv.DictReader(f, delimiter=";"):
            spec = (row.get("#Pdb") or row.get("Pdb") or "").strip()
            parts = spec.split("_")
            if len(parts) != 3:
                continue
            key = f"{parts[0].upper()}_{parts[1].strip()}_{parts[2].strip()}"
            if key not in meta:
                meta[key] = {
                    "p1": (row.get("Protein 1") or "").strip(),
                    "p2": (row.get("Protein 2") or "").strip(),
                    "method": (row.get("Method") or "").strip(),
                }
    return meta


def audit_raw_pdb(pdb_id: str, g1: str, g2: str):
    pdb_file = RAW_DIR / f"{pdb_id}.pdb"
    if not pdb_file.exists():
        return {"bridge_hoh": 0, "bridge_hets": [], "near_hets": [], "missing_res": 0, "len1": 0, "len2": 0}
    c1, c2 = set(g1), set(g2)
    pts1, pts2 = [], []
    polar1, polar2 = [], []
    res1, res2 = set(), set()
    waters = []
    hets = {}
    missing_res = 0
    in_m1 = True

    with open(pdb_file, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            if line.startswith("REMARK 465"):
                # Missing residue lines usually have chain + resnum around col 19-26
                if len(line) >= 26 and line[19:20] in (c1 | c2):
                    missing_res += 1
            elif line.startswith("MODEL "):
                in_m1 = line[10:14].strip() in ("", "1")
            elif line.startswith("ENDMDL"):
                if in_m1:
                    break
            elif not in_m1:
                continue
            elif line.startswith("ATOM  "):
                ch = line[21:22]
                if ch not in (c1 | c2):
                    continue
                if line[16:17] not in (" ", "A", "1"):
                    continue
                el = (line[76:78].strip().upper() if len(line) >= 78 else line[12:16].strip()[:1].upper())
                if el == "H":
                    continue
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                rkey = (ch, line[22:27].strip())
                if ch in c1:
                    pts1.append((x, y, z))
                    res1.add(rkey)
                    if el in ("N", "O", "S"):
                        polar1.append((x, y, z))
                else:
                    pts2.append((x, y, z))
                    res2.add(rkey)
                    if el in ("N", "O", "S"):
                        polar2.append((x, y, z))
            elif line.startswith("HETATM"):
                if line[16:17] not in (" ", "A", "1"):
                    continue
                rname = line[17:20].strip().upper()
                x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                if rname in WATER_NAMES:
                    waters.append((x, y, z))
                elif rname not in BUFFER_JUNK:
                    ch = line[21:22].strip() or "_"
                    rseq = line[22:27].strip()
                    hets.setdefault((rname, ch, rseq), []).append((x, y, z))

    p1_arr = np.array(pts1, dtype=float) if pts1 else np.zeros((0, 3))
    p2_arr = np.array(pts2, dtype=float) if pts2 else np.zeros((0, 3))
    pol1 = np.array(polar1, dtype=float) if polar1 else np.zeros((0, 3))
    pol2 = np.array(polar2, dtype=float) if polar2 else np.zeros((0, 3))

    # Count bridging waters (within 3.5 A of polar atoms on BOTH partners)
    bridge_hoh = 0
    if len(waters) and len(pol1) and len(pol2):
        w_arr = np.array(waters, dtype=float)
        # Bounding box pre-filter around interface
        d1 = np.min(np.sum((w_arr[:, None, :] - pol1[None, :, :]) ** 2, axis=2), axis=1)
        cand = np.where(d1 <= WATER_BRIDGE_CUTOFF ** 2)[0]
        if len(cand):
            d2 = np.min(np.sum((w_arr[cand, None, :] - pol2[None, :, :]) ** 2, axis=2), axis=1)
            bridge_hoh = int(np.sum(d2 <= WATER_BRIDGE_CUTOFF ** 2))

    # Check stripped non-buffer HETATMs near or bridging the interface
    bridge_hets, near_hets = [], []
    for (rname, ch, rseq), hpts in hets.items():
        ha = np.array(hpts, dtype=float)
        d1_min = float(np.sqrt(np.min(np.sum((ha[:, None, :] - p1_arr[None, :, :]) ** 2, axis=2)))) if len(p1_arr) else 999.0
        d2_min = float(np.sqrt(np.min(np.sum((ha[:, None, :] - p2_arr[None, :, :]) ** 2, axis=2)))) if len(p2_arr) else 999.0
        tag = f"{rname}({ch}:{rseq})"
        if d1_min <= HET_INTF_CUTOFF and d2_min <= HET_INTF_CUTOFF:
            bridge_hets.append(tag)
        elif min(d1_min, d2_min) <= HET_INTF_CUTOFF and (ch in c1 or ch in c2):
            near_hets.append(tag)

    return {
        "bridge_hoh": bridge_hoh,
        "bridge_hets": bridge_hets[:4],
        "near_hets": near_hets[:4],
        "missing_res": missing_res,
        "len1": len(res1),
        "len2": len(res2),
    }


def metrics_str(sub, col):
    x = np.array([float(r["dG_exp_kcal"]) for r in sub])
    y = np.array([float(r[col]) for r in sub])
    if len(x) < 4:
        return "N<4"
    r = float(np.corrcoef(x, y)[0, 1])
    rx = np.argsort(np.argsort(x))
    ry = np.argsort(np.argsort(y))
    rho = float(np.corrcoef(rx, ry)[0, 1])
    err = y - x
    return f"r={r:+.3f} rho={rho:+.3f} RMSE={np.sqrt(np.mean(err**2)):.2f} MAE={np.mean(np.abs(err)):.2f} Bias={np.mean(err):+.2f}"


def print_outlier_table(title, subset, smeta):
    print(f"\n=== {title} ===")
    print(f"  {'Complex':<13} {'Cls':<6} {'dG_exp':>7} {'dG_uni':>7} {'Err':>7} {'wBSA':>6} {'Len1/2':<9} {'BrHOH':>5} {'MissR':>5} {'Bridging HETATMs / Biology'}")
    print("  " + "-" * 112)
    for r in subset:
        au = audit_raw_pdb(r["pdb_id"], r["group1"], r["group2"])
        info = smeta.get(r["complex_key"], {})
        bio = f"{info.get('p1', '')[:22]} + {info.get('p2', '')[:22]}"
        het_s = f"BRIDGE:[{','.join(au['bridge_hets'])}] " if au["bridge_hets"] else ""
        print(
            f"  {r['complex_key']:<13} {r['hold_out_type'][:6]:<6} "
            f"{float(r['dG_exp_kcal']):>7.2f} {float(r['dG_uni_kcal']):>7.2f} {float(r['err_uni']):>+7.2f} "
            f"{float(r['wBSA_A2']):>6.0f} {au['len1']:>3d}/{au['len2']:<5d} "
            f"{au['bridge_hoh']:>5d} {au['missing_res']:>5d} {het_s}{bio}"
        )


def main():
    rows = list(csv.DictReader(open(RES_CSV, encoding="utf-8")))
    smeta = load_skempi_names()

    # 1. Both error tails
    under = sorted(rows, key=lambda r: float(r["err_uni"]), reverse=True)[:10]
    over = sorted(rows, key=lambda r: float(r["err_uni"]))[:10]
    print_outlier_table("TOP 10 UNDER-PREDICTED OUTLIERS (dG_uni too weak; Err > 0)", under, smeta)
    print_outlier_table("TOP 10 OVER-PREDICTED OUTLIERS  (dG_uni too tight; Err < 0)", over, smeta)

    # 2. Affinity-regime stratification
    print("\n=== AFFINITY-REGIME STRATIFICATION (All N = 345) ===")
    regimes = [
        ("Ultra-tight femtomolar (dG_exp < -15)", [r for r in rows if float(r["dG_exp_kcal"]) < -15.0]),
        ("Physiological range (-15 <= dG_exp <= -5)", [r for r in rows if -15.0 <= float(r["dG_exp_kcal"]) <= -5.0]),
        ("Weak transient (dG_exp > -5)", [r for r in rows if float(r["dG_exp_kcal"]) > -5.0]),
    ]
    for name, sub in regimes:
        print(f"  {name:<42} N={len(sub):3d}")
        print(f"    dG_uni  : {metrics_str(sub, 'dG_uni_kcal')}")
        print(f"    dG_phys : {metrics_str(sub, 'dG_phys_kcal')}")
        print(f"    PRODIGY : {metrics_str(sub, 'dG_prodigy_kcal')}")

    # 3. Non-redundant protein-pair check (collapse duplicate PDBs of same Protein 1 + Protein 2)
    by_pair = {}
    for r in rows:
        info = smeta.get(r["complex_key"], {})
        pk = tuple(sorted([info.get("p1", r["pdb_id"]).lower(), info.get("p2", "").lower()]))
        by_pair.setdefault(pk, []).append(r)
    dedup = []
    for pk, grp in by_pair.items():
        dedup.append({
            "dG_exp_kcal": float(np.median([float(x["dG_exp_kcal"]) for x in grp])),
            "dG_uni_kcal": float(np.median([float(x["dG_uni_kcal"]) for x in grp])),
            "dG_phys_kcal": float(np.median([float(x["dG_phys_kcal"]) for x in grp])),
            "dG_prodigy_kcal": float(np.median([float(x["dG_prodigy_kcal"]) for x in grp])),
        })
    print(f"\n=== NON-REDUNDANT PROTEIN-PAIR DEDUPLICATION ({len(rows)} PDBs -> {len(dedup)} unique pairs) ===")
    print(f"  dG_uni  : {metrics_str(dedup, 'dG_uni_kcal')}")
    print(f"  dG_phys : {metrics_str(dedup, 'dG_phys_kcal')}")
    print(f"  PRODIGY : {metrics_str(dedup, 'dG_prodigy_kcal')}")

    # Print most duplicated biological pairs in SKEMPI
    dups = sorted([(len(g), pk, [x["pdb_id"] for x in g]) for pk, g in by_pair.items() if len(g) >= 4], reverse=True)
    print(f"\n=== MOST DUPLICATED COMPLEX FAMILIES IN SKEMPI 2.0 (count >= 4) ===")
    for cnt, pk, pids in dups[:8]:
        print(f"  N={cnt:2d} | {pk[0][:28]} + {pk[1][:28]} | PDBs: {', '.join(pids[:8])}")


if __name__ == "__main__":
    main()
