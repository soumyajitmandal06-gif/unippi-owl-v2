#!/usr/bin/env python3
"""
Master Read-Only Audit of UniPPI-OWL v1.0:
  Part A: Cross-file constant & formula parity audit (unippi_cli.py vs index.html)
          checks every hardcoded physics coefficient across PPI, RNA, Ligand, Metal, UIS.
  Part B: Exact zero-shot ablation of Fix 1 (0.13810), Fix 2 (Crystal B-factor),
          and Fix 3 (tanh ceiling / IC_PP) on SKEMPI 2.0 (Pre-2011 vs Post-2011).
"""
import csv
import json
import math
import os
import re
import sys
import time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[2]
WORK = Path(__file__).resolve().parent
CLI_FILE = ROOT / "unippi_cli.py"
HTML_FILE = ROOT / "index.html"

sys.path.insert(0, str(ROOT))
import unippi_cli as cli

# ---------------------------------------------------------------------------
# PART A: Static Code Audit Across All Modalities
# ---------------------------------------------------------------------------
def audit_source_constants():
    print("========================================================================")
    print("PART A: STATIC CODE & CONSTANT AUDIT (unippi_cli.py vs index.html)")
    print("========================================================================")
    cli_src = CLI_FILE.read_text(encoding="utf-8")
    html_src = HTML_FILE.read_text(encoding="utf-8")

    checks = [
        ("PRODIGY %NIS_charged bug (0.38100)", r"0\.3810", "BUG — Vangone & Bonvin 2015 is 0.13810"),
        ("PRODIGY %NIS_apolar (0.18681)", r"0\.18681", "OK — matches Vangone & Bonvin 2015"),
        ("PRODIGY intercept (-15.9433)", r"15\.9433", "OK — matches Vangone & Bonvin 2015"),
        ("PRODIGY IC_PA (-0.22671)", r"0\.22671", "OK — matches Vangone & Bonvin 2015"),
        ("Crystal B-factor damping (exp(-(B-bRef)/100))", r"/\s*100\.0\)", "BUG — over-damps resolved X-ray crystals"),
        ("PPI tanh ceiling (15.5)", r"15\.5\s*\*\s*(?:math\.)?(?:Math\.)?tanh", "AUDIT — compresses tight binders < -12 kcal/mol"),
        ("RNA tanh ceiling (16.5)", r"16\.5\s*\*\s*(?:math\.)?(?:Math\.)?tanh", "CHECK in Track 2 (Protein-RNA)"),
        ("Ligand tanh ceiling (15.0)", r"15\.0\s*\*\s*(?:math\.)?(?:Math\.)?tanh", "CHECK in Track 3 (CASF-2016)"),
        ("Metal tanh ceiling (13.5)", r"13\.5\s*\*\s*(?:math\.)?(?:Math\.)?tanh", "CHECK in Track 3 (Metallo-complexes)"),
        ("pDockQ logistic constants (0.724 / 152.611)", r"152\.611", "OK — matches Bryant et al. 2022"),
        ("LIS PAE cutoff (12.0 A)", r"12\.0", "OK — matches Kim et al. 2024"),
    ]
    for label, pat, note in checks:
        c_hit = len(re.findall(pat, cli_src))
        h_hit = len(re.findall(pat, html_src))
        print(f"  {label:<48} | CLI:{c_hit:<2d} HTML:{h_hit:<2d} | {note}")

    # Verify CLI public function names & partner-grouping support
    has_group_cli = ("--group1" in cli_src or "--partner1" in cli_src)
    print(f"\n  Multi-chain Partner Grouping (--group1/--group2) in CLI : {'YES' if has_group_cli else 'MISSING (Architectural Gap)'}")
    # Check non-canonical peptide residue handling
    has_bb_guard = ("N" in cli_src and "has_peptide_bb" in cli_src)
    print(f"  Synthetic/Non-Canonical Peptide Backbone Guard          : {'YES' if has_bb_guard else 'MISSING (Splitter rips D-AA/non-canonical AA out of chain)'}")


# ---------------------------------------------------------------------------
# PART B: Exact Zero-Shot Ablation on All 345 SKEMPI WT Complexes
# ---------------------------------------------------------------------------
def extract_raw_channels_worker(args):
    """
    Uses unippi_cli's actual parser/SASA with crystal B-factor weight = 1.0
    vs current B-factor damping, returning raw unweighted channels so we can
    test exact physical hypotheses with zero re-running.
    """
    ckey, pdb_path, temp_k = args
    # Use the exact function names inside unippi_cli
    parse_fn = getattr(cli, "parse_structure_file")
    build_fn = getattr(cli, "build_residues")
    sasa_fn = getattr(cli, "compute_residue_sasa")

    atoms, meta = parse_fn(pdb_path)
    ordered, chains = build_fn(atoms)
    resA, resB = chains["A"], chains["B"]
    sasa_comp = sasa_fn(ordered)
    sasa_a = sasa_fn(resA)
    sasa_b = sasa_fn(resB)

    bsa = max(0.0, sum(sasa_a.values()) + sum(sasa_b.values()) - sum(sasa_comp.values()))

    # Compute exact unweighted crystal contacts (w_ij = 1.0 for resolved X-ray atoms)
    grid_b = {}
    for rb in resB:
        cx, cy, cz = rb.centroid
        vk = (math.floor(cx / 14.0), math.floor(cy / 14.0), math.floor(cz / 14.0))
        grid_b.setdefault(vk, []).append(rb)

    ic = {"CHARGED_CHARGED": 0.0, "CHARGED_APOLAR": 0.0, "POLAR_POLAR": 0.0,
          "POLAR_APOLAR": 0.0, "APOLAR_APOLAR": 0.0, "CHARGED_POLAR": 0.0}
    intf_keys = set()
    w_sb = w_hb = w_hp = w_pi = w_catpi = w_clash = 0.0

    for ra in resA:
        ax, ay, az = ra.centroid
        vx, vy, vz = math.floor(ax / 14.0), math.floor(ay / 14.0), math.floor(az / 14.0)
        cna = ra.canonical_name
        ap_a = cna in cli.HYDROPHOBIC_RES
        for dx in (-1, 0, 1):
            for dy in (-1, 0, 1):
                for dz in (-1, 0, 1):
                    for rb in grid_b.get((vx + dx, vy + dy, vz + dz), ()):
                        if math.dist(ra.centroid, rb.centroid) > 16.0:
                            continue
                        cnb = rb.canonical_name
                        ap_b = cnb in cli.HYDROPHOBIC_RES
                        min_d = 999.0
                        p_sb = p_hb = p_hp = p_clash = 0.0
                        for aa in ra.atoms:
                            for ab in rb.atoms:
                                d = math.hypot(aa.x - ab.x, aa.y - ab.y, aa.z - ab.z)
                                if d < min_d:
                                    min_d = d
                                if d > 4.5:
                                    continue
                                if d < 2.2:
                                    p_clash += 1.0
                                # Salt bridge (pH 7.2 standard)
                                pos_a = (cna == "ARG" and aa.name in ("NE", "NH1", "NH2")) or (cna == "LYS" and aa.name == "NZ")
                                neg_a = (cna == "ASP" and aa.name in ("OD1", "OD2")) or (cna == "GLU" and aa.name in ("OE1", "OE2"))
                                pos_b = (cnb == "ARG" and ab.name in ("NE", "NH1", "NH2")) or (cnb == "LYS" and ab.name == "NZ")
                                neg_b = (cnb == "ASP" and ab.name in ("OD1", "OD2")) or (cnb == "GLU" and ab.name in ("OE1", "OE2"))
                                if d <= 4.0 and ((pos_a and neg_b) or (neg_a and pos_b)):
                                    p_sb += 1.0
                                    continue
                                if d <= 3.5 and aa.element in ("N", "O", "S") and ab.element in ("N", "O", "S"):
                                    if not ((pos_a and pos_b) or (neg_a and neg_b)):
                                        p_hb += 1.0
                                        continue
                                if d <= 4.5 and aa.element in ("C", "S") and ab.element in ("C", "S"):
                                    if ap_a and ap_b and aa.name not in ("C", "CA") and ab.name not in ("C", "CA"):
                                        p_hp += max(0.35, min(1.0, (4.75 - d) / 0.80))
                        if min_d <= 5.5:
                            intf_keys.add(ra.key)
                            intf_keys.add(rb.key)
                            ca_cls = cli.PRODIGY_CLASS.get(cna, "POLAR")
                            cb_cls = cli.PRODIGY_CLASS.get(cnb, "POLAR")
                            pcls = "_".join(sorted([ca_cls, cb_cls]))
                            if pcls == "APOLAR_CHARGED":
                                pcls = "CHARGED_APOLAR"
                            elif pcls == "APOLAR_POLAR":
                                pcls = "POLAR_APOLAR"
                            if pcls in ic:
                                ic[pcls] += 1.0
                            w_sb += min(p_sb, 2.0)
                            w_hb += min(p_hb, 2.0)
                            w_hp += min(p_hp, 6.0)
                            w_clash += min(p_clash, 3.0)

    nis_tot = nis_ap = nis_ch = 0
    for r in resA + resB:
        if r.entity_type != "PROTEIN" or r.key in intf_keys:
            continue
        max_asa = cli.MAX_ASA_TIEN2013.get(r.canonical_name, 180.0)
        if (sasa_comp.get(r.key, 0.0) / max_asa) >= 0.05:
            nis_tot += 1
            pc = cli.PRODIGY_CLASS.get(r.canonical_name, "POLAR")
            if pc == "APOLAR":
                nis_ap += 1
            elif pc == "CHARGED":
                nis_ch += 1
    pct_ap = 100.0 * nis_ap / nis_tot if nis_tot else 35.0
    pct_ch = 100.0 * nis_ch / nis_tot if nis_tot else 25.0
    return ckey, {
        "bsa": bsa, "ic": ic, "w_sb": w_sb, "w_hb": w_hb, "w_hp": w_hp,
        "w_clash": w_clash, "nis_tot": nis_tot, "pct_ap": pct_ap, "pct_ch": pct_ch,
    }


def eval_variant(rows, raw_map, variant):
    y_true, y_pred = [], []
    for r in rows:
        d = raw_map[r["complex_key"]]
        ic = d["ic"]
        dg_prod = (
            -0.09459 * ic["CHARGED_CHARGED"]
            - 0.10007 * ic["CHARGED_APOLAR"]
            + 0.19577 * ic["POLAR_POLAR"]
            - 0.22671 * ic["POLAR_APOLAR"]
            + 0.18681 * d["pct_ap"]
            + 0.13810 * d["pct_ch"]
            - 15.9433
        )
        eff_ic = sum(ic.values())
        nis_rel = min(1.0, d["nis_tot"] / 20.0)
        gate = (0.0 if eff_ic < 3.0 else 1.0 / (1.0 + math.exp(-0.40 * (eff_ic - 11.0)))) * nis_rel
        ap_frac = ic["APOLAR_APOLAR"] / max(1.0, eff_ic)
        phys_w = max(0.50, min(0.70, 0.50 + 0.20 * ap_frac))

        e_raw = (
            (0.110 * d["w_hp"] + 0.195 * ic["APOLAR_APOLAR"] + 0.0032 * d["bsa"])
            + (0.78 * d["w_sb"] + 0.48 * d["w_hb"])
        )

        if variant == "V1_prodigy_unweighted":
            pred = dg_prod
        elif variant == "V2_phys_unweighted_15.5":
            pred = 2.10 - 15.5 * math.tanh(e_raw / 15.5) + 0.12 * ic["POLAR_POLAR"] + 1.50 * d["w_clash"]
        elif variant == "V3_phys_unweighted_21.0_noICPP":
            pred = 2.10 - 21.0 * math.tanh(e_raw / 21.0) + 1.50 * d["w_clash"]
        elif variant == "V4_uni_fix1_fix2_only":
            dg_ph = 2.10 - 15.5 * math.tanh(e_raw / 15.5) + 0.12 * ic["POLAR_POLAR"] + 1.50 * d["w_clash"]
            pred = gate * ((1.0 - phys_w) * dg_prod + phys_w * dg_ph) + (1.0 - gate) * dg_ph
        elif variant == "V5_uni_fix1_fix2_fix3":
            dg_ph = 2.10 - 21.0 * math.tanh(e_raw / 21.0) + 1.50 * d["w_clash"]
            pred = gate * ((1.0 - phys_w) * dg_prod + phys_w * dg_ph) + (1.0 - gate) * dg_ph
        pred = max(-22.0, min(5.0, pred))
        y_true.append(float(r["dG_exp_kcal"]))
        y_pred.append(pred)

    x, y = np.asarray(y_true), np.asarray(y_pred)
    r_val = float(np.corrcoef(x, y)[0, 1])
    rx = np.argsort(np.argsort(x))
    ry = np.argsort(np.argsort(y))
    rho = float(np.corrcoef(rx, ry)[0, 1])
    err = y - x
    return r_val, rho, float(np.sqrt(np.mean(err ** 2))), float(np.mean(np.abs(err))), float(np.mean(err))


def main():
    t0 = time.time()
    audit_source_constants()

    rows = list(csv.DictReader(open(WORK / "track1_skempi_wt_results.csv", encoding="utf-8")))
    raw_cache = WORK / "cache" / "unweighted_raw_channels.json"
    if raw_cache.exists():
        raw_map = json.loads(raw_cache.read_text())
        print(f"\n[CACHE] Loaded unweighted crystal channels for {len(raw_map)} complexes.")
    else:
        tasks = [(r["complex_key"], str(WORK / "prepared_pdbs" / f"{r['complex_key']}.pdb"), float(r["temp_K"])) for r in rows]
        n_workers = max(1, min(os.cpu_count() or 2, 8))
        print(f"\n========================================================================")
        print(f"PART B: EXTRACTING UNWEIGHTED CRYSTAL CHANNELS (N={len(tasks)}, {n_workers} workers)")
        print(f"========================================================================")
        raw_map = {}
        with ProcessPoolExecutor(max_workers=n_workers) as ex:
            futs = [ex.submit(extract_raw_channels_worker, t) for t in tasks]
            for i, fut in enumerate(as_completed(futs), 1):
                ckey, d = fut.result()
                raw_map[ckey] = d
                if i % 75 == 0 or i == len(tasks):
                    print(f"  Progress: {i}/{len(tasks)} ({time.time() - t0:.1f}s)")
        raw_cache.write_text(json.dumps(raw_map))

    splits = [
        ("ALL SKEMPI 2.0 WT", rows),
        ("PRE-2011", [r for r in rows if 0 < int(r["deposit_year"]) < 2011]),
        ("POST-2011 STRICT ZERO-SHOT", [r for r in rows if int(r["deposit_year"]) >= 2011]),
        ("TIGHT BINDERS (dG_exp < -12)", [r for r in rows if float(r["dG_exp_kcal"]) < -12.0]),
        ("PROTEASE-INHIBITOR (PR/PI)", [r for r in rows if "PR/PI" in r["hold_out_type"].upper()]),
        ("ANTIBODY-ANTIGEN (AB/AG)", [r for r in rows if "AB/AG" in r["hold_out_type"].upper()]),
    ]
    variants = [
        ("V1_prodigy_unweighted",         "PRODIGY (0.13810 + No B-damp)"),
        ("V2_phys_unweighted_15.5",       "dG_phys (No B-damp, 15.5+IC_PP)"),
        ("V3_phys_unweighted_21.0_noICPP","dG_phys (No B-damp, 21.0, noICPP)"),
        ("V4_uni_fix1_fix2_only",         "dG_uni  (Fix1+Fix2 only)"),
        ("V5_uni_fix1_fix2_fix3",         "dG_uni  (Fix1+Fix2+Fix3)"),
    ]

    for stitle, sub in splits:
        print(f"\n--- {stitle} (N = {len(sub)}) ---")
        print(f"  {'Variant':<36} {'Pearson r':>9} {'Spearman':>9} {'RMSE':>7} {'MAE':>7} {'Bias':>8}")
        print("  " + "-" * 80)
        for vkey, vlbl in variants:
            rv, rh, rm, ma, bi = eval_variant(sub, raw_map, vkey)
            print(f"  {vlbl:<36} {rv:>+9.3f} {rh:>+9.3f} {rm:>7.2f} {ma:>7.2f} {bi:>+8.2f}")

    print(f"\n[DONE] Master audit finished in {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
