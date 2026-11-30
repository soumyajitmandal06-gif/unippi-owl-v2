#!/usr/bin/env python3
"""
Phase 2 Track 4B: Mode A AlphaFold 3 IDR-Rescue & Cross-Compartment Decoy Benchmark
  Frozen Engine : Model UniPPI-v1.0 (Git SHA 83f8c4e)
  Input Folder  : benchmarks/track4_decoys/track4b_af3_outputs/*.zip
  Manifest      : benchmarks/track4_decoys/track4b_af3_inputs/track4b_manifest.csv
  Evaluates     : UIS vs. whole-chain ipTM, LIS, pDockQ_PAE, BSA_A2, and -dG_uni
                  with paired bootstrap Delta-AUROC (2,000 resamples) and ipTM Blind-Spot Rescue.
"""
import csv
import json
import random
import sys
import tempfile
import time
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import unippi_cli as u

T4_DIR = Path(__file__).resolve().parent
MANIFEST_CSV = T4_DIR / "track4b_af3_inputs" / "track4b_manifest.csv"
OUT_ZIPS_DIR = T4_DIR / "track4b_af3_outputs"
RESULTS_CSV = T4_DIR / "track4b_af3_results.csv"
SUMMARY_JSON = T4_DIR / "track4b_af3_summary.json"

def extract_summary_iptm_from_zip(zip_path: Path):
    """Read whole-chain ipTM / pTM directly from summary_confidences_0.json inside an AF3 ZIP."""
    with zipfile.ZipFile(zip_path, "r") as zf:
        names = zf.namelist()
        cand = [n for n in names if "summary_confidences_0.json" in n.lower()]
        if not cand:
            cand = sorted(n for n in names if "summary_confidences" in n.lower() and n.lower().endswith(".json"))
        if not cand:
            return 0.0, 0.0, 0.0
        data = json.loads(zf.read(cand[0]).decode("utf-8"))
        iptm = float(data.get("iptm") or 0.0)
        ptm = float(data.get("ptm") or 0.0)
        rs = float(data.get("ranking_score") or 0.0)
        return iptm, ptm, rs

def score_af3_zip(zip_path: Path, meta: dict):
    """
    Score one authentic AF3 ZIP with frozen unippi_cli.py (SHA 83f8c4e).
    Extracts model_0.cif + full_data_0.json + summary_confidences_0.json into a clean temp dir
    so unippi_cli.py always runs in full Mode A (never silently failing on raw .zip bytes).
    Verifies >= 2 parsed protein chains before classifying an empty result as MODE_A_ZERO_CONTACT.
    """
    iptm_zip, ptm_zip, rank_zip = extract_summary_iptm_from_zip(zip_path)
    with tempfile.TemporaryDirectory(prefix=f"t4b_{meta['job_id']}_") as td:
        td_path = Path(td)
        # First try native CLI zip handler if unippi_cli.py supports it via process_zip_file / extract_zip_bundle
        cif_file = None
        with zipfile.ZipFile(zip_path, "r") as zf:
            names = zf.namelist()
            # Prefer model_0.cif (rank-1 AF3 Server model), fallback to any .cif/.pdb
            cifs = [n for n in names if n.lower().endswith("_model_0.cif")] or [n for n in names if n.lower().endswith(".cif")]
            if not cifs:
                cifs = [n for n in names if n.lower().endswith(".pdb")]
            if not cifs:
                raise RuntimeError(f"No .cif/.pdb structure found inside AF3 ZIP: {zip_path.name}")
            # Extract all relevant files (cif + json confidences) flat into td so unippi_cli auto-discovers paired JSONs
            for n in names:
                if n.endswith("/"):
                    continue
                low = n.lower()
                if low.endswith((".cif", ".pdb", ".json")):
                    out_p = td_path / Path(n).name
                    out_p.write_bytes(zf.read(n))
            cif_file = td_path / Path(cifs[0]).name

        # Call frozen unippi_cli.process_structure_file on the extracted model_0.cif (with sibling JSONs in td_path)
        # Also pass explicit json paths if process_structure_file accepts them, or rely on sibling discovery
        recs = u.process_structure_file(str(cif_file), td)
        # If process_structure_file returned Mode B (didn't auto-discover sibling JSON), pass explicit zip via main-style helper if needed
        ppi = [r for r in recs if r.get("modality") == "PROTEIN-PROTEIN"]

        if not ppi:
            # Guard against silent parser failure: MUST verify >= 2 protein chains actually parsed from model_0.cif
            atoms, _ = u.parse_mmcif_file(str(cif_file)) if cif_file.suffix.lower() == ".cif" else u.parse_pdb_file(str(cif_file))
            _, chains = u.build_residues(atoms, auto_split_monomer=False)
            prot_chains = [c for c, rl in chains.items() if rl and rl[0].entity_type == "PROTEIN"]
            if len(prot_chains) < 2:
                raise RuntimeError(
                    f"Parser error on {zip_path.name} ({cif_file.name}): only {len(prot_chains)} protein chain(s) parsed "
                    f"(chains={list(chains.keys())}); refusing to misclassify as MODE_A_ZERO_CONTACT!"
                )
            return {
                "job_id": meta["job_id"], "label": int(meta["label"]), "class": meta["class"],
                "zip_file": zip_path.name, "mode": "MODE_A_ZERO_CONTACT", "chain_pair": "NONE",
                "UIS": 0.0, "threshold_call": "BELOW_THRESHOLD", "pattern_id": "Pattern D",
                "ipTM": round(iptm_zip, 4), "pTM_zip": round(ptm_zip, 4), "af3_ranking_score": round(rank_zip, 4),
                "LIS": 0.0, "pDockQ_PAE": 0.0, "pDockQ_coord": 0.0,
                "dG_uni_kcal": 0.0, "BSA_A2": 0.0, "wBSA_A2": 0.0,
                "mean_intf_pLDDT": 0.0, "mean_intf_PAE_A": 31.75,
                "conf_contacts": 0, "salt_bridges": 0, "h_bonds": 0, "hydrophobic_contacts": 0,
                "steric_clashes": 0, "loci_a": "", "loci_b": "",
            }

        top = max(ppi, key=lambda r: (float(r["UIS"]), float(r["wBSA_A2"])))
        iptm_val = float(top.get("ipTM") or 0.0)
        if iptm_val == 0.0 and iptm_zip > 0.0:
            iptm_val = iptm_zip
        return {
            "job_id": meta["job_id"], "label": int(meta["label"]), "class": meta["class"],
            "zip_file": zip_path.name, "mode": top["mode"], "chain_pair": top["chain_pair"],
            "UIS": round(float(top["UIS"]), 4), "threshold_call": top["threshold_call"], "pattern_id": top["pattern_id"],
            "ipTM": round(iptm_val, 4), "pTM_zip": round(ptm_zip, 4), "af3_ranking_score": round(rank_zip, 4),
            "LIS": round(float(top["LIS"]), 4), "pDockQ_PAE": round(float(top["pDockQ_PAE"]), 4),
            "pDockQ_coord": round(float(top["pDockQ_coord"]), 4),
            "dG_uni_kcal": round(float(top["dG_uni_kcal"]), 2),
            "BSA_A2": round(float(top["BSA_A2"]), 1), "wBSA_A2": round(float(top["wBSA_A2"]), 1),
            "mean_intf_pLDDT": round(float(top["mean_intf_pLDDT"]), 1),
            "mean_intf_PAE_A": round(float(top["mean_intf_PAE_A"]), 2),
            "conf_contacts": int(top["conf_contacts"]), "salt_bridges": int(top["salt_bridges"]),
            "h_bonds": int(top["h_bonds"]), "hydrophobic_contacts": int(top["hydrophobic_contacts"]),
            "steric_clashes": int(top["steric_clashes"]),
            "loci_a": top.get("loci_a", ""), "loci_b": top.get("loci_b", ""),
        }

def find_matching_zip(job_id: str, all_zips):
    """Case-insensitive match against AlphaFold Server naming (e.g., fold_pos01_mdm2_p53.zip)."""
    key = job_id.lower()
    key_nodash = key.replace("_", "")
    # 1. Exact substring match (e.g. pos01_mdm2_p53 in fold_pos01_mdm2_p53.zip)
    for zp in all_zips:
        if key in zp.name.lower():
            return zp
    # 2. Prefix match (e.g. pos01_ or neg01_)
    prefix = key.split("_")[0] + "_"
    hits = [zp for zp in all_zips if prefix in zp.name.lower()]
    if len(hits) == 1:
        return hits[0]
    # 3. Underscore-stripped match
    for zp in all_zips:
        if key_nodash in zp.name.lower().replace("_", "").replace("-", ""):
            return zp
    return None

def compute_auroc(labels, scores):
    pos = [s for y, s in zip(labels, scores) if y == 1]
    neg = [s for y, s in zip(labels, scores) if y == 0]
    if not pos or not neg:
        return float("nan")
    wins = sum(1.0 if p > n else (0.5 if p == n else 0.0) for p in pos for n in neg)
    return wins / (len(pos) * len(neg))

def paired_bootstrap_auroc(labels, sc_a, sc_b, n_boot=2000, seed=42):
    """Stratified paired bootstrap for AUROC_A, AUROC_B, Delta_AUROC (A - B), 95% CIs & two-sided p."""
    rng = random.Random(seed)
    pos_idx = [i for i, y in enumerate(labels) if y == 1]
    neg_idx = [i for i, y in enumerate(labels) if y == 0]
    aucs_a, aucs_b, deltas = [], [], []
    for _ in range(n_boot):
        idx = [rng.choice(pos_idx) for _ in pos_idx] + [rng.choice(neg_idx) for _ in neg_idx]
        ly = [labels[i] for i in idx]
        aa = compute_auroc(ly, [sc_a[i] for i in idx])
        ab = compute_auroc(ly, [sc_b[i] for i in idx])
        aucs_a.append(aa)
        aucs_b.append(ab)
        deltas.append(aa - ab)
    aucs_a.sort(); aucs_b.sort(); deltas.sort()
    lo_a, hi_a = aucs_a[int(0.025 * n_boot)], aucs_a[int(0.975 * n_boot)]
    lo_d, hi_d = deltas[int(0.025 * n_boot)], deltas[int(0.975 * n_boot)]
    p_le = sum(1 for d in deltas if d <= 0.0) / n_boot
    p_ge = sum(1 for d in deltas if d >= 0.0) / n_boot
    p_two = min(1.0, 2.0 * min(p_le, p_ge))
    return (lo_a, hi_a), (lo_d, hi_d), p_two

def main():
    if "--smoke-test" in sys.argv:
        z = ROOT / "benchmarks" / "fold_vip1_bzip61.zip"
        assert z.exists(), f"Missing smoke-test ZIP: {z}"
        r = score_af3_zip(z, {"job_id": "SMOKE_VIP1_bZIP61", "label": 1, "class": "IDR_BINDER"})
        print(f"[SMOKE-TEST] {z.name} -> Mode={r['mode']} | UIS={r['UIS']:.4f} | ipTM={r['ipTM']:.3f} | LIS={r['LIS']:.3f} | pDockQ_PAE={r['pDockQ_PAE']:.3f} | dG={r['dG_uni_kcal']:+.2f} | Pat={r['pattern_id']}")
        assert r["mode"].startswith("MODE_A") and r["mode"] != "MODE_A_ZERO_CONTACT", f"Expected full Mode A PAE scoring, got {r['mode']}"
        assert abs(r["UIS"] - 0.6678) <= 0.001, f"Expected exact parity UIS=0.6678, got {r['UIS']}"
        assert abs(r["dG_uni_kcal"] - (-12.99)) <= 0.05, f"Expected exact parity dG=-12.99, got {r['dG_uni_kcal']}"
        assert r["ipTM"] < 0.50 and r["LIS"] > 0.20, f"Expected IDR-rescue signature (ipTM<0.50, LIS>0.20), got ipTM={r['ipTM']}, LIS={r['LIS']}"
        assert r["pattern_id"] == "Pattern B", f"Expected Pattern B, got {r['pattern_id']}"
        print("[SMOKE-TEST PASS] Exact 100% parity verified on fold_vip1_bzip61.zip (Mode A PAE + IDR-rescue Pattern B).")
        return

    t0 = time.time()
    manifest = list(csv.DictReader(open(MANIFEST_CSV, encoding="utf-8")))
    all_zips = sorted(OUT_ZIPS_DIR.rglob("*.zip"))
    print(f"[INIT] Manifest jobs: {len(manifest)} | ZIPs found in {OUT_ZIPS_DIR.name}/: {len(all_zips)}")

    scored, missing = [], []
    for row in manifest:
        zp = find_matching_zip(row["job_id"], all_zips)
        if not zp:
            missing.append(row["job_id"])
            continue
        scored.append(score_af3_zip(zp, row))

    if missing:
        print(f"[PENDING] Missing {len(missing)}/{len(manifest)} AF3 ZIPs: {missing}")
    if not scored:
        print(f"Drop downloaded AlphaFold 3 Server ZIPs into: {OUT_ZIPS_DIR}")
        return

    with open(RESULTS_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(scored[0].keys()))
        w.writeheader()
        w.writerows(scored)

    pos = [r for r in scored if r["label"] == 1]
    neg = [r for r in scored if r["label"] == 0]

    print("\n" + "=" * 112)
    print(f"PHASE 2 TRACK 4B: MODE A ALPHAFOLD 3 IDR-RESCUE ({len(pos)} POS) vs. CROSS-COMPARTMENT DECOYS ({len(neg)} NEG)")
    print("=" * 112)
    print(f"  {'Job ID':<22} {'Cls':<3} {'UIS':>6} {'ipTM':>6} {'LIS':>6} {'pDQ':>6} {'dG':>7} {'BSA':>7} {'PAE':>5} {'Pat':<9} {'Call'}")
    print("  " + "-" * 106)
    for r in scored:
        cls = "POS" if r["label"] == 1 else "NEG"
        print(f"  {r['job_id']:<22} {cls:<3} {r['UIS']:6.3f} {r['ipTM']:6.3f} {r['LIS']:6.3f} {r['pDockQ_PAE']:6.3f} {r['dG_uni_kcal']:+7.2f} {r['BSA_A2']:7.1f} {r['mean_intf_PAE_A']:5.1f} {r['pattern_id']:<9} {r['threshold_call']}")

    if not pos or not neg:
        print("\n[INFO] Waiting for both positives and decoys to compute AUROC & IDR-Rescue statistics.")
        return

    labels = [r["label"] for r in scored]
    uis_sc = [r["UIS"] for r in scored]

    print("\n=== 1. DISCRIMINATION POWER (AUROC & PAIRED BOOTSTRAP DELTA vs. UniPPI-v1.0 UIS) ===")
    metrics_out = {}
    for name, fn in [
        ("UniPPI-v1.0 UIS", lambda r: r["UIS"]),
        ("Whole-Chain ipTM", lambda r: r["ipTM"]),
        ("Local LIS", lambda r: r["LIS"]),
        ("pDockQ_PAE", lambda r: r["pDockQ_PAE"]),
        ("Geometry BSA_A2", lambda r: r["BSA_A2"]),
        ("Physics -dG_uni", lambda r: -r["dG_uni_kcal"]),
    ]:
        sc = [fn(r) for r in scored]
        auc = compute_auroc(labels, sc)
        (lo_b, hi_b), (lo_d, hi_d), p_two = paired_bootstrap_auroc(labels, uis_sc, sc)
        # Re-order CI for metric itself
        (lo_m, hi_m), _, _ = paired_bootstrap_auroc(labels, sc, uis_sc)
        delta = compute_auroc(labels, uis_sc) - auc
        metrics_out[name] = {"auroc": round(auc, 4), "ci95": [round(lo_m, 4), round(hi_m, 4)], "delta_uis_minus_base": round(delta, 4), "p_two": round(p_two, 4)}
        if name == "UniPPI-v1.0 UIS":
            print(f"  {name:<20} | AUROC = {auc:.4f}  95% CI [{lo_m:.4f}, {hi_m:.4f}]  (REFERENCE)")
        else:
            print(f"  {name:<20} | AUROC = {auc:.4f}  95% CI [{lo_m:.4f}, {hi_m:.4f}]  | Δ(UIS−Base) = {delta:+.4f} [{lo_d:+.4f}, {hi_d:+.4f}] (p={p_two:.4f})")

    print("\n=== 2. STANDARD THRESHOLD OPERATING POINTS (SENSITIVITY / SPECIFICITY / BALANCED ACC) ===")
    op_out = {}
    for name, fn, cut in [
        ("UniPPI-v1.0 UIS >= 0.50", lambda r: r["UIS"], 0.50),
        ("Whole-Chain ipTM >= 0.50", lambda r: r["ipTM"], 0.50),
        ("Whole-Chain ipTM >= 0.60", lambda r: r["ipTM"], 0.60),
        ("Local LIS >= 0.203", lambda r: r["LIS"], 0.203),
        ("pDockQ_PAE >= 0.23", lambda r: r["pDockQ_PAE"], 0.23),
    ]:
        tp = sum(fn(r) >= cut for r in pos)
        fp = sum(fn(r) >= cut for r in neg)
        sens, spec = tp / len(pos), 1.0 - (fp / len(neg))
        op_out[name] = {"tp": tp, "fp": fp, "sens": round(sens, 4), "spec": round(spec, 4), "bal_acc": round(0.5 * (sens + spec), 4)}
        print(f"  {name:<26} | Sens = {100*sens:5.1f}% ({tp:2d}/{len(pos):2d}) | Spec = {100*spec:5.1f}% ({len(neg)-fp:2d}/{len(neg):2d}) | FPR = {100*fp/len(neg):4.1f}% | BalAcc = {50*(sens+spec):5.1f}%")

    print("\n=== 3. CORE BIO-THESIS: ipTM BLIND-SPOT / IDR-RESCUE AUDIT ===")
    for iptm_cut in (0.50, 0.60):
        blind = [r for r in pos if r["ipTM"] < iptm_cut]
        rescued_uis = [r for r in blind if r["UIS"] >= 0.50]
        rescued_lis = [r for r in blind if r["LIS"] >= 0.203]
        print(f"  True IDR Binders missed by ipTM < {iptm_cut:.2f} : {len(blind)}/{len(pos)}")
        if blind:
            print(f"    -> Rescued by UniPPI-v1.0 UIS >= 0.50 : {len(rescued_uis)}/{len(blind)} ({100*len(rescued_uis)/len(blind):.1f}%) -> {[r['job_id'] for r in rescued_uis]}")
            print(f"    -> Rescued by standalone  LIS >= 0.203: {len(rescued_lis)}/{len(blind)} ({100*len(rescued_lis)/len(blind):.1f}%)")

    summary = {
        "git_sha": "83f8c4e", "n_pos": len(pos), "n_neg": len(neg), "n_missing": len(missing),
        "auroc": metrics_out, "operating_points": op_out, "elapsed_s": round(time.time() - t0, 1),
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n[SAVED] {RESULTS_CSV.name} & {SUMMARY_JSON.name} ({time.time() - t0:.1f}s)")

if __name__ == "__main__":
    main()
