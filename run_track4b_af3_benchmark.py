#!/usr/bin/env python3
"""
Phase 2 Track 4B: Authentic Mode A AlphaFold 3 IDR-Rescue vs. Cross-Compartment Decoys.
Scores AF3 Server ZIP bundles with frozen unippi_cli.py (UniPPI-v1.0) alongside
2025-2026 community baselines: ipSAE (10 A primary & 15 A sensitivity, d0res) and
iLIS (12 A PAE / 8 A C-beta, plus cLIS and symmetric LIS).
"""
import csv
import json
import math
import random
import subprocess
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


def current_git_sha() -> str:
    try:
        return subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=str(ROOT), text=True).strip()
    except Exception:
        return "unknown"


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


def _calc_d0_protein(n_res: int) -> float:
    """Yang-Skolnick / Dunbrack (2025) d0(L) with standard 27-residue floor (>=1.0389 A)."""
    n_eff = max(int(n_res), 27)
    return max(1.0, 1.24 * ((n_eff - 15.0) ** (1.0 / 3.0)) - 1.8)


def _find_full_data_json(td_path: Path):
    cands = sorted(td_path.glob("*full_data_0.json")) or sorted(td_path.glob("*full_data*.json"))
    for p in cands:
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
            if "pae" in d and "token_chain_ids" in d:
                return d
        except Exception:
            continue
    for p in sorted(td_path.glob("*.json")):
        if "summary_confidences" in p.name.lower():
            continue
        try:
            d = json.loads(p.read_text(encoding="utf-8"))
            if "pae" in d and "token_chain_ids" in d:
                return d
        except Exception:
            continue
    return None


def _build_cb_coord_map(cif_file: Path):
    """Map (chain_id, res_seq) -> C-beta xyz (C-alpha for GLY, centroid fallback)."""
    atoms, _ = u.parse_mmcif_file(str(cif_file)) if cif_file.suffix.lower() == ".cif" else u.parse_pdb_file(str(cif_file))
    _, chains = u.build_residues(atoms, auto_split_monomer=False)
    cb_map = {}
    prot_chains = []
    for cid, rlist in chains.items():
        if rlist and rlist[0].entity_type == "PROTEIN":
            prot_chains.append(cid)
        for r in rlist:
            rseq = getattr(r, "res_seq", None)
            if rseq is None and hasattr(r, "key"):
                rseq = r.key[1]
            if rseq is None:
                continue
            cname = getattr(r, "canonical_name", "")
            cb_at = None
            ca_at = None
            for a in r.atoms:
                if a.name == "CB":
                    cb_at = a
                elif a.name == "CA":
                    ca_at = a
            pick = ca_at if (cname == "GLY" or cb_at is None) else cb_at
            if pick is not None:
                cb_map[(cid, int(rseq))] = (float(pick.x), float(pick.y), float(pick.z))
            elif getattr(r, "centroid", None) is not None:
                c = r.centroid
                cb_map[(cid, int(rseq))] = (float(c[0]), float(c[1]), float(c[2]))
    return cb_map, prot_chains


def _score_pair_ipsae_ilis(pae, idx_a, idx_b, tok_coords):
    """Exact Dunbrack ipSAE (10 A & 15 A, d0res) and Kim AFM-LIS iLIS (12 A PAE, 8 A C-beta)."""
    if not idx_a or not idx_b:
        return {"ipSAE_10": 0.0, "ipSAE_15": 0.0, "LIS_sym": 0.0, "cLIS": 0.0, "iLIS": 0.0}

    def _ipsae_dir(src_idx, dst_idx, cutoff):
        best = 0.0
        for i in src_idx:
            row = pae[i]
            vals = [row[j] for j in dst_idx if row[j] < cutoff]
            n = len(vals)
            if n == 0:
                continue
            inv_d0_sq = 1.0 / (_calc_d0_protein(n) ** 2)
            sc = sum(1.0 / (1.0 + (v * v) * inv_d0_sq) for v in vals) / n
            if sc > best:
                best = sc
        return best

    ipsae_10 = max(_ipsae_dir(idx_a, idx_b, 10.0), _ipsae_dir(idx_b, idx_a, 10.0))
    ipsae_15 = max(_ipsae_dir(idx_a, idx_b, 15.0), _ipsae_dir(idx_b, idx_a, 15.0))

    def _lis_clis_dir(src_idx, dst_idx):
        lis_sum, lis_n = 0.0, 0
        clis_sum, clis_n = 0.0, 0
        for i in src_idx:
            row = pae[i]
            ci = tok_coords[i]
            for j in dst_idx:
                v = row[j]
                if v <= 12.0:
                    t = (12.0 - v) / 12.0
                    lis_sum += t
                    lis_n += 1
                    cj = tok_coords[j]
                    if ci is not None and cj is not None:
                        dx = ci[0] - cj[0]
                        dy = ci[1] - cj[1]
                        dz = ci[2] - cj[2]
                        if (dx * dx + dy * dy + dz * dz) <= 64.0:  # 8.0 A C-beta cutoff
                            clis_sum += t
                            clis_n += 1
        lis_val = (lis_sum / lis_n) if lis_n else 0.0
        clis_val = (clis_sum / clis_n) if clis_n else 0.0
        return lis_val, clis_val

    lis_ab, clis_ab = _lis_clis_dir(idx_a, idx_b)
    lis_ba, clis_ba = _lis_clis_dir(idx_b, idx_a)
    lis_sym = 0.5 * (lis_ab + lis_ba)
    clis_sym = 0.5 * (clis_ab + clis_ba)
    ilis = math.sqrt(max(0.0, lis_sym * clis_sym))
    return {
        "ipSAE_10": round(ipsae_10, 4),
        "ipSAE_15": round(ipsae_15, 4),
        "LIS_sym": round(lis_sym, 4),
        "cLIS": round(clis_sym, 4),
        "iLIS": round(ilis, 4),
    }


def compute_ipsae_and_ilis_from_dir(td_path: Path, cif_file: Path, target_pair: str = ""):
    """Compute ipSAE (10/15 A) & iLIS (12 A PAE / 8 A C-beta) from AF3 full_data_0.json + model_0.cif."""
    fd = _find_full_data_json(td_path)
    if not fd:
        return {"ipSAE_10": 0.0, "ipSAE_15": 0.0, "LIS_sym": 0.0, "cLIS": 0.0, "iLIS": 0.0}
    pae = fd.get("pae") or []
    t_chains = fd.get("token_chain_ids") or []
    t_res = fd.get("token_res_ids") or []
    n_tok = len(t_chains)
    if not pae or len(pae) != n_tok:
        return {"ipSAE_10": 0.0, "ipSAE_15": 0.0, "LIS_sym": 0.0, "cLIS": 0.0, "iLIS": 0.0}

    cb_map, prot_chains = _build_cb_coord_map(cif_file)
    by_chain = {}
    tok_coords = [None] * n_tok
    for idx in range(n_tok):
        cid = str(t_chains[idx])
        by_chain.setdefault(cid, []).append(idx)
        if idx < len(t_res):
            tok_coords[idx] = cb_map.get((cid, int(t_res[idx])))

    # Evaluate on the exact chain pair scored by UniPPI-v1.0 when available
    if target_pair and "-" in target_pair:
        ca, cb = target_pair.split("-", 1)
        if ca in by_chain and cb in by_chain:
            return _score_pair_ipsae_ilis(pae, by_chain[ca], by_chain[cb], tok_coords)

    # Zero-contact fallback: take max across all distinct protein chain pairs
    p_cids = [c for c in prot_chains if c in by_chain] or sorted(by_chain.keys())
    best = {"ipSAE_10": 0.0, "ipSAE_15": 0.0, "LIS_sym": 0.0, "cLIS": 0.0, "iLIS": 0.0}
    for i in range(len(p_cids)):
        for j in range(i + 1, len(p_cids)):
            cur = _score_pair_ipsae_ilis(pae, by_chain[p_cids[i]], by_chain[p_cids[j]], tok_coords)
            if (cur["ipSAE_10"], cur["iLIS"]) > (best["ipSAE_10"], best["iLIS"]):
                best = cur
    return best


def score_af3_zip(zip_path: Path, meta: dict):
    """
    Score one authentic AF3 ZIP with frozen unippi_cli.py + ipSAE (10/15 A) + iLIS (12 A / 8 A).
    """
    iptm_zip, ptm_zip, rank_zip = extract_summary_iptm_from_zip(zip_path)
    with tempfile.TemporaryDirectory(prefix=f"t4b_{meta['job_id']}_") as td:
        td_path = Path(td)
        with zipfile.ZipFile(zip_path, "r") as zf:
            names = zf.namelist()
            cifs = [n for n in names if n.lower().endswith("_model_0.cif")] or [n for n in names if n.lower().endswith(".cif")]
            if not cifs:
                cifs = [n for n in names if n.lower().endswith(".pdb")]
            if not cifs:
                raise RuntimeError(f"No .cif/.pdb structure found inside AF3 ZIP: {zip_path.name}")
            for n in names:
                if n.endswith("/"):
                    continue
                if n.lower().endswith((".cif", ".pdb", ".json")):
                    (td_path / Path(n).name).write_bytes(zf.read(n))
            cif_file = td_path / Path(cifs[0]).name

        recs = u.process_structure_file(str(cif_file), td)
        ppi = [r for r in recs if r.get("modality") == "PROTEIN-PROTEIN"]

        if not ppi:
            _, prot_chains = _build_cb_coord_map(cif_file)
            if len(prot_chains) < 2:
                raise RuntimeError(
                    f"Parser error on {zip_path.name} ({cif_file.name}): only {len(prot_chains)} protein chain(s) parsed; "
                    "refusing to misclassify as MODE_A_ZERO_CONTACT!"
                )
            b25 = compute_ipsae_and_ilis_from_dir(td_path, cif_file, target_pair="")
            return {
                "job_id": meta["job_id"], "label": int(meta["label"]), "class": meta["class"],
                "zip_file": zip_path.name, "mode": "MODE_A_ZERO_CONTACT", "chain_pair": "NONE",
                "UIS": 0.0, "threshold_call": "BELOW_THRESHOLD", "pattern_id": "Pattern D",
                "ipTM": round(iptm_zip, 4), "pTM_zip": round(ptm_zip, 4), "af3_ranking_score": round(rank_zip, 4),
                "LIS": b25["LIS_sym"], "cLIS": b25["cLIS"], "iLIS": b25["iLIS"],
                "ipSAE_10": b25["ipSAE_10"], "ipSAE_15": b25["ipSAE_15"],
                "pDockQ_PAE": 0.0, "pDockQ_coord": 0.0,
                "dG_uni_kcal": 0.0, "BSA_A2": 0.0, "wBSA_A2": 0.0,
                "mean_intf_pLDDT": 0.0, "mean_intf_PAE_A": 31.75,
                "conf_contacts": 0, "salt_bridges": 0, "h_bonds": 0, "hydrophobic_contacts": 0,
                "steric_clashes": 0, "loci_a": "", "loci_b": "",
            }

        top = max(ppi, key=lambda r: (float(r["UIS"]), float(r["wBSA_A2"])))
        iptm_val = float(top.get("ipTM") or 0.0)
        if iptm_val == 0.0 and iptm_zip > 0.0:
            iptm_val = iptm_zip
        b25 = compute_ipsae_and_ilis_from_dir(td_path, cif_file, target_pair=top["chain_pair"])
        return {
            "job_id": meta["job_id"], "label": int(meta["label"]), "class": meta["class"],
            "zip_file": zip_path.name, "mode": top["mode"], "chain_pair": top["chain_pair"],
            "UIS": round(float(top["UIS"]), 4), "threshold_call": top["threshold_call"], "pattern_id": top["pattern_id"],
            "ipTM": round(iptm_val, 4), "pTM_zip": round(ptm_zip, 4), "af3_ranking_score": round(rank_zip, 4),
            "LIS": round(float(top["LIS"]), 4), "cLIS": b25["cLIS"], "iLIS": b25["iLIS"],
            "ipSAE_10": b25["ipSAE_10"], "ipSAE_15": b25["ipSAE_15"],
            "pDockQ_PAE": round(float(top["pDockQ_PAE"]), 4),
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
    key = job_id.lower()
    key_nodash = key.replace("_", "")
    for zp in all_zips:
        if key in zp.name.lower():
            return zp
    prefix = key.split("_")[0] + "_"
    hits = [zp for zp in all_zips if prefix in zp.name.lower()]
    if len(hits) == 1:
        return hits[0]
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
    rng = random.Random(seed)
    pos_idx = [i for i, y in enumerate(labels) if y == 1]
    neg_idx = [i for i, y in enumerate(labels) if y == 0]
    aucs_a, deltas = [], []
    for _ in range(n_boot):
        idx = [rng.choice(pos_idx) for _ in pos_idx] + [rng.choice(neg_idx) for _ in neg_idx]
        ly = [labels[i] for i in idx]
        aa = compute_auroc(ly, [sc_a[i] for i in idx])
        ab = compute_auroc(ly, [sc_b[i] for i in idx])
        aucs_a.append(aa)
        deltas.append(aa - ab)
    aucs_a.sort()
    deltas.sort()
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
        print(
            f"[SMOKE-TEST] {z.name} -> Mode={r['mode']} | UIS={r['UIS']:.4f} | ipTM={r['ipTM']:.3f} | "
            f"LIS={r['LIS']:.3f} | cLIS={r['cLIS']:.3f} | iLIS={r['iLIS']:.3f} | "
            f"ipSAE(10A)={r['ipSAE_10']:.3f} | ipSAE(15A)={r['ipSAE_15']:.3f} | "
            f"pDockQ_PAE={r['pDockQ_PAE']:.3f} | dG={r['dG_uni_kcal']:+.2f} | Pat={r['pattern_id']}"
        )
        assert r["mode"].startswith("MODE_A") and r["mode"] != "MODE_A_ZERO_CONTACT", f"Bad mode: {r['mode']}"
        assert abs(r["UIS"] - 0.6678) <= 0.001, f"UIS drift: {r['UIS']}"
        assert abs(r["dG_uni_kcal"] - (-12.99)) <= 0.05, f"dG drift: {r['dG_uni_kcal']}"
        assert r["ipTM"] < 0.50 and r["LIS"] > 0.20, f"Unexpected ipTM/LIS: {r['ipTM']}, {r['LIS']}"
        assert 0.0 < r["iLIS"] <= 1.0 and 0.0 < r["ipSAE_10"] <= 1.0, f"Invalid iLIS/ipSAE: {r['iLIS']}, {r['ipSAE_10']}"
        assert r["ipSAE_15"] >= r["ipSAE_10"] - 0.05, f"Unexpected ipSAE15 < ipSAE10: {r['ipSAE_15']} vs {r['ipSAE_10']}"
        assert r["pattern_id"] == "Pattern B", f"Expected Pattern B, got {r['pattern_id']}"
        print(f"[SMOKE-TEST PASS] Exact parity + ipSAE (10/15 A) & iLIS verified on fold_vip1_bzip61.zip (HEAD={current_git_sha()}).")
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

    print("\n" + "=" * 130)
    print(f"PHASE 2 TRACK 4B: MODE A ALPHAFOLD 3 IDR-RESCUE ({len(pos)} POS) vs. CROSS-COMPARTMENT DECOYS ({len(neg)} NEG)")
    print("=" * 130)
    print(f"  {'Job ID':<22} {'Cls':<3} {'UIS':>6} {'ipTM':>6} {'ipS10':>6} {'ipS15':>6} {'LIS':>6} {'iLIS':>6} {'pDQ':>6} {'dG':>7} {'PAE':>5} {'Pat':<9} {'Call'}")
    print("  " + "-" * 124)
    for r in scored:
        cls = "POS" if r["label"] == 1 else "NEG"
        print(
            f"  {r['job_id']:<22} {cls:<3} {r['UIS']:6.3f} {r['ipTM']:6.3f} {r['ipSAE_10']:6.3f} {r['ipSAE_15']:6.3f} "
            f"{r['LIS']:6.3f} {r['iLIS']:6.3f} {r['pDockQ_PAE']:6.3f} {r['dG_uni_kcal']:+7.2f} {r['mean_intf_PAE_A']:5.1f} "
            f"{r['pattern_id']:<9} {r['threshold_call']}"
        )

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
        ("ipSAE (10 A)", lambda r: r["ipSAE_10"]),
        ("ipSAE (15 A)", lambda r: r["ipSAE_15"]),
        ("iLIS (12A/8A)", lambda r: r["iLIS"]),
        ("Local LIS", lambda r: r["LIS"]),
        ("pDockQ_PAE", lambda r: r["pDockQ_PAE"]),
        ("Geometry BSA_A2", lambda r: r["BSA_A2"]),
        ("Physics -dG_uni", lambda r: -r["dG_uni_kcal"]),
    ]:
        sc = [fn(r) for r in scored]
        auc = compute_auroc(labels, sc)
        _, (lo_d, hi_d), p_two = paired_bootstrap_auroc(labels, uis_sc, sc)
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
        ("ipSAE (10 A) >= 0.50", lambda r: r["ipSAE_10"], 0.50),
        ("ipSAE (10 A) >= 0.61", lambda r: r["ipSAE_10"], 0.61),
        ("iLIS (12A/8A) >= 0.223", lambda r: r["iLIS"], 0.223),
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
        rescued_ipsae = [r for r in blind if r["ipSAE_10"] >= 0.61]
        rescued_ilis = [r for r in blind if r["iLIS"] >= 0.223]
        rescued_lis = [r for r in blind if r["LIS"] >= 0.203]
        print(f"  True IDR Binders missed by ipTM < {iptm_cut:.2f} : {len(blind)}/{len(pos)}")
        if blind:
            print(f"    -> Rescued by UniPPI-v1.0 UIS >= 0.50  : {len(rescued_uis)}/{len(blind)} ({100*len(rescued_uis)/len(blind):.1f}%) -> {[r['job_id'] for r in rescued_uis]}")
            print(f"    -> Rescued by ipSAE (10 A)   >= 0.61   : {len(rescued_ipsae)}/{len(blind)} ({100*len(rescued_ipsae)/len(blind):.1f}%)")
            print(f"    -> Rescued by iLIS (12A/8A)  >= 0.223  : {len(rescued_ilis)}/{len(blind)} ({100*len(rescued_ilis)/len(blind):.1f}%)")
            print(f"    -> Rescued by standalone LIS >= 0.203  : {len(rescued_lis)}/{len(blind)} ({100*len(rescued_lis)/len(blind):.1f}%)")

    summary = {
        "git_sha": current_git_sha(), "n_pos": len(pos), "n_neg": len(neg), "n_missing": len(missing),
        "auroc": metrics_out, "operating_points": op_out, "elapsed_s": round(time.time() - t0, 1),
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n[SAVED] {RESULTS_CSV.name} & {SUMMARY_JSON.name} ({time.time() - t0:.1f}s)")


if __name__ == "__main__":
    main()
