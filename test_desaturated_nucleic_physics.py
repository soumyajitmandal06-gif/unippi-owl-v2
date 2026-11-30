#!/usr/bin/env python3
"""
Read-only Out-of-Sample Validation of Decoy-Safe Nucleic Acid Physics (dG(0) == +2.10 kcal/mol).
Compares strictly out-of-sample (Pre-2015 -> Post-2015 and Cross-Modality DNA <-> RNA):
  M0: Frozen UniPPI-v1.0
  M1: 1-Parameter Global De-Saturation of frozen v1.0 (E_raw -> alpha * E_raw, C=16.5)
  M2: Decoy-Safe Specificity-Weighted tanh (non-negative channels inside 2.10 - C*tanh(E_raw/C))
Also verifies zero-contact decoy (+2.10), 2-contact noise decoy, and 1URN physical anchor.
"""
import csv
import math
import re
from pathlib import Path
import numpy as np

WORK = Path(__file__).resolve().parent
TEMPORAL_YEAR = 2015
N_BOOT = 5000
SEED = 42

V10_W = np.array([0.60, 0.65, 0.55, 0.35, 0.95, 0.85, 0.07, 2.50], dtype=float)
# Features: [SB, HB_base, HB_2oh, HB_bb, PI, CatPI, HP, wBSA_in_kA2]
FEAT_NAMES = ["SB", "HB_base", "HB_2oh", "HB_bb", "PI", "CatPI", "HP", "wBSA/1k"]


def load_ds(fname):
    rows = []
    for r in csv.DictReader(open(WORK / fname, encoding="utf-8")):
        m = re.search(r"(\d{4})", r.get("year", ""))
        feats = np.array([
            float(r["SB"]), float(r["HB_base"]), float(r["HB_2oh"]), float(r["HB_bb"]),
            float(r["PI"]), float(r["CatPI"]), float(r["HP"]), float(r["wBSA_A2"]) / 1000.0,
        ], dtype=float)
        rows.append({
            "pdb_id": r["pdb_id"],
            "dG_exp": float(r["dG_exp_kcal"]),
            "dG_v10": float(r["dG_pred_kcal"]),
            "wBSA": float(r["wBSA_A2"]),
            "feats": feats,
            "year": int(m.group(1)) if m else 0,
        })
    return rows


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


def metrics(y_true, y_pred):
    x, y = np.asarray(y_true, float), np.asarray(y_pred, float)
    r = float(np.corrcoef(x, y)[0, 1]) if np.std(y) > 1e-9 else 0.0
    rho = float(np.corrcoef(rankdata(x), rankdata(y))[0, 1]) if np.std(y) > 1e-9 else 0.0
    err = y - x
    return {"r": r, "rho": rho, "rmse": float(np.sqrt(np.mean(err ** 2))), "mae": float(np.mean(np.abs(err))), "bias": float(np.mean(err))}


def paired_delta_r_p(y_true, pred_a, pred_b):
    y, a, b = np.asarray(y_true, float), np.asarray(pred_a, float), np.asarray(pred_b, float)
    n = len(y)
    rng = np.random.default_rng(SEED)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    yb, ab, bb = y[idx], a[idx], b[idx]
    def br(u, v):
        um, vm = u - u.mean(axis=1, keepdims=True), v - v.mean(axis=1, keepdims=True)
        d = np.sqrt((um ** 2).sum(axis=1) * (vm ** 2).sum(axis=1))
        return np.where(d > 0, (um * vm).sum(axis=1) / d, np.nan)
    diffs = br(yb, ab) - br(yb, bb)
    p2 = float(2.0 * min(np.mean(diffs <= 0), np.mean(diffs >= 0)))
    return float(np.corrcoef(y, a)[0, 1] - np.corrcoef(y, b)[0, 1]), float(np.nanpercentile(diffs, 2.5)), float(np.nanpercentile(diffs, 97.5)), min(1.0, p2)


def pred_tanh(recs, w, C=16.5):
    X = np.array([r["feats"] for r in recs], dtype=float)
    e_raw = X @ w
    return 2.10 - C * np.tanh(e_raw / C)


def fit_m1_global_alpha(train_recs, C=16.5):
    """Fits ONLY 1 scalar alpha > 0 minimizing MSE of 2.10 - C*tanh(alpha * E_v10 / C)."""
    X = np.array([r["feats"] for r in train_recs], dtype=float)
    y = np.array([r["dG_exp"] for r in train_recs], dtype=float)
    e0 = X @ V10_W
    alphas = np.linspace(0.20, 0.90, 141)
    best_a, best_mse = 0.50, 1e9
    for a in alphas:
        p = 2.10 - C * np.tanh((a * e0) / C)
        mse = float(np.mean((p - y) ** 2))
        if mse < best_mse:
            best_mse, best_a = mse, float(a)
    return best_a


def fit_m2_decoy_safe_tanh(train_recs, C=16.5, l2=0.5, steps=1200):
    """
    Fits non-negative channel weights w >= 0 inside decoy-safe:
        dG = 2.10 - C * tanh((X @ w) / C)
    Strictly guarantees dG(0) == +2.10 kcal/mol (zero decoy breakage!).
    """
    X = np.array([r["feats"] for r in train_recs], dtype=float)
    y = np.array([r["dG_exp"] for r in train_recs], dtype=float)
    # Normalize feature scale internally for stable Adam gradient steps
    scales = np.maximum(np.std(X, axis=0), 1.0)
    Xn = X / scales
    # Initialize at 0.45 * v1.0 weights
    wn = (0.45 * V10_W) * scales
    m = np.zeros_like(wn)
    v = np.zeros_like(wn)
    lr = 0.02
    for t in range(1, steps + 1):
        z = (Xn @ wn) / C
        th = np.tanh(z)
        pred = 2.10 - C * th
        err = pred - y
        # d(pred)/d(wn) = -sech^2(z) * Xn
        sech2 = 1.0 - th * th
        grad = (2.0 / len(y)) * (Xn.T @ (err * (-sech2))) + 2.0 * l2 * wn / len(y)
        m = 0.9 * m + 0.1 * grad
        v = 0.999 * v + 0.001 * (grad * grad)
        mh = m / (1.0 - 0.9 ** t)
        vh = v / (1.0 - 0.999 ** t)
        wn = np.maximum(0.0, wn - lr * mh / (np.sqrt(vh) + 1e-8))
    return wn / scales


def report_split(title, train_recs, test_recs, C=16.5):
    a1 = fit_m1_global_alpha(train_recs, C=C)
    w2 = fit_m2_decoy_safe_tanh(train_recs, C=C, l2=1.0)
    y_t = [r["dG_exp"] for r in test_recs]
    y_bsa = [-r["wBSA"] for r in test_recs]
    p0 = [r["dG_v10"] for r in test_recs]
    p1 = pred_tanh(test_recs, a1 * V10_W, C=C)
    p2 = pred_tanh(test_recs, w2, C=C)

    print(f"\n--- {title} (Train N={len(train_recs)} -> Blind Test N={len(test_recs)}, C={C}) ---")
    print(f"  Learned M1 alpha = {a1:.3f} | M2 weights: " + ", ".join(f"{n}={v:.3f}" for n, v in zip(FEAT_NAMES, w2)))
    print(f"  {'Model':<32} {'r':>7} {'rho':>7} {'RMSE':>7} {'MAE':>7} {'Bias':>8}  {'%Sat(E>20)':>10}")
    print("  " + "-" * 86)
    for lbl, pr, w_vec in [
        ("M0: Frozen v1.0", p0, V10_W),
        (f"M1: 1-Param Scale (a={a1:.2f})", p1, a1 * V10_W),
        ("M2: Decoy-Safe Spec-tanh", p2, w2),
    ]:
        mt = metrics(y_t, pr)
        sat = 100.0 * np.mean([float(r["feats"] @ w_vec) > C * 1.2 for r in test_recs])
        print(f"  {lbl:<32} {mt['r']:>+7.3f} {mt['rho']:>+7.3f} {mt['rmse']:>7.2f} {mt['mae']:>7.2f} {mt['bias']:>+8.2f}  {sat:>9.1f}%")

    dr_m1_bsa, l1, h1, pm1 = paired_delta_r_p(y_t, p1, y_bsa)
    dr_m2_bsa, l2b, h2b, pm2 = paired_delta_r_p(y_t, p2, y_bsa)
    dr_m2_m0, l20, h20, pm20 = paired_delta_r_p(y_t, p2, p0)
    print(f"  M1 vs -wBSA : Δr={dr_m1_bsa:+.4f} [{l1:+.4f}, {h1:+.4f}] (p={pm1:.4f})")
    print(f"  M2 vs -wBSA : Δr={dr_m2_bsa:+.4f} [{l2b:+.4f}, {h2b:+.4f}] (p={pm2:.4f})")
    print(f"  M2 vs v1.0  : Δr={dr_m2_m0:+.4f} [{l20:+.4f}, {h20:+.4f}] (p={pm20:.4f})")
    return a1, w2


def main():
    rna = load_ds("track2_pronab_rna_results.csv")
    dna = load_ds("track2_pronab_dna_results.csv")
    both = rna + dna

    print("========================================================================================")
    print("DECOY-SAFE NUCLEIC PHYSICS VALIDATION (HARD CONSTRAINT: dG(0 contacts) == +2.10 kcal/mol)")
    print("========================================================================================")

    # A. Cross-modality transfer
    report_split("CROSS-MODALITY: Fit DNA -> Blind RNA", dna, rna, C=16.5)
    report_split("CROSS-MODALITY: Fit RNA -> Blind DNA", rna, dna, C=16.5)

    # B. Strict temporal split (Pre-2015 -> Blind Post-2015)
    tr_rna = [x for x in rna if 0 < x["year"] < TEMPORAL_YEAR]
    te_rna = [x for x in rna if x["year"] >= TEMPORAL_YEAR]
    tr_dna = [x for x in dna if 0 < x["year"] < TEMPORAL_YEAR]
    te_dna = [x for x in dna if x["year"] >= TEMPORAL_YEAR]
    tr_all = tr_rna + tr_dna
    te_all = te_rna + te_dna

    report_split("TEMPORAL RNA: Pre-2015 -> Blind Post-2015", tr_rna, te_rna, C=16.5)
    report_split("TEMPORAL DNA: Pre-2015 -> Blind Post-2015", tr_dna, te_dna, C=16.5)
    a_all, w_all = report_split("TEMPORAL COMBINED: Pre-2015 -> Blind Post-2015", tr_all, te_all, C=16.5)

    # C. Physical Boundary & Decoy Safety Sanity Check (using ONLY Pre-2015 learned params)
    print("\n========================================================================================")
    print("PHYSICAL BOUNDARY & DECOY SAFETY AUDIT (Using Pre-2015 Combined Params)")
    print("========================================================================================")
    zero_decoy = np.zeros(8)
    weak_noise = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0, 2.0, 0.25])  # 1 stray bb HB, 250 A^2
    urn_anchor = np.array([3.0, 23.0, 1.0, 1.0, 3.0, 1.0, 35.0, 2.15])  # ~1URN U1A-RNA (dG_exp ~ -13.1)
    for lbl, vec in [("Zero-Contact Decoy (must be +2.10)", zero_decoy), ("Weak 250A^2 Noise Decoy", weak_noise), ("1URN U1A-RNA Anchor (dG_exp ~ -13.1)", urn_anchor)]:
        d0 = 2.10 - 16.5 * math.tanh((vec @ V10_W) / 16.5)
        d1 = 2.10 - 16.5 * math.tanh((a_all * (vec @ V10_W)) / 16.5)
        d2 = 2.10 - 16.5 * math.tanh((vec @ w_all) / 16.5)
        print(f"  {lbl:<38} | v1.0={d0:+6.2f} | M1(a={a_all:.2f})={d1:+6.2f} | M2={d2:+6.2f} kcal/mol")


if __name__ == "__main__":
    main()
