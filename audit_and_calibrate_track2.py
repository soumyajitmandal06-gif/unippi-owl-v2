#!/usr/bin/env python3
"""
Leak-Free Physics Audit for Cleaned Track 2A (RNA) + Track 2B (DNA):
  1. Checks E_raw tanh-saturation collapse on cleaned all-atom, single-nucleic-unit complexes.
  2. Tests Cross-Modality Zero-Shot Transfer (Fit DNA -> Blind RNA; Fit RNA -> Blind DNA).
  3. Tests Strict Temporal Split (Fit Pre-2015 -> Blind Post-2015) for RNA, DNA, Combined.
"""
import csv
import re
from pathlib import Path
import numpy as np

WORK = Path(__file__).resolve().parent
TEMPORAL_SPLIT_YEAR = 2015
N_BOOT = 5000
SEED = 42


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
    r = float(np.corrcoef(x, y)[0, 1])
    rho = float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])
    err = y - x
    return {"n": len(x), "r": r, "rho": rho, "rmse": float(np.sqrt(np.mean(err ** 2))), "mae": float(np.mean(np.abs(err))), "bias": float(np.mean(err))}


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
    dr = float(np.corrcoef(y, a)[0, 1] - np.corrcoef(y, b)[0, 1])
    return dr, float(np.nanpercentile(diffs, 2.5)), float(np.nanpercentile(diffs, 97.5)), min(1.0, p2)


def load_csv(path: Path):
    out = []
    for r in csv.DictReader(open(path, encoding="utf-8")):
        m = re.search(r"(\d{4})", r.get("year", ""))
        rec = {
            "pdb_id": r["pdb_id"],
            "dG_exp": float(r["dG_exp_kcal"]),
            "dG_v10": float(r["dG_pred_kcal"]),
            "wBSA": float(r["wBSA_A2"]),
            "SB": float(r["SB"]),
            "HB_base": float(r["HB_base"]),
            "HB_2oh": float(r["HB_2oh"]),
            "HB_bb": float(r["HB_bb"]),
            "PI": float(r["PI"]),
            "CatPI": float(r["CatPI"]),
            "HP": float(r["HP"]),
            "year": int(m.group(1)) if m else 0,
        }
        rec["e_raw_v10"] = (
            0.60 * rec["SB"] + 0.65 * rec["HB_base"] + 0.55 * rec["HB_2oh"]
            + 0.35 * rec["HB_bb"] + 0.95 * rec["PI"] + 0.85 * rec["CatPI"]
            + 0.07 * rec["HP"] + 0.0025 * rec["wBSA"]
        )
        out.append(rec)
    return out


def fit_nonneg_log_physics(train_recs, l2=15.0):
    def fmat(recs):
        return np.array([
            [r["SB"], r["HB_base"], r["HB_2oh"], r["HB_bb"], r["PI"], r["CatPI"], r["HP"], r["wBSA"] / 1000.0]
            for r in recs
        ], dtype=float)
    X_log = np.log1p(fmat(train_recs))
    y = np.array([-r["dG_exp"] for r in train_recs], dtype=float)
    Xa = np.hstack([np.ones((len(X_log), 1)), X_log])
    reg = np.eye(Xa.shape[1]) * l2
    reg[0, 0] = 0.0
    w = np.linalg.solve(Xa.T @ Xa + reg, Xa.T @ y)
    w[1:] = np.maximum(0.0, w[1:])
    w[0] = float(np.mean(y - X_log @ w[1:]))
    return w, (lambda recs: -(w[0] + np.log1p(fmat(recs)) @ w[1:]))


def main():
    rna = load_csv(WORK / "track2_pronab_rna_results.csv")
    dna = load_csv(WORK / "track2_pronab_dna_results.csv")

    print("\n========================================================================")
    print("LEAK-FREE PHYSICS & SATURATION AUDIT (CLEANED TRACK 2A RNA + 2B DNA)")
    print("========================================================================")
    for lbl, ds in [("Track 2A: Protein-RNA", rna), ("Track 2B: Protein-DNA", dna)]:
        er = np.array([x["e_raw_v10"] for x in ds])
        print(f"  {lbl:<24} N={len(ds):3d} | E_raw median={np.median(er):.1f} mean={np.mean(er):.1f} | % in flat tanh roof (E_raw>20): {100*np.mean(er>20):.1f}%")

    w_dna, pred_dna = fit_nonneg_log_physics(dna, l2=15.0)
    w_rna, pred_rna = fit_nonneg_log_physics(rna, l2=15.0)
    names = ["Intercept", "log(1+SB)", "log(1+HB_base)", "log(1+HB_2oh)", "log(1+HB_bb)", "log(1+PI)", "log(1+CatPI)", "log(1+HP)", "log(1+wBSA/1k)"]
    print("\n  Learned Non-Negative Log-Channel Weights (Cross-Modality Consistency):")
    print(f"    {'Channel':<16} {'Fit on DNA (N=' + str(len(dna)) + ')':>20} {'Fit on RNA (N=' + str(len(rna)) + ')':>20}")
    for nm, wd, wr in zip(names, w_dna, w_rna):
        print(f"    {nm:<16} {wd:>20.3f} {wr:>20.3f}")

    print("\n  [A] CROSS-MODALITY ZERO-SHOT TRANSFER:")
    for lbl, ds, fn in [("Fit DNA -> Blind RNA", rna, pred_dna), ("Fit RNA -> Blind DNA", dna, pred_rna)]:
        yt = [x["dG_exp"] for x in ds]
        y10 = [x["dG_v10"] for x in ds]
        ybs = [-x["wBSA"] for x in ds]
        ynw = fn(ds)
        m10, mnw = metrics(yt, y10), metrics(yt, ynw)
        dr10, l10, h10, p10 = paired_delta_r_p(yt, ynw, y10)
        drbs, lbs, hbs, pbs = paired_delta_r_p(yt, ynw, ybs)
        print(f"    {lbl} (N={len(ds)}):")
        print(f"      Frozen v1.0 : r={m10['r']:+.3f} rho={m10['rho']:+.3f} RMSE={m10['rmse']:.2f} MAE={m10['mae']:.2f} Bias={m10['bias']:+.2f}")
        print(f"      Log-Physics : r={mnw['r']:+.3f} rho={mnw['rho']:+.3f} RMSE={mnw['rmse']:.2f} MAE={mnw['mae']:.2f} Bias={mnw['bias']:+.2f}")
        print(f"      Δr vs v1.0  : {dr10:+.4f} [{l10:+.4f}, {h10:+.4f}] (p={p10:.4f}) | Δr vs -wBSA: {drbs:+.4f} [{lbs:+.4f}, {hbs:+.4f}] (p={pbs:.4f})")

    print(f"\n  [B] STRICT TEMPORAL SPLIT (Train Pre-{TEMPORAL_SPLIT_YEAR} -> Blind Test Post-{TEMPORAL_SPLIT_YEAR}):")
    for lbl, ds in [("Protein-RNA", rna), ("Protein-DNA", dna), ("Combined RNA+DNA", rna + dna)]:
        tr = [x for x in ds if 0 < x["year"] < TEMPORAL_SPLIT_YEAR]
        te = [x for x in ds if x["year"] >= TEMPORAL_SPLIT_YEAR]
        _, fn = fit_nonneg_log_physics(tr, l2=15.0)
        yt = [x["dG_exp"] for x in te]
        y10 = [x["dG_v10"] for x in te]
        ybs = [-x["wBSA"] for x in te]
        ynw = fn(te)
        m10, mnw = metrics(yt, y10), metrics(yt, ynw)
        dr10, l10, h10, p10 = paired_delta_r_p(yt, ynw, y10)
        drbs, lbs, hbs, pbs = paired_delta_r_p(yt, ynw, ybs)
        print(f"    {lbl} (Pre={len(tr)} -> Post={len(te)}):")
        print(f"      Frozen v1.0 : r={m10['r']:+.3f} rho={m10['rho']:+.3f} RMSE={m10['rmse']:.2f} MAE={m10['mae']:.2f} Bias={m10['bias']:+.2f}")
        print(f"      Log-Physics : r={mnw['r']:+.3f} rho={mnw['rho']:+.3f} RMSE={mnw['rmse']:.2f} MAE={mnw['mae']:.2f} Bias={mnw['bias']:+.2f}")
        print(f"      Δr vs v1.0  : {dr10:+.4f} [{l10:+.4f}, {h10:+.4f}] (p={p10:.4f}) | Δr vs -wBSA: {drbs:+.4f} [{lbs:+.4f}, {hbs:+.4f}] (p={pbs:.4f})")


if __name__ == "__main__":
    main()
