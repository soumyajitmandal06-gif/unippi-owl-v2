#!/usr/bin/env python3
"""Generate publication-grade 300-DPI figures for the UniPPI-OWL manuscript.

Run directly from your UniPPI-OWL repository root (where benchmarks/ lives) to
render Figures 1-5 (and optional raw-CSV scatter panels if benchmarks/ is
present). Also runs standalone using the frozen git_sha c226772 summary metrics.

Usage:
    python3 generate_unippi_figures.py --out figures/
"""

from __future__ import annotations

import argparse
import os
import numpy as np
import matplotlib.pyplot as plt

NAVY = "#1E3A5F"
TEAL = "#2A7B88"
SLATE = "#94A3B8"
AMBER = "#C97A16"
CORAL = "#B84A39"
PURPLE = "#6D4C9B"


def configure_style() -> None:
    plt.rcParams.update({
        "font.family": "DejaVu Sans",
        "font.size": 9.5,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "savefig.dpi": 300,
    })


def make_fig1_benchmark_correlations(out_dir: str) -> str:
    """Fig 1: Cross-modality zero-shot Pearson r (95% CI) vs baselines."""
    tracks = [
        "PPI: SKEMPI 2.0 WT\n(N = 345, vs. PRODIGY)",
        "PPI: Post-2011 Unseen\n(N = 91, vs. PRODIGY)",
        "Protein-RNA Monomer\n(N = 197, vs. -wBSA)",
        "Protein-DNA All-Atom\n(N = 624, vs. -wBSA)",
        "Ligand Non-Covalent\n(N = 281, vs. N_heavy)",
    ]
    u_r = np.array([0.2765, 0.2297, 0.3942, 0.2304, 0.5786])
    u_lo = np.array([0.1874, 0.0567, 0.2526, 0.1310, 0.4920])
    u_hi = np.array([0.3609, 0.3862, 0.5191, 0.3206, 0.6657])
    b_r = np.array([0.1841, 0.1431, 0.3665, 0.1628, 0.4814])
    p_lbl = ["p < 0.001", "p = 0.017", "p = 0.580", "p = 0.025", "p = 0.008"]

    y = np.arange(len(tracks))
    h = 0.36
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ax.barh(y - h / 2, u_r, height=h, color=NAVY, label="UniPPI-v1.0 (Zero-Shot, 95% CI)")
    ax.errorbar(
        u_r, y - h / 2, xerr=[u_r - u_lo, u_hi - u_r],
        fmt="none", ecolor="#0F172A", elinewidth=1.2, capsize=3,
    )
    ax.barh(y + h / 2, b_r, height=h, color=SLATE, label="Published / Geometric Baseline")
    ax.set_yticks(y)
    ax.set_yticklabels(tracks, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Pearson Correlation (r) with Experimental ΔG", fontweight="bold")
    ax.set_xlim(0, 0.85)
    ax.grid(axis="x", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)
    for i in range(len(tracks)):
        ax.text(u_hi[i] + 0.015, i - h / 2, f"{u_r[i]:.3f} ({p_lbl[i]})",
                va="center", ha="left", fontsize=8.3, fontweight="bold", color=NAVY)
        ax.text(b_r[i] + 0.015, i + h / 2, f"{b_r[i]:.3f}",
                va="center", ha="left", fontsize=8.3, color="#475569")
    ax.legend(bbox_to_anchor=(0.5, 1.14), loc="lower center", ncol=2, frameon=False, fontsize=9)
    plt.tight_layout()
    path = os.path.join(out_dir, "fig1_benchmark_correlations.png")
    plt.savefig(path, bbox_inches="tight")
    plt.close()
    return path


def make_fig2_ligand_stratification(out_dir: str) -> str:
    """Fig 2: Track 3A protein-ligand stratified Pearson r and MAE."""
    subs = [
        "Pre-2016 Structures (N = 75)",
        "Non-Metalloproteins (N = 230)",
        "All Non-Covalent (N = 281)",
        "Post-2016 Unseen (N = 206)",
        "Fragments <20 Heavy (N = 70)",
        "Metalloproteins (N = 51)",
        "Drug-like 20-35 Heavy (N = 160)",
        "Large >35 Heavy (N = 51)",
    ]
    s_r = [0.6725, 0.6096, 0.5786, 0.5426, 0.5386, 0.3724, 0.3683, 0.1883]
    s_mae = [1.99, 2.14, 2.20, 2.28, 1.88, 2.49, 2.22, 2.58]
    colors = [NAVY if v >= 0.50 else (TEAL if v >= 0.35 else CORAL) for v in s_r]

    y = np.arange(len(subs))
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ax.barh(y, s_r, height=0.62, color=colors)
    ax.set_yticks(y)
    ax.set_yticklabels(subs, fontsize=8.8)
    ax.invert_yaxis()
    ax.set_xlabel("Pearson Correlation (r) with Experimental Ligand ΔG", fontweight="bold")
    ax.set_xlim(0, 0.90)
    ax.grid(axis="x", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)
    for i, (rv, mv) in enumerate(zip(s_r, s_mae)):
        ax.text(rv + 0.015, i, f"r = {rv:.3f} (MAE {mv:.2f} kcal/mol)",
                va="center", ha="left", fontsize=8.3, color="#1F2933")
    plt.tight_layout()
    path = os.path.join(out_dir, "fig2_ligand_stratification.png")
    plt.savefig(path, bbox_inches="tight")
    plt.close()
    return path


def make_fig3_crystal_operating_curve(out_dir: str) -> str:
    """Fig 3: Track 4A crystal-packing vs biological dimer operating curve."""
    thresh = np.array([0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80])
    sens = np.array([0.9663, 0.9551, 0.9438, 0.9213, 0.8876, 0.8315, 0.7303]) * 100
    spec = np.array([0.5269, 0.6129, 0.6774, 0.7742, 0.8495, 0.8710, 0.9570]) * 100
    bacc = np.array([0.7466, 0.7840, 0.8106, 0.8478, 0.8686, 0.8512, 0.8437]) * 100

    fig, ax = plt.subplots(figsize=(6.5, 3.6))
    ax.plot(thresh, sens, marker="o", linewidth=2.0, color=NAVY, label="Sensitivity (Bio Dimers, N = 89)")
    ax.plot(thresh, spec, marker="s", linewidth=2.0, color=CORAL, label="Specificity (Crystal Monomers, N = 93)")
    ax.plot(thresh, bacc, marker="^", linewidth=2.2, linestyle="--", color=TEAL, label="Balanced Accuracy (Peak: 86.9% at 0.70)")
    ax.axvline(0.70, color=AMBER, linestyle=":", linewidth=1.6)
    ax.annotate(
        "Mode C Crystal Cutoff\nUIS = 0.70 (Sens 88.8%, Spec 85.0%)",
        xy=(0.70, 86.86), xytext=(0.615, 51.0),
        arrowprops=dict(arrowstyle="->", color=AMBER, lw=1.3),
        fontsize=8.3, fontweight="bold", color="#7C4A03",
        bbox=dict(boxstyle="round,pad=0.3", fc="#FFFBEB", ec=AMBER, lw=0.8),
    )
    ax.set_xlabel("Frozen UIS Decision Threshold", fontweight="bold")
    ax.set_ylabel("Classification Rate (%)", fontweight="bold")
    ax.set_xlim(0.48, 0.82)
    ax.set_ylim(45, 103)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(bbox_to_anchor=(0.5, 1.15), loc="lower center", ncol=2, frameon=False, fontsize=8.5)
    plt.tight_layout()
    path = os.path.join(out_dir, "fig3_crystal_operating_curve.png")
    plt.savefig(path, bbox_inches="tight")
    plt.close()
    return path


def make_fig4_uis_recall(out_dir: str) -> str:
    """Fig 4: Cross-modality UIS detection recall at 0.50 vs 0.70."""
    cats = [
        "PPI: SKEMPI\n(N = 345)",
        "PPI: Post-11\n(N = 91)",
        "Protein-DNA\n(N = 624)",
        "Ligands\n(N = 281)",
        "Protein-RNA\n(N = 276)",
        "Ternary Glues\n(N = 8)",
    ]
    rec50 = [96.81, 93.41, 88.14, 86.48, 83.70, 100.0]
    rec70 = [78.55, 75.82, 71.63, 50.53, 63.04, 100.0]

    x = np.arange(len(cats))
    w = 0.36
    fig, ax = plt.subplots(figsize=(6.5, 3.5))
    ax.bar(x - w / 2, rec50, width=w, color=NAVY, label="UIS >= 0.50 (General Cutoff)")
    ax.bar(x + w / 2, rec70, width=w, color=TEAL, label="UIS >= 0.70 (Mode C Crystal Cutoff)")
    ax.set_xticks(x)
    ax.set_xticklabels(cats, fontsize=8.5)
    ax.set_ylabel("True-Complex Recall (%)", fontweight="bold")
    ax.set_ylim(0, 116)
    ax.grid(axis="y", linestyle="--", alpha=0.35)
    ax.set_axisbelow(True)
    for i, (r5, r7) in enumerate(zip(rec50, rec70)):
        lbl5 = "100%" if r5 == 100.0 else f"{r5:.1f}%"
        lbl7 = "100%" if r7 == 100.0 else f"{r7:.1f}%"
        ax.text(i - w / 2, r5 + 1.8, lbl5, ha="center", va="bottom", fontsize=7.8, fontweight="bold", color=NAVY)
        ax.text(i + w / 2, r7 + 1.8, lbl7, ha="center", va="bottom", fontsize=7.8, color=TEAL)
    ax.legend(bbox_to_anchor=(0.5, 1.13), loc="lower center", ncol=2, frameon=False, fontsize=9)
    plt.tight_layout()
    path = os.path.join(out_dir, "fig4_uis_recall_and_glues.png")
    plt.savefig(path, bbox_inches="tight")
    plt.close()
    return path


def make_fig5_case_studies(out_dir: str) -> str:
    """Fig 5: Verified live multi-modal case-study UIS & ΔG_uni profile."""
    cases = [
        "4OO8: Cas9-sgRNA/DNA (D-E+F)",
        "5ZC9: eIF4A1-ANP (Ligand)",
        "1EMA: GFP-CRO66 (Covalent)",
        "1N8Z: Fab-HER2 (A+B:C)",
        "5ZC9: eIF4A1-RNA (A-B)",
        "1YCR: MDM2-p53 (A-B)",
        "1M17: EGFR-Erlotinib (AQ4)",
        "1TUP: p53-dsDNA (B-E+F)",
    ]
    uis_vals = [0.999, 0.905, 0.844, 0.805, 0.799, 0.737, 0.696, 0.512]
    dg_vals = [-14.40, -11.70, -9.53, -10.22, -10.87, -9.62, -7.57, -6.09]
    bar_cols = [PURPLE, TEAL, AMBER, NAVY, PURPLE, NAVY, TEAL, PURPLE]

    y = np.arange(len(cases))
    fig, ax = plt.subplots(figsize=(6.5, 3.8))
    ax.barh(y, uis_vals, height=0.62, color=bar_cols)
    ax.axvline(0.50, color="#64748B", linestyle="--", linewidth=1.1, label="General UIS = 0.50")
    ax.axvline(0.70, color=AMBER, linestyle=":", linewidth=1.3, label="Mode C Crystal UIS = 0.70")
    ax.set_yticks(y)
    ax.set_yticklabels(cases, fontsize=8.6)
    ax.invert_yaxis()
    ax.set_xlabel("Frozen Unified Interaction Score (UIS)", fontweight="bold")
    ax.set_xlim(0, 1.32)
    ax.grid(axis="x", linestyle="--", alpha=0.3)
    ax.set_axisbelow(True)
    for i, (u, dg) in enumerate(zip(uis_vals, dg_vals)):
        ax.text(u + 0.018, i, f"UIS {u:.3f} ({dg:.2f} kcal/mol)",
                va="center", ha="left", fontsize=8.1, color="#1F2933")
    ax.legend(bbox_to_anchor=(0.5, 1.13), loc="lower center", ncol=2, frameon=False, fontsize=8.8)
    plt.tight_layout()
    path = os.path.join(out_dir, "fig5_multimodal_case_studies.png")
    plt.savefig(path, bbox_inches="tight")
    plt.close()
    return path


def make_optional_csv_scatters(out_dir: str) -> None:
    """If run inside the local repo with benchmarks/, also plot raw ΔG scatter plots."""
    try:
        import pandas as pd
    except ImportError:
        return
    targets = [
        ("benchmarks/track1_ppi/track1_skempi_wt_results.csv", "figS1_skempi_scatter.png", "SKEMPI 2.0 WT PPI (N=345)"),
        ("benchmarks/track3_ligand/track3a_ligand_results.csv", "figS2_ligand_scatter.png", "RCSB Protein-Ligand (N=281)"),
    ]
    for csv_path, png_name, title in targets:
        if not os.path.isfile(csv_path):
            continue
        df = pd.read_csv(csv_path)
        exp_col = next((c for c in df.columns if "exp" in c.lower() and "dg" in c.lower()), None)
        pred_col = next((c for c in df.columns if ("dg_uni" in c.lower() or "pred" in c.lower()) and "dg" in c.lower()), None)
        if not exp_col or not pred_col:
            continue
        sub = df[[exp_col, pred_col]].dropna()
        fig, ax = plt.subplots(figsize=(5.2, 4.6))
        ax.scatter(sub[exp_col], sub[pred_col], s=18, alpha=0.65, color=NAVY, edgecolors="none")
        lo = min(sub[exp_col].min(), sub[pred_col].min()) - 0.5
        hi = max(sub[exp_col].max(), sub[pred_col].max()) + 0.5
        ax.plot([lo, hi], [lo, hi], linestyle="--", color=SLATE, linewidth=1.2)
        ax.set_xlabel("Experimental ΔG (kcal/mol)", fontweight="bold")
        ax.set_ylabel("Model-Derived ΔG_uni (kcal/mol)", fontweight="bold")
        ax.set_title(title, fontweight="bold")
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, png_name), bbox_inches="tight")
        plt.close()


def main() -> None:
    parser = argparse.ArgumentParser(description="Generate UniPPI-OWL manuscript figures.")
    parser.add_argument("--out", default="figures", help="Output directory for 300-DPI PNGs.")
    args = parser.parse_args()
    os.makedirs(args.out, exist_ok=True)
    configure_style()
    paths = [
        make_fig1_benchmark_correlations(args.out),
        make_fig2_ligand_stratification(args.out),
        make_fig3_crystal_operating_curve(args.out),
        make_fig4_uis_recall(args.out),
        make_fig5_case_studies(args.out),
    ]
    make_optional_csv_scatters(args.out)
    for p in paths:
        print("Saved:", p)


if __name__ == "__main__":
    main()