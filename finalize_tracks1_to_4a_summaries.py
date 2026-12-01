#!/usr/bin/env python3
"""
Consolidate leak-free, publication-grade Phase 2 statistics across Tracks 1, 2A, 2B, 3A, 3B, and 4A
on frozen Model UniPPI-v1.0 (Python 3.14 forkserver-safe; zero score retuning).
"""
import collections, concurrent.futures, csv, json, math, os, random, subprocess, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "benchmarks" / "track4_decoys"))
import run_track4a_crystal_specificity as t4a

def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    vx = sum((a - mx) ** 2 for a in x)
    vy = sum((b - my) ** 2 for b in y)
    return sum((a - mx) * (b - my) for a, b in zip(x, y)) / math.sqrt(vx * vy) if vx > 0 and vy > 0 else float("nan")

def spearman(x, y):
    def _rank(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        i = 0
        while i < len(v):
            j = i
            while j + 1 < len(v) and v[order[j + 1]] == v[order[i]]:
                j += 1
            avg = 0.5 * (i + j) + 1.0
            for k in range(i, j + 1):
                r[order[k]] = avg
            i = j + 1
        return r
    return pearson(_rank(x), _rank(y))

def bootstrap_metrics(ye, yp, yb=None, clusts=None, n_boot=2000, seed=42):
    rng = random.Random(seed)
    n = len(ye)
    r0, rho0 = pearson(ye, yp), spearman(ye, yp)
    rmse0 = math.sqrt(sum((p - e) ** 2 for p, e in zip(yp, ye)) / n)
    mae0 = sum(abs(p - e) for p, e in zip(yp, ye)) / n
    bias0 = sum(p - e for p, e in zip(yp, ye)) / n
    if clusts is not None:
        by_c = collections.defaultdict(list)
        for i, c in enumerate(clusts):
            by_c[c].append(i)
        keys = list(by_c.keys())
        nc = len(keys)
    rs, rmses, ds = [], [], []
    for _ in range(n_boot):
        if clusts is None:
            idx = [rng.randrange(n) for _ in range(n)]
        else:
            idx = []
            for _ in range(nc):
                idx.extend(by_c[keys[rng.randrange(nc)]])
        ya = [ye[i] for i in idx]
        pa = [yp[i] for i in idx]
        r_i = pearson(ya, pa)
        if not math.isnan(r_i):
            rs.append(r_i)
            rmses.append(math.sqrt(sum((p - e) ** 2 for p, e in zip(pa, ya)) / len(ya)))
            if yb is not None:
                rb_i = pearson(ya, [yb[i] for i in idx])
                if not math.isnan(rb_i):
                    ds.append(r_i - rb_i)
    rs.sort()
    rmses.sort()
    out = {
        "n": n, "r": round(r0, 4), "r_ci95": [round(rs[int(0.025 * len(rs))], 4), round(rs[int(0.975 * len(rs))], 4)],
        "rho": round(rho0, 4), "rmse": round(rmse0, 3),
        "rmse_ci95": [round(rmses[int(0.025 * len(rmses))], 3), round(rmses[int(0.975 * len(rmses))], 3)],
        "mae": round(mae0, 3), "bias": round(bias0, 3),
    }
    if yb is not None and ds:
        ds.sort()
        rb0 = pearson(ye, yb)
        p_two = min(1.0, 2.0 * min(sum(d <= 0 for d in ds) / len(ds), sum(d >= 0 for d in ds) / len(ds)))
        out["baseline_r"] = round(rb0, 4)
        out["delta_r"] = round(r0 - rb0, 4)
        out["delta_r_ci95"] = [round(ds[int(0.025 * len(ds))], 4), round(ds[int(0.975 * len(ds))], 4)]
        out["p_two"] = round(p_two, 4)
    return out

def main():
    sha = subprocess.check_output(["git", "rev-parse", "--short", "HEAD"], cwd=ROOT, text=True).strip()
    print(f"[INIT] Consolidating Tracks 1-4A on frozen SHA {sha}...")

    # 1. TRACK 1: SKEMPI 2.0 WT (N=345 + Post-2011 N=91 + disjoint classes + -wBSA + UIS recall)
    t1_rows = list(csv.DictReader(open(ROOT / "benchmarks/track1_ppi/track1_skempi_wt_results.csv", encoding="utf-8")))
    post11 = [r for r in t1_rows if "post" in r["split_temporal"].lower() or int(r["deposit_year"]) >= 2011]
    disjoint_classes = collections.Counter(r["hold_out_type"] for r in t1_rows)
    assert sum(disjoint_classes.values()) == len(t1_rows) == 345

    def _t1_block(rows):
        ye = [float(r["dG_exp_kcal"]) for r in rows]
        du = [float(r["dG_uni_kcal"]) for r in rows]
        dp = [float(r["dG_phys_kcal"]) for r in rows]
        pr = [float(r["dG_prodigy_kcal"]) for r in rows]
        nwb = [-float(r["wBSA_A2"]) for r in rows]
        return {
            "n": len(rows),
            "uis_recall_050": round(sum(float(r["UIS"]) >= 0.50 for r in rows) / len(rows), 4),
            "uis_recall_070": round(sum(float(r["UIS"]) >= 0.70 for r in rows) / len(rows), 4),
            "dG_uni_vs_prodigy": bootstrap_metrics(ye, du, pr),
            "dG_phys_vs_prodigy": bootstrap_metrics(ye, dp, pr),
            "dG_uni_vs_wbsa": bootstrap_metrics(ye, du, nwb),
            "dG_phys_vs_wbsa": bootstrap_metrics(ye, dp, nwb),
        }

    t1_summary = {
        "git_sha": sha, "n_total": len(t1_rows),
        "disjoint_class_counts": dict(disjoint_classes),
        "all_skempi_wt": _t1_block(t1_rows),
        "post_2011_unseen": _t1_block(post11),
    }
    (ROOT / "benchmarks/track1_ppi/track1_skempi_wt_summary.json").write_text(json.dumps(t1_summary, indent=2), encoding="utf-8")
    print(f"[TRACK 1 LOCKED] N=345 (Post-2011 N={len(post11)}) | classes sum={sum(disjoint_classes.values())} | Recall@0.50={100*t1_summary['all_skempi_wt']['uis_recall_050']:.1f}% | dG_uni vs -wBSA p={t1_summary['all_skempi_wt']['dG_uni_vs_wbsa']['p_two']:.4f}")

    # 2. TRACK 2: ProNAB DNA & RNA (cluster-bootstrap + P=1 vs P>=2 stoichiometry)
    for mod, res_name, sum_name in [
        ("DNA", "track2_pronab_dna_results.csv", "track2_pronab_dna_summary.json"),
        ("RNA", "track2_pronab_rna_results.csv", "track2_pronab_rna_summary.json"),
    ]:
        rows = list(csv.DictReader(open(ROOT / "benchmarks/track2_rna" / res_name, encoding="utf-8")))
        ye = [float(r["dG_exp_kcal"]) for r in rows]
        yp = [float(r["dG_pred_kcal"]) for r in rows]
        nwb = [-float(r["wBSA_A2"]) for r in rows]
        cl = [(r["protein_name"] or r["pdb_id"]).strip() for r in rows]
        p1 = [r for r in rows if int(float(r["n_prot_chains"])) == 1]
        p2 = [r for r in rows if int(float(r["n_prot_chains"])) >= 2]
        s_out = {
            "git_sha": sha, "modality": mod, "n_unique_protein_clusters": len(set(cl)),
            "overall_row_boot": bootstrap_metrics(ye, yp, nwb, clusts=None),
            "overall_cluster_boot": bootstrap_metrics(ye, yp, nwb, clusts=cl),
            "uis_recall_050": round(sum(float(r["UIS"]) >= 0.50 for r in rows) / len(rows), 4),
            "uis_recall_070": round(sum(float(r["UIS"]) >= 0.70 for r in rows) / len(rows), 4),
            "monomer_P1_cluster_boot": bootstrap_metrics(
                [float(r["dG_exp_kcal"]) for r in p1], [float(r["dG_pred_kcal"]) for r in p1],
                [-float(r["wBSA_A2"]) for r in p1], clusts=[(r["protein_name"] or r["pdb_id"]).strip() for r in p1]
            ),
            "oligomer_Pge2_row_boot": bootstrap_metrics(
                [float(r["dG_exp_kcal"]) for r in p2], [float(r["dG_pred_kcal"]) for r in p2],
                [-float(r["wBSA_A2"]) for r in p2], clusts=None
            ),
        }
        (ROOT / "benchmarks/track2_rna" / sum_name).write_text(json.dumps(s_out, indent=2), encoding="utf-8")
        print(f"[TRACK 2 {mod} LOCKED] N={len(rows)} ({len(set(cl))} clusters) | r={s_out['overall_cluster_boot']['r']:+.4f} {s_out['overall_cluster_boot']['r_ci95']} (p_cl vs -wBSA={s_out['overall_cluster_boot']['p_two']:.4f}) | P=1 (N={len(p1)}) r={s_out['monomer_P1_cluster_boot']['r']:+.4f}")

    # 3. TRACK 3A: Small Molecules (EXACT non-covalent filter covalent_bonds == 0 -> N=281 + 1 cov + 3 skip = 285)
    t3_all = list(csv.DictReader(open(ROOT / "benchmarks/track3_ligand/track3a_ligand_results.csv", encoding="utf-8")))
    t3_cov = [r for r in t3_all if int(float(r.get("covalent_bonds", 0))) > 0]
    t3_rows = [r for r in t3_all if int(float(r.get("covalent_bonds", 0))) == 0]
    ye3 = [float(r["dG_exp_kcal"]) for r in t3_rows]
    yp3 = [float(r["dG_lig_pred"]) for r in t3_rows]
    nwb3 = [-float(r["wBSA_A2"]) for r in t3_rows]
    nh3 = [-float(r["n_heavy"]) for r in t3_rows]
    cl3 = [(r["target_uniprot"] or r["pdb_id"]).strip() for r in t3_rows]
    non_met = [r for r in t3_rows if r["has_pocket_metal"].lower() in ("false", "0", "")]
    met = [r for r in t3_rows if r["has_pocket_metal"].lower() not in ("false", "0", "")]
    t3_summary = {
        "git_sha": sha, "n_curated": 285, "n_non_covalent": len(t3_rows), "n_covalent_excluded": len(t3_cov),
        "covalent_ids": [f"{r['pdb_id']}_{r['comp_id']}" for r in t3_cov],
        "n_unique_uniprot_clusters": len(set(cl3)),
        "overall_row_boot": bootstrap_metrics(ye3, yp3, nwb3, clusts=None),
        "overall_cluster_boot": bootstrap_metrics(ye3, yp3, nwb3, clusts=cl3),
        "vs_nheavy_row_boot": bootstrap_metrics(ye3, yp3, nh3, clusts=None),
        "vs_nheavy_cluster_boot": bootstrap_metrics(ye3, yp3, nh3, clusts=cl3),
        "non_metallo_row_boot": bootstrap_metrics([float(r["dG_exp_kcal"]) for r in non_met], [float(r["dG_lig_pred"]) for r in non_met]),
        "metallo_row_boot": bootstrap_metrics([float(r["dG_exp_kcal"]) for r in met], [float(r["dG_lig_pred"]) for r in met]),
        "uis_recall_050": round(sum(float(r["UIS"]) >= 0.50 for r in t3_rows) / len(t3_rows), 4),
        "uis_recall_070": round(sum(float(r["UIS"]) >= 0.70 for r in t3_rows) / len(t3_rows), 4),
        "unmodeled_or_prep_filtered": ["2VUK_P83", "4HT2_V50", "7LD9_XU7"],
    }
    (ROOT / "benchmarks/track3_ligand/track3a_ligand_summary.json").write_text(json.dumps(t3_summary, indent=2), encoding="utf-8")
    print(f"[TRACK 3A LOCKED] N={len(t3_rows)} non-cov (+{len(t3_cov)} cov +3 skip = 285) | r={t3_summary['overall_cluster_boot']['r']:+.4f} {t3_summary['overall_cluster_boot']['r_ci95']} | Non-metallo (N={len(non_met)}) r={t3_summary['non_metallo_row_boot']['r']:+.4f} | Metallo (N={len(met)}) r={t3_summary['metallo_row_boot']['r']:+.4f}")

    # 4. TRACK 4A: Full Cohort Evaluation (all cached Author+PISA bio-dimers vs crystal-monomers, N~182)
    cur4 = list(csv.DictReader(open(ROOT / "benchmarks/track4_decoys/track4a_crystal_vs_bio_curated.csv", encoding="utf-8")))
    n_workers = min(os.cpu_count() or 4, 7)
    print(f"[TRACK 4A] Scoring full curated cohort ({len(cur4)} cached mmCIFs, {n_workers} workers)...")
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
        raw4 = list(ex.map(t4a.score_one_structure, cur4))
    full4 = [r for r in raw4 if r and r["status"] == "OK"]
    pos4 = [r for r in full4 if r["label"] == 1]
    neg4 = [r for r in full4 if r["label"] == 0]
    with open(ROOT / "benchmarks/track4_decoys/track4a_crystal_vs_bio_full_results.csv", "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(full4[0].keys()))
        w.writeheader()
        w.writerows(full4)

    ly4 = [r["label"] for r in full4]
    auc_uis = t4a.compute_auroc(ly4, [r["UIS"] for r in full4])
    ci_uis = t4a.bootstrap_auroc_ci(ly4, [r["UIS"] for r in full4])
    auc_old = t4a.compute_auroc(ly4, [r["UIS_old_sigma_cf"] for r in full4])
    auc_bsa = t4a.compute_auroc(ly4, [r["BSA_A2"] for r in full4])
    ci_bsa = t4a.bootstrap_auroc_ci(ly4, [r["BSA_A2"] for r in full4])

    op_curve = {}
    for cut in (0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80):
        sn = sum(r["UIS"] >= cut for r in pos4) / len(pos4)
        sp = sum(r["UIS"] < cut for r in neg4) / len(neg4)
        sn_o = sum(r["UIS_old_sigma_cf"] >= cut for r in pos4) / len(pos4)
        sp_o = sum(r["UIS_old_sigma_cf"] < cut for r in neg4) / len(neg4)
        op_curve[f"{cut:.2f}"] = {
            "frozen_sens": round(sn, 4), "frozen_spec": round(sp, 4), "frozen_bal_acc": round(0.5 * (sn + sp), 4),
            "old5_sens": round(sn_o, 4), "old5_spec": round(sp_o, 4), "old5_bal_acc": round(0.5 * (sn_o + sp_o), 4),
        }

    hard_strat = {}
    for bsa_cut in (400, 600, 800):
        sub = [r for r in neg4 if r["BSA_A2"] >= bsa_cut]
        if sub:
            hard_strat[f"bsa_ge_{bsa_cut}"] = {
                "n": len(sub),
                "spec_050": round(sum(r["UIS"] < 0.50 for r in sub) / len(sub), 4),
                "spec_070": round(sum(r["UIS"] < 0.70 for r in sub) / len(sub), 4),
            }

    t4a_sum = {
        "git_sha": sha, "n_bio_dimers": len(pos4), "n_crystal_monomers": len(neg4), "n_total": len(full4),
        "auroc_uis": round(auc_uis, 4), "auroc_uis_ci95": [round(ci_uis[0], 4), round(ci_uis[1], 4)],
        "auroc_old_sigma_cf": round(auc_old, 4),
        "auroc_bsa": round(auc_bsa, 4), "auroc_bsa_ci95": [round(ci_bsa[0], 4), round(ci_bsa[1], 4)],
        "operating_curve": op_curve,
        "hard_crystal_stratification": hard_strat,
    }
    (ROOT / "benchmarks/track4_decoys/track4a_crystal_vs_bio_summary.json").write_text(json.dumps(t4a_sum, indent=2), encoding="utf-8")
    print(f"[TRACK 4A FULL LOCKED] N={len(full4)} ({len(pos4)} bio vs {len(neg4)} mono)")
    print(f"  AUROC: UIS={auc_uis:.4f} {t4a_sum['auroc_uis_ci95']} | BSA_A2={auc_bsa:.4f} {t4a_sum['auroc_bsa_ci95']}")
    print(f"  @0.50 Frozen: Sens={100*op_curve['0.50']['frozen_sens']:.1f}% Spec={100*op_curve['0.50']['frozen_spec']:.1f}% BalAcc={100*op_curve['0.50']['frozen_bal_acc']:.1f}% | Old(-5.0): Sens={100*op_curve['0.50']['old5_sens']:.1f}% Spec={100*op_curve['0.50']['old5_spec']:.1f}% BalAcc={100*op_curve['0.50']['old5_bal_acc']:.1f}%")
    print(f"  @0.70 Frozen: Sens={100*op_curve['0.70']['frozen_sens']:.1f}% Spec={100*op_curve['0.70']['frozen_spec']:.1f}% BalAcc={100*op_curve['0.70']['frozen_bal_acc']:.1f}%")
    print(f"  Hard Crystal BSA>=800 (N={hard_strat['bsa_ge_800']['n']}): Spec@0.50={100*hard_strat['bsa_ge_800']['spec_050']:.1f}% | Spec@0.70={100*hard_strat['bsa_ge_800']['spec_070']:.1f}%")

if __name__ == "__main__":
    main()
