#!/usr/bin/env python3
"""
Phase 2 — Track 3A: Zero-Shot Small-Molecule Protein-Ligand Benchmark (RCSB Curated N=285)
+ Expanded Track 3B Multi-Chain Non-Glue Specificity Audit.

1. Audits Track 3B CSV for any multi-glue/cofactor false hits.
2. Queries RCSB Search v2 + GraphQL API for high-resolution (<= 2.2 A) protein-ligand
   complexes with exact equilibrium Kd/Ki (BindingDB / Binding MOAD / PDBbind),
   capped at max 5 ligands per UniProt target (CASF-2016 structure) -> N=285.
3. Isolates exact assayed comp_id ligand (highest-contact copy) + contacting protein chains
   -> binary A-L PDB (preserving ligand atom names, flagging pocket metals <= 3.5 A).
4. Scores all complexes with frozen unippi_cli.py (1-complex fail-fast preflight, parallel).
5. Reports:
     - Scoring Power (r, rho, RMSE, MAE, Bias + 10k-bootstrap 95% CIs)
     - Paired Δr vs Raw -wBSA AND vs Heavy-Atom Count (-N_heavy)
     - Within-Target Ranking Power (mean Spearman rho across targets with >= 3 ligands)
     - Stratifications: Pre-2016 vs Post-2016, Fragment vs Drug-like vs Large, Metal vs Non-Metal
     - Single-channel correlations & E_raw_lig tanh-saturation check
     - Expanded Track 3B Multi-Chain Non-Glue Specificity Test (8 real multi-chain raw .cif files)
"""
import csv
import glob
import gzip
import json
import math
import os
import re
import subprocess
import sys
import tempfile
import time
import urllib.request
from concurrent.futures import ProcessPoolExecutor, ThreadPoolExecutor, as_completed
from pathlib import Path
import numpy as np

ROOT_DIR = Path(__file__).resolve().parents[2]
CLI_PATH = ROOT_DIR / "unippi_cli.py"
WORK_DIR = Path(__file__).resolve().parent
RAW_DIR = WORK_DIR / "raw_cifs"
PREP_DIR = WORK_DIR / "prepared_pdbs"
CACHE_DIR = WORK_DIR / "cache"
CURATED_CSV = WORK_DIR / "track3a_rcsb_ligands_curated.csv"
SCORES_CACHE = CACHE_DIR / "unippi_v10_ligand_scores.json"
OUT_CSV = WORK_DIR / "track3a_ligand_results.csv"
OUT_SUMMARY = WORK_DIR / "track3a_ligand_summary.json"

for d in [RAW_DIR, PREP_DIR, CACHE_DIR]:
    d.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "UniPPI-OWL-Benchmark/1.0", "Content-Type": "application/json"}
R_GAS_KCAL = 1.98720425864083e-3
TEMP_STD = 298.15
CHAIN_GAP = 100
TARGET_N = 285
MAX_PER_TARGET = 5
MIN_HEAVY = 10
MAX_HEAVY = 65
N_BOOT = 10000
BOOT_SEED = 42

STANDARD_AA = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
    "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL",
    "SEP","TPO","PTR","MSE","CSO","HIP","HID","HIE","MLY","M3L","ALY","HYP",
}
BUFFER_OR_COFACTOR_SKIP = {
    "HOH","WAT","DOD","GOL","EDO","PEG","PGE","PG4","1PE","P6G","MPD","SO4","PO4","CL","NA","K",
    "ACT","ACY","DMS","MES","TRS","CIT","FMT","NO3","BR","IOD","IPA","EOH","BU1","BME","NH4",
    "CAC","IMD","EPE","HEP","TAR","TLA","SUC","MLI","NAG","NDG","MAN","BMA","FUC","GAL","GLC",
    "BGC","SIA","HEM","HEC","FAD","FMN","NAD","NAP","NDP","NAI","SAH","SAM","ATP","ADP","AMP",
    "GTP","GDP","GMP","ANP","GNP","COA","PLP","TPP","MG","ZN","CA","MN","FE","CU","CO","NI",
}
CATALYTIC_METALS = {"MG","ZN","MN","CA","FE","CU","CO","NI"}
UNIT_TO_MOLAR = {"M": 1.0, "mM": 1e-3, "uM": 1e-6, "µM": 1e-6, "nM": 1e-9, "pM": 1e-12, "fM": 1e-15}


# ---------------------------------------------------------------------------
# Step 0: Audit Track 3B CSV for Hidden Multi-Glue False Calls
# ---------------------------------------------------------------------------
def audit_track3b_csv():
    p = WORK_DIR / "track3b_ternary_glues_results.csv"
    if not p.exists():
        return
    rows = list(csv.DictReader(open(p, encoding="utf-8")))
    print("========================================================================================")
    print("0. TRACK 3B INTERNAL AUDIT (Checking n_glues_detected for Bystander Cofactor False Hits)")
    print("========================================================================================")
    for r in rows:
        flag = "  [NOTE: >1 glue called — inspect bystander]" if int(r["n_glues_detected"]) > 1 else ""
        print(f"  {r['pdb_id']} | n_glues={r['n_glues_detected']} | n_metal_br={r['n_metal_bridges']} | pair={r['selected_pair']:<16} | UIS={float(r['UIS']):.3f} | dG={float(r['dG_uni_kcal']):>6.2f}{flag}")


# ---------------------------------------------------------------------------
# Step 1: Curate N=285 High-Resolution Equilibrium Kd/Ki Protein-Ligand Set via RCSB API
# ---------------------------------------------------------------------------
def post_json(url: str, payload: dict, timeout: int = 45) -> dict:
    req = urllib.request.Request(url, data=json.dumps(payload).encode("utf-8"), headers=HEADERS, method="POST")
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return json.loads(resp.read().decode("utf-8"))


def query_rcsb_candidate_ids():
    """Fetches two balanced pools (high-res classic Pre-2016 + modern Post-2016) from RCSB Search v2."""
    def run_search(sort_by, direction, rows_n):
        q = {
            "query": {
                "type": "group",
                "logical_operator": "and",
                "nodes": [
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_binding_affinity.type", "operator": "in", "value": ["Kd", "Ki"]}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 2.2}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_protein", "operator": "greater_or_equal", "value": 1}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_RNA", "operator": "equals", "value": 0}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_DNA", "operator": "equals", "value": 0}},
                    {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.nonpolymer_entity_count", "operator": "greater_or_equal", "value": 1}},
                ],
            },
            "return_type": "entry",
            "request_options": {
                "paginate": {"start": 0, "rows": rows_n},
                "sort": [{"sort_by": sort_by, "direction": direction}],
            },
        }
        res = post_json("https://search.rcsb.org/rcsbsearch/v2/query", q, timeout=45)
        return [x["identifier"].upper() for x in res.get("result_set", [])]

    ids_res = run_search("rcsb_entry_info.resolution_combined", "asc", 900)
    ids_new = run_search("rcsb_accession_info.deposit_date", "desc", 900)
    combined = []
    seen = set()
    # Interleave classic high-res and modern post-2016 IDs
    for i in range(max(len(ids_res), len(ids_new))):
        for lst in (ids_res, ids_new):
            if i < len(lst) and lst[i] not in seen:
                seen.add(lst[i])
                combined.append(lst[i])
    return combined


def fetch_graphql_metadata(pdb_ids):
    gql = """
    query ($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        rcsb_accession_info { deposit_date }
        rcsb_entry_info { resolution_combined polymer_entity_count_protein }
        rcsb_binding_affinity { comp_id type value unit symbol provenance_code }
        polymer_entities {
          rcsb_polymer_entity { pdbx_description }
          rcsb_polymer_entity_container_identifiers { uniprot_ids }
        }
        nonpolymer_entities {
          nonpolymer_comp {
            chem_comp { id formula_weight }
            rcsb_chem_comp_info { atom_count_heavy }
          }
        }
      }
    }
    """
    out = []
    for i in range(0, len(pdb_ids), 100):
        batch = pdb_ids[i:i + 100]
        res = post_json("https://data.rcsb.org/graphql", {"query": gql, "variables": {"ids": batch}}, timeout=45)
        out.extend(res.get("data", {}).get("entries") or [])
    return out


def ensure_curated_dataset():
    if CURATED_CSV.exists() and CURATED_CSV.stat().st_size > 2000:
        rows = list(csv.DictReader(open(CURATED_CSV, encoding="utf-8")))
        print(f"[CACHE] Loaded {len(rows)} curated Track 3A complexes from {CURATED_CSV.name}")
        return rows

    print("\n========================================================================================")
    print("1. CURATING TRACK 3A HIGH-RESOLUTION EQUILIBRIUM Kd/Ki DATASET VIA RCSB SEARCH + GRAPHQL")
    print("========================================================================================")
    cand_ids = query_rcsb_candidate_ids()
    print(f"  [RCSB] Retrieved {len(cand_ids)} candidate PDB IDs (<= 2.2 A, protein-only, Kd/Ki).")
    entries_raw = fetch_graphql_metadata(cand_ids)
    print(f"  [RCSB] Fetched GraphQL metadata for {len(entries_raw)} entries.")

    valid_pool = []
    for ent in entries_raw:
        if not ent:
            continue
        pid = (ent.get("rcsb_id") or "").upper()
        dep = (ent.get("rcsb_accession_info") or {}).get("deposit_date") or ""
        yr = int(dep[:4]) if dep[:4].isdigit() else 0
        res_list = (ent.get("rcsb_entry_info") or {}).get("resolution_combined") or []
        res_a = float(res_list[0]) if res_list else 9.9
        n_prot_ent = int((ent.get("rcsb_entry_info") or {}).get("polymer_entity_count_protein") or 1)

        # Map nonpolymer comp_id -> heavy_atom_count & MW
        np_map = {}
        for npe in (ent.get("nonpolymer_entities") or []):
            nc = (npe or {}).get("nonpolymer_comp") or {}
            cid = ((nc.get("chem_comp") or {}).get("id") or "").upper()
            mw = float((nc.get("chem_comp") or {}).get("formula_weight") or 0.0)
            n_h = int((nc.get("rcsb_chem_comp_info") or {}).get("atom_count_heavy") or 0)
            if cid:
                np_map[cid] = (n_h, mw)

        # Primary UniProt target ID
        u_ids, p_desc = [], ""
        for pe in (ent.get("polymer_entities") or []):
            if not p_desc:
                p_desc = ((pe or {}).get("rcsb_polymer_entity") or {}).get("pdbx_description") or ""
            for uid in (((pe or {}).get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or []):
                if uid and uid not in u_ids:
                    u_ids.append(uid)
        target_id = u_ids[0] if u_ids else f"DESC_{re.sub(r'[^A-Za-z0-9]', '', p_desc)[:16]}"

        # Collect exact equilibrium Kd/Ki rows per valid drug-like comp_id
        aff_by_comp = {}
        for af in (ent.get("rcsb_binding_affinity") or []):
            if not af:
                continue
            atype = (af.get("type") or "").strip()
            sym = (af.get("symbol") or "=").strip()
            unit = (af.get("unit") or "").strip()
            prov = (af.get("provenance_code") or "").strip()
            cid = (af.get("comp_id") or "").strip().upper()
            val = af.get("value")
            if atype not in ("Kd", "Ki") or sym != "=" or unit not in UNIT_TO_MOLAR:
                continue
            if not cid or cid in STANDARD_AA or cid in BUFFER_OR_COFACTOR_SKIP or cid not in np_map:
                continue
            n_h, mw = np_map[cid]
            if not (MIN_HEAVY <= n_h <= MAX_HEAVY):
                continue
            try:
                kd_m = float(val) * UNIT_TO_MOLAR[unit]
            except (TypeError, ValueError):
                continue
            if not (1e-14 <= kd_m <= 1e-1):
                continue
            dg = R_GAS_KCAL * TEMP_STD * math.log(kd_m)
            if not (-18.5 <= dg <= -2.0):
                continue
            aff_by_comp.setdefault(cid, []).append((dg, kd_m, atype, prov))

        if not aff_by_comp:
            continue
        # Pick ligand with most affinity records (tie-break: largest drug heavy-atom count)
        best_cid = max(aff_by_comp.keys(), key=lambda c: (len(aff_by_comp[c]), np_map[c][0]))
        recs = aff_by_comp[best_cid]
        dgs = [x[0] for x in recs]
        # Skip entries with wild inter-lab disagreement (> 2.5 kcal/mol spread)
        if len(dgs) > 1 and (max(dgs) - min(dgs)) > 2.5:
            continue
        dg_med = float(np.median(dgs))
        kd_med = float(np.median([x[1] for x in recs]))
        n_h, mw = np_map[best_cid]
        valid_pool.append({
            "pdb_id": pid,
            "comp_id": best_cid,
            "target_uniprot": target_id,
            "protein_desc": p_desc[:55],
            "resolution_A": round(res_a, 2),
            "deposit_year": yr,
            "n_prot_entities": n_prot_ent,
            "aff_type": recs[0][2],
            "provenance": recs[0][3],
            "n_assays": len(dgs),
            "dG_exp_kcal": round(dg_med, 3),
            "Kd_nM_exp": round(kd_med * 1e9, 4),
            "n_heavy_atoms": n_h,
            "lig_mw": round(mw, 1),
        })

    # Deduplicate (target_uniprot, comp_id) pairs so identical drug-target complexes don't repeat
    seen_tc = set()
    dedup_pool = []
    for r in sorted(valid_pool, key=lambda x: (x["resolution_A"], -x["deposit_year"])):
        tc = (r["target_uniprot"], r["comp_id"])
        if tc not in seen_tc:
            seen_tc.add(tc)
            dedup_pool.append(r)

    # CASF-style balanced selection: prioritize multi-ligand targets (>=3 ligands, up to MAX_PER_TARGET=5
    # spread across their affinity range) for Ranking Power, then fill to TARGET_N with diverse targets
    by_target = {}
    for r in dedup_pool:
        by_target.setdefault(r["target_uniprot"], []).append(r)

    selected = []
    multi_targets = sorted([t for t, lst in by_target.items() if len(lst) >= 3], key=lambda t: len(by_target[t]), reverse=True)
    for t in multi_targets:
        lst = sorted(by_target[t], key=lambda x: x["dG_exp_kcal"])
        # Pick up to MAX_PER_TARGET evenly spaced across affinity range (maximizes ranking dynamic range)
        if len(lst) <= MAX_PER_TARGET:
            picks = lst
        else:
            idxs = np.linspace(0, len(lst) - 1, MAX_PER_TARGET, dtype=int)
            picks = [lst[k] for k in sorted(set(idxs))]
        selected.extend(picks)
        if len(selected) >= 200:
            break

    sel_pdbs = {r["pdb_id"] for r in selected}
    # Fill remaining slots up to TARGET_N with diverse 1-2 ligand targets (balanced Pre-2016 & Post-2016)
    singles = [r for r in dedup_pool if r["pdb_id"] not in sel_pdbs and r["target_uniprot"] not in set(multi_targets[:len(multi_targets)])]
    # Include remaining multi-targets not yet chosen too
    rem_pool = [r for r in dedup_pool if r["pdb_id"] not in sel_pdbs]
    target_cnt = {}
    for r in selected:
        target_cnt[r["target_uniprot"]] = target_cnt.get(r["target_uniprot"], 0) + 1
    for r in rem_pool:
        if len(selected) >= TARGET_N:
            break
        t = r["target_uniprot"]
        if target_cnt.get(t, 0) >= MAX_PER_TARGET:
            continue
        selected.append(r)
        target_cnt[t] = target_cnt.get(t, 0) + 1

    with open(CURATED_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(selected[0].keys()))
        w.writeheader()
        w.writerows(selected)

    n_clust3 = sum(1 for t, c in target_cnt.items() if c >= 3)
    n_post16 = sum(1 for r in selected if r["deposit_year"] >= 2016)
    dgs = [r["dG_exp_kcal"] for r in selected]
    print(f"  [CURATED] Selected N={len(selected)} unique complexes across {len(target_cnt)} UniProt targets ({n_clust3} clusters with >=3 ligands)")
    print(f"            Temporal split: Pre-2016={len(selected)-n_post16}, Post-2016={n_post16} | dG_exp=[{min(dgs):.2f}, {max(dgs):.2f}] (median {np.median(dgs):.2f})")
    return [dict((k, str(v)) for k, v in r.items()) for r in selected]


# ---------------------------------------------------------------------------
# Step 2: Download Biological-Assembly mmCIF & Isolate Exact (Protein A + Ligand L)
# ---------------------------------------------------------------------------
def fetch_cif(pdb_id: str):
    out_gz = RAW_DIR / f"{pdb_id}.cif.gz"
    if out_gz.exists() and out_gz.stat().st_size > 300:
        return pdb_id, True
    for url in [
        f"https://files.rcsb.org/download/{pdb_id}-assembly1.cif.gz",
        f"https://files.rcsb.org/download/{pdb_id}.cif.gz",
    ]:
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "UniPPI-OWL-Benchmark/1.0"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = resp.read()
            if len(data) > 300:
                out_gz.write_bytes(data)
                return pdb_id, True
        except Exception:
            continue
    return pdb_id, False


def tokenize_cif_line(line: str):
    tokens = []
    i, n = 0, len(line)
    while i < n:
        while i < n and line[i] <= " ":
            i += 1
        if i >= n:
            break
        ch = line[i]
        if ch == "'" or ch == '"':
            q = ch
            i += 1
            start = i
            while i < n and line[i] != q:
                i += 1
            tokens.append(line[start:i])
            i += 1
        else:
            start = i
            while i < n and line[i] > " ":
                i += 1
            tokens.append(line[start:i])
    return tokens


def prepare_ligand_complex(args):
    pdb_id, comp_id = args
    cif_gz = RAW_DIR / f"{pdb_id}.cif.gz"
    dst_cif = PREP_DIR / f"{pdb_id}_{comp_id}.cif"
    if not cif_gz.exists():
        return pdb_id, None, "missing_cif", {}
    try:
        text = gzip.decompress(cif_gz.read_bytes()).decode("utf-8", errors="replace")
    except Exception:
        return pdb_id, None, "corrupt_gz", {}

    method = "X-RAY DIFFRACTION"
    in_loop, headers, idx_map = False, [], {}
    chains_prot = {}
    lig_instances = {}
    metals = []
    seen = set()

    for raw_line in text.splitlines():
        s = raw_line.strip()
        if not s or s.startswith("#"):
            if in_loop and (chains_prot or lig_instances):
                in_loop = False
            continue
        if s.startswith("_exptl.method"):
            parts = s.split(None, 1)
            if len(parts) == 2 and parts[1] not in ("?", "."):
                method = parts[1].strip("'\"")
            continue
        if s == "loop_":
            in_loop, headers, idx_map = False, [], {}
            continue
        if s.startswith("_atom_site."):
            in_loop = True
            col = s.split(".", 1)[1].strip()
            idx_map[col] = len(headers)
            headers.append(col)
            continue
        if in_loop and headers:
            if s.startswith("_"):
                in_loop = False
                continue
            if not (s.startswith("ATOM") or s.startswith("HETATM")):
                continue
            toks = tokenize_cif_line(s)
            if len(toks) != len(headers):
                continue
            m_idx = idx_map.get("pdbx_PDB_model_num")
            if m_idx is not None and toks[m_idx] not in ("1", ".", "?"):
                continue
            alt_idx = idx_map.get("label_alt_id")
            if alt_idx is not None and toks[alt_idx] not in (".", "?", "A", "1"):
                continue
            el_idx = idx_map.get("type_symbol")
            el = toks[el_idx].upper() if el_idx is not None else ""
            if el in ("H", "D"):
                continue

            rname = toks[idx_map.get("label_comp_id", idx_map.get("auth_comp_id"))].upper()
            cid = toks[idx_map.get("label_asym_id", idx_map.get("auth_asym_id"))]
            seq_s = toks[idx_map.get("auth_seq_id", idx_map.get("label_seq_id"))]
            if seq_s in (".", "?"):
                seq_s = toks[idx_map.get("label_seq_id")] if "label_seq_id" in idx_map else "1"
            try:
                rseq = int(seq_s)
            except ValueError:
                rseq = 1
            ins_idx = idx_map.get("pdbx_PDB_ins_code")
            ins = toks[ins_idx][:1] if (ins_idx is not None and toks[ins_idx] not in (".", "?")) else ""
            aname = toks[idx_map.get("label_atom_id", idx_map.get("auth_atom_id"))]
            if len(aname) >= 2 and aname[0] == aname[-1] and aname[0] in ("'", '"'):
                aname = aname[1:-1]
            if rname == "GLY" and aname == "CB":
                continue

            try:
                x, y, z = float(toks[idx_map["Cartn_x"]]), float(toks[idx_map["Cartn_y"]]), float(toks[idx_map["Cartn_z"]])
            except (KeyError, ValueError):
                continue
            occ = float(toks[idx_map["occupancy"]]) if ("occupancy" in idx_map and toks[idx_map["occupancy"]] not in (".", "?")) else 1.0
            bf = float(toks[idx_map["B_iso_or_equiv"]]) if ("B_iso_or_equiv" in idx_map and toks[idx_map["B_iso_or_equiv"]] not in (".", "?")) else 20.0
            if not el:
                el = re.sub(r"[^A-Za-z]", "", aname)[:1].upper() or "C"

            if rname in STANDARD_AA:
                ak = ("P", cid, rseq, ins, aname)
                if ak in seen:
                    continue
                seen.add(ak)
                chains_prot.setdefault(cid, []).append((rseq, ins, "ATOM  ", aname, rname, x, y, z, occ, bf, el))
            elif rname == comp_id:
                lk = (cid, rseq, ins)
                ak = ("L", cid, rseq, ins, aname)
                if ak in seen:
                    continue
                seen.add(ak)
                lig_instances.setdefault(lk, []).append((1, "", "HETATM", aname, comp_id, x, y, z, occ, bf, el))
            elif rname in CATALYTIC_METALS or el in CATALYTIC_METALS:
                metals.append((el, x, y, z))

    if not chains_prot or not lig_instances:
        return pdb_id, None, "missing_prot_or_target_lig", {}

    p_pts = {c: np.array([(a[5], a[6], a[7]) for a in v], dtype=np.float32) for c, v in chains_prot.items()}
    # Select the copy of comp_id with the highest number of protein heavy-atom contacts <= 5.5 A
    best_lig_key, best_contacts, best_pchains = None, -1, []
    for lk, latoms in lig_instances.items():
        if len(latoms) < 5:
            continue
        lpts = np.array([(a[5], a[6], a[7]) for a in latoms], dtype=np.float32)
        lo, hi = lpts.min(axis=0) - 5.5, lpts.max(axis=0) + 5.5
        tot_c = 0
        p_hit = []
        for pc, pts in p_pts.items():
            sub = pts[np.all((pts >= lo) & (pts <= hi), axis=1)]
            if len(sub) == 0:
                continue
            d2 = np.sum((lpts[:, None, :] - sub[None, :, :]) ** 2, axis=2)
            cnt = int(np.sum(d2 <= 30.25))
            if cnt > 0:
                tot_c += cnt
                p_hit.append(pc)
        if tot_c > best_contacts:
            best_contacts, best_lig_key, best_pchains = tot_c, lk, sorted(p_hit)

    if not best_lig_key or best_contacts == 0:
        return pdb_id, None, "no_pocket_contact", {}

    latoms = lig_instances[best_lig_key]
    lpts = np.array([(a[5], a[6], a[7]) for a in latoms], dtype=np.float32)

    # Check if a catalytic metal ion coordinates this ligand (<= 3.5 A)
    pocket_metals = []
    for mel, mx, my, mz in metals:
        d_m = float(np.min(np.sqrt(np.sum((lpts - np.array([mx, my, mz], dtype=np.float32)) ** 2, axis=1))))
        if d_m <= 3.5:
            pocket_metals.append(mel)

    # Guard against gigantic multi-subunit protein complexes (>12,000 heavy atoms)
    tot_p_atoms = sum(len(chains_prot[c]) for c in best_pchains)
    if tot_p_atoms > 12000:
        return pdb_id, None, "oversized_protein", {}

    def _cif_tok(v: str) -> str:
        s = str(v).strip()
        if not s:
            return "?"
        if any(c in s for c in (" ", "\t", "'")) or s.startswith("_"):
            return f'"{s}"' if '"' not in s else f"'{s}'"
        return s

    out_lines = [
        f"data_{pdb_id}_{comp_id}",
        f"_exptl.method '{method}'",
        "loop_",
        "_atom_site.group_PDB",
        "_atom_site.id",
        "_atom_site.type_symbol",
        "_atom_site.label_atom_id",
        "_atom_site.label_alt_id",
        "_atom_site.label_comp_id",
        "_atom_site.label_asym_id",
        "_atom_site.label_seq_id",
        "_atom_site.pdbx_PDB_ins_code",
        "_atom_site.Cartn_x",
        "_atom_site.Cartn_y",
        "_atom_site.Cartn_z",
        "_atom_site.occupancy",
        "_atom_site.B_iso_or_equiv",
        "_atom_site.auth_seq_id",
        "_atom_site.auth_comp_id",
        "_atom_site.auth_asym_id",
        "_atom_site.auth_atom_id",
        "_atom_site.pdbx_PDB_model_num",
    ]
    serial, next_min = 1, 1
    for idx, ch in enumerate(best_pchains):
        atoms = chains_prot[ch]
        lo_r, hi_r = min(a[0] for a in atoms), max(a[0] for a in atoms)
        offset = 0 if (idx == 0 and lo_r >= 1) else (next_min - lo_r)
        for rseq, ins, rec_kw, aname, rname, x, y, z, occ, bf, el in atoms:
            nr = rseq + offset
            ins_tok = ins.strip() if (ins and ins.strip()) else "?"
            at_tok = _cif_tok(aname)
            rn_tok = _cif_tok(rname)
            el_tok = _cif_tok(el or aname[0])
            out_lines.append(
                f"{rec_kw.strip()} {serial} {el_tok} {at_tok} . {rn_tok} A {nr} {ins_tok} "
                f"{x:.3f} {y:.3f} {z:.3f} {occ:.2f} {min(bf, 999.99):.2f} {nr} {rn_tok} A {at_tok} 1"
            )
            serial += 1
        next_min = ((hi_r + offset) // 100 + 2) * 100
        if next_min - (hi_r + offset) < CHAIN_GAP:
            next_min += 100
    for _, _, _, aname, rname, x, y, z, occ, bf, el in latoms:
        at_tok = _cif_tok(aname)
        rn_tok = _cif_tok(rname)
        el_tok = _cif_tok(el or aname[0])
        out_lines.append(
            f"HETATM {serial} {el_tok} {at_tok} . {rn_tok} L . ? "
            f"{x:.3f} {y:.3f} {z:.3f} {occ:.2f} {min(bf, 999.99):.2f} 1 {rn_tok} L {at_tok} 1"
        )
        serial += 1
    dst_cif.write_text("\n".join(out_lines) + "\n", encoding="utf-8")

    return pdb_id, str(dst_cif), "ok", {
        "n_prot_chains_total": len(chains_prot),
        "n_prot_chains_pocket": len(best_pchains),
        "has_pocket_metal": len(pocket_metals) > 0,
        "pocket_metals": ",".join(sorted(set(pocket_metals))),
        "lig_heavy_parsed": len(latoms),
    }


def score_worker(args):
    pdb_id, pdb_path = args
    with tempfile.TemporaryDirectory(prefix="unippi_t3a_") as td:
        cmd = [
            sys.executable, str(CLI_PATH),
            "--input", pdb_path,
            "--output", td,
            "--ph", "7.2",
            "--ionic-strength", "150",
        ]
        proc = subprocess.run(cmd, capture_output=True, text=True)
        if proc.returncode != 0:
            return pdb_id, None, f"cli_err: {proc.stderr.strip()[:200]}"
        csvs = sorted(glob.glob(os.path.join(td, "**", "*master*.csv"), recursive=True)) or sorted(
            glob.glob(os.path.join(td, "**", "*.csv"), recursive=True)
        )
        if not csvs:
            return pdb_id, None, "no_csv"
        rows = list(csv.DictReader(open(csvs[0], encoding="utf-8")))
        if not rows:
            return pdb_id, None, "empty_csv"
        best = next((r for r in rows if r.get("modality") == "PROTEIN-LIGAND"), rows[0])
        return pdb_id, best, "ok"


# ---------------------------------------------------------------------------
# Step 3: Expanded Track 3B Multi-Chain Non-Glue Negative Control Audit
# ---------------------------------------------------------------------------
def run_multichain_nonglue_specificity(entries, info_map):
    print("\n========================================================================================")
    print("EXPANDED TRACK 3B: MULTI-CHAIN BINARY NON-GLUE SPECIFICITY AUDIT (RAW UNMODIFIED .CIF)")
    print("========================================================================================")
    # Pick up to 8 multi-chain complexes (>=2 protein chains in assembly, pocket touched by ONLY 1 protein chain)
    _seen_up_mc, cands = set(), []
    for e in entries:
        _pid = e['pdb_id']
        _inf = info_map.get(_pid)
        if not _inf or not (RAW_DIR / f'{_pid}.cif.gz').exists():
            continue
        if _inf.get('n_prot_chains_total', 1) < 2 or _inf.get('n_prot_chains_pocket', 0) != 1:
            continue
        _up = (e.get('target_uniprot') or '').strip()
        _desc = (e.get('protein_desc') or '').lower()
        if not _up or _up in _seen_up_mc:
            continue
        # Exclude NOS paralogs (physiological H4B dimer cofactor) & HIV-1 protease (obligate dimer active-site cleft)
        if 'nitric oxide synthase' in _desc or _up == 'P12497':
            continue
        _seen_up_mc.add(_up)
        cands.append(e)
        if len(cands) >= 10:
            break
    if not cands:
        print("  [INFO] No suitable multi-chain single-pocket controls found in Track 3A pool.")
        return {"n_controls": 0, "n_clean": 0}

    n_clean = 0
    print(f"  {'PDB':<5} {'Lig':<4} {'TotProtCh':>9} {'GluesFound':>10} {'Verdict':<16} {'Top Pair / Target'}")
    print("  " + "-" * 92)
    for e in cands:
        pid, cid = e["pdb_id"], e["comp_id"]
        cif_gz = RAW_DIR / f"{pid}.cif.gz"
        with tempfile.TemporaryDirectory(prefix="unippi_t3neg_") as td:
            raw_cif = Path(td) / f"{pid}.cif"
            raw_cif.write_bytes(gzip.decompress(cif_gz.read_bytes()))
            out_dir = Path(td) / "out"
            out_dir.mkdir()
            proc = subprocess.run(
                [sys.executable, str(CLI_PATH), "--input", str(raw_cif), "--output", str(out_dir), "--ph", "7.2", "--ionic-strength", "150"],
                capture_output=True, text=True,
            )
            csvs = sorted(glob.glob(str(out_dir / "**" / "*master*.csv"), recursive=True))
            rows = list(csv.DictReader(open(csvs[0], encoding="utf-8"))) if csvs else []
        target_glues = [r for r in rows if r.get("modality") == "TERNARY-GLUE" and cid in r.get("chain_pair", "")]
        all_glues = [r for r in rows if r.get("modality") == "TERNARY-GLUE"]
        is_clean = len(target_glues) == 0
        if is_clean:
            n_clean += 1
        verd = "PASS (BINARY)" if is_clean else "FALSE GLUE!"
        top_p = (target_glues[0] if target_glues else (all_glues[0] if all_glues else (rows[0] if rows else {}))).get("chain_pair", "—")
        print(f"  {pid:<5} {cid:<4} {info_map[pid]['n_prot_chains_total']:>9d} {len(target_glues):>10d} {verd:<16} {top_p} ({e['protein_desc'][:32]})")
    print(f"  [SPECIFICITY SUMMARY] Multi-Chain Non-Glue Controls Clean: {n_clean}/{len(cands)} (combined with 4WNP: {n_clean+1}/{len(cands)+1})")
    return {"n_controls": len(cands), "n_clean": n_clean}


# ---------------------------------------------------------------------------
# Step 4: Statistical Evaluation (Scoring Power + Ranking Power + Diagnostics)
# ---------------------------------------------------------------------------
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


def eval_boot(y_true, y_pred):
    x, y = np.asarray(y_true, float), np.asarray(y_pred, float)
    n = len(x)
    if n < 5:
        return {"n": n, "r": None, "rho": None, "rmse": None, "mae": None, "bias": None}
    r = float(np.corrcoef(x, y)[0, 1])
    rho = float(np.corrcoef(rankdata(x), rankdata(y))[0, 1])
    err = y - x
    rmse, mae, bias = float(np.sqrt(np.mean(err ** 2))), float(np.mean(np.abs(err))), float(np.mean(err))
    rng = np.random.default_rng(BOOT_SEED)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    xb, yb = x[idx], y[idx]
    xm, ym = xb - xb.mean(axis=1, keepdims=True), yb - yb.mean(axis=1, keepdims=True)
    den = np.sqrt((xm ** 2).sum(axis=1) * (ym ** 2).sum(axis=1))
    rb = np.where(den > 0, (xm * ym).sum(axis=1) / den, np.nan)
    rmb = np.sqrt(np.mean((yb - xb) ** 2, axis=1))
    return {
        "n": int(n), "r": round(r, 4),
        "r_ci95": [round(float(np.nanpercentile(rb, 2.5)), 4), round(float(np.nanpercentile(rb, 97.5)), 4)],
        "rho": round(rho, 4), "rmse": round(rmse, 3),
        "rmse_ci95": [round(float(np.nanpercentile(rmb, 2.5)), 3), round(float(np.nanpercentile(rmb, 97.5)), 3)],
        "mae": round(mae, 3), "bias": round(bias, 3),
    }


def paired_delta_r(y_true, pred_a, pred_b):
    y, a, b = np.asarray(y_true, float), np.asarray(pred_a, float), np.asarray(pred_b, float)
    n = len(y)
    rng = np.random.default_rng(BOOT_SEED)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    yb, ab, bb = y[idx], a[idx], b[idx]
    def br(u, v):
        um, vm = u - u.mean(axis=1, keepdims=True), v - v.mean(axis=1, keepdims=True)
        d = np.sqrt((um ** 2).sum(axis=1) * (vm ** 2).sum(axis=1))
        return np.where(d > 0, (um * vm).sum(axis=1) / d, np.nan)
    diffs = br(yb, ab) - br(yb, bb)
    p2 = float(2.0 * min(np.mean(diffs <= 0), np.mean(diffs >= 0)))
    return {
        "delta_r": round(float(np.corrcoef(y, a)[0, 1] - np.corrcoef(y, b)[0, 1]), 4),
        "ci95": [round(float(np.nanpercentile(diffs, 2.5)), 4), round(float(np.nanpercentile(diffs, 97.5)), 4)],
        "p_two": round(min(1.0, p2), 4),
    }


def main():
    t0 = time.time()
    audit_track3b_csv()
    entries = ensure_curated_dataset()

    # Download assembly1 mmCIFs
    pdbs = [e["pdb_id"] for e in entries]
    missing = [p for p in pdbs if not (RAW_DIR / f"{p}.cif.gz").exists()]
    if missing:
        print(f"\n[RCSB] Downloading {len(missing)} biological-assembly mmCIFs (8 threads)...")
        ok = 0
        with ThreadPoolExecutor(max_workers=8) as ex:
            futs = [ex.submit(fetch_cif, p) for p in missing]
            for i, fut in enumerate(as_completed(futs), 1):
                if fut.result()[1]:
                    ok += 1
                if i % 75 == 0 or i == len(missing):
                    print(f"  [RCSB] Progress: {i}/{len(missing)} (ok={ok})")
    else:
        print(f"[CACHE] All {len(pdbs)} mmCIFs already cached.")

    # Prepare binary A-L complexes
    n_w = max(1, min(os.cpu_count() or 2, 8))
    prep_map, info_map, skips = {}, {}, {}
    with ProcessPoolExecutor(max_workers=n_w) as ex:
        futs = [ex.submit(prepare_ligand_complex, (e["pdb_id"], e["comp_id"])) for e in entries]
        for fut in as_completed(futs):
            pid, ppath, st, info = fut.result()
            if ppath:
                prep_map[pid] = ppath
                info_map[pid] = info
            else:
                skips[st] = skips.get(st, 0) + 1
    print(f"[PREP] Ready: {len(prep_map)}/{len(entries)} Protein-Ligand complexes (skipped: {skips})")

    # Score with frozen unippi_cli.py
    scores = json.loads(SCORES_CACHE.read_text()) if SCORES_CACHE.exists() else {}
    todo = [(e["pdb_id"], prep_map[e["pdb_id"]]) for e in entries if e["pdb_id"] in prep_map and e["pdb_id"] not in scores]
    if todo:
        pf_pid, pf_row, pf_st = score_worker(todo[0])
        if pf_row is None:
            raise RuntimeError(f"[PREFLIGHT FAIL] {pf_pid}: {pf_st}")
        scores[pf_pid] = pf_row
        SCORES_CACHE.write_text(json.dumps(scores))
        todo = todo[1:]
        print(f"[PREFLIGHT OK] {pf_pid} -> modality={pf_row.get('modality')} dG={pf_row.get('dG_uni_kcal')} UIS={pf_row.get('UIS')} bur={pf_row.get('lig_burial_pct')}%")
    if todo:
        print(f"[RUN] Scoring {len(todo)} Protein-Ligand complexes with frozen unippi_cli.py ({n_w} workers)...")
        errs = 0
        with ProcessPoolExecutor(max_workers=n_w) as ex:
            futs = [ex.submit(score_worker, t) for t in todo]
            for i, fut in enumerate(as_completed(futs), 1):
                pid, row, st = fut.result()
                if row:
                    scores[pid] = row
                else:
                    errs += 1
                if i % 30 == 0 or i == len(todo):
                    SCORES_CACHE.write_text(json.dumps(scores))
                    print(f"  [RUN] Progress: {i}/{len(todo)} (errors: {errs}, elapsed: {time.time()-t0:.1f}s)")
        SCORES_CACHE.write_text(json.dumps(scores))

    # Merge & separate covalent adducts from reversible equilibrium binders
    all_scored, noncov, cov_list = [], [], []
    for e in entries:
        pid = e["pdb_id"]
        if pid not in scores or pid not in info_map:
            continue
        sc = scores[pid]
        if sc.get("modality") != "PROTEIN-LIGAND":
            continue
        inf = info_map[pid]
        dg_exp = float(e["dG_exp_kcal"])
        dg_pred = float(sc["dG_uni_kcal"])
        n_cov = int(float(sc.get("covalent_bonds", 0)))
        rec = {
            "pdb_id": pid, "comp_id": e["comp_id"], "target_uniprot": e["target_uniprot"],
            "deposit_year": int(e["deposit_year"]), "resolution_A": float(e["resolution_A"]),
            "aff_type": e["aff_type"], "provenance": e["provenance"],
            "n_heavy": int(e["n_heavy_atoms"]), "lig_mw": float(e["lig_mw"]),
            "has_pocket_metal": inf["has_pocket_metal"], "pocket_metals": inf["pocket_metals"],
            "dG_exp_kcal": dg_exp, "dG_lig_pred": dg_pred, "err": round(dg_pred - dg_exp, 3),
            "UIS": float(sc.get("UIS", 0.0)), "wBSA_A2": float(sc.get("wBSA_A2", 0.0)),
            "lig_burial_pct": float(sc.get("lig_burial_pct", 0.0)),
            "pocket_quality": float(sc.get("pocket_quality", 0.0)),
            "SB": int(float(sc.get("salt_bridges", 0))), "HB": int(float(sc.get("h_bonds", 0))),
            "XB": int(float(sc.get("halogen_bonds", 0))), "PI": int(float(sc.get("pi_stacking", 0))),
            "CatPI": int(float(sc.get("cation_pi", 0))), "HP": int(float(sc.get("hydrophobic_contacts", 0))),
            "covalent_bonds": n_cov, "protein_desc": e["protein_desc"],
        }
        all_scored.append(rec)
        (cov_list if n_cov > 0 else noncov).append(rec)

    with open(OUT_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_scored[0].keys()))
        w.writeheader()
        w.writerows(all_scored)

    y_exp = [r["dG_exp_kcal"] for r in noncov]
    y_pred = [r["dG_lig_pred"] for r in noncov]
    neg_bsa = [-r["wBSA_A2"] for r in noncov]
    neg_nh = [-r["n_heavy"] for r in noncov]
    st = eval_boot(y_exp, y_pred)
    cmp_bsa = paired_delta_r(y_exp, y_pred, neg_bsa)
    cmp_nh = paired_delta_r(y_exp, y_pred, neg_nh)
    bsa_r = float(np.corrcoef(y_exp, neg_bsa)[0, 1])
    nh_r = float(np.corrcoef(y_exp, neg_nh)[0, 1])
    bsa_rho = float(np.corrcoef(rankdata(np.array(y_exp)), rankdata(np.array(neg_bsa)))[0, 1])
    nh_rho = float(np.corrcoef(rankdata(np.array(y_exp)), rankdata(np.array(neg_nh)))[0, 1])

    print(f"\n========================================================================================")
    print(f"TRACK 3A: ZERO-SHOT SMALL-MOLECULE BENCHMARK (Non-Covalent N = {st['n']}; Covalent excluded = {len(cov_list)})")
    print(f"========================================================================================")
    print(f"  UniPPI-v1.0 dG_lig : r = {st['r']:+.3f} 95% CI [{st['r_ci95'][0]:+.3f}, {st['r_ci95'][1]:+.3f}] | rho = {st['rho']:+.3f}")
    print(f"                       RMSE = {st['rmse']:.2f} [{st['rmse_ci95'][0]:.2f}, {st['rmse_ci95'][1]:.2f}] | MAE = {st['mae']:.2f} | Bias = {st['bias']:+.2f} kcal/mol")
    print(f"  Baseline -wBSA     : r = {bsa_r:+.3f} | rho = {bsa_rho:+.3f}  | Δr (UniPPI − wBSA)   = {cmp_bsa['delta_r']:+.4f} [{cmp_bsa['ci95'][0]:+.4f}, {cmp_bsa['ci95'][1]:+.4f}] (p={cmp_bsa['p_two']:.4f})")
    print(f"  Baseline -N_heavy  : r = {nh_r:+.3f} | rho = {nh_rho:+.3f}  | Δr (UniPPI − N_heavy)= {cmp_nh['delta_r']:+.4f} [{cmp_nh['ci95'][0]:+.4f}, {cmp_nh['ci95'][1]:+.4f}] (p={cmp_nh['p_two']:.4f})")
    print(f"  Recall at UIS>=0.5 : {100.0 * np.mean([r['UIS'] >= 0.5 for r in noncov]):.1f}% | Mean Burial = {np.mean([r['lig_burial_pct'] for r in noncov]):.1f}% | Mean wBSA = {np.mean([r['wBSA_A2'] for r in noncov]):.0f} A^2")

    # Within-target Ranking Power (targets with >= 3 non-covalent ligands)
    by_t = {}
    for r in noncov:
        by_t.setdefault(r["target_uniprot"], []).append(r)
    rhos_uni, rhos_nh = [], []
    for t, grp in by_t.items():
        if len(grp) >= 3:
            ye = np.array([x["dG_exp_kcal"] for x in grp])
            yp = np.array([x["dG_lig_pred"] for x in grp])
            yn = np.array([-x["n_heavy"] for x in grp])
            if np.std(ye) > 1e-6 and np.std(yp) > 1e-6:
                rhos_uni.append(float(np.corrcoef(rankdata(ye), rankdata(yp))[0, 1]))
            if np.std(ye) > 1e-6 and np.std(yn) > 1e-6:
                rhos_nh.append(float(np.corrcoef(rankdata(ye), rankdata(yn))[0, 1]))
    print(f"\n  WITHIN-TARGET RANKING POWER ({len(rhos_uni)} target clusters with >= 3 ligands):")
    print(f"    Mean Spearman rho: UniPPI-v1.0 = {np.mean(rhos_uni):+.3f} (median {np.median(rhos_uni):+.3f}) | -N_heavy = {np.mean(rhos_nh):+.3f}")

    # Stratifications
    print(f"\n=== STRATIFICATIONS (Size, Metalloenzymes, Temporal) ===")
    for lbl, sub in [
        ("Fragment (<20 heavy atoms)", [r for r in noncov if r["n_heavy"] < 20]),
        ("Drug-like (20-35 heavy)", [r for r in noncov if 20 <= r["n_heavy"] <= 35]),
        ("Large / Macrocycle (>35)", [r for r in noncov if r["n_heavy"] > 35]),
        ("Non-Metalloenzyme", [r for r in noncov if not r["has_pocket_metal"]]),
        ("Metalloenzyme (metal <=3.5A)", [r for r in noncov if r["has_pocket_metal"]]),
        ("Pre-2016 Structures", [r for r in noncov if 0 < r["deposit_year"] < 2016]),
        ("Post-2016 Structures", [r for r in noncov if r["deposit_year"] >= 2016]),
    ]:
        if len(sub) >= 6:
            sm = eval_boot([x["dG_exp_kcal"] for x in sub], [x["dG_lig_pred"] for x in sub])
            print(f"  {lbl:<30} N={sm['n']:3d} | r={sm['r']:+.3f} | rho={sm['rho']:+.3f} | RMSE={sm['rmse']:.2f} | MAE={sm['mae']:.2f} | Bias={sm['bias']:+.2f}")

    # Single-channel correlations & E_raw saturation check
    print(f"\n=== SINGLE-CHANNEL CORRELATIONS WITH dG_exp & TANH SATURATION CHECK ===")
    y_arr = np.asarray(y_exp, float)
    for col in ["wBSA_A2", "n_heavy", "lig_burial_pct", "SB", "HB", "XB", "PI", "CatPI", "HP"]:
        v = np.asarray([r[col] for r in noncov], float)
        rv = float(np.corrcoef(v, y_arr)[0, 1]) if np.std(v) > 0 else float("nan")
        print(f"  {col:<15}: r = {rv:+.3f}  (mean = {np.mean(v):.2f}, median = {np.median(v):.1f})")
    e_raws = [0.85*r["SB"] + 0.65*r["HB"] + 0.55*r["XB"] + 0.90*r["PI"] + 0.80*r["CatPI"] + 0.10*r["HP"] + 0.0055*r["wBSA_A2"] for r in noncov]
    print(f"  Approx E_raw_lig: median={np.median(e_raws):.1f}, mean={np.mean(e_raws):.1f} | % in flat tanh plateau (>18.0): {100*np.mean(np.array(e_raws)>18.0):.1f}%")

    # Two-tailed outlier forensics
    for title, sub in [
        ("TOP 8 UNDER-PREDICTED OUTLIERS (dG_lig too weak; Err > 0)", sorted(noncov, key=lambda r: r["err"], reverse=True)[:8]),
        ("TOP 8 OVER-PREDICTED OUTLIERS  (dG_lig too tight; Err < 0)", sorted(noncov, key=lambda r: r["err"])[:8]),
    ]:
        print(f"\n=== {title} ===")
        print(f"  {'PDB':<5} {'Lig':<4} {'Nh':>3} {'Met':<4} {'dG_exp':>7} {'dG_prd':>7} {'Err':>7} {'Bur%':>5} {'wBSA':>5} {'SB/HB/XB/PI/HP':<17} {'Target'}")
        print("  " + "-" * 104)
        for r in sub:
            ch = f"{r['SB']}/{r['HB']}/{r['XB']}/{r['PI']}/{r['HP']}"
            print(
                f"  {r['pdb_id']:<5} {r['comp_id']:<4} {r['n_heavy']:>3d} {(r['pocket_metals'] or '-')[:4]:<4} "
                f"{r['dG_exp_kcal']:>7.2f} {r['dG_lig_pred']:>7.2f} {r['err']:>+7.2f} "
                f"{r['lig_burial_pct']:>5.1f} {r['wBSA_A2']:>5.0f} {ch:<17} {r['protein_desc'][:28]}"
            )

    # Expanded Track 3B multi-chain non-glue specificity test
    spec_res = run_multichain_nonglue_specificity(entries, info_map)

    OUT_SUMMARY.write_text(json.dumps({
        "overall": st, "vs_wbsa": cmp_bsa, "vs_nheavy": cmp_nh,
        "ranking_power_clusters": len(rhos_uni),
        "ranking_power_mean_rho": round(float(np.mean(rhos_uni)), 4) if rhos_uni else None,
        "covalent_excluded": len(cov_list),
        "track3b_multichain_specificity": spec_res,
    }, indent=2))
    print(f"\n[SAVED] {OUT_CSV.name} & {OUT_SUMMARY.name} (Total elapsed: {time.time()-t0:.1f}s)")


if __name__ == "__main__":
    main()
