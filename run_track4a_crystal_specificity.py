#!/usr/bin/env python3
"""
Phase 2 Track 4A: Mode C Real-Structure Decoy Specificity Benchmark (Model UniPPI-v1.0, SHA 83f8c4e)
  Positives (N=50): Author+PISA-verified biological dimers (ASU=2, bio_assembly_1=2, <=2.2 A,
                    strictly identity oper_expression='1' in _pdbx_struct_assembly_gen)
  Negatives (N=50): Author+PISA-verified monomers with real crystal-packing contacts in ASU
                    (ASU=2..4, ALL assemblies oligo=1, <=2.2 A; worst-case max-UIS packing contact)
  Strictly 1 structure per UniProt accession; zero PDB overlap with Track 1 (SKEMPI 2.0).
"""
import concurrent.futures
import csv
import gzip
import json
import os
import random
import re
import shlex
import shutil
import sys
import tempfile
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
import unippi_cli as u

T4_DIR = Path(__file__).resolve().parent
RAW_DIR = T4_DIR / "raw_cifs"
RAW_DIR.mkdir(parents=True, exist_ok=True)
CURATED_CSV = T4_DIR / "track4a_crystal_vs_bio_curated.csv"
RESULTS_CSV = T4_DIR / "track4a_crystal_vs_bio_results.csv"
SUMMARY_JSON = T4_DIR / "track4a_crystal_vs_bio_summary.json"

N_TARGET_PER_CLASS = 50
HEADERS = {"User-Agent": "UniPPI-OWL-Track4A/1.0", "Content-Type": "application/json"}

def extract_mode_c_weights():
    src = (ROOT / "unippi_cli.py").read_text(encoding="utf-8")
    m = re.search(r"([0-9.]+)\s*\*\s*p_dockq_coord\s*\+\s*([0-9.]+)\s*\*\s*sig_aff", src)
    return (float(m.group(1)), float(m.group(2))) if m else (0.55, 0.45)

W_PDQ_C, W_SIG_C = extract_mode_c_weights()

def post_json(url, payload, timeout=45, quiet_400=False, retries=5):
    body_bytes = json.dumps(payload).encode("utf-8")
    last_err = None
    for attempt in range(retries):
        req = urllib.request.Request(url, data=body_bytes, headers=HEADERS)
        try:
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                raw = resp.read().decode("utf-8")
                return json.loads(raw) if raw.strip() else {}
        except urllib.error.HTTPError as e:
            if e.code in (429, 500, 502, 503, 504) and attempt < retries - 1:
                wait = min(20.0, 2.0 * (2 ** attempt)) + random.uniform(0.1, 0.8)
                print(f"  [RETRY] HTTP {e.code} on {url} (attempt {attempt + 1}/{retries}), waiting {wait:.1f}s...", flush=True)
                time.sleep(wait)
                last_err = e
                continue
            if quiet_400:
                raise
            err_body = e.read().decode("utf-8", errors="replace")[:400]
            raise RuntimeError(f"HTTP {e.code} from {url}: {err_body}") from e
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            last_err = e
            if attempt < retries - 1:
                wait = min(20.0, 2.0 * (2 ** attempt)) + random.uniform(0.1, 0.8)
                print(f"  [RETRY] TLS/network stall ({e}) attempt {attempt + 1}/{retries}, waiting {wait:.1f}s...", flush=True)
                time.sleep(wait)
                continue
            raise
    raise last_err

def load_track1_pdbs():
    sk = ROOT / "benchmarks/track1_ppi/skempi_v2.csv"
    if not sk.exists():
        return set()
    pdbs = set()
    with open(sk, encoding="utf-8") as f:
        for i, line in enumerate(f):
            if i == 0:
                continue
            parts = line.split(";")
            if parts and len(parts[0]) >= 4:
                pdbs.add(parts[0][:4].upper())
    return pdbs

def rcsb_search_ids(is_bio_dimer: bool, rows_limit: int = 1500):
    base_nodes = [
        {"type": "terminal", "service": "text", "parameters": {"attribute": "exptl.method", "operator": "exact_match", "value": "X-RAY DIFFRACTION"}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 2.2}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_nucleic_acid", "operator": "equals", "value": 0}},
    ]
    if is_bio_dimer:
        base_nodes.extend([
            {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.deposited_polymer_entity_instance_count", "operator": "equals", "value": 2}},
            {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_protein", "operator": "range", "value": {"from": 1, "to": 2, "include_lower": True, "include_upper": True}}},
            {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_assembly_info.polymer_entity_instance_count", "operator": "equals", "value": 2}},
        ])
    else:
        base_nodes.extend([
            {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.polymer_entity_count_protein", "operator": "equals", "value": 1}},
            {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.deposited_polymer_entity_instance_count", "operator": "range", "value": {"from": 2, "to": 4, "include_lower": True, "include_upper": True}}},
            {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_assembly_info.polymer_entity_instance_count", "operator": "equals", "value": 1}},
        ])

    tag = "bio-dimer" if is_bio_dimer else "monomer-ASU"
    probes = [
        ("details contains_phrase", [{"type": "terminal", "service": "text", "parameters": {"attribute": "pdbx_struct_assembly.details", "operator": "contains_phrase", "value": "author_and_software_defined_assembly"}}]),
        ("proven-base", []),
    ]
    for pname, extra in probes:
        payload = {
            "query": {"type": "group", "logical_operator": "and", "nodes": base_nodes + extra},
            "return_type": "entry",
            "request_options": {
                "paginate": {"start": 0, "rows": rows_limit},
                "sort": [{"sort_by": "rcsb_accession_info.deposit_date", "direction": "desc"}],
            },
        }
        try:
            data = post_json("https://search.rcsb.org/rcsbsearch/v2/query", payload, quiet_400=True)
            ids = [r["identifier"].upper() for r in (data or {}).get("result_set", [])]
            if len(ids) >= 120:
                print(f"  [RCSB-PROBE OK] {tag} via '{pname}' -> {len(ids)} IDs", flush=True)
                return ids
        except urllib.error.HTTPError as e:
            body = e.read().decode("utf-8", errors="replace")[:160].replace("\n", " ")
            print(f"  [RCSB-PROBE SKIP] {tag} '{pname}' HTTP {e.code}: {body}", flush=True)
    raise RuntimeError(f"All RCSB search probes failed for {tag}")

def fetch_graphql_meta(pdb_ids):
    q = """
    query($ids: [String!]!) {
      entries(entry_ids: $ids) {
        rcsb_id
        rcsb_entry_info { resolution_combined deposited_polymer_entity_instance_count }
        rcsb_accession_info { deposit_date }
        assemblies {
          rcsb_id
          pdbx_struct_assembly { oligomeric_count details }
          rcsb_assembly_info { polymer_entity_instance_count }
        }
        polymer_entities {
          rcsb_polymer_entity { pdbx_description }
          entity_poly { rcsb_sample_sequence_length }
          rcsb_polymer_entity_container_identifiers { uniprot_ids }
        }
      }
    }
    """
    out = []
    for i in range(0, len(pdb_ids), 80):
        res = post_json("https://data.rcsb.org/graphql", {"query": q, "variables": {"ids": pdb_ids[i : i + 80]}})
        out.extend(res.get("data", {}).get("entries") or [])
    return out

def curate_candidates():
    if CURATED_CSV.exists():
        rows = list(csv.DictReader(open(CURATED_CSV, encoding="utf-8")))
        n_pos = sum(1 for r in rows if int(r["label"]) == 1)
        n_neg = sum(1 for r in rows if int(r["label"]) == 0)
        if n_pos >= 60 and n_neg >= 60:
            print(f"[CACHE] Loaded {len(rows)} curated Track 4A candidates ({n_pos} bio, {n_neg} mono)")
            return rows

    skempi_pdbs = load_track1_pdbs()
    pos_ids = rcsb_search_ids(True, rows_limit=1500)
    neg_ids = rcsb_search_ids(False, rows_limit=2000)

    # Deterministic shuffle breaks up fragment-screen streaks & avoids ultra-res lysozyme/trypsin skew
    rng = random.Random(42)
    rng.shuffle(pos_ids)
    rng.shuffle(neg_ids)
    print(f"[RCSB] Candidate pools ready (shuffled, seed=42): {len(pos_ids)} bio-dimers, {len(neg_ids)} monomer-ASUs")

    seen_up = set()
    curated = []

    def stream_filter(pdb_ids, label, expected_oligo, target_pool_size):
        tag = "bio-dimer" if label == 1 else "crystal-monomer"
        added = 0
        for i in range(0, len(pdb_ids), 80):
            batch = [pid for pid in pdb_ids[i : i + 80] if pid not in skempi_pdbs]
            if not batch:
                continue
            entries = fetch_graphql_meta(batch)
            for e in entries:
                if not e:
                    continue
                pid = e["rcsb_id"].upper()
                res_list = (e.get("rcsb_entry_info") or {}).get("resolution_combined") or []
                res_a = float(res_list[0]) if res_list else 9.9
                if res_a > 2.2:
                    continue
                asms = e.get("assemblies") or []
                asm1 = next((a for a in asms if a and a.get("rcsb_id", "").endswith("-1")), asms[0] if asms else None)
                if not asm1:
                    continue
                det = ((asm1.get("pdbx_struct_assembly") or {}).get("details") or "").lower()
                oligo = (asm1.get("pdbx_struct_assembly") or {}).get("oligomeric_count")
                inst_n = (asm1.get("rcsb_assembly_info") or {}).get("polymer_entity_instance_count")
                if "author_and_software_defined_assembly" not in det:
                    continue
                if str(oligo) != str(expected_oligo) or inst_n != expected_oligo:
                    continue
                if label == 0:
                    if any((a.get("rcsb_assembly_info") or {}).get("polymer_entity_instance_count", 1) > 1 for a in asms if a):
                        continue
                pents = e.get("polymer_entities") or []
                ups, lens, desc = [], [], ""
                for pe in pents:
                    if not pe:
                        continue
                    l_seq = (pe.get("entity_poly") or {}).get("rcsb_sample_sequence_length") or 0
                    lens.append(int(l_seq))
                    u_ids = (pe.get("rcsb_polymer_entity_container_identifiers") or {}).get("uniprot_ids") or []
                    ups.extend(u_ids)
                    if not desc:
                        desc = ((pe.get("rcsb_polymer_entity") or {}).get("pdbx_description") or "").strip()
                if not ups or not lens or min(lens) < 55 or max(lens) > 450:
                    continue
                if any(u_i in seen_up for u_i in ups):
                    continue
                for u_i in ups:
                    seen_up.add(u_i)
                dep_yr = ((e.get("rcsb_accession_info") or {}).get("deposit_date") or "")[:4]
                asu_n = (e.get("rcsb_entry_info") or {}).get("deposited_polymer_entity_instance_count") or 0
                curated.append({
                    "pdb_id": pid, "label": label, "class_name": "BIO_DIMER" if label == 1 else "CRYSTAL_MONOMER",
                    "uniprot": "+".join(sorted(set(ups))), "resolution_A": f"{res_a:.2f}", "deposit_year": dep_yr,
                    "asu_chains": asu_n, "bio_oligo": expected_oligo, "seq_len_max": max(lens),
                    "protein_desc": desc[:60],
                })
                added += 1
                if added >= target_pool_size:
                    print(f"  [FILTER] {tag}: scanned {min(i + 80, len(pdb_ids))}/{len(pdb_ids)} -> kept {added}/{target_pool_size}", flush=True)
                    return added
            print(f"  [FILTER] {tag}: scanned {min(i + 80, len(pdb_ids))}/{len(pdb_ids)} -> kept {added}/{target_pool_size}", flush=True)
        return added

    n_p = stream_filter(pos_ids, 1, 2, 95)
    n_n = stream_filter(neg_ids, 0, 1, 95)
    print(f"[CURATED] Author+PISA verified non-redundant pools: {n_p} bio-dimers, {n_n} crystal-monomers")
    with open(CURATED_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(curated[0].keys()))
        w.writeheader()
        w.writerows(curated)
    return curated

def is_asm1_identity_asu(cif_text: str):
    """
    Parse _pdbx_struct_assembly_gen from mmCIF text.
    Returns (is_identity_only, ops_list) for assembly_id == '1'.
    If ASU has 2 polymer chains and Assembly 1 has oligo=2 with strictly oper_expression=='1',
    then A-B in the ASU is mathematically guaranteed to be Biological Assembly 1 (zero symmetry mates).
    """
    lines = cif_text.splitlines()
    ops = []
    # Case 1: loop_ block
    i = 0
    n = len(lines)
    while i < n:
        s = lines[i].strip()
        if s == "loop_":
            cols = []
            j = i + 1
            while j < n and lines[j].strip().startswith("_"):
                cols.append(lines[j].strip())
                j += 1
            if any(c.startswith("_pdbx_struct_assembly_gen.") for c in cols):
                idx_id = cols.index("_pdbx_struct_assembly_gen.assembly_id") if "_pdbx_struct_assembly_gen.assembly_id" in cols else -1
                idx_op = cols.index("_pdbx_struct_assembly_gen.oper_expression") if "_pdbx_struct_assembly_gen.oper_expression" in cols else -1
                if idx_id != -1 and idx_op != -1:
                    k = j
                    while k < n:
                        ln = lines[k].strip()
                        if not ln or ln.startswith("#") or ln.startswith("_") or ln == "loop_" or ln.startswith("data_"):
                            break
                        try:
                            toks = shlex.split(ln)
                        except ValueError:
                            toks = ln.split()
                        if len(toks) >= max(idx_id, idx_op) + 1 and toks[idx_id] == "1":
                            ops.append(toks[idx_op].strip("'\""))
                        k += 1
                break
            i = j
            continue
        i += 1
    # Case 2: single-item key-value pairs
    if not ops:
        kv = {}
        for ln in lines:
            s = ln.strip()
            if s.startswith("_pdbx_struct_assembly_gen."):
                parts = s.split(None, 1)
                if len(parts) == 2:
                    kv[parts[0]] = parts[1].strip().strip("'\"")
        if kv.get("_pdbx_struct_assembly_gen.assembly_id") == "1" and "_pdbx_struct_assembly_gen.oper_expression" in kv:
            ops.append(kv["_pdbx_struct_assembly_gen.oper_expression"])
    return (len(ops) >= 1 and all(op == "1" for op in ops)), ops

def download_cif_gz(pid, retries=4):
    dst = RAW_DIR / f"{pid}.cif.gz"
    if dst.exists() and dst.stat().st_size > 500:
        if dst.read_bytes()[:2] == b"\x1f\x8b":
            return str(dst)
        dst.unlink(missing_ok=True)
    url = f"https://files.rcsb.org/download/{pid}.cif.gz"
    for attempt in range(retries):
        req = urllib.request.Request(url, headers={"User-Agent": "UniPPI-OWL-Track4A/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=35) as resp:
                data = resp.read()
            if len(data) > 500 and data[:2] == b"\x1f\x8b":
                dst.write_bytes(data)
                return str(dst)
        except (urllib.error.URLError, TimeoutError, OSError):
            if attempt < retries - 1:
                time.sleep(min(12.0, 1.5 * (2 ** attempt)) + random.uniform(0.1, 0.6))
    return None

def score_one_structure(row):
    pid = row["pdb_id"].upper()
    lbl = int(row["label"])
    gz_path = RAW_DIR / f"{pid}.cif.gz"
    if not gz_path.exists():
        return None
    try:
        cif_bytes = gzip.decompress(gz_path.read_bytes())
        cif_text = cif_bytes.decode("utf-8", errors="replace")
        # For Bio-Dimers, reject symmetry-generated assemblies where raw ASU A-B is a crystal contact
        if lbl == 1:
            is_ident, ops = is_asm1_identity_asu(cif_text)
            if not is_ident:
                return {"pdb_id": pid, "status": f"SYM_OPERATOR_DIMER({ops})", "label": lbl}

        with tempfile.TemporaryDirectory(prefix=f"t4a_{pid}_") as td:
            cif_path = Path(td) / f"{pid}.cif"
            cif_path.write_bytes(cif_bytes)
            recs = u.process_structure_file(str(cif_path), td)
            ppi = [r for r in recs if r.get("modality") == "PROTEIN-PROTEIN"]
            if not ppi:
                return {"pdb_id": pid, "status": "NO_PPI_CONTACT", "label": lbl}
            top = max(ppi, key=lambda r: (r["UIS"], r["wBSA_A2"]))
            dg = float(top["dG_uni_kcal"])
            pdq = float(top["pDockQ_coord"])
            sig_new = max(0.0, min(1.0, (-dg - 3.0) / 10.0))
            sig_old = max(0.0, min(1.0, (-dg - 5.0) / 8.5))
            raw_new = W_PDQ_C * pdq + W_SIG_C * sig_new
            gate_mult = (float(top["UIS"]) / raw_new) if raw_new > 1e-6 else 1.0
            uis_old_cf = round(max(0.0, min(1.0, gate_mult * (W_PDQ_C * pdq + W_SIG_C * sig_old))), 4)
            return {
                "pdb_id": pid, "status": "OK", "label": lbl, "class_name": row["class_name"],
                "uniprot": row["uniprot"], "resolution_A": float(row["resolution_A"]),
                "deposit_year": row["deposit_year"], "protein_desc": row["protein_desc"],
                "chain_pair": top["chain_pair"], "UIS": float(top["UIS"]), "UIS_old_sigma_cf": uis_old_cf,
                "threshold_call": top["threshold_call"], "pattern_id": top["pattern_id"],
                "dG_uni_kcal": dg, "BSA_A2": float(top["BSA_A2"]), "wBSA_A2": float(top["wBSA_A2"]),
                "pDockQ_coord": pdq, "n_cb8_contacts": int(top["n_cb8_contacts"]),
                "conf_contacts": int(top["conf_contacts"]), "salt_bridges": int(top["salt_bridges"]),
                "h_bonds": int(top["h_bonds"]), "hydrophobic_contacts": int(top["hydrophobic_contacts"]),
                "steric_clashes": int(top["steric_clashes"]), "f_apolar": float(top["f_apolar"]),
            }
    except Exception as e:
        return {"pdb_id": pid, "status": f"ERR:{e}", "label": lbl}

def compute_auroc(labels, scores):
    pos = [s for y, s in zip(labels, scores) if y == 1]
    neg = [s for y, s in zip(labels, scores) if y == 0]
    if not pos or not neg:
        return float("nan")
    wins = sum(1.0 if p > n else (0.5 if p == n else 0.0) for p in pos for n in neg)
    return wins / (len(pos) * len(neg))

def bootstrap_auroc_ci(labels, scores, n_boot=2000, seed=42):
    rng = random.Random(seed)
    n = len(labels)
    vals = []
    for _ in range(n_boot):
        idx = [rng.randrange(n) for _ in range(n)]
        ly = [labels[i] for i in idx]
        ls = [scores[i] for i in idx]
        if 0 in ly and 1 in ly:
            vals.append(compute_auroc(ly, ls))
    vals.sort()
    return vals[int(0.025 * len(vals))], vals[int(0.975 * len(vals))]

def main():
    t0 = time.time()
    print(f"[INIT] Mode C PPI weights from frozen unippi_cli.py: w_pDockQ={W_PDQ_C}, w_sig_aff={W_SIG_C}")
    curated = curate_candidates()
    print(f"[DL] Caching {len(curated)} mmCIF.gz structures in {RAW_DIR.name}/...")
    with concurrent.futures.ThreadPoolExecutor(max_workers=6) as ex:
        list(ex.map(download_cif_gz, [r["pdb_id"] for r in curated]))

    n_workers = min(os.cpu_count() or 4, 7)
    print(f"[RUN] Scoring Track 4A candidates with frozen UniPPI-v1.0 ({n_workers} workers)...")
    with concurrent.futures.ProcessPoolExecutor(max_workers=n_workers) as ex:
        raw_out = list(ex.map(score_one_structure, curated))

    pos_all = [r for r in raw_out if r and r["status"] == "OK" and r["label"] == 1]
    neg_all = [r for r in raw_out if r and r["status"] == "OK" and r["label"] == 0]
    pos_ok = pos_all[:N_TARGET_PER_CLASS]
    neg_ok = neg_all[:N_TARGET_PER_CLASS]
    n_sym_skip = sum(1 for r in raw_out if r and str(r["status"]).startswith("SYM_OPERATOR_DIMER"))
    n_nocont = sum(1 for r in raw_out if r and r["status"] == "NO_PPI_CONTACT")
    errs = [r for r in raw_out if r and str(r["status"]).startswith("ERR:")]

    final_rows = pos_ok + neg_ok
    with open(RESULTS_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(final_rows[0].keys()))
        w.writeheader()
        w.writerows(final_rows)

    labels = [r["label"] for r in final_rows]
    metrics = {}
    print("\n" + "=" * 94)
    print(f"PHASE 2 TRACK 4A: BIOLOGICAL DIMERS (N={len(pos_ok)}/{len(pos_all)}) vs. CRYSTAL-PACKING MONOMERS (N={len(neg_ok)}/{len(neg_all)})")
    print(f"(Frozen Model UniPPI-v1.0 SHA 83f8c4e | Sym-op dimers excluded: {n_sym_skip} | Non-touching ASU: {n_nocont} | Errors: {len(errs)})")
    print("=" * 94)
    for name, fn in [
        ("UniPPI-v1.0 UIS (new -3.0)", lambda r: r["UIS"]),
        ("UniPPI-v1.0 UIS (old -5.0 cf)", lambda r: r["UIS_old_sigma_cf"]),
        ("UniPPI-v1.0 -dG_uni", lambda r: -r["dG_uni_kcal"]),
        ("Baseline BSA_A2", lambda r: r["BSA_A2"]),
        ("Baseline wBSA_A2", lambda r: r["wBSA_A2"]),
        ("Baseline pDockQ_coord", lambda r: r["pDockQ_coord"]),
        ("Baseline n_cb8_contacts", lambda r: r["n_cb8_contacts"]),
    ]:
        sc = [fn(r) for r in final_rows]
        auc = compute_auroc(labels, sc)
        lo, hi = bootstrap_auroc_ci(labels, sc)
        metrics[name] = {"auroc": round(auc, 4), "ci95": [round(lo, 4), round(hi, 4)]}
        print(f"  {name:<30} | AUROC = {auc:.4f}  95% CI [{lo:.4f}, {hi:.4f}]")

    tp_new = sum(1 for r in pos_ok if r["UIS"] >= 0.50)
    fp_new = sum(1 for r in neg_ok if r["UIS"] >= 0.50)
    tp_old = sum(1 for r in pos_ok if r["UIS_old_sigma_cf"] >= 0.50)
    fp_old = sum(1 for r in neg_ok if r["UIS_old_sigma_cf"] >= 0.50)
    sens_new, spec_new = tp_new / len(pos_ok), 1.0 - (fp_new / len(neg_ok))
    sens_old, spec_old = tp_old / len(pos_ok), 1.0 - (fp_old / len(neg_ok))

    print("\n=== FROZEN THRESHOLD AUDIT (UIS >= 0.50) & sigma_aff (-3.0 vs -5.0) ABLATION ===")
    print(f"  Frozen (-3.0/10.0) : Sens = {100*sens_new:5.1f}% ({tp_new}/{len(pos_ok)}) | Spec = {100*spec_new:5.1f}% ({len(neg_ok)-fp_new}/{len(neg_ok)}) | FPR = {100*fp_new/len(neg_ok):4.1f}% | BalAcc = {50*(sens_new+spec_new):5.1f}%")
    print(f"  Old    (-5.0/ 8.5) : Sens = {100*sens_old:5.1f}% ({tp_old}/{len(pos_ok)}) | Spec = {100*spec_old:5.1f}% ({len(neg_ok)-fp_old}/{len(neg_ok)}) | FPR = {100*fp_old/len(neg_ok):4.1f}% | BalAcc = {50*(sens_old+spec_old):5.1f}%")

    print("\n=== HARD CRYSTAL-PACKING STRATIFICATION (Non-Trivial Crystal Contacts) ===")
    for bsa_cut in (300, 400, 600, 800):
        sub_neg = [r for r in neg_ok if r["BSA_A2"] >= bsa_cut]
        if not sub_neg:
            continue
        fp_s = sum(1 for r in sub_neg if r["UIS"] >= 0.50)
        mean_uis = sum(r["UIS"] for r in sub_neg) / len(sub_neg)
        mean_dg = sum(r["dG_uni_kcal"] for r in sub_neg) / len(sub_neg)
        print(f"  Crystal contacts BSA >= {bsa_cut:3d} A^2 (N={len(sub_neg):2d}) | Spec = {100*(1 - fp_s/len(sub_neg)):5.1f}% (FP={fp_s:2d}) | Mean UIS={mean_uis:.3f} | Mean dG={mean_dg:+.2f}")

    print("\n=== DISTRIBUTION SUMMARY (MEDIANS) ===")
    for lbl, grp in [("BIO_DIMERS", pos_ok), ("CRYSTAL_MONOMERS", neg_ok)]:
        bsas = sorted(r["BSA_A2"] for r in grp)
        uiss = sorted(r["UIS"] for r in grp)
        dgs  = sorted(r["dG_uni_kcal"] for r in grp)
        m = len(grp) // 2
        print(f"  {lbl:<18} | median BSA={bsas[m]:6.1f} A^2 | median UIS={uiss[m]:.3f} | median dG={dgs[m]:+6.2f} kcal/mol")

    fps = sorted([r for r in neg_ok if r["UIS"] >= 0.50], key=lambda r: r["UIS"], reverse=True)
    fns = sorted([r for r in pos_ok if r["UIS"] < 0.50], key=lambda r: r["UIS"])
    print(f"\n=== FALSE POSITIVES ON CRYSTAL MONOMERS (UIS >= 0.50, N={len(fps)}) ===")
    for r in fps[:10]:
        print(f"  {r['pdb_id']} {r['chain_pair']:<5} | UIS={r['UIS']:.3f} (old={r['UIS_old_sigma_cf']:.3f}) dG={r['dG_uni_kcal']:+6.2f} BSA={r['BSA_A2']:6.1f} SB/HB/HP={r['salt_bridges']}/{r['h_bonds']}/{r['hydrophobic_contacts']} | {r['protein_desc'][:42]}")
    print(f"\n=== FALSE NEGATIVES ON BIO DIMERS (UIS < 0.50, N={len(fns)}) ===")
    for r in fns[:10]:
        print(f"  {r['pdb_id']} {r['chain_pair']:<5} | UIS={r['UIS']:.3f} (old={r['UIS_old_sigma_cf']:.3f}) dG={r['dG_uni_kcal']:+6.2f} BSA={r['BSA_A2']:6.1f} SB/HB/HP={r['salt_bridges']}/{r['h_bonds']}/{r['hydrophobic_contacts']} | {r['protein_desc'][:42]}")

    summary = {
        "git_sha": "83f8c4e", "n_bio_dimers": len(pos_ok), "n_crystal_monomers": len(neg_ok),
        "sym_operator_dimers_excluded": n_sym_skip, "non_touching_asu_skipped": n_nocont,
        "auroc": metrics,
        "frozen_threshold_050": {"sens": round(sens_new, 4), "spec": round(spec_new, 4), "fpr": round(fp_new / len(neg_ok), 4), "tp": tp_new, "fp": fp_new},
        "old_sigma_cf_050": {"sens": round(sens_old, 4), "spec": round(spec_old, 4), "fpr": round(fp_old / len(neg_ok), 4), "tp": tp_old, "fp": fp_old},
        "elapsed_s": round(time.time() - t0, 1),
    }
    SUMMARY_JSON.write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"\n[SAVED] {RESULTS_CSV.name} & {SUMMARY_JSON.name} (Total elapsed: {time.time() - t0:.1f}s)")

if __name__ == "__main__":
    main()
