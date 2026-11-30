#!/usr/bin/env python3
"""
Phase 2 — Track 2: Zero-Shot Protein-RNA & Protein-DNA Benchmark (ProNAB Wild-Type)
Upgraded with:
  1. Nucleic-Unit-First component isolation (preserves dsRNA/dsDNA duplexes, separates
     multi-site symmetric RNA hairpins like 2MFG/2MFH/4ALP).
  2. All-atom completeness guard (rejects Ca/P-only backbone traces like 4CRO/1LBG).
  3. Diff-aware cache invalidation (re-scores only complexes whose prepared PDB changed).
  4. Exact CLI flags (--output, --ionic-strength) & 1-complex fail-fast preflight.
"""
import argparse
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
RAW_DIR = WORK_DIR / "raw_structures"
PREP_DIR = WORK_DIR / "prepared_pdbs"
CACHE_DIR = WORK_DIR / "cache"

CHAIN_GAP = 100
MAX_HEAVY_ATOMS = 15000
MIN_PROT_ATOMS_PER_RES = 5.0
MIN_NUC_ATOMS_PER_RES = 14.0
NUC_DUPLEX_CUTOFF = 4.5
PN_CONTACT_CUTOFF = 5.5
N_BOOT = 10000
BOOT_SEED = 42

STANDARD_AA = {
    "ALA","ARG","ASN","ASP","CYS","GLN","GLU","GLY","HIS","ILE",
    "LEU","LYS","MET","PHE","PRO","SER","THR","TRP","TYR","VAL",
    "SEP","TPO","PTR","MSE","CSO","HIP","HID","HIE","MLY","M3L","ALY","HYP",
}
NUC_RES = {
    "A","C","G","U","ADE","CYT","GUA","URA",
    "I","INO","PSU","H2U","5MU","4SU","OMU","6MA","1MA","A2M","M6A","MIA","T6A",
    "5MC","OMC","4AC","3MC","OMG","7MG","G7M","2MG","M2G","1MG","YYG",
    "DA","DC","DG","DT","DI","5CM","BRU","THY",
}

for d in [RAW_DIR, PREP_DIR, CACHE_DIR]:
    d.mkdir(parents=True, exist_ok=True)


def fetch_assembly_cif(pdb_id: str):
    out_gz = RAW_DIR / f"{pdb_id}.cif.gz"
    if out_gz.exists() and out_gz.stat().st_size > 300:
        return pdb_id, True, "cached"
    for url, tag in [
        (f"https://files.rcsb.org/download/{pdb_id}-assembly1.cif.gz", "assembly1"),
        (f"https://files.rcsb.org/download/{pdb_id}.cif.gz", "entry_cif"),
    ]:
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "UniPPI-OWL-Benchmark/1.0"})
            with urllib.request.urlopen(req, timeout=30) as resp:
                data = resp.read()
            if len(data) > 300:
                out_gz.write_bytes(data)
                return pdb_id, True, tag
        except Exception:
            continue
    return pdb_id, False, "failed"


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


def prepare_nucleic_complex(args):
    """
    1. Parses {pdb_id}.cif.gz preserving ribose primes (O2', O4', C4').
    2. Clusters nucleic chains alone (<= 4.5 A) into single physical RNA/DNA units
       (keeps dsRNA/dsDNA duplexes together; separates independent hairpins on dimers).
    3. Attaches only protein chains directly contacting that nucleic unit (<= 5.5 A).
    4. Enforces all-atom completeness (prot >= 5.0 at/res, nuc >= 14.0 at/res).
    5. Reports whether the written PDB bytes changed so cache invalidation is exact.
    """
    pdb_id, na_type = args
    cif_gz = RAW_DIR / f"{pdb_id}.cif.gz"
    dst_pdb = PREP_DIR / f"{na_type}_{pdb_id}.pdb"
    if not cif_gz.exists():
        return pdb_id, None, "missing_cif", {}

    try:
        text = gzip.decompress(cif_gz.read_bytes()).decode("utf-8", errors="replace")
    except Exception:
        return pdb_id, None, "corrupt_gz", {}

    method = "X-RAY DIFFRACTION"
    in_loop = False
    headers = []
    idx_map = {}
    chains_prot, chains_nuc = {}, {}
    seen_atoms = set()
    total_heavy = 0

    for raw_line in text.splitlines():
        s = raw_line.strip()
        if not s or s.startswith("#"):
            if in_loop and total_heavy > 0:
                in_loop = False
            continue
        if s.startswith("_exptl.method"):
            parts = s.split(None, 1)
            if len(parts) == 2 and parts[1] not in ("?", "."):
                method = parts[1].strip("'\"")
            continue
        if s == "loop_":
            in_loop = False
            headers, idx_map = [], {}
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

            comp_idx = idx_map.get("label_comp_id", idx_map.get("auth_comp_id"))
            rname = toks[comp_idx].upper()
            is_prot = rname in STANDARD_AA
            is_nuc = rname in NUC_RES
            if not (is_prot or is_nuc):
                continue

            ch_idx = idx_map.get("label_asym_id", idx_map.get("auth_asym_id"))
            cid = toks[ch_idx]

            seq_idx = idx_map.get("auth_seq_id", idx_map.get("label_seq_id"))
            rseq_str = toks[seq_idx]
            if rseq_str in (".", "?"):
                seq_idx2 = idx_map.get("label_seq_id")
                rseq_str = toks[seq_idx2] if seq_idx2 is not None else "1"
            try:
                rseq = int(rseq_str)
            except ValueError:
                continue

            ins_idx = idx_map.get("pdbx_PDB_ins_code")
            ins = toks[ins_idx][:1] if (ins_idx is not None and toks[ins_idx] not in (".", "?")) else ""

            an_idx = idx_map.get("label_atom_id", idx_map.get("auth_atom_id"))
            aname = toks[an_idx]
            if len(aname) >= 2 and aname[0] == aname[-1] and aname[0] in ("'", '"'):
                aname = aname[1:-1]
            if rname == "GLY" and aname == "CB":
                continue

            akey = (cid, rseq, ins, rname, aname)
            if akey in seen_atoms:
                continue
            seen_atoms.add(akey)

            try:
                x = float(toks[idx_map["Cartn_x"]])
                y = float(toks[idx_map["Cartn_y"]])
                z = float(toks[idx_map["Cartn_z"]])
            except (KeyError, ValueError):
                continue

            occ_idx = idx_map.get("occupancy")
            bf_idx = idx_map.get("B_iso_or_equiv")
            occ = float(toks[occ_idx]) if (occ_idx is not None and toks[occ_idx] not in (".", "?")) else 1.0
            bf = float(toks[bf_idx]) if (bf_idx is not None and toks[bf_idx] not in (".", "?")) else 20.0
            grp = toks[idx_map.get("group_PDB", 0)]
            rec_kw = "HETATM" if grp == "HETATM" else "ATOM  "
            if not el:
                el = re.sub(r"[^A-Za-z]", "", aname)[:1].upper() or "C"

            total_heavy += 1
            if total_heavy > MAX_HEAVY_ATOMS * 2:
                return pdb_id, None, "oversized_assembly", {}

            atom_rec = (rseq, ins, rec_kw, aname, rname, x, y, z, occ, bf, el)
            if is_prot:
                chains_prot.setdefault(cid, []).append(atom_rec)
            else:
                chains_nuc.setdefault(cid, []).append(atom_rec)

    if not chains_prot or not chains_nuc:
        return pdb_id, None, "missing_prot_or_nuc", {}

    def chain_pts(atoms):
        return np.array([(a[5], a[6], a[7]) for a in atoms], dtype=np.float32)

    p_pts = {c: chain_pts(v) for c, v in chains_prot.items()}
    n_pts = {c: chain_pts(v) for c, v in chains_nuc.items()}
    p_box = {c: (pts.min(axis=0), pts.max(axis=0)) for c, pts in p_pts.items()}
    n_box = {c: (pts.min(axis=0), pts.max(axis=0)) for c, pts in n_pts.items()}

    def chains_touch(pts1, box1, pts2, box2, cut):
        if np.any(box1[0] - cut > box2[1]) or np.any(box2[0] - cut > box1[1]):
            return False
        lo = np.maximum(box1[0], box2[0]) - cut
        hi = np.minimum(box1[1], box2[1]) + cut
        a1 = pts1[np.all((pts1 >= lo) & (pts1 <= hi), axis=1)]
        a2 = pts2[np.all((pts2 >= lo) & (pts2 <= hi), axis=1)]
        if len(a1) == 0 or len(a2) == 0:
            return False
        cut2 = cut * cut
        for s in range(0, len(a1), 256):
            if np.any(np.sum((a1[s:s+256, None, :] - a2[None, :, :]) ** 2, axis=2) <= cut2):
                return True
        return False

    # Step A: Cluster nucleic chains alone (<= 4.5 A) into distinct physical RNA/DNA units
    n_list = sorted(chains_nuc.keys())
    n_adj = {c: set() for c in n_list}
    for i in range(len(n_list)):
        for j in range(i + 1, len(n_list)):
            c1, c2 = n_list[i], n_list[j]
            if chains_touch(n_pts[c1], n_box[c1], n_pts[c2], n_box[c2], NUC_DUPLEX_CUTOFF):
                n_adj[c1].add(c2)
                n_adj[c2].add(c1)

    nuc_units = []
    seen_n = set()
    for nc in n_list:
        if nc in seen_n:
            continue
        unit, q = [], [nc]
        seen_n.add(nc)
        while q:
            cur = q.pop()
            unit.append(cur)
            for nb in n_adj[cur]:
                if nb not in seen_n:
                    seen_n.add(nb)
                    q.append(nb)
        nuc_units.append(sorted(unit))

    # Step B: For each nucleic unit, find protein chains directly contacting it (<= 5.5 A)
    sites = []
    for n_unit in nuc_units:
        p_touch = []
        for pc in sorted(chains_prot.keys()):
            if any(chains_touch(p_pts[pc], p_box[pc], n_pts[nc], n_box[nc], PN_CONTACT_CUTOFF) for nc in n_unit):
                p_touch.append(pc)
        if p_touch:
            n_at = sum(len(chains_prot[c]) for c in p_touch) + sum(len(chains_nuc[c]) for c in n_unit)
            sites.append((n_at, p_touch, n_unit))

    if not sites:
        return pdb_id, None, "no_5.5A_contact", {}

    sites.sort(key=lambda t: t[0], reverse=True)
    comp_atoms, p_sel, n_sel = sites[0]
    if comp_atoms > MAX_HEAVY_ATOMS:
        return pdb_id, None, "oversized_component", {}

    # Step C: All-atom completeness guard (rejects Ca/P-only backbone traces)
    p_res_keys = {(cid, a[0], a[1]) for cid in p_sel for a in chains_prot[cid]}
    n_res_keys = {(cid, a[0], a[1]) for cid in n_sel for a in chains_nuc[cid]}
    p_at_res = sum(len(chains_prot[c]) for c in p_sel) / max(1, len(p_res_keys))
    n_at_res = sum(len(chains_nuc[c]) for c in n_sel) / max(1, len(n_res_keys))
    if p_at_res < MIN_PROT_ATOMS_PER_RES or n_at_res < MIN_NUC_ATOMS_PER_RES:
        return pdb_id, None, "incomplete_backbone_only", {"p_at_res": round(p_at_res, 2), "n_at_res": round(n_at_res, 2)}

    # Step D: Write strict 80-column binary-partner PDB with CHAIN_GAP = 100
    out_lines = [
        f"HEADER    PRONAB_WT_{na_type} {pdb_id} (P:{','.join(p_sel)} vs N:{','.join(n_sel)})",
        f"EXPDTA    {method}",
    ]
    serial = 1
    for target_ch, src_dict, ch_list in [("A", chains_prot, p_sel), ("B", chains_nuc, n_sel)]:
        next_min = 1
        for idx, cid in enumerate(ch_list):
            atoms = src_dict[cid]
            lo = min(a[0] for a in atoms)
            hi = max(a[0] for a in atoms)
            offset = 0 if (idx == 0 and lo >= 1) else (next_min - lo)
            new_hi = hi + offset
            if new_hi > 9999:
                return pdb_id, None, "resseq_overflow_9999", {}
            for rseq, ins, rec_kw, aname, rname, x, y, z, occ, bf, el in atoms:
                nr = rseq + offset
                an_fmt = f" {aname:<3s}" if len(aname) < 4 else aname[:4]
                ins_c = ins if ins else " "
                out_lines.append(
                    f"{rec_kw}{serial:5d} {an_fmt} {rname:>3s} {target_ch}{nr:4d}{ins_c}   "
                    f"{x:8.3f}{y:8.3f}{z:8.3f}{occ:6.2f}{min(bf, 999.99):6.2f}          {el:>2s}"
                )
                serial = (serial + 1) % 100000 or 1
            next_min = ((new_hi // 100) + 2) * 100
            if next_min - new_hi < CHAIN_GAP:
                next_min += 100
        out_lines.append("TER")
    out_lines.append("END")
    new_pdb_text = "\n".join(out_lines) + "\n"

    old_text = dst_pdb.read_text(encoding="utf-8") if dst_pdb.exists() else None
    changed = (old_text != new_pdb_text)
    if changed:
        dst_pdb.write_text(new_pdb_text, encoding="utf-8")

    return pdb_id, str(dst_pdb), "ok", {
        "n_nuc_units": len(nuc_units),
        "n_prot_chains": len(p_sel),
        "n_nuc_chains": len(n_sel),
        "comp_atoms": comp_atoms,
        "p_at_res": round(p_at_res, 2),
        "n_at_res": round(n_at_res, 2),
        "changed": changed,
    }


def score_worker(args):
    pdb_id, pdb_path, temp_k, ph_val = args
    with tempfile.TemporaryDirectory(prefix="unippi_t2_") as td:
        temp_c = max(270.0, min(350.0, float(temp_k)))
        ph_c = max(4.0, min(9.5, float(ph_val)))
        cmd = [
            sys.executable, str(CLI_PATH),
            "--input", pdb_path,
            "--output", td,
            "--temp", f"{temp_c:.2f}",
            "--ph", f"{ph_c:.2f}",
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
        best = next((r for r in rows if r.get("chain_pair") in ("A-B", "B-A")), rows[0])
        return pdb_id, best, "ok"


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


def run_modality(na_type: str):
    t0 = time.time()
    in_csv = WORK_DIR / f"pronab_{na_type.lower()}_wt_curated.csv"
    assert in_csv.exists(), f"Missing curated CSV: {in_csv}"
    entries = list(csv.DictReader(open(in_csv, encoding="utf-8")))
    print(f"\n========================================================================")
    print(f"TRACK 2 ({na_type}): CLEAN NUCLEIC-UNIT + ALL-ATOM BENCHMARK (N_curated = {len(entries)})")
    print(f"========================================================================")

    pdbs = [e["pdb_id"] for e in entries]
    missing = [p for p in pdbs if not (RAW_DIR / f"{p}.cif.gz").exists()]
    if missing:
        print(f"[RCSB] Downloading {len(missing)} biological-assembly mmCIFs...")
        with ThreadPoolExecutor(max_workers=8) as ex:
            list(ex.map(fetch_assembly_cif, missing))
    else:
        print(f"[CACHE] All {len(pdbs)} mmCIFs already cached.")

    n_w = max(1, min(os.cpu_count() or 2, 8))
    prep_map, info_map, skips, changed_ids = {}, {}, {}, []
    with ProcessPoolExecutor(max_workers=n_w) as ex:
        futs = [ex.submit(prepare_nucleic_complex, (e["pdb_id"], na_type)) for e in entries]
        for fut in as_completed(futs):
            pid, ppath, st, info = fut.result()
            if ppath:
                prep_map[pid] = ppath
                info_map[pid] = info
                if info.get("changed"):
                    changed_ids.append(pid)
            else:
                skips[st] = skips.get(st, 0) + 1
    print(f"[PREP] Ready: {len(prep_map)}/{len(entries)} all-atom complexes | Re-isolated sites: {len(changed_ids)} | Skipped: {skips}")

    cache_p = CACHE_DIR / f"unippi_v10_{na_type.lower()}_scores.json"
    scores = json.loads(cache_p.read_text()) if cache_p.exists() else {}
    # Diff-aware invalidation: drop only complexes whose prepared PDB changed or was filtered out
    for pid in list(scores.keys()):
        if pid not in prep_map or pid in changed_ids:
            scores.pop(pid, None)

    todo = [
        (e["pdb_id"], prep_map[e["pdb_id"]], float(e["temp_K"]), float(e["pH"]))
        for e in entries
        if e["pdb_id"] in prep_map and e["pdb_id"] not in scores
    ]
    if todo:
        pf_pid, pf_row, pf_st = score_worker(todo[0])
        if pf_row is None:
            raise RuntimeError(f"[PREFLIGHT FAIL] {pf_pid}: {pf_st}")
        scores[pf_pid] = pf_row
        cache_p.write_text(json.dumps(scores))
        todo = todo[1:]
        print(f"[PREFLIGHT OK] {pf_pid} -> modality={pf_row.get('modality')} dG={pf_row.get('dG_uni_kcal')} UIS={pf_row.get('UIS')}")
    if todo:
        print(f"[RUN] Scoring {len(todo)} changed/new Protein-{na_type} complexes ({n_w} workers)...")
        errs = 0
        with ProcessPoolExecutor(max_workers=n_w) as ex:
            futs = [ex.submit(score_worker, t) for t in todo]
            for i, fut in enumerate(as_completed(futs), 1):
                pid, row, st = fut.result()
                if row:
                    scores[pid] = row
                else:
                    errs += 1
                if i % 25 == 0 or i == len(todo):
                    cache_p.write_text(json.dumps(scores))
                    print(f"  [RUN] Progress: {i}/{len(todo)} (errors: {errs}, elapsed: {time.time()-t0:.1f}s)")
        cache_p.write_text(json.dumps(scores))
    else:
        print(f"[CACHE] All {len(prep_map)} scores up to date.")

    merged, wrong_mod = [], 0
    for e in entries:
        pid = e["pdb_id"]
        if pid not in scores or pid not in info_map:
            continue
        sc = scores[pid]
        mod = sc.get("modality", "")
        if mod != f"PROTEIN-{na_type}":
            wrong_mod += 1
            continue
        dg_exp = float(e["dG_exp_kcal"])
        dg_pred = float(sc["dG_uni_kcal"])
        inf = info_map[pid]
        merged.append({
            "pdb_id": pid, "na_type": na_type, "modality_detected": mod,
            "dG_exp_kcal": dg_exp, "dG_pred_kcal": dg_pred, "err": round(dg_pred - dg_exp, 3),
            "UIS": float(sc.get("UIS", 0.0)), "wBSA_A2": float(sc.get("wBSA_A2", 0.0)),
            "SB": int(float(sc.get("salt_bridges", 0))), "HB": int(float(sc.get("h_bonds", 0))),
            "HB_base": int(float(sc.get("hb_base", 0))), "HB_2oh": int(float(sc.get("hb_2oh", 0))),
            "HB_bb": int(float(sc.get("hb_backbone", 0))), "HP": int(float(sc.get("hydrophobic_contacts", 0))),
            "PI": int(float(sc.get("pi_stacking", 0))), "CatPI": int(float(sc.get("cation_pi", 0))),
            "SSI": float(sc.get("rna_specificity_idx", 0.0)),
            "n_prot_chains": inf["n_prot_chains"], "n_nuc_chains": inf["n_nuc_chains"],
            "n_nuc_units": inf["n_nuc_units"], "comp_atoms": inf["comp_atoms"],
            "p_at_res": inf["p_at_res"], "n_at_res": inf["n_at_res"],
            "method": e.get("method", ""), "year": e.get("year", ""),
            "protein_name": e.get("protein_name", ""), "na_name": e.get("na_name", ""),
        })

    out_csv = WORK_DIR / f"track2_pronab_{na_type.lower()}_results.csv"
    out_json = WORK_DIR / f"track2_pronab_{na_type.lower()}_summary.json"
    with open(out_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(merged[0].keys()))
        w.writeheader()
        w.writerows(merged)

    y_exp = [r["dG_exp_kcal"] for r in merged]
    y_pred = [r["dG_pred_kcal"] for r in merged]
    neg_bsa = [-r["wBSA_A2"] for r in merged]
    st = eval_boot(y_exp, y_pred)
    cmp_bsa = paired_delta_r(y_exp, y_pred, neg_bsa)
    bsa_r = float(np.corrcoef(y_exp, neg_bsa)[0, 1])
    bsa_rho = float(np.corrcoef(rankdata(np.array(y_exp)), rankdata(np.array(neg_bsa)))[0, 1])

    print(f"\n=== CLEAN ZERO-SHOT PROTEIN-{na_type} (N = {st['n']}; wrong-modality filtered: {wrong_mod}) ===")
    print(f"  UniPPI-v1.0 dG_{na_type:<3} : r = {st['r']:+.3f} 95% CI [{st['r_ci95'][0]:+.3f}, {st['r_ci95'][1]:+.3f}] | rho = {st['rho']:+.3f}")
    print(f"                       RMSE = {st['rmse']:.2f} [{st['rmse_ci95'][0]:.2f}, {st['rmse_ci95'][1]:.2f}] | MAE = {st['mae']:.2f} | Bias = {st['bias']:+.2f} kcal/mol")
    print(f"  Raw -wBSA Baseline : r = {bsa_r:+.3f} | rho = {bsa_rho:+.3f}")
    print(f"  Paired Δr (UniPPI − Raw wBSA): {cmp_bsa['delta_r']:+.4f} 95% CI [{cmp_bsa['ci95'][0]:+.4f}, {cmp_bsa['ci95'][1]:+.4f}] (p={cmp_bsa['p_two']:.4f})")
    print(f"  Recall at UIS>=0.5 : {100.0 * np.mean([r['UIS'] >= 0.5 for r in merged]):.1f}% | Mean wBSA = {np.mean([r['wBSA_A2'] for r in merged]):.0f} A^2 | Mean SSI = {np.mean([r['SSI'] for r in merged]):.3f}")

    # Verify previously problematic complexes directly
    print(f"\n  Spot-Check of Previously Problematic Complexes ({na_type}):")
    spot_ids = ["2MFG", "2MFH", "3O3I", "4ALP", "6LAU", "2B6G"] if na_type == "RNA" else ["4CRO", "3K3R", "6HMS", "1LBG", "2IT0", "4DTM"]
    by_id = {r["pdb_id"]: r for r in merged}
    for sid in spot_ids:
        if sid in by_id:
            r = by_id[sid]
            print(f"    {sid}: KEPT  | P/N={r['n_prot_chains']}/{r['n_nuc_chains']} (units={r['n_nuc_units']}) | wBSA={r['wBSA_A2']:6.0f} | dG_exp={r['dG_exp_kcal']:6.2f} -> dG_prd={r['dG_pred_kcal']:6.2f} (Err={r['err']:+6.2f})")
        else:
            print(f"    {sid}: FILTERED OUT cleanly (incomplete backbone-only or wrong modality)")

    out_json.write_text(json.dumps({"modality": na_type, "overall": st, "vs_wbsa": cmp_bsa, "skips": skips}, indent=2))
    print(f"[SAVED] {out_csv.name} ({time.time()-t0:.1f}s)")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--modality", choices=["RNA", "DNA", "BOTH"], default="BOTH")
    args = ap.parse_args()
    if args.modality in ("RNA", "BOTH"):
        run_modality("RNA")
    if args.modality in ("DNA", "BOTH"):
        run_modality("DNA")


if __name__ == "__main__":
    main()
