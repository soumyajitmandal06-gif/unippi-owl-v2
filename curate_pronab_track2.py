#!/usr/bin/env python3
"""
Extracts & cross-validates Wild-Type Protein-RNA and Protein-DNA datasets from ProNAB.
Re-queries results.php cleanly with explicit display columns (PDB_complex, dG_wild, Kd_wild,
Temperature, pH, Stoichiometry, Method, Year, Protein_Name, Nucleic_acid_Name) and verifies
dG vs R*T*ln(Kd) thermodynamic consistency before Track 2 scoring.
"""
import csv
import math
import re
import urllib.parse
import urllib.request
from html.parser import HTMLParser
from pathlib import Path
import numpy as np

WORK = Path(__file__).resolve().parent
CAND = WORK / "raw_candidates"
HTML_INDEX = CAND / "pronab_index.html"
RESULTS_URL = "https://web.iitm.ac.in/bioinfo2/pronab/results.php"
BASE_URL = "https://web.iitm.ac.in/bioinfo2/pronab/"
R_GAS_KCAL = 1.98720425864083e-3


class TableParser(HTMLParser):
    """Extracts all HTML tables as lists of rows -> lists of cell strings."""
    def __init__(self):
        super().__init__()
        self.tables = []
        self._tbl_stack = []
        self._in_cell = False
        self._buf = []

    def handle_starttag(self, tag, attrs):
        t = tag.lower()
        if t == "table":
            tbl = []
            self._tbl_stack.append(tbl)
            self.tables.append(tbl)
        elif t == "tr" and self._tbl_stack:
            self._tbl_stack[-1].append([])
        elif t in ("td", "th") and self._tbl_stack and self._tbl_stack[-1]:
            self._in_cell = True
            self._buf = []

    def handle_data(self, data):
        if self._in_cell:
            self._buf.append(data)

    def handle_endtag(self, tag):
        t = tag.lower()
        if t in ("td", "th") and self._in_cell:
            txt = " ".join("".join(self._buf).split())
            self._tbl_stack[-1][-1].append(txt)
            self._in_cell = False
            self._buf = []
        elif t == "table" and self._tbl_stack:
            self._tbl_stack.pop()


def get_ncforminfo():
    html = HTML_INDEX.read_text(encoding="utf-8", errors="replace")
    m = re.search(r'id="myform"[\s\S]*?name="__ncforminfo"[^>]*value="([^"]+)"', html, flags=re.I)
    return m.group(1) if m else ""


def query_pronab_wt(na_type: str, out_html: Path):
    """Queries ProNAB results.php for Wild-Type Protein-RNA or Protein-DNA with full metadata columns."""
    ncinfo = get_ncforminfo()
    cols = [
        "Protein_Name", "Swissprot_id", "Mutation_protein",
        "Nucleic_acid_Name", "Type_nuc", "Mutation_nucleic_acid",
        "PDB_complex", "pH", "Temperature", "Method",
        "dG_wild", "Kd_wild", "Stoichiometry", "Year", "Pubmed",
    ]
    payload = [
        ("type_protein_tx", "wild"),
        ("from_protein_tx", ""), ("to_protein_tx", ""), ("Sec_str_tx", ""),
        ("Type_nuc_tx", na_type),
        ("type_na_tx", "wild"),
        ("from_na_tx", ""), ("to_na_tx", ""),
        ("RSA_complex_tx", ""), ("Method_tx", ""),
        ("csort1", "dg_wild"), ("csort2", "Entry_id"), ("csort3", "Entry_id"), ("csort4", "Entry_id"),
        ("condition", "AND"), ("sorting", "ASC"),
        ("Submit", "Submit"),
        ("ncformfield", ""),
    ]
    if ncinfo:
        payload.append(("__ncforminfo", ncinfo))
    for c in cols:
        payload.append(("dissearch[]", c))

    req = urllib.request.Request(
        RESULTS_URL,
        data=urllib.parse.urlencode(payload).encode("utf-8"),
        headers={
            "User-Agent": "UniPPI-OWL-Benchmark/1.0",
            "Content-Type": "application/x-www-form-urlencoded",
            "Referer": BASE_URL,
        },
    )
    print(f"[POST] Querying ProNAB Wild-Type {na_type} (full columns)...")
    with urllib.request.urlopen(req, timeout=60) as resp:
        body = resp.read().decode("utf-8", errors="replace")
    out_html.write_text(body, encoding="utf-8")
    print(f"  [OK] Saved {out_html.name} ({len(body):,} bytes)")
    return body


def extract_best_data_table(html: str):
    tp = TableParser()
    tp.feed(html)
    # Pick the table with the most rows that has >= 5 columns
    best = []
    for tbl in tp.tables:
        valid_rows = [r for r in tbl if len(r) >= 5]
        if len(valid_rows) > len(best):
            best = valid_rows
    return best


def parse_float(val: str):
    if not val:
        return None
    s = val.strip()
    if s.startswith(">") or s.startswith("<") or s.lower() in ("-", "na", "n/a", "none", "nd", "nb"):
        return None
    m = re.search(r"(-?\d+(?:\.\d+)?(?:[eE][+-]?\d+)?)", s)
    return float(m.group(1)) if m else None


def curate_modality(na_type: str, html_text: str, out_csv: Path):
    rows = extract_best_data_table(html_text)
    if len(rows) < 5:
        print(f"  [WARN] {na_type}: only {len(rows)} table rows found.")
        return
    headers = rows[0]
    data_rows = rows[1:]
    print(f"\n=== {na_type} RAW TABLE: {len(data_rows):,} rows | {len(headers)} columns ===")
    print(f"  Headers: {headers}")
    for i, r in enumerate(data_rows[:5], 1):
        print(f"  Sample {i}: {r}")

    # Map column indices flexibly
    hlow = [h.lower() for h in headers]
    def find_col(*keys):
        for idx, h in enumerate(hlow):
            if any(k in h for k in keys):
                return idx
        return None

    idx_pdb  = find_col("pdb")
    idx_dg   = find_col("dg", "Δg", "free energy")
    idx_kd   = find_col("kd")
    idx_temp = find_col("temp")
    idx_ph   = find_col("ph")
    idx_mutp = find_col("protein mutation", "mutation_protein", "mutation (protein)")
    idx_mutn = find_col("nucleic", "mutation_nucleic", "na mutation")
    idx_stoi = find_col("stoich")
    idx_meth = find_col("method")
    idx_year = find_col("year")
    idx_pnm  = find_col("protein name", "protein_name")
    idx_nnm  = find_col("nucleic acid name", "nucleic_acid_name")

    # Fallback: identify PDB column by regex if header wording differs
    if idx_pdb is None:
        scores = [sum(1 for r in data_rows[:200] if idx < len(r) and re.search(r"\b[1-9][A-Za-z0-9]{3}\b", r[idx])) for idx in range(len(headers))]
        idx_pdb = int(np.argmax(scores)) if max(scores) > 5 else None

    curated = {}
    unit_diffs = []
    n_with_pdb = 0
    n_valid = 0
    raw_pdb_samples = set()

    for r in data_rows:
        if idx_pdb is None or idx_pdb >= len(r):
            continue
        pdb_cell = r[idx_pdb].strip()
        m_pdb = re.search(r"\b([1-9][A-Za-z0-9]{3})\b", pdb_cell)
        if not m_pdb:
            continue
        n_with_pdb += 1
        pdb_id = m_pdb.group(1).upper()
        if len(raw_pdb_samples) < 10:
            raw_pdb_samples.add(pdb_cell[:30])

        temp_v = parse_float(r[idx_temp]) if (idx_temp is not None and idx_temp < len(r)) else None
        temp_k = temp_v if (temp_v is not None and 260.0 <= temp_v <= 350.0) else (temp_v + 273.15 if (temp_v is not None and 0.0 <= temp_v <= 65.0) else 298.15)
        ph_v = parse_float(r[idx_ph]) if (idx_ph is not None and idx_ph < len(r)) else None
        ph_val = ph_v if (ph_v is not None and 3.0 <= ph_v <= 10.5) else 7.2

        dg_v = parse_float(r[idx_dg]) if (idx_dg is not None and idx_dg < len(r)) else None
        kd_v = parse_float(r[idx_kd]) if (idx_kd is not None and idx_kd < len(r)) else None

        dg_from_kd = None
        if kd_v is not None and 1e-16 < kd_v < 1.0:
            dg_from_kd = R_GAS_KCAL * temp_k * math.log(kd_v)

        # Cross-validate units when both dG and Kd are present
        if dg_v is not None and -25.0 <= dg_v <= -1.0 and dg_from_kd is not None:
            unit_diffs.append(abs(dg_v - dg_from_kd))

        dg_final = dg_v if (dg_v is not None and -25.0 <= dg_v <= -1.0) else dg_from_kd
        if dg_final is None:
            continue

        n_valid += 1
        rec = curated.setdefault(pdb_id, {
            "pdb_id": pdb_id, "pdb_cell_raw": pdb_cell, "dgs": [], "temps": [], "phs": [],
            "stoich": (r[idx_stoi] if idx_stoi is not None and idx_stoi < len(r) else ""),
            "method": (r[idx_meth] if idx_meth is not None and idx_meth < len(r) else ""),
            "year": (r[idx_year] if idx_year is not None and idx_year < len(r) else ""),
            "protein_name": (r[idx_pnm] if idx_pnm is not None and idx_pnm < len(r) else ""),
            "na_name": (r[idx_nnm] if idx_nnm is not None and idx_nnm < len(r) else ""),
        })
        rec["dgs"].append(dg_final)
        rec["temps"].append(temp_k)
        rec["phs"].append(ph_val)

    out_rows = []
    for pid, rec in sorted(curated.items()):
        dgs = np.array(rec["dgs"], float)
        out_rows.append({
            "pdb_id": pid,
            "na_type": na_type,
            "pdb_cell_raw": rec["pdb_cell_raw"],
            "n_assays": len(dgs),
            "dG_exp_kcal": round(float(np.median(dgs)), 3),
            "dG_exp_iqr": round(float(np.percentile(dgs, 75) - np.percentile(dgs, 25)), 3) if len(dgs) > 1 else 0.0,
            "temp_K": round(float(np.median(rec["temps"])), 2),
            "pH": round(float(np.median(rec["phs"])), 2),
            "stoichiometry": rec["stoich"],
            "method": rec["method"],
            "year": rec["year"],
            "protein_name": rec["protein_name"][:60],
            "na_name": rec["na_name"][:60],
        })

    if out_rows:
        with open(out_csv, "w", newline="", encoding="utf-8") as f:
            w = csv.DictWriter(f, fieldnames=list(out_rows[0].keys()))
            w.writeheader()
            w.writerows(out_rows)

    print(f"  Rows with 4-char PDB : {n_with_pdb:,} | Valid dG/Kd rows : {n_valid:,} | UNIQUE PDBs : {len(out_rows)}")
    print(f"  Sample PDB_complex cells: {sorted(raw_pdb_samples)[:8]}")
    if unit_diffs:
        print(f"  [UNIT CHECK] |dG_table - R*T*ln(Kd)| across {len(unit_diffs)} paired rows: median={np.median(unit_diffs):.3f}, 90th%={np.percentile(unit_diffs,90):.3f} kcal/mol")
    if out_rows:
        dgs_all = [x["dG_exp_kcal"] for x in out_rows]
        print(f"  dG_exp range: [{min(dgs_all):.2f}, {max(dgs_all):.2f}] kcal/mol (median {np.median(dgs_all):.2f}) -> saved {out_csv.name}")


def main():
    rna_html_p = CAND / "pronab_wt_rna_full.html"
    dna_html_p = CAND / "pronab_wt_dna_full.html"
    rna_html = query_pronab_wt("RNA", rna_html_p)
    dna_html = query_pronab_wt("DNA", dna_html_p)
    curate_modality("RNA", rna_html, WORK / "pronab_rna_wt_curated.csv")
    curate_modality("DNA", dna_html, WORK / "pronab_dna_wt_curated.csv")


if __name__ == "__main__":
    main()
