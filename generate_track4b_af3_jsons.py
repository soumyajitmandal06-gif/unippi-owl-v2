#!/usr/bin/env python3
"""
Phase 2 Track 4B Generator: 24 Authentic AlphaFold 3 Server Jobs
  - 12 Constitutive (PTM-independent) IDR-flanked / SLiM-mediated biological binders
  - 12 Cross-Compartment, Disorder-Matched Non-Binder Decoys (exact same 12 IDR chains B)
"""
import csv
import json
import random
import time
import urllib.error
import urllib.request
from pathlib import Path

OUT_DIR = Path(__file__).resolve().parent / "track4b_af3_inputs"
IND_DIR = OUT_DIR / "individual"
IND_DIR.mkdir(parents=True, exist_ok=True)

POSITIVES = [
    ("POS01_MDM2_p53",     "Q00987", 1,   491, "MDM2_FL",       "P04637", 1,    393,  "p53_FL",        "p53 N-term TAD1 (17-29) flanked by long N/C IDRs"),
    ("POS02_KEAP1_NRF2",   "Q14145", 321, 624, "KEAP1_Kelch",   "Q16236", 1,    200,  "NRF2_Neh2",     "Disordered Neh2 ETGE/DLG motifs"),
    ("POS03_BCLxL_PUMA",   "Q07817", 1,   233, "BCLxL_FL",      "Q9BXH1", 1,    193,  "PUMA_FL",       "Full-length disordered BH3-only PUMA"),
    ("POS04_MCL1_NOXA",    "Q07820", 1,   350, "MCL1_FL",       "Q13794", 1,    54,   "NOXA_FL",       "Full-length MCL1 (170aa IDR) + disordered NOXA"),
    ("POS05_CCNA2_p27",    "P20248", 171, 432, "CyclinA2_box",  "P46527", 1,    198,  "p27_FL",        "Full-length disordered p27 RXL motif"),
    ("POS06_CBPKIX_MYB",   "Q92793", 586, 672, "CBP_KIX",       "P10242", 190,  370,  "cMYB_TAD",      "Constitutive disordered c-Myb TAD helix"),
    ("POS07_WDR5_KMT2A",   "P61964", 1,   334, "WDR5_FL",       "Q03164", 3745, 3850, "KMT2A_WIN_IDR", "Disordered WIN motif (3762-3770) + flanking tails"),
    ("POS08_SPOP_DAXX",    "O43791", 1,   374, "SPOP_FL",       "Q9UER7", 570,  740,  "DAXX_C_IDR",    "Disordered C-term SBC motif in DAXX"),
    ("POS09_PCNA_p21",     "P12004", 1,   261, "PCNA_FL",       "P38936", 1,    164,  "p21_FL",        "Full-length disordered p21 PIP-box"),
    ("POS10_LC3B_p62",     "Q9GZQ8", 1,   125, "LC3B_FL",       "Q13501", 250,  440,  "p62_LIR_IDR",   "Disordered p62 LIR motif (335-341) in 190aa IDR"),
    ("POS11_RB1_E2F1",     "P06400", 372, 787, "RB1_Pocket",    "Q01094", 1,    437,  "E2F1_FL",       "Full-length E2F1 C-term IDR transactivation motif"),
    ("POS12_CTNNB1_TCF7L2","P35222", 140, 664, "CTNNB1_Arm",    "Q9NQB0", 1,    150,  "TCF7L2_N_IDR",  "Disordered N-term CBD + 100aa flanking IDR"),
]

DECOYS = [
    ("NEG01_SERPINA1_p53",  "P01009", 25,  418, "A1AT_secreted", "P04637", 1,    393,  "p53_FL",        "Secreted plasma serpin vs nuclear p53 IDR"),
    ("NEG02_TFN_NRF2",      "P02787", 20,  350, "Transferrin_N", "Q16236", 1,    200,  "NRF2_Neh2",     "Secreted plasma iron carrier vs NRF2 Neh2 IDR"),
    ("NEG03_CA2_PUMA",      "P00918", 2,   260, "CA2_cytosol",   "Q9BXH1", 1,    193,  "PUMA_FL",       "Erythrocyte carbonic anhydrase vs PUMA IDR"),
    ("NEG04_ALB_NOXA",      "P02768", 25,  390, "Albumin_D1D2",  "Q13794", 1,    54,   "NOXA_FL",       "Secreted plasma albumin vs mitochondrial NOXA"),
    ("NEG05_PRSS1_p27",     "P07477", 24,  247, "Trypsin1_sec",  "P46527", 1,    198,  "p27_FL",        "Secreted digestive protease vs nuclear p27 IDR"),
    ("NEG06_LYZ_MYB",       "P61626", 19,  148, "LysozymeC_sec", "P10242", 190,  370,  "cMYB_TAD",      "Secreted antimicrobial enzyme vs nuclear c-Myb"),
    ("NEG07_APOH_KMT2A",    "P02749", 20,  345, "Beta2GP1_sec",  "Q03164", 3745, 3850, "KMT2A_WIN_IDR", "Secreted plasma glycoprotein vs nuclear KMT2A"),
    ("NEG08_F2_DAXX",       "P00734", 364, 622, "Thrombin_sec",  "Q9UER7", 570,  740,  "DAXX_C_IDR",    "Secreted coagulation protease vs nuclear DAXX"),
    ("NEG09_RBP4_p21",      "P02753", 19,  201, "RBP4_secreted", "P38936", 1,    164,  "p21_FL",        "Secreted plasma retinol carrier vs nuclear p21"),
    ("NEG10_RNASE1_p62",    "P07998", 29,  156, "RNase1_sec",    "Q13501", 250,  440,  "p62_LIR_IDR",   "Secreted pancreatic RNase vs cytosolic p62 IDR"),
    ("NEG11_MB_E2F1",       "P02144", 2,   154, "Myoglobin",     "Q01094", 1,    437,  "E2F1_FL",       "Muscle O2-binding globin vs nuclear E2F1 IDR"),
    ("NEG12_AK1_TCF7L2",    "P00568", 2,   194, "AK1_metabolic", "Q9NQB0", 1,    150,  "TCF7L2_N_IDR",  "Cytosolic adenylate kinase vs nuclear TCF7L2"),
]

SEQ_CACHE = {}
def fetch_uniprot_seq(acc: str, retries: int = 5) -> str:
    if acc in SEQ_CACHE:
        return SEQ_CACHE[acc]
    url = f"https://rest.uniprot.org/uniprotkb/{acc}.fasta"
    for attempt in range(retries):
        req = urllib.request.Request(url, headers={"User-Agent": "UniPPI-OWL-Track4B/1.0"})
        try:
            with urllib.request.urlopen(req, timeout=35) as resp:
                txt = resp.read().decode("utf-8")
            seq = "".join(ln.strip() for ln in txt.splitlines() if ln.strip() and not ln.startswith(">"))
            assert len(seq) > 30 and all(c in "ACDEFGHIKLMNPQRSTVWY" for c in seq), f"Unexpected sequence for {acc}"
            SEQ_CACHE[acc] = seq
            return seq
        except (urllib.error.URLError, TimeoutError, OSError) as e:
            if attempt < retries - 1:
                time.sleep(min(15.0, 1.5 * (2 ** attempt)) + random.uniform(0.1, 0.6))
                continue
            raise RuntimeError(f"Failed fetching UniProt {acc}: {e}") from e

def build_jobs(spec_list, label):
    jobs, manifest_rows = [], []
    for job_id, acc_a, s_a, e_a, nm_a, acc_b, s_b, e_b, nm_b, note in spec_list:
        full_a = fetch_uniprot_seq(acc_a)
        full_b = fetch_uniprot_seq(acc_b)
        seq_a = full_a[s_a - 1 : min(e_a, len(full_a))]
        seq_b = full_b[s_b - 1 : min(e_b, len(full_b))]
        assert len(seq_a) >= 40 and len(seq_b) >= 40, f"Slice too short on {job_id}"
        job_obj = {
            "name": job_id,
            "modelSeeds": [1],
            "sequences": [
                {"proteinChain": {"sequence": seq_a, "count": 1}},
                {"proteinChain": {"sequence": seq_b, "count": 1}},
            ],
            "dialect": "alphafoldserver",
            "version": 1,
        }
        jobs.append(job_obj)
        (IND_DIR / f"{job_id}.json").write_text(json.dumps([job_obj], indent=2), encoding="utf-8")
        manifest_rows.append({
            "job_id": job_id, "label": label, "class": "IDR_BINDER" if label == 1 else "CROSS_COMPARTMENT_DECOY",
            "uniprot_A": acc_a, "range_A": f"{s_a}-{min(e_a, len(full_a))}", "len_A": len(seq_a), "name_A": nm_a,
            "uniprot_B": acc_b, "range_B": f"{s_b}-{min(e_b, len(full_b))}", "len_B": len(seq_b), "name_B": nm_b,
            "total_aa": len(seq_a) + len(seq_b), "biological_rationale": note,
        })
    return jobs, manifest_rows

def main():
    pos_jobs, pos_rows = build_jobs(POSITIVES, 1)
    neg_jobs, neg_rows = build_jobs(DECOYS, 0)
    (OUT_DIR / "track4b_batch1_positives_12.json").write_text(json.dumps(pos_jobs, indent=2), encoding="utf-8")
    (OUT_DIR / "track4b_batch2_decoys_12.json").write_text(json.dumps(neg_jobs, indent=2), encoding="utf-8")
    all_rows = pos_rows + neg_rows
    m_path = OUT_DIR / "track4b_manifest.csv"
    with open(m_path, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(all_rows[0].keys()))
        w.writeheader()
        w.writerows(all_rows)
    mean_p = sum(r["total_aa"] for r in pos_rows) / len(pos_rows)
    mean_n = sum(r["total_aa"] for r in neg_rows) / len(neg_rows)
    print(f"[OK] Generated 24 Track 4B AF3 jobs (mean length: Pos={mean_p:.0f} aa, Neg={mean_n:.0f} aa)")
    print(f"  Batch 1 (12 IDR positives): {OUT_DIR / 'track4b_batch1_positives_12.json'}")
    print(f"  Batch 2 (12 decoys)       : {OUT_DIR / 'track4b_batch2_decoys_12.json'}")
    print(f"  Drop downloaded AF3 ZIPs -> benchmarks/track4_decoys/track4b_af3_outputs/")

if __name__ == "__main__":
    main()
