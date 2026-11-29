#!/usr/bin/env python3
"""
Verifies Flaw #15b (Multi-Chain Partner Grouping) on real Antibody-Antigen complex 1DQJ
(HyHEL-63 Fab Heavy+Light chains A+B vs. HEW Lysozyme Antigen chain C):
  1. Scores 1DQJ with unippi_cli.py --partner-groups "A+B:C"
  2. Scores exact same 1DQJ inside Node.js using index.html engine with partnerGroupInput="A+B:C"
  3. Asserts exact 100% CLI <-> Browser parity (|ΔUIS| <= 1e-4, |ΔΔG| <= 0.01, exact SB/HB/HP)
     and confirms CLI CSV header includes incomplete_atoms_warning.
"""
import csv
import glob
import json
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parent
CLI = ROOT / "unippi_cli.py"
CACHED_1DQJ = ROOT / "benchmarks" / "track1_ppi" / "raw_pdbs" / "1DQJ.pdb"

with tempfile.TemporaryDirectory(prefix="test_grp_1dqj_") as td:
    td_p = Path(td)
    if CACHED_1DQJ.exists():
        pdb_p = CACHED_1DQJ
    else:
        pdb_p = td_p / "1DQJ.pdb"
        req = urllib.request.Request("https://files.rcsb.org/download/1DQJ.pdb", headers={"User-Agent": "UniPPI-OWL/1.0"})
        pdb_p.write_bytes(urllib.request.urlopen(req, timeout=25).read())

    # 1. Score via CLI with --partner-groups "A+B:C"
    out_cli = td_p / "cli_out"
    proc = subprocess.run(
        [sys.executable, str(CLI), "--input", str(pdb_p), "--output", str(out_cli), "--partner-groups", "A+B:C"],
        capture_output=True, text=True,
    )
    assert proc.returncode == 0, f"CLI --partner-groups failed:\n{proc.stderr}"
    csv_f = sorted(glob.glob(str(out_cli / "**" / "*master*.csv"), recursive=True))[0]
    cli_rows = list(csv.DictReader(open(csv_f, encoding="utf-8")))
    assert len(cli_rows) == 1, f"Expected 1 grouped interface A+B-C, got {len(cli_rows)}: {[r['chain_pair'] for r in cli_rows]}"
    cr = cli_rows[0]
    assert "incomplete_atoms_warning" in cr, "CLI master CSV missing incomplete_atoms_warning column!"
    assert cr["chain_pair"] == "A+B-C", f"Expected chain_pair A+B-C, got {cr['chain_pair']}"
    assert cr["modality"] == "PROTEIN-PROTEIN", f"Expected PROTEIN-PROTEIN, got {cr['modality']}"

    # 2. Score exact same PDB inside index.html JS engine via Node.js
    node_code = f"""
    const fs = require("fs");
    const html = fs.readFileSync("index.html", "utf8");
    const js = html.match(/<script>([\\s\\S]*?)<\\/script>/g).pop().replace(/<\\/?script>/g, "");
    const pdbText = fs.readFileSync({json.dumps(str(pdb_p))}, "utf8");
    globalThis.window = {{ addEventListener(){{}} }};
    globalThis.document = {{ getElementById: () => null, querySelectorAll: () => [] }};
    const api = new Function(js + "\\nreturn {{ parseStructureText, buildResidues, computeResidueSASA, detectConfidenceModeJS, analyzePairJS }};")();
    const {{ atoms, meta }} = api.parseStructureText(pdbText, "1DQJ.pdb");
    const {{ ordered, chains }} = api.buildResidues(atoms);
    const mode = api.detectConfidenceModeJS(ordered, meta, false, null);
    const res1 = [...chains["A"], ...chains["B"]];
    const res2 = chains["C"];
    const sasaF1 = api.computeResidueSASA(res1);
    const sasaF2 = api.computeResidueSASA(res2);
    const sasaGrp = api.computeResidueSASA([...res1, ...res2]);
    const resToIdx = new Map(ordered.map((r, i) => [r.key, i]));
    const jr = api.analyzePairJS("1DQJ", "A+B", "C", res1, res2, ordered, resToIdx, mode, {{ iptm: null, res_pae_matrix: null }}, sasaGrp, sasaF1, sasaF2, 298.15, 8.0, true);
    console.log(JSON.stringify({{
      chain_pair: jr.chain_pair, modality: jr.modality, UIS: jr.UIS, dG_uni_kcal: jr.dG_uni_kcal,
      wBSA_A2: jr.wBSA_A2, SB: jr.salt_bridges, HB: jr.h_bonds, HP: jr.hydrophobic_contacts,
      lociA: jr.lociA, lociB: jr.lociB
    }}));
    """
    proc_n = subprocess.run(["node", "-e", node_code], capture_output=True, text=True)
    assert proc_n.returncode == 0, f"Node grouping test failed:\n{proc_n.stderr}"
    jr = json.loads(proc_n.stdout.strip().splitlines()[-1])

    # 3. Verify strict numerical parity
    assert abs(float(cr["UIS"]) - float(jr["UIS"])) <= 1e-4, f"UIS mismatch: CLI={cr['UIS']} vs JS={jr['UIS']}"
    assert abs(float(cr["dG_uni_kcal"]) - float(jr["dG_uni_kcal"])) <= 0.01, f"dG mismatch: CLI={cr['dG_uni_kcal']} vs JS={jr['dG_uni_kcal']}"
    assert abs(float(cr["wBSA_A2"]) - float(jr["wBSA_A2"])) <= 0.2, f"wBSA mismatch: CLI={cr['wBSA_A2']} vs JS={jr['wBSA_A2']}"
    assert int(float(cr["salt_bridges"])) == jr["SB"], f"SB mismatch: {cr['salt_bridges']} vs {jr['SB']}"
    assert int(float(cr["h_bonds"])) == jr["HB"], f"HB mismatch: {cr['h_bonds']} vs {jr['HB']}"
    assert int(float(cr["hydrophobic_contacts"])) == jr["HP"], f"HP mismatch: {cr['hydrophobic_contacts']} vs {jr['HP']}"
    print(f"[PASS #15b PARITY 100%] 1DQJ Antibody-Antigen (A+B:C) -> UIS={jr['UIS']:.4f} | dG={jr['dG_uni_kcal']:.2f} kcal/mol | wBSA={jr['wBSA_A2']:.1f} A^2 | SB={jr['SB']} HB={jr['HB']} HP={jr['HP']}")
    print(f"                        Loci={jr['lociA']} <-> {jr['lociB']} | CLI csv_cols verified with incomplete_atoms_warning.")
