#!/usr/bin/env python3
"""Verifies all 6 final edge-case fixes including real 1CRN monomer split parity."""
import json
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path
import unippi_cli as u

# ---------------------------------------------------------------------------
# [FLAW #1] Real single-chain monomer 1CRN with custom split A:1-23,24-46 (CLI <-> JS Parity)
# ---------------------------------------------------------------------------
with tempfile.TemporaryDirectory(prefix="edge_1crn_") as td:
    cif_p = Path(td) / "1CRN.cif"
    req = urllib.request.Request("https://files.rcsb.org/download/1CRN.cif", headers={"User-Agent": "UniPPI-OWL/1.0"})
    cif_p.write_bytes(urllib.request.urlopen(req, timeout=25).read())

    cli_rows = u.process_structure_file(str(cif_p), td, split_chain="A:1-23,24-46")
    assert len(cli_rows) == 1 and cli_rows[0]["chain_pair"] == "A_D1-A_D2", f"FAIL #1 (CLI): 1CRN split failed! Got {[r['chain_pair'] for r in cli_rows]}"

    node_1crn = f"""
    const fs = require("fs");
    const html = fs.readFileSync("index.html", "utf8");
    const js = html.match(/<script>([\\s\\S]*?)<\\/script>/g).pop().replace(/<\\/?script>/g, "");
    const txt = fs.readFileSync({json.dumps(str(cif_p))}, "utf8");
    const dom = {{ splitChainInput: {{ value: "A:1-23,24-46" }}, partnerGroupInput: {{ value: "" }} }};
    globalThis.window = {{ addEventListener(){{}} }};
    globalThis.document = {{ getElementById: id => dom[id] || null, querySelectorAll: () => [] }};
    const api = new Function(js + "\\nreturn {{ parseStructureText, buildResidues, applyDomainSplitJS, computeResidueSASA, detectConfidenceModeJS, analyzePairJS }};")();
    const {{ atoms, meta }} = api.parseStructureText(txt, "1CRN.cif");
    let {{ ordered, chains }} = api.buildResidues(atoms, false);
    ({{ ordered, chains }} = api.applyDomainSplitJS(ordered, chains, "A:1-23,24-46"));
    if (!chains.A_D1 || !chains.A_D2) throw new Error("FAIL #1 (JS): chains=" + Object.keys(chains));
    const mode = api.detectConfidenceModeJS(ordered, meta, false, null);
    const sC = api.computeResidueSASA(ordered), s1 = api.computeResidueSASA(chains.A_D1), s2 = api.computeResidueSASA(chains.A_D2);
    const r2i = new Map(ordered.map((r,i)=>[r.key,i]));
    const jr = api.analyzePairJS("1CRN", "A_D1", "A_D2", chains.A_D1, chains.A_D2, ordered, r2i, mode, {{ iptm: null, res_pae_matrix: null }}, sC, s1, s2, 298.15, 8.0, true);
    console.log(JSON.stringify({{ chain_pair: jr.chain_pair, UIS: jr.UIS, dG: jr.dG_uni_kcal }}));
    """
    p1 = subprocess.run(["node", "-e", node_1crn], capture_output=True, text=True)
    assert p1.returncode == 0, f"FAIL #1 (JS):\n{p1.stderr}"
    jr = json.loads(p1.stdout.strip().splitlines()[-1])
    cr = cli_rows[0]
    assert abs(cr["UIS"] - jr["UIS"]) <= 1e-4 and abs(cr["dG_uni_kcal"] - jr["dG"]) <= 0.01, f"1CRN parity drift: CLI={cr['UIS']}/{cr['dG_uni_kcal']} vs JS={jr}"
    print(f"[PASS #1] 1CRN Monomer Custom Split (A:1-23,24-46, 100% CLI<->JS Parity): {jr['chain_pair']} UIS={jr['UIS']:.4f} dG={jr['dG']:.2f} kcal/mol")

# ---------------------------------------------------------------------------
# [FLAWS #2, #3, #4, #5, #6] Headless DOM & Logic Verification
# ---------------------------------------------------------------------------
node_rest = r"""
const fs = require("fs");
const html = fs.readFileSync("index.html", "utf8");
const js = html.match(/<script>([\s\S]*?)<\/script>/g).pop().replace(/<\/?script>/g, "");

// [CHECK #2] Sticky-column separate border-collapse & exact 44px width/left
if (!html.includes("#leaderboardTable { border-collapse: separate; border-spacing: 0; }") || !html.includes("width: 44px; min-width: 44px; max-width: 44px;") || !html.includes("left: 44px;")) {
  throw new Error("FAIL #2: Sticky-column anti-bleed CSS missing!");
}

const dom = {};
const mk = (id, val="") => (dom[id] = { id, value: val, innerHTML: "", textContent: "", style: {}, disabled: false, title: "", classList: { add(){}, remove(){}, toggle(){} } });
for (const [id, v] of [
  ["slotXType","ligand"],["slotYType","ion"],["slotXName","Ethanol"],["slotYName","Mg_Ion"],
  ["slotXSeq","CCO"],["slotYSeq","MG"],["slotXCount","1"],["slotYCount","1"],
  ["slotXMut",""],["slotYMut",""],["slotXBadge",""],["slotYBadge",""],
  ["slotXChainPick",""],["slotXIntraWrap",""],["btnMergeXYStructs",""],
  ["studioOutputPanel",""],["studioWarningBanner",""],["studioSummaryCards",""],
  ["studioVerdictBox",""],["studioSiteMapWrap",""],["studioPrescreenGrid",""],
  ["studioPreviewFormat","chai"],["studioJobPreview",""],["studioExportWrap",""],
  ["btnExportAf3Json",""],["extraComponentsContainer",""],["unippiToast",""],
  ["plainEnglishConclusionBox",""]
]) mk(id, v);

globalThis.window = { addEventListener(){} };
globalThis.File = class { constructor(p,n){ this.name=n; this._t=p.join(""); } async text(){ return this._t; } };
globalThis.document = { getElementById: id => dom[id] || null, querySelectorAll: () => [] };

const api = new Function(js + `
  return {
    isCcdCodeJS, refreshSlotBadge, runUniversalStudioPreScreen, renderStudioJobPreview,
    populateSlotFromText, updateStudioSlotUI, renderPlainEnglish3DConclusion
  };
`)();

// [CHECK #4] CCO must be classified as SMILES (NOT CCD), while ATP/RCG/3RJ remain CCD
if (api.isCcdCodeJS("CCO") || api.isCcdCodeJS("CCN") || api.isCcdCodeJS("CCC")) {
  throw new Error("FAIL #4: Simple organic SMILES (CCO/CCN/CCC) misclassified as CCD!");
}
if (!api.isCcdCodeJS("ATP") || !api.isCcdCodeJS("RCG") || !api.isCcdCodeJS("3RJ") || !api.isCcdCodeJS("LVY")) {
  throw new Error("FAIL #4: Real PDB CCD code misclassified as SMILES!");
}
api.refreshSlotBadge("X");
if (!dom.slotXBadge.textContent.includes("SMILES")) throw new Error("FAIL #4: CCO badge says: " + dom.slotXBadge.textContent);

// [CHECK #3] Ligand (X=CCO) + Ion (Y=MG) -> Partner X Feature = Ethanol chelating, Partner Y Feature = MG2+ shell
api.runUniversalStudioPreScreen();
api.renderStudioJobPreview();
const rowMatch = dom.studioSiteMapWrap.innerHTML.match(/<tbody>\s*<tr><td><strong>([^<]+)<\/strong><\/td><td><strong>([^<]+)<\/strong><\/td>/);
if (!rowMatch || !rowMatch[1].includes("Ethanol") || !rowMatch[2].includes("MG²⁺")) {
  throw new Error("FAIL #3: Ligand+Ion columns still swapped! Got: " + dom.studioSiteMapWrap.innerHTML);
}
if (dom.studioJobPreview.textContent.includes("NEEDS_SMILES") || !dom.studioJobPreview.textContent.includes("\nCCO")) {
  throw new Error("FAIL #4: Chai-1 FASTA did not export CCO directly as SMILES! Got: " + dom.studioJobPreview.textContent);
}

// [CHECK #5] Stale PDB name clears when switching type after fetching 5ZC9
const cif5 = fs.readFileSync("benchmarks/5ZC9.cif", "utf8");
api.populateSlotFromText("X", "5ZC9.cif", cif5);
const autoNm = dom.slotXName.value;
if (!autoNm.includes("5ZC9")) throw new Error("FAIL #5 setup: populateSlotFromText did not set 5ZC9 name! Got: " + autoNm);
dom.slotXType.value = "rna";
api.updateStudioSlotUI("X");
if (dom.slotXName.value === autoNm || dom.slotXName.value !== "Partner_X") {
  throw new Error(`FAIL #5: Stale PDB name '${autoNm}' persisted after type switch -> '${dom.slotXName.value}'`);
}

// [CHECK #6] Singular '1 salt bridge' grammar on 1YCR-like complex
api.renderPlainEnglish3DConclusion({
  chainAId: "A", chainBId: "B", modality: "PROTEIN-PROTEIN", UIS: 0.7374, dG_uni_kcal: -9.62, Kd_nM: 88.1,
  salt_bridges: 1, h_bonds: 3, hydrophobic_contacts: 20, wBSA_A2: 1100, steric_clashes: 0, helical_prolines: 0,
  lociA: "25-104", lociB: "17-29", confContactCount: 25, contacts: [], mutCatalog: []
});
if (dom.plainEnglishConclusionBox.innerHTML.includes("1 salt bridges") || !dom.plainEnglishConclusionBox.innerHTML.includes("1 salt bridge)")) {
  throw new Error("FAIL #6: Grammar still says '1 salt bridges'!");
}

console.log("[PASS #2-#6] Sticky CSS, Ligand+Ion column order, CCO SMILES detection, stale PDB name reset & singular grammar all verified.");
"""
p2 = subprocess.run(["node", "-e", node_rest], capture_output=True, text=True)
assert p2.returncode == 0, f"FAIL #2-#6:\n{p2.stderr}"
print(p2.stdout.strip())
print("\nALL 6 FINAL EDGE-CASE FIXES VERIFIED CLEANLY.")
