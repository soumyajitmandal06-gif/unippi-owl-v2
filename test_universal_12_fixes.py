#!/usr/bin/env python3
"""
Verifies all 12 universal fixes on REAL multi-modal RCSB structures (1TUP, 7DIY, 5ZC9)
with strict 100% CLI <-> Browser numerical parity and headless DOM assertions.
"""
import json
import subprocess
import sys
import tempfile
import urllib.request
from pathlib import Path
import unippi_cli as u

ROOT = Path(__file__).resolve().parent

def get_cif(pdb_id, td):
    local = ROOT / "benchmarks" / f"{pdb_id}.cif"
    if local.exists():
        return str(local)
    dst = Path(td) / f"{pdb_id}.cif"
    req = urllib.request.Request(f"https://files.rcsb.org/download/{pdb_id}.cif", headers={"User-Agent": "UniPPI-OWL/1.0"})
    dst.write_bytes(urllib.request.urlopen(req, timeout=25).read())
    return str(dst)

def run_js_on_cif(cif_path, name):
    node_code = f"""
    const fs = require("fs");
    const html = fs.readFileSync("index.html", "utf8");
    const js = html.match(/<script>([\\s\\S]*?)<\\/script>/g).pop().replace(/<\\/?script>/g, "");
    const txt = fs.readFileSync({json.dumps(cif_path)}, "utf8");
    globalThis.window = {{ addEventListener(){{}} }};
    globalThis.document = {{ getElementById: () => null, querySelectorAll: () => [] }};
    const api = new Function(js + `
      return {{
        parseStructureText, buildResidues, computeResidueSASA, detectConfidenceModeJS,
        analyzePairJS, detectNucleicDuplexUnitsJS, dist3
      }};
    `)();
    const {{ atoms, meta }} = api.parseStructureText(txt, {json.dumps(name)});
    const {{ ordered, chains }} = api.buildResidues(atoms);
    const mode = api.detectConfidenceModeJS(ordered, meta, false, null);
    const cIds = Object.keys(chains);
    const sasaComp = api.computeResidueSASA(ordered);
    const sasaFree = Object.fromEntries(cIds.map(c => [c, api.computeResidueSASA(chains[c])]));
    const r2i = new Map(ordered.map((r, i) => [r.key, i]));
    const duplexUnits = cIds.length >= 3 ? api.detectNucleicDuplexUnitsJS(chains) : [];
    const dSet = new Set(duplexUnits.flat());
    const out = [];
    for (let i = 0; i < cIds.length; i++) {{
      for (let j = i + 1; j < cIds.length; j++) {{
        const ca = cIds[i], cb = cIds[j];
        const ta = chains[ca][0]?.entityType || "", tb = chains[cb][0]?.entityType || "";
      // Prof. Tsugama Fix #3: preserve individual Protein/Ligand-Nucleic pairs alongside combined duplex
        let hasProx = cIds.length === 2;
        if (!hasProx) for (const ra of chains[ca]) {{ for (const rb of chains[cb]) {{ if (api.dist3(ra.centroid, rb.centroid) <= 16.0) {{ hasProx = true; break; }} }} if (hasProx) break; }}
        if (!hasProx) continue;
        const ps = cIds.length === 2 ? sasaComp : api.computeResidueSASA([...chains[ca], ...chains[cb]]);
        const r = api.analyzePairJS({json.dumps(name)}, ca, cb, chains[ca], chains[cb], ordered, r2i, mode, {{ iptm: null, res_pae_matrix: null }}, ps, sasaFree[ca], sasaFree[cb], 298.15, 8.0, cIds.length === 2);
        if (r) out.push({{ chain_pair: r.chain_pair, modality: r.modality, UIS: r.UIS, dG: r.dG_uni_kcal, conf: r.confContactCount }});
      }}
    }}
    for (const du of duplexUnits) {{
      const cidD = du.join("+"), resD = du.flatMap(c => chains[c]), sDF = api.computeResidueSASA(resD);
      for (const pc of cIds) {{
        if (du.includes(pc) || !["PROTEIN","LIGAND"].includes(chains[pc][0]?.entityType)) continue;
        let hasProx = false;
        for (const ra of chains[pc]) {{ for (const rb of resD) {{ if (api.dist3(ra.centroid, rb.centroid) <= 16.0) {{ hasProx = true; break; }} }} if (hasProx) break; }}
        if (!hasProx) continue;
        const ps = api.computeResidueSASA([...chains[pc], ...resD]);
        const r = api.analyzePairJS({json.dumps(name)}, pc, cidD, chains[pc], resD, ordered, r2i, mode, {{ iptm: null, res_pae_matrix: null }}, ps, sasaFree[pc], sDF, 298.15, 8.0, false);
        if (r) out.push({{ chain_pair: r.chain_pair, modality: r.modality, UIS: r.UIS, dG: r.dG_uni_kcal, conf: r.confContactCount }});
      }}
    }}
    console.log(JSON.stringify(out));
    """
    proc = subprocess.run(["node", "-e", node_code], capture_output=True, text=True)
    assert proc.returncode == 0, f"JS run on {name} failed:\n{proc.stderr}"
    return json.loads(proc.stdout.strip().splitlines()[-1])

with tempfile.TemporaryDirectory(prefix="univ12_") as td:
    # -----------------------------------------------------------------------
    # [FLAW #1 & #2] 1TUP: Automatic dsDNA Duplex (B-E+F ABOVE, A/C BELOW) + Distinct Zn2+ + 100% Parity
    # -----------------------------------------------------------------------
    p_1tup = get_cif("1TUP", td)
    cli_1tup = u.process_structure_file(p_1tup, td)
    js_1tup = run_js_on_cif(p_1tup, "1TUP.cif")
    c_map = {r["chain_pair"]: r for r in cli_1tup}
    j_map = {r["chain_pair"]: r for r in js_1tup}

    assert "B-E+F" in c_map and ("B-E" in c_map or "E-B" in c_map) and ("B-F" in c_map or "F-B" in c_map), f"FAIL #1: 1TUP must show BOTH combined duplex B-E+F AND individual strand pairs! Pairs={list(c_map.keys())}"
    assert c_map["B-E+F"]["threshold_call"] == "ABOVE_THRESHOLD", f"FAIL #1: 1TUP B-E+F still below threshold! UIS={c_map['B-E+F']['UIS']}"
    assert c_map["A-E+F"]["threshold_call"] == "BELOW_THRESHOLD" and c_map["C-E+F"]["threshold_call"] == "BELOW_THRESHOLD", "FAIL #1: Crystal-packing A/C false positive!"
    # Parity check across ALL 1TUP pairs (excluding ternary if any)
    for cp, jr in j_map.items():
        cr = c_map[cp]
        assert abs(cr["UIS"] - jr["UIS"]) <= 1e-4 and abs(cr["dG_uni_kcal"] - jr["dG"]) <= 0.01, f"1TUP parity drift on {cp}: CLI={cr['UIS']}/{cr['dG_uni_kcal']} vs JS={jr['UIS']}/{jr['dG']}"
    print(f"[PASS #1] 1TUP Auto-Duplex (100% CLI<->JS Parity): B-E+F UIS={c_map['B-E+F']['UIS']:.4f} dG={c_map['B-E+F']['dG_uni_kcal']} ({c_map['B-E+F']['threshold_call']}) | A-E+F={c_map['A-E+F']['UIS']:.4f} | C-E+F={c_map['C-E+F']['UIS']:.4f}")

    # -----------------------------------------------------------------------
    # [FLAW #2 & #4] 7DIY: Zero ghost rows (A_ZN201-B gone) + 7 Distinct Zn2+ scores across 1TUP & 7DIY
    # -----------------------------------------------------------------------
    p_7diy = get_cif("7DIY", td)
    cli_7diy = u.process_structure_file(p_7diy, td)
    js_7diy = run_js_on_cif(p_7diy, "7DIY.cif")
    c7 = {r["chain_pair"]: r for r in cli_7diy}
    j7 = {r["chain_pair"]: r for r in js_7diy}

    assert all(r["conf_contacts"] > 0 or r["UIS"] > 0 for r in cli_7diy), f"FAIL #4: Zero-pair ghost row still in 7DIY! {[(r['chain_pair'], r['conf_contacts'], r['UIS']) for r in cli_7diy]}"
    assert "A_ZN201-B" not in c7 and "B-A_ZN201" not in c7, "FAIL #4: A_ZN201-B ghost row not filtered!"
    for cp, jr in j7.items():
        cr = c7[cp]
        assert abs(cr["UIS"] - jr["UIS"]) <= 1e-4 and abs(cr["dG_uni_kcal"] - jr["dG"]) <= 0.01, f"7DIY parity drift on {cp}"

    zn_rows = [r for r in (cli_1tup + cli_7diy) if r["modality"] == "PROTEIN-METAL" and "ZN" in r["chain_pair"]]
    zn_sigs = {(r["UIS"], r["dG_uni_kcal"]) for r in zn_rows}
    assert len(zn_rows) == 7 and len(zn_sigs) >= 6, f"FAIL #2: Zn2+ sites still collapsed! {[(r['chain_pair'], r['UIS'], r['dG_uni_kcal']) for r in zn_rows]}"
    assert all(r["threshold_call"] == "ABOVE_THRESHOLD" for r in zn_rows), f"FAIL #2: A structural Zn2+ finger fell below 0.50! {[(r['chain_pair'], r['UIS']) for r in zn_rows]}"
    print(f"[PASS #2 & #4] 7DIY ghost rows=0 (pairs={len(cli_7diy)}) | 7 Zn2+ sites produce {len(zn_sigs)} distinct scores (all ABOVE_THRESHOLD):")
    for r in zn_rows:
        print(f"    {r['complex_id']} {r['chain_pair']:<12} -> UIS={r['UIS']:.4f} | dG={r['dG_uni_kcal']:+6.2f} kcal/mol | Q_met={r['pocket_quality']:.3f}")

    # Verify 5ZC9 METAL-BRIDGE stays ABOVE_THRESHOLD
    p_5zc9 = get_cif("5ZC9", td)
    cli_5zc9 = u.process_structure_file(p_5zc9, td)
    mb = [r for r in cli_5zc9 if r["modality"] == "METAL-BRIDGE"]
    assert mb and mb[0]["threshold_call"] == "ABOVE_THRESHOLD", f"FAIL #2 (5ZC9 Mg bridge): {mb}"
    print(f"[PASS #2b] 5ZC9 Catalytic Mg2+ Bridge preserved: {mb[0]['chain_pair']} UIS={mb[0]['UIS']:.4f} dG={mb[0]['dG_uni_kcal']:+.2f} ({mb[0]['threshold_call']})")

# ---------------------------------------------------------------------------
# [FLAWS #3, #5, #6, #7, #8, #9, #10, #11, #12] Headless DOM Regression Checks
# ---------------------------------------------------------------------------
node_ui = r"""
const fs = require("fs");
const html = fs.readFileSync("index.html", "utf8");
const js = html.match(/<script>([\s\S]*?)<\/script>/g).pop().replace(/<\/?script>/g, "");

// Static CSS / HTML checks for #10, #11, #12
if (!html.includes("#contactInspectorTable th, #contactInspectorTable td { white-space: nowrap;")) throw new Error("FAIL #10: Contact table nowrap CSS missing!");
if (!html.includes('id="contactInspectorTable"')) throw new Error("FAIL #10: contactInspectorTable id missing!");
if (!html.includes('placeholder="A:1-236,237-406 (blank=auto)"')) throw new Error("FAIL #11: slotXDomainSpec placeholder not fixed!");
if (!html.includes("justify-content: space-between;")) throw new Error("FAIL #12: .param-bar label alignment missing!");

const dom = {};
const mk = (id, val="") => (dom[id] = {
  id, value: val, innerHTML: "", textContent: "", style: {}, disabled: false, title: "",
  scrollLeft: 180, scrollTop: 50,
  closest(){ return this._wrap || (this._wrap = { scrollLeft: 180, scrollTop: 50 }); },
  classList: { add(){}, remove(){}, toggle(){} },
  appendChild(){}, querySelector(){return null;}
});
for (const [id, v] of [
  ["cutoffInput","5.5"],["tempInput","298.15"],["lambdaInput","8.0"],["phInput","7.2"],
  ["ionicInput","150"],["prolinePenaltyInput","0.0"],["splitChainInput",""],["partnerGroupInput","A+B:C"],
  ["reportModeSelect","detailed"],["paramSummaryText",""],["statusBanner",""],["statusText",""],
  ["leaderboardCard",""],["singleResultCard",""],["interpretation",""],["workbench",""],
  ["svg-maps",""],["complexCountLabel",""],["ensembleSummaryBanner",""],["ternaryAuditBanner",""],
  ["leaderboardBody",""],["leaderboardTable",""],["contactInspectorTable",""],["activeComplexTitle",""],
  ["activeModeBadge",""],["activeShaBadge",""],["primarySummaryGrid",""],["detailedPanelsWrap",""],
  ["stableDescriptorsGrid",""],["stepByStepMathBox",""],["patternCallout",""],
  ["independentTracksBody",""],["plainEnglishConclusionBox",""],["molViewer",""],
  ["contactInspectorBody",""],["contactTableHeading",""],["hotspotTableBody",""],
  ["contactSvgWrap",""],["paeSvgWrap",""],["burialSvgWrap",""],["burialProfileSummary",""],
  ["batchFileQueueList",""],["unippiToast",""],["slotXType","protein"],["slotYType","dna"],
  ["slotXName","P53_HUMAN"],["slotYName","DNA_20nt"],["slotXSeq",""],["slotYSeq",""],
  ["slotXCount","1"],["slotYCount","1"],["slotXMut",""],["slotYMut",""],
  ["slotXBadge",""],["slotYBadge",""],["slotXChainPick",""],["slotXDomainSpec",""],
  ["slotXIntraWrap",""],["btnMergeXYStructs",""],["studioOutputPanel",""],
  ["studioWarningBanner",""],["studioSummaryCards",""],["studioVerdictBox",""],
  ["studioSiteMapWrap",""],["studioPrescreenGrid",""],["studioPreviewFormat","boltz"],
  ["studioJobPreview",""],["studioExportWrap",""],["btnExportAf3Json",""],
  ["extraComponentsContainer",""]
]) mk(id, v);

globalThis.window = { addEventListener(){} };
globalThis.File = class { constructor(parts, name){ this.name = name; this._t = parts.join(""); } async text(){ return this._t; } };
globalThis.document = {
  getElementById: id => dom[id] || null,
  querySelectorAll: () => [],
  querySelector: () => null,
  createElement: () => ({ style:{}, onclick: null })
};

const api = new Function(js + `
  return {
    refreshSlotBadge, runUniversalStudioPreScreen, renderActiveComplex,
    renderPlainEnglish3DConclusion, populateSlotFromText, runSlotXIntraDomainNow,
    resetTableScrolls, setResults: (arr) => { ALL_RESULTS = arr; ACTIVE_INDEX = 0; },
    getResults: () => ALL_RESULTS
  };
`)();

// [CHECK #8] Live badge validation on garbage/BJOUXZ
dom.slotXType.value = "protein";
dom.slotXSeq.value = "12345!!!@@@BJOUXZ";
api.refreshSlotBadge("X");
if (!dom.slotXBadge.textContent.includes("Invalid") || dom.slotXBadge.textContent.includes("aa")) {
  throw new Error("FAIL #8: Live badge still shows bogus aa count: " + dom.slotXBadge.textContent);
}

// [CHECK #7] Tab 2 DNA mode must say 'repels DNA', NEVER 'repels RNA'
dom.slotXType.value = "protein";
dom.slotXSeq.value = "MEEPQSDPSVEPPLSQETFSDLWKLLPENNVLSPLPSQAMDDLMLSPDDIEQWFTEDPGPDEAPRMPEAAPPVAPAPAAPTPAAPAPAPSWPLSSSVPSQKTYQ";
dom.slotYType.value = "dna";
dom.slotYSeq.value = "AGACATGCCTAGACATGCCT";
api.runUniversalStudioPreScreen();
if (dom.studioVerdictBox.innerHTML.includes("repels RNA") || !dom.studioVerdictBox.innerHTML.includes("DNA")) {
  throw new Error("FAIL #7: Tab 2 DNA mode still hardcoded 'RNA'! " + dom.studioVerdictBox.innerHTML);
}

// [CHECK #5 & #6] Track 4 clash contradiction + PROTEIN-METAL advisor copy
const fake7diy = {
  complex_id: "7DIY", chain_pair: "A-B", chainAId: "A", chainBId: "B", unitA: "aa", unitB: "aa",
  modality: "PROTEIN-PROTEIN", mode: "MODE_C_EXP_CRYSTAL", sha256_id: "abc",
  UIS: 0.96, UIS_margin: 0.46, threshold_call: "ABOVE_THRESHOLD", binding_class: "HIGH_CONFIDENCE",
  pattern_id: "Pattern A", pattern_desc: "Test", dG_uni_kcal: -12.9, dG_prodigy_kcal: -12.0, dG_phys_kcal: -13.0,
  Kd_nM: 0.3, ipTM: 0.9, hasJsonIptm: false, LIS: 0, pDockQ_PAE: 0.9, pDockQ_coord: 0.9,
  mean_intf_pLDDT: 95, mean_intf_PAE_A: 3.5, BSA_A2: 2000, wBSA_A2: 2000, intf_residues: 40,
  salt_bridges: 0, h_bonds: 20, hydrophobic_contacts: 30, steric_clashes: 1, helical_prolines: 0,
  covalent_bonds: 0, f_apolar: 0.3, elec_density_1000A2: 10, mean_w_intf: 1.0, sig_aff: 0.9,
  thermo_gate: 1.0, w_prodigy_blend: 0.45, w_phys_blend: 0.55, contacts: [], mutCatalog: [],
  lenA: 100, lenB: 100, lociA: "1-50", lociB: "1-50", confContactCount: 25
};
api.setResults([fake7diy]);
api.renderActiveComplex();
if (dom.independentTracksBody.innerHTML.includes("No strained helical Prolines or severe steric clashes")) {
  throw new Error("FAIL #5: Track 4 contradicted Steric Clashes = 1!");
}
if (!dom.independentTracksBody.innerHTML.includes("MINOR CLOSE CONTACT: 1 inter-chain heavy-atom clash")) {
  throw new Error("FAIL #5: Track 4 missing minor close contact explanation!");
}

const fakeMetal = { ...fake7diy, modality: "PROTEIN-METAL", chain_pair: "A-A_ZN951", chainBId: "A_ZN951", unitB: "ion", metal_coord_bonds: 4, salt_bridges: 0, hydrophobic_contacts: 0, steric_clashes: 0 };
api.renderPlainEnglish3DConclusion(fakeMetal);
if (dom.plainEnglishConclusionBox.innerHTML.includes("Asp/Glu ↔ Arg/Lys")) {
  throw new Error("FAIL #6: PROTEIN-METAL still shows PPI salt-bridge advice!");
}
if (!dom.plainEnglishConclusionBox.innerHTML.includes("HSAB donor match")) {
  throw new Error("FAIL #6: PROTEIN-METAL missing HSAB metal coordination guidance!");
}

// [CHECK #9] Scroll reset clears leaderboardTable scrollLeft back to 0
dom.leaderboardTable._wrap = { scrollLeft: 320, scrollTop: 40 };
api.resetTableScrolls(true);
if (dom.leaderboardTable._wrap.scrollLeft !== 0) throw new Error("FAIL #9: leaderboardTable scrollLeft did not reset!");

// [CHECK #3] Tab 2 -> Tab 1 blank auto-trough split on real 5ZC9.cif
(async () => {
  const cif5 = fs.readFileSync("benchmarks/5ZC9.cif", "utf8");
  api.populateSlotFromText("X", "5ZC9.cif", cif5);
  dom.slotXChainPick.value = "A";
  dom.slotXDomainSpec.value = "";
  await api.runSlotXIntraDomainNow();
  if (!/^A:\d+-\d+,\d+-\d+$/.test(dom.splitChainInput.value)) {
    throw new Error("FAIL #3: Blank auto-trough did not populate splitChainInput! Got: " + dom.splitChainInput.value);
  }
  const pairs = api.getResults().map(r => r.chain_pair);
  if (!pairs.some(p => p.includes("A_D1")) || !pairs.some(p => p.includes("A_D2"))) {
    throw new Error("FAIL #3: Auto-trough did not score A_D1/A_D2 domains! Pairs: " + pairs.join(", "));
  }
  console.log(`[PASS #3, #5-#12] Auto-trough on 5ZC9 (${dom.splitChainInput.value} -> ${pairs.length} pairs), Track 4 clash logic, Metal advisor, DNA copy, live badge, scroll reset & layout CSS all verified.`);
})().catch(e => { console.error(e); process.exit(1); });
"""
proc_ui = subprocess.run(["node", "-e", node_ui], capture_output=True, text=True)
if proc_ui.returncode != 0:
    print(proc_ui.stdout)
    print(proc_ui.stderr, file=sys.stderr)
    sys.exit(1)
print(proc_ui.stdout.strip())
print("\nALL 12 UNIVERSAL MULTI-MODAL FIXES VERIFIED CLEANLY.")
