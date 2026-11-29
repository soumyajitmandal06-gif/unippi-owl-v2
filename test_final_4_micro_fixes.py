#!/usr/bin/env python3
"""Regression suite verifying all 4 final micro-flaws across index.html & unippi_cli.py."""
import io
import subprocess
import sys
import tempfile
from contextlib import redirect_stderr
from pathlib import Path
import unippi_cli as u

# ---------------------------------------------------------------------------
# [CHECK #2 CLI] unippi_cli.py logs [WARN] to stderr on reversed/garbage --split-chain
# ---------------------------------------------------------------------------
with tempfile.TemporaryDirectory(prefix="split_warn_") as td:
    for bad_spec, expected_kw in [
        ("A:50-10,1-5", "reversed"),
        ("A:abc-def", "invalid cut"),
        ("A:1-30,20-50", "overlapping"),
        ("A:5000-6000,7000-8000", "empty domain"),
    ]:
        buf = io.StringIO()
        with redirect_stderr(buf):
            rows = u.process_structure_file("benchmarks/5ZC9.cif", td, split_chain=bad_spec)
        err_out = buf.getvalue()
        assert "[WARN] --split-chain" in err_out and expected_kw in err_out.lower(), f"FAIL #2 (CLI) on '{bad_spec}': stderr={err_out!r}"
        assert len(rows) >= 8, f"FAIL #2 (CLI): '{bad_spec}' broke unsplit fallback!"
print("[PASS #2 CLI] unippi_cli.py explicitly warns on reversed, non-numeric, overlapping & empty --split-chain.")

# ---------------------------------------------------------------------------
# [CHECKS #1, #2 JS, #3, #4] Headless Node.js DOM & Logic Verification
# ---------------------------------------------------------------------------
node_test = r"""
const fs = require("fs");
const html = fs.readFileSync("index.html", "utf8");
const js = html.match(/<script>([\s\S]*?)<\/script>/g).pop().replace(/<\/?script>/g, "");

const dom = {};
const mk = (id, val="") => (dom[id] = {
  id, value: val, innerHTML: "", textContent: "", style: {}, disabled: false, title: "",
  parentElement: null,
  classList: { add(){}, remove(){}, toggle(){} },
  closest(){ return { scrollLeft: 0, scrollTop: 0 }; },
  appendChild(ch){ this.innerHTML += (ch && ch.innerHTML) ? ch.innerHTML : ''; }
});
for (const [id, v] of [
  ["slotXType","ion"],["slotYType","ion"],["slotXName","Partner_X"],["slotYName","Partner_Y"],
  ["slotXSeq","MG"],["slotYSeq","ZN"],["slotXCount","1"],["slotYCount","1"],
  ["slotXMut",""],["slotYMut",""],["slotXBadge",""],["slotYBadge",""],
  ["slotXChainPick",""],["slotXChainWrap",""],["slotXIntraWrap",""],["slotXDomainSpec",""],
  ["slotXPdbId",""],["slotXFile",""],["btnMergeXYStructs",""],
  ["studioOutputPanel",""],["studioWarningBanner",""],["studioSummaryCards",""],
  ["studioVerdictBox",""],["studioSiteMapWrap",""],["studioPrescreenGrid",""],
  ["studioPreviewFormat","boltz"],["studioJobPreview",""],["studioExportWrap",""],
  ["btnExportAf3Json",""],["extraComponentsContainer",""],["unippiToast",""],
  ["leaderboardBody",""],["complexCountLabel",""],["ensembleSummaryBanner",""],
  ["ternaryAuditBanner",""],["leaderboardCard",""],["singleResultCard",""],
  ["interpretation",""],["workbench",""],["svg-maps",""],["activeComplexTitle",""],
  ["activeModeBadge",""],["activeShaBadge",""],["primarySummaryGrid",""],
  ["detailedPanelsWrap",""],["stableDescriptorsGrid",""],["stepByStepMathBox",""],
  ["patternCallout",""],["independentTracksBody",""],["plainEnglishConclusionBox",""],
  ["molViewer",""],["contactInspectorBody",""],["contactTableHeading",""],
  ["hotspotTableBody",""],["contactSvgWrap",""],["paeSvgWrap",""],["burialSvgWrap",""],
  ["burialProfileSummary",""],["reportModeSelect","detailed"],
  ["statusBanner",""],["statusText",""],["paramSummaryText",""],["leaderboardTable",""],
  ["cutoffInput","5.5"],["tempInput","298.15"],["lambdaInput","8.0"],["phInput","7.2"],
  ["ionicInput","150"],["prolinePenaltyInput","0.0"],["splitChainInput",""],["partnerGroupInput",""]
]) mk(id, v);

// Also auto-create any discovered slotX* IDs present in HTML
for (const m of html.matchAll(/id="(slotX[A-Za-z0-9_]*)"/g)) {
  if (!dom[m[1]]) mk(m[1], "");
}

globalThis.window = { addEventListener(){} };
globalThis.File = class { constructor(p,n){ this.name=n; this._t=p.join(""); } async text(){ return this._t; } };
globalThis.document = {
  getElementById: id => dom[id] || null,
  querySelectorAll: () => [],
  createElement: () => ({ style:{}, onclick: null, className: "", innerHTML: "" })
};

const api = new Function(js + `
  return {
    runUniversalStudioPreScreen, applyDomainSplitJS, populateSlotFromText,
    updateStudioSlotUI, applyPickedSlotChain, renderActiveComplex, updateUI,
    getSlotFiles: () => STUDIO_SLOT_FILES,
    setResults: (arr) => { ALL_RESULTS = arr; ACTIVE_INDEX = 0; }
  };
`)();

// [CHECK #1] Ion + Ion (MG + ZN) must flag cation-cation repulsion, NEVER 'phosphate/base O/N'
api.runUniversalStudioPreScreen();
const smHtml = dom.studioSiteMapWrap.innerHTML;
const vdHtml = dom.studioVerdictBox.innerHTML;
if (smHtml.includes("phosphate/base") || vdHtml.includes("coordinates electronegative")) {
  throw new Error("FAIL #1: Ion+Ion still fell through to nucleic fallback!\n" + smHtml + "\n" + vdHtml);
}
if (!smHtml.includes("Cation–cation electrostatic repulsion") || !vdHtml.includes("like-charge repulsion")) {
  throw new Error("FAIL #1: Ion+Ion missing cation-cation repulsion message!\n" + smHtml + "\n" + vdHtml);
}
// Opposite-charge ion pair (MG + CL)
dom.slotYSeq.value = "CL";
api.runUniversalStudioPreScreen();
if (!dom.studioSiteMapWrap.innerHTML.includes("cation–anion ion pair")) {
  throw new Error("FAIL #1b: MG+CL missing opposite-charge ion-pair message!");
}

// [CHECK #2 JS] Reversed, garbage, overlapping & out-of-range domain splits ALL emit [Domain Split Notice]
const fakeChains = { A: Array.from({length: 40}, (_, i) => ({ chainId: "A", resSeq: i + 1, ins: "", key: `A|${i+1}|`, atoms: [] })) };
for (const [badSpec, kw] of [
  ["A:50-10,1-5", "Reversed"],
  ["A:abc-def", "Invalid cut"],
  ["A:abc-def,1-5", "Non-numeric"],
  ["A:1-25,20-40", "Overlapping"],
  ["A:500-600,700-800", "empty half"],
  ["garbage_no_colon", "Invalid syntax"]
]) {
  const logs = [];
  const res = api.applyDomainSplitJS([...fakeChains.A], { A: [...fakeChains.A] }, badSpec, logs);
  if (!logs.length || !logs[0].includes("[Domain Split Notice]") || !logs[0].includes(kw)) {
    throw new Error(`FAIL #2 (JS) on '${badSpec}': expected '${kw}' in [Domain Split Notice], got ${JSON.stringify(logs)}`);
  }
  if (!res.chains.A) throw new Error(`FAIL #2 (JS): '${badSpec}' corrupted unsplit chain A!`);
}

// [CHECK #3] PDB carryover clears cleanly on user-initiated type switch, while manual paste survives
const cif5 = fs.readFileSync("benchmarks/5ZC9.cif", "utf8");
for (const id of Object.keys(dom)) {
  if (/^slotX(Pdb|Fetch|UniProt)/i.test(id)) dom[id].value = "5ZC9";
}
api.populateSlotFromText("X", "5ZC9.cif", cif5);
if (!api.getSlotFiles().X || !dom.slotXSeq.value.length) throw new Error("FAIL #3 setup: 5ZC9 did not load into Partner X!");

// Programmatic updateStudioSlotUI('X', false) must NOT wipe PDB state
api.updateStudioSlotUI("X", false);
if (!api.getSlotFiles().X || !dom.slotXSeq.value.length) throw new Error("FAIL #3 regression: programmatic call wiped PDB!");

// User-initiated switch to Ligand MUST clear PDB file, seq, PDB ID input, chain picker & name
dom.slotXType.value = "ligand";
api.updateStudioSlotUI("X", true);
if (api.getSlotFiles().X !== null || dom.slotXSeq.value !== "" || dom.slotXName.value !== "Partner_X" || dom.slotXChainPick.innerHTML !== "") {
  throw new Error(`FAIL #3: PDB carryover remained! file=${!!api.getSlotFiles().X} seqLen=${dom.slotXSeq.value.length} name=${dom.slotXName.value}`);
}
if (dom.slotXPdbId.value !== "" || dom.slotXDomainSpec.value !== "" || dom.slotXFile.value !== "") {
  throw new Error(`FAIL #3: Stale PDB inputs remained! pdb=${dom.slotXPdbId.value} dom=${dom.slotXDomainSpec.value} file=${dom.slotXFile.value}`);
}

// Manual paste without PDB: switching RNA -> Protein must PRESERVE the pasted sequence!
dom.slotXType.value = "rna";
dom.slotXSeq.value = "MCNTNMSVPTDGAVTTSQIP";
dom.slotXType.value = "protein";
api.updateStudioSlotUI("X", true);
if (dom.slotXSeq.value !== "MCNTNMSVPTDGAVTTSQIP") {
  throw new Error("FAIL #3 regression: manual-paste type switch wiped user's sequence!");
}

// [CHECK #4] Leaderboard Binding Loci renders '(1 pair)' for 1 contact and '(2 pairs)' for 2 contacts
const base1hho = {
  complex_id: "1HHO", chain_pair: "A_HEM143-A_OXY150", chainAId: "A_HEM143", chainBId: "A_OXY150",
  unitA: "lig", unitB: "lig", modality: "LIGAND-LIGAND", mode: "MODE_C_EXP_CRYSTAL", sha256_id: "abc",
  UIS: 0.42, UIS_threshold: 0.50, UIS_margin: -0.08, threshold_call: "BELOW_THRESHOLD", binding_class: "WEAK",
  pattern_id: "Pattern C", pattern_desc: "Test", dG_uni_kcal: -3.2, dG_prodigy_kcal: -3.2, dG_phys_kcal: -3.2,
  Kd_M: 4.5e-3, Kd_nM: 4500000, ipTM: 0, hasJsonIptm: false, LIS: 0, pDockQ_PAE: 0, pDockQ_coord: 0,
  mean_intf_pLDDT: 95, mean_intf_PAE_A: 3.5, BSA_A2: 90, wBSA_A2: 90, intf_residues: 2, nis_total: 0,
  n_cb8_contacts: 1, salt_bridges: 0, h_bonds: 0, hb_base: 0, hb_2oh: 0, hb_backbone: 0,
  hydrophobic_contacts: 1, pi_stacking: 0, cation_pi: 0, halogen_bonds: 0, metal_coord_bonds: 0,
  metal_outer_bonds: 0, covalent_bonds: 0, disulfides: 0, steric_clashes: 0, helical_prolines: 0,
  proline_warning: false, f_apolar: 0.5, elec_density_1000A2: 0, mean_w_intf: 1.0, sig_aff: 0.02,
  thermo_gate: 0.5, w_prodigy_blend: 0.0, w_phys_blend: 1.0, lig_burial_pct: 0, pocket_quality: 0,
  rna_specificity_idx: 0, ternary_partners: "", cooperativity_balance: 0,
  contacts: [], mutCatalog: [], lenA: 1, lenB: 1, lociA: "143", lociB: "150", confContactCount: 1
};
const pair2Ctrl = { ...base1hho, chain_pair: "B_HEM147-B_OXY150", confContactCount: 2 };
api.setResults([base1hho, pair2Ctrl]);
api.updateUI();
const lbHtml = dom.leaderboardBody.innerHTML;
if (lbHtml.includes("1 pairs") || !lbHtml.includes("1 pair)") || !lbHtml.includes("2 pairs)")) {
  throw new Error("FAIL #4: Leaderboard Binding Loci pluralization error! Got: " + lbHtml.slice(0, 600));
}

console.log("[PASS #1, #2 JS, #3, #4] Ion+Ion repulsion, strict domain-split notices, clean PDB carryover reset & '(1 pair)' grammar all verified.");
"""
proc = subprocess.run(["node", "-e", node_test], capture_output=True, text=True)
if proc.returncode != 0:
    print(proc.stdout)
    print(proc.stderr, file=sys.stderr)
    sys.exit(1)
print(proc.stdout.strip())
print("\nALL 4 FINAL MICRO-FLAWS VERIFIED CLEANLY.")
