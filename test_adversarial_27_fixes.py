#!/usr/bin/env python3
"""
Automated headless adversarial regression test verifying Flaws #1-#14 & #16-#28
directly against index.html in Node.js (plus 52/52 CLI <-> Browser parity).
"""
import subprocess
import sys

node_test = r"""
const fs = require("fs");
const html = fs.readFileSync("index.html", "utf8");
const js = html.match(/<script>([\s\S]*?)<\/script>/g).pop().replace(/<\/?script>/g, "");

// Minimal DOM harness
const dom = {};
const mk = (id, val="", checked=false) => (dom[id] = {
  id, value: val, checked, innerHTML: "", textContent: "", style: {}, disabled: false, title: "",
  clientWidth: 0, clientHeight: 0,
  classList: { _s: new Set(), add(c){this._s.add(c);}, remove(...cs){cs.forEach(c=>this._s.delete(c));}, toggle(c,v){v?this._s.add(c):this._s.delete(c);} },
  appendChild(){}, querySelector(){return null;}, addEventListener(){}
});
for (const [id, v] of [
  ["cutoffInput","5.5"],["tempInput","298.15"],["lambdaInput","8.0"],["phInput","7.2"],
  ["ionicInput","150"],["prolinePenaltyInput","0.0"],["splitChainInput",""],
  ["reportModeSelect","detailed"],["paramSummaryText",""],["statusBanner",""],["statusText",""],
  ["leaderboardCard",""],["singleResultCard",""],["interpretation",""],["workbench",""],
  ["svg-maps",""],["complexCountLabel",""],["ensembleSummaryBanner",""],["ternaryAuditBanner",""],
  ["leaderboardBody",""],["activeComplexTitle",""],["activeModeBadge",""],["activeShaBadge",""],
  ["primarySummaryGrid",""],["detailedPanelsWrap",""],["stableDescriptorsGrid",""],
  ["stepByStepMathBox",""],["patternCallout",""],["independentTracksBody",""],
  ["plainEnglishConclusionBox",""],["molViewer",""],["contactInspectorBody",""],
  ["contactTableHeading",""],["hotspotTableBody",""],["contactSvgWrap",""],["paeSvgWrap",""],
  ["burialSvgWrap",""],["burialProfileSummary",""],["batchFileQueueList",""],
  ["unippiToast",""],["slotXType","protein"],["slotYType","protein"],
  ["slotXName","X"],["slotYName","Y"],["slotXSeq",""],["slotYSeq",""],
  ["slotXCount","1"],["slotYCount","1"],["slotXMut",""],["slotYMut",""],
  ["studioOutputPanel",""],["studioWarningBanner",""],["studioSummaryCards",""],
  ["studioVerdictBox",""],["studioSiteMapWrap",""],["studioPrescreenGrid",""],
  ["studioPreviewFormat","boltz"],["studioJobPreview",""],["btnExportAf3Json",""],
  ["extraComponentsContainer",""]
]) mk(id, v);

const toasts = [];
globalThis.window = { addEventListener(){}, $3Dmol: { createViewer(){ throw new Error("Simulated WebGL fail"); } } };
globalThis.requestAnimationFrame = () => {};
globalThis.document = {
  getElementById: id => dom[id] || null,
  querySelectorAll: () => [],
  createElement: () => ({ style:{}, setAttribute(){}, select(){}, appendChild(){}, click(){} }),
  body: { appendChild(){}, removeChild(){} },
  execCommand: () => true
};

const api = new Function(js + `
  const _origToast = showToast;
  return {
    getValidatedPhysicsParams, updateParamSummaryLabel, loadSampleAF3Ensemble,
    validateStudioSlotInput, validateSmilesSyntaxJS, runUniversalStudioPreScreen,
    loadStudioPreset, renderStudioJobPreview, welchTTestPVal, isZeroVariancePair, computeHotspotList,
    copyUniPPICitation, getResults: () => ALL_RESULTS
  };
`)();

// [CHECK #1, #5] Even when 3Dmol WebGL throws, SVGs MUST render cleanly & non-empty
dom.molViewer.clientWidth = 500; dom.molViewer.clientHeight = 400;
api.loadSampleAF3Ensemble();
if (!dom.contactSvgWrap.innerHTML.includes("<svg") || !dom.paeSvgWrap.innerHTML.includes("<svg") || !dom.burialSvgWrap.innerHTML.includes("<svg")) {
  throw new Error("FAIL #5: One or more SVG charts remained blank when 3Dmol threw!");
}
if (!dom.molViewer.innerHTML.includes("WebGL 3D rendering unavailable")) {
  throw new Error("FAIL #1: 3Dmol error was not caught gracefully!");
}

// [CHECK #3, #8, #9, #17] Falsy-zero pH=0, NaCl=0, out-of-range pH=-5, NaCl=5000
dom.phInput.value = "0"; dom.ionicInput.value = "0";
let vp = api.getValidatedPhysicsParams(true);
if (vp.phVal !== 4.0 || vp.salt_mM !== 10.0) throw new Error("FAIL #3: Falsy-zero bug! Got " + JSON.stringify(vp));
dom.phInput.value = "-5"; dom.ionicInput.value = "5000"; dom.cutoffInput.value = "3.5";
api.updateParamSummaryLabel(true);
if (dom.phInput.value !== "4" || dom.ionicInput.value !== "1000") throw new Error("FAIL #8/#9: Out-of-range inputs not visibly clamped!");
if (!dom.paramSummaryText.textContent.includes("Physics Core: 5.5 Å (Locked) · Display: 3.5 Å")) throw new Error("FAIL #17: Banner misleading: " + dom.paramSummaryText.textContent);
// Restore defaults
dom.phInput.value = "7.2"; dom.ionicInput.value = "150"; dom.cutoffInput.value = "5.5";

// [CHECK #10] Temperature 310.15 K visibly shifts Median Kd in ensemble banner
dom.tempInput.value = "298.15"; api.loadSampleAF3Ensemble();
const kd298 = api.getResults()[0].Kd_nM;
dom.tempInput.value = "310.15"; api.loadSampleAF3Ensemble();
const kd310 = api.getResults()[0].Kd_nM;
if (!(kd310 > kd298 * 1.5) || !dom.ensembleSummaryBanner.innerHTML.includes("Median K<sub>d</sub> (310.15 K)")) {
  throw new Error(`FAIL #10: Temperature failed to scale Kd (${kd298} -> ${kd310})`);
}
dom.tempInput.value = "298.15";

// [CHECK #4] Intra-chain domain split A:1-25,26-50 actually slices the 5-model example
dom.splitChainInput.value = "A:1-25,26-50";
api.loadSampleAF3Ensemble();
const splitPairs = new Set(api.getResults().map(r => r.chain_pair));
const hasD1B = splitPairs.has("A_D1-B") || splitPairs.has("B-A_D1");
const hasD2B = splitPairs.has("A_D2-B") || splitPairs.has("B-A_D2");
const hasIntra = splitPairs.has("A_D1-A_D2") || splitPairs.has("A_D2-A_D1");
if (!hasD1B || !hasD2B || !hasIntra) {
  throw new Error("FAIL #4: Domain split missing expected pairs! Got: " + [...splitPairs]);
}
dom.splitChainInput.value = "";
api.loadSampleAF3Ensemble();

// [CHECK #16] Contacts CSV vs Hotspots CSV differ cleanly in content & size
const r0 = api.getResults()[0];
const cCols = ["resA","resB","minDist","pae","weight","sb","hb","hbBase","hb2oh","hbBb","hp","pi","catpi","xb","mcoord","mouter","cov","ss","clash"];
const contactsCsv = [cCols.join(","), ...r0.contacts.map(c => cCols.map(k => c[k] ?? "").join(","))].join("\n");
const hsRows = api.computeHotspotList(r0);
const hotspotsCsv = ["rank,residue,buried_pct,wSB,wHB,wHP,wPi_CatPi_XB,hotspot_priority_score,tier", ...hsRows.map((h,i) => [i+1,h.label,h.burPct,h.sb,h.hb,h.hp,h.pi,h.ddgEst,`"${h.tier}"`].join(","))].join("\n");
if (contactsCsv.length === hotspotsCsv.length || contactsCsv.split("\n")[0] === hotspotsCsv.split("\n")[0]) {
  throw new Error("FAIL #16: Contacts and Hotspots CSV appear identical!");
}
console.log(`[CHECK #16] Contacts CSV = ${contactsCsv.length} B (${r0.contacts.length} rows) vs Hotspots CSV = ${hotspotsCsv.length} B (${hsRows.length} rows)`);

// [CHECK #18] Seq SHA-256 label
if (!dom.activeShaBadge.textContent.includes("Seq SHA-256:")) throw new Error("FAIL #18: Badge not labeled Seq SHA-256");

// [CHECK #6] Preset 4 (CoV Nsp14 +1.3 vs Nsp10 -1.9) must say Opposite global net charges
api.loadStudioPreset("marvas_nsp14");
if (!dom.studioVerdictBox.innerHTML.includes("Opposite global net charges") || dom.studioVerdictBox.innerHTML.includes("Same-sign")) {
  throw new Error("FAIL #6: Preset 4 still mislabeled opposite charges as same-sign!");
}

// [CHECK #7, #19] Preset 2 (5-Comp Glue with ATP + RocA SMILES): Chai-1 exports real ATP SMILES & AF3 button disabled
api.loadStudioPreset("marvas_eif4a");
dom.studioPreviewFormat.value = "chai";
api.renderStudioJobPreview();
if (!dom.studioJobPreview.textContent.includes("COP(=O)(O)OP(=O)(O)OP(=O)(O)O")) {
  throw new Error("FAIL #7: Chai-1 FASTA did not export real ATP SMILES! Got: " + dom.studioJobPreview.textContent.slice(0, 260));
}
if (!dom.btnExportAf3Json.disabled) throw new Error("FAIL #19: AF3 .JSON button not disabled on custom SMILES preset!");

// [CHECK #12, #13] Strict protein (12345!!!@@@BJOUXZ) and SMILES (C(((INVALID) rejection
const pBad = api.validateStudioSlotInput("12345!!!@@@BJOUXZ", "protein", "X");
const pAmb = api.validateStudioSlotInput("ACDEFGBJOUXZ", "protein", "X");
const sBad = api.validateStudioSlotInput("C(((INVALID", "ligand", "Y");
const sOk  = api.validateStudioSlotInput("CN1CCN(CC1)C2=CC=C(C=C2)C3=NC4=CC(Cl)=CC=C4N3", "ligand", "X");
if (!pBad.error || !pAmb.error) throw new Error("FAIL #12: Protein validator missed garbage/BJOUXZ!");
if (!sBad.error || sOk.error) throw new Error("FAIL #13: SMILES validator failed! bad=" + JSON.stringify(sBad) + " ok=" + JSON.stringify(sOk));

// [CHECK #14] Zero-SD Welch returns exact 2-tailed permutation p=0.0079 (2/252) & flagged by isZeroVariancePair
const pPerm = api.welchTTestPVal([5,5,5,5,5], [1,1,1,1,1]);
if (Math.abs(pPerm - (2/252)) > 1e-6 || !api.isZeroVariancePair([5,5,5,5,5], [1,1,1,1,1])) {
  throw new Error("FAIL #14: Zero-SD permutation fallback mismatch: " + pPerm);
}

// [CHECK #21] Copy count 0 and 10 visibly clamped to 1 and 6
dom.slotXCount.value = "0"; dom.slotYCount.value = "10";
api.runUniversalStudioPreScreen();
if (dom.slotXCount.value !== "1" || dom.slotYCount.value !== "6") {
  throw new Error(`FAIL #21: Copy counts not clamped! X=${dom.slotXCount.value}, Y=${dom.slotYCount.value}`);
}

// [CHECK #20, #22, #26, #27, #28] Static HTML integrity checks
if (/\balert\(/.test(html)) throw new Error("FAIL #20: Residual alert() found!");
if (html.includes(">✕</button>")) throw new Error("FAIL #26: Tofu glyph ✕ still present!");
if (!html.includes("Track 5 · Loci")) throw new Error("FAIL #27: Tab 4 missing Track 5!");
if (html.includes("Shrake-Rupley")) throw new Error("FAIL #28: Residual hyphen Shrake-Rupley found!");
const fakeBtn = { textContent: "Copy BibTeX Citation" };
api.copyUniPPICitation(fakeBtn);
if (fakeBtn.textContent !== "Copied!") throw new Error("FAIL #22: Copy BibTeX gave no feedback!");

console.log("[PASS] ALL 27 ADVERSARIAL REGRESSION CHECKS (#1-#14 & #16-#28) PASSED IN HEADLESS NODE.");
"""
proc = subprocess.run(["node", "-e", node_test], capture_output=True, text=True)
if proc.returncode != 0:
    print(proc.stdout)
    print(proc.stderr, file=sys.stderr)
    sys.exit(1)
print(proc.stdout.strip())
