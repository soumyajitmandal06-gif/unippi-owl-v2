#!/usr/bin/env python3
"""Regression suite verifying all 6 final P2/P3 polish fixes in index.html."""
import re
import subprocess
import sys

node_test = r"""
const fs = require("fs");
const html = fs.readFileSync("index.html", "utf8");
const js = html.match(/<script>([\s\S]*?)<\/script>/g).pop().replace(/<\/?script>/g, "");

// Static assertions for #2, #3, #4, #5, #6
if (html.includes("\u2715")) throw new Error("FAIL #2: Residual U+2715 glyph found in index.html!");
const pbMatch = html.match(/<div class="param-bar">([\s\S]*?)<\/div>\s*<\/details>/);
if (!pbMatch) throw new Error("FAIL #3: Missing .param-bar block!");
const subCount = (pbMatch[1].match(/<sub>/g) || []).length;
const wrappedSubs = (pbMatch[1].match(/<span class="param-label-text">[^<]*<sub>/g) || []).length;
if (subCount < 3 || wrappedSubs !== subCount) {
  throw new Error(`FAIL #3: Unwrapped <sub> inside flex .param-bar label! total=${subCount}, wrapped=${wrappedSubs}`);
}
if (!html.includes('placeholder="Filter: PHE, SB, PI, XB"') || !html.includes("width:240px;")) {
  throw new Error("FAIL #4: Contact filter placeholder/width fix missing!");
}
if (!html.includes("five independent evidence tracks") || !html.includes("ordered binding loci with sequence provenance")) {
  throw new Error("FAIL #5: Tab 4 Section 03 intro text still omits Track 5!");
}
if (html.includes("(Version 1.0)") || !html.includes("(UniPPI-OWL v2 · Frozen Physics Model UniPPI-v1.0)")) {
  throw new Error("FAIL #6: Tab 4 Section 06 citation version not aligned!");
}

// Dynamic DOM test for #1 (P2 Stale Output Clearing) & #2 (&times; glyph)
const downloads = [];
const dom = {};
const mk = (id, val="") => (dom[id] = {
  id, value: val, innerHTML: "", textContent: "", style: {}, disabled: false, title: "",
  classList: { add(){}, remove(){}, toggle(){} }
});
for (const [id, v] of [
  ["slotXType","protein"],["slotYType","rna"],["slotXName","X"],["slotYName","Y"],
  ["slotXSeq",""],["slotYSeq",""],["slotXCount","1"],["slotYCount","1"],
  ["slotXMut",""],["slotYMut",""],["slotXBadge",""],["slotYBadge",""],
  ["studioOutputPanel",""],["studioWarningBanner",""],["studioSummaryCards",""],
  ["studioVerdictBox",""],["studioSiteMapWrap",""],["studioPrescreenGrid",""],
  ["studioPreviewFormat","boltz"],["studioJobPreview",""],["studioExportWrap",""],
  ["btnExportAf3Json",""],["extraComponentsContainer",""],["unippiToast",""]
]) mk(id, v);

globalThis.window = { addEventListener(){} };
globalThis.Blob = class { constructor(p){ this.text = p.join(""); } };
globalThis.URL = { createObjectURL(){ return "blob:x"; }, revokeObjectURL(){} };
globalThis.document = {
  getElementById: id => dom[id] || null,
  querySelectorAll: () => [],
  createElement: () => ({ style:{}, click(){ downloads.push(this.download); } }),
  body: { appendChild(){}, removeChild(){} }
};

const api = new Function(js + `
  return { loadStudioPreset, runUniversalStudioPreScreen, exportStudioJob, getLastJobs: () => LAST_STUDIO_JOBS };
`)();

// Step A: Valid preset populates outputs & LAST_STUDIO_JOBS
api.loadStudioPreset("custom_rna");
if (!api.getLastJobs() || !dom.studioJobPreview.textContent.includes("version: 1")) {
  throw new Error("Setup failed: valid preset did not populate Studio outputs.");
}
if (dom.studioExportWrap.style.display !== "block") {
  throw new Error("Setup failed: studioExportWrap not visible on valid run.");
}

// Step B: Trigger INPUT TYPE ERROR after valid run -> must clear ALL stale outputs & block download
dom.slotXSeq.value = "12345!!!@@@BJOUXZ";
api.runUniversalStudioPreScreen();
if (api.getLastJobs() !== null) throw new Error("FAIL #1: LAST_STUDIO_JOBS was not nullified on error!");
if (dom.studioSummaryCards.innerHTML !== "" || dom.studioSiteMapWrap.innerHTML !== "" || dom.studioPrescreenGrid.innerHTML !== "" || dom.studioJobPreview.textContent !== "") {
  throw new Error("FAIL #1: Stale Stage 1 DOM output remained visible after error!");
}
if (dom.studioExportWrap.style.display !== "none") throw new Error("FAIL #1: studioExportWrap was not hidden on error!");
if (!dom.studioWarningBanner.innerHTML.includes("&times; INPUT TYPE ERROR:")) {
  throw new Error("FAIL #2: Error banner missing clean &times; glyph: " + dom.studioWarningBanner.innerHTML);
}
api.exportStudioJob("boltz");
if (downloads.length !== 0) throw new Error("FAIL #1: Stale job file downloaded after error!");

// Step C: Recovery on next valid run restores studioExportWrap & LAST_STUDIO_JOBS
api.loadStudioPreset("custom_rna");
if (dom.studioExportWrap.style.display !== "block" || !api.getLastJobs()) {
  throw new Error("FAIL #1 Recovery: studioExportWrap or LAST_STUDIO_JOBS failed to restore on next valid run!");
}

console.log("[PASS] ALL 6 FINAL POLISH FIXES (#1-#6) VERIFIED IN HEADLESS NODE.");
"""
proc = subprocess.run(["node", "-e", node_test], capture_output=True, text=True)
if proc.returncode != 0:
    print(proc.stdout)
    print(proc.stderr, file=sys.stderr)
    sys.exit(1)
print(proc.stdout.strip())
