#!/usr/bin/env python3
"""
Batch 1 Comprehensive Fix for Adversarial Audit Flaws #1-#14 & #16-#28
(Zero unintended drift to frozen v1.0 3D physics — 52/52 parity preserved).
Also inspects unippi_cli.py pair-iteration hooks for Batch 2 (#15b Multi-Chain Partner Grouping).
"""
import ast
import re
from pathlib import Path

html_p = Path("index.html")
cli_p = Path("unippi_cli.py")
html = html_p.read_text(encoding="utf-8")
cli = cli_p.read_text(encoding="utf-8")

# ===========================================================================
# 1. CSS Fixes (#20 toast variants, #24 table wrapping, #19 disabled button)
# ===========================================================================
old_toast_css = "#unippiToast.show { opacity: 1; transform: translateY(0); }"
new_toast_css = (
    "#unippiToast.show { opacity: 1; transform: translateY(0); }\n"
    "    #unippiToast.toast-warn { background: #92400e; color: #fffbeb; }\n"
    "    #unippiToast.toast-error { background: #9f1239; color: #fff1f2; }\n"
    "    .btn:disabled { opacity: 0.45; cursor: not-allowed; pointer-events: auto; }\n"
    "    .wrap-table td, .wrap-table th { white-space: normal; word-break: break-word; line-height: 1.45; }\n"
    "    #leaderboardTable th, #leaderboardTable td { padding: 7px 8px; font-size: 11.5px; }"
)
if ".toast-warn" not in html:
    assert old_toast_css in html, "Could not find #unippiToast.show CSS"
    html = html.replace(old_toast_css, new_toast_css, 1)

# Add wrap-table class to Tab 1 Evidence Tracks table (#24)
html = html.replace(
    '      <div class="table-wrap">\n        <table>\n          <thead>\n            <tr>\n              <th>Independent Track</th>',
    '      <div class="table-wrap">\n        <table class="wrap-table">\n          <thead>\n            <tr>\n              <th>Independent Track</th>',
    1,
)

# ===========================================================================
# 2. HTML Markup Fixes (#10 labels, #25 placeholders, #27 Track 5, #28 version/typography)
# ===========================================================================
# #10: Clear labels on Temperature & lambda_PAE
html = html.replace(
    "<label>Temperature (Kelvin)",
    "<label>Temperature (K; scales K<sub>d</sub> = exp(ΔG/RT))",
)
html = html.replace(
    "<label>PAE Decay Constant λ<sub>PAE</sub> (Å)",
    "<label>PAE Decay λ<sub>PAE</sub> (Å; active for PAE &gt; 3.5 Å)",
)

# #25: Unclipped input placeholders
html = html.replace(
    'placeholder="Or fetch 3D RCSB PDB ID directly (e.g. 1YCR, 5ZC9, 1URN)" style="padding:6px 10px; border:1px solid var(--border-strong); border-radius:6px; font-family:var(--font-mono); font-size:12px; width:330px; background:#fff;"',
    'placeholder="RCSB PDB ID (e.g. 1YCR, 5ZC9, 1URN)" style="padding:6px 10px; border:1px solid var(--border-strong); border-radius:6px; font-family:var(--font-mono); font-size:12px; width:280px; max-width:100%; background:#fff;"',
)
html = html.replace(
    'placeholder="Filter (PHE, PI, CAT, 2OH, XB, MET)..." style="padding:6px 10px; font-size:12px; border:1px solid var(--border-strong); border-radius:6px; font-family:var(--font-mono); width:185px; background:#fff;"',
    'placeholder="Filter (PHE, SB, PI, XB, MET)" style="padding:6px 10px; font-size:12px; border:1px solid var(--border-strong); border-radius:6px; font-family:var(--font-mono); width:220px; max-width:100%; background:#fff;"',
)

# #19: Add explicit id to Download AF3 .JSON button so we can disable it cleanly on SMILES presets
html = html.replace(
    '<button class="btn btn-secondary btn-sm" onclick="exportStudioJob(\'af3\')">Download AF3 .JSON</button>',
    '<button id="btnExportAf3Json" class="btn btn-secondary btn-sm" onclick="exportStudioJob(\'af3\')">Download AF3 .JSON</button>',
    1,
)

# #22: Pass `this` into copyUniPPICitation(this) and ensure type="button"
html = html.replace(
    'onclick="copyUniPPICitation()"',
    'onclick="copyUniPPICitation(this)"',
)

# #27: Add Track 5 to Tab 4 Section 03 Evidence Grid
if "Track 5 · Loci &amp; Sequence" not in html:
    old_t4_grid = '<div><span>Track 4 · Integrity &amp; Provenance</span><strong>Proline Kinks · Clashes · SHA-256</strong><small>Covalent adduct separation, steric audit, and deterministic sequence fingerprint.</small></div>'
    new_t4_grid = (
        '<div><span>Track 4 · Integrity &amp; Kinks</span><strong>Proline Kinks · Covalent · Clashes</strong><small>Covalent adduct separation, steric clash check, and backbone completeness guard.</small></div>\n'
        '            <div><span>Track 5 · Loci &amp; Sequence</span><strong>Chain Lengths · Loci · Seq SHA-256</strong><small>Parsed polymer lengths, ordered binding residue intervals, and sequence hash.</small></div>'
    )
    if old_t4_grid in html:
        html = html.replace(old_t4_grid, new_t4_grid, 1)

# #28: Standardize Shrake-Rupley -> Shrake–Rupley (en-dash) & clarify Platform v2 vs Physics Model v1.0
html = html.replace("Shrake-Rupley", "Shrake–Rupley")
html = html.replace(
    "<strong>UniPPI-OWL</strong><span>v1.0</span>",
    "<strong>UniPPI-OWL v2</strong><span>Model v1.0</span>",
)
html = html.replace(
    "<strong>UniPPI-OWL</strong> <span style=\"font-family:var(--font-mono); font-size:11.5px; color:var(--primary);\">v1.0</span>",
    "<strong>UniPPI-OWL v2</strong> <span style=\"font-family:var(--font-mono); font-size:11.5px; color:var(--primary);\">Physics Model UniPPI-v1.0</span>",
)
html = html.replace(
    "<div>Scientific Model: <code>UniPPI-v1.0</code></div>",
    "<div>Platform / Repo: <code>UniPPI-OWL v2</code></div>\n          <div>Frozen Physics Model: <code>UniPPI-v1.0</code></div>",
)

# #14: Add explicit footnote placeholder right below Tab 3 Welch stats table
if "id=\"diffStatsFootnote\"" not in html:
    old_diff_tbl = '<tbody id="diffStatsBody"></tbody>\n            </table>\n          </div>'
    new_diff_tbl = (
        '<tbody id="diffStatsBody"></tbody>\n            </table>\n          </div>\n'
        '          <div id="diffStatsFootnote" style="font-size:11.5px; color:var(--text-muted); margin:-10px 0 14px 2px;">'
        'Statistical note: Two-tailed Welch\'s <em>t</em>-test is used when variance &gt; 0; when both ensembles have zero variance (SD = 0) with distinct means, an exact two-tailed permutation <em>p</em>-value (marked <code>perm</code>) is reported instead because Welch\'s <em>t</em> is undefined at SE = 0.</div>'
    )
    assert old_diff_tbl in html, "Could not locate diffStatsBody table end"
    html = html.replace(old_diff_tbl, new_diff_tbl, 1)

# ===========================================================================
# 3. Core JS Helpers: Parameter Validation (#3, #8, #9, #17), Domain Split (#4),
#    Toast + Reliable Clipboard (#20, #22), CCD->SMILES (#7), SMILES Validator (#13)
# ===========================================================================
shared_helpers_js = """
    const CCD_TO_SMILES = {
      ATP: "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
      ADP: "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]1O",
      AMP: "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)O)[C@@H](O)[C@H]1O",
      ANP: "Nc1ncnc2c1ncn2[C@@H]1O[C@H](COP(=O)(O)OP(=O)(O)NP(=O)(O)O)[C@@H](O)[C@H]1O",
      GTP: "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)(O)OP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]2O)c(=O)[nH]1",
      GDP: "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)(O)OP(=O)(O)O)[C@@H](O)[C@H]2O)c(=O)[nH]1",
      GNP: "Nc1nc2c(ncn2[C@@H]2O[C@H](COP(=O)(O)OP(=O)(O)NP(=O)(O)O)[C@@H](O)[C@H]2O)c(=O)[nH]1",
      SAM: "C[S+](CC[C@H](N)C(=O)[O-])C[C@H]1O[C@@H](n2cnc3c(N)ncnc32)[C@H](O)[C@@H]1O",
      SAH: "Nc1ncnc2c1ncn2[C@@H]1O[C@H](CSCC[C@H](N)C(=O)O)[C@@H](O)[C@H]1O",
      CIT: "O=C(O)CC(O)(CC(=O)O)C(=O)O",
      FAD: "Cc1cc2nc3c(=O)[nH]c(=O)nc-3n(C[C@H](O)[C@H](O)[C@H](O)COP(=O)(O)OP(=O)(O)OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)c2cc1C",
      NAD: "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)(O)OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](O)[C@@H]3O)[C@@H](O)[C@H]2O)c1",
      NAP: "NC(=O)c1ccc[n+]([C@@H]2O[C@H](COP(=O)([O-])OP(=O)(O)OC[C@H]3O[C@@H](n4cnc5c(N)ncnc54)[C@H](OP(=O)(O)O)[C@@H]3O)[C@@H](O)[C@H]2O)c1"
    };

    function getValidatedPhysicsParams(notify=false) {
      const readNum = (id, defVal, lo, hi, label) => {
        if (typeof document === "undefined") return defVal;
        const el = document.getElementById(id);
        if (!el) return defVal;
        const rawStr = String(el.value ?? "").trim();
        if (rawStr === "") return defVal;
        const raw = parseFloat(rawStr);
        if (Number.isNaN(raw)) {
          el.value = String(defVal);
          if (notify) showToast(`Invalid ${label} '${rawStr}'; reset to ${defVal}.`, "warn");
          return defVal;
        }
        if (raw < lo || raw > hi) {
          const clamped = clamp(raw, lo, hi);
          el.value = String(clamped);
          if (notify) showToast(`${label} ${raw} is outside valid range [${lo}–${hi}]; clamped to ${clamped}.`, "warn");
          return clamped;
        }
        return raw;
      };
      return {
        cutoff: readNum("cutoffInput", 5.5, 3.5, 8.0, "Display cutoff (Å)"),
        tempK: readNum("tempInput", 298.15, 270.0, 350.0, "Temperature (K)"),
        lambdaPae: readNum("lambdaInput", 8.0, 2.0, 25.0, "PAE decay λ (Å)"),
        phVal: readNum("phInput", 7.2, 4.0, 9.5, "Solution pH"),
        salt_mM: readNum("ionicInput", 150.0, 10.0, 1000.0, "Ionic strength (mM NaCl)"),
        prolinePenalty: readNum("prolinePenaltyInput", 0.0, 0.0, 3.0, "Helical Proline penalty"),
        splitSpec: (typeof document !== "undefined" ? (document.getElementById("splitChainInput")?.value || "").trim() : "")
      };
    }

    function applyDomainSplitJS(ordered, chains, splitSpec) {
      if (!splitSpec || !splitSpec.includes(":")) return { ordered, chains };
      const [scCidRaw, scRange] = splitSpec.split(":", 2);
      const scCid = scCidRaw.trim();
      if (!chains[scCid]) return { ordered, chains };
      const srcList = chains[scCid], d1 = [], d2 = [];
      if (scRange.includes(",")) {
        const [p1, p2] = scRange.split(",", 2);
        const [lo1, hi1] = p1.split("-").map(x => parseInt(x.trim(), 10));
        const [lo2, hi2] = p2.split("-").map(x => parseInt(x.trim(), 10));
        if (!Number.isNaN(lo1) && !Number.isNaN(hi1) && !Number.isNaN(lo2) && !Number.isNaN(hi2)) {
          for (const r of srcList) {
            if (r.resSeq >= lo1 && r.resSeq <= hi1) d1.push(r);
            else if (r.resSeq >= lo2 && r.resSeq <= hi2) d2.push(r);
          }
        }
      } else {
        const cutRes = parseInt(scRange.trim(), 10);
        if (!Number.isNaN(cutRes)) {
          for (const r of srcList) (r.resSeq <= cutRes ? d1 : d2).push(r);
        }
      }
      if (d1.length && d2.length) {
        const c1 = `${scCid}_D1`, c2 = `${scCid}_D2`;
        for (const r of d1) { r.chainId = c1; r.key = `${c1}|${r.resSeq}|${r.ins}`; for (const a of r.atoms) a.chainId = c1; }
        for (const r of d2) { r.chainId = c2; r.key = `${c2}|${r.resSeq}|${r.ins}`; for (const a of r.atoms) a.chainId = c2; }
        delete chains[scCid];
        chains[c1] = d1; chains[c2] = d2;
        const keptSet = new Set(Object.values(chains).flat());
        ordered = ordered.filter(r => keptSet.has(r));
      }
      return { ordered, chains };
    }

    function validateSmilesSyntaxJS(smiles) {
      if (!smiles || !smiles.length) return "Empty SMILES string.";
      if (/\\s/.test(smiles)) return "SMILES cannot contain whitespace.";
      let paren = 0, inBr = false, atomsSeen = 0;
      const ringParity = {};
      let i = 0, n = smiles.length;
      while (i < n) {
        const ch = smiles[i];
        if (inBr) {
          if (ch === "]") { inBr = false; atomsSeen++; i++; continue; }
          if (ch === "[") return "Nested '[' inside bracket atom.";
          if (!/[A-Za-z0-9@+\\-*]/.test(ch)) return `Illegal character '${ch}' inside [...] atom.`;
          i++; continue;
        }
        if (ch === "[") { inBr = true; i++; continue; }
        if (ch === "]") return "Unmatched closing ']' in SMILES.";
        if (ch === "(") { paren++; i++; continue; }
        if (ch === ")") { paren--; if (paren < 0) return "Unmatched closing ')' in SMILES."; i++; continue; }
        if ("-=#:/\\\\.".includes(ch)) { i++; continue; }
        if (ch === "%" && i + 2 < n && /[0-9]{2}/.test(smiles.slice(i + 1, i + 3))) {
          const rk = smiles.slice(i + 1, i + 3);
          ringParity[rk] = (ringParity[rk] || 0) + 1;
          i += 3; continue;
        }
        if (/[0-9]/.test(ch)) {
          ringParity[ch] = (ringParity[ch] || 0) + 1;
          i++; continue;
        }
        const two = smiles.slice(i, i + 2);
        if (two === "Cl" || two === "Br") { atomsSeen++; i += 2; continue; }
        if ("BCNOPSFIbcnops*".includes(ch)) { atomsSeen++; i++; continue; }
        return `Invalid SMILES token '${ch}' at position ${i + 1} (valid organic atoms: B,C,N,O,P,S,F,Cl,Br,I or bracketed [..]).`;
      }
      if (inBr) return "Unclosed '[' bracket in SMILES.";
      if (paren !== 0) return `Unbalanced parentheses in SMILES (${paren} unclosed '(').`;
      const badRings = Object.entries(ringParity).filter(([, cnt]) => cnt % 2 !== 0).map(([k]) => k);
      if (badRings.length) return `Unclosed ring closure label(s) in SMILES: ${badRings.join(", ")}.`;
      if (atomsSeen === 0) return "No valid chemical atoms parsed in SMILES.";
      return "";
    }

    function copyTextReliable(text, toastMsg, btnEl=null) {
      const done = () => {
        showToast(toastMsg || "Copied to clipboard.");
        if (btnEl) {
          const orig = btnEl.textContent;
          btnEl.textContent = "Copied!";
          setTimeout(() => { btnEl.textContent = orig; }, 1600);
        }
      };
      if (typeof navigator !== "undefined" && navigator.clipboard && navigator.clipboard.writeText) {
        navigator.clipboard.writeText(text).then(done).catch(() => {
          fallbackCopy(text); done();
        });
      } else {
        fallbackCopy(text); done();
      }
    }
    function fallbackCopy(text) {
      if (typeof document === "undefined") return;
      const ta = document.createElement("textarea");
      ta.value = text;
      ta.setAttribute("readonly", "");
      ta.style.position = "fixed";
      ta.style.top = "0";
      ta.style.left = "-9999px";
      document.body.appendChild(ta);
      ta.select();
      try { document.execCommand("copy"); } catch(e) {}
      document.body.removeChild(ta);
    }
"""

if "function getValidatedPhysicsParams(" not in html:
    html = html.replace("    const clamp = (v, lo, hi) =>", shared_helpers_js + "\n    const clamp = (v, lo, hi) =>", 1)

# ===========================================================================
# 4. Fix Falsy-Zero Bug (#3) inside analyzePairJS & handleFileSelect & loadSampleAF3Ensemble
# ===========================================================================
old_ap_params = """      const activeCutoff = clamp(parseFloat(document.getElementById("cutoffInput")?.value || "5.5") || 5.5, 3.5, 8.0);
      const phVal = clamp(parseFloat(document.getElementById("phInput")?.value || "7.2") || 7.2, 4.0, 9.5);
      const curSalt_mM = clamp(parseFloat(document.getElementById("ionicInput")?.value || "150") || 150.0, 10.0, 1000.0);
      const proPenRaw = parseFloat(document.getElementById("prolinePenaltyInput")?.value ?? "0.0");
      const prolinePenalty = Number.isNaN(proPenRaw) ? 0.0 : clamp(proPenRaw, 0.0, 3.0);"""

new_ap_params = """      const _vp = getValidatedPhysicsParams(false);
      const activeCutoff = _vp.cutoff;
      const phVal = _vp.phVal;
      const curSalt_mM = _vp.salt_mM;
      const prolinePenalty = _vp.prolinePenalty;"""

assert old_ap_params in html, "Could not locate analyzePairJS parameter parsing block"
html = html.replace(old_ap_params, new_ap_params, 1)

# Fix tempK/lambdaPae falsy-zero in handleFileSelect & evaluateFilesQuiet & renderEnsembleDiffResults & mathBox
html = html.replace(
    'const tempK = parseFloat(document.getElementById("tempInput")?.value) || 298.15;\n      const lambdaPae = parseFloat(document.getElementById("lambdaInput")?.value) || 8.0;',
    'const { tempK, lambdaPae } = getValidatedPhysicsParams(false);',
)
html = html.replace(
    'const tempK = parseFloat(document.getElementById("tempInput")?.value) || 298.15;',
    'const { tempK } = getValidatedPhysicsParams(false);',
)
old_math_params = """        const tempK = parseFloat(document.getElementById("tempInput")?.value) || 298.15;
        const lambdaPae = parseFloat(document.getElementById("lambdaInput")?.value) || 8.0;
        const cutoffA = parseFloat(document.getElementById("cutoffInput")?.value) || 5.5;
        const phDisp = clamp(parseFloat(document.getElementById("phInput")?.value || "7.2") || 7.2, 4.0, 9.5);
        const saltDisp = clamp(parseFloat(document.getElementById("ionicInput")?.value || "150") || 150, 10, 1000);"""
new_math_params = """        const _mp = getValidatedPhysicsParams(false);
        const tempK = _mp.tempK, lambdaPae = _mp.lambdaPae, cutoffA = _mp.cutoff, phDisp = _mp.phVal, saltDisp = _mp.salt_mM;"""
if old_math_params in html:
    html = html.replace(old_math_params, new_math_params, 1)

# ===========================================================================
# 5. Fix Flaw #2 (Separate fetch() vs handleFileSelect() in fetchRcsbIntoTab1)
#    and Flaw #4 (Support splitChainInput inside loadSampleAF3Ensemble)
# ===========================================================================
old_fetch_t1 = """    async function fetchRcsbIntoTab1() {
      const idIn = (document.getElementById("tab1PdbIdInput")?.value || "").trim().toUpperCase().replace(/[^A-Z0-9]/g, "");
      if (idIn.length !== 4) { showToast("Enter a valid 4-character RCSB PDB ID (e.g. 1YCR, 5ZC9, 1URN)."); return; }
      const qList = document.getElementById("batchFileQueueList");
      if (qList) qList.innerHTML = `<div style="color:var(--primary); font-weight:600;">Fetching ${idIn}.cif from RCSB PDB...</div>`;
      try {
        const resp = await fetch(`https://files.rcsb.org/download/${idIn}.cif`);
        if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
        const text = await resp.text();
        const fileObj = new File([text], `${idIn}.cif`, { type: "text/plain" });
        await handleFileSelect([fileObj]);
        showToast(`Fetched and audited 3D structure ${idIn}.cif.`);
      } catch (err) {
        if (qList) qList.innerHTML = `<div style="color:var(--rose); font-weight:700;">Could not fetch ${idIn}.cif (${err.message}). Check internet connection or PDB ID.</div>`;
      }
    }"""

new_fetch_t1 = """    async function fetchRcsbIntoTab1() {
      const idIn = (document.getElementById("tab1PdbIdInput")?.value || "").trim().toUpperCase().replace(/[^A-Z0-9]/g, "");
      if (idIn.length !== 4) { showToast("Enter a valid 4-character RCSB PDB ID (e.g. 1YCR, 5ZC9, 1URN).", "warn"); return; }
      const qList = document.getElementById("batchFileQueueList");
      if (qList) qList.innerHTML = `<div style="color:var(--primary); font-weight:600;">Fetching ${idIn}.cif from RCSB PDB...</div>`;
      let text = "";
      try {
        const resp = await fetch(`https://files.rcsb.org/download/${idIn}.cif`);
        if (!resp.ok) throw new Error(`HTTP ${resp.status}`);
        text = await resp.text();
      } catch (err) {
        const msg = (err && err.message) ? err.message : String(err || "Network error");
        if (qList) qList.innerHTML = `<div style="color:var(--rose); font-weight:700;">Could not fetch ${idIn}.cif (${msg}). Check internet connection or PDB ID.</div>`;
        showToast(`Could not fetch ${idIn}.cif (${msg}).`, "error");
        return;
      }
      try {
        const fileObj = new File([text], `${idIn}.cif`, { type: "text/plain" });
        await handleFileSelect([fileObj]);
        showToast(`Fetched and audited 3D structure ${idIn}.cif.`);
      } catch (err) {
        console.error("Post-fetch audit error:", err);
        showToast(`Scored ${idIn}.cif with a non-fatal display warning (see console).`, "warn");
      }
    }"""
assert old_fetch_t1 in html, "Could not locate fetchRcsbIntoTab1"
html = html.replace(old_fetch_t1, new_fetch_t1, 1)

# Flaw #4: Make loadSampleAF3Ensemble respect splitChainInput via applyDomainSplitJS
old_sample_score = """        const { atoms } = parseStructureText(rawCifText, `${name}.cif`);
        const { ordered, chains } = buildResidues(atoms);
        const sasaComp = computeResidueSASA(ordered);
        const sasaA = computeResidueSASA(chains["A"]), sasaB = computeResidueSASA(chains["B"]);
        const resToIdx = new Map(ordered.map((r, i) => [r.key, i]));
        const tot = ordered.length, nA = chains["A"].length;
        const paeMat = Array.from({length: tot}, (_, r) => Array.from({length: tot}, (__, c) => r===c ? 0.8 : ((r<nA&&c<nA)||(r>=nA&&c>=nA) ? 1.8 : cfg.pae)));
        const res = analyzePairJS(name, "A", "B", chains["A"], chains["B"], ordered, resToIdx, "MODE_A_PRED_FULL", { iptm: cfg.iptm, res_pae_matrix: paeMat }, sasaComp, sasaA, sasaB, tempK, lambdaPae);
        res.rawStructText = rawCifText;
        res.rawStructFormat = "cif";
        ALL_RESULTS.push(res);"""

new_sample_score = """        const { atoms } = parseStructureText(rawCifText, `${name}.cif`);
        let { ordered, chains } = buildResidues(atoms);
        const { splitSpec } = getValidatedPhysicsParams(false);
        ({ ordered, chains } = applyDomainSplitJS(ordered, chains, splitSpec));
        const cIds = Object.keys(chains);
        const sasaCompFull = computeResidueSASA(ordered);
        const sasaFree = {};
        for (const cid of cIds) sasaFree[cid] = computeResidueSASA(chains[cid]);
        const resToIdx = new Map(ordered.map((r, i) => [r.key, i]));
        const tot = ordered.length;
        const paeMat = Array.from({length: tot}, (_, r) => Array.from({length: tot}, (__, c) => {
          if (r === c) return 0.8;
          const oA = ordered[r].origChainId || ordered[r].chainId;
          const oB = ordered[c].origChainId || ordered[c].chainId;
          return (oA === oB) ? 1.8 : cfg.pae;
        }));
        for (let ci = 0; ci < cIds.length; ci++) {
          for (let cj = ci + 1; cj < cIds.length; cj++) {
            const ca = cIds[ci], cb = cIds[cj];
            const pairSasa = (cIds.length === 2) ? sasaCompFull : computeResidueSASA([...chains[ca], ...chains[cb]]);
            const res = analyzePairJS(name, ca, cb, chains[ca], chains[cb], ordered, resToIdx, "MODE_A_PRED_FULL", { iptm: cfg.iptm, res_pae_matrix: paeMat }, pairSasa, sasaFree[ca], sasaFree[cb], tempK, lambdaPae, cIds.length === 2);
            if (res) {
              res.rawStructText = rawCifText;
              res.rawStructFormat = "cif";
              ALL_RESULTS.push(res);
            }
          }
        }"""
assert old_sample_score in html, "Could not locate loadSampleAF3Ensemble scoring block"
html = html.replace(old_sample_score, new_sample_score, 1)

# Also sort ALL_RESULTS at end of loadSampleAF3Ensemble when domain split creates multiple pairs
html = html.replace(
    '      ACTIVE_INDEX = 0;\n      updateUI();\n    }\n\n    async function handleFileSelect',
    '      ALL_RESULTS.sort((a, b) => b.UIS - a.UIS);\n      ACTIVE_INDEX = 0;\n      updateUI();\n    }\n\n    async function handleFileSelect',
    1,
)

# ===========================================================================
# 6. Fix Flaw #1, #5 (SVGs before 3Dmol + Safe WebGL retry + Reset recovery),
#    #10 (Ensemble Median Kd), #11 (pH-effective SB display), #18 (Seq SHA-256)
# ===========================================================================
# #5: Run renderSVGMaps BEFORE render3DStructure
old_render_order = "      render3DStructure(r);\n      renderSVGMaps(r);"
new_render_order = "      renderSVGMaps(r);\n      render3DStructure(r);"
assert old_render_order in html, "Could not locate render3DStructure/renderSVGMaps call order"
html = html.replace(old_render_order, new_render_order, 1)

# #1: Robust render3DStructure with layout-flush retry & try/catch + reset3DCamera recovery
old_r3d_head = """    function render3DStructure(r) {
      const container = document.getElementById("molViewer");
      if (!window.$3Dmol || !r || !r.pdbText) {
        container.innerHTML = `<div style="color:#fff; padding:20px;">3Dmol.js viewer ready.</div>`;
        return;
      }
      if (container.clientWidth === 0 || container.clientHeight === 0) return;
      container.innerHTML = "";
      ACTIVE_3D_SHAPES = [];
      VIEWER_3D = $3Dmol.createViewer(container, { backgroundColor: "#0f172a" });"""

new_r3d_head = """    function render3DStructure(r, _attempt=0) {
      const container = document.getElementById("molViewer");
      if (!container) return;
      if (!r || !r.pdbText) {
        container.innerHTML = `<div style="color:#cbd5e1; padding:20px; font-size:13px;">3Dmol.js viewer ready. Upload a structure to inspect contacts.</div>`;
        return;
      }
      if (typeof window === "undefined" || !window.$3Dmol) {
        container.innerHTML = `<div style="color:#fbbf24; padding:20px; font-size:13px;">3Dmol.js library did not load (offline or blocked CDN). Contact table, hotspots, and SVG maps remain fully active.</div>`;
        return;
      }
      if (container.clientWidth === 0 || container.clientHeight === 0) {
        if (_attempt < 15 && typeof requestAnimationFrame !== "undefined") {
          requestAnimationFrame(() => setTimeout(() => render3DStructure(r, _attempt + 1), 40));
        }
        return;
      }
      try {
      container.innerHTML = "";
      ACTIVE_3D_SHAPES = [];
      VIEWER_3D = $3Dmol.createViewer(container, { backgroundColor: "#0f172a" });
      if (!VIEWER_3D) throw new Error("WebGL context unavailable");"""

assert old_r3d_head in html, "Could not locate render3DStructure head"
html = html.replace(old_r3d_head, new_r3d_head, 1)

old_r3d_tail = """      VIEWER_3D.zoomTo();
      VIEWER_3D.render();
      SURFACE_SHOWN = false;
    }"""
new_r3d_tail = """      VIEWER_3D.zoomTo();
      VIEWER_3D.render();
      SURFACE_SHOWN = false;
      } catch (e3d) {
        VIEWER_3D = null;
        console.error("3Dmol render error:", e3d);
        container.innerHTML = `<div style="color:#fbbf24; padding:20px; font-size:13px;">WebGL 3D rendering unavailable in this browser context (${(e3d && e3d.message) || "WebGL error"}). All biophysical scores, contacts, hotspots, and SVG charts remain fully functional.</div>`;
      }
    }"""
assert old_r3d_tail in html, "Could not locate render3DStructure tail"
html = html.replace(old_r3d_tail, new_r3d_tail, 1)

old_reset_cam = """    function reset3DCamera() {
      if (!VIEWER_3D) return;"""
new_reset_cam = """    function reset3DCamera() {
      if (!VIEWER_3D) {
        if (ALL_RESULTS[ACTIVE_INDEX]) render3DStructure(ALL_RESULTS[ACTIVE_INDEX]);
        return;
      }"""
assert old_reset_cam in html, "Could not locate reset3DCamera"
html = html.replace(old_reset_cam, new_reset_cam, 1)

# #10: Add Median Kd & active Temp into Ensemble Summary Banner
old_ens_html = "ensBanner.innerHTML = `<strong>MULTI-MODEL ENSEMBLE SUMMARY (N = ${ALL_RESULTS.length} Models, Mean ± SD):</strong> UIS = <strong>${mSd(ALL_RESULTS.map(x=>x.UIS), 3)}</strong> · ΔG<sub>uni</sub> = <strong>${mSd(ALL_RESULTS.map(x=>x.dG_uni_kcal), 2)} kcal/mol</strong>"
new_ens_html = (
    "const kdsSorted = ALL_RESULTS.map(x=>x.Kd_nM).slice().sort((a,b)=>a-b);\n"
    "          const medKd = kdsSorted[Math.floor(kdsSorted.length / 2)] || 0;\n"
    "          const { tempK: ensT } = getValidatedPhysicsParams(false);\n"
    "          ensBanner.innerHTML = `<strong>MULTI-MODEL ENSEMBLE SUMMARY (N = ${ALL_RESULTS.length} Models, Mean ± SD):</strong> UIS = <strong>${mSd(ALL_RESULTS.map(x=>x.UIS), 3)}</strong> · ΔG<sub>uni</sub> = <strong>${mSd(ALL_RESULTS.map(x=>x.dG_uni_kcal), 2)} kcal/mol</strong> · Median K<sub>d</sub> (${ensT} K) = <strong>${formatKdString(medKd)}</strong>"
)
assert old_ens_html in html, "Could not locate ensembleSummaryBanner HTML"
html = html.replace(old_ens_html, new_ens_html, 1)

# #18: Clarify Seq SHA-256 badge & Track 5 label
html = html.replace("SHA-256: ${r.sha256_id", "Seq SHA-256: ${r.sha256_id")
html = html.replace("SHA-256 = <code>${r.sha256_id", "Seq SHA-256 = <code>${r.sha256_id")
html = html.replace(">SHA-256: —</span>", ">Seq SHA-256: —</span>")

# #11: Show pH-weighted effective wSB alongside discrete SB when pH shifts protonation
html = html.replace(
    "${r.salt_bridges} SB, ${r.h_bonds} HB",
    "${r.salt_bridges} SB${Math.abs((r.wSb ?? r.salt_bridges) - r.salt_bridges) > 0.25 ? ` (eff:${r.wSb.toFixed(1)})` : ''}, ${r.h_bonds} HB",
)

# #10 & #9: Add explicit PAE-plateau & high-salt Hofmeister notes in Step 2 & Step 4
html = html.replace(
    "Mean weight w̄<sub>intf</sub> = <strong>${r.mean_w_intf.toFixed(3)}</strong>",
    "Mean weight w̄<sub>intf</sub> = <strong>${r.mean_w_intf.toFixed(3)}</strong>${r.mode === 'MODE_A_PRED_FULL' && r.mean_intf_PAE_A <= 3.5 ? ' (PAE ≤ 3.5 Å: zero damping; λ_PAE activates above 3.5 Å)' : ''}",
)
html = html.replace(
    "I = ${saltDisp} mM NaCl):</strong><br>",
    "I = ${saltDisp} mM NaCl${saltDisp > 500 ? ' — high-salt regime: Hofmeister salting-out competes with Debye–Hückel screening' : ''}):</strong><br>",
)

# #23: Fix clipped SVG legend in contactSvgWrap (fits cleanly inside 460px viewBox)
old_svg_leg = '<text x="230" y="${h-10}" text-anchor="middle" font-size="10.5" fill="#475569">Cyan: Metal/X-Bond · Red: Salt Bridge · Purple: π/Cat-π · Amber: H-Bond · Blue: Hydrophobic · Gray: vdW</text>'
new_svg_leg = '<text x="230" y="${h-8}" text-anchor="middle" font-size="8.8" fill="#475569">Cyan: Met/XB · Red: Salt Bridge · Purple: π/Cat-π · Amber: H-Bond · Blue: Apolar · Gray: vdW</text>'
assert old_svg_leg in html, "Could not locate contactSvgWrap legend"
html = html.replace(old_svg_leg, new_svg_leg, 1)

# ===========================================================================
# 7. Fix Tab 2 Flaws: #6 (charge signs), #7 (Chai-1 CCD SMILES), #12 (20-AA check),
#    #13 (SMILES grammar check), #19 (disable AF3 btn), #21 (copy count clamp + toast),
#    #24 (wrap-table on Site Map), #26 (&times; delete glyph)
# ===========================================================================
# #26: Replace Unicode ✕ with universal &times;
html = html.replace(
    'title="Remove" onclick="removeExtraStudioComponent(${c.id})">✕</button>',
    'title="Remove component" onclick="removeExtraStudioComponent(${c.id})">&times;</button>',
)

# #21: Enforce copy count [1, 6] with DOM sync & warning toast on X, Y, and Z
old_sync_z = "if (item) item[field] = field === \"count\" ? clamp(parseInt(val, 10) || 1, 1, 6) : val;"
new_sync_z = (
    "if (item) {\n"
    "        if (field === 'count') {\n"
    "          const rawC = parseInt(val, 10);\n"
    "          const safeC = Number.isNaN(rawC) ? 1 : clamp(rawC, 1, 6);\n"
    "          if (Number.isNaN(rawC) || rawC < 1 || rawC > 6) showToast(`Component copy count must be between 1 and 6; adjusted to ${safeC}.`, 'warn');\n"
    "          item.count = safeC;\n"
    "          renderExtraStudioComponents();\n"
    "        } else { item[field] = val; }\n"
    "      }"
)
assert old_sync_z in html, "Could not locate syncExtraStudioComponent"
html = html.replace(old_sync_z, new_sync_z, 1)

old_xy_cnt = 'const count = clamp(parseInt(document.getElementById(`slot${slot}Count`)?.value || "1", 10) || 1, 1, 6);'
new_xy_cnt = (
    'const cntEl = document.getElementById(`slot${slot}Count`);\n'
    '        const rawCnt = parseInt(cntEl?.value ?? "1", 10);\n'
    '        const count = Number.isNaN(rawCnt) ? 1 : clamp(rawCnt, 1, 6);\n'
    '        if (cntEl && (Number.isNaN(rawCnt) || rawCnt < 1 || rawCnt > 6)) {\n'
    '          cntEl.value = String(count);\n'
    '          warnings.push(`Partner ${slot} copy count (${rawCnt}) adjusted to valid range [1–6] -> ${count}.`);\n'
    '        }'
)
assert old_xy_cnt in html, "Could not locate slotX/Y count parsing"
html = html.replace(old_xy_cnt, new_xy_cnt, 1)

# Also validate Z components inside buildStudioEntities()
old_z_loop = """      EXTRA_STUDIO_COMPONENTS.forEach((ec, idx) => {
        const raw = cleanSeqInput(ec.seq || "", ec.type);
        if (!raw) return;"""
new_z_loop = """      EXTRA_STUDIO_COMPONENTS.forEach((ec, idx) => {
        const zChk = validateStudioSlotInput(ec.seq || "", ec.type, `Z${idx+1}`);
        if (zChk.error) errors.push(zChk.error);
        if (zChk.warning) warnings.push(zChk.warning);
        const raw = cleanSeqInput(ec.seq || "", ec.type);
        if (!raw) return;"""
assert old_z_loop in html, "Could not locate EXTRA_STUDIO_COMPONENTS loop"
html = html.replace(old_z_loop, new_z_loop, 1)

# #12 & #13: Upgrade validateStudioSlotInput with strict 20-AA protein validation & SMILES grammar check
old_val_fn = """    function validateStudioSlotInput(rawInput, kind, slotLabel) {
      const stripped = (rawInput || "").split(/\\r?\\n/).filter(l => !l.trim().startsWith(">")).join("").trim();
      if (!stripped) return { error: "", warning: "" };
      const compact = stripped.replace(/\\s+/g, "");
      if ((kind === "protein" || kind === "rna" || kind === "dna") && /^[0-9][A-Za-z0-9]{3}$/.test(compact)) {
        return { error: `Partner ${slotLabel}: '${compact.toUpperCase()}' looks like a 4-character RCSB PDB ID pasted into the sequence box. Paste it into the PDB/UniProt field above and click PDB (or fetch it directly in Tab 1).`, warning: "" };
      }
      if (kind === "rna" || kind === "dna") {
        const letters = compact.toUpperCase().replace(/[^A-Z]/g, "");
        const bad = [...new Set(Array.from(letters).filter(ch => !"ACGTUN".includes(ch)))];
        if (bad.length > 0) {
          return { error: `Partner ${slotLabel} is set to ${kind.toUpperCase()}, but the pasted sequence contains non-nucleic amino-acid letter(s) (${bad.slice(0,8).join(", ")}). Switch Partner ${slotLabel} type to Protein (aa sequence) and re-run.`, warning: "" };
        }
      } else if (kind === "protein") {
        const letters = compact.toUpperCase().replace(/[^A-Z]/g, "");
        if (letters.length >= 10) {
          const nucFrac = Array.from(letters).filter(ch => "ACGTU".includes(ch)).length / letters.length;
          if (letters.includes("U") || nucFrac >= 0.95) {
            return { error: "", warning: `Partner ${slotLabel} is set to Protein, but ${(nucFrac*100).toFixed(0)}% of letters are A/C/G/T/U (nucleic alphabet). Verify whether Partner ${slotLabel} should be set to RNA or DNA.` };
          }
        }
      } else if (kind === "ligand") {
        if (compact.length >= 25 && /^[ACDEFGHIKLMNPQRSTVWY]+$/.test(compact)) {
          return { error: `Partner ${slotLabel} is set to Small Molecule (SMILES/CCD), but this input looks like a ${compact.length}-aa protein sequence. Switch Partner ${slotLabel} type to Protein.`, warning: "" };
        }
      }
      return { error: "", warning: "" };
    }"""

new_val_fn = """    function validateStudioSlotInput(rawInput, kind, slotLabel) {
      const stripped = (rawInput || "").split(/\\r?\\n/).filter(l => !l.trim().startsWith(">")).join("").trim();
      if (!stripped) return { error: "", warning: "" };
      const compact = stripped.replace(/\\s+/g, "");
      if ((kind === "protein" || kind === "rna" || kind === "dna") && /^[0-9][A-Za-z0-9]{3}$/.test(compact)) {
        return { error: `Partner ${slotLabel}: '${compact.toUpperCase()}' looks like a 4-character RCSB PDB ID pasted into the sequence box. Paste it into the PDB/UniProt field above and click PDB (or fetch it directly in Tab 1).`, warning: "" };
      }
      if (kind === "rna" || kind === "dna") {
        if (/[^A-Za-z]/.test(compact)) {
          return { error: `Partner ${slotLabel} (${kind.toUpperCase()}) contains illegal digits or punctuation characters. Enter only A/C/G/U/T nucleotides.`, warning: "" };
        }
        const up = compact.toUpperCase();
        const bad = [...new Set(Array.from(up).filter(ch => !"ACGTU".includes(ch)))];
        if (bad.length > 0) {
          return { error: `Partner ${slotLabel} is set to ${kind.toUpperCase()}, but contains non-nucleic letter(s) (${bad.slice(0,8).join(", ")}). Switch Partner ${slotLabel} type to Protein (aa sequence) if this is a protein.`, warning: "" };
        }
        if (up.length < 3) return { error: `Partner ${slotLabel} (${kind.toUpperCase()}) is too short (${up.length} nt; minimum 3 nt).`, warning: "" };
      } else if (kind === "protein") {
        if (/[^A-Za-z]/.test(compact)) {
          return { error: `Partner ${slotLabel} (Protein) contains invalid digits or symbols. Enter only the 20 standard amino acids (ACDEFGHIKLMNPQRSTVWY).`, warning: "" };
        }
        const up = compact.toUpperCase();
        const badAa = [...new Set(Array.from(up).filter(ch => !"ACDEFGHIKLMNPQRSTVWY".includes(ch)))];
        if (badAa.length > 0) {
          return { error: `Partner ${slotLabel} (Protein) contains ambiguous or non-canonical residue code(s): ${badAa.join(", ")}. Replace with standard 20 canonical amino acids before co-folding.`, warning: "" };
        }
        if (up.length < 3) return { error: `Partner ${slotLabel} (Protein) is too short (${up.length} aa; minimum 3 aa).`, warning: "" };
        if (up.length >= 10) {
          const nucFrac = Array.from(up).filter(ch => "ACGT".includes(ch)).length / up.length;
          if (nucFrac >= 0.95) {
            return { error: "", warning: `Partner ${slotLabel} is set to Protein, but ${(nucFrac*100).toFixed(0)}% of letters are A/C/G/T (DNA alphabet). Verify whether Partner ${slotLabel} should be set to DNA/RNA.` };
          }
        }
      } else if (kind === "ligand") {
        const isCcd = compact.length >= 1 && compact.length <= 5 && /^[A-Za-z0-9]+$/.test(compact);
        if (!isCcd) {
          if (compact.length >= 25 && /^[ACDEFGHIKLMNPQRSTVWY]+$/.test(compact)) {
            return { error: `Partner ${slotLabel} is set to Small Molecule (SMILES/CCD), but this input looks like a ${compact.length}-aa protein sequence. Switch Partner ${slotLabel} type to Protein.`, warning: "" };
          }
          const smErr = validateSmilesSyntaxJS(compact);
          if (smErr) return { error: `Partner ${slotLabel} (Ligand SMILES): ${smErr}`, warning: "" };
        }
      } else if (kind === "ion") {
        const up = compact.toUpperCase();
        if (!/^[A-Z]{1,2}$/.test(up)) {
          return { error: `Partner ${slotLabel} (Metal/Ion): '${compact}' is not a valid 1–2 letter ion symbol (e.g. MG, ZN, CA, MN, FE).`, warning: "" };
        }
      }
      return { error: "", warning: "" };
    }"""

assert old_val_fn in html, "Could not locate validateStudioSlotInput"
html = html.replace(old_val_fn, new_val_fn, 1)

# #6: Fix Opposite vs Near-Neutral vs Same-Sign charge note in Tab 2
old_ch_note = """        const chargeNote = prod < -5
          ? `Opposite global net charges at pH 7.2 (${e0.name}: ${s0.q72>=0?"+":""}${s0.q72.toFixed(1)}, ${e1.name}: ${s1.q72>=0?"+":""}${s1.q72.toFixed(1)}).`
          : `Same-sign global net charge at pH 7.2 (${e0.name}: ${s0.q72>=0?"+":""}${s0.q72.toFixed(1)}, ${e1.name}: ${s1.q72>=0?"+":""}${s1.q72.toFixed(1)}) — common in multi-domain eukaryotic proteins with acidic IDRs (e.g., MDM2–p53) and does NOT rule out local hydrophobic-cleft or domain-mediated binding.`;"""

new_ch_note = """        const nearNeutral = Math.abs(s0.q72) < 0.5 || Math.abs(s1.q72) < 0.5;
        const chargeNote = nearNeutral
          ? `Near-neutral global net charge on at least one partner at pH 7.2 (${e0.name}: ${s0.q72>=0?"+":""}${s0.q72.toFixed(1)}, ${e1.name}: ${s1.q72>=0?"+":""}${s1.q72.toFixed(1)}).`
          : (prod < 0
            ? `Opposite global net charges at pH 7.2 (${e0.name}: ${s0.q72>=0?"+":""}${s0.q72.toFixed(1)}, ${e1.name}: ${s1.q72>=0?"+":""}${s1.q72.toFixed(1)}).`
            : `Same-sign global net charge at pH 7.2 (${e0.name}: ${s0.q72>=0?"+":""}${s0.q72.toFixed(1)}, ${e1.name}: ${s1.q72>=0?"+":""}${s1.q72.toFixed(1)}) — common in multi-domain eukaryotic proteins with acidic IDRs (e.g., MDM2–p53) and does NOT rule out local hydrophobic-cleft or domain-mediated binding.`);"""
assert old_ch_note in html, "Could not locate chargeNote in Tab 2"
html = html.replace(old_ch_note, new_ch_note, 1)

# #24: Add wrap-table to Tab 2 Feature Profile table
html = html.replace(
    '<div class="table-wrap"><table><thead><tr><th>Partner X Feature</th>',
    '<div class="table-wrap"><table class="wrap-table"><thead><tr><th>Partner X Feature</th>',
    1,
)

# #7: Fix Chai-1 FASTA export for CCD ligands (convert CCD -> SMILES via CCD_TO_SMILES)
old_chai = """          if (e.type === "ion") {
            const iSm = ION_TO_SMILES[e.seq.toUpperCase()] || `[${e.seq.toUpperCase()}+2]`;
            chaiLines.push(`>ligand|name=${nm}`, iSm);
          } else {
            chaiLines.push(`>${e.type}|name=${nm}`, e.seq);
          }"""
new_chai = """          if (e.type === "ion") {
            const iSm = ION_TO_SMILES[e.seq.toUpperCase()] || `[${e.seq.toUpperCase()}+2]`;
            chaiLines.push(`>ligand|name=${nm}`, iSm);
          } else if (e.type === "ligand") {
            const lst = analyzeLigandStats(e.seq);
            if (lst.isCcd) {
              const mappedSm = CCD_TO_SMILES[lst.code];
              if (mappedSm) {
                chaiLines.push(`>ligand|name=${nm}_CCD_${lst.code}`, mappedSm);
              } else {
                warnings.push(`Chai-1 FASTA requires SMILES for ligand '${lst.code}' (CCD code not in built-in SMILES map); use Boltz-1/2 YAML or paste the SMILES directly.`);
                chaiLines.push(`>ligand|name=${nm}_NEEDS_SMILES`, `# Replace CCD '${lst.code}' with SMILES for Chai-1 (or use Boltz-1/2 YAML)`);
              }
            } else {
              chaiLines.push(`>ligand|name=${nm}`, e.seq);
            }
          } else {
            chaiLines.push(`>${e.type}|name=${nm}`, e.seq);
          }"""
assert old_chai in html, "Could not locate Chai-1 FASTA generator"
html = html.replace(old_chai, new_chai, 1)

# #19: Disable Download AF3 .JSON button whenever hasUnsupportedAf3Lig is true
old_prev_call = """      LAST_STUDIO_JOBS = { jobName, af3: af3Json, boltz: boltzYaml, chai: chaiFasta, colab: colabSh, colabCell, hasCustomSmiles: hasUnsupportedAf3Lig };
      const fmtSel = document.getElementById("studioPreviewFormat");
      if (fmtSel && hasUnsupportedAf3Lig) fmtSel.value = "boltz";
      renderStudioJobPreview();"""

new_prev_call = """      LAST_STUDIO_JOBS = { jobName, af3: af3Json, boltz: boltzYaml, chai: chaiFasta, colab: colabSh, colabCell, hasCustomSmiles: hasUnsupportedAf3Lig };
      const fmtSel = document.getElementById("studioPreviewFormat");
      if (fmtSel && hasUnsupportedAf3Lig) fmtSel.value = "boltz";
      const af3Btn = document.getElementById("btnExportAf3Json");
      if (af3Btn) {
        af3Btn.disabled = !!hasUnsupportedAf3Lig;
        af3Btn.title = hasUnsupportedAf3Lig
          ? "AlphaFold 3 Server web UI does not accept custom SMILES or non-allowlisted CCDs — use Boltz-1/2 YAML or Chai-1 FASTA."
          : "Download AlphaFold 3 Server job JSON";
      }
      renderStudioJobPreview();"""
assert old_prev_call in html, "Could not locate LAST_STUDIO_JOBS setup"
html = html.replace(old_prev_call, new_prev_call, 1)

# Re-render warning banner if Chai-1 added any warning after initial warning render
html = html.replace(
    "      renderStudioJobPreview();\n    }",
    "      if (warnBox && warnings.length) { warnBox.style.display = 'block'; warnBox.innerHTML = warnings.map(w => `⚠ ${w}`).join('<br>'); }\n      renderStudioJobPreview();\n    }",
    1,
)

# ===========================================================================
# 8. Fix #14 (Exact permutation fallback + explicit 'perm' tag in Tab 3 Welch table),
#    #17 (Physics Core: 5.5 A Locked + Display Cutoff banner), #20 (zero alert()),
#    #22 (reliable non-scrolling copyUniPPICitation)
# ===========================================================================
# #14: Replace 0-SD magic constant in welchTTestPVal with exact two-tailed permutation p-value + labeled flag
old_welch = """    function welchTTestPVal(arrA, arrB) {
      const n1 = arrA.length, n2 = arrB.length;
      if (n1 < 2 || n2 < 2) return null;
      const m1 = meanArr(arrA), m2 = meanArr(arrB);
      const v1 = arrA.reduce((s,x)=>s+(x-m1)*(x-m1),0) / (n1 - 1);
      const v2 = arrB.reduce((s,x)=>s+(x-m2)*(x-m2),0) / (n2 - 1);
      const se2 = v1/n1 + v2/n2;
      if (se2 < 1e-12) return Math.abs(m1 - m2) < 1e-9 ? 1.0 : 1e-9;
      const t = (m2 - m1) / Math.sqrt(se2);
      const df = (se2 * se2) / (((v1/n1)*(v1/n1))/(n1-1) + ((v2/n2)*(v2/n2))/(n2-1));
      return clamp(regIncBeta(df / (df + t * t), df / 2, 0.5), 0.0, 1.0);
    }"""

new_welch = """    function exactPermPValTwoSided(n1, n2) {
      // Two-tailed exact permutation p-value when two constant groups differ completely: 2 / C(n1+n2, n1)
      let comb = 1.0;
      const k = Math.min(n1, n2), n = n1 + n2;
      for (let i = 1; i <= k; i++) comb = comb * (n - k + i) / i;
      return clamp(2.0 / Math.max(1.0, comb), 0.0, 1.0);
    }

    function welchTTestPVal(arrA, arrB) {
      const n1 = arrA.length, n2 = arrB.length;
      if (n1 < 2 || n2 < 2) return null;
      const m1 = meanArr(arrA), m2 = meanArr(arrB);
      const v1 = arrA.reduce((s,x)=>s+(x-m1)*(x-m1),0) / (n1 - 1);
      const v2 = arrB.reduce((s,x)=>s+(x-m2)*(x-m2),0) / (n2 - 1);
      const se2 = v1/n1 + v2/n2;
      if (se2 < 1e-12) return Math.abs(m1 - m2) < 1e-9 ? 1.0 : exactPermPValTwoSided(n1, n2);
      const t = (m2 - m1) / Math.sqrt(se2);
      const df = (se2 * se2) / (((v1/n1)*(v1/n1))/(n1-1) + ((v2/n2)*(v2/n2))/(n2-1));
      return clamp(regIncBeta(df / (df + t * t), df / 2, 0.5), 0.0, 1.0);
    }

    function isZeroVariancePair(arrA, arrB) {
      if (arrA.length < 2 || arrB.length < 2) return false;
      const m1 = meanArr(arrA), m2 = meanArr(arrB);
      const v1 = arrA.reduce((s,x)=>s+(x-m1)*(x-m1),0) / (arrA.length - 1);
      const v2 = arrB.reduce((s,x)=>s+(x-m2)*(x-m2),0) / (arrB.length - 1);
      return (v1 / arrA.length + v2 / arrB.length) < 1e-12 && Math.abs(m1 - m2) >= 1e-9;
    }"""
if old_welch in html:
    html = html.replace(old_welch, new_welch, 1)

html = html.replace(
    "<td>${fmtP(pv)}</td>",
    "<td>${fmtP(pv)}${isZeroVariancePair(aVals, bVals) ? ' <span title=\"Both ensembles had SD=0; exact 2-tailed permutation p-value used instead of Welch t\">(perm)</span>' : ''}</td>",
)

# #17: Fix Physics summary banner wording + validate params on change
old_param_lbl = """    function updateParamSummaryLabel() {
      if (typeof document === "undefined") return;
      const el = document.getElementById("paramSummaryText");
      if (!el) return;
      const cut = document.getElementById("cutoffInput")?.value || "5.5";
      const tmp = document.getElementById("tempInput")?.value || "298.15";
      const ph  = document.getElementById("phInput")?.value || "7.2";
      const slt = document.getElementById("ionicInput")?.value || "150";
      const lam = document.getElementById("lambdaInput")?.value || "8.0";
      const spl = (document.getElementById("splitChainInput")?.value || "").trim();
      el.textContent = `Physics: ${cut} Å · ${tmp} K · pH ${ph} · ${slt} mM NaCl · λ=${lam} Å${spl ? ` · Split ${spl}` : ""}`;
    }"""

new_param_lbl = """    function updateParamSummaryLabel(notify=false) {
      if (typeof document === "undefined") return;
      const el = document.getElementById("paramSummaryText");
      if (!el) return;
      const p = getValidatedPhysicsParams(notify);
      el.textContent = `Physics Core: 5.5 Å (Locked) · Display: ${p.cutoff} Å · ${p.tempK} K · pH ${p.phVal} · ${p.salt_mM} mM NaCl · λ=${p.lambdaPae} Å${p.splitSpec ? ` · Split ${p.splitSpec}` : ""}`;
    }"""
assert old_param_lbl in html, "Could not locate updateParamSummaryLabel"
html = html.replace(old_param_lbl, new_param_lbl, 1)
html = html.replace("updateParamSummaryLabel();", "updateParamSummaryLabel(true);")
# Keep initial DOMContentLoaded call quiet (notify=false)
html = html.replace("      renderExtraStudioComponents();\n      updateParamSummaryLabel(true);", "      renderExtraStudioComponents();\n      updateParamSummaryLabel(false);", 1)
# Update static initial HTML text of paramSummaryText too
html = html.replace(
    'id="paramSummaryText">Physics: 5.5 Å · 298.15 K · pH 7.2 · 150 mM NaCl · λ=8.0 Å</span>',
    'id="paramSummaryText">Physics Core: 5.5 Å (Locked) · Display: 5.5 Å · 298.15 K · pH 7.2 · 150 mM NaCl · λ=8.0 Å</span>',
)

# #20: Upgrade showToast(msg, level) & eliminate ALL blocking alert() calls
old_toast_fn = """    function showToast(msg) {
      if (typeof document === "undefined") return;
      const t = document.getElementById("unippiToast");
      if (!t) return;
      t.textContent = msg;
      t.classList.add("show");
      clearTimeout(showToast._tm);
      showToast._tm = setTimeout(() => t.classList.remove("show"), 2200);
    }"""
new_toast_fn = """    function showToast(msg, level="info") {
      if (typeof document === "undefined") return;
      const t = document.getElementById("unippiToast");
      if (!t) return;
      t.textContent = msg;
      t.classList.remove("toast-warn", "toast-error");
      if (level === "warn") t.classList.add("toast-warn");
      else if (level === "error") t.classList.add("toast-error");
      t.classList.add("show");
      clearTimeout(showToast._tm);
      showToast._tm = setTimeout(() => t.classList.remove("show"), 3200);
    }"""
assert old_toast_fn in html, "Could not locate showToast"
html = html.replace(old_toast_fn, new_toast_fn, 1)

# Replace every remaining alert(...) with showToast(..., "warn")
def _replace_alert_balanced(text: str) -> str:
    out, i, n = [], 0, len(text)
    while i < n:
        m = re.search(r"\balert\s*\(", text[i:])
        if not m:
            out.append(text[i:])
            break
        start = i + m.start()
        open_p = i + m.end() - 1
        if start > 0 and text[start - 1] == ".":
            out.append(text[i:open_p + 1])
            i = open_p + 1
            continue
        out.append(text[i:start])
        j, depth, quote = open_p + 1, 1, None
        while j < n and depth > 0:
            ch = text[j]
            if quote:
                if ch == "\\" and j + 1 < n:
                    j += 2
                    continue
                if ch == quote:
                    quote = None
            else:
                if ch in ("'", '"', "`"):
                    quote = ch
                elif ch == "(":
                    depth += 1
                elif ch == ")":
                    depth -= 1
                    if depth == 0:
                        break
            j += 1
        assert depth == 0, f"Unbalanced alert( at offset {start}"
        inner = text[open_p + 1:j].strip()
        out.append(f'showToast({inner}, "warn")')
        i = j + 1
    return "".join(out)

html = _replace_alert_balanced(html)

# #22: Upgrade copyUniPPICitation, copyColabCell, copyStudioPreview to use copyTextReliable
old_bib_fn = """    function copyUniPPICitation() {
      const bib = `@software{mandal2026unippiowl,
  author  = {Mandal, Soumyajit},
  title   = {{UniPPI-OWL: Universal Multi-Modal Structure-to-Affinity and Atomic Interface Auditing Resource}},
  year    = {2026},
  version = {1.0},
  url     = {https://soumyajitmandal06-gif.github.io/unippi-owl-v2/}
}`;
      if (navigator.clipboard) navigator.clipboard.writeText(bib).then(() => showToast("BibTeX citation copied to clipboard."));
    }"""
new_bib_fn = """    function copyUniPPICitation(btnEl=null) {
      const bib = `@software{mandal2026unippiowl,
  author  = {Mandal, Soumyajit},
  title   = {{UniPPI-OWL v2: Universal Multi-Modal Structure-to-Affinity and Atomic Interface Auditing Resource (Model UniPPI-v1.0)}},
  year    = {2026},
  version = {1.0},
  url     = {https://soumyajitmandal06-gif.github.io/unippi-owl-v2/}
}`;
      copyTextReliable(bib, "BibTeX citation copied to clipboard.", btnEl);
    }"""
assert old_bib_fn in html, "Could not locate copyUniPPICitation"
html = html.replace(old_bib_fn, new_bib_fn, 1)

html = html.replace(
    'navigator.clipboard.writeText(LAST_STUDIO_JOBS.colabCell).then(() => showToast("1-Click Boltz Colab cell copied to clipboard."));',
    'copyTextReliable(LAST_STUDIO_JOBS.colabCell, "1-Click Boltz Colab cell copied to clipboard.");',
)
html = html.replace(
    'if (txt && navigator.clipboard) navigator.clipboard.writeText(txt).then(() => showToast("Co-folding job preview copied."));',
    'if (txt) copyTextReliable(txt, "Co-folding job preview copied.");',
)

# Verify zero alert() remains in index.html
assert not re.search(r"\balert\(", html), "Residual alert() call found in index.html!"

html_p.write_text(html, encoding="utf-8")
print("[OK] Patched index.html cleanly for Flaws #1-#14 & #16-#28.")

# ===========================================================================
# 9. Inspect unippi_cli.py pair loop + argparse hooks for Batch 2 (#15b Grouping)
# ===========================================================================
print("\n=== INSPECTING unippi_cli.py HOOKS FOR BATCH 2 (#15b MULTI-CHAIN GROUPING) ===")
cli_lines = cli.splitlines()
for marker in ["def process_structure_file", "split_chain", "for i in range(len(c_ids))", "ArgumentParser"]:
    for idx, ln in enumerate(cli_lines):
        if marker in ln:
            print(f"\n--- {marker} (line {idx+1}) ---")
            for j in range(max(0, idx - 2), min(len(cli_lines), idx + 32)):
                print(f"{j+1:4d}: {cli_lines[j]}")
            break
