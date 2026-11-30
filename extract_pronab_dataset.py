#!/usr/bin/env python3
"""
Step 1: Parses the locally cached 3.07 MB pronab_index.html using html.parser
        to expose exact field names/options of Form 1 (results.php) & Form 3 (download).
Step 2: Automatically submits a clean Protein-RNA query to results.php using the
        discovered field names, saves the response, and previews any table or CSV link.
"""
import re
import urllib.parse
import urllib.request
from html.parser import HTMLParser
from pathlib import Path

WORK = Path(__file__).resolve().parent
CAND = WORK / "raw_candidates"
HTML_CACHE = CAND / "pronab_index.html"
RESULTS_URL = "https://web.iitm.ac.in/bioinfo2/pronab/results.php"
BASE_URL = "https://web.iitm.ac.in/bioinfo2/pronab/"


class FormExtractor(HTMLParser):
    def __init__(self):
        super().__init__()
        self.forms = []
        self.cur_form = None
        self.cur_select = None
        self.cur_opt_val = None
        self.cur_opt_text = []
        self.in_option = False

    def handle_starttag(self, tag, attrs):
        t = tag.lower()
        ad = {k.lower(): (v or "") for k, v in attrs}
        if t == "form":
            self.cur_form = {
                "id": ad.get("id", ""),
                "title": ad.get("title", ""),
                "action": ad.get("action", ""),
                "method": ad.get("method", "GET").upper(),
                "inputs": [],
                "selects": [],
                "buttons": [],
            }
            self.forms.append(self.cur_form)
        elif self.cur_form is not None:
            if t == "input":
                self.cur_form["inputs"].append({
                    "type": ad.get("type", "text").lower(),
                    "name": ad.get("name", ""),
                    "id": ad.get("id", ""),
                    "value": ad.get("value", ""),
                    "checked": "checked" in ad,
                    "placeholder": ad.get("placeholder", ""),
                })
            elif t == "select":
                self.cur_select = {"name": ad.get("name", ""), "id": ad.get("id", ""), "options": []}
                self.cur_form["selects"].append(self.cur_select)
            elif t == "option" and self.cur_select is not None:
                self.in_option = True
                self.cur_opt_val = ad.get("value", "")
                self.cur_opt_text = []
            elif t == "button":
                self.cur_form["buttons"].append({
                    "type": ad.get("type", ""),
                    "name": ad.get("name", ""),
                    "value": ad.get("value", ""),
                    "onclick": ad.get("onclick", "")[:120],
                })

    def handle_data(self, data):
        if self.in_option:
            self.cur_opt_text.append(data)

    def handle_endtag(self, tag):
        t = tag.lower()
        if t == "option" and self.in_option and self.cur_select is not None:
            txt = " ".join("".join(self.cur_opt_text).split())
            self.cur_select["options"].append((self.cur_opt_val, txt))
            self.in_option = False
        elif t == "select":
            self.cur_select = None
        elif t == "form":
            self.cur_form = None


def main():
    assert HTML_CACHE.exists(), f"Missing cached HTML: {HTML_CACHE}"
    html = HTML_CACHE.read_text(encoding="utf-8", errors="replace")

    # Quick check of why the HTML is 3.07 MB
    dl_tags = re.findall(r"<datalist[^>]*id=[\"']([^\"']+)[\"']", html, flags=re.I)
    print(f"=== 1. CACHED HTML STRUCTURE ({len(html):,} chars) ===")
    print(f"  <datalist> blocks found ({len(dl_tags)}): {dl_tags[:10]}")

    parser = FormExtractor()
    parser.feed(html)

    print(f"\n=== 2. PARSED FORMS ({len(parser.forms)}) ===")
    for idx, fm in enumerate(parser.forms, 1):
        print(f"\n  [Form {idx}] id='{fm['id']}' title='{fm['title']}' method={fm['method']} action='{fm['action']}'")
        print(f"    Inputs ({len(fm['inputs'])}):")
        for inp in fm["inputs"]:
            if not inp["name"] and not inp["id"]:
                continue
            chk = " [CHECKED]" if inp["checked"] else ""
            print(f"      <{inp['type']:<8}> name='{inp['name']}' id='{inp['id']}' val='{inp['value']}' ph='{inp['placeholder']}'{chk}")
        print(f"    Selects ({len(fm['selects'])}):")
        for sel in fm["selects"]:
            opts = sel["options"]
            preview = opts[:8] if len(opts) <= 12 else opts[:5]
            print(f"      <select> name='{sel['name']}' id='{sel['id']}' ({len(opts)} opts): {preview}")
        if fm["buttons"]:
            print(f"    Buttons: {fm['buttons'][:6]}")

    # Locate Form 1 (results.php)
    f1 = next((f for f in parser.forms if "results.php" in f["action"].lower()), None)
    if not f1:
        print("\n[STOP] Could not find results.php form.")
        return

    # Build a clean Protein-RNA Wild-Type POST payload from discovered fields
    payload_pairs = []
    # Include all selects: pick Protein-RNA / Wild-type where available, else first/default option
    for sel in f1["selects"]:
        nm = sel["name"]
        if not nm:
            continue
        opts = sel["options"]
        chosen = opts[0][0] if opts else ""
        # Check if this select filters Nucleic Acid / Complex Type
        for ov, ot in opts:
            low = f"{ov} {ot}".lower()
            if "rna" in low and "dna" not in low:
                chosen = ov
                break
        # Check if this select filters Wild-type vs Mutant
        for ov, ot in opts:
            low = f"{ov} {ot}".lower()
            if "wild" in low:
                chosen = ov
                break
        payload_pairs.append((nm, chosen))

    # Include checkboxes/radios/hidden/submit smartly
    seen_radios = set()
    for inp in f1["inputs"]:
        nm, tp, val = inp["name"], inp["type"], inp["value"]
        if not nm:
            continue
        low = f"{nm} {val}".lower()
        if tp == "hidden":
            payload_pairs.append((nm, val))
        elif tp == "radio":
            if nm in seen_radios:
                continue
            # Prefer RNA or Wild-type or checked default
            if ("rna" in low and "dna" not in low) or ("wild" in low) or inp["checked"]:
                payload_pairs.append((nm, val))
                seen_radios.add(nm)
        elif tp == "checkbox":
            # Keep checked defaults OR display columns (avoid mutant-only checkboxes)
            if "mut" in low and "wild" not in low and not inp["checked"]:
                continue
            if inp["checked"] or any(k in low for k in ("rna", "wild", "pdb", "kd", "dg", "aff", "temp", "ph", "chain", "prot", "nuc", "disp", "col", "all")):
                payload_pairs.append((nm, val or "on"))
        elif tp == "submit":
            payload_pairs.append((nm, val or "Submit"))
        elif tp in ("text", "number"):
            payload_pairs.append((nm, ""))

    print("\n=== 3. TESTING AUTOMATED POST TO results.php (Protein-RNA) ===")
    print("  Payload:", payload_pairs[:25])
    data_enc = urllib.parse.urlencode(payload_pairs).encode("utf-8")
    req = urllib.request.Request(
        RESULTS_URL,
        data=data_enc,
        headers={
            "User-Agent": "UniPPI-OWL-Benchmark/1.0",
            "Content-Type": "application/x-www-form-urlencoded",
            "Referer": BASE_URL,
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            body = resp.read().decode("utf-8", errors="replace")
        out_html = CAND / "pronab_results_rna.html"
        out_html.write_text(body, encoding="utf-8")
        print(f"  [OK] Response saved -> {out_html.name} ({len(body):,} bytes)")

        # Check for CSV/TSV/download links in results page
        dl_links = sorted({
            urllib.parse.urljoin(BASE_URL, u)
            for u in re.findall(r'["\']([^"\']+\.(?:csv|tsv|txt|xls|xlsx|zip)[^"\']*)["\']', body, flags=re.I)
        })
        if dl_links:
            print(f"  [LINKS] Downloadable files on results page: {dl_links[:10]}")

        # Inspect HTML table rows returned
        trs = re.findall(r"<tr[^>]*>(.*?)</tr>", body, flags=re.I | re.S)
        print(f"  [TABLE] <tr> rows returned: {len(trs):,}")
        shown = 0
        for tr in trs:
            cells = [re.sub(r"\s+", " ", re.sub(r"<[^>]+>", "", c)).strip() for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", tr, flags=re.I | re.S)]
            if len(cells) >= 4:
                print(f"    Row {shown+1}: {cells[:10]}")
                shown += 1
                if shown >= 6:
                    break
        if shown == 0:
            # Show clean text excerpt if no table rows matched
            txt_clean = re.sub(r"\s+", " ", re.sub(r"<[^>]+>", " ", body)).strip()
            print(f"  [EXCERPT] {txt_clean[:600]}")
    except Exception as e:
        print(f"  [FAIL] POST to results.php failed: {e}")


if __name__ == "__main__":
    main()
