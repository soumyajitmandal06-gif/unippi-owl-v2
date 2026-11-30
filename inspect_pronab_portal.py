#!/usr/bin/env python3
"""
Dissects the 3.07 MB https://web.iitm.ac.in/bioinfo2/pronab/ response:
  1. Saves pronab_index.html once to raw_candidates/ (avoids repeat server hits).
  2. Reports where the 3.07 MB sits (embedded HTML tables, inline JS arrays, or assets).
  3. Extracts the exact #download section, all <form> endpoints, and all dataset file URLs.
  4. Automatically downloads and previews any direct CSV/TSV/TXT/ZIP dataset links found.
"""
import re
import urllib.parse
import urllib.request
from pathlib import Path

WORK = Path(__file__).resolve().parent
CAND = WORK / "raw_candidates"
CAND.mkdir(parents=True, exist_ok=True)
BASE_URL = "https://web.iitm.ac.in/bioinfo2/pronab/"
HTML_CACHE = CAND / "pronab_index.html"
HEADERS = {"User-Agent": "UniPPI-OWL-Benchmark/1.0"}


def fetch_bytes(url: str, timeout: int = 30) -> bytes:
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read()


if not HTML_CACHE.exists() or HTML_CACHE.stat().st_size < 100000:
    print(f"[DL] Caching {BASE_URL} -> {HTML_CACHE.name} ...")
    raw_bytes = fetch_bytes(BASE_URL, timeout=45)
    HTML_CACHE.write_bytes(raw_bytes)
else:
    print(f"[CACHE] Reusing {HTML_CACHE.name} ({HTML_CACHE.stat().st_size:,} bytes)")

html = HTML_CACHE.read_text(encoding="utf-8", errors="replace")
print(f"\n=== 1. ANATOMY OF pronab_index.html ({len(html):,} chars) ===")
n_tr = len(re.findall(r"<tr\b", html, flags=re.I))
scripts = re.findall(r"<script[^>]*>(.*?)</script>", html, flags=re.I | re.S)
script_total = sum(len(s) for s in scripts)
n_data_uri = len(re.findall(r"data:image/", html, flags=re.I))
pdb_tokens = len(set(re.findall(r"\b[1-9][A-Za-z0-9]{3}\b", html)))
print(f"  <tr> count        : {n_tr:,}")
print(f"  <script> blocks   : {len(scripts)} (total inline JS chars: {script_total:,})")
print(f"  data:image URIs   : {n_data_uri}")
print(f"  Unique 4-char PDB-like tokens in HTML: {pdb_tokens:,}")

# Inspect #download section HTML
print("\n=== 2. HTML AROUND id='download' ===")
m_dl = re.search(r'id=["\']download["\']', html, flags=re.I)
if m_dl:
    lo = max(0, m_dl.start() - 200)
    hi = min(len(html), m_dl.end() + 2800)
    snippet = re.sub(r"\s+", " ", html[lo:hi])
    print(" ", snippet[:2500])
else:
    print("  No id='download' anchor found.")

# Find ALL file-like links (href, src, action, JS string literals)
print("\n=== 3. ALL DATASET / PHP / FORM LINKS DISCOVERED ===")
pat_files = re.findall(
    r'["\']([^"\']+\.(?:csv|tsv|txt|xls|xlsx|zip|gz|json|php)(?:\?[^"\']*)?)["\']',
    html,
    flags=re.I,
)
unique_links = sorted({urllib.parse.urljoin(BASE_URL, u) for u in pat_files if not u.startswith("data:")})
for u in unique_links[:40]:
    print(" ", u)

# Inspect <form> tags
forms = re.findall(r"<form[^>]*>.*?</form>", html, flags=re.I | re.S)
if forms:
    print(f"\n=== 4. FORMS FOUND ({len(forms)}) ===")
    for idx, fm in enumerate(forms[:5], 1):
        clean_fm = re.sub(r"\s+", " ", fm)
        print(f"  Form {idx}: {clean_fm[:450]}")

# Auto-download any direct CSV / TSV / TXT dataset files
print("\n=== 5. AUTO-TESTING DIRECT DOWNLOADABLE FILES ===")
dl_candidates = [
    u for u in unique_links
    if re.search(r"\.(csv|tsv|txt|xlsx|zip)$", urllib.parse.urlparse(u).path, flags=re.I)
    and "robots.txt" not in u.lower()
]
for u in dl_candidates[:8]:
    fname = Path(urllib.parse.urlparse(u).path).name
    out_p = CAND / f"pronab__{fname}"
    try:
        data = fetch_bytes(u, timeout=30)
        out_p.write_bytes(data)
        print(f"  [OK] {u} -> {out_p.name} ({len(data):,} bytes)")
        if fname.lower().endswith((".csv", ".tsv", ".txt")):
            lines = data.decode("utf-8", errors="replace").splitlines()
            print(f"       Lines: {len(lines):,}")
            for i, ln in enumerate(lines[:5], 1):
                print(f"       L{i}: {ln[:160]}")
    except Exception as e:
        print(f"  [FAIL] {u}: {e}")

# If embedded table has > 50 rows, preview first 5 rows
if n_tr > 50:
    print("\n=== 6. EMBEDDED HTML TABLE PREVIEW (First 5 rows) ===")
    trs = re.findall(r"<tr[^>]*>(.*?)</tr>", html, flags=re.I | re.S)[:5]
    for i, tr in enumerate(trs, 1):
        cells = [re.sub(r"<[^>]+>", "", c).strip() for c in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", tr, flags=re.I | re.S)]
        print(f"  Row {i}: {cells[:10]}")
