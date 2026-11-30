#!/usr/bin/env python3
"""
Live discovery for Protein-RNA binding affinity benchmark datasets (Track 2).
1. Inspects live HTML links on IITM PRBABv2 & ProNAB portals (no guessed URLs).
2. Queries GitHub REST API for real repository trees containing PRBABv2 / PredPRBA / PRA-Pred CSVs.
3. Downloads verified candidate CSV/TSV files and prints exact headers + first 5 rows.
"""
import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

WORK = Path(__file__).resolve().parent
CAND_DIR = WORK / "raw_candidates"
CAND_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "UniPPI-OWL-Benchmark/1.0", "Accept": "application/vnd.github+json"}


def http_get(url: str, timeout: int = 20):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace"), resp.geturl()


print("=== 1. PROBING LIVE IITM PORTALS (PRBABv2 & ProNAB) ===")
for portal in [
    "https://web.iitm.ac.in/bioinfo2/prbabv2/",
    "https://web.iitm.ac.in/bioinfo2/pronab/",
]:
    try:
        html, final_url = http_get(portal, timeout=15)
        hrefs = sorted(set(re.findall(r'href=["\']([^"\']+)["\']', html, flags=re.I)))
        interesting = [
            urllib.parse.urljoin(final_url, h)
            for h in hrefs
            if any(k in h.lower() for k in ("download", "data", ".csv", ".tsv", ".txt", ".xls", ".zip", "browse", "table"))
        ]
        print(f"  [OK] {portal} ({len(html):,} bytes) -> {len(interesting)} candidate link(s):")
        for link in interesting[:12]:
            print(f"       {link}")
    except Exception as e:
        print(f"  [FAIL] {portal}: {e}")

print("\n=== 2. QUERYING GITHUB API FOR OPEN PROTEIN-RNA AFFINITY REPOS ===")
queries = [
    "PRBABv2",
    "PRA-Pred",
    "PredPRBA",
    "protein RNA binding affinity dataset",
]
seen_repos = {}
for q in queries:
    api_url = f"https://api.github.com/search/repositories?q={urllib.parse.quote(q)}&sort=stars&per_page=5"
    try:
        raw, _ = http_get(api_url, timeout=20)
        data = json.loads(raw)
        for item in data.get("items", []):
            fn = item["full_name"]
            if fn not in seen_repos:
                seen_repos[fn] = {
                    "branch": item.get("default_branch", "main"),
                    "stars": item.get("stargazers_count", 0),
                    "desc": (item.get("description") or "")[:90],
                }
    except Exception as e:
        print(f"  [WARN] GitHub search '{q}' failed: {e}")

print(f"  Found {len(seen_repos)} unique repositories. Inspecting file trees for CSV/TSV/TXT datasets...")
downloaded = []
for repo, info in list(seen_repos.items())[:10]:
    branch = info["branch"]
    tree_url = f"https://api.github.com/repos/{repo}/git/trees/{branch}?recursive=1"
    try:
        raw, _ = http_get(tree_url, timeout=20)
        tree = json.loads(raw).get("tree", [])
        data_files = [
            t["path"]
            for t in tree
            if t.get("type") == "blob"
            and re.search(r"\.(csv|tsv|txt|xlsx)$", t["path"], flags=re.I)
            and any(
                kw in t["path"].lower()
                for kw in ("prbab", "data", "aff", "dg", "rna", "bench", "train", "test", "pronab", "complex", "s1", "table")
            )
            and "requirements" not in t["path"].lower()
            and "license" not in t["path"].lower()
        ]
        if data_files:
            print(f"  [REPO] {repo} (★{info['stars']}) — {info['desc']}")
            for fp in data_files[:8]:
                raw_url = f"https://raw.githubusercontent.com/{repo}/{branch}/{urllib.parse.quote(fp)}"
                print(f"         -> {fp}")
                if fp.lower().endswith((".csv", ".tsv", ".txt")) and len(downloaded) < 6:
                    try:
                        txt, _ = http_get(raw_url, timeout=20)
                        # Check if file looks like a PDB-keyed affinity table (>= 20 PDB-like 4-char codes)
                        pdb_hits = len(set(re.findall(r"\b[1-9][A-Za-z0-9]{3}\b", txt)))
                        if pdb_hits >= 20 and len(txt.splitlines()) >= 25:
                            safe_name = f"{repo.replace('/', '__')}__{Path(fp).name}"
                            out_p = CAND_DIR / safe_name
                            out_p.write_text(txt, encoding="utf-8")
                            downloaded.append((out_p, raw_url, len(txt.splitlines()), pdb_hits))
                    except Exception:
                        pass
    except Exception as e:
        print(f"  [WARN] Tree fetch failed for {repo}: {e}")

print(f"\n=== 3. VERIFIED DOWNLOADED CANDIDATES ({len(downloaded)} found) ===")
for out_p, url, n_lines, pdb_hits in downloaded:
    print(f"\n  FILE : {out_p}")
    print(f"  URL  : {url}")
    print(f"  SIZE : {n_lines} lines | ~{pdb_hits} unique 4-char PDB-like tokens")
    lines = out_p.read_text(encoding="utf-8", errors="replace").splitlines()
    for idx, ln in enumerate(lines[:6]):
        print(f"    L{idx+1}: {ln[:160]}")

if not downloaded:
    print("  No auto-verified CSV downloaded. Check the IITM portal links printed in Section 1 above,")
    print("  or download PRBABv2 / ProNAB manually in your browser and place it in benchmarks/track2_rna/.")
