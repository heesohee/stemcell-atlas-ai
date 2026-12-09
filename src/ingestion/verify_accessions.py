"""카탈로그 accession 재검증.

실행: python3 src/ingestion/verify_accessions.py [--only LUN,LIV]
입력: data/metadata/datasets.csv (accession 열에서 GSE · E-MTAB · Zenodo 번호를 뽑는다)
출력: results/catalog/verify_report.csv — id · accession · found · title(저장소 기준) · n_samples
GEO는 NCBI E-utilities, ArrayExpress는 BioStudies API, Zenodo는 Zenodo API. 요청 사이 1초씩 쉰다(429 방지).
"""
import argparse
import csv
import json
import pathlib
import re
import sys
import time
import urllib.parse
import urllib.request

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                            if (p / "pyproject.toml").exists()) / "src"))
from paths import CATALOG, OUTPUT  # noqa: E402

EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
PAT = re.compile(r"GSE\d+|E-MTAB-\d+|(?<=Zenodo )\d{6,}")


def get(url):
    for k in range(6):
        try:
            with urllib.request.urlopen(url, timeout=30) as r:
                return json.load(r)
        except Exception:
            time.sleep(2 + 2 * k)
    return None


def check(acc):
    time.sleep(1)
    if acc.startswith("GSE"):
        q = urllib.parse.quote(f"{acc}[ACCN] AND gse[ETYP]")
        r = get(f"{EUTILS}esearch.fcgi?db=gds&retmode=json&term={q}")
        ids = (r or {}).get("esearchresult", {}).get("idlist", [])
        if not ids:
            return False, "", ""
        time.sleep(1)
        d = get(f"{EUTILS}esummary.fcgi?db=gds&retmode=json&id={ids[0]}")["result"][ids[0]]
        return True, d["title"], d["n_samples"]
    if acc.startswith("E-MTAB"):
        d = get(f"https://www.ebi.ac.uk/biostudies/api/v1/studies/{acc}")
        if not d:
            return False, "", ""
        attrs = d.get("section", {}).get("attributes", []) + d.get("attributes", [])
        return True, next((a["value"] for a in attrs if a["name"] == "Title"), ""), ""
    d = get(f"https://zenodo.org/api/records/{acc}")
    return (bool(d), d["metadata"]["title"], len(d["files"])) if d else (False, "", "")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", help="id 접두어 (예: LUN,LIV)")
    a = ap.parse_args()
    rows = list(csv.DictReader(open(CATALOG)))
    if a.only:
        rows = [r for r in rows if r["id"].split("-")[0] in a.only.split(",")]
    out = OUTPUT / "catalog"
    out.mkdir(parents=True, exist_ok=True)
    with open(out / "verify_report.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["id", "accession", "found", "title", "n_samples"])
        for r in rows:
            for acc in PAT.findall(r["accession"]):
                found, title, n = check(acc)
                w.writerow([r["id"], acc, found, title, n])
                print(f"{r['id']:8} {acc:14} {'OK ' if found else 'MISSING'} {title[:80]}", flush=True)


if __name__ == "__main__":
    main()
