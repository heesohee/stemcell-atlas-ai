"""내려받은 원본 → 공통 형식 bulk 발현행렬.

실행: python3 src/preprocessing/build_expr.py [LIV-01 STO-01 ...]   (생략하면 만들 수 있는 것 전부)
입력: data/raw/<id>/            (fetch.sh 가 받아 둔 원본. **신뢰하지 않는 외부 파일**)
출력: data/processed/expr/<key>_expr.csv     gene x sample
      data/processed/expr/<key>_samples.csv  열 이름 ↔ data/metadata/conditions.csv 의 sample_id 연결표
      data/processed/expr/_units.csv         key · unit · species · gene_id — **분석 전에 꼭 본다**

`key`는 보통 카탈로그 id지만, 한 데이터셋에 종이 섞여 있으면 나눈다 (STO-01 → STO-01_mouse · STO-01_human).
한 행렬 안에 종을 섞으면 유전자 id가 달라 합칠 수 없다.

**단위가 데이터셋마다 다르다.** 올린 사람이 준 값을 그대로 둔다 (raw count · FPKM · TPM).
count 가 아니면 DESeq2 · edgeR 을 쓸 수 없다 — log2(x+1) 뒤 limma · 비모수 검정으로 간다.
주의: 원본 아카이브는 각자 새 디렉토리(data/raw/<id>/_extracted)에 풀고, 그 안의 코드는 실행하지 않는다.
"""
import csv
import gzip
import pathlib
import sys
import tarfile

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents if (p / "pyproject.toml").exists()) / "src"))
from paths import CONDITIONS, EXPR, RAW  # noqa: E402

UNITS = EXPR / "_units.csv"


def _units_record(key, unit, species, gene_id, n_genes, n_samples):
    EXPR.mkdir(parents=True, exist_ok=True)
    rows = {r["key"]: r for r in csv.DictReader(open(UNITS))} if UNITS.exists() else {}
    rows[key] = {"key": key, "unit": unit, "species": species, "gene_id": gene_id,
                 "n_genes": n_genes, "n_samples": n_samples}
    with open(UNITS, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=["key", "unit", "species", "gene_id", "n_genes", "n_samples"])
        w.writeheader()
        w.writerows(rows[k] for k in sorted(rows))


def _write(key, genes, samples, cols, mapping, ds_id, unit, species, gene_id):
    EXPR.mkdir(parents=True, exist_ok=True)
    with open(EXPR / f"{key}_expr.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["gene", *samples])
        for i, g in enumerate(genes):
            w.writerow([g, *(c[i] for c in cols)])
    with open(EXPR / f"{key}_samples.csv", "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["column", "sample_id"])
        w.writerows(mapping.items())
    _units_record(key, unit, species, gene_id, len(genes), len(samples))
    want = {r["sample_id"] for r in csv.DictReader(open(CONDITIONS))
            if r["dataset_id"] == ds_id and r["species"] == species}
    missing = want - set(mapping.values())
    note = f"  주의 {key}: conditions.csv 에만 있는 샘플 {sorted(missing)}" if missing else ""
    print(f"{key}: {len(genes)} genes x {len(samples)} samples [{unit}, {species}] "
          f"-> {key}_expr.csv{note}")


def _read_two_col(fp):
    """gene,value 두 열짜리 gz. 헤더가 있으면 버린다. (gene 리스트, 값 리스트)"""
    with gzip.open(fp, "rt") as f:
        rows = [r for r in csv.reader(f) if r and len(r) >= 2]
    if not rows[0][1].replace(".", "").replace("-", "").isdigit():
        rows = rows[1:]            # ",FPKM.A-1" 같은 헤더
    return [r[0].strip('"') for r in rows], [r[1] for r in rows]


def build_liv01():
    """GSE186249: 샘플이 열인 raw count 행렬 하나. 열 이름 = conditions.csv 의 sample_title."""
    ds = "LIV-01"
    with gzip.open(RAW / ds / "GSE186249_raw.csv.gz", "rt") as f:
        rows = [r for r in csv.reader(f) if r]
    header, body = [h.strip('"') for h in rows[0][1:]], rows[1:]
    genes = [r[0].strip('"') for r in body]
    cols = [[r[i + 1] for r in body] for i in range(len(header))]
    title2id = {r["sample_title"]: r["sample_id"] for r in csv.DictReader(open(CONDITIONS))
                if r["dataset_id"] == ds}
    _write(ds, genes, header, cols, {c: title2id.get(c, "") for c in header},
           ds, "raw count", "human", "ensembl")


def build_sto01():
    """GSE226195: tar 안에 샘플당 파일 하나, 값은 FPKM. 생쥐(*.exp.csv.gz) · 사람(*.csv.gz)을 나눈다."""
    ds = "STO-01"
    out = RAW / ds / "_extracted"
    if not out.exists():
        out.mkdir(parents=True)
        with tarfile.open(RAW / ds / "GSE226195_RAW.tar") as t:
            members = [m for m in t.getmembers()
                       if m.isfile() and "/" not in m.name and not m.name.startswith((".", "/"))]
            t.extractall(out, members=members, filter="data")
    groups = {"mouse": sorted(out.glob("GSM*.exp.csv.gz")),
              "human": sorted(p for p in out.glob("GSM*.csv.gz") if ".exp." not in p.name)}
    for species, files in groups.items():
        genes, cols, names, mapping = None, [], [], {}
        for fp in files:
            g, vals = _read_two_col(fp)
            if genes is None:
                genes = g
            elif g != genes:
                raise SystemExit(f"{fp.name}: 유전자 순서가 다르다 — 합치기 전에 맞춰야 한다")
            cols.append(vals)
            gsm, label = fp.name.split("_", 1)
            name = label.replace(".exp.csv.gz", "").replace(".csv.gz", "")
            names.append(name)
            mapping[name] = gsm
        _write(f"{ds}_{species}", genes, names, cols, mapping, ds, "FPKM", species, "ensembl")


BUILDERS = {"LIV-01": build_liv01, "STO-01": build_sto01}


def main():
    ids = sys.argv[1:] or [d for d in BUILDERS if (RAW / d).exists()]
    for ds in ids:
        if ds not in BUILDERS:
            print(f"{ds}: 만드는 함수가 없다 (build_expr.py 에 추가)", file=sys.stderr)
        elif not (RAW / ds).exists():
            print(f"{ds}: 원본 없음 — fetch.sh {ds}", file=sys.stderr)
        else:
            BUILDERS[ds]()


if __name__ == "__main__":
    main()
