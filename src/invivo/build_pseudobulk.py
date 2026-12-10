"""배양 표본 → pseudobulk 한 벡터. 세포별 유형 배정을 하지 않는다.

사전 등록: docs/analysis/invivo_distance_prereg.md
출력: results/invivo/culture_pseudobulk.csv  (유전자 × 표본, CPM)
      results/invivo/culture_meta.csv        (표본별 데이터셋·장기·총카운트)
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                            if (p / "pyproject.toml").exists()) / "src"))
from paths import EXPR, OUTPUT, RAW  # noqa: E402
from singlecell.build_reference import READERS, SOURCES, load_grouped  # noqa: E402

# 사람 조건이 있는 데이터셋만. STO-02 는 큐레이션 조건이 0 이라 뺀다.
BULK = {"LIV-01": ("liver", EXPR / "LIV-01_expr.csv"),
        "STO-01": ("stomach", EXPR / "STO-01_human_expr.csv")}
SC = ["HRT-06", "LUN-17", "LUN-06"]


# LIV-01 · STO-01 은 Ensembl ID, HRT-06 · LUN-17 은 심볼이다. Census 의 var 를
# 단일 출처로 삼아 심볼로 통일한다 (통일하지 않으면 참조와 유전자가 하나도 안 겹친다).
_MAP = None


def to_symbol(idx):
    global _MAP
    if _MAP is None:
        m = pd.read_csv(pathlib.Path(__file__).resolve().parents[2]
                        / "data/metadata/ensembl_symbol_map.csv")
        _MAP = dict(zip(m.feature_id, m.feature_name))
    out = []
    for g in idx:
        g = str(g).split(".")[0]          # ENSG00000123.4 → ENSG00000123
        out.append(str(_MAP.get(g, g)).upper())
    return out


def from_bulk(fp):
    d = pd.read_csv(fp, index_col=0)
    d.index = to_symbol(d.index)
    return d.groupby(level=0).sum()


def from_sc(ds):
    """샘플별로 세포를 합쳐 pseudobulk 를 만든다 (유형 배정 없음)."""
    spec = SOURCES[ds]
    out = {}
    if spec["fmt"] == "mtx_grouped":
        for name, (genes, mat) in load_grouped(ds, spec).items():
            out[name] = pd.Series(np.asarray(mat).sum(axis=1), index=to_symbol(genes))
    else:
        import re
        read = READERS[spec["fmt"]]
        for fp in sorted((RAW / ds).glob(spec["glob"])):
            m = re.match(spec["name"], fp.name)
            if not m:
                continue
            # 청크는 **유전자** 단위로 나뉜다 (세포가 아니라). 더하지 말고 이어 붙인다.
            sums, names = [], []
            for genes, vals in read(fp):
                sums.append(np.asarray(vals).sum(axis=1))
                names.append(np.array(to_symbol(genes)))
            out[m.group(1)] = pd.Series(np.concatenate(sums), index=np.concatenate(names))
    df = pd.DataFrame(out)
    return df.groupby(level=0).sum()


def main():
    cols, meta = {}, []
    for ds, (tis, fp) in BULK.items():
        if not fp.exists():
            print(f"{ds}: {fp} 없음 — 건너뛴다", file=sys.stderr)
            continue
        d = from_bulk(fp)
        for s in d.columns:
            cols[f"{ds}|{s}"] = d[s]
            meta.append(dict(sample=f"{ds}|{s}", dataset=ds, tissue=tis,
                             platform="bulk", total=float(d[s].sum())))
        print(f"{ds}: {d.shape[1]} 표본 · {d.shape[0]} 유전자")
    for ds in SC:
        tis = SOURCES[ds]["tissue"]
        d = from_sc(ds)
        for s in d.columns:
            cols[f"{ds}|{s}"] = d[s]
            meta.append(dict(sample=f"{ds}|{s}", dataset=ds, tissue=tis,
                             platform="scRNA", total=float(d[s].sum())))
        print(f"{ds}: {d.shape[1]} 표본 · {d.shape[0]} 유전자")

    X = pd.DataFrame(cols).fillna(0.0)
    X = X / X.sum(axis=0) * 1e6                       # CPM
    dest = OUTPUT / "invivo"
    dest.mkdir(parents=True, exist_ok=True)
    X.to_csv(dest / "culture_pseudobulk.csv")
    pd.DataFrame(meta).to_csv(dest / "culture_meta.csv", index=False)
    print(f"\n합계 {X.shape[1]} 표본 · {X.shape[0]} 유전자 → {dest}")


if __name__ == "__main__":
    main()
