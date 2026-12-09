"""데이터셋별 탐색 · QC.

실행: python3 research/dataset/eda/eda_datasets.py [key ...]   (생략하면 _units.csv 의 전부)
입력: .input/processed/expr/<key>_expr.csv · _samples.csv · _units.csv, catalog/conditions.csv
출력: research/.output/eda/<key>_qc.csv        샘플별 라이브러리 크기 · 검출 유전자 수 · 조건
      research/.output/eda/<key>_pca.csv       PC1-3 좌표 + 조건
      research/.output/eda/summary.csv         데이터셋별 한 줄 요약

단위가 count 면 CPM, FPKM/TPM 이면 그대로 쓴 뒤 log2(x+1). 유전자 필터는 '샘플 20% 이상에서 발현'.
"""
import csv
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents if (p / "paths.py").exists())))
from paths import CONDITIONS, EXPR, OUTPUT, pathway_delta  # noqa: E402

PATHWAYS = pathway_delta()[1]


def load(key):
    """(log2 발현행렬 DataFrame[gene x sample], 조건 DataFrame[sample], unit)"""
    units = pd.read_csv(EXPR / "_units.csv").set_index("key")
    unit = units.loc[key, "unit"]
    x = pd.read_csv(EXPR / f"{key}_expr.csv", index_col=0).apply(pd.to_numeric, errors="coerce")
    link = pd.read_csv(EXPR / f"{key}_samples.csv").set_index("column")["sample_id"]
    cond = pd.read_csv(CONDITIONS)
    delta = pathway_delta()[0]
    cond = cond.merge(delta[["dataset_id", "species", "group", *PATHWAYS]],
                      on=["dataset_id", "species", "group"], how="left").set_index("sample_id")
    meta = pd.DataFrame({"sample_id": link.reindex(x.columns).values}, index=x.columns)
    meta = meta.join(cond.reindex(meta["sample_id"]).set_index(meta.index))
    if unit == "raw count":
        x = x / x.sum() * 1e6          # CPM
    return np.log2(x + 1), meta, unit


def main():
    keys = sys.argv[1:] or pd.read_csv(EXPR / "_units.csv")["key"].tolist()
    dest = OUTPUT / "eda"
    dest.mkdir(parents=True, exist_ok=True)
    summary = []
    for key in keys:
        lx, meta, unit = load(key)
        raw = pd.read_csv(EXPR / f"{key}_expr.csv", index_col=0).apply(pd.to_numeric, errors="coerce")
        qc = pd.DataFrame({
            "sample_id": meta["sample_id"], "group": meta["group"], "is_control": meta["is_control"],
            "cell_line": meta["cell_line"], "total": raw.sum(), "detected": (raw > 0).sum(),
        })
        qc.index.name = "column"
        qc.to_csv(dest / f"{key}_qc.csv")

        keep = (lx > 0).mean(axis=1) >= 0.2
        v = lx[keep]
        v = v.sub(v.mean(axis=1), axis=0)
        u, s, vt = np.linalg.svd(v.values, full_matrices=False)
        var = (s ** 2 / (s ** 2).sum())[:3]
        pca = pd.DataFrame(vt[:3].T, index=lx.columns, columns=["PC1", "PC2", "PC3"])
        pca = pca.join(meta[["sample_id", "group", "is_control", "cell_line", *PATHWAYS]])
        pca.index.name = "column"
        pca.to_csv(dest / f"{key}_pca.csv")

        varied = [p for p in PATHWAYS if meta[p].astype(float).abs().sum() > 0]
        summary.append({"key": key, "unit": unit, "n_sample": lx.shape[1],
                        "n_gene": lx.shape[0], "n_gene_kept": int(keep.sum()),
                        "n_group": meta["group"].nunique(), "n_control": int(meta["is_control"].sum()),
                        "varied_pathways": " ".join(varied),
                        "pc1_var": round(float(var[0]), 3), "pc2_var": round(float(var[1]), 3)})
        print(f"{key}: {lx.shape[1]} samples, {int(keep.sum())}/{lx.shape[0]} genes kept, "
              f"PC1 {var[0]:.1%} PC2 {var[1]:.1%}, 바뀐 경로: {' '.join(varied) or '없음'}")
    pd.DataFrame(summary).to_csv(dest / "summary.csv", index=False)
    print(f"-> {dest}")


if __name__ == "__main__":
    main()
