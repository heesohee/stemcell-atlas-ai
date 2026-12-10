"""배양 pseudobulk → HVG 2000. **참조를 보지 않고** 고른다.

변동성은 **연구 안에서** 잰 뒤 평균한다. 연구를 섞어 재면 플랫폼 차이가
변동성을 지배해서, 생물학이 아니라 bulk/scRNA 를 가르는 유전자가 뽑힌다.
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                            if (p / "pyproject.toml").exists()) / "src"))
from paths import OUTPUT  # noqa: E402

N_HVG = 2000
MIN_CPM = 1.0            # 이보다 낮게 발현되는 유전자는 뺀다


def main():
    d = OUTPUT / "invivo"
    X = pd.read_csv(d / "culture_pseudobulk.csv", index_col=0)
    meta = pd.read_csv(d / "culture_meta.csv").set_index("sample")
    # 후보는 **모든 연구에 있는 유전자**로 제한한다. 안 그러면 한 연구에만 있는
    # 유전자가 "변동성 큼"으로 뽑혀, 비교가 아니라 데이터셋 구분이 된다.
    sets = []
    for ds, g in meta.groupby("dataset"):
        cols = [c for c in X.columns if c in g.index]
        if cols:
            sets.append(set(X.index[X[cols].sum(axis=1) > 0]))
    common = set.intersection(*sets)
    L = np.log1p(X)
    keep = (X.mean(axis=1) >= MIN_CPM) & X.index.isin(common)
    L = L[keep]
    print(f"표본 {X.shape[1]} · 유전자 {X.shape[0]} · 모든 연구 공통 {len(common)} "
          f"→ 발현 기준까지 통과 {keep.sum()}")

    # 연구 안 분산의 평균 (연구마다 표본 수가 달라 가중치는 두지 않는다)
    var = []
    for ds, g in meta.groupby("dataset"):
        cols = [c for c in L.columns if c in g.index]
        if len(cols) < 3:
            print(f"  {ds}: 표본 {len(cols)} — 분산 계산에서 제외")
            continue
        var.append(L[cols].var(axis=1))
        print(f"  {ds}: 표본 {len(cols)} 반영")
    V = pd.concat(var, axis=1).mean(axis=1)
    hvg = V.sort_values(ascending=False).head(N_HVG).index.tolist()
    (d / "culture_hvg.txt").write_text("\n".join(hvg) + "\n")
    print(f"\nHVG {len(hvg)} → {d / 'culture_hvg.txt'}")
    print("상위 10:", hvg[:10])


if __name__ == "__main__":
    main()
