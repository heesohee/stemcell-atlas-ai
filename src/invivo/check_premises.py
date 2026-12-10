"""사전 등록 P1~P3 검증. 하나라도 실패하면 모델을 돌리지 않는다.

기준: docs/analysis/invivo_distance_prereg.md §5
출력: results/invivo/premises.md · results/invivo/distances.csv
"""
import pathlib
import sys

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                            if (p / "pyproject.toml").exists()) / "src"))
from paths import OUTPUT  # noqa: E402

P1_MAX_RHO = 0.95        # 장기 참조끼리 이보다 비슷하면 구분이 안 되는 것
P2_MIN_RANGE = 0.05      # 연구 안 거리의 최대−최소
P3_MAX_RHO = 0.40        # 거리와 깊이의 상관 절대값


def main():
    d = OUTPUT / "invivo"
    X = pd.read_csv(d / "culture_pseudobulk.csv", index_col=0)
    meta = pd.read_csv(d / "culture_meta.csv").set_index("sample")
    ref = pd.read_csv(d / "census_reference.csv", index_col=0)
    hvg = [l.strip() for l in open(d / "culture_hvg.txt") if l.strip()]

    shared = [g for g in hvg if g in X.index and g in ref.index]
    print(f"HVG {len(hvg)} 중 배양·참조에 모두 있는 유전자 {len(shared)}")
    Xs, Rs = np.log1p(X.loc[shared]), np.log1p(ref.loc[shared])
    lines = ["# 사전 등록 전제 검증 (P1~P3)", "",
             f"- HVG {len(hvg)} 중 공유 {len(shared)}", ""]

    # ---- P1 ----
    rho = pd.DataFrame(np.corrcoef(
        np.apply_along_axis(lambda c: pd.Series(c).rank(), 0, Rs.values).T),
        index=Rs.columns, columns=Rs.columns)
    off = rho.where(~np.eye(len(rho), dtype=bool)).stack()
    p1 = off.max() < P1_MAX_RHO
    print(f"\nP1 장기 참조 간 최대 ρ = {off.max():.3f} (기준 < {P1_MAX_RHO}) → "
          f"{'통과' if p1 else '실패'}")
    lines += ["## P1 — 참조가 장기를 구분하는가", "",
              rho.round(3).to_markdown(), "",
              f"최대 비대각 ρ = **{off.max():.3f}** (기준 < {P1_MAX_RHO}) → "
              f"**{'통과' if p1 else '실패'}**", ""]

    # ---- 거리 ----
    rows = []
    for s in Xs.columns:
        org = meta.loc[s, "tissue"]
        if org not in Rs.columns:
            continue
        r = spearmanr(Xs[s].values, Rs[org].values).statistic
        rows.append(dict(sample=s, dataset=meta.loc[s, "dataset"], tissue=org,
                         platform=meta.loc[s, "platform"],
                         total=meta.loc[s, "total"], d=1 - r))
    D = pd.DataFrame(rows)
    D.to_csv(d / "distances.csv", index=False)

    # ---- P2 ----
    g = D.groupby("dataset").d.agg(["min", "max", "mean", "count"])
    g["range"] = g["max"] - g["min"]
    p2 = bool((g["range"] >= P2_MIN_RANGE).all())
    print(f"\nP2 연구 안 거리 변이 (기준 범위 ≥ {P2_MIN_RANGE})")
    print(g.round(3).to_string())
    print(f"→ {'통과' if p2 else '실패'}")
    lines += ["## P2 — 연구 안에서 거리에 변이가 있는가", "",
              g.round(3).to_markdown(), "",
              f"기준 범위 ≥ {P2_MIN_RANGE} → **{'통과' if p2 else '실패'}**", ""]

    # ---- P3 ----
    p3rows = []
    for ds, sub in D.groupby("dataset"):
        if len(sub) < 4:
            continue
        r = spearmanr(sub.d.values, sub.total.values).statistic
        p3rows.append(dict(dataset=ds, n=len(sub), rho_depth=r))
    P3 = pd.DataFrame(p3rows)
    p3 = bool((P3.rho_depth.abs() < P3_MAX_RHO).all())
    print(f"\nP3 거리 vs 깊이 (기준 |ρ| < {P3_MAX_RHO})")
    print(P3.round(3).to_string(index=False))
    print(f"→ {'통과' if p3 else '실패'}")
    lines += ["## P3 — 거리가 깊이에 끌려가는가", "",
              P3.round(3).to_markdown(index=False), "",
              f"기준 |ρ| < {P3_MAX_RHO} → **{'통과' if p3 else '실패'}**", "",
              "## 판정", "",
              f"P1 {'통과' if p1 else '실패'} · P2 {'통과' if p2 else '실패'} · "
              f"P3 {'통과' if p3 else '실패'}", "",
              ("**세 전제 모두 통과 — 모델로 넘어간다.**" if (p1 and p2 and p3)
               else "**실패한 전제가 있다 — 사전 등록대로 모델을 돌리지 않는다.**")]
    (d / "premises.md").write_text("\n".join(lines) + "\n")
    print(f"\n→ {d / 'premises.md'}")


if __name__ == "__main__":
    main()
