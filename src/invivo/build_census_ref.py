"""Census → 장기별 생체 pseudobulk 참조.

사전 등록대로 **유전자는 배양 쪽에서 고른 HVG 만** 받는다 (참조를 보고 고르지 않는다).
출력: results/invivo/census_reference.csv (유전자 × 장기)
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                            if (p / "pyproject.toml").exists()) / "src"))
from paths import OUTPUT  # noqa: E402

VERSION = "2025-11-08"
ORGANS = ["lung", "heart", "liver", "stomach"]
N_CELLS = 40000          # 장기당 무작위 표집 (참조 프로파일에 충분)
SEED = 0


def main():
    import cellxgene_census
    src = OUTPUT / "invivo" / "culture_hvg.txt"
    hvg = [l.strip() for l in open(src) if l.strip()]
    print(f"HVG {len(hvg)} 개 (배양 쪽에서 고른 것)")
    rng = np.random.default_rng(SEED)
    out = {}
    census = cellxgene_census.open_soma(census_version=VERSION)
    for org in ORGANS:
        obs = cellxgene_census.get_obs(
            census, "homo_sapiens",
            value_filter=(f"is_primary_data == True and disease == 'normal' "
                          f"and tissue_general == '{org}'"),
            column_names=["soma_joinid"])
        ids = obs.soma_joinid.to_numpy()
        pick = rng.choice(ids, size=min(N_CELLS, len(ids)), replace=False)
        ad = cellxgene_census.get_anndata(
            census, "homo_sapiens", X_name="normalized",
            obs_coords=np.sort(pick),
            var_value_filter="feature_name in " + str(hvg).replace('"', "'"),
            column_names={"obs": ["soma_joinid"]})
        ad.var_names = ad.var.feature_name.astype(str)
        X = ad.X.toarray() if hasattr(ad.X, "toarray") else np.asarray(ad.X)
        m = pd.Series(np.asarray(X.mean(axis=0)).ravel(), index=ad.var_names)
        out[org] = m.groupby(level=0).mean()
        print(f"  {org:9s} 세포 {len(ids):>9,} 중 {len(pick):,} 표집 · 유전자 {len(m)}")
    census.close()
    ref = pd.DataFrame(out).fillna(0.0)
    ref = ref / ref.sum(axis=0) * 1e6
    dest = OUTPUT / "invivo" / "census_reference.csv"
    ref.to_csv(dest)
    print(f"\n참조 {ref.shape[0]} 유전자 × {ref.shape[1]} 장기 → {dest}")


if __name__ == "__main__":
    main()
