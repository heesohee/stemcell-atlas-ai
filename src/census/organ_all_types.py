# 5개 장기 전체 세포유형. "줄기세포"로 안 불리는 전구세포가 어떤 이름으로 있는지 본다.
import cellxgene_census, pandas as pd
organs = ["lung", "liver", "stomach", "heart", "small intestine"]
lst = ", ".join(f"'{o}'" for o in organs)
census = cellxgene_census.open_soma(census_version="2025-11-08")
obs = cellxgene_census.get_obs(
    census, "homo_sapiens",
    value_filter=f"is_primary_data == True and disease == 'normal' and tissue_general in [{lst}]",
    column_names=["tissue_general", "cell_type", "donor_id"])
census.close()
print(f"총 {len(obs):,} 세포\n")
for t in organs:
    d = obs[obs.tissue_general == t]
    c = (d.groupby("cell_type", observed=True)
           .agg(n=("donor_id", "size"), dn=("donor_id", "nunique"))
           .sort_values("n", ascending=False))
    print(f"=== {t} — {len(d):,} 세포 · 유형 {len(c)} · 공여자 {d.donor_id.nunique()} ===")
    for ct, r in c.head(10).iterrows():
        print(f"  {r.n:>9,}  ({r.dn:>3}명)  {ct}")
    print()
obs.to_parquet("organ_obs.parquet")
