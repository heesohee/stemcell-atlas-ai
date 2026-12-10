import pandas as pd, re
o = pd.read_parquet("organ_obs.parquet")
# 장기별 "실질 전구세포"로 통하는 이름들을 찾는다 (CL 이 stem 이라 안 부르는 것들)
pat = re.compile(r"basal|hepatoblast|club|secretory|neck|isthmus|transit|satellite|"
                 r"alveolar type 2|cholangiocyte|duct|stem|progenitor", re.I)
for t in ["lung", "liver", "stomach", "heart", "small intestine"]:
    d = o[o.tissue_general == t]
    c = (d.groupby("cell_type", observed=True)
           .agg(n=("donor_id", "size"), dn=("donor_id", "nunique")))
    c = c[c.index.to_series().str.contains(pat)].sort_values("n", ascending=False)
    print(f"=== {t} ===")
    if not len(c): print("  해당 없음")
    for ct, r in c.head(8).iterrows():
        print(f"  {r.n:>9,}  ({r.dn:>3}명)  {ct}")
    print()
