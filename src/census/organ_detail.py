import pandas as pd
o = pd.read_parquet("stem_obs.parquet")
want = ["lung", "liver", "stomach", "heart", "small intestine", "colon", "intestine"]
for t in want:
    d = o[o.tissue_general == t]
    print(f"=== {t} — {len(d):,} 세포 ===")
    if not len(d):
        print("  없음\n"); continue
    c = (d.groupby("cell_type", observed=True)
           .agg(cells=("donor_id", "size"), donors=("donor_id", "nunique"))
           .sort_values("cells", ascending=False))
    for ct, r in c.head(7).iterrows():
        print(f"  {r.cells:>8,}  ({r.donors:>3}명)  {ct}")
    print()
