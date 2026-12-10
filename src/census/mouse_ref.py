import cellxgene_census, pandas as pd
census = cellxgene_census.open_soma(census_version="2025-11-08")
s = census["census_info"]["summary_cell_counts"].read().concat().to_pandas()
mm = s[(s.organism == "mus_musculus") & (s.category == "tissue_general")]
census.close()
print("생쥐 Census 조직별 세포 수 (상위 12)")
for _, r in mm.sort_values("total_cell_count", ascending=False).head(12).iterrows():
    print(f"  {r.total_cell_count:>9,}  {r.label}")
print()
for t in ["stomach", "lung", "liver", "heart", "small intestine"]:
    row = mm[mm.label == t]
    n = int(row.total_cell_count.iloc[0]) if len(row) else 0
    print(f"  {t:17s} {n:>9,}")
