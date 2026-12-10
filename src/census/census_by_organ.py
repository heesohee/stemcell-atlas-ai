# 줄기세포·전구세포로 주석된 세포를 장기별로 센다.
# is_primary_data=True 로 중복 수록분을 뺀다. 정상 조직만.
import cellxgene_census, pandas as pd
terms = pd.read_csv("stem_terms.csv")
lst = ", ".join(f"'{x}'" for x in terms.label)
census = cellxgene_census.open_soma(census_version="2025-11-08")
obs = cellxgene_census.get_obs(
    census, "homo_sapiens",
    value_filter=f"is_primary_data == True and disease == 'normal' and cell_type in [{lst}]",
    column_names=["tissue_general", "cell_type", "assay", "donor_id", "dataset_id"],
)
census.close()
print(f"정상·비중복 줄기/전구세포: {len(obs):,}\n")
g = (obs.groupby("tissue_general", observed=True)
       .agg(cells=("cell_type", "size"), types=("cell_type", "nunique"),
            donors=("donor_id", "nunique"), datasets=("dataset_id", "nunique"))
       .sort_values("cells", ascending=False))
print(g.head(25).to_string())
obs.to_parquet("stem_obs.parquet")
