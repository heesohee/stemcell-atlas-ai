# Census 의 세포유형 목록에서 줄기세포·전구세포 용어를 추린다.
import cellxgene_census, pandas as pd, re
census = cellxgene_census.open_soma(census_version="2025-11-08")
s = census["census_info"]["summary_cell_counts"].read().concat().to_pandas()
hs = s[(s.organism == "homo_sapiens") & (s.category == "cell_type")]
print("사람 세포유형 수:", len(hs), "· 총 세포", f"{hs.total_cell_count.sum():,}")
pat = re.compile(r"\b(stem cell|progenitor|stem/progenitor|blast cell)\b", re.I)
hit = hs[hs.label.str.contains(pat)].sort_values("total_cell_count", ascending=False)
print("일치 용어:", len(hit), "· 세포", f"{hit.total_cell_count.sum():,}\n")
for _, r in hit.head(40).iterrows():
    print(f"{r.total_cell_count:>10,}  {r.label}")
hit[["label", "ontology_term_id", "total_cell_count"]].to_csv("stem_terms.csv", index=False)
census.close()
