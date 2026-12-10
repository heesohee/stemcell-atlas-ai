# 질문: 우리 큐레이션 마커로 점수를 내면, 저자가 붙인 라벨을 재현하는가?
# Census 는 발현과 저자 라벨을 둘 다 주므로 이걸 처음으로 검증할 수 있다.
import cellxgene_census, numpy as np, pandas as pd, scanpy as sc

LUNG_TYPES = ["basal cell", "respiratory basal cell", "club cell",
              "pulmonary alveolar type 2 cell", "pulmonary alveolar type 1 cell",
              "lung ciliated cell", "lung macrophage"]
# 우리 knowledge_base 의 lung stem_progenitor 마커 (논문에서만 큐레이션한 것)
STEM = ["ETV5", "ID2", "KRT14", "KRT5", "SOX9", "TP63"]
OTHER = ["SFTPC", "SFTPB", "SCGB1A1", "AGER", "FOXJ1", "PTPRC"]

census = cellxgene_census.open_soma(census_version="2025-11-08")
ad = cellxgene_census.get_anndata(
    census, "homo_sapiens", X_name="normalized",
    obs_value_filter=("is_primary_data == True and disease == 'normal' and "
                      "tissue_general == 'lung' and cell_type in "
                      + str(LUNG_TYPES).replace('"', "'")),
    var_value_filter="feature_name in " + str(STEM + OTHER).replace('"', "'"),
    column_names={"obs": ["cell_type", "donor_id"]})
census.close()
print(f"세포 {ad.n_obs:,} · 유전자 {ad.n_vars} · 공여자 {ad.obs.donor_id.nunique()}\n")

ad.var_names = ad.var.feature_name.astype(str)
X = np.asarray(ad.X.todense()) if hasattr(ad.X, "todense") else np.asarray(ad.X)
df = pd.DataFrame(np.log1p(X * 1e4), columns=ad.var_names)
df["cell_type"] = ad.obs.cell_type.astype(str).values
m = df.groupby("cell_type").mean()
z = (m - m.mean()) / (m.std() + 1e-9)          # 유전자별 z (유형 간)
print("=== 유형별 평균 발현의 z 점수 ===")
print(z[[g for g in STEM + OTHER if g in z.columns]].round(1).to_string())
print("\n=== 줄기 마커 점수 (STEM z 평균) ===")
print(z[[g for g in STEM if g in z.columns]].mean(axis=1).sort_values(ascending=False).round(2).to_string())
