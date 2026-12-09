"""라벨 데이터 조립 — (배양 조건의 경로 벡터) → (세포 유형 비율).

실행: python3 research/modeling/dataset.py        조립 결과를 찍어 본다
불러 쓰기: from dataset import load   → (X, Y, meta)

입력: research/.output/decon/STO-02_<species>_composition.csv  (scRNA 실측 비율)
      catalog/conditions.csv                                   (조건의 경로 delta)
출력(실행 시): research/.output/modeling/labelled.csv

세포 구성 라벨은 **scRNA 에서 직접** 가져온다. bulk 디컨볼루션은 기준선을 못 이겨 쓰지 않는다
(analysis/decon/README.md). 새 데이터셋을 더하려면 SOURCES 에 항목을 추가한다.
"""
import pathlib
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents if (p / "paths.py").exists())))
from paths import CONDITIONS, OUTPUT, pathway_delta  # noqa: E402

# study: {species: {scRNA 샘플 이름: conditions.csv 의 group 이름}}
# scRNA 쪽과 조건표 쪽의 이름이 달라 손으로 짝지었다. 새 연구를 더할 때도 여기에 적는다.
# target="class" 면 조직 공통 축(stem_progenitor · proliferating · transitional · differentiated),
# target="lineage" 면 조직별 세포 유형. 조직을 섞어 학습하려면 class 를 쓴다.
FORMATS = ["organoid", "monolayer", "embryoid_body", "engineered_tissue", "air_liquid_interface"]

SOURCES = {
    "STO": {
        "composition": OUTPUT / "decon" / "STO-02_{species}_{target}.csv",
        "conditions_dataset": "STO-01",
        "map": {
            "mouse": {"WT": "control", "BI": "bmp4_isx9", "EB": "egf_bmp4", "NRC": "nrc"},
            "human": {"WT": "control", "BI": "bim", "EB": "egf_bmp4", "IX": "ixa"},
        },
        # 배양 조건이 아닌 시료(1차 조직 등)는 뺀다
        "drop": ["CE", "CH", "CHT"],
    },
    "HRT": {
        "composition": OUTPUT / "decon" / "HRT-06_{species}_{target}.csv",
        "conditions_dataset": "HRT-06",
        # scRNA 쪽 샘플 이름 = conditions.csv 의 sample_id (Method_Lineage_Timepoint)
        "map": "identity",
        "drop": [],
    },
    "LUN2": {
        "composition": OUTPUT / "decon" / "LUN-06_{species}_{target}.csv",
        "conditions_dataset": "LUN-06",
        "map": {"human": {"KA_3D": "3d_sphere", "KA_2D": "2d_submerged",
                          "KA_ALI": "ali", "KA_smoke": "ali_smoke"}},
        "drop": [],
    },
    "LUN": {
        "composition": OUTPUT / "decon" / "LUN-17_{species}_{target}.csv",
        "conditions_dataset": "LUN-17",
        "map": {"human": {  # scRNA 파일 이름(= sample_id) → conditions.csv 의 group
            "2379-TF-1": "progenitor_3f", "3768-TF-1": "ck_ab_d1", "3768-TF-2": "ck_ab_d6",
            "4962-TF-2": "ck_ab_d21", "2379-TF-3": "ck_dci_d1", "2379-TF-4": "ck_dci_d6",
            "4962-TF-1": "ck_dci_d21",
            # SFFF 조성 미확인이라 경로 벡터가 없다 → pathway_delta 에 없어 자동으로 빠진다
            "4427-TF-2": "sfff_from_ck_ab", "4428-TF-2": "sfff_from_ck_dci",
            "4429-TF-2": "sfff_primary_at2"}},
        "drop": [],
    },
}


def load(target="class", study=None):
    """(X, Y, meta).

    X: 조건 x 특징 — 경로 delta + f_logday(배양 일수, log1p). 일수를 빼면 시계열 조건이 뭉개진다.
    Y: 조건 x 라벨 (합 1). target="class" 는 조직 공통 축, "composition" 은 조직별 세포 유형.
    """
    cond = pd.read_csv(CONDITIONS)
    delta, PATHWAYS = pathway_delta()
    X, Y, meta = [], [], []
    want_study = study
    for study, spec in SOURCES.items():
        if want_study and study != want_study:
            continue
        maps = spec["map"]
        if maps == "identity":
            maps = {"human": "identity"}
        for species, mapping in maps.items():
            fp = pathlib.Path(str(spec["composition"]).format(species=species, target=target))
            if not fp.exists():
                print(f"{study}/{species}: {fp.name} 없음 — 건너뜀", file=sys.stderr)
                continue
            comp = pd.read_csv(fp, index_col=0).drop(columns=spec["drop"], errors="ignore")
            comp = comp.drop(index=[i for i in comp.index if i == "unassigned"])
            comp = comp / comp.sum()                      # unassigned 빼고 다시 합 1
            sub = cond[(cond.dataset_id == spec["conditions_dataset"]) & (cond.species == species)]
            if mapping == "identity":
                comp_cols = list(comp.columns)
                mapping = {c: c.lower() for c in comp_cols}
            for sc_name, group in mapping.items():
                if sc_name not in comp.columns:
                    continue
                rows = sub[sub.group == group]
                if rows.empty:
                    print(f"{study}/{species}/{group}: conditions.csv 에 없음", file=sys.stderr)
                    continue
                drow = delta[(delta.dataset_id == spec["conditions_dataset"]) &
                             (delta.species == species) & (delta.group == group)]
                if drow.empty:
                    print(f"{study}/{species}/{group}: pathway_delta 에 없음", file=sys.stderr)
                    continue
                vec = drow.iloc[0][PATHWAYS].apply(pd.to_numeric, errors="coerce")
                day = pd.to_numeric(rows.iloc[0].get("day"), errors="coerce")
                vec["f_logday"] = float(np.log1p(day)) if pd.notna(day) else 0.0
                # 배양 형식은 경로가 아니라 물리적 조건이라 따로 둔다(one-hot).
                # 빼면 Mon/EB/EHT 가 같은 벡터로 뭉개진다.
                fmt = str(rows.iloc[0].get("format") or "organoid")
                for f in FORMATS:
                    vec[f"f_fmt_{f}"] = 1.0 if fmt == f else 0.0
                # 경로도 형식도 아닌 일회성 노출(담배연기 등)은 따로 깃발을 둔다
                vec["f_smoke"] = float(pd.to_numeric(rows.iloc[0].get("smoke"), errors="coerce") or 0)
                key = f"{study}_{species}_{group}"
                X.append(vec.rename(key))
                Y.append(comp[sc_name].rename(key))
                meta.append({"key": key, "study": study, "species": species, "group": group,
                             "sc_sample": sc_name, "is_control": int(rows.iloc[0].is_control),
                             "n_missing_pathway": int(vec.isna().sum())})
    X, Y, meta = pd.DataFrame(X), pd.DataFrame(Y).fillna(0), pd.DataFrame(meta).set_index("key")
    if target == "composition" and meta.study.nunique() > 1:
        # 조직마다 세포 유형 이름이 달라, 합치면 Y 가 대부분 0 인 희소 행렬이 된다.
        # 그 상태의 '전체 평균' 기준선은 뜻이 없다(실제로 r 이 0 근처로 떨어졌다).
        print("경고: target='composition' 은 조직(연구) 하나 안에서만 뜻이 있다. "
              f"지금 연구 {meta.study.nunique()}개가 섞였다 — study='STO' 처럼 하나를 고를 것.",
              file=sys.stderr)
    return X, Y, meta


def main():
    target = sys.argv[1] if len(sys.argv) > 1 else "class"
    study = sys.argv[2] if len(sys.argv) > 2 else None
    X, Y, meta = load(target, study)
    print(f"타겟: {target}")
    dest = OUTPUT / "modeling"
    dest.mkdir(parents=True, exist_ok=True)
    meta.join(X).join(Y, rsuffix="_frac").to_csv(dest / f"labelled_{target}.csv")
    print(f"조건 {len(X)}개 (대조 {int(meta.is_control.sum())}, 평가 대상 {int((~meta.is_control.astype(bool)).sum())})"
          f" · 연구 {meta.study.nunique()}개 · 경로 {X.shape[1]}개 · 세포유형 {Y.shape[1]}개")
    varied = [p for p in X.columns if X[p].abs().sum() > 0]
    print(f"실제로 바뀐 경로: {' '.join(varied) or '없음'}")
    print(f"경로값이 미확인인 조건: {list(meta.index[meta.n_missing_pathway > 0])}")
    print(meta.join(X[varied]).to_string())
    print(f"-> {dest / f'labelled_{target}.csv'}")


if __name__ == "__main__":
    main()
