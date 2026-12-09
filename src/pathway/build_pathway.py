"""배지 성분 → 경로 delta 벡터를 **유도**한다 (손으로 적지 않는다).

실행: python3 src/pathway/build_pathway.py
입력: data/metadata/media.csv        배지마다 들어간 성분 (논문 Methods · 표 · 그림에서 옮긴 사실)
      knowledge_base/mappings/pathway_map.csv  성분 → 경로 · 방향 (+1 활성 / -1 억제)
      data/metadata/conditions.csv   샘플 → 배지
출력: results/dataset/pathway_state.csv   배지별 경로 상태
      results/dataset/pathway_delta.csv   조건별 delta (대조군 대비)

왜 이렇게 하나
--------------
전에는 delta 를 손으로 적었다. 그러다 두 가지가 터졌다 —
① 배지 두 개가 같은 벡터로 뭉개졌고(BI 와 EB), ② CHIR 가 들었다고 Wnt +1 로 적었는데 실제로는 반대였다.
원인은 같다: **기본 배지에 무엇이 들었는지 모르면 delta 를 적을 수 없다.**
그래서 "그 배지에 무엇이 들었나"(사실)만 적고, delta 는 아래 규칙으로 계산한다.

  경로 상태(state) = 그 배지에 든 성분들의 효과 합   (Noggin -1, BMP4 +1, 아무것도 없으면 0)
  delta            = 그 조건의 state − 그 연구 대조군의 state

이 규칙이 전에 손으로 맞히려 했던 것을 자동으로 준다. 예: Noggin 제거는
CM(state -1) → 제거(state 0) 이므로 delta +1, Noggin 제거 + BMP4 는 state +1 이라 delta +2.
Wnt3a 를 빼고 DKK 를 넣으면 +1 → -1 이라 delta -2 로, 그냥 뺀 것(-1)보다 세게 나온다.
"""
import pathlib
import sys

import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents if (p / "pyproject.toml").exists()) / "src"))
from paths import CONDITIONS, MEDIA, OUTPUT, PATHWAY_MAP  # noqa: E402

PMAP = PATHWAY_MAP


def pathway_state():
    """배지 x 경로 상태표."""
    media = pd.read_csv(MEDIA).dropna(subset=["component"])
    pmap = pd.read_csv(PMAP)
    unknown = sorted(set(media.component) - set(pmap.component))
    if unknown:
        raise SystemExit(f"pathway_map.csv 에 없는 성분: {unknown}\n"
                         "  → 경로를 아는 성분이면 매핑을 추가하고, 경로가 없는 성분이면 그 사실도 적어 둔다.")
    j = media.merge(pmap, on="component")
    state = j.pivot_table(index=["study", "medium"], columns="pathway", values="effect",
                          aggfunc="sum", fill_value=0)
    # 성분이 하나도 없는 배지(전부 뺀 조건)도 행으로 남긴다
    all_media = pd.read_csv(MEDIA)[["study", "medium"]].drop_duplicates()
    state = state.reindex(pd.MultiIndex.from_frame(all_media)).fillna(0).astype(int)
    return state.sort_index()


def main():
    state = pathway_state()
    cond = pd.read_csv(CONDITIONS)
    rows = []
    for study, g in cond.groupby("study"):
        ctrl_med = g.loc[g.is_control == 1, "medium"].unique()
        if len(ctrl_med) != 1:
            print(f"{study}: 대조군 배지가 1개가 아니다 {list(ctrl_med)} — 건너뜀", file=sys.stderr)
            continue
        base = state.loc[(study, ctrl_med[0])]
        for _, r in g.drop_duplicates(["species", "group"]).iterrows():
            if (study, r.medium) not in state.index:
                print(f"  {study}/{r.group}: 배지 '{r.medium}' 가 media.csv 에 없다 "
                      "— 조성 미확인이면 그대로 두고 그 조건은 모델에서 뺀다", file=sys.stderr)
                continue
            d = state.loc[(study, r.medium)] - base
            rows.append({"study": study, "dataset_id": r.dataset_id, "group": r.group,
                         "medium": r.medium, "species": r.species, "is_control": r.is_control,
                         **{f"d_{k}": int(v) for k, v in d.items()}})
    delta = pd.DataFrame(rows)
    dest = OUTPUT / "dataset"
    dest.mkdir(parents=True, exist_ok=True)
    state.to_csv(dest / "pathway_state.csv")
    delta.to_csv(dest / "pathway_delta.csv", index=False)

    dcols = [c for c in delta.columns if c.startswith("d_")]
    varied = [c for c in dcols if delta[c].abs().sum() > 0]
    print(f"배지 {len(state)}종 · 조건 {len(delta)}개 · 경로 {len(dcols)}개 (실제로 바뀐 것 {len(varied)}개)\n")
    print(delta[["study", "species", "group", "medium", *varied]].to_string(index=False))
    sig = delta.groupby("species").apply(
        lambda g: g[dcols].astype(str).agg("|".join, axis=1).nunique(), include_groups=False)
    print("\n종별 서로 다른 특징 벡터 수:")
    for sp, n in sig.items():
        tot = int((delta.species == sp).sum())
        print(f"  {sp}: {n}/{tot}" + ("  (전부 구분됨)" if n == tot else "  ← 겹치는 조건 있음"))
    print(f"-> {dest / 'pathway_delta.csv'}")


if __name__ == "__main__":
    main()
