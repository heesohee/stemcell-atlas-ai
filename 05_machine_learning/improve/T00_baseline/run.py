"""T00 — 트랙 F 기준선을 재고 남긴다. 모델은 만들지 않는다.

실행: python3 research/improve/T00_baseline/run.py
입력: research/modeling/dataset.py 가 조립하는 라벨 데이터 (scRNA 조성 + 조건의 경로 벡터)
출력: research/improve/T00_baseline/results/{summary.json, per_condition.csv, degeneracy.csv}
      research/.output/improve/T00_baseline/ (큰 산출물이 생기면)
MLflow 로 보내기: python3 research/tracking/log_mlflow.py (저장된 결과 파일만 읽는다)

사전 등록한 지표 · 기준선 · 성공 기준은 같은 폴더 README.md. 결과를 본 뒤 바꾸지 않는다.
"""
import json
import datetime
import pathlib
import sys

import pandas as pd

HERE = pathlib.Path(__file__).resolve().parent          # 05_machine_learning/improve/T00_baseline/
STAGE = HERE.parents[1]                                 # 05_machine_learning/
ROOT = next(p for p in HERE.parents if (p / "paths.py").exists())
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(STAGE / "modeling"))
from dataset import load  # noqa: E402
from evaluate import (baseline_control, baseline_mean, feature_degeneracy,  # noqa: E402
                      noise_ceiling, score, summarize)
from paths import OUTPUT  # noqa: E402

RESULTS = HERE / "results"
DECON_SUMMARY = OUTPUT / "decon" / "summary.csv"


def main():
    target = sys.argv[1] if len(sys.argv) > 1 else "class"
    study = sys.argv[2] if len(sys.argv) > 2 else None
    tag = target if study is None else f"{target}_{study}"
    RESULTS.mkdir(parents=True, exist_ok=True)
    X, Y, meta = load(target, study)

    baselines = {"B0_control": baseline_control(Y, meta), "B1_mean": baseline_mean(Y, meta)}
    tables = {name: score(pred, Y, meta) for name, pred in baselines.items()}
    summary = {name: summarize(t) for name, t in tables.items()}

    # B2 참고 — 이미 측정해 둔 bulk 디컨볼루션 (같은 지표)
    if DECON_SUMMARY.exists():
        d = pd.read_csv(DECON_SUMMARY)
        d = d[~d.is_calibration]
        summary["B2_deconvolution_ref"] = {"mae": round(float(d.mae_raw.mean()), 4),
                                           "r": round(float(d.r_raw.mean()), 3),
                                           "n_condition": int(len(d)), "note": "참고용 — analysis/decon 결과"}

    chosen = min(("B0_control", "B1_mean"), key=lambda n: summary[n]["mae"])
    deg_pairs, deg_stat = feature_degeneracy(X, Y, meta)
    ceil_tbl = score(noise_ceiling(X, Y, meta), Y, meta)
    ceiling = summarize(ceil_tbl)
    tables["ceiling"] = ceil_tbl

    varied = [p for p in X.columns if X[p].abs().sum() > 0]
    enough = len(X) >= 30 and meta.study.nunique() >= 4        # README 에 사전 등록한 최소 자료
    out = {
        "track": "F", "trial": "T00", "date": datetime.date.today().isoformat(), "target": target, "study": study or "all",
        "task": "조건 경로 벡터 -> 세포 유형 비율",
        "n_condition": int(len(X)), "n_eval_condition": int((~meta.is_control.astype(bool)).sum()),
        "n_study": int(meta.study.nunique()), "n_celltype": int(Y.shape[1]),
        "n_pathway_total": int(X.shape[1]), "n_pathway_varied": len(varied),
        "varied_pathways": varied,
        "n_missing_pathway_condition": int((meta.n_missing_pathway > 0).sum()),
        "baselines": summary,
        "chosen_baseline": chosen, "T00_mae": summary[chosen]["mae"],
        "success_rule": "새 방법은 T00 대비 MAE 15% 이상 감소 + 평가 조건 과반에서 T00 이상 + 순열 p<0.05",
        "success_threshold_mae": round(summary[chosen]["mae"] * 0.85, 4),
        "degeneracy": deg_stat,
        "noise_ceiling": ceiling,
        "room_for_model": round(summary[chosen]["mae"] - ceiling["mae"], 4),
        "min_data_rule": {"n_condition": 30, "n_study": 4, "met": bool(enough)},
        "verdict": ("자료 충족 — F3 모델 Trial 시작 가능" if enough else
                    "자료 부족 — F3 모델 Trial 의 성능 수치를 결론으로 쓰지 않는다"),
    }
    (RESULTS / f"summary{'' if tag == 'class' else '_' + tag}.json").write_text(json.dumps(out, ensure_ascii=False, indent=2))
    pd.concat({n: t for n, t in tables.items()}, names=["baseline"]).to_csv(RESULTS / f"per_condition_{tag}.csv")
    deg_pairs.to_csv(RESULTS / f"degeneracy_{tag}.csv", index=False)

    print(f"[타겟 {tag}] 조건 {out['n_condition']}개(평가 {out['n_eval_condition']}) · 연구 {out['n_study']}개 "
          f"· 바뀐 경로 {out['n_pathway_varied']}/{out['n_pathway_total']}")
    print("\n기준선")
    for n, s in summary.items():
        print(f"  {n:22} MAE {s['mae']:.4f}  r {s.get('r')}  (조건 {s['n_condition']})")
    print(f"\n채택 T00 = {chosen}  MAE {out['T00_mae']:.4f}"
          f"   → 새 방법은 MAE {out['success_threshold_mae']:.4f} 이하라야 한다")
    print(f"\n달성 가능한 하한(특징이 같은 조건은 같은 값일 수밖에 없음): MAE {ceiling['mae']:.4f}")
    print(f"  → T00 {out['T00_mae']:.4f} 와의 차이 {out['room_for_model']:.4f} 가 모델이 쓸 수 있는 공간")
    print(f"\n특징 축퇴: 조건 {deg_stat['n_condition']}개 중 서로 다른 특징 벡터 {deg_stat['n_unique_feature']}개, "
          f"구분 불가 쌍 {deg_stat['n_degenerate_pair']}개")
    if len(deg_pairs):
        for _, r in deg_pairs.iterrows():
            print(f"  {r.a}  ==  {r.b}   (조성은 MAE {r.label_mae_gap} 만큼 다름)")
    print(f"\n최소 자료 규칙(조건 30 · 연구 4): {'충족' if enough else '미충족'} → {out['verdict']}")
    print(f"-> {RESULTS}")


if __name__ == "__main__":
    main()
