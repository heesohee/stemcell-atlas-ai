"""Trial 결과를 MLflow 한 곳에 정리한다.

**저장된 결과 파일만 읽는다 — 다시 계산하지 않는다.** 결과가 바뀌면 --rebuild 로 run 을 지우고 다시 넣는다.

실험
  「01-baseline」      기준선 — T00 (트랙별 기준선과 달성 가능한 하한)
  「02-improve」       성능 개선 Trial. Trial 마다 부모 run, 설정마다 자식 run
  「03-pipeline」      파이프라인 검증 결과(DEG 표적 검증 · 디컨볼루션) — 모델 성능이 아니라 '도구가 맞게 돌았나'

run 하나 = 설정 하나. params = 설정값(문자), metrics = 수치, artifacts = 결과 파일 · README.
태그 track(A–F) · status 로도 거른다.

입력: experiments/T*/results/** · results/decon/summary.csv · results/deg/{summary.csv, marker_check.csv}
저장소: infrastructure/mlflow/ (mlflow.db + artifacts/, git 제외)

실행: uv run --no-project --with mlflow --with pandas python src/tracking/log_mlflow.py --rebuild
보기: uv run --no-project --with mlflow mlflow ui \
        --backend-store-uri sqlite:///infrastructure/mlflow/mlflow.db --port 5050   → http://127.0.0.1:5050
"""
import argparse
import json
import pathlib
import subprocess
import sys

import mlflow
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[2]    # src/tracking/ -> src -> 루트
REPO = ROOT                                           # 옛 이름
OUT = ROOT / "results"
STORE = ROOT / "infrastructure" / "mlflow"            # mlflow.db + artifacts/ (git 제외)
IMPROVE = ROOT / "experiments"
EXPERIMENTS = ["01-baseline", "02-improve", "03-pipeline"]
COMMIT = subprocess.run(["git", "-C", str(REPO), "rev-parse", "--short", "HEAD"],
                        capture_output=True, text=True).stdout.strip() or "no-commit"


def flat(d, prefix=""):
    """중첩 dict 를 metrics(수치) 와 params(그 외) 로 가른다."""
    m, p = {}, {}
    for k, v in d.items():
        key = f"{prefix}{k}"
        if isinstance(v, dict):
            mm, pp = flat(v, f"{key}.")
            m.update(mm), p.update(pp)
        elif isinstance(v, bool):
            p[key] = str(v)
        elif isinstance(v, (int, float)):
            m[key] = float(v)
        elif isinstance(v, list):
            p[key] = " ".join(map(str, v)) or "(없음)"
        elif v is not None:
            p[key] = str(v)[:480]
    return m, p


def use_experiment(name):
    """실험을 고른다. 없으면 artifact 위치를 저장소 안으로 지정해 만든다.

    artifact_location 을 주지 않으면 MLflow 가 실행 폴더에 ./mlruns/ 를 만들어 파일을 흩뿌린다.
    """
    c = mlflow.MlflowClient()
    exp = c.get_experiment_by_name(name)
    if exp is None:
        c.create_experiment(name, artifact_location=(STORE / "artifacts" / name).as_uri())
    mlflow.set_experiment(name)


def log_trial(d, exp_name):
    """Trial 폴더 하나 → run 하나 (results/summary.json 이 있는 것만)."""
    fp = d / "results" / "summary.json"
    if not fp.exists():
        print(f"  {d.name}: results/summary.json 없음 — 건너뜀")
        return
    s = json.loads(fp.read_text())
    use_experiment(exp_name)
    with mlflow.start_run(run_name=d.name):
        m, p = flat(s)
        mlflow.log_params({k: v for k, v in p.items()})
        mlflow.log_metrics(m)
        mlflow.set_tags({"track": s.get("track", "?"), "trial": s.get("trial", d.name),
                         "commit": COMMIT, "verdict": s.get("verdict", "")[:480]})
        for f in sorted((d / "results").glob("*")):
            mlflow.log_artifact(str(f), "results")
        if (d / "README.md").exists():
            mlflow.log_artifact(str(d / "README.md"))
        print(f"  {d.name}: metrics {len(m)}개 · params {len(p)}개 · artifacts {len(list((d / 'results').glob('*')))}개")


def log_pipeline():
    """파이프라인 검증(03) — 모델 성능이 아니라 도구가 맞게 돌았는지."""
    use_experiment("03-pipeline")
    deg, marker = OUT / "deg" / "summary.csv", OUT / "deg" / "marker_check.csv"
    if marker.exists():
        mk = pd.read_csv(marker)
        sig = mk[mk.fdr.notna() & (mk.fdr < 0.05)]
        with mlflow.start_run(run_name="deg_marker_check"):
            mlflow.log_metrics({"n_significant_target": len(sig),
                                "n_agree": int(sig.agrees.sum()),
                                "agree_rate": round(float(sig.agrees.mean()), 3) if len(sig) else 0.0})
            mlflow.set_tags({"track": "F", "commit": COMMIT,
                             "verdict": "표적 유전자 검증 — 파이프라인이 맞게 돌았는지"})
            for f in (deg, marker):
                if f.exists():
                    mlflow.log_artifact(str(f), "deg")
            print(f"  deg_marker_check: 표적 {len(sig)}개 중 {int(sig.agrees.sum())}개 일치")
    dec = OUT / "decon" / "summary.csv"
    if dec.exists():
        d = pd.read_csv(dec)
        t = d[~d.is_calibration]
        with mlflow.start_run(run_name="deconvolution"):
            mlflow.log_metrics({"mae_raw": round(float(t.mae_raw.mean()), 4),
                                "mae_calibrated": round(float(t.mae_cal.mean()), 4),
                                "mae_baseline": round(float(t.mae_base.mean()), 4),
                                "r_raw": round(float(t.r_raw.mean()), 3),
                                "n_condition": len(t),
                                "n_beat_baseline": int((t.mae_raw < t.mae_base).sum())})
            mlflow.set_tags({"track": "F", "commit": COMMIT, "status": "실패",
                             "verdict": "기준선(대조군 그대로)을 못 이김 — 조성 추정에 쓸 수 없음"})
            mlflow.log_artifact(str(dec), "decon")
            print(f"  deconvolution: MAE {t.mae_raw.mean():.4f} vs 기준선 {t.mae_base.mean():.4f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rebuild", action="store_true", help="기존 run 을 지우고 다시 넣는다")
    a = ap.parse_args()
    STORE.mkdir(parents=True, exist_ok=True)
    mlflow.set_tracking_uri(f"sqlite:///{STORE / 'mlflow.db'}")
    mlflow.set_registry_uri(f"sqlite:///{STORE / 'mlflow.db'}")

    if a.rebuild:
        c = mlflow.MlflowClient()
        for name in EXPERIMENTS:
            exp = c.get_experiment_by_name(name)
            if exp:
                for r in c.search_runs([exp.experiment_id], run_view_type=3):
                    c.delete_run(r.info.run_id)
                print(f"{name}: 기존 run 삭제")

    print("01-baseline")
    for d in sorted(IMPROVE.glob("T00*")):
        log_trial(d, "01-baseline")
    print("02-improve")
    others = [d for d in sorted(IMPROVE.glob("T*")) if not d.name.startswith("T00")]
    for d in others:
        log_trial(d, "02-improve")
    if not others:
        print("  (아직 Trial 없음)")
    print("03-pipeline")
    log_pipeline()
    print(f"\n저장소: {STORE / 'mlflow.db'}")
    print("보기: uv run --no-project --with mlflow mlflow ui "
          f"--backend-store-uri sqlite:///{STORE / 'mlflow.db'} --port 5050")


if __name__ == "__main__":
    main()
