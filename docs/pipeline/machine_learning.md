# 05. Machine Learning

라벨을 조립하고, 기준선을 재고, Trial 을 하나씩 돌린다.

| 폴더 | 내용 |
|---|---|
| [`src/ml/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/ml) | `dataset.py` 라벨 조립 · `evaluate.py` 지표와 기준선 |
| [`experiments/`](../../experiments/README.md) | Trial 하나당 폴더 하나 (사전 등록 README + run.py + results) |
| [`src/tracking/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/tracking) | MLflow 기록 |

## 지금 상태

| | 값 |
|---|---|
| 조건 | **54** (평가 49) |
| 독립 연구 | **4** (위 · 폐 2 · 심장) |
| 특징 | **23** (경로 16 + 일수 1 + 배양 형식 5 + 노출 1) |
| 구분 불가 쌍 | **0** |
| T00 기준선 | **MAE 0.1442** (B1 전체 평균) |
| 성공선 (−15%) | **0.1226** |
| 달성 가능한 하한 | **0.0000** |

> ⚠ **2026-12-09: T01 보류.** 생쥐 주석이 포화돼 있다(EB 가 pit 0.996, unassigned 1.5%).
> 이 상태로 학습하면 "분화 = pit" 을 외운다. [T00 README](../../experiments/T00_baseline/README.md) 참고.

## 규칙 (모든 Trial 공통)

- **사전 등록** — 실행 전에 가설·방법·비교 기준·성공 기준을 Trial README 에 적는다.
  결과를 본 뒤 기준을 바꾸지 않는다.
- **같은 평가** — `config.yaml` 의 `cv.group_by` 단위로 나눈다. 선별·튜닝·임계값은 fold 안에서만.
- **외부 검증셋은 잠가 둔다** — 마지막에 고른 후보 하나에만 한 번 적용한다.
- **최소 자료** — 조건 30 · 독립 연구 4 를 못 채우면 성능 수치를 결론으로 쓰지 않는다.
- **전부 보고** — 실패한 Trial 도 결과와 판단을 남긴다.

## 성공 기준 (셋 다 만족해야 T00 을 대체한다)

1. MAE 가 T00 보다 **15% 이상** 낮다
2. 평가 조건의 **과반**에서 T00 이상이다
3. 라벨 순열 1,000회에서 **p < 0.05**

## Trial 목록

| Trial | 내용 | 상태 |
|---|---|---|
| [T00](../../experiments/T00_baseline/README.md) | 기준선 — 조건 벡터 → 세포 구성 | 완료 · **0.1442** |
| T01 | 첫 모델 — 대조군 대비 조성 변화(Δ) 예측 | **보류** — 라벨 포화 먼저 |
| T02 | LOMO — 경로 좌표가 분자를 넘어 일반화되나 | 계획 |

## 실행

```bash
./workflows/run_all.sh modeling
```

MLflow 로 보내기:

```bash
uv run --no-project --with mlflow --with pandas python src/tracking/log_mlflow.py --rebuild
```

MLflow UI:

```bash
uv run --no-project --with mlflow mlflow ui --backend-store-uri sqlite:///results/mlflow/mlflow.db --port 5050
```
