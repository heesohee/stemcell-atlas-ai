# stemcell-ml research — 탐색 분석

트랙 설계는 [docs/design.md](../docs/design.md), 데이터 목록은 [catalog/](../catalog/).
처음 보는 사람용 한 장 요약: `docs/줄기세포ML_쉽게보기_내부용_261130_v0.1.pdf` ([만드는 법](../docs/README.md)).
지금 진행: **트랙 F — 배양 조건(성장인자) → 오가노이드 세포 구성**.
당초 계획은 'bulk로 조성을 추정하고 짝 scRNA로 검증'이었으나, [디컨볼루션이 기준선을 못 이겨](analysis/decon/README.md)
**bulk는 조건 반응 시그니처에, 조성 라벨은 scRNA에서 직접** 가져오는 쪽으로 바꿨다.

`main/`은 아직 없다. research에서 방법이 가다듬어지면 그때 만든다.

## 원칙

- 경로는 `paths.py` 하나로 잡는다 (스크립트마다 `parents[N]`으로 루트를 계산하지 않음).
- 입력은 저장소 루트 `.input/` (또는 `STEMCELL_INPUT`), 산출물은 `research/.output/` — 둘 다 git 제외.
- 데이터셋은 카탈로그 `id`로만 가리킨다 (`LIV-01`). GSE 번호를 코드에 흩어 두지 않는다.
- 평가는 `config.yaml cv.group_by` 단위로 나눈다 — 같은 연구 · 분화 풀 · 클론이 학습과 평가에 나뉘면 누수.
- 성능 개선 시도는 `improve/Txx_<이름>/`에 사전 등록 후 실행하고, 실패도 남긴다 (`improve/README.md`).

## 구조

```
research/
├─ paths.py · config.yaml · run_all.sh · requirements.txt
├─ dataset/
│   ├─ raw/      fetch.sh · build_expr.py · build_conditions.py(초안) · build_pathway.py(성분→경로 delta 유도)
│   └─ eda/      데이터셋별 탐색 · QC
├─ analysis/
│   ├─ deg/      조건별 DEG (성장인자 제거 · 용량 효과)
│   └─ decon/    scRNA 참조로 bulk 세포 구성 추정 → 짝 scRNA 실측과 비교
├─ features/     조건 반응 시그니처 · 줄기세포성 점수
├─ viewer/       단계 산출물 → 단일 HTML
├─ modeling/     dataset.py(라벨 조립) · evaluate.py(지표 · 기준선 · 하한) · cases/
├─ improve/      성능 개선 시도(Trial) — T00 이 기준선
├─ tracking/     log_mlflow.py (저장된 결과만 읽어 MLflow 로)
└─ .output/      산출물 (git 제외)
```

실행 순서: `dataset → eda → deg → decon → features → modeling → viewer` (`run_all.sh`).

## 조건 큐레이션 (이 프로젝트의 핵심)

공개 데이터는 성장인자를 하나씩 바꾸기보다 **배지 이름 · 배양 형식 · 시간**을 바꾼다. 그래서 조건을 손으로 정리해야 한다.
`catalog/conditions.csv`가 그 결과이고, 두 가지 규칙으로 적는다.

1. **경로 수준** — 간의 Wnt3a 제거와 심장의 CHIR 투여가 같은 `d_wnt` 축에 오도록. 조직을 가로지르는 비교가 가능해진다.
2. **대조군 대비 변화(delta)** — 조건의 경로 상태에서 그 연구 대조군의 상태를 뺀다.

**delta는 손으로 적지 않고 유도한다.** 사람이 적는 것은 "그 배지에 무엇이 들었나"(`catalog/media.csv`)와
"그 성분이 어느 경로를 어느 방향으로 건드리나"(`catalog/pathway_map.csv`) 두 가지 사실뿐이고,
`dataset/raw/build_pathway.py`가 delta를 계산한다.
부호는 분자가 아니라 **경로 활성** 기준이라 Noggin(BMP 억제제) 제거가 `d_bmp = +1`로 자동으로 나온다.

처음엔 delta를 손으로 적었다가 두 번 틀렸다 — 배지 두 개가 같은 벡터로 뭉개졌고(BI와 EB),
CHIR가 들었다고 Wnt +1로 적은 것이 반대였다. 둘 다 **기본 배지 조성을 몰라서** 생긴 일이라,
논문 Methods·Table S1·Fig 1e에서 성분표를 받아 오는 쪽으로 바꿨다.

## 진행 현황

| 단계 | 상태 |
|---|---|
| 카탈로그 108개 (조직 × 출처) · accession 검증 | 완료 2026-11-30 |
| 트랙 F 데이터 내려받기 (LIV-01 · LIV-03 · STO-01 · STO-02 · LUN-06, 150MB) | 완료 2026-11-30 |
| 조건 큐레이션 (LIV-01 11 · STO-01 26 샘플) | 완료 2026-11-30 |
| 발현행렬 (LIV-01 · STO-01 생쥐/사람 3개, 37 샘플) | 완료 2026-11-30 |
| EDA · 경로 인코딩 검증 → [dataset/eda/README.md](dataset/eda/README.md) | 완료 2026-11-30 |
| 조건별 DEG (limma, 15개 대조) → [analysis/deg/README.md](analysis/deg/README.md) | 완료 2026-11-30 |
| 디컨볼루션 (STO-02 scRNA → STO-01 bulk) → [analysis/decon/README.md](analysis/decon/README.md) | 완료 2026-11-30 — **실패**(기준선 미달), 설계 수정 |
| **T00 기준선 사전 등록 · 측정** → [improve/T00_baseline/](improve/T00_baseline/) | 완료 2026-11-30 — T00 MAE **0.0568**, 하한 0.0100, 성공선 0.0483 |
| MLflow 로 결과 관리 → `tracking/log_mlflow.py` | 완료 2026-11-30 — 실험 3개(01-baseline · 02-improve · 03-pipeline) |
| **경로 인코딩 재구축** (논문 성분표 → delta 유도) | 완료 2026-11-30 — 축퇴 2쌍 → **0쌍**, 하한 0.0100 → **0.0000** |
| 전처리 — 세포 유형 어휘 · 추상 class 타겟 · 배양 일수 특징 | 완료 2026-11-30 |
| 주석 스크립트 조직 무관하게 일반화 (10x h5 · dense txt) | 완료 2026-11-30 |
| 조성 라벨 — LUN-17(폐) · HRT-06(심장 35조건) · LUN-06(폐 형식) | 완료 2026-11-30 — 조건 8 → **54개**, 연구 1 → **4개**, 조직 1 → **3개** |
| F3 모델 Trial (T01~) | **시작 가능** — 최소 자료 충족(조건 54/30 · 연구 4/4) |

## 타겟 두 가지

| 타겟 | 내용 | 쓰임 |
|---|---|---|
| `class` (기본) | 추상 class 비율 (stem_progenitor · proliferating · transitional · differentiated) | **조직을 섞어** 학습 |
| `composition` | 조직별 세포 유형 비율 | 조직 안에서 계통까지 |

```bash
python3 research/modeling/dataset.py class        # 라벨 조립
python3 research/improve/T00_baseline/run.py class
```

두 타겟의 MAE는 **칸 수가 달라 서로 비교하면 안 된다**(class 4~5칸 vs composition 8칸).
각자의 T00 기준선과만 비교한다.

## MLflow

```bash
uv run --no-project --with mlflow --with pandas python research/tracking/log_mlflow.py --rebuild
uv run --no-project --with mlflow mlflow ui \
  --backend-store-uri sqlite:///research/.output/mlflow/mlflow.db --port 5050   # http://127.0.0.1:5050
```

저장된 결과 파일만 읽는다(다시 계산하지 않음). 저장소는 `research/.output/mlflow/`라 git에서 빠진다.
