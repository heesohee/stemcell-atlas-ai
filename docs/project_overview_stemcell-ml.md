> 이 문서는 `stemcell-ml` 시절의 개요다. 현재 저장소 전체 설명은 루트 [README.md](../README.md) 를 본다.

# Transcriptomic Landscape and Machine Learning-Based Prediction of Stem Cell Differentiation

공개 줄기세포 전사체 데이터로 **분화 상태의 지형을 그리고, 분화 결과를 예측하는** 연구.

| | |
|---|---|
| 데이터 카탈로그 | **108개** (14개 조직, accession 전수 조회 확인) |
| 내려받아 분석 중 | 7개 |
| 조성 라벨 확보 | 4개 연구 · **54조건** |
| 현재 기준선 | T00 **MAE 0.1442** (성공선 0.1226) — ⚠ 주석 포화 확인 중 |
| 추적 | MLflow (`01-baseline` · `02-improve` · `03-pipeline`) |

---

## 1. 파이프라인 — 폴더가 곧 단계다

```
01. Data Discovery          GEO · SRA · ArrayExpress · CELLxGENE
            ↓
02. Dataset Dashboard       Metadata · EDA · Data Catalog
            ↓
03. Transcriptomics         Bulk RNA-seq / scRNA-seq
            ↓
04. Biological Integration  Pathway · Trajectory · Gene Signature
            ↓
05. Machine Learning        Classification · Regression · Embedding
            ↓
06. Model Interpretation    SHAP · Biomarker · External Validation
            ↓
07. Research Portal         Interactive Dashboard · Research Report
```

| 폴더 | 하는 일 | 주요 파일 |
|---|---|---|
| [`src/ingestion/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/ingestion) | 데이터 찾기·accession 검증·내려받기 | `verify.py` · `fetch.sh` |
| [`dashboard/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/dashboard) | 카탈로그(SSOT) · 큐레이션 · EDA · 대시보드 | `catalog/*.csv` · `app/` · `eda/` |
| [`src/bulk/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/bulk) | DEG · scRNA 주석 · 디컨볼루션 | `deg/` · `decon/` |
| [`src/pathway/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/pathway) | 경로 좌표 유도 · 시그니처 | `pathway/` · `signatures/` |
| [`src/ml/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/ml) | 라벨 조립 · 기준선 · Trial · MLflow | `modeling/` · `improve/` · `tracking/` |
| [`docs/pipeline/`](pipeline/ingestion.md) | SHAP · 바이오마커 · 외부 검증 | (계획) |
| [`docs/`](README.md) | 설계 문서 · 한 장 보고서 · 결과 포털 | `docs/` · `viewer/` |

루트에는 단계를 가로지르는 것만 둔다 — `paths.py`(공통 경로) · `config.yaml`(주분석 정의) ·
`workflows/run_all.sh`(전체 재실행) · `requirements.txt`.

---

## 2. 세부 연구 7개

메인 주제를 이 7개로 나눠 각각 분석한다. 전부 같은 카탈로그와 같은 평가 규칙을 쓴다.

| | 연구 주제 | 분석 방법 | ML 확장 | 단계 |
|---|---|---|---|---|
| **S1** | 줄기세포 분화 단계 예측 | DEG · pseudotime | Classification | 03 → 05 |
| **S2** | Stemness 정량화 | Gene signature · pathway | Regression | 04 → 05 |
| **S3** | 세포 운명 결정 인자 발굴 | GRN · trajectory | Feature selection | 04 → 06 |
| **S4** | iPSC와 ESC의 특성 비교 | DEG · clustering | Classification | 03 → 05 |
| **S5** | 분화 과정의 전사체 변화 | Time-series analysis | Temporal modeling | 03 → 05 |
| **S6** | 조직별 줄기세포 이질성 | scRNA-seq integration | Representation learning | 03 → 05 |
| **S7** | 미분화 세포 탐지 | Cell annotation | Anomaly detection | 03 → 06 |

각 연구의 범위·데이터·가설은 `config.yaml` (지금은 없다) 의 `studies:` 에 적는다.
**실행 전에** 적고, 결과를 본 뒤 바꾸지 않는다.

S7(미분화 세포 탐지)은 세포치료 품질관리와 직결된다 — 잔존 미분화 세포는 기형종 위험 때문에
출하 판정의 핵심 항목이다.

---

## 3. 지금까지 한 것

**진행 중인 축은 S1·S2** 이고, 그 안에서 "배양 조건 → 세포 구성"을 먼저 끝까지 밀었다.

- 공개 데이터 **108개** 카탈로그 — accession 을 전부 직접 조회해 확인
- 배지 성분을 논문에서 받아적어 **신호 경로 좌표**로 바꿈 (손으로 적지 않고 유도)
- DEG 파이프라인 교과서 표적으로 검증 (Wnt 17/17 · BMP 23/23)
- scRNA 주석으로 **조성 라벨 54조건** 확보 (위 · 폐 · 심장)
- 사전 등록한 기준선 **T00 = 0.1442** · 성공선 0.1226 · 달성 가능한 하한 0.0000

**접은 것**: bulk 디컨볼루션으로 조성을 추정하는 길(F2). 추정 오차가 재려는 변화량보다
2.4배 커서 "대조군과 같다고 찍기"를 못 이겼다 → [`docs/analysis/decon.md`](analysis/decon.md)

자세한 설계는 [`docs/design.md`](design.md),
한 장 요약은 같은 폴더의 PDF.

---

## 4. 실행

```bash
pip install -r requirements.txt
```

```bash
bash src/ingestion/fetch.sh --size f_bulk
```

```bash
./workflows/run_all.sh all
```

대시보드:

```bash
cd dashboard && uvicorn app:app --reload --port 8010
```

서버 없이 전달할 단일 HTML:

```bash
python3 dashboard/build_snapshot.py
```

---

## 5. 운영 규칙

- **사전 등록** — Trial 은 가설·지표·비교 기준·성공 기준을 실행 전에 README 에 적는다.
- **큐레이션은 SSOT** — `data/metadata/*.csv` 는 사람이 논문을 보고 적은 값이다.
  스크립트가 덮어쓰지 않고, **분석 결과를 보고 되채우지 않는다**(순환 논증).
- **평가 단위** — `config.yaml` 의 `cv.group_by`. 트랙 F 는 연구(study) 단위 leave-one-study-out.
- **실패도 남긴다** — 접은 가설과 틀린 판단을 지우지 않는다.
- **`data/` 과 `results/` 은 git 에 올리지 않는다** — 스크립트로 재생성한다.
