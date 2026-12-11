# StemCell Atlas AI

> 연구 · 분석 엔진 — **From Transcriptomes to Cell Fate.**
>
> 데이터셋 **108**건 · 조성 라벨 **4연구 54조건** · 전제 검증 **3/3 통과** · 학습된 모델 **없음**

줄기세포 공개 데이터를 표준화하고, Bulk RNA-seq 과 scRNA-seq 을 분석하고,
분화 상태를 예측하고, 그 결과를 계약에 맞는 산출물로 내보낸다.

**웹 서비스는 여기서 만들지 않는다.** 내부 분석 검증용 시각화만 둔다
([ADR-005](https://github.com/heesohee/stemcell-atlas-ecosystem/blob/main/docs/adr/ADR-005-separation-of-analysis-and-visualization.md)).

---

## 저장소 셋 중 하나

| 저장소 | 역할 |
|---|---|
| [stemcell-atlas-ecosystem](https://github.com/heesohee/stemcell-atlas-ecosystem) | **공통 설계 · 표준 · Data Contract · ADR** |
| **stemcell-atlas-ai** (여기) | 연구 · 분석 엔진 |
| [stemcell-atlas-explorer](https://github.com/heesohee/stemcell-atlas-explorer) | Cell Atlas 웹 서비스 |

**공통 표준은 ecosystem 에만 정의한다.** 이 README 는 그것을 참조하고, 여기서 다시 정의하지 않는다.

| 알고 싶은 것 | 보는 곳 |
|---|---|
| 전체 시스템 흐름 · 저장소 경계 | [시스템 아키텍처](https://github.com/heesohee/stemcell-atlas-ecosystem/blob/main/docs/architecture/system_architecture.md) |
| 메타데이터 엔티티 · 검증 규칙 | [데이터 아키텍처](https://github.com/heesohee/stemcell-atlas-ecosystem/blob/main/docs/architecture/data_architecture.md) |
| 온톨로지 · KB 논리 모델 | [Knowledge 아키텍처](https://github.com/heesohee/stemcell-atlas-ecosystem/blob/main/docs/architecture/knowledge_architecture.md) |
| MLflow 기록 항목 · 승격 규칙 | [MLOps 아키텍처](https://github.com/heesohee/stemcell-atlas-ecosystem/blob/main/docs/architecture/mlops_architecture.md) |
| 산출물 명세 | [Data Contract](https://github.com/heesohee/stemcell-atlas-ecosystem/blob/main/contracts/DATA_CONTRACT.md) |
| 연구 질문 · 평가 설계 | [연구 계획](https://github.com/heesohee/stemcell-atlas-ecosystem/blob/main/docs/research/research_plan.md) |
| 단계별 계획 | [ROADMAP](https://github.com/heesohee/stemcell-atlas-ecosystem/blob/main/ROADMAP.md) |

---

## 현재 상태 (2026-12-10)

| | |
|---|---|
| 데이터셋 카탈로그 | **108개** (14개 조직, accession 전수 조회 확인) |
| 내려받아 분석 중 | 7개 |
| 조건 큐레이션 | 5개 데이터셋 · 86 샘플 |
| 조성 라벨 | **4개 연구 · 54조건** (위 · 폐 · 심장) |
| 경로 특징 | 23개 — 54조건 전부 구분됨 (축퇴 0쌍) |
| Bulk DEG | limma-voom / 분위수정규화 |
| 기준선 | T00 측정 완료 |
| **학습된 모델** | **없음** |
| **Knowledge Base** | **없음** — 마커 · 경로 매핑 CSV 2개뿐 |

### 기준선 (사전 등록, 2026-12-09 재현)

| 타겟 | T00 | 성공선 (−15%) |
|---|---|---|
| class (전체) | **0.1442** | 0.1226 |
| composition STO | 0.1485 | 0.1262 |
| composition LUN | 0.1075 | 0.0914 |
| composition HRT | 0.1224 | 0.1040 |

> ⚠ **T01 보류.** scRNA 주석이 포화돼 있다 — 생쥐 EB 조건에서 pit 0.996, unassigned 1.5%
> (사람은 13.1%). `MIN_SCORE = 0.0` 탓에 최고 z-점수가 0만 넘으면 무조건 배정된다.
> **0.996 은 생물학이 아니라 argmax 포화다.** 이 라벨로 학습하면 "분화 = pit" 을 외운다.
> 경위와 해결 계획: [experiments/T00_baseline/README.md](experiments/T00_baseline/README.md)

---

## 구조

```text
stemcell-atlas-ai/
├── pyproject.toml            # 저장소 루트 표식
├── src/paths.py              # 모든 경로의 단일 출처
├── configs/analysis.yaml     # 주분석 정의 · 세부 연구 S1–S7 등록
├── workflows/run_all.sh      # 전체 재현
│
├── data/
│   ├── metadata/             # datasets · conditions · media  ← 사람이 논문 보고 적는다 (SSOT)
│   ├── manifests/            # 출처 · checksum (미구현)
│   ├── raw/ · processed/     # Git 제외
├── knowledge_base/
│   ├── mappings/             # pathway_map.csv  성분 → 경로 · 부호
│   └── relations/            # celltype_markers.csv  조직별 마커 · 추상 class
│
├── src/
│   ├── ingestion/            # accession 검증 · 내려받기
│   ├── preprocessing/        # 원본 → 표준 형식 · EDA
│   ├── bulk/                 # DEG (limma)
│   ├── singlecell/           # scRNA 주석
│   ├── integration/          # 디컨볼루션
│   ├── pathway/              # 배지 성분 → 경로 delta 유도
│   ├── ml/                   # 라벨 조립 · 지표와 기준선
│   ├── tracking/             # MLflow
│   ├── knowledge/ harmonization/ trajectory/ visualization/   # 자리만
│
├── experiments/              # Trial 하나당 폴더 하나 (사전 등록)
├── results/                  # 모든 산출물, Git 제외
├── dashboard/                # 내부 검증용 FastAPI — 배포하지 않는다
└── docs/                     # 단계별 설명 · 분석 기록
```

경로는 **`src/paths.py` 한 곳**에서만 정의한다. 스크립트는 상위로 올라가며 `pyproject.toml` 을
찾아 루트를 정하고 `<루트>/src` 를 import 경로에 넣으므로, 파일을 옮겨도 import 가 깨지지 않는다.

### 무엇이 Git 에 들어가는가

| | Git | 다시 만들 수 있나 |
|---|---|---|
| `data/metadata/` · `knowledge_base/` | ✅ | **아니오 — 사람이 만든다** |
| `data/raw` · `data/processed` · `results/` | ❌ | 예 |
| `experiments/*/results/` | ✅ | 예 (하지만 기록으로 남긴다) |

---

## 실행

```bash
bash workflows/run_all.sh all
```

```bash
bash workflows/run_all.sh decon
```

**보고할 수치는 `all` 을 한 번 돌린 직후의 것만 쓴다.** 단계를 건너뛰면 오래된 중간 산출물을
읽을 수 있다 — 2026-12-09 에 실제로 겪었고, 기준선이 조용히 달라져 있었다.

내부 대시보드:

```bash
uvicorn app:app --reload --port 8010 --app-dir dashboard
```

---

## 핵심 설계 두 가지

### 경로 delta 는 손으로 적지 않고 유도한다

```
경로 상태 = Σ (배지 성분의 효과)
delta      = 조건의 상태 − 그 연구 대조군의 상태
```

`media.csv`(성분) + `pathway_map.csv`(성분→경로·부호)에서 **계산한다.**
부호는 분자의 존재가 아니라 **경로 활성**을 뜻한다 — Noggin 을 빼면 `d_bmp +1` 이다.

손으로 적었을 때 배지 두 개가 같은 벡터로 뭉개지고 부호가 뒤집히는 일이 있었다.

### 추상 class 축

조직마다 세포 유형 이름이 다르므로 그 위에 한 겹을 둔다 —
`stem_progenitor` · `proliferating` · `transitional` · `differentiated`.
**조직을 가로질러 비교 가능한 유일한 목표 변수다.**

---

## 규칙

1. **큐레이션은 논문만 보고 적는다.** 분석 결과를 보고 되돌려 고치면 순환논증이 된다.
2. **Trial 은 사전 등록한다.** 돌리기 전에 가설 · 지표 · 기준선 · 성공 기준을 적고,
   결과를 본 뒤 바꾸지 않는다. **실패한 Trial 도 지우지 않는다.**
3. **기준선 없는 성능 수치는 보고하지 않는다.**
4. 분할은 **study · donor · cell_line 단위.** 샘플 단위 분할 금지.
5. 검증되지 않은 데이터셋 · 지표 · 생물학적 근거를 임의로 만들지 않는다.
6. 문서는 한글, 코드와 이름은 영어.

---

## 세부 연구

| | 주제 | ML | 상태 |
|---|---|---|---|
| S1 | 줄기세포 분화 단계 예측 | Classification | 기준선 측정됨 |
| S2 | Stemness 정량화 | Regression | 계획 |
| S3 | 세포 운명 결정 인자 발굴 | Feature selection | 계획 |
| S4 | iPSC 와 ESC 의 특성 비교 | Classification | 계획 |
| S5 | 분화 과정의 전사체 변화 | Temporal modeling | 계획 |
| S6 | 조직별 줄기세포 이질성 | Representation learning | 계획 |
| S7 | 미분화 세포 탐지 | Anomaly detection | 계획 |

`configs/analysis.yaml` 의 `studies:` 에 등록돼 있다.
설계 근거는 [연구 계획](https://github.com/heesohee/stemcell-atlas-ecosystem/blob/main/docs/research/research_plan.md).

---

## 라이선스

MIT. 외부 데이터와 온톨로지는 각자의 라이선스를 따른다.
