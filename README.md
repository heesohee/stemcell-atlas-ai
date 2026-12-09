# StemCell Atlas AI

> 줄기세포 전사체 분석, 인터랙티브 데이터 탐색 및 머신러닝 기반 세포 운명 예측을 위한 재현 가능한 연구 플랫폼

**현재 상태:** 개발 단계(정식 릴리스 이전). 학습된 모델은 아직 없습니다.

| | |
|---|---|
| 데이터 카탈로그 | **108개** (14개 조직, accession 전수 조회 확인) |
| 내려받아 분석 중 | 7개 |
| 조성 라벨 확보 | 4개 연구 · **54조건** (위 · 폐 · 심장) |
| 기준선 | T00 **MAE 0.1442** (성공선 0.1226) |
| 대시보드 | 동작 — `02_dataset_dashboard/app` |

> ⚠ **2026-12-09: 모델 Trial(T01) 보류.** 저장소를 재구성하며 전 단계를 깨끗하게 다시 돌렸더니
> 기록돼 있던 기준선이 재현되지 않았습니다. 원인은 ① 오래된 중간 산출물 캐시 ② **생쥐 scRNA 주석 포화**
> (`MIN_SCORE=0.0` 탓에 EB 가 pit 0.996, unassigned 1.5%). 라벨을 고치기 전에는 모델을 돌리지 않습니다 —
> [T00 README](05_machine_learning/improve/T00_baseline/README.md) 참고.

## 1. 프로젝트 개요

StemCell Atlas AI는 Bulk RNA-seq, 단일세포 RNA-seq(scRNA-seq), 생물학적 해석 및 머신러닝을 하나의 연구 워크플로로 통합하는 것을 목표로 합니다. 인터랙티브 대시보드를 통해 데이터셋 메타데이터, 품질관리 지표, 유전자 발현 프로파일, 세포 상태 및 모델 평가 결과를 탐색할 수 있도록 구성합니다.

초기 연구 범위는 인간 유도만능줄기세포(iPSC)의 분화 과정으로 설정하며, 향후 다른 줄기세포 유형 및 분화 계통으로 확장할 수 있습니다.

## 2. 연구 목표

- 공개 줄기세포 전사체 데이터셋의 검색 및 버전 관리가 가능한 카탈로그 구축
- Bulk RNA-seq 및 scRNA-seq을 이용한 분화 과정의 전사체 변화 분석
- 세포 이질성, 분화 궤적 및 유전자 조절 시그니처 탐색
- 분화 상태 예측 모델 개발 및 성능 비교
- 바이오마커 후보 발굴과 생물학적 관련성 및 연구 간 일반화 가능성 평가
- 재현 가능한 분석 워크플로, 인터랙티브 시각화 및 투명한 연구 문서 제공

### 주요 연구 질문

| 연구 질문 | 분석 접근법 |
| --- | --- |
| 분화 과정에서 유전자 발현은 어떻게 변화하는가? | 차등 발현 분석, 경로 풍부도 분석 |
| 어떤 세포 집단과 전이 상태가 나타나는가? | 클러스터링, 세포 유형 주석, 궤적 추론 |
| 발현 프로파일을 기반으로 분화 상태를 예측할 수 있는가? | 지도학습 분류 |
| 줄기세포성(Stemness)과 관련된 분자 시그니처는 무엇인가? | 유전자 집합 점수화, 특성 선택 |
| 시그니처가 다른 연구와 데이터 유형에서도 재현되는가? | Pseudobulk 비교, 외부 검증 |

## 3. 연구 아키텍처

```mermaid
flowchart TD
    A[공개 데이터 탐색] --> B[메타데이터 카탈로그 및 대시보드]
    B --> C[데이터 수집 및 품질관리]
    C --> D[Bulk RNA-seq 분석]
    C --> E[scRNA-seq 분석]
    D --> F[생물학적 통합 분석]
    E --> F
    F --> G[머신러닝 및 성능 평가]
    G --> H[모델 해석 및 외부 검증]
    H --> I[연구보고서 및 인터랙티브 결과]
    D --> I
    E --> I
```

분석 엔진과 대시보드는 분리합니다. 분석 워크플로에서 버전 관리된 결과물을 생성하고, 대시보드는 사용자 탐색 중 고비용 분석을 직접 수행하는 대신 해당 결과물을 불러옵니다.

## 4. 데이터 출처 및 관리

| 데이터베이스 | 활용 목적 |
| --- | --- |
| [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/) | 공개 발현 데이터셋 및 연구 메타데이터 |
| [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra) | 원시 시퀀싱 리드 |
| [CELLxGENE](https://cellxgene.cziscience.com/) | 큐레이션된 단일세포 데이터셋 |
| [Expression Atlas](https://www.ebi.ac.uk/gxa/home) | 발현 프로파일 및 비교 탐색 |
| [Stemformatics](https://www.stemformatics.org/) | 줄기세포 특화 발현 데이터 |

초기에는 처리된 count matrix와 AnnData/H5AD 파일을 활용합니다. 원시 리드 재분석은 향후 선택적으로 확장합니다.

### 데이터셋 메타데이터 스키마

| 필드 | 설명 |
| --- | --- |
| `dataset_id`, `accession` | 내부 식별자 및 원본 accession |
| `study_id`, `publication` | 연구 출처 및 논문 정보 |
| `species`, `stem_cell_type` | 생물종 및 줄기세포 유형 |
| `lineage`, `differentiation_stage`, `timepoint` | 분화 계통, 단계 및 채취 시점 |
| `assay`, `platform` | 시퀀싱 분석 유형 및 플랫폼 |
| `sample_id`, `donor_id`, `cell_line_id`, `batch_id` | 실험 설계 및 검증을 위한 표본 수준 식별자 |
| `n_samples`, `n_cells` | 해당되는 경우 표본 및 세포 수 |
| `source_url`, `data_version`, `checksum` | 데이터 수집 및 재현성 정보 |
| `license`, `access_status`, `qc_status` | 이용 조건, 접근 및 품질관리 상태 |

데이터셋 수준과 표본 수준 테이블을 분리하고, 원본 라벨과 표준화 라벨을 별도로 관리합니다. 확인되지 않은 메타데이터는 근거 없이 추정하지 않고 결측값으로 명시합니다.

대용량 행렬, FASTQ, H5AD 및 모델 가중치는 Git 외부에 보관합니다. 저장소에는 manifest, 다운로드 스크립트, checksum, 설정 파일 및 소규모 결과물을 관리합니다. 각 데이터 출처의 라이선스와 접근 제한을 준수합니다.

## 5. 인터랙티브 대시보드

| 페이지 | 구현 예정 기능 |
| --- | --- |
| Overview | 데이터셋 범위, 표본 수, 세포 수, 연구 진행 상태 |
| Dataset Explorer | 분석 유형, 생물종, 분화 계통, 단계, accession 검색 및 필터링 |
| Quality Control | 표본 및 세포 QC 요약, 제외 결정 |
| Bulk RNA-seq | PCA, 표본 상관관계, Volcano plot, Heatmap, DEG 테이블 |
| Single Cell | UMAP, 세포 주석, 마커 발현, 세포 구성비 |
| Cell Fate Explorer | 분화 궤적 및 Pseudotime |
| Gene Signature Explorer | Stemness 시그니처, 경로 점수, 마커 후보 |
| ML Models | 모델 비교, 혼동행렬, 특성 중요도, 검증 결과 |

첫 번째 릴리스는 메타데이터 카탈로그와 Dataset Explorer에 집중합니다. 모든 표시 수치는 원본 데이터로 추적 가능해야 하며, 합성 예시 데이터는 명확히 구분합니다.

## 6. 분석 워크플로

| 단계 | 분석 방법 | 후보 도구 |
| --- | --- | --- |
| 데이터 수집 | 메타데이터 파싱, 발현 행렬 수집 | GEOparse, CELLxGENE Census |
| 품질관리 | 표본 QC, 세포 필터링, Doublet 탐지 | Scanpy, Scrublet; 원시 리드는 FastQC/MultiQC |
| Bulk RNA-seq | 정규화, PCA, 차등 발현 분석 | DESeq2, edgeR |
| scRNA-seq | 정규화, HVG, 클러스터링, 주석, UMAP | Scanpy, Seurat |
| 통합 분석 | 배치 효과 평가 및 보정 | Harmony, scVI |
| 기능 분석 | GO, 경로 풍부도 분석, GSEA | GSEApy, clusterProfiler |
| 세포 동역학 | 궤적 추론 및 세포 운명 추정 | Slingshot, CellRank |
| 조절 네트워크 분석 | 유전자 조절 네트워크 후보 탐색 | pySCENIC |
| 데이터 유형 간 분석 | 표본 수준 Pseudobulk, 시그니처 비교 | AnnData, DESeq2, edgeR |

분석 방법은 데이터셋의 실험 설계와 생물학적 반복 표본에 따라 선택합니다. 통합 과정에서 의미 있는 생물학적 변이를 보존해야 합니다. Pseudotime은 실제 경과 시간이나 인과적 분화 계통을 직접 측정하는 값이 아닙니다.

## 7. 머신러닝 전략

### 주요 예측 과제

유전자 발현, 경로 점수 또는 잠재 표현을 기반으로 주석이 부여된 분화 상태를 예측합니다. 모델링 이전에 라벨 체계와 분석 대상 표본의 기준을 정의합니다.

| 우선순위 | 모델 | 목적 |
| --- | --- | --- |
| 1 | Logistic Regression / Elastic Net | 해석 가능한 기준 모델 및 특성 선택 |
| 2 | Random Forest / XGBoost | 비선형 분류 성능 비교 |
| 3 | scVI Embedding + Classifier | 잠재 표현 기반 예측 |
| 4 | Autoencoder / Geneformer / scGPT | 선택적 표현 학습 실험 |

Stemness 회귀에는 타당한 독립적 목표 변수가 필요합니다. 입력 유전자와 동일한 유전자로 계산한 점수는 독립적인 생물학적 참값(Ground Truth)이 아닙니다.

### 평가 및 재현성

- 동일 생물학적 표본의 세포를 무작위 분할하지 않고, 연구 설계에 따라 donor, cell line 또는 study 단위로 학습 및 테스트 데이터 분리
- 학습이 필요한 전처리, 특성 선택, 통합 및 하이퍼파라미터 튜닝은 학습 fold 내부에서 수행하거나 명확히 문서화된 참조 매핑 절차 적용
- 그룹 기반 교차검증 수행 및 가능할 경우 독립 연구 데이터셋으로 외부 테스트
- Macro F1, Balanced Accuracy, 적절한 경우 AUROC, 클래스별 지표 및 혼동행렬 보고
- 랜덤 시드, 소프트웨어 버전, 데이터 버전, 모델 설정 및 데이터 분할 manifest 기록
- 차등 발현 분석에는 표본 수준 Pseudobulk 또는 생물학적 반복을 고려하는 적절한 통계 모델 활용
- 특성 중요도 및 SHAP 결과를 기존 마커와 경로 근거에 비교하고, 연관성을 인과적 발견이 아닌 연구 가설로 해석

## 8. GitHub 저장소 구조(예정)

```text
stemcell-atlas-ai/
├── README.md
├── LICENSE
├── paths.py                      # 공통 경로 (단일 출처)
├── config.yaml                   # 주분석 정의 · 세부 연구(studies) 등록
├── run_all.sh                    # 전체 재실행
├── requirements.txt
│
├── 01_data_discovery/            # GEO · SRA · ArrayExpress · CELLxGENE
│   ├── verify.py                 #   accession 전수 조회
│   └── fetch.sh                  #   .input/raw/<id>/ 로 내려받기
│
├── 02_dataset_dashboard/         # Metadata · EDA · Data Catalog
│   ├── catalog/                  #   *.csv — 사람이 논문 보고 적은 값 (SSOT)
│   ├── build/                    #   원본 → .input/processed/{expr,sc}
│   ├── eda/                      #   데이터셋별 탐색 · QC
│   └── app/                      #   대시보드 (FastAPI + 단일 HTML 스냅샷)
│
├── 03_transcriptomics/           # Bulk RNA-seq / scRNA-seq
│   ├── deg/                      #   limma (count→voom · FPKM→분위수정규화)
│   └── decon/                    #   scRNA 주석 · 디컨볼루션
│
├── 04_biological_integration/    # Pathway · Trajectory · Gene Signature
│   ├── pathway/                  #   배지 성분 → 경로 delta 유도
│   └── signatures/               #   stemness · 조건 반응 시그니처
│
├── 05_machine_learning/          # Classification · Regression · Embedding
│   ├── modeling/                 #   라벨 조립 · 지표와 기준선
│   ├── improve/                  #   Trial 하나당 폴더 하나 (사전 등록)
│   └── tracking/                 #   MLflow
│
├── 06_model_interpretation/      # SHAP · Biomarker · External Validation
│
├── 07_research_portal/           # Interactive Dashboard · Research Report
│   ├── docs/                     #   설계 원문 · 한 장 보고서
│   └── viewer/                   #   산출물 → HTML 보고서
│
├── .input/                       # 내려받은 원본 (Git 제외)
└── .output/                      # 모든 산출물 (Git 제외, 스크립트로 재생성)
```

폴더 번호는 §3 연구 아키텍처의 단계와 1:1로 맞춘다. 루트에는 단계를 가로지르는 것만 둔다.

기능이 늘면 해당 단계 폴더 안에 하위 폴더를 추가한다.

## 9. 기술 스택(예정)

| 구분 | 기술 및 도구 |
| --- | --- |
| 프로그래밍 언어 | Python, R |
| 대시보드 | Streamlit, Plotly |
| 메타데이터 | DuckDB, Parquet |
| 발현 데이터 | AnnData, H5AD, count matrix |
| 전사체 분석 | Scanpy, DESeq2, Seurat |
| 머신러닝 | scikit-learn, XGBoost, PyTorch, scvi-tools |
| 워크플로 자동화 | Snakemake |
| 실험 추적 | MLflow (후속 단계) |
| 데이터 버전 관리 | Manifest, 선택적으로 DVC |
| 실행 환경 | Conda, 선택적으로 Docker |
| CI 및 문서화 | GitHub Actions, MkDocs |

구현을 시작하면 의존성 및 지원 버전을 명시적으로 고정합니다.

## 10. 개발 로드맵

| 릴리스 | 마일스톤 | 예상 일정 |
| --- | --- | --- |
| v0.1.0 | Dataset Explorer | 1–2주차 |
| v0.2.0 | Bulk 및 단일세포 분석 | 2–4주차 |
| v0.3.0 | 생물학적 통합 및 분화 궤적 | 4–5주차 |
| v0.4.0 | 머신러닝 성능 비교 | 5–6주차 |
| v0.5.0 | 모델 해석 및 외부 검증 | 6–8주차 |
| v1.0.0 | 재현 가능한 연구 플랫폼 및 보고서 | 8주차 이후 |

일정은 잠정적이며 데이터셋의 적합성 및 사용 가능한 컴퓨팅 자원에 따라 조정합니다.

### 첫 번째 마일스톤: v0.1.0

- [ ] 저장소 초기화 및 문서 작성
- [ ] 데이터셋 포함·제외 기준 및 주요 연구 질문 정의
- [ ] 인간 iPSC 데이터셋 후보 5–10개 발굴
- [ ] Accession, 메타데이터, 반복 표본, 분화 단계 라벨 및 데이터 이용 조건 검증
- [ ] 데이터셋 및 표본 메타데이터 스키마 구현
- [ ] 메타데이터 수집 및 검증 스크립트 구현
- [ ] DuckDB/Parquet 기반 카탈로그 구축
- [ ] Streamlit 기반 Dataset Explorer 구현
- [ ] 초기 탐색적 데이터 분석(EDA) 노트북 및 기본 테스트 추가

## 11. 초기 데이터셋 선정

검토 대상 accession 후보: [GSE249005](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE249005).

데이터셋을 포함하기 전에 연구 적합성, 실험 설계, 처리된 파일의 제공 여부 및 예측 과제와의 관련성을 검증합니다. 호환 가능한 Bulk RNA-seq 코호트와 독립 검증 코호트는 단순히 accession 확보 여부가 아닌 생물학적 맥락을 기준으로 선정합니다.

## 12. 시작하기

```bash
git clone https://github.com/heesohee/stemcell-atlas-ai.git
cd stemcell-atlas-ai
```

현재 저장소는 기획 단계입니다. 실행 환경 설정, 데이터 다운로드, 워크플로 실행 및 대시보드 구동 방법은 해당 기능이 구현된 이후 문서화합니다.

## 13. 라이선스 및 연구 목적

소프트웨어 라이선스는 선정 이후 `LICENSE` 파일을 참고합니다. 외부 데이터셋, 사전학습 모델 및 외부 자원에는 각각의 이용 조건이 적용됩니다. 본 프로젝트는 탐색적 연구를 목적으로 하며 임상적 의사결정에 사용하기 위한 것이 아닙니다.

## 14. 관리자

GitHub: [heesohee](https://github.com/heesohee)
