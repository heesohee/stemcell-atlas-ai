# StemCell Atlas AI

> 생물학적 지식베이스(KB), 줄기세포 전사체 분석, 머신러닝 및 MLflow 기반 실험·모델 관리를 통합하는 재현 가능한 연구 플랫폼

**현재 상태:** 기획 및 개발 단계(정식 릴리스 이전). 아직 실험 결과 및 학습된 모델은 제공되지 않습니다.

## 1. 프로젝트 개요

StemCell Atlas AI는 Bulk RNA-seq, 단일세포 RNA-seq(scRNA-seq), 생물학적 해석 및 머신러닝을 하나의 연구 워크플로로 통합하는 것을 목표로 합니다. 온톨로지 기반 KB를 데이터 표준화의 기반으로 사용하며, MLflow Tracking과 Model Registry로 실험 및 모델의 이력을 관리합니다. 인터랙티브 대시보드를 통해 데이터셋 메타데이터, 품질관리 지표, 유전자 발현 프로파일, 세포 상태 및 모델 평가 결과를 탐색할 수 있도록 구성합니다.

초기 연구 범위는 인간 유도만능줄기세포(iPSC)의 분화 과정으로 설정하며, 향후 다른 줄기세포 유형 및 분화 계통으로 확장할 수 있습니다.

## 2. 연구 목표

- 생물학적 온톨로지, 유전자 식별자 및 문헌 근거를 연결하는 경량 KB 구축
- MLflow 기반 실험 추적, 모델 버전 관리 및 검증 이력 확보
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
    A[공개 데이터 및 생물학적 지식 탐색] --> B[Knowledge Base 및 메타데이터 스키마]
    B --> C[데이터 수집 및 표준화]
    C --> J[Dataset Explorer 대시보드]
    C --> Q[품질관리]
    Q --> D[Bulk RNA-seq 분석]
    Q --> E[scRNA-seq 분석]
    D --> F[생물학적 통합 분석]
    E --> F
    F --> G[머신러닝 및 성능 평가]
    G --> H[모델 해석 및 외부 검증]
    B --> H
    D -. 실험 기록 .-> M[MLflow Tracking 및 Model Registry]
    E -. 실험 기록 .-> M
    G --> M
    H -. 검증 기록 .-> M
    M --> I[통합 연구 대시보드 및 보고서]
    J --> I
    H --> I
    D --> I
    E --> I
```

분석 엔진과 대시보드는 분리합니다. 분석 워크플로에서 버전 관리된 결과물을 생성하고, 대시보드는 사용자 탐색 중 고비용 분석을 직접 수행하는 대신 해당 결과물을 불러옵니다.

## 4. Knowledge Foundation: 지식베이스 구축

초기에는 전체 Knowledge Graph를 구축하지 않고, 메타데이터 표준화에 필요한 최소 지식베이스(Minimum Viable Knowledge Base)를 먼저 구현합니다. DuckDB 및 Parquet 기반의 엔티티·관계·근거 테이블을 사용하고, 복잡한 그래프 질의가 필요할 때 Neo4j 또는 RDF 기반 구조를 검토합니다.

| 지식 영역 | 외부 표준 및 출처 | 활용 목적 |
| --- | --- | --- |
| 세포 유형 | [Cell Ontology](https://obofoundry.org/ontology/cl.html) | 세포 유형 표준화 |
| 세포주 | [Cellosaurus](https://www.cellosaurus.org/) | iPSC 및 기타 세포주 식별 |
| 조직 | [UBERON](https://obofoundry.org/ontology/uberon.html) | 해부학적 맥락 |
| 생물종 | NCBI Taxonomy | 종 식별 |
| 실험 | EFO, OBI | 실험 및 assay 표준화 |
| 질병 | MONDO | 질병 맥락 |
| 유전자 | HGNC, Ensembl | 유전자 식별자 및 별칭 매핑 |
| 기능 및 경로 | Gene Ontology, Reactome | 기능 및 경로 해석 |
| 세포 마커 | CellMarker, PanglaoDB | 마커 후보 탐색 |
| 문헌 | PubMed, Europe PMC | 생물학적 근거 |

외부 자원은 후보이며 실제 사용 전 버전, 라이선스 및 다운로드 가능성을 확인합니다. 마커 및 분화 관계는 종, 조직, 세포 상태와 실험 조건에 따라 달라질 수 있으므로 보편적 사실로 취급하지 않습니다.

### KB 논리 모델

| 테이블 | 핵심 필드 |
| --- | --- |
| `ontology_terms` | term_id, ontology, label, definition, version |
| `ontology_mappings` | mapping_id, source_scope, raw_label, term_id, mapping_method, mapping_status, evidence_id |
| `genes` | gene_id, species_id, ensembl_id, hgnc_id, symbol |
| `entities` | entity_id, entity_type, external_id, label |
| `knowledge_relations` | relation_id, subject_id, predicate, object_id, context, evidence_id |
| `evidence` | evidence_id, source, reference_id, evidence_type, source_version, retrieved_at |

관계 예시는 `has_marker`, `participates_in`, `differentiates_into` 등입니다. 출처 및 실험 맥락을 보존하고, 문헌 기반 지식과 프로젝트 분석에서 추론한 후보 관계를 구분합니다. 미확정 매핑은 검토 대기 상태로 보존합니다.

### 초기 완료 기준

- [ ] 초기 온톨로지 및 식별자 사전 확보, 버전과 이용 조건 기록
- [ ] 원본 라벨과 표준 용어 매핑 및 검토 절차 구축
- [ ] KB 테이블 및 관계·근거 스키마 구현
- [ ] 소규모 공개 데이터셋 1개로 매핑 검증

## 5. 메타데이터 스키마 및 검증

메타데이터 스키마는 데이터의 구조와 제약조건을 정의하고, KB는 용어의 의미와 관계를 관리합니다. 두 계층은 표준 식별자로 연결합니다. JSON Schema/Pydantic을 활용하여 필수 필드, 자료형, 허용값 및 참조 무결성을 검증합니다.

| 테이블 | 핵심 필드 |
| --- | --- |
| `studies` | study_id, title, PMID, DOI |
| `datasets` | dataset_id, study_id, accession, modality |
| `donors` | donor_id, organism_id, age, sex |
| `cell_lines` | cell_line_id, cellosaurus_id, source |
| `samples` | sample_id, dataset_id, donor_id, cell_line_id, batch_id, tissue_id |
| `experiments` | experiment_id, sample_id, assay_id, platform |
| `differentiation` | sample_id, lineage, stage_raw, stage_standardized, timepoint, unit, protocol |
| `cell_annotations` | cell_id, sample_id, cell_type_raw, cell_type_id, annotation_source |

세포 수준 메타데이터는 AnnData obs 또는 Parquet에 저장하고, 대시보드 카탈로그에는 표본·데이터셋 수준 집계를 제공합니다. donor 및 cell line 식별자는 연구별 범위를 고려하여 관리합니다. 분화 단계의 통제 어휘는 실험 프로토콜에 따라 정의하며, 매핑 불가능한 항목을 강제로 분류하지 않습니다.

## 6. 데이터 출처 및 관리

| 데이터베이스 | 활용 목적 |
| --- | --- |
| [NCBI GEO](https://www.ncbi.nlm.nih.gov/geo/) | 공개 발현 데이터셋 및 연구 메타데이터 |
| [NCBI SRA](https://www.ncbi.nlm.nih.gov/sra) | 원시 시퀀싱 리드 |
| [CELLxGENE](https://cellxgene.cziscience.com/) | 큐레이션된 단일세포 데이터셋 |
| [Expression Atlas](https://www.ebi.ac.uk/gxa/home) | 발현 프로파일 및 비교 탐색 |
| [Stemformatics](https://www.stemformatics.org/) | 줄기세포 특화 발현 데이터 |

초기에는 처리된 count matrix와 AnnData/H5AD 파일을 활용합니다. 원시 리드 재분석은 향후 선택적으로 확장합니다.

### 데이터 카탈로그 필드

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

## 7. 인터랙티브 대시보드

| 페이지 | 구현 예정 기능 |
| --- | --- |
| Knowledge Explorer | 온톨로지, 표준 용어, 매핑 및 근거 조회 |
| Overview | 데이터셋 범위, 표본 수, 세포 수, 연구 진행 상태 |
| Dataset Explorer | 분석 유형, 생물종, 분화 계통, 단계, accession 검색 및 필터링 |
| Quality Control | 표본 및 세포 QC 요약, 제외 결정 |
| Bulk RNA-seq | PCA, 표본 상관관계, Volcano plot, Heatmap, DEG 테이블 |
| Single Cell | UMAP, 세포 주석, 마커 발현, 세포 구성비 |
| Cell Fate Explorer | 분화 궤적 및 Pseudotime |
| Gene Signature Explorer | Stemness 시그니처, 경로 점수, 마커 후보 |
| ML Experiments | MLflow API 기반 실험 비교 및 평가 결과 |
| Model Registry | 등록 모델, 버전, alias 및 검증 이력 조회 |
| Explainable AI | SHAP, 바이오마커 후보 및 KB 근거 비교 |

첫 대시보드 릴리스(v0.2.0)는 KB 및 메타데이터 카탈로그를 기반으로 Dataset Explorer에 집중합니다. MLflow 자체 UI에서 상세 실험 및 모델 관리를 수행하고, 연구 대시보드는 주요 정보를 조회합니다. 모든 표시 수치는 원본 데이터로 추적 가능해야 하며, 합성 예시 데이터는 명확히 구분합니다.

## 8. 분석 워크플로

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

## 9. 머신러닝 전략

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

## 10. MLflow 기반 실험 및 모델 관리

MLflow는 프로젝트 초기부터 설정하는 공통 인프라입니다. 분석 단계의 주요 설정과 산출물, 머신러닝 단계의 학습·평가 결과를 Tracking으로 관리하고, 검증 대상 모델을 Model Registry에 등록합니다.

| 관리 대상 | 기록 항목 |
| --- | --- |
| Experiment / Run | 연구 과제, 개별 실험 및 실행 식별자 |
| Parameters | QC 기준, 정규화, HVG, 특성 선택, 하이퍼파라미터 |
| Metrics | Macro F1, Balanced Accuracy, AUROC 등 과제별 평가 지표 |
| Tags | Git commit, KB 버전, 데이터 manifest 버전, 랜덤 시드 |
| Dataset | accession, 데이터 digest 또는 checksum, 분할 manifest, `log_input()` 메타데이터 |
| Artifacts | QC, PCA, UMAP, ROC, 혼동행렬, SHAP, DEG 요약 및 실행 설정 |
| Model / Registry | 모델과 전처리 파이프라인, 모델 버전, alias, 검증 근거 |

모델 등록과 검증 통과는 별개입니다. 외부 검증 등 사전에 정의한 기준을 만족한 버전에만 `validated` 등의 alias를 부여하도록 운영 규칙을 정의합니다. 데이터 원본 버전 관리는 manifest 또는 DVC로 별도 수행합니다.

### 초기 인프라(예정)

| 구성 | 로컬 개발 | 확장 후보 |
| --- | --- | --- |
| Tracking Server | localhost | Docker 기반 서버 |
| Backend Store | SQLite | PostgreSQL |
| Artifact Store | 로컬 파일 시스템 | S3 / MinIO |
| Model Registry | MLflow | MLflow |

설치할 MLflow 버전을 고정한 후 해당 버전의 CLI 옵션을 확인합니다. 다음은 로컬 실행 예시이며 아직 실행 검증되지 않았습니다.

```bash
mlflow server --backend-store-uri sqlite:///mlflow.db --artifacts-destination ./mlartifacts --host 127.0.0.1 --port 5000
```

학습 코드에서 `MLFLOW_TRACKING_URI=http://127.0.0.1:5000`을 사용합니다. 실험명은 `bulk_rnaseq`, `scrnaseq`, `pseudobulk_integration`, `differentiation_prediction`, `stemness_prediction`, `external_validation` 등 연구 과제별로 구분합니다. 민감한 정보나 재배포 제한 데이터는 artifact 및 로그에 저장하지 않습니다.

## 11. GitHub 저장소 구조

```text
stemcell-atlas-ai/
├── README.md
├── LICENSE
├── .gitignore
├── configs/
│   ├── knowledge_base.yaml
│   └── mlflow.yaml
├── schemas/
├── knowledge_base/
│   ├── ontologies/
│   ├── vocabularies/
│   ├── mappings/
│   ├── entities/
│   ├── relations/
│   └── evidence/
├── data/
│   ├── raw/
│   ├── processed/
│   ├── manifests/
│   └── metadata/
├── dashboard/
├── notebooks/
├── src/
│   ├── knowledge/
│   ├── harmonization/
│   ├── ingestion/
│   ├── preprocessing/
│   ├── bulk/
│   ├── singlecell/
│   ├── integration/
│   ├── pathway/
│   ├── trajectory/
│   ├── ml/
│   ├── tracking/
│   └── visualization/
├── workflows/
├── models/
├── experiments/
├── results/
├── reports/
├── tests/
├── docs/
├── infrastructure/
│   └── mlflow/
├── .github/workflows/
├── environment.yml
├── pyproject.toml
└── Snakefile
```

위 구조는 저장소에 반영되어 있습니다. `schemas/`, `knowledge_base/`, `notebooks/`, `models/`, `reports/`, `tests/`, `workflows/Snakefile`은 아직 비어 있거나 자리만 잡아 둔 상태이며, 각 기능의 구현에 따라 채웁니다. `models/`에는 모델 정의와 설정을 관리하고 학습된 모델은 MLflow Artifact Store 및 Registry에 보관합니다.

경로는 `src/paths.py` 한 곳에서만 정의합니다. 스크립트는 상위로 올라가며 `pyproject.toml`을 찾아 저장소 루트를 정하고 `<루트>/src`를 import 경로에 넣으므로, 파일을 옮겨도 import가 깨지지 않습니다.

| 구분 | 위치 | 소유 |
| --- | --- | --- |
| 데이터셋·표본 메타데이터 | `data/metadata/*.csv` | 사람이 논문을 보고 적는다 (SSOT) |
| 용어의 의미와 관계 | `knowledge_base/` | 마커·경로 매핑 (SSOT) |
| 내려받은 원본·중간 산출물 | `data/raw`, `data/processed` | 스크립트, Git 제외 |
| 분석 산출물 | `results/` | 스크립트, Git 제외 |
| 사전 등록한 실험 | `experiments/<Trial>/` | 결과 파일은 Git 관리 |

### Git 제외 항목 추가 예시

```gitignore
data/raw/
data/processed/
mlruns/
mlartifacts/
mlflow.db
mlflow.db-*
*.duckdb
*.duckdb.wal
*.h5ad
*.fastq.gz
*.bam
*.pt
*.pth
*.joblib
.env
```

소규모 공개 테스트 fixture는 이용 조건 확인 후 예외적으로 관리할 수 있습니다. 데이터 manifest, 스키마, KB 매핑 및 설정은 Git에서 관리합니다.

## 12. 기술 스택(예정)

| 구분 | 기술 및 도구 |
| --- | --- |
| 프로그래밍 언어 | Python, R |
| 대시보드 | Streamlit, Plotly |
| 지식베이스 | OBO Ontology, Pronto, DuckDB |
| 스키마 검증 | JSON Schema, Pydantic |
| Knowledge Graph | Neo4j 또는 RDFLib (후속 확장) |
| 메타데이터 | DuckDB, Parquet |
| 발현 데이터 | AnnData, H5AD, count matrix |
| 전사체 분석 | Scanpy, DESeq2, Seurat |
| 머신러닝 | scikit-learn, XGBoost, PyTorch, scvi-tools |
| 워크플로 자동화 | Snakemake |
| 실험 추적 | MLflow Tracking (초기 설정) |
| 모델 관리 | MLflow Model Registry |
| 데이터 버전 관리 | Manifest, 선택적으로 DVC |
| 실행 환경 | Conda, 선택적으로 Docker |
| CI 및 문서화 | GitHub Actions, MkDocs |

구현을 시작하면 의존성 및 지원 버전을 명시적으로 고정합니다.

## 13. 개발 로드맵

| Phase | 릴리스 | 마일스톤 | 완료 기준 |
| --- | --- | --- | --- |
| 00 | v0.0.1 | Project Initialization | 저장소·환경·MLflow 초기 설정 |
| 01 | v0.0.2 | Knowledge Foundation | 최소 KB 및 메타데이터 스키마 검증 |
| 02 | v0.1.0 | Data Engineering | 데이터 수집·정제·표준화 및 manifest |
| 03 | v0.2.0 | Dataset Dashboard | 카탈로그 검색·필터링·EDA |
| 04 | v0.3.0 | Bulk RNA-seq | QC·DEG·PCA·경로 분석 |
| 05 | v0.4.0 | scRNA-seq | QC·클러스터링·세포 주석 |
| 06 | v0.5.0 | Biological Integration | Pseudobulk·궤적·시그니처 비교 |
| 07 | v0.6.0 | Machine Learning | 기준 모델 및 그룹 기반 검증 |
| 08 | v0.7.0 | Model Management | MLflow Registry 및 모델 비교·검증 이력 |
| 09 | v0.8.0 | Explainable AI | SHAP·KB 근거·외부 검증 |
| 10 | v0.9.0 | Knowledge Graph | 관계 탐색 기능 (필요성 검토 후) |
| 11 | v1.0.0 | Integrated Platform | 통합 대시보드·연구보고서·재현성 검증 |

기존 8주 일정은 초기 MVP에 대한 잠정 목표로만 유지합니다. 확장된 전체 로드맵의 소요 기간은 데이터 적합성 및 컴퓨팅 자원에 따라 결정합니다. MLflow Tracking은 Phase 00에서 설정하고 각 분석 단계에서 활용하며, Phase 08은 Registry 운영 및 모델 검증 절차를 정비하는 단계입니다.

### 초기 개발 체크리스트 (Phase 00–03)

- [ ] 저장소 초기화 및 문서 작성
- [ ] Conda 환경 및 MLflow 로컬 Tracking 설정
- [ ] 데이터셋 포함·제외 기준 및 주요 연구 질문 정의
- [ ] 최소 KB, 온톨로지 및 근거 관리 구조 구현
- [ ] 데이터셋·표본 스키마 및 검증 모듈 구현
- [ ] 테스트 데이터셋 1개로 표준화 및 매핑 검증
- [ ] 인간 iPSC 데이터셋 후보 5–10개 발굴
- [ ] Accession, 반복 표본, 분화 단계 라벨 및 데이터 이용 조건 검증
- [ ] 메타데이터 수집 및 검증 스크립트 구현
- [ ] DuckDB/Parquet 기반 카탈로그 구축
- [ ] Streamlit Dataset Explorer 및 EDA 구현
- [ ] 기본 테스트와 실행 문서 추가

## 14. 초기 데이터셋 선정

검토 대상 accession 후보: [GSE249005](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE249005).

데이터셋을 포함하기 전에 연구 적합성, 실험 설계, 처리된 파일의 제공 여부 및 예측 과제와의 관련성을 검증합니다. 호환 가능한 Bulk RNA-seq 코호트와 독립 검증 코호트는 단순히 accession 확보 여부가 아닌 생물학적 맥락을 기준으로 선정합니다.

## 15. 시작하기

```bash
git clone https://github.com/heesohee/stemcell-atlas-ai.git
cd stemcell-atlas-ai
```

현재 문서는 기획 단계의 설계안입니다. 실행 환경 설정, 데이터 다운로드, 워크플로 실행 및 대시보드 구동 방법은 해당 기능이 구현된 이후 문서화합니다.

## 16. 라이선스 및 연구 목적

소프트웨어 라이선스는 선정 이후 `LICENSE` 파일을 참고합니다. 외부 데이터셋, 사전학습 모델 및 외부 자원에는 각각의 이용 조건이 적용됩니다. 본 프로젝트는 탐색적 연구를 목적으로 하며 임상적 의사결정에 사용하기 위한 것이 아닙니다.

## 17. 관리자

GitHub: [heesohee](https://github.com/heesohee)
