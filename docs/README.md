# 문서

| 파일 | 내용 |
|---|---|
| [design.md](design.md) | 연구 설계 원문 — 추천 Research Question, 상업적 확장 사다리, 반증 조건 |
| [research_overview.md](research_overview.md) | 연구 개요 |
| [project_overview_stemcell-ml.md](project_overview_stemcell-ml.md) | 이전 `stemcell-ml` 시절 개요 (보존용) |
| `pipeline/` | 단계별 설명 — 무엇을 왜 그렇게 했는지 |
| `analysis/` | 분석 기록 — DEG · 디컨볼루션 · EDA 에서 실제로 나온 것 |
| `*.html` · `*.pdf` | 한 장 보고서 |

## 단계 ↔ 폴더

README §3 의 연구 아키텍처가 폴더로는 이렇게 흩어져 있다.

| 단계 | 문서 | 코드 |
|---|---|---|
| 데이터 발굴 | [pipeline/ingestion.md](pipeline/ingestion.md) | `src/ingestion/` |
| 메타데이터 · EDA · 카탈로그 | [pipeline/dashboard.md](pipeline/dashboard.md) | `src/preprocessing/` · `dashboard/` |
| Bulk · scRNA 전사체 | [pipeline/transcriptomics.md](pipeline/transcriptomics.md) | `src/bulk/` · `src/singlecell/` · `src/integration/` |
| 경로 · 시그니처 | [pipeline/integration.md](pipeline/integration.md) · [pipeline/signatures.md](pipeline/signatures.md) | `src/pathway/` · `src/trajectory/` |
| 머신러닝 | [pipeline/machine_learning.md](pipeline/machine_learning.md) | `src/ml/` · `experiments/` · `src/tracking/` |
| 모델 해석 | [pipeline/model_interpretation.md](pipeline/model_interpretation.md) | 아직 없음 |
| 연구 포털 | [pipeline/research_portal.md](pipeline/research_portal.md) | `src/visualization/` |

## ⚠ 2026-12-09 — 한 장 보고서의 수치가 낡았다

`연구디자인_261201_v0.2.html` 과 그 PDF 는 **T00 = 0.1244 · 성공선 0.1057** 로 적혀 있다.
전 단계를 깨끗하게 다시 돌린 재현값은 **0.1442 · 0.1226** 이다.

주석 포화 문제를 고치면 숫자가 또 바뀌므로 **지금 PDF 를 다시 뽑지 않는다.**
라벨을 고치고 T00 을 다시 잰 뒤 `v0.3` 으로 한 번에 갱신하고, 그때까지 외부에 돌리지 않는다.
경위는 [experiments/T00_baseline/README.md](../experiments/T00_baseline/README.md).
