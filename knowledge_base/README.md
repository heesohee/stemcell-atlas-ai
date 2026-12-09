# 지식베이스 (README §4)

메타데이터는 데이터의 **구조와 값**을, KB 는 용어의 **의미와 관계**를 맡는다.
두 계층은 표준 식별자로 잇는다.

| 폴더 | 내용 | 상태 |
|---|---|---|
| `ontologies/` | CL · UBERON · EFO · MONDO 원본 (버전·라이선스 기록) | 비어 있음 |
| `vocabularies/` | 분화 단계 등 프로젝트 통제 어휘 | 비어 있음 |
| `mappings/` | 원본 라벨 → 표준 용어. **`pathway_map.csv`** (성분→경로·부호) | pathway_map 만 있음 |
| `entities/` | 유전자 · 세포주 · 조직 식별자 | 비어 있음 |
| `relations/` | **`celltype_markers.csv`** (`has_marker`) · `differentiates_into` | celltype_markers 만 있음 |
| `evidence/` | 출처 · 버전 · 수집 시각 | 비어 있음 |

## 지금 있는 두 파일

둘 다 사람이 논문을 보고 적은 것이고, 이 프로젝트의 핵심 큐레이션이다.
분석 결과를 보고 되돌려 고치지 않는다 — 그러면 순환논증이 된다.

- `mappings/pathway_map.csv` — 배지 성분 → 신호 경로 · 방향(+1 활성 / −1 억제).
  경로 delta 는 **손으로 적지 않고** 이 표와 `data/metadata/media.csv` 에서 유도한다.
- `relations/celltype_markers.csv` — 조직별 마커와 추상 class
  (`stem_progenitor` / `proliferating` / `transitional` / `differentiated`).
  class 축은 조직을 가로질러 비교할 수 있는 유일한 목표 변수다.

마커와 분화 관계는 종 · 조직 · 세포 상태 · 실험 조건에 따라 달라진다. 보편적 사실로 쓰지 않는다.
