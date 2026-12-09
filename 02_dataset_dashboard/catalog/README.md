# 데이터 카탈로그

이 폴더가 데이터와 조건의 단일 출처(SSOT)다.

| 파일 | 내용 |
|---|---|
| `datasets.csv` | 데이터셋 목록 (조직 × 줄기세포 출처) |
| `media.csv` | **배지별 성분** — 논문 Methods · 표 · 그림에서 옮긴 사실만 |
| `pathway_map.csv` | **성분 → 신호 경로 · 방향**(+1 활성 / −1 억제). 연구가 달라도 공용 |
| `conditions.csv` | 샘플 → 배지 · 배양 일수 |
| `celltype_map.csv` | **조직별 세포 유형 → 마커 + 추상 class** |

## 세포 유형 어휘 (celltype_map.csv)

조직마다 세포 이름이 다르다 — 위는 pit/chief/parietal, 폐는 AT1/AT2/basal, 심장은 심근/내피.
그대로는 한 모델에 못 넣으므로 **추상 class** 로 한 번 더 묶는다.

| class | 뜻 | 예 |
|---|---|---|
| `stem_progenitor` | 미분화 · 전구 | 위 immature, 폐 basal, 심장 progenitor |
| `proliferating` | 분열 중 | MKI67/TOP2A |
| `transitional` | 중간 단계 | 위 mucous_neck |
| `differentiated` | 분화 완료 | 위 pit·chief·parietal, 폐 AT1·AT2 |

class 비율은 조직이 달라도 비교되므로 **"얼마나 분화했나"를 조직을 가로질러** 볼 수 있다.
이것이 처음 목표("어디로, 얼마나 잘 분화할지")의 "얼마나"에 해당한다. "어디로"는 조직 안의 계통 비율로 본다.
이 파일 하나가 주석(마커)과 추상화(class)를 둘 다 몬다 — `research/analysis/decon/build_reference.py`.

경로 delta는 **적지 않고 유도한다**: `media.csv` + `pathway_map.csv` → `research/dataset/raw/build_pathway.py`.
경로 상태 = 그 배지에 든 성분 효과의 합, delta = 조건 상태 − 그 연구 대조군 상태.
손으로 적었을 때 배지 두 개가 같은 벡터로 뭉개지고 부호가 뒤집히는 일이 있었다 ([T00](../research/improve/T00_baseline/)).

`datasets.csv`가 이 저장소의 데이터 단일 출처(SSOT)다. 코드 · `main/config.yaml`은 데이터셋을 `id`로만 가리킨다.
2026-11-30 기준 108개. 내려받은 데이터는 아직 없다(`main/data/fetch_core.sh`).

## 열

| 열 | 뜻 |
|---|---|
| `id` | 조직 접두어 + 번호. LUN 폐 · LIV 간 · HRT 심장 · SKM 골격근 · BON 뼈/연골 · STO 위 · INT 장 · END 내배엽 통합 · PAN 췌장 · KID 신장 · BRN 뇌/신경 · BLD 혈액 · PSC 만능줄기세포 자체 · EMB 배아 |
| `tissue` | 조직 |
| `stem_cell_source` | PSC-iPSC · PSC-ESC · PSC (ESC+iPSC) · FSC(태아 줄기세포) · ASC(성체 줄기세포) · mixed(여러 출처, 비고에 내역) · primary tissue (reference) |
| `culture_type` | organoid · 2D differentiation · primary culture · atlas · primary in vivo reference 등 |
| `varied_conditions_or_ml_label` | 데이터 안에서 바뀌는 조건(성장인자 · 배지 · 형식 · 시간) 또는 쓸 수 있는 라벨 |
| `priority` | core = 조건 → 세포 구성 모델링에 바로 쓸 수 있음 · extra = 참조 · 보조 |
| `track` | `docs/design.md`의 트랙 (A–F) |
| `verified` | 확인 방법. `python3 catalog/verify.py`로 다시 확인한다 |

## 조직 × 줄기세포 출처

| 조직 | 계 | PSC | FSC | ASC | 혼합 | 참조(1차 조직) | 기타 | core | 오가노이드 |
|---|---|---|---|---|---|---|---|---|---|
| **lung** | 21 | 8 | 4 | 4 | 3 | 2 | – | 17 | 17 |
| **liver** | 16 | 6 | 2 | 4 | 2 | 2 | – | 11 | 12 |
| **heart** | 18 | 16 | – | – | – | 2 | – | 12 | 12 |
| **skeletal_muscle** | 10 | 6 | – | 2 | 1 | 1 | – | 5 | 3 |
| **bone_cartilage** | 6 | 2 | – | 1 | 2 | 1 | – | 4 | 1 |
| stomach | 2 | – | – | 2 | – | – | – | 2 | 2 |
| intestine | 6 | 1 | – | 2 | 1 | 2 | – | 2 | 4 |
| multi-endoderm | 1 | – | – | – | 1 | – | – | 1 | 0 |
| pancreas | 2 | 1 | – | – | – | 1 | – | 0 | 0 |
| kidney | 4 | 4 | – | – | – | – | – | 1 | 4 |
| brain | 6 | 6 | – | – | – | – | – | 2 | 4 |
| blood | 6 | – | – | 6 | – | – | – | 2 | 0 |
| pluripotent | 9 | 8 | – | – | – | – | 1 | 6 | 0 |
| embryo | 1 | – | – | – | – | 1 | – | 0 | 0 |

## 중점 조직별 먼저 볼 데이터

| 조직 | id | 무엇이 바뀌나 | 왜 먼저 |
|---|---|---|---|
| 폐 | LUN-17 (E-MTAB-12960) | AT2 오가노이드 배지 4종 × 시간, 태아(FSC) · 성체(ASC) | 배지 → 구성을 scRNA로 직접 비교. 출처 두 가지가 한 연구에 |
| 폐 | LUN-05 · LUN-06 (GSE184143 · GSE184142) | iAT2 2D / 3D / ALI (+ 담배 연기) | 같은 세포의 bulk + scRNA 짝 → 디컨볼루션 검증 |
| 폐 | LUN-09 (GSE142246) | 기도 오가노이드 배지 2종 | 성장인자 조합 비교, 1차 기도세포 기준점 포함 |
| 간 | LIV-03 (GSE228249) | OSM · Wnt/R-spondin · hydrocortisone 제거, 확장 vs 분화, 8+ donor | 성장인자 하나씩 빼는 설계가 가장 풍부 |
| 간 | LIV-04 · LIV-05 (E-MTAB-7189 · 8210) | 태아 간모세포 오가노이드 OSM vs TGF-β / iPSC 계통 시계열 | FSC와 PSC를 같은 연구에서 |
| 간 | LIV-09 (GSE123498) | 확장 vs 분화 d5 / d12 × 정지 vs 회전 배양 | 깔끔한 2요인 설계 (ASC) |
| 심장 | HRT-06 (GSE263193) | 단층 / EB / EHT × 심방 vs 심실 프로토콜 × 시간 (scRNA 63) | 조건 → 구성 행렬이 가장 직접적 |
| 심장 | HRT-03 (GSE148025) | CHIR 4 vs 8 µM × 시간, CM vs CM+EC cardioid (bulk 198) | Wnt 활성 용량 효과 |
| 심장 | HRT-04 · HRT-05 (GSE209677 · GSE239890) | 방실 구획별 신호 레시피 (bulk + scRNA) | 프로토콜 → 구획 정체성 라벨 |
| 골격근 | SKM-03 (GSE131125) | CHIR 용량 (High / Low / Low+LDN) × 시간 | 성장인자 용량 격자 (array) |
| 골격근 | SKM-02 (GSE147457) | hPSC 프로토콜 3종 vs 태아 · 성체 근육 | 프로토콜 간 구성 비교 + 성숙도 기준 |
| 뼈/연골 | BON-01 (GSE160787) | Wnt 억제제 C59 ± , iPSC 3개 라인 (scRNA + bulk) | 같은 조건 bulk + sc 짝 |
| 뼈/연골 | BON-02 (GSE242524) | BMP 제시 비드 ± , TGF-β vs TGF-β+BMP2+GDF5 | 성장인자 조합 비교 |

## 빈 곳 · 주의

- **심장은 PSC뿐이다.** 성체 심장에는 줄기세포가 없고, 검증 가능한 태아 심장 오가노이드 데이터도 찾지 못했다. 출처 비교(PSC vs ASC)는 심장에서 불가능.
- **폐 ASC는 AT2(폐포) 쪽만 있다.** 기도 기저세포 오가노이드(Sachs 2019 등)는 accession을 확인하지 못해 뺐다.
- **골격근 ASC(위성세포)는 성장인자를 바꾼 데이터가 없다.** SKM-06은 2D 확장 vs 3D vs 손상, SKM-09는 생체 내 재생 시계열.
- 많은 연구가 성장인자 하나가 아니라 **배지 이름 · 배양 형식 · 시간**을 바꾼다. 조건을 성장인자 벡터로 바꾸는 큐레이션(배지 이름 → 구성 성분)이 필요하다.
- **조직을 가로지르는 공통 축은 Wnt**다 — 간 · 위 · 장의 Wnt/R-spondin 제거, 심장 · 골격근 · 폐의 CHIR(Wnt 활성) 용량, 연골의 C59(Wnt 억제).
- 확인이 덜 된 것: SKM-02의 프로토콜 3종 대응(시료 이름으로 추정), SKM-04 · SKM-06은 연결된 논문 없음(GEO만), LIV-07은 논문의 mitogen 스크린이 GEO에 없음, HRT-18 · LUN-19는 GEO/ArrayExpress가 아닌 ENA · CELLxGENE.
