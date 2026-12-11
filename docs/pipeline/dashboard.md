# 02. Dataset Dashboard

카탈로그(**SSOT**) · 큐레이션 · EDA · 대시보드. 이 저장소의 데이터가 사는 곳이다.

| 폴더 | 내용 |
|---|---|
| [`data/metadata/`](../../data/metadata/README.md) | **사람이 논문을 보고 적은 값** — 스크립트가 덮어쓰지 않는다 |
| [`src/preprocessing/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/preprocessing) | `data/raw/<id>` 원본 → `data/processed/{expr,sc}` |
| [`src/preprocessing/eda_datasets.py`](https://github.com/heesohee/stemcell-atlas-ai/blob/main/src/preprocessing/eda_datasets.py) | 데이터셋별 탐색·QC → `results/eda` |
| [`dashboard/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/dashboard) | 대시보드 (FastAPI + 단일 HTML 스냅샷) |

## 카탈로그 파일 5개

| 파일 | 내용 | 채우는 사람 |
|---|---|---|
| `datasets.csv` | 데이터셋 108개 — 조직 · 출처 · 배양 · 모달리티 · accession | 01 단계 + 사람 |
| `conditions.csv` | 샘플 단위 조건 (연구 · 배지 · 일수 · 형식 · 대조군 여부) | 사람 (논문 Methods) |
| `media.csv` | 배지 성분과 농도 | 사람 (Methods · Table S1 · Figure) |
| `pathway_map.csv` | 성분 → 신호 경로 · 부호 | 사람 (약리) |
| `celltype_map.csv` | 조직별 마커 → 세포 유형 → 추상 class | 사람 (논문 · 교과서) |

**이 다섯 개가 이 프로젝트의 진짜 자산이다.** 자동으로 안 만들어지고, 논문을 하나씩 읽어야 나온다.

## 절대 하지 않는 것

**분석 결과를 보고 큐레이션 값을 되채우지 않는다.** 순환 논증이 된다.
실제로 한 번 걸렸다 — NRC 배지를 `d_wnt=+1` 로 적었는데 표적 유전자가 반대로 움직였다.
결과를 보고 고치는 대신 **미확인(빈칸)으로 되돌렸고**, 나중에 논문에서 기본 배지 조성을
확인하고 나서야 `0` 으로 채웠다.

## 대시보드

```bash
cd dashboard && uvicorn app:app --reload --port 8010
```

- **데이터셋 카탈로그** 탭 — 108개 전부. 조직·출처·배양·모달리티·상태로 거르고, 행을 누르면
  조건·배지·세포유형까지 펼친다.
- **모델링 현황** 탭 — T00 기준선, 타겟별 성공선, 특징 목록, 달성 가능한 하한.

상태는 네 단계로 보여준다.

| 상태 | 뜻 |
|---|---|
| 조성 라벨 확보 | `results/decon/<id>_*_class.csv` 가 있다 — 모델 학습에 바로 쓴다 |
| 조건 큐레이션 | `conditions.csv` 에 샘플 단위 조건이 들어갔다 |
| 내려받음 | `data/raw/<id>/` 가 있다 |
| 카탈로그만 | 아직 안 건드렸다 |

서버 없이 전달할 단일 HTML:

```bash
python3 dashboard/build_snapshot.py
```
