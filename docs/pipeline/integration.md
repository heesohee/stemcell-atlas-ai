# 04. Biological Integration

유전자 수준 결과를 **생물학적으로 비교 가능한 좌표**로 옮긴다.
이 단계가 있어야 조직·연구·종이 다른 데이터를 한 모델에 넣을 수 있다.

| 폴더 | 하는 일 | 상태 |
|---|---|---|
| [`src/pathway/`](https://github.com/heesohee/stemcell-atlas-ai/tree/main/src/pathway) | 배지 성분 → 신호 경로 delta 유도 | 완료 |
| `src/signatures/` (아직 없음) | 조건 반응 시그니처 · stemness 점수 | 계획 (S2) |

## 핵심: 경로 좌표는 유도하는 것이지 적는 것이 아니다

```
media.csv (논문에서 받아적은 배지 성분)
        +
pathway_map.csv (성분 → 경로 · 부호)
        ↓
경로 상태 = 성분 효과의 합
delta = 조건 상태 − 그 연구 대조군 상태
```

사람이 delta 를 직접 쓰면 실수가 섞이고, **결과를 본 뒤 고치면 순환 논증**이 된다.
실제로 손으로 적었을 때 구분 불가 조건 쌍이 2개 있었고, 유도로 바꾸자 0개가 됐다.

부호는 분자가 아니라 **경로 활성** 기준이다 — 억제제(Noggin)를 *빼면* 그 경로는 올라가므로 `+1`.

## 인코딩이 데이터와 맞는지 확인한 값

| | 손으로 적은 delta | 유도한 delta |
|---|---|---|
| 생쥐 `d_bmp` ~ PC1 | r = −0.83 | **r = −0.93** |
| 간 `d_wnt` ~ PC1 | r = −0.77 | **r = −0.84** |

## 실행

```bash
./workflows/run_all.sh pathway
```
