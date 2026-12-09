# 테스트

**아직 비어 있다.** 먼저 넣을 것:

1. `src/paths.py` 의 경로가 전부 실재하는지
2. `data/metadata/*.csv` 의 참조 무결성 (conditions.dataset_id → datasets.id 등)
3. 경로 delta 유도가 손으로 계산한 소수 예와 맞는지 (`src/pathway/build_pathway.py`)
4. 산출물이 오래된 캐시를 읽지 않는지 — 2026-12-09 에 실제로 겪은 문제다
