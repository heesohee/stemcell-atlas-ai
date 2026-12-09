#!/usr/bin/env bash
# 전체 재분석. 단계 이름 하나만 돌리거나, all 로 전부 돌린다.
#
#   discovery   accession 재확인 (내려받기는 src/ingestion/fetch.sh 로 따로)
#   catalog     data/raw/<id> 원본 → data/processed/{expr,sc}
#   eda         데이터셋별 탐색·QC                        → results/eda
#   deg         조건별 DEG (limma; count→voom, FPKM→분위수정규화) + 표적 검증 → results/deg
#   decon       scRNA 주석(조성 실측) + bulk 디컨볼루션 비교 → results/decon
#   pathway     배지 성분 → 경로 delta 유도               → results/dataset
#   modeling    라벨 조립 + 기준선/Trial                   → experiments/T*/results
#
# 먼저 내려받아야 한다:
#   bash src/ingestion/fetch.sh --size f_bulk   # 용량 먼저 확인
#   bash src/ingestion/fetch.sh f_bulk f_sc     # data/raw/<id>/ 에 내려받기
#
#   export STEMCELL_DATA=/다른/경로             # 데이터 위치를 옮길 때만 (기본: ./data)
#
# MLflow 로 보내기 (결과 파일만 읽는다):
#   uv run --no-project --with mlflow --with pandas python src/tracking/log_mlflow.py --rebuild
#
# ※ data/metadata/*.csv 와 knowledge_base/ 는 큐레이션 결과(SSOT)라 이 스크립트가 덮어쓰지 않는다.
set -euo pipefail

ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$ROOT"
export STEMCELL_DATA="${STEMCELL_DATA:-$ROOT/data}"

need_data() { [ -d "$STEMCELL_DATA/raw" ] || {
  echo "내려받은 데이터 없음: $STEMCELL_DATA/raw — src/ingestion/fetch.sh 먼저"; exit 1; }; }

step_discovery() { python3 src/ingestion/verify_accessions.py; }
step_catalog()   { need_data; python3 src/preprocessing/build_expr.py; }
step_eda()       { need_data; python3 src/preprocessing/eda_datasets.py; }
step_deg()       { need_data; Rscript src/bulk/run_deg.R && python3 src/bulk/check_markers.py; }
step_decon()     { need_data; python3 src/singlecell/build_reference.py && python3 src/integration/run_decon.py; }
step_pathway()   { python3 src/pathway/build_pathway.py; }
step_modeling()  {
  python3 experiments/T00_baseline/run.py
  for s in STO LUN HRT; do python3 experiments/T00_baseline/run.py composition "$s"; done
}

# 보고할 수치는 반드시 `all` 을 한 번 돌린 직후의 것만 쓴다.
# 단계를 건너뛰고 돌리면 오래된 중간 산출물을 읽을 수 있다 (2026-12-09 에 실제로 겪었다 —
# docs/pipeline/machine_learning.md 참고).
step_all() {
  rm -rf results/modeling results/dataset
  step_catalog; step_pathway; step_eda; step_deg; step_decon; step_modeling
}

case "${1:-}" in
  discovery|catalog|eda|deg|decon|pathway|modeling|all) "step_${1}" ;;
  *) sed -n '2,20p' "$0"; echo; echo "사용: bash workflows/run_all.sh <단계|all>"; exit 1 ;;
esac
echo "완료: ${1}"
