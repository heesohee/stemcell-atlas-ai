#!/usr/bin/env bash
# stemcell-ml 전체 재실행.
# 사용: ./run_all.sh [discovery|catalog|eda|deg|decon|pathway|signature|modeling|portal|all]
#
# 단계는 저장소의 01~07 폴더와 1:1로 맞춘다.
#   discovery  01  accession 재확인 (내려받기는 01_data_discovery/fetch.sh 로 따로)
#   catalog    02  .input/raw/<id> 원본 → .input/processed/{expr,sc}
#   eda        02  데이터셋별 탐색·QC                      → .output/eda
#   deg        03  조건별 DEG (limma; count→voom, FPKM→분위수정규화) + 표적 검증 → .output/deg
#   decon      03  scRNA 주석(조성 실측) + bulk 디컨볼루션 비교 → .output/decon
#   pathway    04  배지 성분 → 경로 delta 유도             → .output/dataset
#   signature  04  조건 반응 시그니처 · stemness 점수      → .output/features
#   modeling   05  라벨 조립 + 기준선/Trial                → 05_*/improve/T*/results, .output/modeling
#   portal     07  단계 산출물 → .output/viewer/*.html
#
# 사전 준비
#   bash 01_data_discovery/fetch.sh --size f_bulk   # 용량 먼저 확인
#   bash 01_data_discovery/fetch.sh f_bulk f_sc     # .input/raw/<id>/ 에 내려받기
#   pip install -r requirements.txt
#   export STEMCELL_INPUT=/다른/경로               # 입력 위치를 옮길 때만 (기본: ./.input)
#
# MLflow 로 보내기:
#   uv run --no-project --with mlflow --with pandas python 05_machine_learning/tracking/log_mlflow.py --rebuild
#
# ※ 02_dataset_dashboard/catalog/*.csv 는 큐레이션 결과(SSOT)라 이 스크립트가 덮어쓰지 않는다.
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
PY="${PYTHON:-python3}"
STEP="${1:-all}"
export STEMCELL_INPUT="${STEMCELL_INPUT:-$ROOT/.input}"

[ -d "$STEMCELL_INPUT/raw" ] || {
  echo "내려받은 데이터 없음: $STEMCELL_INPUT/raw — 01_data_discovery/fetch.sh 먼저"; exit 1; }

run() { echo; echo "▶ $*"; "$@"; }
cd "$ROOT"

discovery() { run $PY 01_data_discovery/verify.py; }
catalog()   { run $PY 02_dataset_dashboard/build/build_expr.py; }
eda()       { run $PY 02_dataset_dashboard/eda/eda_datasets.py; }
deg()       { run env STEMCELL_REPO="$ROOT" Rscript 03_transcriptomics/deg/run_deg.R
              run $PY 03_transcriptomics/deg/check_markers.py; }
decon()     { run $PY 03_transcriptomics/decon/build_reference.py
              run $PY 03_transcriptomics/decon/run_decon.py; }   # 기준선 미달 — decon/README.md
pathway()   { run $PY 04_biological_integration/pathway/build_pathway.py; }
signature() { run $PY 04_biological_integration/signatures/signatures.py; }
modeling()  { run $PY 05_machine_learning/modeling/dataset.py
              run $PY 05_machine_learning/improve/T00_baseline/run.py; }
portal()    { run $PY 07_research_portal/viewer/build_report.py; }

case "$STEP" in
  discovery|catalog|eda|deg|decon|pathway|signature|modeling|portal) "$STEP" ;;
  all) catalog; pathway; eda; deg; decon; modeling ;;
  *) echo "사용: $0 [discovery|catalog|eda|deg|decon|pathway|signature|modeling|portal|all]"; exit 2 ;;
esac
