"""저장소 공통 경로 (단일 출처).

단계 폴더(`01_…` ~ `07_…`) 아래 어디에 있든 스크립트는 아래 두 줄로 불러온다.
루트에 있는 이 파일을 만날 때까지 상위로 올라가므로, 파일을 옮겨도 그대로 동작한다.

    import sys, pathlib
    sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                                if (p / "paths.py").exists())))
    from paths import RAW, EXPR, OUTPUT, CATALOG

R 에서는 같은 규칙을 직접 쓴다:
    REPO <- Sys.getenv("STEMCELL_REPO", getwd())
    INPUT <- Sys.getenv("STEMCELL_INPUT", file.path(REPO, ".input"))
    OUTPUT <- file.path(REPO, ".output")
"""
import csv
import os
import pathlib

ROOT = pathlib.Path(__file__).resolve().parent
REPO = ROOT                      # 옛 이름 (스크립트 호환)

INPUT = pathlib.Path(os.environ.get("STEMCELL_INPUT", ROOT / ".input"))
RAW = INPUT / "raw"                      # 내려받은 원본: RAW / <id> /
EXPR = INPUT / "processed" / "expr"      # bulk 발현행렬: EXPR / <id>_expr.csv (gene x sample, log2)
SC = INPUT / "processed" / "sc"          # scRNA: SC / <id>.h5ad
OUTPUT = ROOT / ".output"                # 모든 산출물 (git 제외, 스크립트로 재생성)

# --- 단계 폴더 ---------------------------------------------------------------
DISCOVERY = ROOT / "01_data_discovery"
DASHBOARD = ROOT / "02_dataset_dashboard"
TRANSCRIPTOMICS = ROOT / "03_transcriptomics"
INTEGRATION = ROOT / "04_biological_integration"
ML = ROOT / "05_machine_learning"
INTERPRETATION = ROOT / "06_model_interpretation"
PORTAL = ROOT / "07_research_portal"
DOCS = PORTAL / "docs"

# --- 큐레이션 결과 (SSOT — 스크립트가 덮어쓰지 않는다) -------------------------
CATALOG_DIR = DASHBOARD / "catalog"
CATALOG = CATALOG_DIR / "datasets.csv"        # 데이터셋 목록
CONDITIONS = CATALOG_DIR / "conditions.csv"   # 샘플 단위 조건 큐레이션
MEDIA = CATALOG_DIR / "media.csv"             # 배지 성분 (논문에서 받아적은 것)
PATHWAY_MAP = CATALOG_DIR / "pathway_map.csv"  # 성분 → 신호 경로 · 부호
CELLTYPE_MAP = CATALOG_DIR / "celltype_map.csv"  # 조직별 마커 · 추상 class


def catalog(**where):
    """카탈로그 행을 dict 리스트로. catalog(tissue="lung", priority="core") 처럼 거른다."""
    rows = list(csv.DictReader(open(CATALOG)))
    return [r for r in rows if all(r.get(k) == v for k, v in where.items())]


def entry(ds_id):
    """카탈로그에서 id 하나."""
    return next(r for r in csv.DictReader(open(CATALOG)) if r["id"] == ds_id)


def expr_file(ds_id):
    return EXPR / f"{ds_id}_expr.csv"


def pathway_delta():
    """조건별 경로 delta 표 (04 단계가 배지 성분에서 유도한 것).

    delta 를 손으로 적지 않는다 — media.csv(성분) + pathway_map.csv(성분→경로)에서 계산한다.
    """
    import pandas as pd
    fp = OUTPUT / "dataset" / "pathway_delta.csv"
    if not fp.exists():
        raise SystemExit("pathway_delta.csv 없음 — "
                         "python3 04_biological_integration/pathway/build_pathway.py 를 먼저 돌린다")
    d = pd.read_csv(fp)
    return d, [c for c in d.columns if c.startswith("d_")]
