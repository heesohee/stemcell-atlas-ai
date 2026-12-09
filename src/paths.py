"""저장소 공통 경로 (단일 출처).

README §11 의 디렉토리 구조를 코드에서 가리키는 유일한 곳이다.
폴더가 바뀌면 이 파일만 고친다.

스크립트는 어디에 있든 아래 두 줄로 불러온다. `pyproject.toml` 이 있는 곳을
루트로 보고 그 아래 `src/` 를 경로에 넣으므로, 파일을 옮겨도 그대로 동작한다.

    import sys, pathlib
    sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                                if (p / "pyproject.toml").exists()) / "src"))
    from paths import RAW, EXPR, OUTPUT, CATALOG

R 에서는 같은 규칙을 직접 쓴다:
    ROOT   <- Sys.getenv("STEMCELL_ROOT", getwd())
    DATA   <- Sys.getenv("STEMCELL_DATA", file.path(ROOT, "data"))
    OUTPUT <- file.path(ROOT, "results")
"""
import csv
import os
import pathlib

ROOT = pathlib.Path(__file__).resolve().parents[1]   # src/paths.py -> src -> 루트
SRC = ROOT / "src"
REPO = ROOT                       # 옛 이름 (스크립트 호환)

# --- 데이터 (Git 제외) --------------------------------------------------------
DATA = pathlib.Path(os.environ.get("STEMCELL_DATA", ROOT / "data"))
RAW = DATA / "raw"                       # 내려받은 원본: RAW / <id> /
PROCESSED = DATA / "processed"
EXPR = PROCESSED / "expr"                # bulk 발현행렬: EXPR / <id>_expr.csv (gene x sample, log2)
SC = PROCESSED / "sc"                    # scRNA: SC / <id>.h5ad
MANIFESTS = DATA / "manifests"           # 다운로드 manifest · checksum
METADATA = DATA / "metadata"             # 데이터셋 · 표본 수준 메타데이터 (SSOT)

INPUT = DATA                             # 옛 이름 (스크립트 호환)

# --- 산출물 (Git 제외, 스크립트로 재생성) --------------------------------------
OUTPUT = ROOT / "results"
RESULTS = OUTPUT

# --- 코드 · 설정 · 문서 --------------------------------------------------------
CONFIGS = ROOT / "configs"
SCHEMAS = ROOT / "schemas"
KB = ROOT / "knowledge_base"
DASHBOARD = ROOT / "dashboard"
WORKFLOWS = ROOT / "workflows"
EXPERIMENTS = ROOT / "experiments"
MODELS = ROOT / "models"
REPORTS = ROOT / "reports"
DOCS = ROOT / "docs"

# --- 메타데이터 (data/metadata — 데이터의 구조와 값) ---------------------------
CATALOG = METADATA / "datasets.csv"        # 데이터셋 목록
CONDITIONS = METADATA / "conditions.csv"   # 샘플 단위 조건 큐레이션
MEDIA = METADATA / "media.csv"             # 배지 성분 (논문에서 받아적은 것)
CATALOG_DIR = METADATA                     # 옛 이름 (스크립트 호환)

# --- 지식베이스 (knowledge_base — 용어의 의미와 관계) --------------------------
# README §5: 메타데이터는 "구조와 제약조건", KB 는 "의미와 관계"를 맡는다.
PATHWAY_MAP = KB / "mappings" / "pathway_map.csv"          # 성분 → 신호 경로 · 부호
CELLTYPE_MAP = KB / "relations" / "celltype_markers.csv"   # 조직별 마커(has_marker) · 추상 class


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
    """조건별 경로 delta 표 (src/pathway 가 배지 성분에서 유도한 것).

    delta 를 손으로 적지 않는다 — media.csv(성분) + pathway_map.csv(성분→경로)에서 계산한다.
    """
    import pandas as pd
    fp = OUTPUT / "dataset" / "pathway_delta.csv"
    if not fp.exists():
        raise SystemExit("pathway_delta.csv 없음 — "
                         "python3 src/pathway/build_pathway.py 를 먼저 돌린다")
    d = pd.read_csv(fp)
    return d, [c for c in d.columns if c.startswith("d_")]
