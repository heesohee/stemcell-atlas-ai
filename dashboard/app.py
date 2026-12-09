"""줄기세포 데이터셋 카탈로그 대시보드 API.

- GET  /                      → 대시보드 HTML
- GET  /api/datasets          → 카탈로그 108개 (+ 내려받음 · 라벨 확보 상태)
- GET  /api/dataset/{id}      → 한 데이터셋 상세 (조건 · 배지 포함)
- GET  /api/conditions        → conditions.csv 전체
- GET  /api/media             → media.csv + pathway_map.csv
- GET  /api/celltypes         → celltype_map.csv
- GET  /api/status            → 모델링 현황 (T00 기준선, 조건 수, 특징 수)

데이터는 전부 `data/metadata/*.csv`, `knowledge_base/` 와 `experiments/*/results/` 가 소유한다.
이 폴더는 **뷰 하나**일 뿐이고 아무것도 쓰지 않는다(읽기 전용).

로컬 실행:
    uvicorn app:app --reload --port 8010 --app-dir dashboard   → http://localhost:8010
"""
import json
import pathlib
import sys

import pandas as pd
from fastapi import FastAPI, HTTPException
from fastapi.responses import FileResponse, JSONResponse

HERE = pathlib.Path(__file__).resolve().parent          # dashboard/
sys.path.insert(0, str(next(p for p in HERE.parents
                            if (p / "pyproject.toml").exists()) / "src"))
from paths import (CATALOG, CELLTYPE_MAP, CONDITIONS, EXPERIMENTS,  # noqa: E402
                   MEDIA, OUTPUT, PATHWAY_MAP, RAW)

T00 = EXPERIMENTS / "T00_baseline" / "results"

# 논리 이름 → 실제 파일. 메타데이터(data/)와 지식베이스(knowledge_base/)가 갈려 있어
# 이 표가 둘을 잇는다. 폴더가 바뀌면 src/paths.py 만 고치면 된다.
SOURCES = {
    "datasets.csv": CATALOG,
    "conditions.csv": CONDITIONS,
    "media.csv": MEDIA,
    "pathway_map.csv": PATHWAY_MAP,
    "celltype_map.csv": CELLTYPE_MAP,
}

app = FastAPI(title="stemcell-atlas-ai catalog")


# --- 읽기 도우미 -------------------------------------------------------------

def _csv(name: str) -> pd.DataFrame:
    fp = SOURCES[name]
    if not fp.exists():
        raise HTTPException(500, f"카탈로그 파일이 없다: {fp}")
    return pd.read_csv(fp)


def _downloaded() -> set:
    """`data/raw/<id>/` 가 있으면 내려받은 것으로 본다."""
    raw = RAW
    if not raw.is_dir():
        return set()
    return {p.name for p in raw.iterdir() if p.is_dir()}


def _curated() -> set:
    """조건 표(conditions.csv)에 샘플 단위 큐레이션이 들어간 데이터셋."""
    try:
        return set(_csv("conditions.csv").dataset_id.dropna().unique())
    except Exception:
        return set()


def _labelled() -> set:
    """조성 라벨을 실제로 확보한 데이터셋 (03 단계 주석 산출물이 있는 것).

    조건 표가 있는 것과는 다르다 — 예: STO-01 은 bulk 라 조건은 있어도 조성 라벨이 없고,
    그 짝인 STO-02(scRNA)가 라벨을 만든다.
    """
    decon = OUTPUT / "decon"
    if not decon.is_dir():
        return set()
    return {p.name.split("_")[0] for p in decon.glob("*_class.csv")}


def _records(df: pd.DataFrame) -> list:
    """NaN 을 None 으로 바꿔 JSON 으로 안전하게 보낸다."""
    return json.loads(df.where(pd.notna(df), None).to_json(orient="records"))


# --- 라우트 -----------------------------------------------------------------

@app.get("/")
def index():
    return FileResponse(HERE / "static" / "index.html")


@app.get("/api/datasets")
def datasets():
    d = _csv("datasets.csv")
    got, cur, lab = _downloaded(), _curated(), _labelled()
    d["downloaded"] = d.id.isin(got)
    d["curated"] = d.id.isin(cur)
    d["labelled"] = d.id.isin(lab)
    # 상태 한 단어: 조성 라벨 > 조건 큐레이션 > 내려받음 > 카탈로그만
    d["state"] = [
        "labelled" if l else ("curated" if c else ("downloaded" if g else "catalog"))
        for g, c, l in zip(d.downloaded, d.curated, d.labelled)
    ]
    return JSONResponse({
        "n": len(d),
        "n_downloaded": int(d.downloaded.sum()),
        "n_curated": int(d.curated.sum()),
        "n_labelled": int(d.labelled.sum()),
        "datasets": _records(d),
    })


@app.get("/api/dataset/{ds_id}")
def dataset(ds_id: str):
    d = _csv("datasets.csv")
    row = d[d.id == ds_id]
    if row.empty:
        raise HTTPException(404, f"그런 id 가 없다: {ds_id}")
    out = _records(row)[0]

    cond = _csv("conditions.csv")
    cond = cond[cond.dataset_id == ds_id]
    out["conditions"] = _records(cond)

    # 이 데이터셋이 쓰는 study 의 배지 조성
    if not cond.empty and "study" in cond:
        studies = set(cond.study.dropna())
        media = _csv("media.csv")
        out["media"] = _records(media[media.study.isin(studies)])
    else:
        out["media"] = []

    tissue = out.get("tissue")
    ct = _csv("celltype_map.csv")
    out["celltypes"] = _records(ct[ct.tissue == tissue])
    return JSONResponse(out)


@app.get("/api/conditions")
def conditions():
    return JSONResponse(_records(_csv("conditions.csv")))


@app.get("/api/media")
def media():
    return JSONResponse({
        "media": _records(_csv("media.csv")),
        "pathway_map": _records(_csv("pathway_map.csv")),
    })


@app.get("/api/celltypes")
def celltypes():
    return JSONResponse(_records(_csv("celltype_map.csv")))


@app.get("/api/status")
def status():
    """모델링 현황. T00 결과 파일이 있으면 읽고, 없으면 빈 값으로 둔다."""
    out = {"t00": None, "per_target": []}
    main = T00 / "summary.json"
    if main.exists():
        out["t00"] = json.loads(main.read_text())
    for fp in sorted(T00.glob("summary_*.json")):
        try:
            out["per_target"].append(json.loads(fp.read_text()))
        except Exception:
            pass
    return JSONResponse(out)
