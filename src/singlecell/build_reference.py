"""scRNA → 세포 유형 주석 · 조성 실측 (조직 무관).

실행: python3 src/singlecell/build_reference.py [STO-02 LUN-17 ...]
입력: data/raw/<id>/ 의 scRNA 행렬, knowledge_base/relations/celltype_markers.csv (조직별 마커 · 추상 class)
출력: results/decon/<id>_<species>_composition.csv   세포유형 비율 (실측)
      results/decon/<id>_<species>_class.csv         추상 class 비율 (조직 공통 축)
      results/decon/<id>_<species>_annotation_qc.csv

**조직마다 세포 유형 이름이 다르다** — 위는 pit/chief/parietal, 폐는 AT1/AT2/basal.
그대로는 한 모델에 못 넣으므로 `knowledge_base/relations/celltype_markers.csv` 에서 조직별 마커와
추상 class(stem_progenitor · proliferating · transitional · differentiated)를 함께 읽는다.
class 비율은 조직이 달라도 비교되므로 "얼마나 분화했나"를 가로질러 볼 수 있다.

주석은 마커 기반 점수(세포마다 유형별 z-점수 평균의 argmax)다. 거칠지만 투명하고 재현된다.
unassigned 비율과 margin 을 함께 보고하므로 얼마나 거친지 드러난다.
디컨볼루션은 이 참조로 기준선을 못 이겼다(analysis/decon/README.md) — 조성은 여기서 직접 센 값을 쓴다.
"""
import csv
import gzip
import pathlib
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents if (p / "pyproject.toml").exists()) / "src"))
from paths import CELLTYPE_MAP, OUTPUT, RAW  # noqa: E402

CELLTYPES = CELLTYPE_MAP
MIN_SCORE = 0.0          # 최고 z-점수가 이보다 낮으면 unassigned
MIN_COUNTS = 500
CHUNK = 2000

# 데이터셋별 읽는 법. 새 데이터셋은 여기에 한 줄 추가한다.
SOURCES = {
    "STO-02": dict(tissue="stomach", glob="GSM*_data*.txt.gz", fmt="dense_txt",
                   name=r"GSM\d+_(.+?)_data(_mouse)?\.txt\.gz",
                   species=lambda m: "mouse" if m.group(2) else "human"),
    "LUN-17": dict(tissue="lung", glob="*_filtered_feature_bc_matrix.h5", fmt="cellranger_h5",
                   name=r"(.+?)_filtered_feature_bc_matrix\.h5",
                   species=lambda m: "human"),
    # 샘플별 파일이 아니라 **행렬 하나 + 세포별 메타데이터**인 경우.
    # group_by 의 열을 이어 붙인 것이 샘플 이름이 된다 (conditions.csv 의 sample_id 와 같아야 한다).
    "HRT-06": dict(tissue="heart", fmt="mtx_grouped", species=lambda m: "human",
                   mtx="GSE263193_seurat_sf_counts.mtx.gz", genes="GSE263193_genes.tsv.gz",
                   meta="GSE263193_seurat_metadata.tsv.gz",
                   group_by=["Method", "Lineage", "Timepoint"]),
    "LUN-06": dict(tissue="lung", glob="*_filtered_feature_bc_matrix.h5", fmt="cellranger_h5",
                   name=r"GSM\d+_(.+?)_filtered_feature_bc_matrix\.h5",
                   species=lambda m: "human"),
}


def markers_for(tissue):
    rows = [r for r in csv.DictReader(open(CELLTYPES)) if r["tissue"] == tissue]
    if not rows:
        raise SystemExit(f"celltype_map.csv 에 조직 '{tissue}' 없음")
    return ({r["celltype"]: r["markers"].split() for r in rows},
            {r["celltype"]: r["class"] for r in rows})


def read_dense_chunks(fp):
    with gzip.open(fp, "rt") as f:
        header = f.readline().split()
    cols = ["gene"] + header
    for ch in pd.read_csv(fp, sep=r"\s+", skiprows=1, names=cols, header=None,
                          chunksize=CHUNK, dtype={"gene": str}):
        yield ch["gene"].values, ch[header].to_numpy(dtype=np.float32)


def read_h5(fp):
    """CellRanger filtered_feature_bc_matrix.h5 (유전자 x 세포) 를 CHUNK 행씩."""
    import h5py
    from scipy.sparse import csc_matrix
    with h5py.File(fp, "r") as h:
        g = h["matrix"]
        names = np.array([x.decode() for x in g["features"]["name"][:]])
        M = csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]),
                       shape=tuple(g["shape"][:])).tocsr()
    for i in range(0, M.shape[0], CHUNK):
        yield names[i:i + CHUNK], M[i:i + CHUNK].toarray().astype(np.float32)


READERS = {"dense_txt": read_dense_chunks, "cellranger_h5": read_h5}


def collect_matrix(genes, mat, wanted):
    """이미 메모리에 있는 (유전자 x 세포) 행렬에서 마커 값을 뽑는다."""
    totals = mat.sum(axis=0)
    ok = totals >= MIN_COUNTS
    if ok.sum() == 0:
        return None
    rows = {g.upper(): mat[i] for i, g in enumerate(genes) if g.upper() in wanted}
    norm = {g: np.log1p(v[ok] / totals[ok] * 1e4) for g, v in rows.items()}
    return norm, ok, totals


def collect(fp, fmt, wanted):
    """한 샘플에서 마커 유전자의 log-CP10K 와 QC 정보를 모은다 (아직 배정하지 않는다)."""
    read = READERS[fmt]
    totals, rows = None, {}
    for genes, vals in read(fp):
        totals = vals.sum(axis=0) if totals is None else totals + vals.sum(axis=0)
        for i, g in enumerate(genes):
            if g.upper() in wanted:
                rows.setdefault(g.upper(), vals[i])
    ok = totals >= MIN_COUNTS
    if ok.sum() == 0:
        return None
    norm = {g: np.log1p(v[ok] / totals[ok] * 1e4) for g, v in rows.items()}
    return norm, ok, totals


def assign(norm, marker_sets, stats):
    """배정. 정규화 기준(stats)은 **데이터셋 전체 세포**에서 구한다.

    샘플 안에서만 z-점수를 내면 어느 샘플이든 '상대적으로 높은' 세포가 같은 비율로 나와
    **절대 조성이 사라진다**. 실제로 그렇게 했더니 day 0 전구세포 오가노이드와
    day 21 분화 오가노이드의 조성이 거의 같게 나왔다. 그래서 평균·표준편차를 전체에서 공유한다.
    """
    types = list(marker_sets)
    n = len(next(iter(norm.values())))
    z = {}
    for g, x in norm.items():
        mu, sd = stats.get(g, (0.0, 1.0))
        z[g] = (x - mu) / sd if sd > 0 else np.zeros_like(x)
    scores = np.vstack([
        np.mean([z[m] for m in marker_sets[t] if m in z], axis=0)
        if any(m in z for m in marker_sets[t]) else np.zeros(n)
        for t in types])
    lab = np.array([types[b] for b in scores.argmax(axis=0)], dtype=object)
    top = np.sort(scores, axis=0)
    margin = top[-1] - top[-2]
    lab[scores.max(axis=0) < MIN_SCORE] = "unassigned"
    found = sum(1 for t in types if any(m in z for m in marker_sets[t]))
    return lab, margin, found, len(types)


def load_grouped(ds, spec):
    """행렬 하나 + 세포별 메타데이터 → {샘플 이름: (유전자이름, 조밀행렬)}.

    세포 수가 많지 않은 플레이트 기반 자료를 가정한다. 아주 커지면 그룹별로 나눠 읽어야 한다.
    """
    import gzip
    from scipy.io import mmread
    d = RAW / ds
    genes = np.array([l.split("\t")[0].strip() for l in gzip.open(d / spec["genes"], "rt")])
    with gzip.open(d / spec["meta"], "rt") as f:
        rows = [l.rstrip("\n").split("\t") for l in f]
    hdr, body = rows[0], rows[1:]
    idx = [hdr.index(c) for c in spec["group_by"]]
    labels = ["_".join(r[i] for i in idx) for r in body]
    M = mmread(d / spec["mtx"]).tocsr()
    if M.shape[0] != len(genes):          # 세포 x 유전자로 저장된 경우
        M = M.T.tocsr()
    if M.shape[1] != len(labels):
        raise SystemExit(f"{ds}: 행렬 {M.shape} 와 메타데이터 {len(labels)} 세포가 안 맞는다")
    out = {}
    for name in sorted(set(labels)):
        cols = [i for i, x in enumerate(labels) if x == name]
        out[name] = (genes, M[:, cols].toarray().astype(np.float32))
    return out


def main():
    ids = sys.argv[1:] or [k for k in SOURCES if (RAW / k).exists()]
    dest = OUTPUT / "decon"
    dest.mkdir(parents=True, exist_ok=True)

    for ds in ids:
        spec = SOURCES.get(ds)
        if spec is None:
            print(f"{ds}: SOURCES 에 읽는 법이 없다 — 추가해야 한다", file=sys.stderr)
            continue
        marker_sets, cls_of = markers_for(spec["tissue"])
        wanted = {m for ms in marker_sets.values() for m in ms}
        # 1패스: 전부 모아 정규화 기준을 공유한다 (샘플별 z-점수는 절대 조성을 지운다)
        got = {}
        if spec["fmt"] == "mtx_grouped":
            for name, (genes, mat) in load_grouped(ds, spec).items():
                res = collect_matrix(genes, mat, wanted)
                if res is None:
                    print(f"  {name}: QC 통과 세포 없음", file=sys.stderr)
                    continue
                got[(name, spec["species"](None))] = res
        else:
            src = RAW / ds / "_extracted"
            if not src.exists():
                src = RAW / ds
            files = sorted(src.glob(spec["glob"]))
            if not files:
                print(f"{ds}: {spec['glob']} 없음 ({src})", file=sys.stderr)
                continue
            for fp in files:
                m = re.match(spec["name"], fp.name)
                if m is None:
                    print(f"  {fp.name}: 이름 규칙에 안 맞음 — 건너뜀", file=sys.stderr)
                    continue
                res = collect(fp, spec["fmt"], wanted)
                if res is None:
                    print(f"  {fp.name}: QC 통과 세포 없음", file=sys.stderr)
                    continue
                got[(m.group(1), spec["species"](m))] = res
        # 정규화 기준은 **종별로** 낸다. 사람과 생쥐를 한 분포에 넣으면 같은 유전자 기호라도
        # 발현 척도가 달라 한쪽이 통째로 밀린다 (2026-12-10 에 찾은 버그).
        pooled = {}
        for species in {sp for _, sp in got}:
            ps = {}
            for g in wanted:
                vals = [r[0][g] for (smp, sp), r in got.items() if sp == species and g in r[0]]
                if vals:
                    allv = np.concatenate(vals)
                    ps[g] = (float(allv.mean()), float(allv.std()))
            pooled[species] = ps
        # 2패스: 같은 종 안에서 공유한 기준으로 배정
        comp, cls, qc = {}, {}, {}
        for (sample, species), (norm, ok, totals) in got.items():
            lab, margin, found, ntypes = assign(norm, marker_sets, pooled[species])
            key = (species, sample)
            comp[key] = pd.Series(lab).value_counts(normalize=True)
            c = pd.Series([cls_of.get(x, "unassigned") for x in lab]).value_counts(normalize=True)
            cls[key] = c
            qc[key] = {"cells_total": int(len(totals)), "cells_qc": int(ok.sum()),
                       "unassigned_frac": round(float((lab == "unassigned").mean()), 3),
                       "median_margin": round(float(np.median(margin)), 3),
                       "celltypes_with_markers": f"{found}/{ntypes}",
                       "median_counts": float(np.median(totals[ok]))}
            print(f"  {ds} {sample:34} ({species:5}) 세포 {int(ok.sum()):5} "
                  f"unassigned {(lab == 'unassigned').mean():5.1%}  "
                  + " ".join(f"{k[:5]} {v:.2f}" for k, v in c.sort_index().items()))

        for species in sorted({k[0] for k in comp}):
            sel = {k[1]: v for k, v in comp.items() if k[0] == species}
            selc = {k[1]: v for k, v in cls.items() if k[0] == species}
            selq = {k[1]: v for k, v in qc.items() if k[0] == species}
            pd.DataFrame(sel).fillna(0).to_csv(dest / f"{ds}_{species}_composition.csv")
            pd.DataFrame(selc).fillna(0).to_csv(dest / f"{ds}_{species}_class.csv")
            pd.DataFrame(selq).T.to_csv(dest / f"{ds}_{species}_annotation_qc.csv")
            print(f"{ds}/{species}: 샘플 {len(sel)}개 -> {ds}_{species}_composition.csv · _class.csv")


if __name__ == "__main__":
    main()
