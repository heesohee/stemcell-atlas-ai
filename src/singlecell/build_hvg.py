"""전사체 전체에서 HVG 를 뽑아 군집하고, 군집 단위로 세포 유형을 배정한다.

실행: python3 src/singlecell/build_hvg.py [데이터셋ID ...]
출력: results/decon/<ds>_<species>_class.csv  (build_reference.py 와 같은 형식)

왜 다시 만드는가 (AI-01):
    build_reference.py 는 **마커 유전자만** 읽는다(조직당 30개 남짓). 메모리는 아끼지만,
    한 마커 집합이 표본 전체에 유도된 샘플에서는 그게 분산의 거의 전부를 차지해
    다른 세포 유형이 전부 지워진다. 2026-12-10 에 임계값 7개 조합과 마커공간 군집을
    모두 돌려 봤지만 사전 등록 기준 8개 중 3개를 넘지 못했고, C7(증식 세포가 0인 샘플
    없음)은 **한 번도** 통과하지 못했다. 임계값은 배정을 unassigned 로 바꿀 뿐
    pit 으로 찍힌 세포를 proliferating 으로 만들지 못하기 때문이다.

    병목은 표현이었다. 그래서 여기서는 전사체 전체에서 변동이 큰 유전자(HVG)를 뽑아
    그 공간에서 군집한 뒤, **군집 단위로** 마커 점수를 매겨 배정한다. 세포 하나하나를
    argmax 로 찍지 않으므로 한 마커가 전역으로 올라가도 하위 집단이 살아남는다.

왜 scanpy 를 쓰지 않는가:
    청크 리더는 build_reference.py 에 이미 있고 PCA·KMeans 는 sklearn 에 있다.
    초기 MVP 에 의존성을 더 들이지 않는다(엔지니어링 원칙 13). 전체 전사체를 한꺼번에
    메모리에 올리지 않도록 3 패스로 흘려 읽는다.

판정 기준은 손대지 않는다:
    docs/analysis/annotation_criteria.md 의 8개 기준은 이 작업 **전에** 고정된 것이고
    여기서 바꾸지 않는다. 결과는 check_annotation.py 로 잰다.
"""
import csv
import pathlib
import re
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                            if (p / "pyproject.toml").exists()) / "src"))
from paths import OUTPUT, RAW                                        # noqa: E402
from singlecell.build_reference import (MIN_COUNTS, MIN_SCORE, READERS,  # noqa: E402
                                        SOURCES, load_grouped, markers_for)

N_HVG = 2000        # 군집에 쓸 고변동 유전자 수
N_PC = 30           # PCA 차원
SEED = 0
CHUNK = 2000
MIN_CELLS_CLUSTER = 20   # 이보다 작은 군집은 이웃에 흡수하지 않고 그대로 둔다


def chunk_source(ds, spec, fp=None, mem=None):
    """세 번 돌려도 같은 청크를 내주는 생성기 팩토리.

    mem 이 있으면 (이미 메모리에 있는 행렬) 그걸 잘라 내주고,
    없으면 파일을 다시 연다. 전사체 전체를 한 번에 안 올리기 위해서다.
    """
    if mem is not None:
        genes, mat = mem

        def gen():
            for i in range(0, mat.shape[0], CHUNK):
                yield genes[i:i + CHUNK], mat[i:i + CHUNK]
        return gen
    read = READERS[spec["fmt"]]
    return lambda: read(fp)


def hvg_matrix(get_chunks, wanted):
    """3 패스. (HVG 이름, HVG 행렬, 마커 정규화값, QC 마스크, 총카운트) 를 돌려준다.

    1패스 총카운트 → 2패스 유전자별 평균·분산 → 3패스 HVG·마커 행만 수집.
    분산은 log-CP10K 에서 낸다(평균 의존성을 줄이려 log 를 먼저 씌운다).
    """
    # 1패스
    totals = None
    for _, vals in get_chunks():
        s = vals.sum(axis=0)
        totals = s if totals is None else totals + s
    if totals is None:
        return None
    ok = totals >= MIN_COUNTS
    if ok.sum() < MIN_CELLS_CLUSTER:
        return None
    tt = totals[ok]

    # 2패스: 유전자별 평균·분산 (스칼라 2개만 들고 있는다)
    mean, var, names = [], [], []
    for genes, vals in get_chunks():
        v = np.log1p(vals[:, ok] / tt * 1e4)
        names.append(np.array([g.upper() for g in genes]))
        mean.append(v.mean(axis=1))
        var.append(v.var(axis=1))
    names = np.concatenate(names)
    mean = np.concatenate(mean)
    var = np.concatenate(var)

    # 발현이 거의 없는 유전자는 뺀다. 그 다음 분산 상위 N_HVG.
    live = mean > 0.01
    order = np.argsort(-var[live])[:N_HVG]
    hvg = set(names[live][order])

    # 3패스: HVG 와 마커 행만 수집
    want = hvg | set(wanted)
    rows, seen = {}, set()
    for genes, vals in get_chunks():
        for i, g in enumerate(genes):
            G = g.upper()
            if G in want and G not in seen:
                seen.add(G)
                rows[G] = np.log1p(vals[i, ok] / tt * 1e4)
    hvg_names = [g for g in hvg if g in rows]
    if len(hvg_names) < N_PC:
        return None
    X = np.vstack([rows[g] for g in hvg_names]).T          # 세포 x HVG
    norm = {g: rows[g] for g in wanted if g in rows}
    return hvg_names, X, norm, ok, totals


def cluster(X, n_cells):
    """HVG 공간에서 PCA 후 KMeans. k 는 세포 수에 따라 정한다 (결과를 보고 고르지 않는다)."""
    from sklearn.cluster import KMeans
    from sklearn.decomposition import PCA
    k = int(min(12, max(4, n_cells // 200)))
    npc = int(min(N_PC, X.shape[1] - 1, n_cells - 1))
    Z = PCA(n_components=npc, random_state=SEED).fit_transform(
        (X - X.mean(axis=0)) / (X.std(axis=0) + 1e-9))
    return KMeans(n_clusters=k, n_init=10, random_state=SEED).fit_predict(Z), k


def assign_clusters(labels_k, norm, marker_sets, stats):
    """**군집 단위로** 배정한다. 세포별 argmax 가 아니라 군집 평균 z 로 유형을 고른다."""
    types = list(marker_sets)
    z = {}
    for g, x in norm.items():
        mu, sd = stats.get(g, (0.0, 1.0))
        z[g] = (x - mu) / sd if sd > 0 else np.zeros_like(x)
    out = np.empty(len(labels_k), dtype=object)
    per_cluster = {}
    for c in np.unique(labels_k):
        m = labels_k == c
        sc = {}
        for t in types:
            vals = [z[g][m].mean() for g in marker_sets[t] if g in z]
            sc[t] = float(np.mean(vals)) if vals else -np.inf
        best = max(sc, key=sc.get)
        score = sc[best]
        # 마커 점수가 공유 기준(MIN_SCORE)에 못 미치는 군집은 억지로 이름 붙이지 않는다.
        if score < MIN_SCORE:
            best = "unassigned"
        out[m] = best
        per_cluster[int(c)] = (best, score, int(m.sum()))
    found = sum(1 for t in types if any(g in z for g in marker_sets[t]))
    return out, per_cluster, found, len(types)


def main():
    ids = sys.argv[1:] or [k for k in SOURCES if (RAW / k).exists()]
    dest = OUTPUT / "decon"
    dest.mkdir(parents=True, exist_ok=True)

    for ds in ids:
        spec = SOURCES.get(ds)
        if spec is None:
            print(f"{ds}: SOURCES 에 읽는 법이 없다", file=sys.stderr)
            continue
        marker_sets, cls_of = markers_for(spec["tissue"])
        wanted = {m for ms in marker_sets.values() for m in ms}

        got = {}
        if spec["fmt"] == "mtx_grouped":
            for name, (genes, mat) in load_grouped(ds, spec).items():
                r = hvg_matrix(chunk_source(ds, spec, mem=(genes, mat)), wanted)
                if r is None:
                    print(f"  {name}: 세포가 부족하거나 HVG 를 못 뽑음", file=sys.stderr)
                    continue
                got[(name, spec["species"](None))] = r
        else:
            src = RAW / ds / "_extracted"
            if not src.exists():
                src = RAW / ds
            for fp in sorted(src.glob(spec["glob"])):
                m = re.match(spec["name"], fp.name)
                if m is None:
                    continue
                r = hvg_matrix(chunk_source(ds, spec, fp=fp), wanted)
                if r is None:
                    print(f"  {fp.name}: 세포가 부족하거나 HVG 를 못 뽑음", file=sys.stderr)
                    continue
                got[(m.group(1), spec["species"](m))] = r
        if not got:
            continue

        # 정규화 기준은 종별로 (F1 에서 찾은 버그 — 종을 섞으면 한쪽이 통째로 밀린다)
        pooled = {}
        for species in {sp for _, sp in got}:
            ps = {}
            for g in wanted:
                vals = [r[2][g] for (s, sp), r in got.items() if sp == species and g in r[2]]
                if vals:
                    allv = np.concatenate(vals)
                    ps[g] = (float(allv.mean()), float(allv.std()))
            pooled[species] = ps

        comp, cls, qc = {}, {}, {}
        for (sample, species), (hvg_names, X, norm, ok, totals) in got.items():
            labels_k, k = cluster(X, X.shape[0])
            lab, per_c, found, ntypes = assign_clusters(labels_k, norm, marker_sets,
                                                        pooled[species])
            key = (species, sample)
            comp[key] = pd.Series(lab).value_counts(normalize=True)
            cls[key] = pd.Series([cls_of.get(x, "unassigned") for x in lab]
                                 ).value_counts(normalize=True)
            qc[key] = {"cells_total": int(len(totals)), "cells_qc": int(ok.sum()),
                       "unassigned_frac": round(float((lab == "unassigned").mean()), 3),
                       "n_hvg": len(hvg_names), "k": k,
                       "n_types_used": len({v[0] for v in per_c.values()}),
                       "celltypes_with_markers": f"{found}/{ntypes}"}
            print(f"  {ds} {sample:30} ({species:5}) 세포 {int(ok.sum()):5} "
                  f"HVG {len(hvg_names):4} k={k:2} 유형 {len({v[0] for v in per_c.values()})}")

        for species in sorted({k[0] for k in comp}):
            sel = {k[1]: v for k, v in comp.items() if k[0] == species}
            selc = {k[1]: v for k, v in cls.items() if k[0] == species}
            selq = {k[1]: v for k, v in qc.items() if k[0] == species}
            pd.DataFrame(sel).fillna(0).to_csv(dest / f"{ds}_{species}_composition.csv")
            pd.DataFrame(selc).fillna(0).to_csv(dest / f"{ds}_{species}_class.csv")
            pd.DataFrame(selq).T.to_csv(dest / f"{ds}_{species}_annotation_qc.csv")
            print(f"{ds}/{species}: 샘플 {len(sel)}개 -> _composition.csv · _class.csv · _annotation_qc.csv")
    return 0


if __name__ == "__main__":
    sys.exit(main())
