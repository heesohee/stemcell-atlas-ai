"""트랙 F 평가 — 지표 · 기준선 · 진단. 모든 Trial 이 이 모듈을 쓴다.

불러 쓰기:
    from evaluate import score, baseline_control, baseline_mean, feature_degeneracy

지표는 T00 에서 사전 등록한 대로 (research/improve/T00_baseline/README.md):
  주 지표 = 조건별 MAE 평균 (analysis/decon 과 같은 지표라 그 결과와 바로 비교된다)
  보조   = 조건별 Pearson r, 가장 큰 세포 유형의 비율 오차
평가는 대조군 조건을 빼고 한다 (대조군은 B0 의 입력이라 정의상 오차 0).
"""
import numpy as np
import pandas as pd


def score(pred, true, meta):
    """조건별 지표 표. pred · true: 조건 x 세포유형 (합 1). 대조군은 뺀다."""
    rows = []
    for k in true.index:
        if int(meta.loc[k, "is_control"]) == 1 or k not in pred.index:
            continue
        p, t = pred.loc[k].astype(float), true.loc[k].astype(float)
        top = t.idxmax()
        rows.append({
            "key": k, "species": meta.loc[k, "species"], "group": meta.loc[k, "group"],
            "mae": float(np.abs(p - t).mean()),
            "r": float(np.corrcoef(p, t)[0, 1]) if p.std() > 0 and t.std() > 0 else np.nan,
            "top_type": top, "top_err": float(abs(p[top] - t[top])),
        })
    return pd.DataFrame(rows).set_index("key")


def summarize(tbl):
    return {"mae": round(float(tbl["mae"].mean()), 4),
            "r": round(float(tbl["r"].mean()), 3),
            "top_err": round(float(tbl["top_err"].mean()), 4),
            "n_condition": int(len(tbl))}


def baseline_control(Y, meta):
    """B0 — 같은 종의 대조군 조성을 그대로 쓴다."""
    out = {}
    for k in Y.index:
        sp = meta.loc[k, "species"]
        ctrl = [c for c in Y.index if meta.loc[c, "species"] == sp and int(meta.loc[c, "is_control"]) == 1]
        if ctrl:
            out[k] = Y.loc[ctrl[0]]
    return pd.DataFrame(out).T


def baseline_mean(Y, meta):
    """B1 — 같은 종의 전체 조건 평균. leave-one-out (자기 자신은 평균에서 뺀다)."""
    out = {}
    for k in Y.index:
        sp = meta.loc[k, "species"]
        others = [c for c in Y.index if meta.loc[c, "species"] == sp and c != k]
        if others:
            m = Y.loc[others].mean()
            out[k] = m / m.sum()
    return pd.DataFrame(out).T


def feature_degeneracy(X, Y, meta):
    """특징 벡터가 조건을 구분하는지 본다.

    같은 특징 벡터인데 라벨(조성)이 다른 쌍이 있으면, 그 쌍은 **어떤 모델로도 구분할 수 없다**.
    이게 있으면 성능의 상한이 먼저 정해지므로 모델을 만들기 전에 알아야 한다.
    """
    evalk = [k for k in X.index if int(meta.loc[k, "is_control"]) == 0 or True]
    pairs = []
    for i, a in enumerate(evalk):
        for b in evalk[i + 1:]:
            if (meta.loc[a, "species"], meta.loc[a, "study"]) != (meta.loc[b, "species"], meta.loc[b, "study"]):
                continue
            xa, xb = X.loc[a].fillna(0), X.loc[b].fillna(0)
            if np.allclose(xa.values.astype(float), xb.values.astype(float)):
                diff = float(np.abs(Y.loc[a] - Y.loc[b]).mean())
                pairs.append({"a": a, "b": b, "label_mae_gap": round(diff, 4)})
    n_unique = len({tuple(X.loc[k].fillna(0).astype(float)) + (meta.loc[k, "species"], meta.loc[k, "study"])
                    for k in X.index})
    return pd.DataFrame(pairs), {"n_condition": len(X), "n_unique_feature": n_unique,
                                 "n_degenerate_pair": len(pairs)}


def noise_ceiling(X, Y, meta):
    """달성 가능한 하한 — 특징이 같은 조건끼리는 같은 값을 낼 수밖에 없다.

    특징 벡터가 같은 조건들을 한 묶음으로 보고 그 묶음의 평균 조성을 예측값으로 쓴다.
    이것이 **어떤 모델도 넘을 수 없는 하한**이다(특징이 가진 정보의 끝).
    기준선(T00)과 이 하한 사이가 모델이 실제로 쓸 수 있는 공간이다.
    """
    groups = {}
    for k in X.index:
        sig = (meta.loc[k, "species"], meta.loc[k, "study"],
               tuple(np.round(X.loc[k].fillna(0).astype(float), 6)))
        groups.setdefault(sig, []).append(k)
    pred = {}
    for members in groups.values():
        m = Y.loc[members].mean()
        for k in members:
            pred[k] = m / m.sum()
    return pd.DataFrame(pred).T
