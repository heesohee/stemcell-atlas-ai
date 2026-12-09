"""STO-01 bulk 에서 세포 구성을 추정하고, 같은 연구의 scRNA 실측(STO-02)과 비교한다.

실행: python3 research/analysis/decon/run_decon.py
입력: .input/processed/expr/STO-01_<species>_expr.csv (FPKM, Ensembl)
      .input/processed/sc/STO-02_<species>_signature.csv (CP10K, 유전자 기호)
      research/.output/decon/STO-02_<species>_composition.csv (실측 비율)
출력: research/.output/decon/STO-01_<species>_estimated.csv   추정 비율
      research/.output/decon/compare_<species>.csv            조건별 추정 vs 실측
      research/.output/decon/summary.csv

**플랫폼 차이 문제**: bulk 는 FPKM(유전자 길이로 나눔), scRNA signature 는 CP10K(3' 계수라 길이 보정 없음).
유전자마다 일정한 비례 상수가 끼어 있어 그대로 NNLS 를 돌리면 긴 유전자가 과소평가된다.
→ **대조군으로 보정한다**: 대조 조건은 scRNA 로 구성을 이미 아니까,
   factor_g = bulk_대조_g / (S @ p_실측대조)_g 로 유전자별 상수를 구하고, 나머지 조건에 적용한다.
   보정은 대조 하나로만 하고 **나머지 조건은 예측 대상으로 남긴다** (대조는 정의상 완벽히 맞으므로 평가에서 뺀다).
비교를 위해 보정 없는 방식(CIBERSORT 식 표준화)도 함께 돌려 차이를 적는다.
"""
import json
import pathlib
import sys
import urllib.parse
import urllib.request

import numpy as np
import pandas as pd
from scipy.optimize import nnls

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents if (p / "paths.py").exists())))
from paths import CONDITIONS, EXPR, OUTPUT, SC  # noqa: E402

DEST = OUTPUT / "decon"
PREFIX = {"human": "ENSG", "mouse": "ENSMUSG"}
# STO-01 bulk 군 ↔ STO-02 scRNA 샘플 (같은 연구의 같은 배지)
MATCH = {
    "mouse": {"control": "WT", "bmp4_isx9": "BI", "egf_bmp4": "EB", "nrc": "NRC"},
    "human": {"control": "WT", "bim": "BI", "egf_bmp4": "EB", "ixa": "IX"},
}
N_PER_TYPE = 100


def symbols_to_ensembl(symbols, species):
    """기호 → Ensembl id. 종 접두어로 거른다 (mygene 이 다른 종 id 를 섞어 준다 — deg/README 5번)."""
    want = PREFIX[species]
    out = {}
    syms = list(symbols)
    for i in range(0, len(syms), 900):
        req = urllib.request.Request(
            "https://mygene.info/v3/query",
            data=urllib.parse.urlencode({"q": ",".join(syms[i:i + 900]), "scopes": "symbol",
                                         "fields": "ensembl.gene,symbol", "species": species}).encode(),
            headers={"Content-Type": "application/x-www-form-urlencoded"})
        for hit in json.load(urllib.request.urlopen(req, timeout=120)):
            ens = hit.get("ensembl")
            if not ens:
                continue
            cands = [e["gene"] for e in (ens if isinstance(ens, list) else [ens])]
            good = [g for g in cands if g.startswith(want)]
            if good:
                out.setdefault(hit.get("query", ""), good[0])
    return out


def pick_signature_genes(S):
    """유형마다 특이적이고 충분히 발현되는 유전자를 고른다."""
    expressed = S[S.max(axis=1) > 1]
    frac = expressed.div(expressed.sum(axis=1), axis=0)     # 유형별 비중
    chosen = set()
    for t in S.columns:
        cand = frac[frac[t] > 0.3].index
        chosen |= set(expressed.loc[cand, t].sort_values(ascending=False).head(N_PER_TYPE).index)
    return sorted(chosen)


def deconvolve(b, S):
    """NNLS 로 비율 추정 (합 1 로 정규화)."""
    p, _ = nnls(S.values, b.values)
    return pd.Series(p / p.sum() if p.sum() > 0 else p, index=S.columns)


def main():
    rows, summary = [], []
    for species, match in MATCH.items():
        key = f"STO-01_{species}"
        S = pd.read_csv(SC / f"STO-02_{species}_signature.csv", index_col=0)
        obs = pd.read_csv(DEST / f"STO-02_{species}_composition.csv", index_col=0).fillna(0)
        obs = obs.drop(index=[i for i in obs.index if i == "unassigned"])
        obs = obs / obs.sum()                                  # unassigned 빼고 다시 합 1
        bulk = pd.read_csv(EXPR / f"{key}_expr.csv", index_col=0).apply(pd.to_numeric, errors="coerce")
        link = pd.read_csv(EXPR / f"{key}_samples.csv").set_index("column")["sample_id"]
        cond = pd.read_csv(CONDITIONS).set_index("sample_id")
        grp = link.map(cond["group"])

        genes = pick_signature_genes(S)
        ens = symbols_to_ensembl(genes, species)
        use = [(g, ens[g]) for g in genes if g in ens and ens[g] in bulk.index]
        Ssub = S.loc[[g for g, _ in use]]
        Bsub = bulk.loc[[e for _, e in use]]
        Bsub.index = Ssub.index
        # 군별 평균 bulk
        Bg = Bsub.T.groupby(grp.reindex(Bsub.columns).values).mean().T
        common = [t for t in S.columns if t in obs.index]
        Ssub, obs = Ssub[common], obs.loc[common]

        # --- 대조군으로 유전자별 플랫폼 상수 보정
        ctrl_b, ctrl_s = match["control"], "control"
        pred_ctrl = Ssub.values @ obs[ctrl_b].values
        with np.errstate(divide="ignore", invalid="ignore"):
            factor = np.where(pred_ctrl > 0, Bg[ctrl_s].values / pred_ctrl, np.nan)
        ok = np.isfinite(factor) & (factor > 0)
        Scal = Ssub[ok].mul(factor[ok], axis=0)
        print(f"\n== {species}: signature 유전자 {len(use)}개 중 보정 가능 {ok.sum()}개, "
              f"세포유형 {len(common)}개")

        for g, sc in match.items():
            if g not in Bg.columns or sc not in obs.columns:
                print(f"  {g}: bulk 또는 scRNA 쪽에 없음 — 건너뜀", file=sys.stderr)
                continue
            est_cal = deconvolve(Bg[g][ok], Scal)
            z = lambda d: (d - d.mean()) / d.std()               # noqa: E731  CIBERSORT 식
            est_raw = deconvolve(z(Bg[g]), Ssub.apply(z))
            o = obs[sc]
            for t in common:
                rows.append({"species": species, "group": g, "sc_sample": sc, "celltype": t,
                             "observed": round(float(o[t]), 4),
                             "est_calibrated": round(float(est_cal.get(t, 0)), 4),
                             "est_raw": round(float(est_raw.get(t, 0)), 4)})
            base = obs[match["control"]][common]          # '대조군과 같다'고 찍는 기준선
            summary.append({
                "species": species, "group": g, "is_calibration": g == "control",
                "true_shift": round(float(np.abs(o[common] - base).mean()), 3),
                "r_base": round(float(np.corrcoef(o[common], base)[0, 1]), 3),
                "mae_base": round(float(np.abs(o[common] - base).mean()), 3),
                "r_cal": round(float(np.corrcoef(o[common], est_cal[common])[0, 1]), 3),
                "mae_cal": round(float(np.abs(o[common] - est_cal[common]).mean()), 3),
                "r_raw": round(float(np.corrcoef(o[common], est_raw[common])[0, 1]), 3),
                "mae_raw": round(float(np.abs(o[common] - est_raw[common]).mean()), 3)})

    df, sm = pd.DataFrame(rows), pd.DataFrame(summary)
    DEST.mkdir(parents=True, exist_ok=True)
    df.to_csv(DEST / "compare.csv", index=False)
    sm.to_csv(DEST / "summary.csv", index=False)
    print("\n조건별 — 추정 vs 실측 (control 은 보정에 쓴 조건이라 평가에서 뺀다)")
    print(sm.to_string(index=False))
    test = sm[~sm.is_calibration]
    print(f"\n평가 대상 {len(test)}개 조건 평균:  보정 r={test.r_cal.mean():.2f} MAE={test.mae_cal.mean():.3f}"
          f"   |  보정없음 r={test.r_raw.mean():.2f} MAE={test.mae_raw.mean():.3f}"
          f"   |  기준선(대조군 그대로) MAE={test.mae_base.mean():.3f}")
    win = int((test.mae_raw < test.mae_base).sum())
    print(f"디컨볼루션이 기준선보다 나은 조건: {win}/{len(test)}"
          + ("  → 기준선을 못 이긴다. 조성 추정에 쓸 수 없다." if win <= len(test) / 2 else ""))
    print(f"-> {DEST}")


if __name__ == "__main__":
    main()
