"""주석이 사전 등록한 기준을 통과하는지 본다.

실행: python3 src/singlecell/check_annotation.py
입력: results/decon/*_class.csv · *_composition.csv · *_annotation_qc.csv
출력: 화면 표 + results/decon/criteria_check.csv

기준은 docs/analysis/annotation_criteria.md 에 **값을 고치기 전에** 적어 두었다.
이 파일은 그 기준을 코드로 옮긴 것뿐이다. 기준을 여기서 바꾸지 않는다.
"""
import pathlib
import sys

import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents
                            if (p / "pyproject.toml").exists()) / "src"))
from paths import OUTPUT  # noqa: E402

DECON = OUTPUT / "decon"
STEMISH = ["stem_progenitor", "proliferating"]


def _load(pattern):
    out = {}
    for fp in sorted(DECON.glob(pattern)):
        ds, species = fp.name.split("_")[0], fp.name.split("_")[1]
        out[(ds, species)] = pd.read_csv(fp, index_col=0)
    return out


def main():
    cls, comp = _load("*_class.csv"), _load("*_composition.csv")
    qc = {k: v for k, v in _load("*_annotation_qc.csv").items()}

    def frac(ds, species, sample, rows):
        d = cls.get((ds, species))
        if d is None or sample not in d.columns:
            return None
        return float(sum(d.loc[r, sample] for r in rows if r in d.index))

    def ctype(ds, species, sample, t):
        d = comp.get((ds, species))
        if d is None or sample not in d.columns or t not in d.index:
            return None
        return float(d.loc[t, sample])

    res = []
    def check(cid, what, got, ok):
        res.append({"기준": cid, "확인": what,
                    "값": "없음" if got is None else (got if isinstance(got, str) else round(got, 3)),
                    "통과": "—" if got is None else ("✅" if ok else "❌")})

    # C1 · C3 양성 대조 — 분화 완료 조직
    for cid, (ds, sp, s) in {"C1": ("LUN-17", "human", "4429-TF-2"),
                             "C3": ("HRT-06", "human", "EHT_VM_m12")}.items():
        v = frac(ds, sp, s, ["differentiated"])
        check(cid, f"{s} differentiated ≥ 0.80", v, v is not None and v >= 0.80)

    # C2 · C4 음성 대조 — 분화 전
    for cid, (ds, sp, s) in {"C2": ("LUN-17", "human", "2379-TF-1"),
                             "C4": ("HRT-06", "human", "EB_shared_d4")}.items():
        v = frac(ds, sp, s, STEMISH)
        check(cid, f"{s} stem+prolif ≥ 0.50", v, v is not None and v >= 0.50)

    # C5 방향성 — 벽세포 배지가 벽세포를 늘린다
    bi, wt = ctype("STO-02", "mouse", "BI", "parietal"), ctype("STO-02", "mouse", "WT", "parietal")
    check("C5", "BI parietal > WT parietal",
          None if bi is None or wt is None else f"{bi:.3f} vs {wt:.3f}",
          bi is not None and wt is not None and bi > wt)

    # C6 종 간 unassigned 비율
    worst, worst_ds = 1.0, "—"
    for ds in {k[0] for k in qc}:
        vals = {k[1]: qc[k]["unassigned_frac"].median() for k in qc if k[0] == ds}
        if len(vals) < 2:
            continue
        lo, hi = min(vals.values()), max(vals.values())
        r = hi / lo if lo > 0 else float("inf")
        if r > worst:
            worst, worst_ds = r, f"{ds} {vals}"
    check("C6", f"종 간 unassigned 비율 ≤ 3배 ({worst_ds})",
          None if worst == 1.0 and worst_ds == "—" else worst, worst <= 3)

    # C7 증식 세포가 사라지지 않는다
    zero = [f"{k[0]}/{k[1]}/{s}" for k, d in cls.items() if "proliferating" in d.index
            for s in d.columns if d.loc["proliferating", s] == 0]
    check("C7", f"proliferating = 0 인 샘플 없음 ({len(zero)}개)",
          ", ".join(zero[:3]) + ("…" if len(zero) > 3 else "") if zero else "없음", not zero)

    # C8 한 유형이 샘플을 삼키지 않는다
    sat = [(f"{k[0]}/{k[1]}/{s}", d[s].idxmax(), d[s].max())
           for k, d in comp.items() for s in d.columns if d[s].max() >= 0.95]
    check("C8", f"한 유형 ≥ 0.95 인 샘플 없음 ({len(sat)}개)",
          ", ".join(f"{a} {b} {c:.3f}" for a, b, c in sat[:3]) if sat else "없음", not sat)

    df = pd.DataFrame(res)
    print(df.to_string(index=False))
    npass = (df["통과"] == "✅").sum()
    print(f"\n통과 {npass}/8")
    DECON.mkdir(parents=True, exist_ok=True)
    df.to_csv(DECON / "criteria_check.csv", index=False)
    return 0 if npass == 8 else 1


if __name__ == "__main__":
    sys.exit(main())
