"""DEG 결과를 알려진 표적 유전자로 검증한다 (파이프라인이 맞게 돌았는지 확인).

실행: python3 research/analysis/deg/check_markers.py
입력: research/.output/deg/<key>__<contrast>_vs_control.csv
출력: research/.output/deg/marker_check.csv · 화면 표

유전자 기호 → Ensembl id 는 mygene.info 에서 받아온다 (id 를 코드에 적어 두지 않는다 — 틀리면 조용히 잘못된 결론이 나온다).
표적은 "이 경로를 건드리면 이 방향으로 움직여야 한다"가 교과서 수준으로 알려진 것만 쓴다.
"""
import csv
import json
import pathlib
import sys
import urllib.parse
import urllib.request

import pandas as pd

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents if (p / "paths.py").exists())))
from paths import OUTPUT  # noqa: E402

DEG = OUTPUT / "deg"

# (표적 묶음, 종, 유전자, 기대 방향) — 기대 방향은 '그 경로 활성이 올라갈 때'
WNT_TARGETS = ["AXIN2", "NOTUM", "NKD1", "RNF43", "LGR5", "ASCL2", "SP5", "TBX3"]
BMP_TARGETS = ["ID1", "ID2", "ID3", "SMAD6", "SMAD7", "BAMBI", "MSX1", "MSX2"]

# 대조별로 '어느 경로가 어느 방향으로 움직였나' (catalog/conditions.csv 의 delta 와 같아야 한다)
CONTRASTS = {
    ("LIV-01", "minus_wnt"): ("WNT", -1), ("LIV-01", "minus_rspo"): ("WNT", -1),
    ("LIV-01", "minus_wnt_rspo"): ("WNT", -1),
    ("STO-01_mouse", "bmp4"): ("BMP", +1), ("STO-01_mouse", "noggin_wd"): ("BMP", +1),
    ("STO-01_mouse", "noggin_wd_bmp4"): ("BMP", +1), ("STO-01_mouse", "egf_bmp4"): ("BMP", +1),
    ("STO-01_mouse", "nrc"): ("WNT", +1), ("STO-01_mouse", "nrca"): ("WNT", +1),
    ("STO-01_human", "egf_bmp4"): ("BMP", +1), ("STO-01_human", "ixa"): ("WNT", +1),
}
SETS = {"WNT": WNT_TARGETS, "BMP": BMP_TARGETS}
SPECIES = {"LIV-01": "human", "STO-01_mouse": "mouse", "STO-01_human": "human"}


PREFIX = {"human": "ENSG", "mouse": "ENSMUSG"}


def ensembl_ids(symbols, species):
    """mygene.info 로 기호 → Ensembl gene id.

    mygene 은 한 hit 안에 여러 종의 Ensembl id 를 담아 줄 때가 있다 (species 를 줘도).
    실제로 생쥐 Id1 을 물었더니 ENSMSIG…, Id3 은 ENSFALG…(딱새) 가 돌아왔다.
    그대로 쓰면 '행렬에 없음'으로 조용히 넘어가 검증이 무력해지므로 **접두어로 거른다**.
    """
    want = PREFIX[species]
    req = urllib.request.Request(
        "https://mygene.info/v3/query",
        data=urllib.parse.urlencode({"q": ",".join(symbols), "scopes": "symbol",
                                     "fields": "ensembl.gene,symbol,taxid", "species": species}).encode(),
        headers={"Content-Type": "application/x-www-form-urlencoded"})
    out = {}
    for hit in json.load(urllib.request.urlopen(req, timeout=60)):
        ens = hit.get("ensembl")
        if not ens:
            continue
        cands = [e["gene"] for e in (ens if isinstance(ens, list) else [ens])]
        good = [g for g in cands if g.startswith(want)]
        if not good:
            print(f"  경고: {hit.get('query')} → {cands} 에 {want} 로 시작하는 id 없음 (건너뜀)",
                  file=sys.stderr)
            continue
        out.setdefault(hit.get("query", "").upper(), good[0])
    return out


def main():
    cache = {}
    rows = []
    for (key, contrast), (pathway, direction) in CONTRASTS.items():
        fp = DEG / f"{key}__{contrast}_vs_control.csv"
        if not fp.exists():
            print(f"없음: {fp.name}", file=sys.stderr)
            continue
        tt = pd.read_csv(fp).set_index("gene")
        sp = SPECIES[key]
        if (pathway, sp) not in cache:
            cache[(pathway, sp)] = ensembl_ids(SETS[pathway], sp)
        mapping = cache[(pathway, sp)]
        for sym, gid in mapping.items():
            if gid not in tt.index:
                rows.append({"key": key, "contrast": contrast, "pathway": pathway,
                             "expected": direction, "symbol": sym, "gene": gid,
                             "logFC": None, "fdr": None, "agrees": None, "note": "행렬에 없음"})
                continue
            r = tt.loc[gid]
            lfc = float(r["logFC"])
            agrees = (lfc > 0) == (direction > 0)
            rows.append({"key": key, "contrast": contrast, "pathway": pathway,
                         "expected": direction, "symbol": sym, "gene": gid,
                         "logFC": round(lfc, 2), "fdr": float(r["adj.P.Val"]),
                         "agrees": bool(agrees), "note": ""})
    df = pd.DataFrame(rows)
    df.to_csv(DEG / "marker_check.csv", index=False)

    sig = df[df["fdr"].notna() & (df["fdr"] < 0.05)]
    print("대조별 — 알려진 표적이 기대 방향으로 움직였나 (FDR<0.05 인 것만)\n")
    for (key, contrast), g in sig.groupby(["key", "contrast"]):
        ok = int(g["agrees"].sum())
        marks = " ".join(f"{s}{'+' if l > 0 else '-'}{'' if a else '(반대)'}"
                         for s, l, a in zip(g["symbol"], g["logFC"], g["agrees"]))
        print(f"  {key:13} {contrast:20} {ok}/{len(g)} 일치   {marks}")
    nosig = sorted(set(map(tuple, df[["key", "contrast"]].values)) - set(map(tuple, sig[["key", "contrast"]].values)))
    if nosig:
        print("\n  유의한 표적 없음:", ", ".join(f"{k}/{c}" for k, c in nosig))
    print(f"\n-> {DEG / 'marker_check.csv'}")


if __name__ == "__main__":
    main()
