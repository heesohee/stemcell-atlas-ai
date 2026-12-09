"""GEO 샘플 메타데이터 → 조건표 초안.

실행: python3 src/preprocessing/build_conditions.py LIV-01 STO-01 ...
입력: GEO (네트워크). 카탈로그 id → GSE 는 fetch.sh 의 표와 같아야 한다.
출력: results/dataset/conditions_draft_<id>.csv
      — sample_id · sample_title · characteristics 까지 채우고, 신호 경로 열은 비워 둔다.

신호 경로 열(pathway encoding)이 이 프로젝트의 핵심 큐레이션이다. 완성본은 data/metadata/conditions.csv.

두 가지를 지킨다.
1) **경로 수준**으로 적는다. 배지 이름(CK+DCI, ENR, WENR)이나 분자 이름(Wnt3a, CHIR, DKK)이 아니라
   경로로 적어야 조직이 달라도 같은 축에 놓인다 — 간의 Wnt3a 제거와 심장의 CHIR 투여가 같은 `d_wnt` 축.
2) **대조군 대비 변화(delta)**로 적는다. 절대 조성이 아니라 그 데이터셋의 대조군에서 얼마나 달라졌는지.
   기본 배지 조성은 GEO 메타데이터에 거의 없고 논문 Methods를 봐야 하는데, delta는 처리 설명만으로 정해진다.
   대조군 행은 전부 0, `is_control=1`.

부호는 **그 경로의 활성**이 기준이다 (분자를 넣었는지가 아니라).
  -1 = 활성이 내려감 (리간드 제거, 억제제 투여)      0 = 대조군과 같음 · 해당 없음
  +1 = 활성이 올라감 (리간드 투여, 억제제 제거)      +2 = 둘 다 (억제제 제거 + 리간드 투여) · 고용량
  예: Noggin 제거 → BMP 억제가 풀리므로 `d_bmp = +1`. Noggin 제거 + BMP4 투여 → `+2`.

열: d_wnt d_rspo d_bmp d_tgfb d_fgf d_egf d_mapk d_notch d_osm d_gc d_ra d_hh
  d_wnt   Wnt3a · CHIR99021(GSK3 억제) (+) / DKK · C59 · IWP (-)
  d_rspo  R-spondin — Wnt 리간드와 따로 둔다 (LGR5+ 줄기세포 유지의 핵심이고 따로 빼는 실험이 많다)
  d_bmp   BMP2/4/7 (+) / Noggin · LDN193189 (-)
  d_tgfb  TGF-beta · Activin (+) / A83-01 · SB431542 (-)
  d_fgf   FGF2/7/10 | d_egf  EGF | d_mapk  MEK·ERK 억제제(PD0325901 등)
  d_notch Notch 리간드 (+) / DAPT (-) | d_osm  Oncostatin M
  d_gc    글루코코르티코이드(덱사메타손 · 하이드로코르티손) | d_ra  레티노산 | d_hh  Hedgehog
확실하지 않으면 0으로 두고 note 에 근거와 의문을 적는다. 추측으로 채우지 않는다.
경로 열에 없는 처리(ISX-9, 메트포르민 등)는 전부 0 + note 에 적어 둔다.
"""
import csv
import pathlib
import re
import sys
import urllib.request

sys.path.insert(0, str(next(p for p in pathlib.Path(__file__).resolve().parents if (p / "pyproject.toml").exists()) / "src"))
from paths import OUTPUT  # noqa: E402

GSE = {  # fetch.sh 의 표와 같게 유지한다
    "STO-01": "GSE226195", "STO-02": "GSE226196", "LIV-01": "GSE186249", "LIV-03": "GSE228249",
    "LIV-06": "GSE111301", "LIV-08": "GSE63859", "LIV-09": "GSE123498", "LUN-05": "GSE184143",
    "LUN-06": "GSE184142", "LUN-09": "GSE142246", "LUN-03": "GSE171430", "HRT-03": "GSE148025",
    "HRT-04": "GSE209677", "HRT-05": "GSE239890", "HRT-06": "GSE263193", "SKM-03": "GSE131125",
    "SKM-02": "GSE147457", "BON-01": "GSE160787", "BON-02": "GSE242524",
}
PATHWAYS = ["wnt", "bmp", "tgfb", "fgf", "egf", "notch", "osm", "gc", "ra", "hh"]
COLS = ["dataset_id", "sample_id", "sample_title", "characteristics", "medium_name",
        "phase", "day", "cell_line", *PATHWAYS, "note"]


def gsm_table(gse):
    """GEO 시리즈의 샘플별 title · characteristics."""
    url = f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={gse}&targ=gsm&form=text&view=brief"
    text = urllib.request.urlopen(url, timeout=60).read().decode("utf8", "replace")
    out, cur = [], None
    for line in text.splitlines():
        m = re.match(r"\^SAMPLE = (\S+)", line)
        if m:
            cur = {"sample_id": m.group(1), "sample_title": "", "characteristics": []}
            out.append(cur)
        elif cur and line.startswith("!Sample_title = "):
            cur["sample_title"] = line.split(" = ", 1)[1]
        elif cur and line.startswith("!Sample_characteristics_ch1 = "):
            cur["characteristics"].append(line.split(" = ", 1)[1])
    return out


def main():
    ids = sys.argv[1:] or sorted(GSE)
    dest = OUTPUT / "dataset"
    dest.mkdir(parents=True, exist_ok=True)
    for ds in ids:
        if ds not in GSE:
            print(f"{ds}: GSE 표에 없음 (ArrayExpress · Zenodo 는 따로)", file=sys.stderr)
            continue
        rows = gsm_table(GSE[ds])
        fp = dest / f"conditions_draft_{ds}.csv"
        with open(fp, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=COLS)
            w.writeheader()
            for r in rows:
                w.writerow({"dataset_id": ds, "sample_id": r["sample_id"],
                            "sample_title": r["sample_title"],
                            "characteristics": " | ".join(r["characteristics"])})
        print(f"{ds} ({GSE[ds]}): {len(rows)} samples -> {fp}")


if __name__ == "__main__":
    main()
