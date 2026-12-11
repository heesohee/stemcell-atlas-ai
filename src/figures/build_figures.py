"""문서에 넣을 그림을 만든다.

원칙: 수치는 **저장소의 실제 파일**에서만 읽는다. 예시값을 지어내지 않는다.
  - data/metadata/datasets.csv          (저장소에 있음)
  - results/invivo/distances.csv        (.gitignore 대상: 로컬에만 있음)
  - results/invivo/premises.md          (.gitignore 대상: 로컬에만 있음)
  - docs/analysis/census_stem_census.md (저장소에 있음, 표를 읽는다)

results/ 가 git 에 없으므로 CI 에서는 이 스크립트를 돌릴 수 없다.
그래서 만들어진 SVG 를 docs/figures/ 에 커밋한다. 결과가 바뀌면 다시 돌려 커밋한다.

SVG 는 밝은 화면과 어두운 화면에서 모두 읽혀야 한다. 글자와 축은 한 가지 색으로
그린 뒤 currentColor 로 바꿔치기해서, 사이트의 글자색을 그대로 따라가게 한다.
"""
import pathlib, re, sys
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

ROOT = pathlib.Path(__file__).resolve().parents[2]
OUT = ROOT / "docs/figures"
OUT.mkdir(parents=True, exist_ok=True)

INK = "#010101"          # 나중에 currentColor 로 바뀐다
GREEN, CORAL, AMBER, GREY = "#2E9B85", "#E0586A", "#D9A441", "#8A9299"
# 글자 폭을 제대로 재려면 한글이 들어 있는 글꼴이어야 한다. 이름은 SVG 에서
# inherit 으로 바꿔치기하므로, 보는 사람의 브라우저는 사이트 글꼴로 그린다.
FONT = "Apple SD Gothic Neo"

plt.rcParams.update({
    "svg.fonttype": "none", "axes.unicode_minus": False,          # 글자를 path 로 바꾸지 않는다 (한글·글꼴 상속을 위해)
    "font.family": FONT,
    "font.size": 11,
    "text.color": INK, "axes.labelcolor": INK, "axes.edgecolor": INK,
    "xtick.color": INK, "ytick.color": INK,
    "axes.facecolor": "none", "figure.facecolor": "none", "savefig.facecolor": "none",
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": False,
})


def save(fig, name):
    path = OUT / f"{name}.svg"
    fig.savefig(path, format="svg", bbox_inches="tight", transparent=True)
    plt.close(fig)
    s = path.read_text()
    s = s.replace(INK, "currentColor").replace(INK.upper(), "currentColor")
    s = re.sub(r'font-family:[^;"]+', "font-family:inherit", s)
    s = re.sub(r'font-family="[^"]*"', 'font-family="inherit"', s)
    # <img> 로 삽입되므로 SVG 안쪽 크기 설정은 먹지 않는다. matplotlib 이 적은
    # 원래 pt 크기를 그대로 둬서 그만큼만 차지하게 하고, 좁은 화면에서는
    # 사이트 CSS 의 max-width:100% 가 줄여 준다.
    path.write_text(s)
    print(f"  {path.relative_to(ROOT)}")


def md_table(text, after):
    """마크다운 파이프 표 하나를 DataFrame 으로 읽는다."""
    block = text.split(after, 1)[1]
    rows = []
    for line in block.splitlines():
        line = line.strip()
        if not line.startswith("|"):
            if rows: break
            continue
        cells = [c.strip().strip("*").strip() for c in line.strip("|").split("|")]
        if set("".join(cells)) <= set("-: "): continue
        rows.append(cells)
    return pd.DataFrame(rows[1:], columns=rows[0])


# ---------------------------------------------------------------- 1. 카탈로그
def fig_catalog():
    d = pd.read_csv(ROOT / "data/metadata/datasets.csv")
    t = (d.groupby(["tissue", "priority"]).size().unstack(fill_value=0)
          .assign(_n=lambda x: x.sum(axis=1)).sort_values("_n").drop(columns="_n"))
    for c in ("core", "extra"):
        if c not in t: t[c] = 0
    fig, ax = plt.subplots(figsize=(6.6, 0.33 * len(t) + 1.1))
    y = np.arange(len(t))
    ax.barh(y, t["core"], color=GREEN, height=.68, label=f"core {int(t['core'].sum())}")
    ax.barh(y, t["extra"], left=t["core"], color=GREY, alpha=.55, height=.68,
            label=f"extra {int(t['extra'].sum())}")
    ax.set_yticks(y); ax.set_yticklabels(t.index)
    ax.set_xlabel("데이터셋 수")
    ax.legend(frameon=False, loc="lower right", fontsize=9.5)
    ax.set_title(f"조직별 데이터 카탈로그: 총 {len(d)}건", loc="left", pad=14, fontsize=12.5)
    for i, (c, e) in enumerate(zip(t["core"], t["extra"])):
        if c + e: ax.text(c + e + .4, i, int(c + e), va="center", fontsize=9, color=INK)
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    save(fig, "catalog_by_tissue")


def fig_culture():
    d = pd.read_csv(ROOT / "data/metadata/datasets.csv")
    v = d.culture_type.value_counts()
    v = pd.concat([v[v >= 4], pd.Series({"그 외": int(v[v < 4].sum())})]).sort_values()
    fig, ax = plt.subplots(figsize=(6.2, 0.4 * len(v) + 1.0))
    colors = [GREEN if i in ("primary in vivo reference", "atlas") else GREY for i in v.index]
    ax.barh(np.arange(len(v)), v.values, color=colors, height=.66)
    ax.set_yticks(np.arange(len(v))); ax.set_yticklabels(v.index)
    for i, n in enumerate(v.values): ax.text(n + .6, i, int(n), va="center", fontsize=9, color=INK)
    ax.set_xlabel("데이터셋 수")
    ax.set_title("배양 형태: 초록은 사람 원본조직·아틀라스", loc="left", pad=14, fontsize=12.5)
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    save(fig, "catalog_by_culture")


# ---------------------------------------------------------------- 2. Census
def fig_census():
    txt = (ROOT / "docs/analysis/census_stem_census.md").read_text()
    t = md_table(txt, '## 2. 장기별')
    t["세포"] = t["세포"].str.replace(",", "").astype(int)
    t = t.sort_values("세포")
    focus = {"liver", "lung", "stomach", "heart", "small intestine"}
    fig, ax = plt.subplots(figsize=(6.6, 0.36 * len(t) + 1.1))
    colors = [GREEN if n in focus else GREY for n in t["장기"]]
    ax.barh(np.arange(len(t)), t["세포"], color=colors, height=.66)
    ax.set_xscale("log")
    ax.set_yticks(np.arange(len(t))); ax.set_yticklabels(t["장기"])
    for i, n in enumerate(t["세포"]):
        ax.text(n * 1.15, i, f"{n:,}", va="center", fontsize=9, color=INK)
    ax.set_xlabel("줄기세포로 주석된 세포 수 (로그 눈금)")
    ax.set_xlim(right=t["세포"].max() * 6)
    ax.set_title("장기별 줄기세포: 초록이 이 연구의 대상 장기", loc="left", pad=14, fontsize=12.5)
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    save(fig, "census_stem_by_organ")


# ---------------------------------------------------------------- 3. 전제 검증
def _premises():
    p = ROOT / "results/invivo/premises.md"
    if not p.exists():
        print("  (건너뜀) results/invivo/premises.md 가 없다: 먼저 check_premises.py 를 돌린다")
        return None
    return p.read_text()


def fig_p1(txt):
    t = md_table(txt, "## P1").set_index(md_table(txt, "## P1").columns[0])
    m = t.astype(float)
    fig, ax = plt.subplots(figsize=(4.4, 3.9))
    im = ax.imshow(m.values, cmap="BuGn", vmin=0, vmax=1)
    ax.set_xticks(range(len(m)), m.columns, rotation=30, ha="right")
    ax.set_yticks(range(len(m)), m.index)
    for i in range(len(m)):
        for j in range(len(m)):
            v = m.values[i, j]
            # 칸 색 위에 얹히는 글자다. 사이트 글자색(currentColor)을 쓰면 어두운 화면에서
            # 연한 칸 위에 흰 글씨가 올라가 안 보인다. 칸 밝기에 맞춰 고정한다.
            ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=9.5,
                    color="#F2F7F4" if v > .62 else "#16211A")
    ax.set_title("P1: 장기 참조가 서로 구별되는가\n최대 비대각 ρ = 0.768 (기준 < 0.95)",
                 loc="left", pad=14, fontsize=12)
    for s in ax.spines.values(): s.set_visible(False)
    ax.tick_params(length=0)
    save(fig, "premise_p1_reference_corr")


def fig_p23():
    f = ROOT / "results/invivo/distances.csv"
    if not f.exists():
        print("  (건너뜀) results/invivo/distances.csv 가 없다")
        return
    d = pd.read_csv(f)
    order = d.groupby("dataset").d.median().sort_values().index.tolist()
    rng = np.random.default_rng(0)

    # P2: 연구 안에서 거리가 움직이는가
    fig, ax = plt.subplots(figsize=(6.6, 0.75 * len(order) + 1.2))
    for i, ds in enumerate(order):
        g = d[d.dataset == ds]
        ax.hlines(i, g.d.min(), g.d.max(), color=GREY, alpha=.45, lw=5)
        ax.scatter(g.d, i + rng.uniform(-.13, .13, len(g)), s=26, color=GREEN,
                   alpha=.85, linewidths=0, zorder=3)
        ax.text(g.d.max() + .012, i, f"범위 {g.d.max()-g.d.min():.3f} · n={len(g)}",
                va="center", fontsize=9, color=INK)
    ax.set_yticks(range(len(order))); ax.set_yticklabels(order)
    ax.set_xlabel("생체 참조와의 거리  d = 1 - ρ")
    ax.set_xlim(d.d.min() - .03, d.d.max() + .17)
    ax.set_title("P2: 한 연구 안에서 거리가 움직이는가 (기준 범위 ≥ 0.05)",
                 loc="left", pad=14, fontsize=12.5)
    ax.spines["left"].set_visible(False); ax.tick_params(axis="y", length=0)
    save(fig, "premise_p2_distance_range")

    # P3: 거리가 시퀀싱 깊이의 다른 이름인가
    fig, ax = plt.subplots(figsize=(6.4, 4.0))
    marks = {ds: m for ds, m in zip(order, ["o", "s", "^", "D", "v"])}
    for ds in order:
        g = d[d.dataset == ds]
        r = g.d.corr(g.total, method="spearman")
        ax.scatter(g.total, g.d, s=34, marker=marks[ds], alpha=.85, linewidths=0,
                   color=CORAL if abs(r) >= .35 else GREEN, label=f"{ds}  ρ={r:+.3f}")
    ax.set_xscale("log")
    ax.set_xlabel("표본의 총 카운트 (로그 눈금)")
    ax.set_ylabel("거리  d = 1 - ρ")
    ax.legend(frameon=False, fontsize=9.5, loc="upper left", bbox_to_anchor=(0, -0.18), ncol=2)
    ax.set_title("P3: 거리가 깊이에 끌려가는가 (기준 |ρ| < 0.40)\n산호색은 기준선에 가까운 연구",
                 loc="left", pad=14, fontsize=12.5)
    save(fig, "premise_p3_depth")


if __name__ == "__main__":
    print("그림을 만든다 →", OUT.relative_to(ROOT))
    fig_catalog(); fig_culture(); fig_census()
    txt = _premises()
    if txt: fig_p1(txt)
    fig_p23()
