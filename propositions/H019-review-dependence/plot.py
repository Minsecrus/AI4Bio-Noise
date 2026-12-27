"""Render the matched reviewer counterexample and the observed decision rules."""
import csv
from pathlib import Path
import runpy

from matplotlib.patches import FancyBboxPatch

OUT = Path(__file__).resolve().parent/"results"
style = runpy.run_path(str(OUT.parents[1]/"H016-audit-budget/plot.py"))
plt, label, BODY, TITLE, ROMAN, BOLD, INK, GREEN, RUST = (
    style[k] for k in ("plt", "label", "BODY", "TITLE", "ROMAN", "BOLD", "INK", "GREEN", "RUST"))
PALE = "#ffede3"


def primary(name):
    with (OUT/f"{name}.csv").open(encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f) if (r["panel"], r["seed"], r["scenario"]) == ("prism", "1701", "gap50")]


def canvas(height):
    fig = plt.figure(figsize=(178/25.4, 178/25.4*height/1680), dpi=400)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1680), ylim=(height, 0))
    ax.set_axis_off()
    return fig, ax


def overlap():
    rows = {r["profile"]: r for r in primary("profiles")}
    h = int(primary("theory")[0]["h"])
    fig, ax = canvas(810)

    def symbol(x, y, wrong):
        ink = RUST if wrong else GREEN
        ax.plot(x, y, marker="o", ms=10.8, mec=ink, mew=1., mfc=ink if wrong else "white")

    def shade(x, y, height):
        ax.add_patch(FancyBboxPatch((x-50, y-height/2), 100, height,
                                    boxstyle="round,pad=0,rounding_size=15", lw=0, fc=PALE))

    label(ax, 218, 57, "审核者", TITLE, 12)
    label(ax, 550, 57, "每列", TITLE, 12, align="right")
    label(ax, 615, 57, f"{h:,}", ROMAN, 12.6)
    label(ax, 680, 57, "条提案", TITLE, 12, align="left")
    label(ax, 1107, 57, "多数票误判", TITLE, 12)
    label(ax, 1480, 57, "预计错链净变化", TITLE, 12)
    for y in (110, 400, 690):
        ax.plot([35, 1645], [y, y], color=INK, lw=.68 if y != 400 else .4)
    for key, name, y, color in (("A", "甲组", 255, GREEN), ("B", "乙组", 545, RUST)):
        row = rows[key]
        label(ax, 86, y, name, TITLE, 13)
        masks = [v for v in range(7, 0, -1) if int(row[f"err{v:03b}"]) > 0]
        assert all(int(row[f"err{v:03b}"]) == h for v in masks) and int(row["err000"]) >= (4-len(masks))*h
        for i in range(3):
            label(ax, 218, y+81*(i-1), str(i+1), ROMAN, 12.5)
        for j, mask in enumerate(masks+[0]*(4-len(masks))):
            x = 400+j*155
            if mask.bit_count() >= 2:
                shade(x, y, 238)
            for i in range(3):
                symbol(x, y+81*(i-1), mask & (4 >> i))
        label(ax, 1107, y, f"{int(row['majority_errors']):,}", ROMAN, 17.2)
        label(ax, 1480, y, format(float(row["delta"]), "+,.2f").replace("-", "−"), BOLD, 17.2, color)
    symbol(300, 751, False)
    label(ax, 352, 751, "判断正确", BODY, 11.5, align="left")
    symbol(718, 751, True)
    label(ax, 770, 751, "判断错误", BODY, 11.5, align="left")
    shade(1142, 751, 58)
    label(ax, 1218, 751, "多数判错", BODY, 11.5, align="left")
    fig.savefig(OUT/"overlap.png", facecolor="white")
    plt.close(fig)


def decisions():
    rows = {r["method"]: r for r in primary("observed")}
    fig, ax = canvas(950)
    label(ax, 205, 57, "裁决方式", TITLE, 12)
    label(ax, 785, 57, "相对保留原记录的错链净变化", TITLE, 12)
    label(ax, 1505, 57, "追加查源（条）", TITLE, 12)
    ax.plot([34, 1646], [109, 109], color=INK, lw=.65)
    items = [("model", "原模型"), ("distance", "其余列的距离"), ("third", "第三次读数"),
             ("majority", "三票多数"), ("distance_third", "后两票都赞成"),
             ("split_three", "只查三票分歧"), ("random", "随机查（期望）"), ("source", "全部查回来源")]
    origin = 668
    for j, (key, name) in enumerate(items):
        row = rows["split_three" if key == "random" else key]
        delta = float(row["equal_random_delta" if key == "random" else "delta"])
        ink, fill = (RUST, "#f7c6af") if delta > 0 else (GREEN, "#a8ddd3")
        y = 173+j*101 + (22 if j >= 5 else 0)
        label(ax, 363, y, name, BODY, 11.3, align="right")
        w = delta*.015
        ax.barh(y, w, height=46, left=origin, color=fill, edgecolor=ink, lw=.7)
        v = format(delta, "+,.2f" if key == "random" else "+,.0f").replace("-", "−")
        label(ax, origin+max(w, 0)+22, y, v, BOLD if key in ("majority", "split_three") else ROMAN,
              12.4, ink, "left")
        label(ax, 1505, y, f"{int(row['checks']):,}", ROMAN, 12.1)
    ax.plot([38, 1642], [640, 640], lw=.45, color=INK)
    ax.plot([origin, origin], [130, 934], color=INK, lw=.66)
    fig.savefig(OUT/"decisions.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    overlap()
    decisions()
