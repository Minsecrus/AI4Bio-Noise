"""Plot PRISM MSE from the checked aggregate tables; no raw records are needed."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
INK, TEAL, RED, BLUE = "#1b2839", "#086b64", "#a83e21", "#365c8a"


def font(families, weight):
    prop = font_manager.FontProperties(family=families, weight=weight)
    return font_manager.FontProperties(fname=font_manager.findfont(prop, fallback_to_default=False))


def rows(name):
    with (HERE/name).open(encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f) if r["panel"] == "prism"]


def render():
    result, = rows("results/comparison.csv")
    n = int(result["n_per_order"])
    data = [r for r in rows("data/budgets.csv") if int(r["k"]) <= n//10]
    x = [100*int(r["k"])/n for r in data]
    extreme = [float(r["extreme"]) for r in data]
    clean, uniform, feature = (float(result[k]) for k in ("clean", "uniform", "feature"))
    first = 100*int(result["first_extreme"])/n
    body, heading = (font(["LXGW WenKai", "Noto Sans CJK SC", "Microsoft YaHei"], w) for w in (400, 500))
    roman, bold = (font(["STIX Two Text", "STIXGeneral"], w) for w in (400, 700))
    fig = plt.figure(figsize=(178/25.4, 88/25.4), dpi=400)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(-1.55, 15.3), ylim=(.482, .529))
    ax.set_axis_off()

    def label(x, y, s, face=body, size=11.4, color=INK, ha="center"):
        ax.text(x, y, s, fontproperties=face, fontsize=size, color=color, ha=ha, va="center")

    def line(xs, ys, color=INK, weight=.65, **kwargs):
        ax.plot(xs, ys, color=color, lw=weight, solid_capstyle="round", **kwargs)

    label(-1.28, .5258, "再测均方误差", heading, 12.5, ha="left")
    line([0, 0, 10], [.522, .488, .488])
    for tick in [.49, .50, .51, .52]:
        label(-.26, tick, f"{tick:.2f}", roman, 11.9, ha="right")
        line([-.11, 0], [tick, tick])
    for tick in range(0, 11, 2):
        line([tick, tick], [.4875, .488])
        label(tick, .4855, f"{tick}%", roman, 12.1)
    label(11.12, .48565, "错链率", heading, 12, ha="left")
    ax.fill_between(x, extreme, feature, where=[v >= feature for v in extreme],
                    interpolate=True, color="#fce3d6", linewidth=0)
    line([0, 10], [feature, feature], BLUE, 1.05, dashes=(4, 2.5))
    line([0, 10], [clean, uniform], TEAL, 1.65)
    line(x, extreme, RED, 1.65)
    ax.scatter(0, clean, color=INK, s=19, zorder=4)
    for y, name, color in [(extreme[-1], "错链集中于极端值", RED), (feature, "按特征匹配", BLUE),
                           (uniform, "随机错链", TEAL)]:
        ax.scatter(10, y, color=color, edgecolor="white", linewidth=.65, s=33, zorder=4)
        label(10.34, y, name, body, 11, color, "left")
        label(14.98, y, f"{y:.5f}", bold, 12.2, color, "right")
    line([first, first-1.1, first-3.86], [feature, .5192, .5192], RED, .75)
    ax.scatter(first, feature, s=39, facecolor="white", edgecolor=RED, lw=1.25, zorder=4)
    label(first-3.82, .5215, "首次反转", body, 11, RED, "left")
    label(first-1.14, .5214, f"{first:.2f}%", bold, 12.1, RED, "right")
    fig.savefig(HERE/"results/reversal.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    render()
