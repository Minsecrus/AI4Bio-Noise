"""Plot two decisions under a fixed 241-link review budget."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent/"results"
INK, GREEN, RUST = "#182737", "#086863", "#a03f23"


def font(families, weight):
    prop = font_manager.FontProperties(family=families, weight=weight)
    return font_manager.FontProperties(fname=font_manager.findfont(prop, fallback_to_default=False))


BODY, TITLE = (font(["LXGW WenKai", "Noto Sans CJK SC", "Microsoft YaHei"], w) for w in (400, 500))
ROMAN, BOLD = (font(["STIX Two Text", "STIXGeneral"], w) for w in (400, 700))


def label(ax, x, y, text, face=BODY, size=11.4, color=INK, align="center"):
    ax.text(x, y, text, fontproperties=face, fontsize=size, color=color, ha=align, va="center")


def primary(name):
    with (OUT/name).open(encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f) if r["panel"] == "prism" and r["seed"] == "1601"
                and r["scenario"] == "uniform"]


def compare(rows):
    fig = plt.figure(figsize=(178/25.4, 62/25.4), dpi=400)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1680), ylim=(585, 0))
    ax.set_axis_off()
    for x, title in [(160, "优先复核"), (628, "平均查出错链（条）"), (1322, "挽回错链损失的比例")]:
        label(ax, x, 57, title, TITLE, 12.3)
    ax.plot([34, 1646], [112, 112], lw=.7, color=INK)
    names = dict(random="随机抽查", value="旧值绝对值大", distance="特征距离远", disagreement="预测分歧大")
    for i, method in enumerate(names):
        label(ax, 160, 180+109*i, names[method])
    for column, start, edge, fill, pattern in [
            ("hits", 337, GREEN, "#a8ddd3", ".2f"), ("recovery", 1000, RUST, "#f5c3a9", ".2%")]:
        ax.plot([start, start], [141, 548], lw=.58, color=INK)
        high = max(float(r[column]) for r in rows.values())
        for i, method in enumerate(names):
            value = float(rows[method][column])
            y = 180+109*i
            width = 437*value/high
            ax.barh(y, width, height=49, left=start, edgecolor=edge, linewidth=.7, color=fill)
            label(ax, start+width+22, y, format(value, pattern), BOLD if value == high else ROMAN,
                  12.8, edge if value == high else INK, "left")
    fig.savefig(OUT/"audit.png", facecolor="white")
    plt.close(fig)


def risk(rows):
    fig = plt.figure(figsize=(178/25.4, 85/25.4), dpi=400)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(-4.8, 30), ylim=(-17, 30))
    ax.set_axis_off()
    def line(x, y, color=INK, width=.7, **kwargs):
        ax.plot(x, y, color=color, lw=width, solid_capstyle="round", **kwargs)
    def gain(key, percent):
        g = float(rows[key]["gain"])
        recovery = float(rows[key]["recovery"])
        return 100*recovery*(1-percent/100*float(rows[key]["exposure"])/g)
    label(ax, -4.25, 27.1, "挽回错链损失的比例", TITLE, 12, align="left")
    line([0, 0, 25], [23.4, -8.3, -8.3])
    line([0, 25], [0, 0], "#516173", .75, dashes=(3, 3))
    for t in (-5, 0, 5, 10, 15, 20):
        label(ax, -.55, t, f"{t:g}%".replace("-", "−"), ROMAN, 11.7, align="right")
        line([-.21, 0], [t, t])
    for t in range(0, 26, 5):
        label(ax, t, -10.75, f"{t}%", ROMAN, 11.7)
        line([t, t], [-8.3, -8.75])
    label(ax, 12.5, -14.35, "受查正确链接的误改率", TITLE, 11.6)
    for k, name, color in [("distance", "特征距离", GREEN), ("disagreement", "预测分歧", RUST)]:
        y = gain(k, 25)
        line([0, 25], [gain(k, 0), y], color, 1.65)
        label(ax, 25.55, y, name, BODY, 11.1, color, "left")
    crossing, = [r for r in primary("tradeoffs.csv") if r["left"] == "distance" and r["right"] == "disagreement"]
    x = 100*float(crossing["tie_rate"])
    y = gain("distance", x)
    line([x, x, x+2], [y, 15.75, 15.75], INK, .65)
    ax.scatter(x, y, s=35, facecolor="white", edgecolor=INK, lw=1.05, zorder=5)
    label(ax, x+2.45, 15.75, "两法打平", BODY, 11.1, align="left")
    label(ax, x+2.45, 19.7, f"{x:.2f}%", BOLD, 12.5, align="left")
    fig.savefig(OUT/"misrepair.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    data = {r["method"]: r for r in primary("summary.csv")}
    compare(data)
    risk(data)
