"""Cumulative identity detection and holdout-score negative control for H018."""
import csv
from pathlib import Path
import runpy

OUT = Path(__file__).resolve().parent/"results"
style = runpy.run_path(str(OUT.parents[1]/"H016-audit-budget/plot.py"))
plt, label, BODY, TITLE, ROMAN, BOLD, INK, GREEN, RUST = (
    style[k] for k in ("plt", "label", "BODY", "TITLE", "ROMAN", "BOLD", "INK", "GREEN", "RUST"))
BLUE = "#375687"


def primary(name):
    with (OUT/name).open(encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f) if r["panel"] == "prism" and r["seed"] == "1701"]


def timing():
    rows = {r["method"]: r for r in primary("timing.csv") if r["scenario"] == "gap50" and r["per_mille"] == "10"}
    fig = plt.figure(figsize=(178/25.4, 96/25.4), dpi=400)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(-1.38, 12.8), ylim=(-20, 121))
    ax.set_axis_off()
    label(ax, -1.1, 113.2, "累计检出率", TITLE, 12.4, align="left")
    ax.plot([0, 0, 10.12], [103, 0, 0], color=INK, lw=.7)
    for t in range(0, 101, 20):
        ax.plot([-.075, 0], [t, t], color=INK, lw=.65)
        label(ax, -.2, t, f"{t}%", ROMAN, 11.5, align="right")
    for t in range(1, 11):
        ax.plot([t, t], [-1.5, 0], color=INK, lw=.65)
        label(ax, t, -6.2, str(t), ROMAN, 11.6)
    label(ax, 5., -14.8, "复核轮次", TITLE, 11.8)
    for key, title, color, marker, y, dy in [
            ("audit", "逐轮抽查", GREEN, "o", 106, 7),
            ("high", "高分歧留档", BLUE, "s", 85, -6),
            ("uniform", "全库留档", RUST, "D", 22, 0)]:
        r = rows[key]
        values = [100*float(r[f"by{t}"]) for t in range(1, 11)]
        ax.plot(range(1, 11), values, color=color, lw=1.5, marker=marker, markersize=4.5,
                markeredgewidth=.9, markerfacecolor="white")
        ax.plot([10.05, 10.38, 10.6], [values[-1], values[-1]+dy, values[-1]+dy], color=color, lw=.75)
        label(ax, 10.78, y+3.3, title, BODY, 11.3, color, "left")
        fmt = ".3f" if key == "audit" else ".2f"
        label(ax, 10.78, y-4, format(values[-1], fmt)+"%", BOLD, 12.5, color, "left")
    fig.savefig(OUT/"timing.png", facecolor="white")
    plt.close(fig)


def proxy():
    rows = {(r["scenario"], int(r["per_mille"])): r for r in primary("sentinels.csv")}
    fig = plt.figure(figsize=(178/25.4, 71/25.4), dpi=400)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1680), ylim=(670, 0))
    ax.set_axis_off()
    for x, title in [(185, "留出板取样比例"), (671, "错链增加时的检出率"), (1300, "全按来源纠正时的误报率")]:
        label(ax, x, 55, title, TITLE, 11.7)
    ax.plot([33, 1647], [110, 110], color=INK, lw=.65)
    for j, rate in enumerate((5, 10, 20, 50, 1000)):
        y = 175+j*110
        face = BOLD if rate == 1000 else ROMAN
        label(ax, 185, y, f"{rate/10:g}%", face, 12.5)
        for name, field, start, ink, pale in [
                ("gap50", "correct", 375, GREEN, "#b0dfd5"), ("gap0", "false", 1030, RUST, "#f6c4ac")]:
            value = float(rows[name, rate][field])
            ax.barh(y, 625*value, height=48, left=start, color=pale, edgecolor=ink, lw=.7)
            label(ax, start+625*value+21, y, f"{value:.2%}", face, 12, ink, "left")
    for x in (375, 1030):
        ax.plot([x, x], [139, 651], color=INK, lw=.62)
    fig.savefig(OUT/"proxy.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    timing()
    proxy()
