"""Draw the exact, single-batch probability of stopping a harmful proposed change set."""
import csv
from pathlib import Path
import runpy

from matplotlib.colors import to_rgb
from matplotlib.patches import FancyBboxPatch

OUT = Path(__file__).resolve().parent / "results"
style = runpy.run_path(str(OUT.parents[1] / "H016-audit-budget/plot.py"))
plt, label, BODY, TITLE, ROMAN, BOLD, INK, GREEN, RUST = (
    style[k] for k in ("plt", "label", "BODY", "TITLE", "ROMAN", "BOLD", "INK", "GREEN", "RUST"))


def plot():
    with (OUT / "boundary.csv").open(encoding="utf-8", newline="") as stream:
        rows = {(int(row["delta"]), int(row["budget"])): row for row in csv.DictReader(stream)}
    height = 772
    fig = plt.figure(figsize=(178/25.4, 178/25.4*height/1680), dpi=400)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1680), ylim=(height, 0))
    ax.set_axis_off()
    label(ax, 156, 71, "实际净增", TITLE, 12.5)
    label(ax, 156, 145, "错链（条）", BODY, 11.8)
    label(ax, 963, 49, "不同随机核验量下，正确暂停整批修改的概率", TITLE, 12.7)
    ax.plot([273, 1646], [97, 97], color=INK, lw=.5)
    ax.plot([34, 1646], [198, 198], color=INK, lw=.7)
    ax.plot([34, 1646], [746, 746], color=INK, lw=.7)
    budgets = (150, 500, 1500, 5000, 7000, 7400, 7544)
    for col, budget in enumerate(budgets):
        x = 373+col*196
        label(ax, x+28, 147, f"{budget:,}", ROMAN, 12.7, align="right")
        label(ax, x+39, 145, "条", BODY, 11.1, align="left")
        for i, delta in enumerate((1455, 755, 379, 75, 3)):
            y = 262+i*105
            if col == 0:
                label(ax, 150, y, f"+{delta:,}", BOLD, 13.6, RUST)
            row = rows[delta, budget]
            p = float(row["correct"])
            color = [a+(b-a)*p for a, b in zip(to_rgb("#f6f3e9"), to_rgb("#80c9bc"))]
            ax.add_patch(FancyBboxPatch((x-92, y-46), 184, 92, facecolor=color, lw=0,
                                        boxstyle="round,pad=0,rounding_size=9"))
            if row["uncertain"] == row["error"] == "0":
                text = "100%"
            else:
                text = ">99.9%" if p > 0.999 else f"{p:.1%}"
            label(ax, x, y+2, text, ROMAN, 11.9)
    fig.savefig(OUT/"boundary.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    plot()
