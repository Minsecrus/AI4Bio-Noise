"""Generate a two-panel audit figure from computed results. Requires matplotlib."""
import csv
from collections import defaultdict
from pathlib import Path
from statistics import fmean
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parent / "results"
INK, SUB, GRID = "#142F3F", "#486172", "#DCE6EB"
BLUE, GOLD, TEAL = "#305FB5", "#BB501E", "#11776D"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Microsoft YaHei", "Noto Sans CJK SC", "DejaVu Sans"],
                     "axes.unicode_minus": False, "text.color": INK, "font.size": 10})


def estimates():
    losses = defaultdict(list)
    with (ROOT / "queries.csv").open(encoding="utf-8", newline="") as f:
        for r in csv.DictReader(f):
            for arm in ("heldout", "exposed", "mixed"):
                losses[r["model"], int(r["k"]), arm].append(float(r[arm + "_mse"]))
    return {k: 1000 * fmean(v) for k, v in losses.items()}


def main():
    e = estimates()
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12.8, 5.65), dpi=160,
                                  gridspec_kw={"width_ratios": (1.15, 1)})
    fig.subplots_adjust(left=.07, right=.955, top=.73, bottom=.215, wspace=.32)
    fig.text(.046, .91, "训练集含有同一组合的重复测量，会改变模型排名", fontsize=18, weight="bold")
    fig.text(.047, .845, "26 个药物 × 10 个细胞系  /  3 个批次轮换  /  两图均为均方误差 × 1,000，越低越好",
             color=SUB, fontsize=10.5)
    for a in (ax, ax2):
        a.spines[:].set_visible(False)
        a.tick_params(axis="both", colors=SUB, length=0, pad=7)
        a.set_axisbelow(True)
    ax.set_title("A    8 个标签时，第一名随重叠概率改变", loc="left", fontsize=12, weight="bold", pad=15)
    ax.set_ylim(4, 19)
    ax.set_xlim(-.025, 1.04)
    ax.set_yticks(range(5, 20, 3))
    ax.set_xticks([0, .2, .4, .6, .8, 1], ["0%", "20%", "40%", "60%", "80%", "100%"])
    ax.set_xlabel("抽中的训练标签含有目标组合的概率", color=SUB, labelpad=10)
    ax.grid(axis="y", color=GRID)
    one, three = [(e[m, 8, "heldout"], e[m, 8, "exposed"]) for m in ("1NN", "3NN")]
    q = (one[0] - three[0]) / (one[0] - three[0] - one[1] + three[1])
    y = one[0] * (1 - q) + one[1] * q
    for x in (q, .8):
        ax.axvline(x, lw=1, color="#9AAFB9", ls=(0,(4,3)))
    for m, name, color, pos, dy in (("1NN", "单近邻", GOLD, .12, .87),
                                      ("3NN", "三近邻", BLUE, .13, -1.26),
                                      ("mean", "均值基线", TEAL, .82, .62)):
        start, end = e[m, 8, "heldout"], e[m, 8, "exposed"]
        ax.plot([0, 1], [start, end], lw=2.6, color=color)
        ax.scatter([0, .8], [start, e[m, 8, "mixed"]], color=color, ec="white", s=52, zorder=4)
        ax.text(pos, (1-pos)*start+pos*end+dy, name, color=color, weight="bold")
    ax.scatter([q], [y], s=55, color=INK, edgecolor="white", zorder=5)
    ax.annotate(f"两种近邻打平\n{q:.1%}", (q,y), xytext=(.40,15.5), ha="center",
                arrowprops=dict(arrowstyle="->", color=SUB, lw=1.1), fontsize=9.5)
    ax.text(.81, 17.3, "随机抽 8 个", color=SUB, fontsize=9)
    ax2.set_title("B    三近邻在两种评估下的数据增益", loc="left", fontsize=12, weight="bold", pad=15)
    ax2.set_xlim(0, 16.1)
    ax2.set_ylim(-.83, 3.7)
    ax2.grid(axis="x", color=GRID)
    ax2.set_yticks([3, 2.24, .9, .14], ["4 个标签", "8 个标签"] * 2)
    ax2.set_xticks([0, 4, 8, 12, 16])
    ax2.set_xlabel("均方误差 × 1,000", color=SUB, labelpad=10)
    for top, key, name, color in [(3,"mixed","允许重叠",GOLD),(.9,"heldout","严格留出",BLUE)]:
        small, big = e["3NN",4,key], e["3NN",8,key]
        ax2.text(0, top+.42, f"{name}   降低 {small-big:.3f}", color=color, fontsize=10.5, weight="bold")
        for y0, v, alpha in [(top,small,.48),(top-.76,big,1.0)]:
            ax2.barh(y0, v, height=.48, color=color, alpha=alpha)
            ax2.text(v+.22, y0, f"{v:.3f}", ha="left", va="center", color=INK, fontsize=9)
    fig.text(.046, .031, "数据来源  Wang 等，eLife 60352，附件 3。标签数仅计目标药物的训练覆盖，辅助特征保持不变。"
             "临界值限于本面板和这两种近邻模型。", color=SUB, fontsize=9)
    fig.savefig(ROOT/"overlap.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
