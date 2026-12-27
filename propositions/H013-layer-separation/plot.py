"""Draw four examples from the checked table. Requires matplotlib and a CJK font."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
INK, SUB, GRID = "#142F3F", "#486172", "#DCE6EB"
BLUE, GOLD, TEAL = "#305FB5", "#BB501E", "#11776D"
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Microsoft YaHei", "Noto Sans CJK SC", "DejaVu Sans"],
                     "axes.unicode_minus": False, "text.color": INK, "font.size": 10})


def value(rows, ladder, role, method="", n=""):
    found = [r for r in rows if r["ladder_id"] == ladder and r["role"] == role
             and (not method or r["method"] == method) and (not n or r["n"] == n)]
    if len(found) != 1:
        raise ValueError(f"缺少唯一条目 {ladder}, {role}, {method}, {n}")
    return float(found[0]["value"])


def bars(ax, title, units, caption, xmax, ticks, marks, fmt):
    ax.spines[:].set_visible(False)
    ax.set_axisbelow(True)
    ax.tick_params(axis="both", colors=SUB, length=0, pad=7, labelsize=9.5)
    ax.grid(axis="x", color=GRID)
    ax.set_xlim(0, xmax)
    ax.set_xticks(ticks)
    ax.set_ylim(-.56, len(marks)-.44)
    ax.invert_yaxis()
    ax.set_yticks(list(range(len(marks))), [item[0] for item in marks])
    ax.text(-.32, 1.31, title, transform=ax.transAxes, weight="bold", fontsize=12.2)
    ax.text(-.32, 1.10, units, transform=ax.transAxes, color=SUB, fontsize=9.6)
    for i, (_, number, color) in enumerate(marks):
        ax.barh(i, number, color=color, height=.59 if len(marks) > 2 else .48)
        ax.text(number + .019*xmax, i, format(number, fmt), va="center", fontsize=10, color=INK)
    ax.text(-.32, -.39, caption, transform=ax.transAxes, color=SUB, fontsize=9.5)


def main():
    with (HERE / "data/ladders.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    fig, axes = plt.subplots(2, 2, figsize=(13.5, 8.25), dpi=170)
    fig.subplots_adjust(left=.15, right=.968, bottom=.18, top=.765, wspace=.61, hspace=1.15)
    fig.text(.05, .926, "评估方式、训练集与测量参照各改变了什么？", weight="bold", fontsize=19)
    fig.text(.05, .866, "H013    /    四个实例按各自的指标和单位解读。图中每根柱子都从零起算。", color=SUB, fontsize=10.7)
    positions = [("reported", "原判据", BLUE), ("corrected", "加物理检查", GOLD)]
    marks = [(name + " · " + label, value(rows, "protein-1", role, method, "85"), color)
             for name, method in [("DiffDock", "DiffDock"), ("Vina", "AutoDock Vina")]
             for role, label, color in positions]
    bars(axes[0, 0], "A    改变成功定义  /  Astex，85 例", "成功率，%    越高越好",
         "新增要求改变了成功事件，不能从降幅推出数据泄漏量。",
         104, range(0, 101, 20), marks, ".0f")
    before, after = [value(rows, "preclinical-4", role) for role in ("reported", "corrected")]
    bars(axes[0, 1], "B    改变验证分折  /  TCGA-BRCA，905 例", "基因组祖先预测 AUROC    越高越好",
         f"同一任务下降 {before-after:.3f}。站点隔离也会改变数据分布。",
         1.04, [0, .25, .5, .75, 1], [("标准分折", before, BLUE), ("站点隔离", after, GOLD)], ".3f")
    before, after = [value(rows, "protein-6", role) for role in ("reported", "corrected")]
    bars(axes[1, 0], "C    改变训练集  /  CASF2016，285 例", "Pafnucy 五次 RMSE 的均值，pK    越低越好",
         f"同口径增加 {after-before:.4f}。清理同时改变了训练数量与组成。",
         1.88, [0, .4, .8, 1.2, 1.6], [("原始划分", before, BLUE), ("CleanSplit", after, GOLD)], ".4f")
    marks = [(name, value(rows, "drug-3", role, n=n), color) for name, role, n, color in
             [("FEP+ 预测", "reported", "13732", BLUE), ("跨检测比较", "ceiling", "62", TEAL),
              ("同检测差值估计", "reference", "350", "#74ABA4")]]
    bars(axes[1, 1], "D    比较测量参照  /  三组对象不同", "两两 RMSE 或差值估计，kcal/mol    越低越好",
         "同检测差值由标准差换算。三组数值不能直接分摊预测误差。",
         1.56, [0, .3, .6, .9, 1.2, 1.5], marks, ".2f")
    fig.text(.05, .034, "原始资料    Buttenschoen 等  ·  Howard 等  ·  Graber 等  ·  Ross 等"
             "        数据与定位见 H013 的 ladders.csv 和原文复核记录。", color=SUB, fontsize=9)
    fig.savefig(HERE / "results/ladders.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
