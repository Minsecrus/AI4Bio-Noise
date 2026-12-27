"""Draw four representative H013 ladders from data/ladders.csv. Needs matplotlib."""
import csv
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
BLUE, ORANGE = "#257de0", "#f47230"
INK, MUTED, BASE = "#1a1a1a", "#595959", "#c2c2c2"

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "SimHei", "Arial"]
plt.rcParams["axes.unicode_minus"] = False


def rows_for(ladder):
    with (HERE / "data" / "ladders.csv").open(encoding="utf-8-sig", newline="") as f:
        return [r for r in csv.DictReader(f) if r["ladder_id"] == ladder]


def tidy(ax, title, ylabel):
    ax.set_title(title, fontsize=10.5, color=INK, loc="left", pad=10)
    ax.set_ylabel(ylabel, fontsize=9, color=MUTED)
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(BASE)
    ax.tick_params(colors=MUTED, labelsize=8.5)
    ax.set_xticks([])


def ladder(ax, steps, color, label_side=1.0):
    """One method's values across evaluation conditions, as a labelled dot path."""
    xs = range(len(steps))
    ax.plot(xs, [v for _, v in steps], color=color, lw=2, marker="o", ms=8,
            mec="#ffffff", mew=2, zorder=3, clip_on=False)
    for x, (text, v) in zip(xs, steps):
        ax.annotate(f"{text}\n{v:g}", (x, v), textcoords="offset points",
                    xytext=(0, 10 * label_side), fontsize=8,
                    ha="center", va="bottom" if label_side > 0 else "top", color=INK)


def refline(ax, y, text, va="bottom"):
    ax.axhline(y, color=MUTED, lw=1.2, ls=(0, (4, 3)), zorder=1)
    ax.annotate(text, (1.0, y), xycoords=("axes fraction", "data"), ha="right",
                va=va, fontsize=8, color=MUTED,
                xytext=(0, 3 if va == "bottom" else -3), textcoords="offset points")


def main():
    fig, axes = plt.subplots(1, 4, figsize=(13.5, 3.9), dpi=200)
    fig.subplots_adjust(left=0.05, right=0.985, top=0.78, bottom=0.08, wspace=0.42)

    ax = axes[0]
    tidy(ax, "对接：水分在评估，不在测量\nPoseBusters，成功率 %", "成功率 %")
    ladder(ax, [("按原判据", 72), ("加物理检查", 47), ("再去泄漏*", 12)], BLUE)
    ladder(ax, [("", 58), ("Vina", 56), ("", 58)], ORANGE, label_side=-1.4)
    refline(ax, 98.8, "晶体自检 98.8（C 级，不同指标）")
    ax.set_ylim(0, 112)
    ax.annotate("DiffDock", (0, 72), xytext=(-4, -14), textcoords="offset points",
                ha="left", va="top", fontsize=8, color=INK)

    ax = axes[1]
    tidy(ax, "病理切片：站点签名泄漏\nTCGA 祖先-BRCA，AUROC", "AUROC")
    ladder(ax, [("常规交叉验证", 0.798), ("站点隔离后", 0.507)], BLUE)
    refline(ax, 0.5, "随机水平 0.5", va="top")
    ax.set_ylim(0.38, 0.92)

    ax = axes[2]
    tidy(ax, "单细胞：指标本身饱和\n绝对表达 Pearson 相关", "Pearson r")
    ax.axhspan(0.915, 0.975, color="#e9eef6", zorder=0)
    ladder(ax, [("模型报告值", 0.95)], BLUE)
    ax.annotate("（多数数据集 >0.95）", (0, 0.95), xytext=(0, -16),
                textcoords="offset points", ha="center", fontsize=8, color=MUTED)
    refline(ax, 0.975, "重复实验板 0.975")
    refline(ax, 0.915, "连条件配错的对照也有 0.915", va="top")
    ax.set_ylim(0.86, 1.0)
    ax.set_xlim(-0.6, 0.6)

    ax = axes[3]
    tidy(ax, "亲和力：离测量下限还很远\nCASF2016，RMSE（pK，越低越好）", "RMSE（pK 单位）")
    for color, name, lo, hi in ((BLUE, "Pafnucy", 1.046, 1.484), (ORANGE, "GEMS", 1.223, 1.308)):
        ax.plot([0, 1], [lo, hi], color=color, lw=2, marker="o", ms=8,
                mec="#ffffff", mew=2, zorder=3, clip_on=False)
    for xy, text, dx, dy, ha, va in (((0, 1.046), "Pafnucy  1.046", 0, -12, "center", "top"),
                                     ((1, 1.484), "1.484", 0, 10, "center", "bottom"),
                                     ((0, 1.223), "GEMS  1.223", -8, 8, "right", "bottom"),
                                     ((1, 1.308), "1.308", 10, -4, "left", "top")):
        ax.annotate(text, xy, textcoords="offset points", xytext=(dx, dy),
                    fontsize=8, ha=ha, va=va, color=INK)
    refline(ax, 0.54, "Ki 对间差 SD 0.54（B 级）", va="top")
    refline(ax, 0.68, "IC50 对间差 σ 0.68（B 级）")
    ax.set_ylim(0.3, 1.75)
    ax.set_xlim(-0.35, 1.35)
    ax.set_xticks([0, 1], ["标准划分", "去泄漏(CleanSplit)"], fontsize=8.5, color="#595959")
    fig.text(0.05, 0.015, "* 换无泄漏基准集，与前两步不同样本（B 级，只作并列）。数据与出处见 data/ladders.csv；"
             "虚线为各自论文报告的测量一致性参考。", fontsize=7.5, color=MUTED)
    out = HERE / "results" / "ladders.png"
    fig.savefig(out, facecolor="#ffffff")
    print(out)


if __name__ == "__main__":
    main()
