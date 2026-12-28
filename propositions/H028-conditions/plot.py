"""Figures from saved results only. Use the project's shared font choices."""
import csv
from pathlib import Path
import runpy
from statistics import mean

HERE = Path(__file__).resolve().parent
style = runpy.run_path(str(HERE.parent / "H016-audit-budget/plot.py"))
plt, label, BODY, TITLE, ROMAN, BOLD, INK, GREEN, RUST = (
    style[k] for k in ("plt", "label", "BODY", "TITLE", "ROMAN", "BOLD", "INK", "GREEN", "RUST"))
MUTED, LINE, BLUE = "#4d6274", "#cfdce4", "#315892"


def rows(name):
    with (HERE / "results" / (name + ".csv")).open(encoding="utf-8", newline="") as f:
        return list(csv.DictReader(f))


def canvas(title, note):
    fig = plt.figure(figsize=(12.5, 7.2), dpi=170)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 2500), ylim=(1440, 0))
    ax.set_axis_off()

    def left(x, y, text, size=11, color=INK, font=BODY):
        label(ax, x, y, text, font, size, color, "left")
    left(50, 80, title, 19, INK, TITLE)
    left(50, 163, note, 11.6, MUTED)
    ax.plot([50, 2450], [220, 220], color=INK, lw=.8)
    ax.plot([50, 2450], [1308, 1308], color=INK, lw=.8)
    return fig, ax, left


def save(fig, name):
    fig.savefig(HERE / "results" / (name+".png"), facecolor="white")
    plt.close(fig)


def conditions():
    scores = {r["model"]: r for r in rows("scores") if r["scenario"] == "main"}
    data = sorted(rows("cross_paper"), key=lambda r: -float(r["C"]))
    fig, ax, left = canvas("测量后得到的晶格信息，能帮助辨认同一蛋白的不同构象吗？",
                           "按结构首次公开日期分期，用截至 2021 年的记录预测 2022 年起其他论文的结构分类。两图回答不同问题。")
    ax.plot([1210, 1210], [260, 1250], lw=.6, color=LINE)
    left(50, 298, "31 种蛋白   ·   264 条结构的预测误差", 13.6, INK, TITLE)
    left(50, 378, "四类 Brier 分数越低越好。蛋白等权，蛋白内论文等权。", 10.9, MUTED)
    x0 = 515
    for k in (0, .2, .4, .6):
        x = x0 + k*950
        ax.plot([x, x], [490, 965], color=LINE, lw=.6)
        label(ax, x, 459, f"{k:.1f}", ROMAN, 11.3, MUTED)
    for i, (key, title, color) in enumerate([
            ("A", "只知蛋白身份", MUTED), ("B", "加构建体和结晶条件", BLUE),
            ("C", "再加晶格信息", GREEN), ("L", "只加晶格信息", GREEN)]):
        y = 543 + i*119
        value = float(scores[key]["brier"])
        left(52, y, key, 12.8, color, BOLD)
        left(108, y, title, 11.0)
        ax.barh(y, 950*value, height=46, left=x0, color=color, alpha=1 if key != "L" else .60)
        left(x0 + 950*value+18, y, f"{value:.3f}", 12.7, color, BOLD)
    left(51, 1039, "B 的平均误差比 A 略高。按条目等权时方向相反。", 11.2)
    left(51, 1121, "C 的平均误差比 B 低 12.9%。晶格来自同一场实验，", 11.2)
    left(51, 1194, "只能用于测量后的辨认。", 11.2)
    left(1270, 298, "10 种蛋白   ·   两条记录的状态能否配对？", 13.6, INK, TITLE)
    left(1270, 377, "限跨论文、不同状态的记录。平手计半，A 始终平手。", 10.9, MUTED)
    sx = lambda x: 1510 + x*675
    for t in (0, .5, 1):
        ax.plot([sx(t), sx(t)], [488, 1160], lw=.7, color=MUTED if t == .5 else LINE,
                linestyle="--" if t == .5 else "-")
        label(ax, sx(t), 455, f"{t:.0%}", ROMAN, 11.1, MUTED)
    label(ax, 2290, 455, "B", BOLD, 12.8, BLUE)
    label(ax, 2410, 455, "C", BOLD, 12.8, GREEN)
    for j, r in enumerate(data):
        y = 525 + 67*j
        left(1268, y, r["gene"], 11.4, INK, BOLD)
        a, b = (float(r[k]) for k in "BC")
        ax.plot([sx(a), sx(b)], [y, y], lw=1.7, color=LINE, zorder=2)
        ax.scatter([sx(a)], [y], s=43, marker="o", facecolor="white", edgecolor=BLUE, zorder=3)
        ax.scatter([sx(b)], [y], s=21, marker="D", color=GREEN, zorder=4)
        label(ax, 2290, y, f"{a:.0%}", ROMAN, 11.6, BLUE)
        label(ax, 2410, y, f"{b:.0%}", ROMAN, 11.6, GREEN)
    left(1268, 1231, "蛋白等权的配对得分", 11.3, INK, TITLE)
    for k, x, c in (("B", 2290, BLUE), ("C", 2410, GREEN)):
        label(ax, x, 1231, f"{mean(float(r[k]) for r in data):.1%}", BOLD, 12, c)
    left(51, 1370, "H028    左图为预定主比较及单项对照。右图为追加分析，论文对数量从 1 到 149 不等。两图都用 KLIFS 分类评分。", 11.1, MUTED)
    save(fig, "conditions")


def casp():
    data = [r for r in rows("casp_scores") if r["difference"]]
    data.sort(key=lambda r: -float(r["difference"]))
    summary = {r["group"]: r for r in rows("casp_summary")}
    fig, ax, left = canvas("Gemini 与 AlphaFold 3 联用后，哪些目标贡献了平均提升？",
                          "按 Google 发布的 CASP17 图 1 读数。15 个目标中，H2424 未给出基线，余下 14 个可成对比较。")
    left(50, 295, "每一行是一个目标，横线两端为两套流程的 TM 分数", 12.6, INK, TITLE)
    pos = lambda v: 375 + 885*(v-.2)/.8
    for x in (.2, .4, .6, .8, 1):
        ax.plot([pos(x)]*2, [415, 1260], color=LINE, lw=.5)
        label(ax, pos(x), 379, f"{x:.1f}", ROMAN, 11, MUTED)
    left(51, 379, "目标", 10.8, MUTED)
    left(1350, 379, "变化", 10.8, MUTED)
    for i, r in enumerate(data):
        y = 440 + 60.1*i
        if i == 6:
            ax.plot([50, 1480], [y-30]*2, lw=.75, color=LINE)
        a, b, diff = (float(r[k]) for k in ("baseline", "agent", "difference"))
        color = GREEN if diff > 0 else RUST
        left(51, y, r["target"], 11.3, INK, BOLD if r["case"] else ROMAN)
        ax.plot([pos(a), pos(b)], [y]*2, lw=1.5, color=color, alpha=.7)
        ax.scatter([pos(a)], [y], marker="o", s=35, facecolor="white", edgecolor=MUTED, zorder=3)
        ax.scatter([pos(b)], [y], marker="D", s=19, color=color, zorder=4)
        label(ax, 1400, y, f"{diff:+.3f}".replace("-", "−"), BOLD, 11.8, color)
    ax.plot([1530]*2, [267, 1265], lw=.7, color=LINE)
    left(1595, 301, "14 对的平均提升约 0.179", 13.5, INK, TITLE)
    left(1595, 387, "空心圆为 AF3 基线，菱形为联用结果。", 11, MUTED)
    left(1595, 462, "绿色表示上升，棕色表示下降。", 11, MUTED)
    left(1595, 591, "原文详述的 6 对", 12.8, INK, TITLE)
    left(1595, 697, f"+{float(summary['highlighted']['mean_change']):.3f}", 21, GREEN, BOLD)
    left(1860, 697, "平均变化，6 升 0 降", 11.6)
    left(1595, 825, "其余 8 对", 12.8, INK, TITLE)
    left(1595, 931, f"+{float(summary['remaining']['mean_change']):.3f}", 21, INK, BOLD)
    left(1860, 931, "平均变化，4 升 4 降", 11.6)
    left(1595, 1067, "详述的 6 个案例贡献约 98.6% 的净增量。", 10.8)
    left(1595, 1151, "案例为事后选择。其余 8 对的平均差很小，", 10.8)
    left(1595, 1220, "每根柱顶偏移 1 像素就可能改变方向。", 10.8)
    left(51, 1370, "H028    来源为 Google Antigravity 团队 2026 年 12 月 15 日公布的实验结构对照。图上数值为像素估读，未重跑模型。", 11, MUTED)
    save(fig, "casp")


if __name__ == "__main__":
    conditions()
    casp()
