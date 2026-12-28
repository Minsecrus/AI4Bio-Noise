"""Render the actual paired classifications and the limits of the comparison."""
import csv
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
style = runpy.run_path(str(HERE.parent / "H016-audit-budget/plot.py"))
plt, label, BODY, TITLE, ROMAN, BOLD, INK, GREEN, RUST = (
    style[k] for k in ("plt", "label", "BODY", "TITLE", "ROMAN", "BOLD", "INK", "GREEN", "RUST"))


def rows(name):
    with (HERE / "results" / (name + ".csv")).open(encoding="utf-8") as f:
        return list(csv.DictReader(f))


def main():
    pairs = sorted((r for r in rows("pairs") if r["scenario"] == "main"),
                   key=lambda r: (-int(r["direction"]), r["gene"]))
    panels = {r["scenario"]: r for r in rows("sensitivity") + rows("additional")}
    fig = plt.figure(figsize=(12.5, 7.0), dpi=190)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 2500), ylim=(1400, 0))
    ax.set_axis_off()
    muted, line = "#445c6f", "#cedadf"

    def left(x, y, text, size=11, color=INK, font=BODY):
        label(ax, x, y, text, font, size, color, "left")

    left(50, 80, "同一蛋白的两种构象，哪一种与单个模型预测不符？", 19.5, INK, TITLE)
    left(51, 167, "按结构首次公开日分期。两种构象在 2021 年底前均有记录，2022 年起又有其他论文的实验结构支持。", 12, muted)
    ax.plot([50, 2450], [228, 228], color=INK, lw=0.9)
    ax.plot([1255, 1255], [265, 1240], color=line, lw=0.8)
    left(50, 303, "每行一对，括号内为历史论文数", 13, INK, TITLE)
    for x, text in [(50, "蛋白"), (292, "预测"), (530, "历史多数"), (885, "历史少数")]:
        left(x, 393, text, 11.3, muted)
    for j, r in enumerate(pairs):
        y = 483 + 72 * j
        if j and pairs[j-1]["direction"] != r["direction"]:
            ax.plot([50, 1175], [y-36, y-36], color=line, lw=0.7)
        left(50, y, r["gene"], 11.4, INK, BOLD)
        left(292, y, r["model"].upper(), 11.7, muted, ROMAN)
        for k, x in (("common", 535), ("minor", 890)):
            conflict = int(r[k+"_conflict"])
            color = RUST if conflict else GREEN
            ax.scatter([x+12], [y], s=44, color=color, marker="x" if conflict else "o", lw=1.55)
            left(x+50, y, f'{r[k].upper()}  ({r[k + "_old"]})', 11.7, color, BOLD)
    left(53, 1224, "实心圆表示一致，叉号表示分歧。", 11, muted)

    left(1320, 303, "有多少对出现分歧？", 13, INK, TITLE)
    for x, text in [(1320, "比较范围"), (1920, "多数"), (2110, "少数"), (2310, "相差")]:
        label(ax, x, 393, text, BODY, 11.2, muted, "left" if x == 1320 else "center")
    for i, (key, title) in enumerate([("main", "按预定规则选取"), ("quarter", "少数票至多为多数的 1/4"),
                                      ("two_later", "两侧各有至少两篇新论文"), ("resolution_2", "后期分辨率不差于 2 Å"),
                                      ("dfg", "只比较 DFG 内外"), ("local_rsrz", "两侧局部拟合均未超线 *")]):
        y = 483 + 100 * i
        r = panels[key]
        ax.plot([1320, 2440], [y+48, y+48], color=line, lw=.5)
        left(1320, y, title, 11.3, INK, TITLE if i == 0 else BODY)
        for x, name in [(1920, "common"), (2110, "minor")]:
            label(ax, x, y, r[name+"_conflicts"]+" / "+r["pairs"], BOLD, 12.4, INK)
        label(ax, 2310, y, f"{float(r['gap'])*100:+.1f}", BOLD, 13, RUST)
    left(1321, 1108, "差值为少数减多数，单位为百分点。各行样本有重合。", 10.7, muted)
    left(1321, 1190, "* 事后核查每个代表结构的四个局部位置。", 10.7, muted)
    ax.plot([50, 2450], [1270, 1270], color=INK, lw=.8)
    left(50, 1334, "H027    比较固定的 AlphaFold DB v2 预测分类与实验结构分类。这里只观察分歧，未测得纠错工具的实际误报率。", 11.25, INK)
    fig.savefig(HERE / "results" / "pairs.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
