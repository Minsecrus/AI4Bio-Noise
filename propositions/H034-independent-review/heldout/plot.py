"""Plot H034 from the public tables. No record-level inputs required."""
import csv
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
STYLE = runpy.run_path(str(HERE.parents[1]/"H016-audit-budget/plot.py"))
plt, label, BODY, ROMAN, BOLD, INK, GREEN, RUST = (
    STYLE[k] for k in ("plt", "label", "BODY", "ROMAN", "BOLD", "INK", "GREEN", "RUST"))
GRAY, LINE, BLUE = "#526479", "#d6e1e4", "#466790"
NAMES = {"Nodule or mass":"结节或肿块", "Pneumothorax":"气胸"}


def read(name, scope):
    with (HERE/"results"/(name+".csv")).open(encoding="utf8", newline="") as f:
        return [r for r in csv.DictReader(f) if r["scope"] == scope]


def main():
    first = {(r["task"], int(r["old"])): r for r in read("strata", "one_per_patient")}
    all_rows = {r["task"]:r for r in read("actions", "all")}
    fig = plt.figure(figsize=(12.0, 6.75), dpi=165)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1200), ylim=(675, 0))
    ax.set_axis_off()

    def note(x, y, text, size=12, color=INK, align="left", face=BODY):
        label(ax, x, y, text, face, size, color, align)

    def line(x, y, x2, y2, color=LINE, width=.85):
        ax.plot([x, x2], [y, y2], color=color, lw=width, zorder=-1)

    note(28, 38, "模型挑出的胸片更常出现分歧，直接改标却会增加分歧", 20)
    note(29, 81, "旧表未标时优先查高分，已标时优先查低分。各组取四分之一，向下取整。分歧指旧标与专家复核表不一致。", 12.6, GRAY)
    line(28, 110, 1171, 110, INK)
    line(675, 132, 675, 560)
    note(28, 149, "每人一张，180 人中有多少比例出现分歧？", 14.5)
    for x, marker, color, name in [(35, "o", GREEN, "入选组"), (141, "s", BLUE, "其余组")]:
        ax.plot(x, 193, marker=marker, ms=6.8, c=color)
        note(x+15, 193, name, 12, color)
    for x, text, color in [(467, "入选", GREEN), (542, "其余", BLUE), (622, "校正后 p", GRAY)]:
        note(x, 193, text, 11.5, color, "center")
    for tick in (0, 25, 50, 75, 100):
        x = 174+2.45*tick
        line(x, 222, x, 500)
        note(x, 527, str(tick)+"%", 12.2, GRAY, "center", ROMAN)
    for i, task in enumerate(NAMES):
        for old in (0, 1):
            y = 253 + i*146 + old*69
            r = first[task, old]
            note(28, y-11, NAMES[task], 12.8)
            note(28, y+13, "已标，查低分" if old else "未标，查高分", 10.8, GRAY)
            x1, x2 = [174+245*float(r[col]) for col in ("rest_rate", "selected_rate")]
            line(x1, y, x2, y, "#8dafb3", 2.1)
            ax.plot(x1, y, "s", color=BLUE, ms=6.4)
            ax.plot(x2, y, "o", color=GREEN, ms=7.2)
            note(467, y, r["hits"]+"/"+r["k"], 14, GREEN, "center", BOLD)
            note(542, y, r["missed"]+"/"+str(int(r["n"])-int(r["k"])), 13.8, BLUE, "center", ROMAN)
            note(622, y, f"{float(r['p_holm']):.4f}", 12.8, GRAY, "center", ROMAN)
    line(28, 359, 654, 359)
    note(704, 149, "全部 408 张，处理后还剩多少项分歧？", 14.5)
    note(704, 193, "每个征象各查 101 项，同一片可涉及两项。", 12, GRAY)
    for tick in (0, 25, 50, 75, 100):
        x = 850+tick*2.74
        line(x, 223, x, 503)
        note(x, 527, str(tick), 12.2, GRAY, "center", ROMAN)
    for i, task in enumerate(NAMES):
        y = 235+146*i
        r = all_rows[task]
        note(704, y, NAMES[task], 12.8)
        for j, (col, text, color) in enumerate([("before", "保留原标", BLUE),
                                               ("after_review", "按复核结果改", GREEN),
                                               ("after_flip", "入选全部反转", RUST)]):
            cy = y+35+j*29
            count = int(r[col])
            note(704, cy, text, 11.7, color)
            ax.barh(cy, count*2.74, height=14, left=850, color=color)
            note(862+count*2.74, cy, str(count), 14.5, color, "left", BOLD)
    line(704, 359, 1171, 359)
    line(28, 566, 1171, 566, INK)
    note(29, 597, "左图按随访号选片后再分组，四项单侧检验用 Holm 法校正。已标气胸仅选中 3 人，其余 12 人中也有 8 人与旧标不符。", 11.5)
    note(29, 636, "右图是假设改标的结果。专家复读同一张片，评估时把不确定也计入阳性。数据来自 NIH 胸片、Zech 复现和 Majkowska 等。", 11.5, GRAY)
    fig.savefig(HERE/"heldout.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
