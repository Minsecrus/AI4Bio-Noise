"""Display the fixed-budget comparison and the two changes in listed cases."""
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
read = runpy.run_path(str(HERE/"analyze.py"))["read"]
style = runpy.run_path(str(HERE.parents[1]/"H016-audit-budget/plot.py"))
plt, label, BODY, ROMAN, BOLD, INK, GREEN, RUST = (
    style[k] for k in ("plt", "label", "BODY", "ROMAN", "BOLD", "INK", "GREEN", "RUST"))
GRAY, LINE = "#526479", "#dce4e7"


def main():
    counts = {(r["rule"], r["endpoint"]): float(r["hits"]) for r in read("results.csv")
              if r["scope"] == "all" and r["budget"] == "36"}
    moves = [r for r in read("attribution.csv") if r["listed"] == "1"]
    fig = plt.figure(figsize=(11.8, 6.5), dpi=170)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1180), ylim=(650, 0))
    ax.set_axis_off()

    def note(x, y, text, size=12, color=INK, align="left", face=BODY):
        label(ax, x, y, text, face, size, color, align)

    note(27, 36, "从 144 个旧正例中复核 36 个，模型分数多找出了谁？", 20)
    note(28, 78, "19 项后来进入补表 S3，其中 17 项达到较严标准。按推定行序加入 PSNP 分数，多选中 1–2 个入表项。", 12.5, GRAY)
    ax.plot([28, 1152], [104, 104], color=INK, lw=.7)
    note(28, 138, "前 36 名中，平均有多少项后来入表？", 14)
    note(716, 138, "入表项中，只有两项的入选机会增加", 14)
    ax.plot([687, 687], [128, 552], color=LINE, lw=.9)
    for x, c, m, name in ((37, GREEN, "o", "入表"), (130, RUST, "s", "其中达到较严标准")):
        ax.plot(x, 177, marker=m, ms=6, c=c)
        note(x+15, 177, name, 11.5, c)
    note(551, 177, "入表", 11.5, GREEN, "center")
    note(634, 177, "较严", 11.5, RUST, "center")
    for v in (0, 3, 6, 9, 12):
        x = 166+25*v
        ax.plot([x, x], [201, 524], color=LINE, lw=.8)
        note(x, 544, str(v), 11.5, GRAY, "center", ROMAN)
    names = [("flat", "等机会"), ("D", "距离"), ("P", "模型"), ("O", "观测"),
             ("DP", "距离 + 模型"), ("PO", "观测 + 模型"), ("DO", "距离 + 观测"), ("DPO", "三者合用")]
    ax.axhspan(444, 524, xmin=.018, xmax=.57, color="#eef6f5", zorder=-3)
    for i, (key, name) in enumerate(names):
        y = 218+i*40+(6 if i >= 4 else 0)
        note(28, y, name, 11.8)
        for endpoint, dy, color, marker, x in [("listed", -6, GREEN, "o", 551), ("strong", 6, RUST, "s", 634)]:
            n = counts[key, endpoint]
            end = 166+25*n
            ax.plot([166, end], [y+dy]*2, color=color, lw=1.35, alpha=.65)
            ax.plot(end, y+dy, color=color, marker=marker, ms=5.2)
            note(x, y, f"{n:.2f}".removesuffix(".00"), 13.5, color, "center", BOLD if i >= 6 else ROMAN)

    note(827, 179, "距离 + 观测", 12, GRAY, "center")
    note(1030, 179, "再加模型分数", 12, GRAY, "center")
    y = lambda rank: 204+(rank-15)*7
    ax.axhspan(200, y(36.5), xmin=710/1180, xmax=1151/1180, color="#eef6f5", zorder=-2)
    note(728, 221, "入选", 11, GREEN)
    ax.plot([710, 1151], [y(36.5)]*2, lw=.9, ls="--", color=GRAY)
    note(1142, y(36.5)+19, "36 名截止", 11, GRAY, "right")
    for r in moves:
        first, last, end = (int(r[k]) for k in ("DO_first", "DO_last", "DPO_first"))
        start = (first+last)/2
        color = RUST if int(r["strong"]) else GREEN
        suffix = f"{first}–{last}" if first != last else str(first)
        ax.plot([827, 1030], [y(start), y(end)], color=color, lw=1.8)
        ax.plot([827, 827], [y(first), y(last)], color=color, lw=3)
        for x, rank in ((827, start), (1030, end)):
            ax.plot(x, y(rank), marker="s" if int(r["strong"]) else "o", color=color, ms=6)
        note(813, y(start)-12 if first != last else y(start), f"第 {suffix} 名", 11.6, color, "right")
        note(1045, y(end), f"第 {end} 名", 11.6, color)
        note(928, (y(start)+y(end))/2-27 if int(r["strong"]) else y(34)-5, r["case"]+" 号", 12.5, color, "center")
    note(717, 470, "3 号从落选到入选，未达到较严标准。", 11.7, GREEN)
    note(717, 504, "68 号原来与另两项同分，三选二。", 11.7, RUST)
    note(717, 535, "加入分数后必选，入选机会增加三分之一。", 11.7, RUST)
    ax.plot([28, 1152], [569, 569], color=INK, lw=.7)
    note(28, 593, "同分按等机会分配，故左侧有小数。右侧只画入表项中入选机会有变的两项，编号为本次匿名序号。", 11.5)
    note(28, 623, "两项都在推定的第 3 折。分表缺原始编号，调换两对同折、同判别的分数即可使三者合用降至 11 项。", 11.5, GRAY)
    fig.savefig(HERE/"backtest.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
