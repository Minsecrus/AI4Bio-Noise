"""Draw sample-level conditional changes and the exploratory follow-up comparison."""
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
read = runpy.run_path(str(HERE/"analyze.py"))["read"]
style = runpy.run_path(str(HERE.parents[2]/"H016-audit-budget/plot.py"))
plt, label, BODY, ROMAN, INK, GREEN, RUST = (
    style[k] for k in ("plt", "label", "BODY", "ROMAN", "INK", "GREEN", "RUST"))
GRAY, LINE = "#526479", "#dce4e7"


def main():
    primary = {r["input"]: float(r["pct"]) for r in read("effects.csv")
               if r["scope"] == "sample" and r["method"] == "pooled"}
    wider = {r["input"]: float(r["pct_148"]) for r in read("context.csv")}
    split = {r["input"]: r for r in read("split.csv")}
    pairs = read("../samples/pairs.csv")
    fig = plt.figure(figsize=(11.8, 7.4), dpi=160)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1180), ylim=(740, 0))
    ax.set_axis_off()

    def note(x, y, text, size=12, color=INK, align="left", face=BODY):
        label(ax, x, y, text, face, size, color, align)

    def mark(x, y, color, shape="o", hollow=False):
        ax.plot(x, y, marker=shape, ms=6.3, mec=color, mfc="white" if hollow else color,
                mew=1.2, zorder=4)

    note(27, 34, "删去四项的影响有多大？其余疑点的证据有无差别？", 20)
    note(28, 76, "图 2D 的 16 对公开成品表  /  每行一个样本，按 GEO 名称分组，两侧分别求和再相除", 12, GRAY)
    ax.plot([28, 1150], [100, 100], color=INK, lw=.7)
    note(28, 132, "条件与重复号", 13)
    note(241, 132, "删去达标项后，样本指数的相对升幅", 13.7)
    note(742, 132, "另 144 项中，后来入表组与未入表组的比值", 13.0)
    for x, c, m, text, hollow in [(247, GREEN, "o", "直接复核的 4 项", False),
                                  (448, RUST, "s", "距离超过 41 的 148 项", False),
                                  (749, INK, "o", "两组分别汇总", False),
                                  (924, GRAY, "o", "各删一项后的最低值", True)]:
        mark(x, 166, c, m, hollow)
        note(x+14, 166, text, 11.2, c)
    for g in range(4):
        if g % 2 == 0:
            ax.axhspan(193+g*107, 300+g*107, xmin=.019, xmax=.98, color="#f5f8fa", zorder=0)
    for start, step, suf in [(246, 67, "%"), (750, 64, "×")]:
        for tick in range(7):
            x = start + tick*step
            ref = tick == (0 if suf == "%" else 1)
            ax.plot([x, x], [193, 621], c="#8796a1" if ref else LINE,
                    lw=1.05 if ref else .65, linestyle="--" if ref else "-", zorder=1)
            note(x, 642, str(tick)+suf, 11, GRAY, "center", ROMAN)
    for i, group in enumerate(("untagged", "Slz1", "Npl3", "Pab1")):
        top = 193+i*107
        note(29, top+53, "对照" if not i else group.upper(), 12.5)
        for j, cond in enumerate(("DMSO", "Auxin")):
            section = [r for r in pairs if r["group"] == group and r["condition"] == cond]
            for row in section:
                name = row["input"]
                y = top+16+j*53+(int(row["replicate"])-1)*22
                note(186, y, ("IAA" if j else "DMSO")+"  "+row["replicate"], 10.5, GRAY, "right", ROMAN)
                a, b = 246+67*primary[name], 246+67*wider[name]
                ax.plot([a, b], [y, y], c="#b1bdc7", lw=1, zorder=2)
                mark(a, y, GREEN)
                mark(b, y, RUST, "s")
                a, b = (750+64*float(split[name][k]) for k in ("worst_loo", "ratio"))
                ax.plot([a, b], [y, y], c="#93a2af", lw=1, zorder=2)
                mark(a, y, GRAY, hollow=True)
                mark(b, y, INK)
    ax.plot([28, 1150], [664, 664], color=INK, lw=.7)
    note(28, 688, "左图为假设删除。右图按 2024 年名单分组，虚线为两组相等。每份样本有 4–11 项入表、31–83 项未入表。", 11.5)
    note(28, 716, "同一位置可在多行出现。分组差异可能与可测性有关，不能单凭这些指数判定旧标签真伪。", 11.5, GRAY)
    fig.savefig(HERE/"impact.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
