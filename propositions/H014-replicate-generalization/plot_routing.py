"""Render the PRISM two-by-two comparison. Requires Matplotlib and Chinese fonts."""
import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
from matplotlib import font_manager
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent / "results"
INK, BLUE, TEAL = "#18212f", "#2b5687", "#09685f"


def font(family, weight):
    return font_manager.FontProperties(fname=font_manager.findfont(
        font_manager.FontProperties(family=family, weight=weight), fallback_to_default=False))


def rows(name):
    with (OUT/name).open(encoding="utf8", newline="") as f:
        return [r for r in csv.DictReader(f) if r["panel"] == "prism" and float(r["repeat_share"]) == .5
                and r["mode"] != "same"]


def render():
    summary = {r["mode"]: r for r in rows("cross_routing.csv")}
    contrasts = rows("routing_contrasts.csv")
    body, title = (font(["LXGW WenKai", "Noto Sans CJK SC", "Microsoft YaHei"], w) for w in (400, 500))
    roman, bold = (font(["STIX Two Text", "STIXGeneral"], w) for w in (400, 700))
    fig = plt.figure(figsize=(178/25.4, 55/25.4), dpi=420)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1680), ylim=(520, 0))
    ax.set_axis_off()

    def label(x, y, text, face=body, size=11, color=INK, align="center"):
        ax.text(x, y, text, va="center", ha=align, color=color, fontproperties=face, fontsize=size)

    for x, name in [(181, "再测记录"), (495, "调权方式"), (793, "均方误差"), (1295, "相对首行降幅")]:
        label(x, 54, name, title, 12.8)
    ax.plot([30, 1650], [104, 104], lw=.7, color=INK)
    ax.plot([30, 1650], [302, 302], lw=.55, color="#8f9fac")
    z = 1008
    ax.plot([z, z], [123, 484], lw=.55, color=INK)
    for i, row in enumerate(contrasts):
        m, k = row["mode"], row["policy"]
        y = [158, 247, 357, 446][i]
        col, fill = (BLUE, "#a9cff2") if m == "cross" else (TEAL, "#8ad6c6")
        if i % 2 == 0:
            label(180, y+44, "按特征匹配" if i == 0 else "按标识取回", body, 11.4, col)
            ax.plot([319, 335, 335, 319], [y-19, y-19, y+107, y+107], color=col, lw=.76)
        label(495, y, "共用权重" if k == "shared" else "分开调权")
        label(793, y, f"{float(summary[m][k]):.6f}", roman, 13)
        if i == 0:
            label(z+23, y, "基准", body, 10.8, INK, "left")
            continue
        gain = float(row["reduction"])
        length = gain*18800
        ax.barh(y, length, height=42, left=z, color=fill, edgecolor=col, linewidth=.66)
        label(z+length+23, y, f"{gain:.3%}", bold, 12.3, col, "left")
    fig.savefig(OUT/"routing.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    render()
