"""Draw H017 from the offline results. Use the same typography as H016."""
import csv
from pathlib import Path
import runpy

OUT = Path(__file__).resolve().parent/"results"
style = runpy.run_path(str(OUT.parents[1]/"H016-audit-budget/plot.py"))
plt, label, BODY, TITLE, ROMAN, BOLD, INK, GREEN, RUST = (
    style[k] for k in ("plt", "label", "BODY", "TITLE", "ROMAN", "BOLD", "INK", "GREEN", "RUST"))


def primary(name):
    with (OUT/name).open(encoding="utf-8", newline="") as f:
        return [r for r in csv.DictReader(f) if r["panel"] == "prism" and r["seed"] == "1701"]


def paths():
    rows = primary("paths.csv")
    fig = plt.figure(figsize=(178/25.4, 118/25.4), dpi=400)
    for index, (metric, title, low, high, ticks, fmt) in enumerate([
        ("current", "当前库的拟合误差", .27, .422, [.28, .34, .40], ".2f"),
        ("wrong_rate", "指向错误记录的比例", .096, .141, [.10, .12, .14], ".0%"),
        ("old", "留出板的旧值重建误差", .40520, .40565, [.4053, .40545, .4056], ".5f"),
        ("third", "留出板的再测误差", .5203, .5275, [.521, .524, .527], ".3f")
    ]):
        x, y = .124+.477*(index % 2), .604-.48*(index//2)
        ax = fig.add_axes([x, y, .301, .284], xlim=(-.22, 10.2), ylim=(low, high))
        span = high-low
        ax.set_axis_off()
        label(ax, 5., high+.215*span, title, TITLE, 12.1)
        def rule(u, v, **extras):
            ax.plot(u, v, color=INK, lw=.64, clip_on=False, **extras)
        rule([-.22, -.22, 10.2], [high, low, low])
        for t in ticks:
            rule([-.37, -.22], [t, t])
            label(ax, -.56, t, format(t, fmt), ROMAN, 10.4, align="right")
        for t in range(0, 11, 2):
            rule([t, t], [low-.022*span, low])
            label(ax, t, low-.119*span, str(t), ROMAN, 10.9)
        label(ax, 11.02, low-.116*span, "轮", BODY, 10.4, align="left")
        ax.axvline(2, color="#74868d", lw=.68, ls=(0, (3, 3)), zorder=0)
        def series(name):
            return [float(r[metric]) for r in rows if r["scenario"] == name]
        main = series("gap50")
        if index >= 2:
            frozen = series("frozen50")
            ax.plot(range(11), frozen, color=GREEN, lw=1.22, ls=(0, (3, 2)), marker="s",
                    markersize=3.3, markerfacecolor="white", markeredgewidth=.85, markevery=range(2, 11))
            for values, text, color in [(frozen, "冻结", GREEN), (main, "动态", RUST)]:
                label(ax, 10.46, values[-1], text, BODY, 10.6, color, "left")
        ax.plot(range(11), main, color=RUST, lw=1.35, marker="o", markersize=3.55,
                markerfacecolor=RUST, markeredgewidth=.6, markeredgecolor="white")
        if index == 0:
            label(ax, 10, .307, f"{main[-1]:.4f}", BOLD, 12, RUST)
        if index == 1:
            label(ax, 10, .1268, f"{main[-1]:.2%}", BOLD, 12, RUST)
        if index == 2:
            ax.scatter(2, main[2], s=25, facecolor="white", edgecolor=RUST, lw=1, zorder=4)
            label(ax, 4.35, .405493, "第 2 轮最低", BODY, 10.6, RUST)
    fig.savefig(OUT/"rounds.png", facecolor="white")
    plt.close(fig)


def rates():
    rows = {r["scenario"]: r for r in primary("summary.csv")}
    fig = plt.figure(figsize=(178/25.4, 72/25.4), dpi=400)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1680), ylim=(680, 0))
    ax.set_axis_off()
    for x, title in [(180, "听从模型的概率"), (635, "错链率变化（百分点）"), (1294, "留出板旧值重建误差变化")]:
        label(ax, x, 54, title, TITLE, 11.8)
    ax.plot([36, 1644], [111, 111], lw=.67, color=INK)
    for i, p in enumerate(range(0, 101, 25)):
        row = rows[f"gap{p}"]
        y = 179+i*111
        label(ax, 180, y, f"{p}%", BOLD if p == 50 else ROMAN, 12.6)
        for x, field, scale, fmt in [(525, "change_wrong_rate", 36, "+.2f"), (1196, "change_old", 150000, "+.6f")]:
            value = float(row[field])*(100 if x == 525 else 1)
            end = x+value*scale
            edge, fill = (RUST, "#f6c4ac") if value > 0 else (GREEN, "#adddd3")
            ax.barh(y, end-x, left=x, height=46, color=fill, edgecolor=edge, lw=.72)
            label(ax, end+(21 if value > 0 else -21), y, format(value, fmt).replace("-", "−"),
                  BOLD if p == 50 else ROMAN, 11.7, edge, "left" if value > 0 else "right")
    for x in (525, 1196):
        ax.plot([x, x], [141, 659], lw=.6, color=INK)
    fig.savefig(OUT/"rates.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    paths()
    rates()
