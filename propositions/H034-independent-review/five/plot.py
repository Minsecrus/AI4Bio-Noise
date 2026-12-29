"""Render the five-reader comparison from public aggregate tables."""
import csv
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
STYLE = runpy.run_path(str(HERE.parent/"heldout/plot.py"))
plt, label, BODY, ROMAN, BOLD, INK, GREEN, RUST, BLUE, LINE, GRAY = (
    STYLE[k] for k in "plt label BODY ROMAN BOLD INK GREEN RUST BLUE LINE GRAY".split())
NAMES = {"Abnormal": "异常", "Pneumothorax": "气胸", "Nodule or mass": "结节或肿块"}


def read(name):
    with (HERE/"results"/(name+".csv")).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def main():
    data = read("comparison")
    rotations = read("rotations")
    primary = data[0]
    assert primary["target"] == "Abnormal" and primary["scope"] == "all"
    fig = plt.figure(figsize=(12.8, 7.2), dpi=160)
    ax = fig.add_axes([0, 0, 1, 1], xlim=(0, 1280), ylim=(720, 0))
    ax.set_axis_off()

    def note(x, y, text, size=12, color=INK, align="left", font=BODY):
        label(ax, x, y, text, font, size, color, align)

    def line(x, y, x2, y2, color=LINE, width=.85):
        ax.plot([x, x2], [y, y2], color=color, lw=width, zorder=-1)

    note(32, 42, "已有两名医生的判断，加入模型能多找出多少分歧？", 21)
    note(33, 89, "188 张留出胸片来自 118 人。两人独立读片，另三人的多数票作为参照。模型只在反对旧标的票数相同时参与排序。", 12.5, GRAY)
    line(32, 119, 1248, 119, INK)
    line(566, 147, 566, 578)
    note(32, 157, "异常判断，47 个名额能找出几项？", 15)
    note(33, 198, "总计 59 项分歧。人工同票时取随机抽查的平均数。", 11.5, GRAY)
    for tick in (0, 10, 20, 30):
        x = 164 + tick*9.65
        line(x, 227, x, 531)
        note(x, 555, str(tick), 12.2, GRAY, "center", ROMAN)
    for i, (key, name) in enumerate([("random", "随机抽查"), ("model", "只用模型"), ("A", "只用医生 A"),
                                     ("B", "只用医生 B"), ("pair", "两人投票"), ("joint", "两人加模型")]):
        y = 248 + i*52
        x = float(primary[key])
        col = GREEN if i >= 4 else (BLUE if i else "#8595A7")
        note(33, y, name, 12.7, col if i >= 4 else INK)
        ax.barh(y, 9.65*x, left=164, height=21, color=col)
        note(176+9.65*x, y, f"{x:.2f}".rstrip("0").rstrip("."), 14.3, col, "left", BOLD)
    note(598, 157, "更换五人的分工，增量也会改变", 15)
    ax.plot(605, 198, marker="D", ms=6, color=GREEN)
    note(621, 198, "论文分工", 11.6, GREEN)
    ax.plot(733, 198, marker="o", ms=5.1, color="#94a8bc")
    note(747, 198, "其余九种分工（事后）", 11.6, GRAY)
    note(1210, 198, "原分工", 11.4, GRAY, "center")
    for tick in (-1, 0, 2, 4, 6, 8):
        x = 809 + tick*40
        line(x, 225, x, 527, GRAY if tick == 0 else LINE)
        note(x, 548, str(tick).replace("-", "−"), 12, GRAY, "center", ROMAN)
    for i, r in enumerate(data):
        y = 247 + i*50 + (i//2)*5
        if not i % 2:
            note(596, y+24, NAMES[r["target"]], 12.6)
        note(754, y, "全片" if r["scope"] == "all" else "每人一张", 10.8, GRAY, "right")
        other = sorted(float(p["gain"]) for p in rotations if p["target"] == r["target"]
                       and p["scope"] == r["scope"] and p["pair"] != "AB")
        gain = float(r["gain"])
        placed = [(809+gain*40, 0)]
        for x in other:
            cx = 809 + x*40
            off = next(a for a in [0, -9, 9, -18, 18, -27, 27]
                       if all((cx-px)**2+(a-py)**2 >= 8.3**2 for px, py in placed))
            placed.append((cx, off))
            ax.plot(cx, y+off, "o", ms=4.8, color="#94a8bc")
        ax.plot(809 + gain*40, y, "D", ms=6.2, color=GREEN, mec="white", mew=.65)
        value = f"{gain:+.2f}".replace("-", "−") if gain else "0.00"
        note(1210, y, value, 13.6, GREEN, "center", BOLD)
        if i in (1, 3):
            line(596, y+27, 1248, y+27)
    note(953, 578, "两人加模型命中数减去两人投票期望（项）", 11.3, GRAY, "center")
    line(32, 605, 1248, 605, INK)
    note(33, 637, "按旧标分层，各取四分之一向下取整。未标看高分，已标看低分。名额只计算送复核的影像，不包括两人预先读片的成本。", 11.7)
    note(33, 677, "改变分工会同时改变参照，十种结果共用同一批片。多数票不能独立确诊。资料来自 NIH、Zech 的复现模型与 Nabulsi 等的复读。", 11.4, GRAY)
    fig.savefig(HERE/"five.png", facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
