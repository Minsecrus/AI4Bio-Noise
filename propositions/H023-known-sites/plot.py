"""Plot the fixed sets. Need matplotlib and the fonts used by H016."""
from pathlib import Path
import csv
import runpy

BASE = Path(__file__).resolve().parent
style = runpy.run_path(str(BASE.parent/"H016-audit-budget/plot.py"))
plt, label, BODY, TITLE, ROMAN, BOLD, INK, GREEN, RUST = [
    style[k] for k in ("plt","label","BODY","TITLE","ROMAN","BOLD","INK","GREEN","RUST")]


def table(name):
    with (BASE/"results"/(name+".csv")).open(encoding="utf8") as f:
        return [r for r in csv.DictReader(f) if r["selection"]=="all_six"]


def main():
    rows = {(r["group"],r["cut"]):r for r in table("summary")}
    context = {r["cut"]:r for r in table("context")}
    fig = plt.figure(figsize=(9.7,4.2),dpi=300)
    ax = fig.add_axes([0,0,1,1], xlim=(0,2200),ylim=(950,0))
    ax.set_axis_off()
    muted = "#475968"
    label(ax,28,58,"同一位置的旧差值，能预测下一次的两组得分差吗？",TITLE,16,INK,"left")
    label(ax,31,129,"均方误差相对变化",BODY,11.4,muted,"left")
    for x,col,txt in ((520,GREEN,"误差下降"),(840,RUST,"误差上升")):
        ax.plot(x,129,"o",color=col,ms=6)
        label(ax,x+30,129,txt,BODY,11.4,col,"left")
    label(ax,2158,129,"每组各留一份，合并九种划分计分",BODY,11.4,muted,"right")
    ax.plot([30,2170],[186,186],color=INK,lw=.8)
    label(ax,28,245,"最低覆盖量",TITLE,11.6,INK,"left")
    label(ax,800,245,"与预测零差值相比",TITLE,12.4)
    label(ax,1690,245,"与已标记组的两种均值相比",TITLE,12.4)
    for origin in (793,1708):
        for tick in (-50,-25,0,25,50):
            x = origin+4.8*tick
            ax.plot([x,x],[344,829],color="#d6ddde" if tick else "#728187",lw=.64)
            label(ax,x,307,(f"{tick:+d}%" if tick else "0").replace("-","−"),ROMAN,10.7,muted)
    def dot(origin,y,v):
        value = 100*float(v)
        x = origin+4.8*value
        color = GREEN if value<0 else RUST
        ax.plot([origin,x],[y,y],color=color,lw=2.3,solid_capstyle="butt")
        ax.plot(x,y,"o",color=color,ms=5.4)
        label(ax,x+(23 if value>0 else -23),y,f"{value:+.1f}%".replace("-","−"),BOLD,11.5,
              color,"left" if value>0 else "right")
    for j,cut in enumerate(("1","5","10")):
        y = 420+165*j
        yes,no = rows["marked",cut],rows["unmarked",cut]
        label(ax,117,y,cut,BOLD,14)
        for dy,r,txt in ((-33,yes,"已标记"),(33,no,"未标记")):
            label(ax,253,y+dy,txt,BODY,10.9,INK,"left")
            dot(793,y+dy,r["site_vs_zero"])
        for dy,txt,value in ((-33,"全组均值",yes["site_vs_uniform"]),(33,"同背景均值",context[cut]["site_vs_context"])):
            label(ax,1225,y+dy,txt,BODY,10.6,INK,"left")
            dot(1708,y+dy,value)
        if j<2:
            ax.plot([30,2170],[y+82.5]*2,color="#d9e2e2",lw=.6)
    ax.plot([30,2170],[844]*2,color=INK,lw=.7)
    label(ax,34,898,"三档分别有 369、241、158 个历史标记位置。覆盖门槛适用于六份材料，三档范围相互嵌套。",BODY,11.3,muted,"left")
    fig.savefig(BASE/"results/contrast.png",facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
