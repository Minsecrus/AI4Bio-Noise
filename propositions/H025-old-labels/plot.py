"""Read counts from the fixed-budget tables and distinguish total and outside yields."""
import csv
from pathlib import Path
import runpy

BASE = Path(__file__).resolve().parent
STYLE = runpy.run_path(str(BASE.parent/"H016-audit-budget/plot.py"))
plt,label,BODY,TITLE,ROMAN,BOLD,INK,GREEN,RUST = (
    STYLE[k] for k in ("plt","label","BODY","TITLE","ROMAN","BOLD","INK","GREEN","RUST"))


def read(name):
    with (BASE/"results"/(name+".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


def main():
    a = {r["group"]:int(r["listed"]) for r in read("arms")
         if (r["scope"],r["matching"],r["rule"])==("all","strata","both")}
    ref = float(next(r["random_next"] for r in read("changes")
                if (r["scope"],r["matching"],r["rule"])==("all","strata","both")))
    points = [r for r in read("allocations") if r["n"]=="206"]
    policy = {r["bonus"]:int(r["old"]) for r in read("policies") if r["n"]=="206"}
    slate,line,pale = "#506579","#d6dfe3","#d8e7e7"
    fig = plt.figure(figsize=(10.5,5.55),dpi=210)
    ax = fig.add_axes([0,0,1,1],xlim=(0,2300),ylim=(1216,0))
    ax.set_axis_off()
    def left(x,y,s,size=11.2,color=INK,font=BODY):
        label(ax,x,y,s,font,size,color,"left")
    left(42,71,"同样复查 206 个位置，旧表能帮我们找到什么？",17.8,INK,TITLE)
    left(43,154,"用 2019 年公开分数重排名，计算各份名单中有多少个位置在 2024 年补表 S3 获同向指认。",11.8,slate)
    ax.plot([40,2260],[213,213],color=INK,lw=.8)
    ax.plot([1060,1060],[260,1050],color=line,lw=.8)
    left(42,287,"只从旧表外挑选",14,INK,TITLE)
    left(43,365,"换掉 135 个复算误报，在原来各层按分差补齐",11,slate)
    for i,(title,value,col,which) in enumerate([
            ("原名单",a["before"],GREEN,"out"),("筛除并补齐",a["after"],RUST,"in"),
            ("随机换出参照",ref,slate,None)]):
        y = 530+172*i
        left(45,y,title,11.2)
        ax.barh(y,value*18.4,left=383,height=75,color=col)
        label(ax,404+value*18.4,y,f"{value:g}" if which else f"{value:.1f}",BOLD,14,col,"left")
        if which:
            ax.barh(y,a["kept"]*18.4,left=383,height=75,color=pale)
            label(ax,383+9.2*a["kept"],y,str(a["kept"]),BOLD,12.3,INK)
            label(ax,383+18.4*a["kept"]+9.2*a[which],y,str(a[which]),BOLD,12.3,"white")
    left(43,989,"浅色是保留的 7 个命中。随机参照在同层换出",10.7,slate)
    left(43,1049,"相同数量，按分差递补，显示期望值。",10.7,slate)
    left(1120,287,"把旧表内的位置也放回来",14,INK,TITLE)
    left(1122,365,"两组内各按分差排序，横轴为留给旧表的名额",11,slate)
    X = lambda k:1210+5.55*k
    Y = lambda v:956-5.45*v
    for val in (0,20,40,60,80):
        ax.plot([X(0),X(158)],[Y(val)]*2,color=line,lw=.7)
        label(ax,1172,Y(val),str(val),ROMAN,11.4,slate)
    for v in (0,policy["0"],80,120,policy["first"]):
        label(ax,X(v),1008,str(v),BOLD if v in (policy["0"],158) else ROMAN,11.5,INK)
    for k,name in [(policy["0"],"仅按分差"),(158,"旧表优先")]:
        ax.plot([X(k)]*2,[Y(86),Y(0)],color=slate,lw=.7,ls=(0,(3,3)))
        label(ax,X(k),448,name,BODY,10.8,slate)
    for key,col,name in [("listed",INK,"总数"),("outside_hits",GREEN,"表外")]:
        ax.plot([X(int(p["old"])) for p in points],[Y(int(p[key])) for p in points],color=col,lw=1.65)
        for k in (policy["0"],158):
            v = int(points[k][key])
            ax.scatter(X(k),Y(v),s=26,color=col,zorder=5)
            delta = 55 if key=="outside_hits" or k==158 else -53
            label(ax,X(k)+27,Y(v)+delta,str(v),BOLD,13.2,col)
        left(X(158)+55,Y(int(points[-1][key])),name,11.2,col)
    ax.plot([40,2260],[1100,1100],color=INK,lw=.8)
    left(43,1158,"左图只比较旧表外的名单。右图中，旧表优先让总命中从 50 增至 79，旧表外命中从 31 减至 13。入表不能确认真实状态。",10.8)
    fig.savefig(BASE/"results/budget.png",facecolor="white")
    plt.close(fig)


if __name__ == "__main__":
    main()
