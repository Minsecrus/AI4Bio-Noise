"""Visual comparison of two default Table 1 groups. Requires matplotlib."""
import matplotlib
matplotlib.use("Agg")
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D

from analyze import RESULTS, read

plt.rcParams["font.sans-serif"] = ["Microsoft YaHei", "PingFang SC", "Noto Sans CJK SC", "DejaVu Sans"]
data = {(r["readout"], r["curation"]): r for r in read("published.csv") if r["scope"] == "default"}
ink, grey, blue, teal, amber = "#132b40", "#4c6579", "#416796", "#00796e", "#b64a28"
fig = plt.figure(figsize=(12, 6.2), facecolor="#f7f9fb")
def label(x, y, text, size=11, color=ink, weight="normal", align="left"):
    fig.text(x, y, text, fontsize=size, color=color, weight=weight, va="center", ha=align)
def line(x, y, end, color="#d7e0e7", width=1):
    fig.add_artist(Line2D((x, end), (y, y), transform=fig.transFigure, color=color,
                          solid_capstyle="round", linewidth=width))

label(.045, .925, "H005   /   测量一致性", 11, teal, "bold")
label(.955, .925, "LANDRUM  &  RINIKER     2024     /     TABLE  1", 9, grey, align="right")
label(.045, .818, "严格清洗后，两个读数的超阈值比例一降一升", 21, weight="bold")
label(.045, .738, "同一行比较两种清洗口径。分母是可比较的测量点，保留比例按各自的宽松口径计算。", 11, grey)
for x, title in [(.045,"读数"),(.183,"测量点数  /  保留比例"),(.52,"差值超过 0.3 对数单位的比例"),(.951,"变化")]:
    label(x,.622,title,11,grey,"bold","right" if x>.9 else "left")
line(.045,.58,.95)
for name, display, y in [("IC50",r"$\mathrm{IC}_{50}$", .474), ("Ki",r"$K_i$",.268)]:
    a,b=data[name,"min"],data[name,"max"]
    n0,n1=int(a["points"]),int(b["points"])
    x0,x1=float(a["gt03"]),float(b["gt03"])
    color = teal if x1 < x0 else amber
    label(.045,y,display,22,weight="bold")
    label(.183,y+.028,f"{n0:,}  →  {n1:,}",15,weight="bold")
    label(.183,y-.036,f"保留 {n1/n0:.2%}",11,grey)
    for p,h,c,txt in [(x0,y+.036,blue,"宽松"), (x1,y-.036,color,"严格")]:
        label(.52,h,txt,10,c)
        line(.583,h,.806,"#e2e9ee",6)
        line(.583,h,.583+.223*p,c,6)
        label(.823,h,f"{p:.0%}",11,c,"bold")
    label(.951,y+.021,f"{(x1-x0)*100:+.0f}",20,color,"bold","right")
    label(.951,y-.038,"个百分点",10,grey,align="right")
    line(.045,y-.104,.95)
label(.045,.096,r"两组均采用论文默认范围。$K_i$ 取额外剔除异常组之前的结果。各组比例取自原表，已四舍五入。",10,grey)
label(.045,.049,"图中为各自总体的比较，无法据此判断同一对象内的误差是否下降。",10,grey)
RESULTS.mkdir(exist_ok=True)
fig.savefig(RESULTS / "coverage.png",dpi=160)
plt.close(fig)
