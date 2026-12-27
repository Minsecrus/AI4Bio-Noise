"""Self-contained, printable HTML reports. No third-party scripts or requests."""
from html import escape

DECISIONS = {"pass": "可放行", "hold": "暂停", "uncertain": "证据不足"}
METHOD = {"srs": "简单随机", "proportional": "比例分层", "balanced": "均衡分层", "adaptive": "两阶段"}
REASON = {
    "pass": "区间上端未超过上限。按净增标准可以通过，仍需单独处理已发现的错误。",
    "hold": "区间下端超过上限。先暂停整批写入，核查新增错误及其来源。",
    "uncertain": "区间内既有达标值，也有超限值。保留原状态，不能据此放行。",
}
STYLE = """
*{box-sizing:border-box}
:root{--ink:#182737;--teal:#086863;--red:#a03f23;--sand:#795516;--line:#c5cbc6}
body{color:var(--ink);background:#fcfbf6;margin:0;font:400 19px/1.55 'STIX Two Text','LXGW WenKai',
'霞鹜文楷','Kaiti SC','Microsoft YaHei',serif;font-variant-numeric:tabular-nums}
main{width:min(94%,1040px);margin:0 auto;padding:34px 16px}
b,strong,h1,h2,h3,th,summary{font-weight:500}
header,footer,.row{display:flex;align-items:center;justify-content:space-between;gap:16px;flex-wrap:wrap}
header{padding-bottom:9px;border-bottom:2px solid;color:var(--teal);letter-spacing:.055em}
footer{margin-top:32px;border-top:1.5px solid;padding:14px 0}
h1{font-size:clamp(29px,4.5vw,44px);line-height:1.26;margin:23px 0 11px;letter-spacing:.01em}
h2{font-size:26px;margin:23px 0 8px}
h3{font-size:23px;margin:0}
p{margin:9px 0}
a{color:var(--teal);text-decoration-thickness:1px;text-underline-offset:5px}
a:hover,a:focus{color:var(--red)}
.pass{--color:var(--teal);--light:#e3f0eb}
.hold{--color:var(--red);--light:#f7e6dc}
.uncertain{--color:var(--sand);--light:#f5eed5}
.badge{display:inline-block;text-align:center;padding:4px 12px;background:var(--light);color:var(--color);
border:1px solid;border-radius:4px;font-size:21px;white-space:nowrap}
.num{font-size:1.33em;color:var(--color);white-space:nowrap}
section{margin-top:22px;border-top:1px solid var(--line);padding-top:14px}
section h2{margin-top:0}
.grid,.axis{display:grid;grid-template-columns:1.32fr 3fr 1.5fr .94fr;align-items:center;gap:20px}
.grid{padding:21px 0;border-bottom:1px solid var(--line)}
.axis{padding:6px 0;border-bottom:1px solid}
.grid>:last-child,.axis>:last-child{text-align:center}
.scale{display:flex;justify-content:space-between}
.plot{height:32px;position:relative;color:var(--color);margin:6px 0}
.plot:before{content:'';position:absolute;left:0;right:0;top:50%;border-top:1px solid #98a49c}
.limit{position:absolute;top:-4px;bottom:-4px;border-left:1.5px dashed var(--ink)}
.interval{position:absolute;top:8px;bottom:8px;border-left:2px solid;border-right:2px solid}
.interval:after{content:'';position:absolute;left:-1px;right:-1px;top:6px;border-top:4px solid}
.dot{position:absolute;top:50%;width:15px;height:15px;transform:translate(-50%,-50%);
background:currentColor;outline:2px solid #fcfbf6;border-radius:100%}
aside{padding:10px 17px;border-left:3px solid var(--color,var(--teal));background:var(--light,#eaf2ed);margin:18px 0}
.scroller{overflow:auto}
table{width:100%;border-collapse:collapse;text-align:right;white-space:nowrap}
td,th{padding:9px 10px;border-bottom:1px solid var(--line)}
th{border-color:var(--ink)}
td:first-child,th:first-child{text-align:left;padding-left:0;white-space:normal;overflow-wrap:anywhere}
summary{cursor:pointer;color:var(--teal)}
details{padding:13px 0;border-bottom:1px solid var(--line)}
@media(max-width:800px){
main{padding:20px 6px}body{font-size:17px}header,footer{gap:5px}
.grid,.axis{grid-template-columns:1fr auto;gap:9px}
.axis>:not(.scale){display:none}.scale,.grid .plot{grid-column:1/-1}
.grid .plot{grid-row:2}.grid>:last-child{grid-column:2;grid-row:1}
.grid>:nth-child(3){grid-column:1/-1}.grid>:nth-child(3):before{content:'净增区间　'}
.grid{padding:14px 0}.num{font-size:1.14em}td,th{padding:7px}
}
@media print{body{background:white;font-size:14px}main{width:100%;padding:0}
h1{font-size:30px}h2{font-size:19px}footer{display:none}section,.grid,table{break-inside:avoid}
.scroller{overflow:visible}.dot{border:6px solid}}
"""


def _page(title, body):
    return f"""<!doctype html>
<html lang="zh-CN"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<meta http-equiv="Content-Security-Policy" content="default-src 'none'; style-src 'unsafe-inline'">
<title>{escape(title)}</title><style>{STYLE}</style></head>
<body><main>{body}</main></body></html>
"""


def number(x, signed=False):
    if x is None:
        return "未估计"
    text = f"{x:,.1f}" if isinstance(x, float) and not x.is_integer() else f"{x:,.0f}"
    return ("+" if signed and x > 0 else "") + text.replace("-", "−")


def _span(r):
    return number(r["low"], True)+" 至 "+number(r["high"], True)


def _badge(r):
    label = "十例内减少" if r.get("example", {}).get("reader") else DECISIONS[r["decision"]]
    return f'<span class="badge">{label}</span>'


def _plot(r, bound):
    def pct(v):
        return 50+50*v/bound
    lo, hi = pct(r["low"]), pct(r["high"])
    mark = "" if r["estimate"] is None else f'<i class="dot" style="left:{pct(r["estimate"])}%"></i>'
    return f"""<div class="plot" aria-hidden="true">
<i class="limit" style="left:{pct(r['tolerance'])}%"></i>
<i class="interval" style="left:{lo}%;width:{hi-lo}%"></i>{mark}</div>"""


def _table(r):
    pilot = any("pilot" in g for g in r["groups"])
    extra = "<th>其中试抽</th>" if pilot else ""
    lines = []
    for g in r["groups"]:
        values = [g["size"], g["sampled"]] + ([g["pilot"]] if pilot else [])
        values += [g[a] for a in ("bad", "good", "neutral", "unknown")]
        cells = "".join(f"<td>{number(v)}</td>" for v in values)
        lines.append(f"<tr><td>{escape(g['name'])}</td>{cells}<td>{number(g['estimate'], True)}</td></tr>")
    return f"""<div class="scroller"><table><thead><tr><th>层</th><th>提案</th><th>抽中</th>{extra}
<th>对改错</th><th>错改对</th><th>都错</th><th>未决</th><th>层内估计净增</th>
</tr></thead><tbody>{''.join(lines)}</tbody></table></div>"""


def render(r):
    demo = r.get("example")
    title = demo["title"] if demo else "整批写入会多出多少条错链？"
    back = '<a href="../../index.html">演示总览</a>' if demo else "单批次"
    reader = demo and demo.get("reader")
    unit = "与第二位标注者的不一致" if reader else "错链"
    reason = ("仅比较十例与第二位标注者的一致性，不能据此批准整批翻转。"
              if reader else REASON[r["decision"]])
    bound = max(1, abs(r["low"]), abs(r["high"]), abs(r["tolerance"]), abs(r["estimate"] or 0))
    estimate = number(r["estimate"], True)
    note = ""
    if demo:
        truth = f' 全查净变化为 {number(demo["truth"], True)} 条。' if "short" in demo else ""
        note = f'<aside>演示 · {escape(demo["note"])}{truth}</aside>'
    if reader:
        explain = f'全查十例，{r["bad"]} 个由一致变为不一致，{r["good"]} 个由不一致变为一致。'
    elif r["unknown"]:
        explain = "未决项已按最有利和最不利两种情况计入区间。全批点估计留空。"
    else:
        explain = (f'估计全批新增 {number(r["bad_estimate"])} 条，纠正 {number(r["good_estimate"])} 条。'
                   "图中圆点为净增估计。")
    level = ("全查范围" if r["n"] == r["sampled"] else f'{100*(1-r["alpha"]):.10g}% 保守区间')
    if level.startswith("100%"):
        level = f'双侧风险 {r["alpha"]} 的保守区间'
    foot = ("本例的对错均相对第二位标注者而言。逐条建议仅用于演示。"
            if reader else "新旧 ID 都错时，错链数不变，仍需核实第三个 ID。逐条建议仅供复核，工具不会写库。")
    return _page(title, f"""
<header><span>AI4Bio　/　修改清单审核</span><span>{back}　·　{METHOD[r['method']]}</span></header>
<div class="{r['decision']}">
<div class="row"><h1>{escape(title)}</h1>{_badge(r)}</div>
<p>共 {r['n']:,} 条提案，抽中 {r['sampled']:,} 条，未决 {r['unknown']:,} 条。{reason}</p>
{note}
<section>
<div class="row"><h3>{unit}净增　<span class="num">{estimate}</span></h3>
<div>{level}　<span class="num">{_span(r)}</span></div></div>
{_plot(r, bound)}
<div class="row"><span>← 减少</span><span>虚线为上限 {number(r['tolerance'], True)} 条</span><span>增加 →</span></div>
<p>{explain}</p></section>
<h2>核验记录</h2>{_table(r)}
<p>{foot}</p>
<details><summary>判定口径与限制</summary>
<p>比较整份原提案全部执行和全部不执行。若改动清单，原判断不能直接沿用。
净增允许新增与纠正相抵，不衡量单条后果或预测表现。高风险条目请单独复核。</p>
<p>区间依赖固定计划、随机抽样和可靠的独立核验。参考来源若有系统性错误，区间不包含这种偏差。
反复重抽直到达标会破坏单次保证。清单指纹前 16 位为 {r['changes_sha256'][:16]}。</p></details>
<footer><a href="dispositions.csv" download>下载逐条建议</a><a href="summary.json">查看汇总数据</a></footer></div>""")


def overview(results):
    rows = []
    for name in ("a", "edge", "b"):
        r = results[name]
        rows.append(f"""<div class="grid {r['decision']}">
<a href="{name}/report/index.html">{escape(r['example']['short'])} ↗</a>
{_plot(r, 5000)}<span>{_span(r)}</span><div>{_badge(r)}</div></div>""")
    others = []
    for name in ("prism", "reader"):
        r = results[name]
        others.append(f"""<section class="{r['decision']}"><div class="row">
<h3><a href="{name}/report/index.html">{escape(r['example']['title'])} ↗</a></h3>{_badge(r)}</div>
<p>{escape(r['example']['note'])}</p></section>""")
    return _page("同一份票簿，三种审核结果", f"""
<header><span>AI4Bio　/　修改清单审核</span><span>H020　·　离线演示</span></header>
<h1>同一份票簿，三种审核结果</h1>
<p>三人中至少两人赞成的 7,545 条提案，是否可以整批写入？<br>
固定随机抽中的 500 条，只改变查回的原始身份。</p>
<section>
<div class="axis"><span>查看核验详情</span><div class="scale"><span>−5,000</span><span>0</span><span>+5,000</span></div>
<span>净增错链 · 95% 区间</span><span>按净增判断</span></div>
{''.join(rows)}
<p>圆点是抽样估计，横线是保守区间。虚线标出允许的净增上限 0 条。</p>
</section>
<aside>把全部身份揭开后，甲减少 3,611 条，临界情形只减少 1 条，乙增加 1,455 条。
这三种身份分配来自 H019 的整数反例，用来检验工具能否分清方向。</aside>
<h2>再看两份不同来源的清单</h2>{''.join(others)}
<footer>演示只评估清单内的净变化。单条误改、预测损失与核验来源的可靠性需分别检查。</footer>""")
