"""Generate the 5 core report figures from JSON/CSV snapshots.

Figures:
  1. fig1_prisma_qc.png     - 3-tier PRISMA funnel + QC meta-metrics panel
  2. fig2_q1_attribution.png - 4 Q1 subfields x 3 attribution layers
  3. fig3_6x6_matrix.png    - 6 pollution types x 6 AI methods boundary matrix + Tier 1 counts
  4. fig4_policy_gaps.png   - 3 hard algorithmic boundaries -> levers -> policy gap map
  5. fig5_empirical_retraction_anatomy.png - retraction and citation snapshots

Requires `matplotlib` for rendering (`pip install -r requirements.txt`).
`--check-data` works with Python standard library only.
"""

from __future__ import annotations

import argparse
import runpy
from pathlib import Path
from statistics import median
from typing import Any

from common import CONFIG_DIR, DATA_DIR, PROJECT_ROOT, load_json


def _configure_matplotlib() -> Any:
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import FancyBboxPatch
    except ImportError as exc:
        raise SystemExit(
            "matplotlib is required to render figures. Run: pip install -r requirements.txt"
        ) from exc

    plt.rcParams["font.sans-serif"] = [
        "Microsoft YaHei", "SimHei", "PingFang SC", "Noto Sans CJK SC", "DejaVu Sans"
    ]
    plt.rcParams["axes.unicode_minus"] = False
    return plt, FancyBboxPatch


def plot_fig1_prisma_qc(summary: dict[str, Any], out_path: Path) -> None:
    plt, _ = _configure_matplotlib()
    funnel = summary.get("prisma_funnel", {})
    dual = summary.get("dual_extraction_audit", {})
    t2 = summary.get("tier2", {})
    t1 = summary.get("tier1", {})

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(11, 4.6), gridspec_kw={"width_ratios": [1.3, 1]})

    stages = [
        "检索与种子记录",
        "候选池（含补录）",
        "Tier 2 宽覆盖全景",
        "Tier 1 核心资料",
        "已标记锚点核验",
    ]
    values = [
        funnel.get("raw_records_retrieved", 0),
        funnel.get("unique_candidates", 0),
        funnel.get("tier2_broad_coverage", 0),
        t1.get("total_rows", funnel.get("tier1_human_anchored", 0)),
        t1.get("qc_status_counts", {}).get("anchor_verified", 0),
    ]
    colors = ["#94A3B8", "#64748B", "#2563EB", "#0F766E", "#115E59"]
    y_pos = list(range(len(stages)))[::-1]
    bars = ax1.barh(y_pos, values, color=colors, height=0.55)
    ax1.set_yticks(y_pos)
    ax1.set_yticklabels(stages, fontsize=10)
    ax1.set_xlabel("文献数量（篇）")
    ax1.set_title("三层漏斗文献筛选流转")
    ax1.spines["top"].set_visible(False)
    ax1.spines["right"].set_visible(False)
    max_v = max(values) if any(values) else 10
    ax1.set_xlim(0, max_v * 1.2)
    for bar, v in zip(bars, values):
        ax1.text(v + max_v * 0.02, bar.get_y() + bar.get_height() / 2, str(v), va="center")

    metrics = [
        "双路抽检\n字段分歧率",
        "Tier 2\nAPI未匹配率",
        "Tier 1\n原表全文待补",
    ]
    rates = [
        dual.get("field_level_disagreement_rate") if dual.get("shared_papers") else None,
        t2.get("api_unmatched_rate") if t2.get("valid_doi_rows") else None,
        t1.get("paywall_abstract_only_rate") if t1.get("total_rows") else None,
    ]
    heights = [(r or 0) * 100 for r in rates]
    bars2 = ax2.bar(metrics, heights, color=["#D97706", "#DC2626", "#7C3AED"], width=0.5)
    ax2.set_ylabel("占比（%）")
    ax2.set_ylim(0, max(max(heights) * 1.3, 8))
    ax2.set_title("原表质控指标")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    for bar, r in zip(bars2, rates):
        ax2.text(
            bar.get_x() + bar.get_width() / 2, bar.get_height() + 0.25,
            "无共同样本" if r is None and bar is bars2[0] else
            ("不可计算" if r is None else f"{r:.1%}"), ha="center", fontsize=9
        )

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_fig2_q1_attribution(summary: dict[str, Any], out_path: Path) -> None:
    plt, _ = _configure_matplotlib()
    q1_data = summary.get("tier1", {}).get("q1_layer_by_subfield", {})

    subfields = [
        ("Q1-Protein", "静态蛋白结构\n与对接"),
        ("Q1-SingleCell", "单细胞扰动\n与虚拟细胞"),
        ("Q1-CancerPreclinical", "肿瘤分子与\n临床前研究"),
        ("Q1-ClinicalDrug", "AI制药临床\nII/III期转化"),
    ]
    layers = [
        ("L1_natural_complexity", "自然本体复杂度", "#0F766E"),
        ("L2_observation_proxy", "观测与代理约束", "#2563EB"),
        ("L3_incentive_pollution", "激励扭曲与人为污染", "#DC2626"),
        ("mixed", "多层耦合", "#D97706"),
    ]

    fig, ax = plt.subplots(figsize=(9.5, 4.8))
    x = list(range(len(subfields)))
    bottoms = [0] * len(subfields)

    for layer_key, label, color in layers:
        vals = [q1_data.get(sf_key, {}).get(layer_key, 0) for sf_key, _ in subfields]
        ax.bar(x, vals, bottom=bottoms, label=label, color=color, width=0.52)
        bottoms = [b + v for b, v in zip(bottoms, vals)]

    ax.set_xticks(x)
    ax.set_xticklabels([label for _, label in subfields], fontsize=10)
    ax.set_ylabel("Tier 1 锚点精核证据条目数")
    ax.set_title("Q1 四大递进子领域三层阻塞归因证据分布（物理约束由强到弱 →）")
    ax.legend(frameon=False, ncol=2, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    if max(bottoms) == 0:
        ax.set_ylim(0, 5)
        ax.text(1.5, 2.5, "待封库填充 Tier 1 精核数据后自动更新", ha="center", color="#64748B")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_fig3_6x6_matrix(
    tax: dict[str, Any], summary: dict[str, Any], out_path: Path
) -> None:
    plt, _ = _configure_matplotlib()
    from matplotlib.colors import ListedColormap

    p_ids = list(tax["pollution_types"].keys())
    m_ids = list(tax["ai_methods"].keys())
    zones = tax["matrix_zones"]
    matrix_def = tax["default_6x6_matrix"]
    cell_counts = summary.get("tier1", {}).get("matrix_cell_counts", {})

    grid = [
        [zones[matrix_def[p][m]] if cell_counts.get(f"{p}x{m}") else -1 for m in m_ids]
        for p in p_ids
    ]
    labels_cn = {2: "有效区", 1: "窄假设区", 0: "存量无解"}
    cmap = ListedColormap(["#FCA5A5", "#FDE68A", "#86EFAC"])
    cmap.set_under("#E2E8F0")

    fig, ax = plt.subplots(figsize=(10.5, 6.2))
    ax.imshow(grid, cmap=cmap, vmin=0, vmax=2, aspect="auto")

    ax.set_xticks(range(len(m_ids)))
    ax.set_xticklabels(
        [f"{m}\n{tax['ai_methods'][m]}" for m in m_ids], fontsize=9
    )
    ax.set_yticks(range(len(p_ids)))
    ax.set_yticklabels(
        [f"{p} {tax['pollution_types'][p]}" for p in p_ids], fontsize=9
    )

    for i, p in enumerate(p_ids):
        for j, m in enumerate(m_ids):
            score = grid[i][j]
            n = cell_counts.get(f"{p}x{m}", 0)
            txt = f"{labels_cn[score]}\n(n={n})" if n else "无标签交集\n(n=0)"
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.5, color="#1E293B")

    ax.set_xticks([x - 0.5 for x in range(1, len(m_ids))], minor=True)
    ax.set_yticks([y - 0.5 for y in range(1, len(p_ids))], minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_title("去噪边界的预设分类与核心文献标签覆盖\n颜色表示预设判断，n 为同时含两类标签的文献数，灰色格缺少交集")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def retraction_data() -> dict[str, Any]:
    """Reuse the published offline analyses. Keep each panel's denominator separate."""
    prop = PROJECT_ROOT / "propositions"
    h4 = runpy.run_path(str(prop / "H004-publisher-mix/analyze.py"))
    strata = h4["load"]()
    reasons = [h4["compare"](strata, "raw", omit) for omit in (None, "Hindawi")]

    h2 = runpy.run_path(str(prop / "H002-citation-retention/analyze.py"))
    _, controls, _, pairs, *_, citers = h2["compute"]()
    keep = [(a, c) for a, c in pairs if (a["journal"], a["retracted"]) != (h2["JAIHC"], "2022")]
    gaps = []
    for sample in (pairs, keep):
        delta = [h2["retention"](a) - h2["retention"](c) for a, c in sample]
        gaps.append((len(delta), *h2["interval"](delta)))
    pubmed = []
    for side in (0, 1):
        group = [p[side] for p in pairs if p[side]["doi"] in controls]
        shares = h2["citer_shares"](group, controls, citers, "pubmed", "citers")
        cases, own, diff = zip(*shares)
        pubmed.append((len(shares), median(cases), median(own), *h2["interval"](diff)))

    context = load_json(DATA_DIR / "processed" / "citation_context_qualitative.json")
    counts = context["human_verified_audit"]
    if counts["audited_n"] != len(context["records"]):
        raise ValueError("引文语境样本数与分类汇总不符")
    return dict(reasons=reasons, gaps=gaps, pubmed=pubmed, counts=counts, last=h2["LAST"])


def plot_fig4_policy_gaps(data: dict[str, Any], out_path: Path) -> None:
    plt, FancyBboxPatch = _configure_matplotlib()
    n, case, control, *_ = data["pubmed"][0]

    rows = [
        (
            "未发表的阴性结果\n单凭已发表的阳性率\n无法推算有多少阴性研究未公开",
            "在结果揭晓前评审研究设计\n资助方要求报告预先登记的结局\n保留阴性和未完成的研究记录",
            "Scheel 等（2021）心理学样本\n首个假设获支持的比例\n常规报告 146/152    注册报告 31/71",
        ),
        (
            "清洗后的一致性\n总体差异缩小也可能来自样本变化\n缺少逐对象计数就难以区分",
            "给同一对象保留稳定编号\n记录每次清洗排除的对象和原因\n同时报告保留量与一致性",
            "H005 默认 IC50 比较\n严格清洗后保留 340 / 38,022 个测量点\n无法据此计算保留下来的对象比例",
        ),
        (
            "跨学科引用与撤稿提示\n施引文献是否被 PubMed 收录\n无法说明作者是否看到撤稿提示",
            "建议期刊跨学科核查 DOI 状态\n在引文所在位置标明撤稿\n抽查正文如何使用已撤稿的结论",
            f"H002 生物医学 AI 组（{n} 篇）\n施引文献 PubMed 收录比例的中位数\n撤稿组 {case:.1%}    同刊未撤稿对照 {control:.1%}",
        ),
    ]

    fig, ax = plt.subplots(figsize=(12.4, 5.8))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4.35)
    ax.axis("off")

    headers = ["现有数据的局限", "改进建议", "证据与样本范围"]
    xs = [0.15, 3.52, 6.90]
    colors = ["#FEE2E2", "#DBEAFE", "#FEF3C7"]
    edges = ["#DC2626", "#2563EB", "#D97706"]

    for x, h in zip(xs, headers):
        ax.text(x + 1.48, 4.02, h, ha="center", va="center", fontsize=11, fontweight="bold")

    for r_idx, cols in enumerate(rows):
        y = 2.72 - r_idx * 1.22
        for c_idx, text in enumerate(cols):
            box = FancyBboxPatch(
                (xs[c_idx], y), 2.96, 0.98,
                boxstyle="round,pad=0.06,rounding_size=0.08",
                facecolor=colors[c_idx], edgecolor=edges[c_idx], linewidth=1.3,
            )
            ax.add_patch(box)
            ax.text(
                xs[c_idx] + 1.48, y + 0.49, text,
                ha="center", va="center", fontsize=9.2, linespacing=1.5, color="#0F172A",
            )
        ax.annotate("", xy=(3.48, y + 0.49), xytext=(3.14, y + 0.49), arrowprops={"arrowstyle": "->", "lw": 1.5})
        ax.annotate("", xy=(6.86, y + 0.49), xytext=(6.51, y + 0.49), arrowprops={"arrowstyle": "->", "lw": 1.5})

    ax.set_title("Q4　数据能回答什么，哪些问题还需补充证据？", fontsize=11.8, pad=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_fig5_empirical_anatomy(data: dict[str, Any], out_path: Path) -> None:
    plt, _ = _configure_matplotlib()
    fig, panels = plt.subplots(2, 2, figsize=(13.4, 8.6))
    fig.subplots_adjust(left=0.12, bottom=0.14, right=0.962, top=0.83, wspace=0.47, hspace=0.95)
    dark, muted, blue, green = "#142D42", "#48647A", "#215C9C", "#007968"

    def panel(ax, label, title, note):
        ax.text(0, 1.17, label + "   " + title, transform=ax.transAxes,
                fontsize=12, weight="bold", color=dark)
        ax.text(0, 1.045, note, transform=ax.transAxes, fontsize=9, color=muted)
        ax.spines[:].set_visible(False)
        ax.set_axisbelow(True)
        ax.grid(axis="x", color="#E2E8F0")
        ax.tick_params(length=0, labelsize=9, pad=6, colors=dark)

    def grouped(ax, rows, groups, legend, xmax):
        for offset, col, color, name in ((0.17, 0, blue, legend[0]), (-0.17, 1, green, legend[1])):
            values = [100 * r[col] for r in rows]
            bars = ax.barh([1 + offset, offset], values, 0.27, color=color, label=name)
            ax.bar_label(bars, fmt="%.1f%%", padding=5, fontsize=9.5, color=dark)
        ax.set_yticks([1, 0], groups)
        ax.set_xlim(0, xmax * 1.18)
        ax.set_xticks([xmax * i / 5 for i in range(6)], [f"{xmax*i/5:.0f}%" for i in range(6)])
        ax.legend(frameon=False, ncol=2, loc="upper left", bbox_to_anchor=(0, -0.13),
                  borderaxespad=0, fontsize=9)

    ax = panels[0, 0]
    panel(ax, "A", "论文工厂标签的比例随出版商范围改变", "H004   全期撤稿记录按标题分组，两组有交集")
    grouped(ax, data["reasons"], ["全部出版商", "排除 Hindawi\n按出版商字段"], ["生物医学 AI", "肿瘤"], 50)
    for y, (_, _, sizes) in zip([1, 0], data["reasons"]):
        ax.text(0, y - 0.46, sizes.replace(" vs ", "    对    "),
                fontsize=8, color=muted, va="center")
    ax.set_ylim(-0.57, 1.4)

    ax = panels[0, 1]
    panel(ax, "B", "配对后的引用留存比差距", f"H002   AI 减肿瘤，按配对取中位数及 95% 重抽样区间，算至 {data['last']} 年")
    n, k = (r[0] for r in data["gaps"])
    ax.axvline(0, lw=1.2, color=muted, ls="--")
    for y, (_, mid, low, high) in zip([1, 0], data["gaps"]):
        ax.errorbar(mid, y, xerr=[[mid - low], [high - mid]], fmt="o", ms=8, color=blue,
                    elinewidth=2.3, capsize=5)
        ax.text(mid, y + 0.22, f"{mid:+.2f} （{low:+.2f} 至 {high:+.2f}）",
                color=dark, ha="center", fontsize=10)
    ax.set_yticks([1, 0], [f"全部 {n} 对", f"剔除集中撤稿组\n余 {k} 对"])
    ax.set_ylim(-0.5, 1.6)
    ax.set_xlim(-0.16, 0.43)
    ax.text(0, -0.25, f"事后剔除同刊 2022 年的 {n-k} 对，保持其余配对不变。", transform=ax.transAxes,
            fontsize=9, color=muted)

    ax = panels[1, 0]
    panel(ax, "C", "AI 组的施引文献较少被 PubMed 收录",
          "H002   每篇被引论文先算施引文献的收录比例，再取中位数")
    ai, cancer = data["pubmed"]
    grouped(ax, [r[1:3] for r in (ai, cancer)], [f"生物医学 AI\n{ai[0]} 篇", f"肿瘤\n{cancer[0]} 篇"],
            ["撤稿论文", "同刊未撤稿对照"], 100)
    ax.text(0, -0.38, f"AI 组逐篇与自身对照相比，中位差 {100*ai[3]:+.1f} 个百分点"
            f"（{100*ai[4]:+.1f} 至 {100*ai[5]:+.1f}）。", transform=ax.transAxes, fontsize=9, color=muted)

    ax = panels[1, 1]
    ctx = data["counts"]
    total = ctx["audited_n"]
    panel(ax, "D", "可得全文中，正文很少提示撤稿", f"引文语境审计   从 {total} 篇施引论文的已存分类计数，三行有重叠")
    for y, key, denom in [(2, "unwarned_total", total), (1, "unwarned_substantive_or_table", total),
                          (0, "ref_prints_retracted_still_unwarned", ctx["ref_prints_retracted_label_count"])]:
        count = ctx[key + "_count"]
        ax.barh(y, 100, height=0.45, color="#E7EEF4")
        ax.barh(y, count / denom * 100, height=0.45, color=blue if y else green)
        ax.text(103, y, f"{count}/{denom}", va="center", color=dark, fontsize=10)
    ax.set_yticks([2, 1, 0], ["正文未提示撤稿", "引用方法、指标\n或用于比较表", "文末已标撤稿\n正文仍未提示"])
    ax.set_xlim(0, 118)
    ax.set_xticks(range(0, 101, 20), [f"{i}%" for i in range(0, 101, 20)])
    ax.text(0, -0.25, "最后一行仅在文末参考文献已标撤稿的论文中计数。", transform=ax.transAxes,
            fontsize=9, color=muted)
    fig.text(0.05, 0.945, "撤稿原因与后续引用", color=dark, fontsize=18, weight="bold")
    fig.text(0.05, 0.905, "各图使用不同样本。留存比为撤稿后与撤稿前的年均引用量之比，排除发表年和撤稿年。",
             color=muted, fontsize=10)
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate report figures from frozen QC & empirical data.")
    parser.add_argument("--taxonomy", type=Path, default=CONFIG_DIR / "taxonomy.json")
    parser.add_argument("--summary", type=Path, default=DATA_DIR / "processed" / "qc_summary.json")
    parser.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "figures")
    parser.add_argument(
        "--check-data", action="store_true",
        help="Validate figure inputs without requiring matplotlib",
    )
    args = parser.parse_args()

    tax = load_json(args.taxonomy)
    summary = load_json(args.summary) if args.summary.exists() else {}
    empirical = retraction_data()

    if args.check_data:
        print("[CHECK] H002, H004 and citation contexts:", empirical["gaps"], empirical["counts"]["audited_n"])
        print(
            f"[CHECK] taxonomy v{tax['version']} loaded "
            f"({len(tax['pollution_types'])}x{len(tax['ai_methods'])} matrix)"
        )
        print(
            f"[CHECK] summary exists={args.summary.exists()} | "
            f"tier1_rows={summary.get('tier1', {}).get('total_rows', 0)} | "
            f"tier2_rows={summary.get('tier2', {}).get('total_rows', 0)}"
        )
        return 0

    args.out_dir.mkdir(parents=True, exist_ok=True)
    plot_fig1_prisma_qc(summary, args.out_dir / "fig1_prisma_qc.png")
    plot_fig2_q1_attribution(summary, args.out_dir / "fig2_q1_attribution.png")
    plot_fig3_6x6_matrix(tax, summary, args.out_dir / "fig3_6x6_matrix.png")
    plot_fig4_policy_gaps(empirical, args.out_dir / "fig4_policy_gaps.png")
    plot_fig5_empirical_anatomy(empirical, args.out_dir / "fig5_empirical_retraction_anatomy.png")
    print(f"[DONE] Saved 5 figures to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
