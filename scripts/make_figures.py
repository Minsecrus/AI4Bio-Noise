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
from pathlib import Path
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


def plot_fig4_policy_gaps(out_path: Path) -> None:
    plt, FancyBboxPatch = _configure_matplotlib()

    rows = [
        (
            "信息论边界\n未观测阴性空间不可识别\n(Bekker 2020; ProDTI F1=0)",
            "注册报告（96%→44%阳性率）\n资助合同强制公开阴性结果\n(如Anthropic 6个月公开条款)",
            "NIH 2024仅管AAM文本且删衍生授权\n缺阴性公共底座；跨企联邦仅联盟内享",
        ),
        (
            "统计不可区分边界\n同分布造假与隐变量缺口\n(Landrum 弃99%仍留噪声)",
            "仪器直传原始文件（非手工Excel）\nFAIR / OMERO 最小元数据\n按GxP全程可追溯文档化",
            "FDA-EMA 2026原则仍起自GxP且非强制\n常规湿实验无原库；Tahoe 125TB FASTQ锁IP",
        ),
        (
            "激励博弈与跨界验证缺口\n去图像化变异与PubMed外溢\n(NSFC 84.4%被撤基金在生医)",
            "跨CS/生医出版商DOI强检联防\n破除唯数量指标与事后联合惩戒\n外接湿实验闭环真值校验",
            "FDA 2025草案明文排除上游药物发现\n国内22部门/科技部108号偏事后撤稿触发\n88%生物AI撤稿施引逃出PubMed警示网",
        ),
    ]

    fig, ax = plt.subplots(figsize=(12.4, 5.8))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4.35)
    ax.axis("off")

    headers = ["算法硬边界（存量数据无解）", "对应制度与基建改革杠杆", "一手政策与实证暴露的覆盖缺口"]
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
                ha="center", va="center", fontsize=8.1, color="#0F172A",
            )
        ax.annotate("", xy=(3.48, y + 0.49), xytext=(3.14, y + 0.49), arrowprops={"arrowstyle": "->", "lw": 1.5})
        ax.annotate("", xy=(6.86, y + 0.49), xytext=(6.51, y + 0.49), arrowprops={"arrowstyle": "->", "lw": 1.5})

    ax.set_title("Q4 三条算法硬边界 → 制度改革杠杆 → 中欧美一手政策与实证覆盖缺口映射", fontsize=11.8, pad=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_fig5_empirical_anatomy(
    v2_path: Path, v3_path: Path, mech_path: Path, out_path: Path
) -> None:
    if not (v2_path.exists() and v3_path.exists() and mech_path.exists()):
        print("[SKIP] Missing empirical audit JSONs for fig5; skipping.")
        return

    plt, _ = _configure_matplotlib()
    v2 = load_json(v2_path)
    v3 = load_json(v3_path)
    mech = load_json(mech_path)

    fig, axes = plt.subplots(1, 3, figsize=(16.5, 5.4))

    # --- Panel A: Pollution Mutation (Reason Signature Inversion) ---
    ax = axes[0]
    ca_r = v2["subfields"]["cancer_preclinical"]["clean_reasons_pct"]
    ai_r = v3["ai_domain_purity_all_years"]["ai_core_bio_no_iot"]["reasons_pct"]
    bls_r = v3["ai_domain_purity_all_years"]["ai_bls_molecular_only"]["reasons_pct"]

    cats = [
        ("image_issue", "图像异常"),
        ("referencing_issue", "引用异常"),
        ("paper_mill", "论文工厂"),
        ("computer_generated", "机生文本"),
        ("fake_peer_review", "虚假审稿"),
    ]
    x = list(range(len(cats)))
    w = 0.26
    vals_ca = [ca_r.get(k, 0.0) for k, _ in cats]
    vals_ai = [ai_r.get(k, 0.0) for k, _ in cats]
    vals_bls = [bls_r.get(k, 0.0) for k, _ in cats]

    b1 = ax.bar([i - w for i in x], vals_ca, width=w, label="肿瘤标题组 (n=7,502)", color="#64748B")
    b2 = ax.bar(x, vals_ai, width=w, label="核心生物AI (n=872)", color="#DC2626")
    b3 = ax.bar([i + w for i in x], vals_bls, width=w, label="BLS-AI 子组 (n=163)", color="#D97706")

    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 1.0, f"{h:.1f}%", ha="center", va="bottom", fontsize=7.2)

    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in cats], fontsize=9)
    ax.set_ylabel("占同组撤稿记录的比例（%）")
    ax.set_ylim(0, 68)
    ax.set_title("A. 撤稿原因标签占比（分组有重叠）", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # Panel B uses the original snapshot. The last year was incomplete.
    ax = axes[1]
    nh = v3["hindawi_vs_non_hindawi_lag2plus"]
    bls_d = v3["ai_bls_vs_hsc_lag2plus"]["ai_bls_life_science"]
    groups_b = [
        (f"{label}\n{d['n_matched']} / {d['ge5_n']}", d["pooled_decay_ratio"], d["median_ratio_ge5"])
        for label, d in [
            ("肿瘤组\n非 Hindawi", nh["cancer_preclinical"]["non_hindawi"]),
            ("临床药学组\n非 Hindawi", nh["drug_pharma_clinical"]["non_hindawi"]),
            ("生物 AI 组\n非 Hindawi", nh["ai_core_bio"]["non_hindawi"]),
            ("BLS-AI\n全部出版商", bls_d),
        ]
    ]
    xb = list(range(len(groups_b)))
    wb = 0.34
    pooled_vals = [g[1] for g in groups_b]
    med_vals = [g[2] for g in groups_b]

    bp1 = ax.bar([i - wb / 2 for i in xb], pooled_vals, width=wb, label="总体年均引用留存比 (post/pre)", color="#2563EB")
    bp2 = ax.bar([i + wb / 2 for i in xb], med_vals, width=wb, label="单篇中位留存比 (pre≥5)", color="#0F766E")
    for bars in (bp1, bp2):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 0.015, f"{h:.2f}", ha="center", va="bottom", fontsize=8)

    ax.set_xticks(xb)
    ax.set_xticklabels([g[0] for g in groups_b], fontsize=8.5)
    ax.set_ylabel("撤稿后与撤稿前年均引用量之比")
    ax.set_ylim(0, max(0.78, 1.3 * max(pooled_vals + med_vals)))
    ax.set_title("B. 引用留存比（未配对，最后一年未满）", fontsize=10.5, fontweight="bold")
    ax.set_xlabel("样本数依次为全部匹配篇数 / 撤稿前至少 5 引的篇数", fontsize=8)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    # --- Panel C: Post-Retraction Citing Mechanism (1,981 Citers) ---
    ax = axes[2]
    g_ai_nh = mech["groups"]["ai_core_bio_non_hindawi"]
    g_ai_h = mech["groups"]["ai_core_bio_hindawi"]
    g_ca = mech["groups"]["cancer_wetlab_non_hindawi_control"]

    def _conf_book_pct(g: dict[str, Any]) -> float:
        tot = g["total_post_retraction_citers_analyzed"] or 1
        st = dict(g["source_types"])
        return round((st.get("conference", 0) + st.get("book series", 0)) / tot * 100, 1)

    metrics_c = ["CS/工程/数学\n限已知领域", "PubMed 收录\n施引占比", "会议与丛书\n施引占比", "施引论文\n已撤稿占比"]
    v_ca_c = [
        g_ca["field_bucket_pct_of_known"]["CS_Eng_Math"],
        g_ca["citer_pubmed_indexed_pct"],
        _conf_book_pct(g_ca),
        g_ca["citer_themselves_retracted_pct"],
    ]
    v_ainh_c = [
        g_ai_nh["field_bucket_pct_of_known"]["CS_Eng_Math"],
        g_ai_nh["citer_pubmed_indexed_pct"],
        _conf_book_pct(g_ai_nh),
        g_ai_nh["citer_themselves_retracted_pct"],
    ]
    v_aih_c = [
        g_ai_h["field_bucket_pct_of_known"]["CS_Eng_Math"],
        g_ai_h["citer_pubmed_indexed_pct"],
        _conf_book_pct(g_ai_h),
        g_ai_h["citer_themselves_retracted_pct"],
    ]

    xc = list(range(len(metrics_c)))
    wc = 0.26
    bc1 = ax.bar([i - wc for i in xc], v_ca_c, width=wc, label="肿瘤组 非Hindawi (620施引)", color="#64748B")
    bc2 = ax.bar(xc, v_ainh_c, width=wc, label="生物AI 非Hindawi (691施引)", color="#DC2626")
    bc3 = ax.bar([i + wc for i in xc], v_aih_c, width=wc, label="生物AI Hindawi (670施引)", color="#F59E0B")
    for bars in (bc1, bc2, bc3):
        for bar in bars:
            h = bar.get_height()
            ax.text(bar.get_x() + bar.get_width() / 2, h + 1.2, f"{h:.1f}%", ha="center", va="bottom", fontsize=7.2)

    ax.set_xticks(xc)
    ax.set_xticklabels(metrics_c, fontsize=8.5)
    ax.set_ylabel("占撤稿后施引关系的比例（%）")
    ax.set_ylim(0, 96)
    ax.set_title("C. 施引关系分布（未跨目标去重）", fontsize=10.5, fontweight="bold")
    ax.legend(frameon=False, fontsize=7.8, loc="upper right")
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    fig.suptitle(f"撤稿原因、引用留存及施引去向    /    引用快照 {v3['audit_date']}", fontsize=12.2, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate report figures from frozen QC & empirical data.")
    parser.add_argument("--taxonomy", type=Path, default=CONFIG_DIR / "taxonomy.json")
    parser.add_argument("--summary", type=Path, default=DATA_DIR / "processed" / "qc_summary.json")
    parser.add_argument("--out-dir", type=Path, default=PROJECT_ROOT / "figures")
    parser.add_argument(
        "--check-data", action="store_true",
        help="Validate figure input JSONs without requiring matplotlib",
    )
    args = parser.parse_args()

    tax = load_json(args.taxonomy)
    summary = load_json(args.summary) if args.summary.exists() else {}

    if args.check_data:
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
    plot_fig4_policy_gaps(args.out_dir / "fig4_policy_gaps.png")
    plot_fig5_empirical_anatomy(
        DATA_DIR / "processed" / "ghost_citations_and_sync_gap_v2.json",
        DATA_DIR / "processed" / "citation_decay_v3_controlled.json",
        DATA_DIR / "processed" / "citing_venues_mechanism.json",
        args.out_dir / "fig5_empirical_retraction_anatomy.png",
    )
    print(f"[DONE] Saved 5 figures to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
