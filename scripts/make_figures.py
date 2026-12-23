"""Generate the 4 core report figures directly from frozen JSON/CSV outputs.

Figures:
  1. fig1_prisma_qc.png     - 3-tier PRISMA funnel + QC meta-metrics panel
  2. fig2_q1_attribution.png - 4 Q1 subfields x 3 attribution layers
  3. fig3_6x6_matrix.png    - 6 pollution types x 6 AI methods boundary matrix + Tier 1 counts
  4. fig4_policy_gaps.png   - 3 hard algorithmic boundaries -> levers -> policy gap map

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
        "原始检索命中",
        "去重后候选池",
        "Tier 2 宽覆盖全景",
        "Tier 1 人工锚点精核",
    ]
    values = [
        funnel.get("raw_records_retrieved", 0),
        funnel.get("unique_candidates", 0),
        funnel.get("tier2_broad_coverage", 0),
        funnel.get("tier1_human_anchored", 0),
    ]
    colors = ["#94A3B8", "#64748B", "#2563EB", "#0F766E"]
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
        "Tier 1\n闭源仅摘要比",
    ]
    rates = [
        dual.get("field_level_disagreement_rate", 0.0) * 100,
        t2.get("api_unmatched_rate", 0.0) * 100,
        t1.get("paywall_abstract_only_rate", 0.0) * 100,
    ]
    bars2 = ax2.bar(metrics, rates, color=["#D97706", "#DC2626", "#7C3AED"], width=0.5)
    ax2.set_ylabel("占比（%）")
    ax2.set_ylim(0, max(max(rates) * 1.3, 25))
    ax2.set_title("方法学质控元指标面板")
    ax2.spines["top"].set_visible(False)
    ax2.spines["right"].set_visible(False)
    for bar, r in zip(bars2, rates):
        ax2.text(
            bar.get_x() + bar.get_width() / 2, r + 0.8, f"{r:.1f}%", ha="center", fontsize=9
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
        [zones[matrix_def[p][m]] for m in m_ids]
        for p in p_ids
    ]
    labels_cn = {2: "有效区", 1: "窄假设区", 0: "存量无解"}
    cmap = ListedColormap(["#FCA5A5", "#FDE68A", "#86EFAC"])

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
            txt = f"{labels_cn[score]}\n(n={n})" if n else labels_cn[score]
            ax.text(j, i, txt, ha="center", va="center", fontsize=8.5, color="#1E293B")

    ax.set_xticks([x - 0.5 for x in range(1, len(m_ids))], minor=True)
    ax.set_yticks([y - 0.5 for y in range(1, len(p_ids))], minor=True)
    ax.grid(which="minor", color="white", linewidth=2)
    ax.tick_params(which="minor", bottom=False, left=False)
    ax.set_title("6 类数据污染 × 6 类 AI 方法去噪边界矩阵（括号内为 Tier 1 精核证据数）")

    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def plot_fig4_policy_gaps(out_path: Path) -> None:
    plt, FancyBboxPatch = _configure_matplotlib()

    rows = [
        (
            "信息论边界\n未观测阴性空间不可识别",
            "注册报告（96%→44%阳性率）\n阴性结果资助条款 / 联邦共享",
            "NIH 2024 政策偏重论文文本开放\n缺少带阴性样本的机读底座",
        ),
        (
            "统计不可区分边界\n同分布造假与隐变量缺口",
            "仪器直传原始文件（非手工Excel）\nFAIR / OMERO 最小元数据标准",
            "常规低通量湿实验无公共原库\n源数据与微操作记录普遍缺失",
        ),
        (
            "激励博弈与验证失真边界\n攻防不收敛与递归合成污染",
            "破除唯数量发文指标 / 上游联防\n全生命周期可信度与闭环校验",
            "FDA AI 指导草案缺跨界刚性约束\n模型代理失真时闭环会加速产弱证",
        ),
    ]

    fig, ax = plt.subplots(figsize=(11.5, 5.4))
    ax.set_xlim(0, 10)
    ax.set_ylim(0, 4.2)
    ax.axis("off")

    headers = ["算法硬边界（存量数据无解）", "对应制度与基建改革杠杆", "现有政策与生态覆盖缺口"]
    xs = [0.2, 3.55, 6.9]
    colors = ["#FEE2E2", "#DBEAFE", "#FEF3C7"]
    edges = ["#DC2626", "#2563EB", "#D97706"]

    for x, h in zip(xs, headers):
        ax.text(x + 1.45, 3.85, h, ha="center", va="center", fontsize=11, fontweight="bold")

    for r_idx, cols in enumerate(rows):
        y = 2.6 - r_idx * 1.15
        for c_idx, text in enumerate(cols):
            box = FancyBboxPatch(
                (xs[c_idx], y), 2.9, 0.9,
                boxstyle="round,pad=0.06,rounding_size=0.08",
                facecolor=colors[c_idx], edgecolor=edges[c_idx], linewidth=1.3,
            )
            ax.add_patch(box)
            ax.text(
                xs[c_idx] + 1.45, y + 0.45, text,
                ha="center", va="center", fontsize=8.8, color="#0F172A",
            )
        ax.annotate("", xy=(3.52, y + 0.45), xytext=(3.14, y + 0.45), arrowprops={"arrowstyle": "->", "lw": 1.5})
        ax.annotate("", xy=(6.87, y + 0.45), xytext=(6.49, y + 0.45), arrowprops={"arrowstyle": "->", "lw": 1.5})

    ax.set_title("Q4 三条算法硬边界 → 制度改革杠杆 → 现有政策覆盖缺口映射", fontsize=12, pad=8)
    fig.tight_layout()
    fig.savefig(out_path, dpi=300)
    plt.close(fig)


def main() -> int:
    parser = argparse.ArgumentParser(description="Generate 4 report figures from frozen QC data.")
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
    print(f"[DONE] Saved 4 figures to {args.out_dir}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
