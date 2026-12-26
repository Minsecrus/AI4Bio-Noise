"""Read-only audit of local retraction and citation snapshots. No network calls."""

import argparse
import csv
import hashlib
import io
import random
import runpy
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.dont_write_bytecode = True
import audit_citation_decay_v3_controlled as v3
from analyze_retraction_watch import parse_date
from common import DATA_DIR, PROJECT_ROOT, is_valid_doi, load_json, normalize_doi


OUT = PROJECT_ROOT / "docs" / "audit"
PROP = PROJECT_ROOT / "propositions"
REL = "../../data/processed"
RW_SHA = "6e54809a30653c8a16e8317614ae3255c5aa3016aa41474ef87b1965e61b56b0"
FIELDS = ("publication_year", "retraction_year", "ai", "cancer", "overlap",
          "sample_ai", "sample_cancer", "sample_overlap", "sample_ai_in_overlap",
          "sample_cancer_in_overlap")
AI, CANCER = "ai_core_bio", "cancer_preclinical"
TABLE = "unwarned_comparison_table_or_benchmark"
METHOD = "unwarned_substantive_method_or_metric"
AWARE = "retraction_aware_or_critical"


def snapshot(name):
    return load_json(DATA_DIR / "processed" / f"{name}.json")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_rows(path):
    with path.open(encoding="utf-8-sig", newline="") as source:
        yield from csv.DictReader(source)


def source_layers(path, rw, cases):
    """Rebuild v3 selection in source order, including discarded lag-1 draws."""
    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    require(digest.hexdigest() == RW_SHA, "外部底表 SHA-256 已变化，请核对版本。")
    counts, latest, notices = Counter(), None, {}
    ids = {r["rw_id"] for r in cases}
    pools = defaultdict(list)
    for row in read_rows(path):
        nature = row["RetractionNature"].strip()
        counts[nature] += 1
        date = parse_date(row["RetractionDate"])
        if date and (not latest or date > latest):
            latest = date
        if nature != "Retraction":
            continue
        doi = normalize_doi(row["OriginalPaperDOI"])
        if row["Record ID"] in ids:
            notices[row["Record ID"]] = doi, normalize_doi(row["RetractionDOI"]), date.isoformat()
        if "(BLS)" not in row["Subject"] and "(HSC)" not in row["Subject"]:
            continue
        title = row["Title"].strip()
        if not is_valid_doi(doi) or v3.EXCLUDE_TITLE_RE.search(title):
            continue
        oy = v3.parse_year(row["OriginalPaperDate"])
        ry = v3.parse_year(row["RetractionDate"])
        if not (oy and ry and 2016 <= oy < ry <= 2024):
            continue
        for field in (CANCER, "drug_pharma_clinical", "ai_ml_in_bio"):
            if field == "ai_ml_in_bio" and v3.HEALTH_IT_NOISE_RE.search(title):
                continue
            if v3.TITLE_SUBFIELD_PATTERNS[field].search(title):
                pools[field, min(ry - oy, 3)].append((doi, oy, ry, row["Publisher"]))
    require(counts == rw["nature_counts"] and latest.isoformat() == rw["latest_retraction_date"],
            "底表公告类型或日期与快照不同")
    for r in cases:
        require(notices.get(r["rw_id"]) == (r["target_doi"], r["notice_doi"], r["retracted_on"]),
                f"H001 {r['case_id']} 的原文、公告或日期与底表不同")

    rng = random.Random(20261223)
    layers = defaultdict(lambda: defaultdict(set))
    seen = {}
    for field, cap in ((CANCER, 120), ("drug_pharma_clinical", 400), ("ai_ml_in_bio", 400)):
        for lag in (1, 2, 3):
            pool = pools[field, lag]
            sample = pool if len(pool) <= cap else rng.sample(pool, cap)
            if lag == 1 or field == "drug_pharma_clinical":
                continue
            for key, items in ((field, pool), ("sample_" + field, sample)):
                for doi, oy, ry, publisher in items:
                    if "hindawi" in publisher.lower():
                        continue
                    layer = layers[oy, ry][key]
                    require(doi not in layer and seen.setdefault(doi, (oy, ry)) == (oy, ry),
                            f"H002 有组内重复或跨年份的 DOI，须先仲裁 {doi}")
                    layer.add(doi)
    rows = []
    for years, group in sorted(layers.items()):
        a, c = group["ai_ml_in_bio"], group[CANCER]
        sa, sc = group["sample_ai_ml_in_bio"], group["sample_" + CANCER]
        rows.append((*years, len(a), len(c), len(a & c), len(sa), len(sc), len(sa & sc),
                     len(sa & c), len(sc & a)))
    return rows


def render_layers(rows):
    stream = io.StringIO()
    writer = csv.writer(stream, lineterminator="\n")
    writer.writerow(FIELDS)
    writer.writerows(rows)
    return stream.getvalue()


def h002(rows, decay):
    require(rows and sorted(set(r[:2] for r in rows)) == [r[:2] for r in rows],
            "H002 年份层为空、重复或乱序")
    for oy, ry, a, c, both, sa, sc, sb, ax, cx in rows:
        require(2016 <= oy and oy + 2 <= ry <= 2024 and 0 <= sb <= ax <= min(sa, both)
                and sb <= cx <= min(sc, both) and ax + cx - sb <= both <= min(a, c)
                and sa - ax <= a - both and sc - cx <= c - both, f"H002 年份层计数异常 {oy}/{ry}")
    _, _, a, c, both, sa, sc, sb, ax, cx = map(sum, zip(*rows))
    table = decay["hindawi_vs_non_hindawi_lag2plus"]
    test = decay["significance_tests_lag2plus_ge5"][f"{AI}_vs_{CANCER}_non_hindawi"]
    for group, key, sampled in ((AI, "a", sa), (CANCER, "b", sc)):
        g = table[group]["non_hindawi"]
        require(g["n_matched"] == sampled and g["ge5_n"] == test[f"n_{key}"]
                and g["median_ratio_ge5"] == test[f"median_{key}"], f"v3 组间汇总不符 {group}")
    bls = decay["ai_bls_vs_hsc_lag2plus"]["ai_bls_life_science"]
    subtest = decay["significance_tests_lag2plus_ge5"]["ai_bls_only_vs_cancer_preclinical_non_hindawi"]
    require((bls["ge5_n"], bls["median_ratio_ge5"]) == (subtest["n_a"], subtest["median_a"])
            and (test["n_b"], test["median_b"]) == (subtest["n_b"], subtest["median_b"]),
            "v3 BLS 子组与分组汇总不符")
    examples = [r["doi"] for r in bls["top_examples"]
                if "hindawi" in r["publisher"].lower() and r["pre_cites"] >= 5]

    def summary(pairs):
        common = [(x, y) for x, y in pairs if x and y]
        n, m = (sum(p[i] for p in common) for i in (0, 1))
        return f"{len(common)} | {n} / {m} | {n+m} | {sum(min(p) for p in common)}"

    old = summary((r[5]-r[8], r[6]-r[9]) for r in rows)
    full = summary((r[2]-r[4], r[3]-r[4]) for r in rows)
    return f"""## H002 能配多少对？

[旧分析]({REL}/citation_decay_v3_controlled.json) 在 {decay['audit_date']} 已将 2026 年当作完整年份。
非 Hindawi 的 AI 组与肿瘤组匹配数为 {sa} / {sc}，撤稿前至少 5 引的 {test['n_a']} / {test['n_b']} 篇留存比中位数为 {test['median_a']} / {test['median_b']}。
两处汇总相符，但这些是未配对结果。仅存少数示例，缺少完整的逐篇逐年引文，无法重算中位数、置换检验或配对差。

另有一项 [BLS 子组检验](../../scripts/audit_citation_decay_v3_controlled.py#L448) 只在肿瘤侧排除了 Hindawi。
AI 侧为全部出版商的 {subtest['n_a']} 篇，已保存示例中满足前引门槛的 Hindawi DOI 有 {', '.join(examples) or '零个'}。
该比较与上面两侧都排除 Hindawi 的主比较须分开解读。

[抽样脚本](../../scripts/audit_citation_decay_v3_controlled.py) 先按标题独立分组，要求 2016 ≤ 发表年 < 撤稿年 ≤ 2024。
以原顺序和种子 20261223 重放肿瘤、药物和 AI 三组的 1 年、2 年及 3 年以上分层抽样，再限定相隔至少两年、非 Hindawi。
完整候选中生物医学 AI 与肿瘤两组有 {both} 个共同 DOI。抽样后两组同时入选的只有 {sb} 个，但分别有 {ax} 和 {cx} 个入选 DOI 属于原交集。两组都应排除原交集。

| 候选范围 | AI / 肿瘤 | 互斥后 | 共同年份层数 | 共同层 AI / 肿瘤 | 需补逐年记录的 DOI 数 | 配对上限 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 旧抽样 | {sa} / {sc} | {sa-ax} / {sc-cx} | {old} |
| 完整候选 | {a} / {c} | {a-both} / {c-both} | {full} |

[逐层计数](citations.csv) 中 overlap 是完整候选交集，sample_overlap 是抽样后交集，末两列是两组样本各自命中原交集的数量。
按发表年与撤稿年分层，在双方均有记录的层中，分别取较小组的数量再求和。表内上限尚未按前引数过滤，也未核对标题误分和引文缺测。
若沿用旧快照的前引门槛与计数，旧样本还受 AI 侧 {test['n_a']} 篇的限制，实际配对数待定。
建议以 2025 年为最后完整年，2026 年只做敏感性分析。旧脚本将缺失年份填零，后续应区分未匹配、窗口截断、缺报与真零。"""


def h004(source, decay):
    module = runpy.run_path(str(PROP / "H004-publisher-mix" / "analyze.py"))
    rows = module["load"]()
    require(len(rows) == len({r[:2] for r in rows}) and all(
        0 <= flagged <= both and 0 <= a - flagged <= n - both and 0 <= b - flagged <= m - both
        for _, _, n, a, m, b, both, flagged in rows), "H004 分层重复或计数越界")
    if source:
        require(module["extract"](source) == rows, "H004 分层与外部底表不一致")
    ai = decay["ai_domain_purity_all_years"]["ai_core_bio_no_iot"]
    ca = snapshot("ghost_citations_and_sync_gap_v2")["subfields"][CANCER]
    n, a, m, b, both, _ = map(sum, zip(*(r[2:] for r in rows)))
    require((n, round(100*a/n, 1)) == (ai["total_all_years"], ai["reasons_pct"]["paper_mill"])
            and (m, round(100*b/m, 1)) == (ca["total_clean_title_matched_all_years"],
                                            ca["clean_reasons_pct"]["paper_mill"]), "H004 全期计数或比例与 v2/v3 不符")
    publishers = sorted({r[0] for r in rows})
    negative = []
    for publisher in publishers:
        x, y, _ = module["compare"](rows, "standardized", publisher)
        if x < y:
            negative.append(publisher)
    result = [f"""## H004 出版商构成

[分层表](../../propositions/H004-publisher-mix/strata.csv) 含 {len(rows)} 层，两组交集 {both} 条。
AI 与肿瘤组全期记录数和论文工厂标签比例分别与 v3 及 [v2]({REL}/ghost_citations_and_sync_gap_v2.json) 核对至一位小数。
这里使用全期撤稿记录，未套用 H002 的时间窗。标签比例不能估计全部论文的不端率。

| 口径 | 排除 Hindawi | AI / 肿瘤或标准化范围 | 差值（百分点） |
| --- | --- | --- | ---: |"""]
    for mode, name in (("raw", "原分组"), ("exclusive", "互斥"), ("standardized", "互斥且按共同出版商和年份加权")):
        for omit in (None, "Hindawi"):
            x, y, info = module["compare"](rows, mode, omit)
            result.append(f"| {name} | {'是' if omit else '否'} | {info} | {100*(x-y):+.2f} |")
    result.append(f"\n逐一排除 {len(publishers)} 个出版商字段值后，标准化差值为负的排除项为 {'、'.join(negative) or '无'}。")
    return "\n".join(result)


def status():
    data = snapshot("ghost_citations_and_sync_gap")
    annual = data["study_a_sync_gap_by_retraction_year"].values()
    total = data["study_a_overall"]
    sample, n, r, p, silent = (sum(t[k] for t in annual) for k in (
        "sampled", "openalex_matched", "is_retracted_true", "is_pulled_true",
        "silent_unflagged_in_openalex"))
    require((n, r, p) == (total["total_matched"], total["is_retracted_true"],
                           total["is_pulled_true"]), "OpenAlex 分年与总计不符")
    return f"""## OpenAlex 状态字段

[同步快照]({REL}/ghost_citations_and_sync_gap.json) 于 {data['audit_date']} 抽样 {sample} 条，匹配 {n} 条，未匹配 {sample-n} 条。
分年相加得到 is_retracted 为真的有 {r} 条，is_pulled 为真的有 {p} 条，silent_unflagged_in_openalex 为 {silent} 条。
汇总的 overall_unflagged_pct 为 {total['overall_unflagged_pct']}%，与未标为 pulled 的 {n-p}/{n}（{(n-p)/n:.1%}）相符。
按 is_retracted 计算，已匹配但未标撤稿的有 {n-r}/{n}。两种状态须分开报告，单次查询也不能估计历史同步延迟。"""


def context(cases):
    groups = snapshot("citing_venues_mechanism")["groups"]
    targets, counts, links = {}, [], []
    for key in (AI + "_non_hindawi", AI + "_hindawi", "cancer_wetlab_non_hindawi_control"):
        g = groups[key]
        count, n = g["retracted_papers_audited"], g["total_post_retraction_citers_analyzed"]
        counts.append(count)
        links.append(n)
        require(sum(v for _, v in g["source_types"]) == n <= 100 * count, f"施引来源计数异常 {key}")
        for metric in ("citer_themselves_retracted", "citer_retraction_aware_title"):
            require(round(g[metric + "_count"]/n*100, 2) == g[metric + "_pct"], f"施引比例异常 {key}")
        if key.startswith(AI):
            targets.update({r["doi"]: r["ret_year"] for r in g["sample_papers"][:8]})

    auto = snapshot("citation_context_qualitative")
    manual = auto["human_verified_audit"]
    records = auto["records"]
    n = len(records)
    per_target = Counter(r["retracted_doi"] for r in records)
    attempted, fetched = auto["oa_citing_xml_attempted"], auto["oa_citing_xml_fetched"]
    modes = Counter(r["match_mode"] for r in records)
    pubmed = sum(r["citing_in_pubmed"] for r in records)
    require(len(targets) == auto["retracted_bio_ai_targets_checked"] and max(per_target.values(), default=0) <= 4
            and attempted >= fetched >= n and n <= 36 and len({r["citing_doi"] for r in records}) == n
            and n == auto["exact_in_text_citations_extracted"] == manual["audited_n"]
            and pubmed == manual["pubmed_indexed_in_sample_count"] and modes == auto["match_mode_counts"],
            "引文语境抽样计数异常")
    for r in records:
        require(targets.get(r["retracted_doi"]) == r["retracted_year"]
                and r["citing_year"] - r["retracted_year"] == r["years_after_retraction"] > 0,
                f"施引与撤稿年份或目标不符 {r['citing_doi']}")
    changed = {r["citing_doi"]: r["human_verified_category"] for r in records
               if r["category"] != r["human_verified_category"]}
    require(changed == {d: t["new_category"] for d, t in manual["manual_adjustment_details"].items()}
            and len(changed) == manual["manual_adjustments_from_regex_triage"], "人工调整明细异常")
    labeled = [r for r in records if r["ref_prints_retracted_label"]]
    require(round(pubmed/n*100, 1) == manual["pubmed_indexed_in_sample_pct"]
            and round(manual["ref_prints_retracted_still_unwarned_count"]/len(labeled)*100, 1)
            == manual["ref_prints_retracted_still_unwarned_pct_of_labeled"], "人工复核百分比异常")
    lines = []
    for name, key, data, label_key in (
            ("自动", "category", auto, "ref_prints_retracted_unwarned_count"),
            ("人工", "human_verified_category", manual, "ref_prints_retracted_still_unwarned_count")):
        cats = Counter(r[key] for r in records)
        metrics = {"unwarned_total": n - cats[AWARE], "retraction_aware": cats[AWARE],
                   "unwarned_substantive_or_table": cats[TABLE] + cats[METHOD],
                   "in_comparison_table": sum(r["in_table"] for r in records),
                   "ref_prints_retracted_label": len(labeled)}
        silent = sum(r[key] != AWARE for r in labeled)
        require(cats == data["category_counts"] and silent == data[label_key], f"{name}语境分类异常")
        for k, v in metrics.items():
            require(v == data[k + "_count"] and (k + "_pct" not in data or
                    round(v/n*100, 1) == data[k + "_pct"]), f"{name}语境计数或比例异常 {k}")
        lines.append(f"| {name} | {n-cats[AWARE]} | {cats[METHOD]} | {cats[TABLE]} | "
                     f"{cats[METHOD]+cats[TABLE]} | {silent}/{len(labeled)} |")
    table = Counter((r["citing_doi"], r["retracted_doi"], r["match_mode"])
                    for r in records if r["human_verified_category"] == TABLE)
    require(table == Counter((r["citing_doi"], r["target_doi"], r["match_mode"]) for r in cases),
            "H001 与引文语境表格案例不一致")
    return f"""## 施引关系与引文语境

[施引去向]({REL}/citing_venues_mechanism.json) 中，非 Hindawi AI、Hindawi AI、非 Hindawi 肿瘤三组分别审查 {' / '.join(map(str, counts))} 个目标，
得到 {' / '.join(map(str, links))} 条施引关系。各组来源类型计数之和与组内总数相符。每个目标最多取 100 条，未跨目标去重，合计 {sum(links):,} 条关系不能解释为同等数量的独立论文。

[语境快照]({REL}/citation_context_qualitative.json) 从两组 AI 示例中选取 {len(targets)} 个目标，优先检索部分期刊与可获得全文的论文。
尝试 {attempted} 次，取得 {fetched} 份 XML，保留 {n} 个不同的施引 DOI，覆盖 {len(per_target)} 个目标。每个目标最多取 4 条，总上限为 36 条。
其中 {modes['exact_doi']} 条匹配 DOI，{modes['exact_title_prefix']} 条匹配题名前缀，{pubmed} 条标记为 PubMed 收录。收录情况不能证明作者看到了撤稿提示。

| 分类 | 未提示撤稿 | 方法或指标 | 比较表 | 方法、指标或表格 | 文末有标记但正文未提示 / 文末有标记 |
| --- | ---: | ---: | ---: | ---: | ---: |
{chr(10).join(lines)}

人工调整 {len(changed)} 条，逐条修改记录与汇总相符。[H001 的 {len(cases)} 条案例](../../propositions/H001-retracted-comparisons/data/cases.csv) 在施引 DOI、目标 DOI 和匹配方式上与人工分类一致。
这里只核算已存分类，未重新审读全文。比例限于该样本。[旧抓取脚本](../../scripts/audit_citation_context_qualitative.py) 会覆盖含人工字段的文件，重抓前须另存人工记录。"""


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--check", action="store_true", help="只比对已保存的报告，不写文件")
    ap.add_argument("--rw-csv", type=Path, default=v3.RW_CSV)
    args = ap.parse_args()
    rw = snapshot("retraction_watch_empirical")
    decay = snapshot("citation_decay_v3_controlled")
    cases = list(read_rows(PROP / "H001-retracted-comparisons" / "data" / "cases.csv"))
    require(sum(rw["nature_counts"].values()) == rw["total_notices"], "撤稿公告分类合计异常")
    csv_path = OUT / "citations.csv"
    source = args.rw_csv if args.rw_csv.is_file() else None
    if source:
        rows = source_layers(source, rw, cases)
    else:
        print("跳过外部底表复核，仅读取已保存的 H002 分层、H004 分层和本地快照。")
        rows = [tuple(int(r[k]) for k in FIELDS) for r in read_rows(csv_path)]
    layer_text = render_layers(rows)
    checksum = hashlib.sha256(layer_text.encode()).hexdigest()
    intro = f"""# 撤稿与引文数据核查

在项目根目录执行 `python -B -X utf8 scripts/audit_citation_snapshot.py --check`，只读比对两份报告。
存在[外部底表](../../data/external/README.md)时，脚本核对 SHA-256、公告类型、最新日期、H001 撤稿记录、H002 抽样和 H004 分层。
缺少底表时会提示跳过这些步骤，沿用已保存的分层计数。两种模式均不联网，也不重跑历史 OpenAlex 查询。

[撤稿库汇总]({REL}/retraction_watch_empirical.json) 最新公告日期为 {rw['latest_retraction_date']}。
共 {rw['total_notices']:,} 条各类公告，其中 Retraction 有 {rw['nature_counts']['Retraction']:,} 条。公告数不能直接当作不同撤稿论文数。"""
    parts = [intro, status(), h002(rows, decay), h004(source, decay), context(cases),
             f"底表 SHA-256 为 `{RW_SHA}`。\n\n分层 CSV 的 SHA-256（UTF-8、LF）为 `{checksum}`。"]
    reports = {csv_path: layer_text, OUT / "citations.md": "\n\n".join(parts) + "\n"}
    if args.check:
        for path, text in reports.items():
            require(path.read_text(encoding="utf-8") == text, f"与已存报告不同 {path.name}")
        print("引文审计报告与复算一致。")
    else:
        OUT.mkdir(exist_ok=True, parents=True)
        for path, text in reports.items():
            if path != csv_path or source:
                path.write_text(text, encoding="utf-8", newline="\n")
                print(f"已生成 {path.name}")
    if source:
        print("已核对外部底表。")


if __name__ == "__main__":
    try:
        main()
    except (OSError, KeyError, ValueError, ZeroDivisionError, csv.Error) as error:
        raise SystemExit(f"引文审计未通过，{error}") from error
