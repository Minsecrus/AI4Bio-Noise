"""Strict schema validator, anti-slippage auditor, dual-pass diff & PRISMA summary.

Enforces the SOP separation rule:
  - Tier 1 (`data/tier1/tier1_extraction.csv`): 100% human-anchored quantitative source.
  - Tier 2 (`data/tier2/tier2_metadata.csv`): deterministic landscape metadata only.

Uses Python standard library only (3.10+).
"""

from __future__ import annotations

import argparse
import datetime as dt
import re
from collections import Counter
from pathlib import Path
from typing import Any

from common import (
    CONFIG_DIR,
    DATA_DIR,
    is_valid_doi,
    is_valid_url,
    load_json,
    looks_like_non_peer_repository,
    looks_like_preprint,
    read_csv_rows,
    save_json,
    split_tags,
    write_csv_rows,
)

TIER1_QUOTA_TARGETS = {
    "Q1-Protein": 6,
    "Q1-SingleCell": 6,
    "Q1-CancerPreclinical": 6,
    "Q1-ClinicalDrug": 6,
    "Q3-Matrix": 18,
    "Q4-Policy": 6,
    "Meta-ReviewBench": 4,
}

DUAL_COMPARE_FIELDS = [
    "source_type",
    "module_tags",
    "q1_layer",
    "leakage_control",
    "simple_baseline_cmp",
    "external_validation",
    "metric_caliber",
    "denominator_and_sample",
]

_SCREENING_HINT_RE = re.compile(
    r"(bert|paper mill|papermill|screen|anomal|duplicat|suspicious|signal)", re.IGNORECASE
)


def audit_tier1(
    rows: list[dict[str, str]], tax: dict[str, Any]
) -> tuple[list[str], list[str], dict[str, Any]]:
    errors: list[str] = []
    warnings: list[str] = []

    valid_sources = set(tax["source_types"])
    valid_verif = set(tax["verification_statuses"])
    valid_modules = set(tax["module_tags"])
    valid_layers = set(tax["q1_layers"])
    valid_neg = set(tax["negative_data_types"])
    valid_levels = set(tax["data_levels"])
    valid_rigor = set(tax["rigor_flags"])
    valid_calibers = set(tax["metric_calibers"])
    valid_qc = set(tax["qc_statuses"])
    valid_p = set(tax["pollution_types"].keys())
    valid_m = set(tax["ai_methods"].keys())

    seen_ids: set[str] = set()
    module_counts: Counter[str] = Counter()
    q1_matrix: dict[str, Counter[str]] = {}
    cell_counts: Counter[str] = Counter()
    qc_counts: Counter[str] = Counter()
    verif_counts: Counter[str] = Counter()
    source_counts: Counter[str] = Counter()

    for idx, r in enumerate(rows, start=2):
        pid = r.get("paper_id") or f"row_{idx}"
        if not r.get("paper_id"):
            errors.append(f"[Tier1:{pid}] Missing paper_id")
        if pid in seen_ids:
            errors.append(f"[Tier1:{pid}] Duplicate paper_id")
        seen_ids.add(pid)

        if not is_valid_doi(r.get("doi")) and not is_valid_url(r.get("url")):
            errors.append(f"[Tier1:{pid}] Missing both valid DOI and valid URL")

        def _check_enum(field: str, allowed: set[str]) -> str:
            val = r.get(field, "")
            if val not in allowed:
                errors.append(f"[Tier1:{pid}] Invalid {field}='{val}'")
            return val

        src = _check_enum("source_type", valid_sources)
        ver = _check_enum("verification_status", valid_verif)
        layer = _check_enum("q1_layer", valid_layers)
        _check_enum("negative_data_type", valid_neg)
        _check_enum("data_level", valid_levels)
        _check_enum("leakage_control", valid_rigor)
        _check_enum("simple_baseline_cmp", valid_rigor)
        _check_enum("external_validation", valid_rigor)
        caliber = _check_enum("metric_caliber", valid_calibers)
        qc = _check_enum("qc_status", valid_qc)

        source_counts[src] += 1
        verif_counts[ver] += 1
        qc_counts[qc] += 1

        # Anti-slippage check 1: Preprint mislabeled as peer_reviewed
        if src == "peer_reviewed" and looks_like_preprint(r.get("doi"), r.get("url")):
            warnings.append(
                f"[Tier1:{pid}] source_type='peer_reviewed' but DOI/URL looks like a preprint"
            )

        # Anti-slippage check 2: Screening signal mislabeled as confirmed misconduct
        if caliber == "confirmed_misconduct" and _SCREENING_HINT_RE.search(
            f"{r.get('title', '')} {r.get('key_metric', '')}"
        ):
            warnings.append(
                f"[Tier1:{pid}] caliber='confirmed_misconduct' on apparent screening/anomaly paper"
            )

        # Multi-tag validation
        mtags = split_tags(r.get("module_tags"))
        if not mtags:
            errors.append(f"[Tier1:{pid}] module_tags is empty")
        for tag in mtags:
            if tag not in valid_modules:
                errors.append(f"[Tier1:{pid}] Unknown module_tag='{tag}'")
            else:
                module_counts[tag] += 1
                if tag.startswith("Q1-"):
                    q1_matrix.setdefault(tag, Counter())[layer] += 1

        p_ids = [p for p in split_tags(r.get("matrix_pollution_ids")) if p != "NA"]
        m_ids = [m for m in split_tags(r.get("matrix_method_ids")) if m != "NA"]
        for p in p_ids:
            if p not in valid_p:
                errors.append(f"[Tier1:{pid}] Unknown matrix_pollution_id='{p}'")
        for m in m_ids:
            if m not in valid_m:
                errors.append(f"[Tier1:{pid}] Unknown matrix_method_id='{m}'")
        for p in p_ids:
            for m in m_ids:
                cell_counts[f"{p}x{m}"] += 1

        # Mandatory quantitative fields & anchor verification
        if not r.get("key_metric") or not r.get("denominator_and_sample"):
            warnings.append(f"[Tier1:{pid}] Missing key_metric or denominator_and_sample")

        loc = r.get("anchor_location", "")
        quote = r.get("anchor_quote", "")
        if qc == "anchor_verified":
            if not loc or not quote:
                errors.append(
                    f"[Tier1:{pid}] qc_status='anchor_verified' requires anchor_location & anchor_quote"
                )
            elif len(quote.split()) > 30:
                warnings.append(
                    f"[Tier1:{pid}] anchor_quote has {len(quote.split())} words (SOP target <=30 words)"
                )

    quota_progress = {
        tag: {"current": module_counts.get(tag, 0), "target": target}
        for tag, target in TIER1_QUOTA_TARGETS.items()
    }
    stats = {
        "total_rows": len(rows),
        "source_type_counts": dict(source_counts),
        "verification_status_counts": dict(verif_counts),
        "qc_status_counts": dict(qc_counts),
        "module_counts": dict(module_counts),
        "q1_layer_by_subfield": {k: dict(v) for k, v in q1_matrix.items()},
        "matrix_cell_counts": dict(cell_counts),
        "quota_progress": quota_progress,
        "paywall_abstract_only_rate": round(
            qc_counts.get("paywall_abstract_only", 0) / len(rows), 4
        )
        if rows
        else None,
    }
    return errors, warnings, stats


def audit_tier2(
    rows: list[dict[str, str]], tax: dict[str, Any]
) -> tuple[list[str], list[str], dict[str, Any]]:
    errors: list[str] = []
    warnings: list[str] = []
    valid_sources = set(tax["source_types"])
    valid_verif = set(tax["verification_statuses"])
    valid_layers = set(tax["q1_layers"])

    year_counts: Counter[str] = Counter()
    source_counts: Counter[str] = Counter()
    verif_counts: Counter[str] = Counter()
    layer_counts: Counter[str] = Counter()
    promoted = 0
    seen_ids: set[str] = set()

    for idx, r in enumerate(rows, start=2):
        pid = r.get("paper_id") or f"row_{idx}"
        if not r.get("paper_id") or pid in seen_ids:
            errors.append(f"[Tier2:{pid}] Missing or duplicate paper_id")
        seen_ids.add(pid)
        if r.get("tier1_promoted", "").upper() not in {"Y", "N"}:
            errors.append(f"[Tier2:{pid}] Invalid tier1_promoted")
        if not is_valid_doi(r.get("doi")) and not is_valid_url(r.get("url")):
            errors.append(f"[Tier2:{pid}] Missing both valid DOI and valid URL")
        if r.get("source_type") and r["source_type"] not in valid_sources:
            errors.append(f"[Tier2:{pid}] Invalid source_type='{r['source_type']}'")
        if r.get("source_type") == "peer_reviewed":
            if looks_like_preprint(r.get("doi"), r.get("url")) and "neurips" not in (r.get("url") or "").lower():
                warnings.append(f"[Tier2:{pid}] source_type='peer_reviewed' on preprint DOI/URL")
            elif looks_like_non_peer_repository(r.get("doi"), r.get("url")):
                warnings.append(f"[Tier2:{pid}] source_type='peer_reviewed' on non-peer repository deposit")
        if r.get("verification_status") and r["verification_status"] not in valid_verif:
            errors.append(
                f"[Tier2:{pid}] Invalid verification_status='{r['verification_status']}'"
            )
        if r.get("q1_layer") and r["q1_layer"] not in valid_layers:
            errors.append(f"[Tier2:{pid}] Invalid q1_layer='{r['q1_layer']}'")

        if r.get("year"):
            year_counts[r["year"]] += 1
        if r.get("source_type"):
            source_counts[r["source_type"]] += 1
        if r.get("verification_status"):
            verif_counts[r["verification_status"]] += 1
        if r.get("q1_layer"):
            layer_counts[r["q1_layer"]] += 1
        if r.get("tier1_promoted", "").upper() == "Y":
            promoted += 1

    valid_doi_rows = sum(1 for r in rows if is_valid_doi(r.get("doi")))
    unmatched = verif_counts.get("api_unmatched", 0)
    stats = {
        "total_rows": len(rows),
        "valid_doi_rows": valid_doi_rows,
        "promoted_to_tier1": promoted,
        "year_counts": dict(sorted(year_counts.items())),
        "source_type_counts": dict(source_counts),
        "verification_status_counts": dict(verif_counts),
        "q1_layer_counts": dict(layer_counts),
        "api_unmatched_rate": round(unmatched / valid_doi_rows, 4) if valid_doi_rows else None,
    }
    return errors, warnings, stats


def audit_dual_passes(
    pass_a_rows: list[dict[str, str]], pass_b_rows: list[dict[str, str]]
) -> tuple[list[dict[str, str]], dict[str, Any]]:
    idx_a = {r["paper_id"]: r for r in pass_a_rows if r.get("paper_id")}
    idx_b = {r["paper_id"]: r for r in pass_b_rows if r.get("paper_id")}
    if len(idx_a) != len(pass_a_rows) or len(idx_b) != len(pass_b_rows):
        raise ValueError("Dual extraction contains blank or duplicate paper IDs")
    shared = sorted(set(idx_a) & set(idx_b))

    disagreements: list[dict[str, str]] = []
    papers_with_diff: set[str] = set()
    field_diff_counts: Counter[str] = Counter()

    for pid in shared:
        ra, rb = idx_a[pid], idx_b[pid]
        for field in DUAL_COMPARE_FIELDS:
            va = ra.get(field, "").strip()
            vb = rb.get(field, "").strip()
            if field == "module_tags":
                equal = sorted(split_tags(va)) == sorted(split_tags(vb))
            else:
                equal = va.lower() == vb.lower()
            if not equal:
                papers_with_diff.add(pid)
                field_diff_counts[field] += 1
                disagreements.append(
                    {
                        "paper_id": pid,
                        "field_name": field,
                        "pass_a_value": va,
                        "pass_b_value": vb,
                    }
                )

    total_cells = len(shared) * len(DUAL_COMPARE_FIELDS)
    summary = {
        "pass_a_rows": len(idx_a),
        "pass_b_rows": len(idx_b),
        "shared_papers": len(shared),
        "papers_with_any_disagreement": len(papers_with_diff),
        "paper_level_disagreement_rate": round(len(papers_with_diff) / len(shared), 4)
        if shared
        else None,
        "field_level_disagreement_rate": round(len(disagreements) / total_cells, 4)
        if total_cells
        else None,
        "disagreements_by_field": dict(field_diff_counts),
    }
    return disagreements, summary


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Audit Tier 1/2 extraction schemas, dual-pass diffs & PRISMA stats."
    )
    parser.add_argument("--taxonomy", type=Path, default=CONFIG_DIR / "taxonomy.json")
    parser.add_argument("--tier1", type=Path, default=DATA_DIR / "tier1" / "tier1_extraction.csv")
    parser.add_argument("--tier2", type=Path, default=DATA_DIR / "tier2" / "tier2_metadata.csv")
    parser.add_argument("--pass-a", type=Path, default=DATA_DIR / "qc" / "dual_extract_a.csv")
    parser.add_argument("--pass-b", type=Path, default=DATA_DIR / "qc" / "dual_extract_b.csv")
    parser.add_argument("--search-log", type=Path, default=DATA_DIR / "processed" / "search_log.json")
    parser.add_argument("--op-log", type=Path, default=DATA_DIR / "qc" / "operational_log.csv")
    parser.add_argument("--out-dir", type=Path, default=DATA_DIR / "processed")
    parser.add_argument(
        "--strict", action="store_true",
        help="Return non-zero exit code if any schema error is found",
    )
    args = parser.parse_args()

    tax = load_json(args.taxonomy)
    _, t1_rows = read_csv_rows(args.tier1) if args.tier1.exists() else ([], [])
    _, t2_rows = read_csv_rows(args.tier2) if args.tier2.exists() else ([], [])
    _, pa_rows = read_csv_rows(args.pass_a) if args.pass_a.exists() else ([], [])
    _, pb_rows = read_csv_rows(args.pass_b) if args.pass_b.exists() else ([], [])
    _, op_rows = read_csv_rows(args.op_log) if args.op_log.exists() else ([], [])

    t1_errors, t1_warnings, t1_stats = audit_tier1(t1_rows, tax)
    t2_errors, t2_warnings, t2_stats = audit_tier2(t2_rows, tax)
    if not t1_rows or not t2_rows:
        t1_errors.append("Missing or empty Tier 1 or Tier 2 input")
    if len(t1_rows) != t2_stats["promoted_to_tier1"]:
        t2_errors.append("Tier 1 count differs from Tier 2 promotions")
    all_warnings = t1_warnings + t2_warnings
    disagreements, dual_stats = audit_dual_passes(pa_rows, pb_rows)

    search_summary: dict[str, Any] = {}
    if args.search_log.exists():
        search_summary = load_json(args.search_log).get("summary", {})

    op_counts = Counter(r.get("event_type", "other") for r in op_rows)

    qc_summary = {
        "generated_at_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
        "prisma_funnel": {
            "raw_records_retrieved": search_summary.get("raw_total_before_dedup", 0),
            "dropped_missing_identifier": search_summary.get("dropped_missing_doi_and_url", 0),
            "duplicates_merged": search_summary.get("duplicates_merged", 0),
            "unique_candidates": search_summary.get("unique_candidates", 0),
            "tier2_broad_coverage": t2_stats["total_rows"],
            "tier1_total": t1_stats["total_rows"],
            "tier1_anchor_verified": t1_stats["qc_status_counts"].get("anchor_verified", 0),
        },
        "tier1": t1_stats,
        "tier2": t2_stats,
        "dual_extraction_audit": dual_stats,
        "operational_events": dict(op_counts),
        "schema_errors": t1_errors + t2_errors,
        "schema_warnings": all_warnings,
    }

    args.out_dir.mkdir(parents=True, exist_ok=True)
    save_json(args.out_dir / "qc_summary.json", qc_summary)
    write_csv_rows(
        args.out_dir / "disagreement_queue.csv",
        ["paper_id", "field_name", "pass_a_value", "pass_b_value"],
        disagreements,
    )

    total_errors = len(qc_summary["schema_errors"])
    print(
        f"[QC] Tier2={t2_stats['total_rows']} | Tier1={t1_stats['total_rows']} | "
        f"DualShared={dual_stats['shared_papers']} (Disagreements={len(disagreements)})"
    )
    print(f"[QC] Schema errors: {total_errors} | Warnings: {len(all_warnings)}")
    for err in qc_summary["schema_errors"][:20]:
        print(f"  ERROR: {err}")
    for warn in all_warnings[:20]:
        print(f"  WARN : {warn}")
    print(f"  -> {args.out_dir / 'qc_summary.json'}")
    print(f"  -> {args.out_dir / 'disagreement_queue.csv'}")

    return 1 if (args.strict and total_errors > 0) else 0


if __name__ == "__main__":
    raise SystemExit(main())
