"""Reconcile evidence tables and verify the saved project audit offline (Python 3.10+)."""
import argparse
import csv
import hashlib
import io
import json
import subprocess
import sys
from collections import Counter, defaultdict

from common import (
    CONFIG_DIR, DATA_DIR, PROJECT_ROOT, is_valid_doi, load_json, normalize_doi,
    normalize_title, read_csv_rows, split_tags,
)
from qc_audit import audit_dual_passes, audit_tier1, audit_tier2

OUT = PROJECT_ROOT / "docs/audit"
PROC = DATA_DIR / "processed"
PROP = PROJECT_ROOT / "propositions"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def indexed(rows, key):
    groups = defaultdict(list)
    for row in rows:
        groups[key(row)].append(row)
    return groups


def unique(rows, key, label):
    groups = indexed(rows, key)
    bad = [k for k, g in groups.items() if not k or len(g) != 1]
    require(not bad, f"{label}: duplicate or empty key {bad[:5]}")
    return {k: g[0] for k, g in groups.items()}


def title(r):
    return normalize_title(r["title"])


def doi(r):
    return normalize_doi(r["doi"])


def rows(name):
    return read_csv_rows(DATA_DIR / (name + ".csv"))[1]


def tabular(items):
    stream = io.StringIO()
    writer = csv.DictWriter(stream, fieldnames=list(items[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(items)
    return stream.getvalue()


def read_stage(name, pk):
    data = rows(name)
    require(data, f"Empty stage {name}")
    for r in data:
        require(title(r) and (not doi(r) or is_valid_doi(doi(r))), f"{name} {r[pk]}")
    unique([r for r in data if doi(r)], doi, name + " DOI")
    return unique(data, lambda r: r[pk], name)


def check_identity(a, b, label):
    for k in ("title", "year", "doi"):
        same = doi(a) == doi(b) if k == "doi" else a[k] == b[k]
        require(same, f"{label}: {k} changed")


def reconcile():
    seeds = read_stage("seeds/seed_papers", "seed_id")
    seed_checked = read_stage("processed/seeds_verified", "seed_id")
    base = read_stage("processed/candidates_dedup", "candidate_id")
    export = read_stage("processed/candidates_for_asreview", "candidate_id")
    verified = read_stage("processed/candidates_verified", "candidate_id")
    screen = read_stage("processed/screening_decisions", "candidate_id")
    tier2 = read_stage("tier2/tier2_metadata", "paper_id")
    tier1 = read_stage("tier1/tier1_extraction", "paper_id")
    require(base.keys() == export.keys() and base.keys() <= verified.keys()
            and verified.keys() == screen.keys(), "Candidate ID set mismatch")
    require(seed_checked.keys() <= seeds.keys(), "Unknown seed")
    for key, item in seed_checked.items():
        check_identity(item, seeds[key], key)
    for key, item in base.items():
        check_identity(item, export[key], key)
        check_identity(item, verified[key], key)
    for key, item in screen.items():
        check_identity(item, verified[key], key)
        require(item["decision"] in {"include", "exclude"}, key)
    search = load_json(PROC / "search_log.json")
    counts = search["summary"]
    require(sum(r["fetched"] for r in search["runs"]) == counts["raw_api_records"]
            and counts["seed_records_merged"] == len(seeds)
            and counts["raw_api_records"] + len(seeds) == counts["raw_total_before_dedup"]
            and counts["raw_total_before_dedup"] - counts["duplicates_merged"]
            - counts["dropped_missing_doi_and_url"] == counts["unique_candidates"]
            == len(verified), "Search totals cannot be reconciled")
    for label, records in [("seeds", seed_checked), ("candidates", {k: verified[k] for k in base})]:
        stats = load_json(PROC / (label + "_verify_summary.json"))
        require(len(records) == stats["total_rows"] and
                Counter(r["verification_status"] for r in records.values()) == stats["status_counts"],
                f"Old summary {label} does not match historical batch")

    seed_titles = unique(seeds.values(), title, "seeds")
    seed_candidates = unique([r for r in verified.values() if "seed:" in r["sources"]], title, "seed sources")
    require(seed_titles.keys() == seed_candidates.keys(), "Seed source drift")
    for k in seed_titles:
        check_identity(seed_titles[k], seed_candidates[k], k)
    accepted = unique([r for r in screen.values() if r["decision"] == "include"], title, "included")
    t2 = unique(tier2.values(), title, "tier2")
    t1 = unique(tier1.values(), title, "tier1")
    require(accepted.keys() == t2.keys(), "Tier 2 and included studies differ")
    require(t1.keys() == {k for k, x in t2.items() if x["tier1_promoted"] == "Y"}, "Tier 1 promotions differ")
    lineage = []
    for k, second in t2.items():
        cid = accepted[k]["candidate_id"]
        pid = second["paper_id"]
        check_identity(verified[cid], second, pid)
        require(all(verified[cid][field] == second[field] for field in ("url", "verification_status")), pid)
        require(all(accepted[k][field] == second[field] for field in ("q1_layer", "module_tags")), pid)
        first = t1.get(k)
        diff = []
        if first:
            for field in ("source_type", "verification_status", "year", "doi", "q1_layer", "module_tags"):
                clean = {"doi": normalize_doi, "module_tags": lambda x: set(split_tags(x))}.get(field, str)
                if clean(first[field]) != clean(second[field]):
                    diff.append(field)
        lineage.append(dict(candidate_id=cid, tier2=pid, tier1=first["paper_id"] if first else "",
                            seed_id=seed_titles.get(k, {}).get("seed_id", ""),
                            differences="|".join(diff), doi=doi(second), title=second["title"]))
    dup_titles = [[r["candidate_id"] for r in group] for group in indexed(verified.values(), title).values()
                  if len(group) > 1]
    followups = {
        "seed_file_rows": len(seeds), "seed_verification_snapshot_rows": len(seed_checked),
        "old_dedup_and_asreview_rows": len(base),
        "subsequent_candidates": sorted(verified.keys() - base.keys()),
        "changed_candidate_urls": sorted(k for k in base if base[k]["url"] != verified[k]["url"]),
        "candidate_same_normalized_title": dup_titles,
        "candidate_counts": dict(Counter(r["decision"] for r in screen.values())),
        "excluded_by_cap": sum(r["reason"] == "excluded_tier2_cap_rank" for r in screen.values()),
        "tier2_year_after_verification": [k for k, r in tier2.items() if r["year"] > r["verified_date"][:4]],
        "tier2_retracted": [k for k,r in tier2.items() if r["verification_status"] == "retracted"],
        "core_from_seed": len(seed_titles.keys() & t1.keys()),
        "core_nonseed": [x["tier1"] for x in lineage if x["tier1"] and not x["seed_id"]],
        "tier1_vs_tier2": dict(Counter(f for x in lineage for f in x["differences"].split("|") if f)),
    }
    return list(tier1.values()), list(tier2.values()), lineage, followups


def quality(core, broad):
    tax = load_json(CONFIG_DIR / "taxonomy.json")
    old = load_json(PROC / "qc_summary.json")
    e1, w1, stats = audit_tier1(core, tax)
    e2, w2, meta = audit_tier2(broad, tax)
    require(not e1 + e2, (e1 + e2)[:5])
    require(stats == old["tier1"] and meta == old["tier2"], "QC counts changed vs stored snapshot")
    a, b = rows("qc/dual_extract_a"), rows("qc/dual_extract_b")
    queue, dual = audit_dual_passes(a, b)
    require(queue == rows("processed/disagreement_queue"), "Disagreement queue mismatch")
    require(Counter(r["event_type"] for r in rows("qc/operational_log")) == old["operational_events"],
            "Operational log mismatch")
    gaps = [f"{p}x{m}" for p in tax["pollution_types"] for m in tax["ai_methods"]
            if not stats["matrix_cell_counts"].get(f"{p}x{m}")]
    method_counts = Counter(m for r in core if "Q3-Matrix" in split_tags(r["module_tags"])
                            for m in split_tags(r["matrix_method_ids"]) if m != "NA")
    return dict(core=len(core), broad=len(broad), flags=stats["qc_status_counts"],
                tags_meeting_quota=sum(v["current"] >= v["target"] for v in stats["quota_progress"].values()),
                policy_documents=stats["source_type_counts"]["policy_document"],
                policy_tagged=stats["module_counts"]["Q4-Policy"], q3_methods=dict(method_counts),
                missing_matrix_cells=gaps, warnings=w1+w2, dual=dual)


def files():
    mapping, local = (read_csv_rows(OUT / p)[1] for p in ("asset_map.csv", "file_evidence.csv"))
    cached = {r["old_id"]: r["filename"] for r in mapping if r["filename"]}
    require({r["old_id"]: r["filename"] for r in local} == cached and len(local) == len(cached),
            "Cached file evidence incomplete")
    return dict(legacy_manifest=len(mapping), cached=len(local),
                same_id_and_title=sum(int(r["same_number_same_title"]) for r in mapping),
                match=dict(Counter(r["match"] for r in mapping)),
                cache_match=dict(Counter(r["match"] for r in mapping if r["filename"])),
                file_evidence=dict(Counter(r["evidence"] for r in local)),
                inspect=[r["old_id"] for r in local if r["evidence"] == "inspect"],
                identical_files=[[r["old_id"] for r in group]
                                 for group in indexed(local, lambda r: r["sha256"]).values() if len(group)>1])


def checksums():
    # Normalize line endings so the same Git checkout verifies on Windows and Linux.
    inputs = [f for folder in (CONFIG_DIR, DATA_DIR/"qc", DATA_DIR/"seeds", DATA_DIR/"tier1",
                                DATA_DIR/"tier2", PROC, PROP/"H005-cleaning-coverage/data")
              for f in folder.iterdir() if f.suffix in (".csv", ".json")]
    inputs.extend(OUT / x for x in ("anchors.csv","citations.csv","asset_map.csv","file_evidence.csv"))
    records = []
    for path in sorted(inputs, key=lambda p: p.as_posix()):
        data = path.read_bytes().replace(b"\r\n", b"\n")
        records.append(f"{hashlib.sha256(data).hexdigest()}  {path.relative_to(PROJECT_ROOT).as_posix()}")
    return "\n".join(records) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="Read only, compare with saved audit")
    parser.add_argument("--verify-local", action="store_true", help="Also verify PDF and PMC evidence (PyMuPDF)")
    args = parser.parse_args()
    core, broad, lineage, stages = reconcile()
    anchor_reviews = read_csv_rows(OUT / "anchors.csv")[1]
    require(set(unique(anchor_reviews, lambda x: x["paper_id"], "anchor audit"))
            <= {r["paper_id"] for r in core}, "Unknown anchor")
    audit = {"stages": stages, "quality": quality(core, broad),
             "selected_claims": dict(Counter(r["finding"] for r in anchor_reviews))}
    for command in [
        ["scripts/audit_assets.py"] + (["--verify-local"] if args.verify_local else []),
        ["scripts/audit_citation_snapshot.py"],
        ["propositions/H001-retracted-comparisons/analyze.py"],
        ["propositions/H005-cleaning-coverage/analyze.py"],
    ]:
        subprocess.run([sys.executable, "-B", "-X", "utf8", *command, "--check"],
                       check=True, cwd=PROJECT_ROOT)
    audit["assets"] = files()
    outputs = {"summary.json": json.dumps(audit, ensure_ascii=False, indent=2) + "\n",
               "lineage.csv": tabular(lineage), "inputs.sha256": checksums()}
    for name, text in outputs.items():
        path = OUT / name
        if args.check:
            require(path.read_text(encoding="utf-8") == text, f"Audit drift: {name}")
        else:
            path.write_text(text, encoding="utf-8", newline="\n")
    print("Project audit matched saved results." if args.check else "Updated docs/audit summary and lineage.")


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError, subprocess.CalledProcessError) as exc:
        raise SystemExit(f"Audit failed: {exc}")
