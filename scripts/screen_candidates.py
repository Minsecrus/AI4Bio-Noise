"""Transparent, rule-audited screening of candidates into Tier 2 metadata table.

Reads `data/processed/candidates_verified.csv` (with deterministic Crossref + OpenAlex
status already populated) and produces:
  1. `data/processed/screening_decisions.csv` - full PRISMA audit log for every candidate.
  2. `data/tier2/tier2_metadata.csv` - curated broad-coverage Tier 2 landscape table
     containing deterministic verified metadata and controlled module/layer tags ONLY.

Python standard library only (3.10+).
"""

from __future__ import annotations

import argparse
import re
from collections import Counter
from pathlib import Path
from typing import Any

from common import (
    CONFIG_DIR,
    DATA_DIR,
    is_valid_doi,
    load_json,
    looks_like_non_peer_repository,
    looks_like_preprint,
    normalize_doi,
    normalize_title,
    read_csv_rows,
    write_csv_rows,
)

# Domain anchor regexes (at least one required for non-seed inclusion)
BIO_DOMAIN_RE = re.compile(
    r"\b(biolog\w*|biomed\w*|protein\w*|ligand\w*|docking|co-?folding|alphafold|boltz|"
    r"single-?cell|transcriptom\w*|genom\w*|proteom\w*|drug discovery|pharma\w*|clinical trial|"
    r"cancer|oncolog\w*|tumor|tumour|preclinical|organoid\w*|pathology|histopatholog\w*|"
    r"chembl|pubchem|pdb\b|adme\w*|bioassay|cell painting|molecular|biomolecul\w*|wet lab|"
    r"virtual cell|perturbation|gene expression|drug-target)\b",
    re.IGNORECASE,
)

META_INTEGRITY_RE = re.compile(
    r"\b(paper mill\w*|retract\w*|image duplication|western blot|research misconduct|"
    r"scientific fraud|questionable research practice\w*|publication bias|file-?drawer|"
    r"registered report\w*|research integrity|fabricated reference\w*|systematic review\w*|"
    r"evidence synthesis|metascience|scientific literature|scholarly publishing|"
    r"reproducibility crisis|peer review|open access policy|data sharing policy|"
    r"nih public access|fda\b|model collapse)\b",
    re.IGNORECASE,
)

# Explicit off-topic exclusion regexes (title-focused)
OFFTOPIC_TITLE_RE = re.compile(
    r"(?:^(?:retracted\s*:|(?:retraction|statement of retraction|retraction notice|retraction note|withdrawn|erratum|corrigendum|author correction)\b)|"
    r"\b(?:battery|batteries|solar cell|photovoltaic|concrete|asphalt|pavement|traffic|"
    r"construction|bim\b|autonomous driving|unmanned aerial|uav\b|5g\b|6g\b|wireless network|antenna|"
    r"stock market|cryptocurrency|bitcoin|blockchain|supply chain|wind turbine|"
    r"power grid|smart grid|seismic|earthquake|soil erosion|crop yield|irrigation|"
    r"case report|nursing student\w*|dental implant|orthodontic|arthroplasty|"
    r"fracture fixation|cesarean|obstetric|covid-19 vaccine hesitancy|"
    r"blood flow|arterial|tube flow|droplet|lens-free imaging|cardiovascular flow|hemodynamic|"
    r"equine|piroplasmosis|veterinary|livestock|poultry|aquaculture|"
    r"workforce reductions at the fda|erratum:|corrigendum:|author correction:)\b)",
    re.IGNORECASE,
)

# Module-specific topic patterns (each returns weighted hits)
MODULE_RULES: dict[str, tuple[re.Pattern[str], re.Pattern[str]]] = {
    "Q1-Protein": (
        re.compile(
            r"\b(protein structure|protein-protein interaction|co-?folding|alphafold|boltz|"
            r"posebusters|molecular docking|binding affinity|ligand binding|protein folding)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(leakage|negative sample\w*|non-interacting|generaliz\w*|physical\w* valid|"
            r"benchmark|conformation\w*|steric|clash|memoriz\w*|out-of-distribution|homolog\w*)\b",
            re.IGNORECASE,
        ),
    ),
    "Q1-SingleCell": (
        re.compile(
            r"\b(single-?cell|scrna|perturbation|virtual cell|perturb-seq|tahoe-100m|"
            r"transcriptom\w* foundation model)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(linear baseline|batch effect|zero-?shot|benchmark|limitation\w*|causal|"
            r"counterfactual|generaliz\w*|noise|dropout|evaluat\w*)\b",
            re.IGNORECASE,
        ),
    ),
    "Q1-CancerPreclinical": (
        re.compile(
            r"\b(cancer|oncolog\w*|preclinical|tumor|tumour|cell line\w*|pathology|"
            r"histopatholog\w*|whole-?slide|drug sensitivity|organoid\w*)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(reproducib\w*|replicab\w*|leakage|confound\w*|scanner|site-specific|"
            r"hospital|artifact\w*|paper mill|proxy|translat\w*|bias)\b",
            re.IGNORECASE,
        ),
    ),
    "Q1-ClinicalDrug": (
        re.compile(
            r"\b(drug discovery|clinical trial\w*|phase ii|phase 2|adme\w*|pharmacokinetic\w*|"
            r"clinical translation|ai-discovered drug\w*|drug development|dili\b|toxicity prediction)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(failure|success rate|negative data|proprietary|biomarker|translat\w*|"
            r"attrition|clinical impact|bias|noise|combining ic50|applicability domain)\b",
            re.IGNORECASE,
        ),
    ),
    "Q2-Quantification": (
        re.compile(
            r"\b(paper mill\w*|retract\w*|image duplication|research misconduct|scientific fraud|"
            r"questionable research practice\w*|publication bias|file-?drawer|fabricated reference\w*|"
            r"source data|tortured phrase\w*|imagetwin)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(prevalence|rate\w*|survey|screen\w*|detect\w*|audit|meta-analysis|"
            r"doubling|growth|biomedical|cancer|pubmed|journal\w*)\b",
            re.IGNORECASE,
        ),
    ),
    "Q3-Matrix": (
        re.compile(
            r"\b(positive-?unlabeled|pu learning|nnpu|confident learning|cleanlab|"
            r"noisy label\w*|label noise|physics-informed.*(?:drug|protein|molecular|docking|fold|biolog)|"
            r"knowledge graph consistency|model collapse|recursively generated|synthetic data contamination)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(class prior|anchor|denois\w*|robust\w*|drug-target|biomed\w*|biolog\w*|"
            r"molecular|protein|degrad\w*|bound\w*|fail\w*|limitation\w*)\b",
            re.IGNORECASE,
        ),
    ),
    "Q3-RawDatabases": (
        re.compile(
            r"\b(chembl|pubchem|protein data bank|\bpdb\b|cell painting|jump-cp|"
            r"federated learning|melloddy|openadmet|fair data|raw data repositor\w*|"
            r"bioassay|single-cell atlas|tahoe-100m|sra\b|pride\b)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(bias|noise|missing|negative|metadata|standard\w*|public|proprietary|"
            r"benchmark|quality|harmoniz\w*|coverage|sharing)\b",
            re.IGNORECASE,
        ),
    ),
    "Q3-ClosedLoop": (
        re.compile(
            r"\b(self-?driving lab\w*|closed-?loop|lab-in-the-loop|automated lab\w*|"
            r"cloud lab\w*|dmta\b|robotic\w*.*experiment\w*|autonomous lab\w*|"
            r"active learning.*experiment\w*|autodna)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(biolog\w*|chemistry|drug|molecular|protein|synthesis|wet lab|"
            r"assay|validat\w*|discovery|screening|workflow|limitation\w*)\b",
            re.IGNORECASE,
        ),
    ),
    "Q4-Policy": (
        re.compile(
            r"\b(registered report\w*|nih public access|fda\b.*artificial intelligence|"
            r"good ai practice|data management and sharing|research integrity|"
            r"data provenance|negative result\w*|null result\w*|专项整治|撤稿论文|"
            r"governance|regulatory decision-making)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(policy|policies|guidance|reform|incentive\w*|publishing|journal\w*|"
            r"sharing|transparency|credibility|context of use|enforcement|compliance)\b",
            re.IGNORECASE,
        ),
    ),
    "Meta-ReviewBench": (
        re.compile(
            r"\b((?:llm|large language model|ai|agentic|automated).*(?:systematic review|evidence synthesis|literature review)|"
            r"(?:systematic review|evidence synthesis|literature review).*(?:llm|large language model|ai|agentic|automated)|"
            r"deep research|research agent\w*|scifact|claim verification|citation recommendation)\b",
            re.IGNORECASE,
        ),
        re.compile(
            r"\b(llm\w*|large language model\w*|agentic|retract\w*|groundedness|"
            r"faithfulness|hallucinat\w*|benchmark|prisma|screening|accuracy|bias)\b",
            re.IGNORECASE,
        ),
    ),
}

# Explicit curation map for flagship seeds (ensures crisp module_tags & q1_layer)
SEED_METADATA_OVERRIDES: dict[str, tuple[str, str, str]] = {
    "10.64898/2026.09.30.755672": ("Q1-Protein;Q3-Matrix", "L3_incentive_pollution", "preprint"),
    "10.1038/s41592-025-02772-6": ("Q1-SingleCell", "mixed", "peer_reviewed"),
    "10.7554/elife.71601": ("Q1-CancerPreclinical;Q2-Quantification", "mixed", "peer_reviewed"),
    "10.1038/s41573-026-01496-2": ("Q1-ClinicalDrug;Q1-Protein;Q3-RawDatabases;Q4-Policy", "mixed", "peer_reviewed"),
    "10.1073/pnas.1212247109": ("Q2-Quantification", "L3_incentive_pollution", "peer_reviewed"),
    "10.1136/bmj-2025-087581": ("Q1-CancerPreclinical;Q2-Quantification;Q3-Matrix", "L3_incentive_pollution", "peer_reviewed"),
    "10.1073/pnas.2420092122": ("Q2-Quantification", "L3_incentive_pollution", "peer_reviewed"),
    "10.1038/s41586-024-07566-y": ("Q3-Matrix", "L3_incentive_pollution", "peer_reviewed"),
    "10.18653/2026.findings-emnlp.2070": ("Meta-ReviewBench;Q2-Quantification", "L3_incentive_pollution", "peer_reviewed"),
    "10.1128/mbio.00809-16": ("Q2-Quantification", "L3_incentive_pollution", "peer_reviewed"),
    "10.1371/journal.pone.0263023": ("Q2-Quantification", "L3_incentive_pollution", "peer_reviewed"),
    "10.1177/25152459211007467": ("Q4-Policy;Q2-Quantification", "L3_incentive_pollution", "peer_reviewed"),
    "10.1186/s13059-025-03574-x": ("Q1-SingleCell", "L2_observation_proxy", "peer_reviewed"),
    "10.1016/j.cell.2026.08.035": ("Q1-SingleCell;Q3-RawDatabases", "L2_observation_proxy", "peer_reviewed"),
    "10.1613/jair.1.12125": ("Q3-Matrix", "NA", "peer_reviewed"),
    "10.48550/arxiv.1703.00593": ("Q3-Matrix", "NA", "peer_reviewed"),
    "10.64898/2026.07.30.26359375": ("Meta-ReviewBench", "NA", "preprint"),
    "10.52202/087202-0026": ("Meta-ReviewBench", "NA", "peer_reviewed"),
    "10.1126/science.860134": ("Intro-Metaphor", "L1_natural_complexity", "peer_reviewed"),
    "10.1016/s1535-6108(02)00133-2": ("Intro-Metaphor", "L2_observation_proxy", "peer_reviewed"),
    "10.1039/d3sc04185a": ("Q1-Protein;Q3-Matrix", "L1_natural_complexity", "peer_reviewed"),
    "10.1038/s41586-024-07487-w": ("Q1-Protein;Q3-RawDatabases", "L1_natural_complexity", "peer_reviewed"),
    "10.1101/2025.06.14.659707": ("Q1-Protein", "L1_natural_complexity", "preprint"),
    "10.1038/s41467-025-63947-5": ("Q1-Protein;Q3-Matrix", "mixed", "peer_reviewed"),
    "10.1016/j.patter.2023.100804": ("Q1-CancerPreclinical;Q2-Quantification", "L3_incentive_pollution", "peer_reviewed"),
    "10.1016/j.drudis.2024.104009": ("Q1-ClinicalDrug", "L1_natural_complexity", "peer_reviewed"),
    "10.1038/s41591-025-03743-2": ("Q1-ClinicalDrug", "L1_natural_complexity", "peer_reviewed"),
    "10.1016/j.cell.2025.06.008": ("Q1-SingleCell", "mixed", "peer_reviewed"),
    "10.1021/acs.jcim.4c00049": ("Q1-ClinicalDrug;Q3-RawDatabases", "L2_observation_proxy", "peer_reviewed"),
    "10.1371/journal.pone.0005738": ("Q2-Quantification", "L3_incentive_pollution", "peer_reviewed"),
    "10.1007/s11948-021-00314-9": ("Q2-Quantification", "L3_incentive_pollution", "peer_reviewed"),
    "10.1128/mbio.01990-25": ("Q2-Quantification;Q3-Matrix", "L3_incentive_pollution", "peer_reviewed"),
    "10.1021/acs.jcim.3c00799": ("Q3-RawDatabases;Q4-Policy", "L3_incentive_pollution", "peer_reviewed"),
    "10.1093/bioinformatics/btag712": ("Q3-Matrix", "NA", "peer_reviewed"),
    "10.1007/s10994-020-05877-5": ("Q3-Matrix", "NA", "peer_reviewed"),
    "10.11124/jbies-25-00480": ("Meta-ReviewBench;Q4-Policy", "NA", "peer_reviewed"),
    "10.18653/v1/2022.findings-emnlp.347": ("Meta-ReviewBench;Q3-Matrix", "NA", "peer_reviewed"),
}


def infer_source_type(row: dict[str, str]) -> str:
    sources = row.get("sources", "")
    doi = normalize_doi(row.get("doi"))
    url = row.get("url", "")
    title = row.get("title", "").lower()
    if "seed:seed_policy" in sources:
        return "policy_document"
    if "anthropic.com" in url.lower() or "claude conjectures" in title:
        return "industry_benchmark"
    if "laputan.org/mud" in url.lower():
        return "peer_reviewed"
    # DOI takes precedence over URL/source when a paper has a published journal DOI
    if is_valid_doi(doi):
        if looks_like_preprint(doi, ""):
            return "preprint"
        if looks_like_non_peer_repository(doi, url):
            return "independent_audit"
        return "peer_reviewed"
    if "arxiv" in sources or looks_like_preprint("", url):
        return "preprint"
    return "independent_audit"


def infer_q1_layer(text: str, modules: list[str]) -> str:
    if not any(m.startswith("Q1-") or m in {"Q2-Quantification", "Intro-Metaphor"} for m in modules):
        return "NA"
    l1 = bool(re.search(r"\b(complexity|conformation\w*|flexible|emergent|cross-scale|chemical space|alloster\w*|pathway redundancy|phase ii)\b", text, re.I))
    l2 = bool(re.search(r"\b(batch effect|proxy|cell line|in vitro|organoid|scanner|device|measurement noise|destructive|conditional|sampling|assay variability|combining ic50)\b", text, re.I))
    l3 = bool(re.search(r"\b(leakage|paper mill|retract\w*|misconduct|fraud|publication bias|file-?drawer|qrp|sota-chasing|duplication|proprietary|fabricated)\b", text, re.I))
    hits = sum([l1, l2, l3])
    if hits >= 2:
        return "mixed"
    if l3:
        return "L3_incentive_pollution"
    if l2:
        return "L2_observation_proxy"
    if l1:
        return "L1_natural_complexity"
    return "NA"


def score_candidate(row: dict[str, str]) -> dict[str, Any]:
    doi = normalize_doi(row.get("doi"))
    url = row.get("url", "")
    sources = row.get("sources", "")
    title = row.get("title", "")
    abstract = row.get("abstract", "")
    full_text = f"{title}\n{abstract}"
    is_seed = "seed:" in sources

    if is_seed:
        if doi in SEED_METADATA_OVERRIDES:
            mtags, layer, stype = SEED_METADATA_OVERRIDES[doi]
        elif "seed_policy" in sources:
            mtags, layer, stype = "Q4-Policy", "NA", "policy_document"
        elif "anthropic.com" in url.lower():
            mtags, layer, stype = "Intro-Metaphor;Q3-RawDatabases;Q3-ClosedLoop;Q4-Policy", "mixed", "industry_benchmark"
        elif "laputan.org/mud" in url.lower():
            mtags, layer, stype = "Intro-Metaphor", "L1_natural_complexity", "peer_reviewed"
        else:
            mtags, layer, stype = "Q4-Policy", "NA", infer_source_type(row)
        return {
            "decision": "include",
            "score": 100.0,
            "module_tags": mtags,
            "q1_layer": layer,
            "source_type": stype,
            "tier1_promoted": "N",
            "reason": "flagship_seed_anchor",
        }

    # Filter out ALL-CAPS non-peer-reviewed unverified uploads (including Zenodo/preprint deposits)
    letters = [c for c in title if c.isalpha()]
    inferred_st = infer_source_type(row)
    if len(letters) > 30 and sum(c.isupper() for c in letters) / len(letters) > 0.85 and inferred_st != "peer_reviewed":
        return {
            "decision": "exclude",
            "score": -5.0,
            "module_tags": "",
            "q1_layer": "NA",
            "source_type": inferred_st,
            "tier1_promoted": "N",
            "reason": "excluded_unverified_allcaps_upload",
        }

    if OFFTOPIC_TITLE_RE.search(title):
        return {
            "decision": "exclude",
            "score": -10.0,
            "module_tags": "",
            "q1_layer": "NA",
            "source_type": infer_source_type(row),
            "tier1_promoted": "N",
            "reason": "excluded_offtopic_title_domain",
        }

    has_bio = bool(BIO_DOMAIN_RE.search(full_text))
    has_meta = bool(META_INTEGRITY_RE.search(full_text))
    if not has_bio and not has_meta:
        return {
            "decision": "exclude",
            "score": 0.0,
            "module_tags": "",
            "q1_layer": "NA",
            "source_type": infer_source_type(row),
            "tier1_promoted": "N",
            "reason": "excluded_no_bio_or_metascience_anchor",
        }

    matched_modules: list[tuple[str, float]] = []
    for mod, (pat_a, pat_b) in MODULE_RULES.items():
        ta = len(pat_a.findall(title))
        tb = len(pat_b.findall(title))
        aa = len(pat_a.findall(abstract))
        ab = len(pat_b.findall(abstract))
        if (ta + aa) > 0 and (tb + ab) > 0:
            # Strong score when both topic + mechanism/boundary terms appear
            s = min(ta, 3) * 3.0 + min(tb, 3) * 2.0 + min(aa, 4) * 1.0 + min(ab, 4) * 0.75
            if ta > 0:
                s += 1.5
            matched_modules.append((mod, s))
        elif ta > 0 and mod in {"Q2-Quantification", "Q3-ClosedLoop", "Meta-ReviewBench"}:
            # Explicit title hit on paper mill/retraction/self-driving lab/systematic review
            matched_modules.append((mod, 3.5 + min(aa, 3) * 0.5))

    if not matched_modules:
        return {
            "decision": "exclude",
            "score": 1.0,
            "module_tags": "",
            "q1_layer": "NA",
            "source_type": infer_source_type(row),
            "tier1_promoted": "N",
            "reason": "excluded_missing_mechanism_or_boundary_pair",
        }

    matched_modules.sort(key=lambda x: x[1], reverse=True)
    top_score = matched_modules[0][1]
    chosen_mods = [m for m, s in matched_modules[:3] if s >= 3.5]

    # Guard against pure non-bio CS papers sneaking into Q3-Matrix / Meta-ReviewBench
    if not has_bio and chosen_mods == ["Q3-Matrix"]:
        # Allow pure ML label-noise / PU / model collapse only if high-signal & title-matched
        if not re.search(r"\b(positive-?unlabeled|confident learning|model collapse|noisy label)\b", title, re.I):
            return {
                "decision": "exclude",
                "score": top_score,
                "module_tags": "",
                "q1_layer": "NA",
                "source_type": infer_source_type(row),
                "tier1_promoted": "N",
                "reason": "excluded_non_bio_generic_ml",
            }

    if top_score < 5.0 or not chosen_mods:
        return {
            "decision": "exclude",
            "score": round(top_score, 2),
            "module_tags": ";".join(m for m, _ in matched_modules[:2]),
            "q1_layer": "NA",
            "source_type": infer_source_type(row),
            "tier1_promoted": "N",
            "reason": "excluded_below_relevance_threshold",
        }

    layer = infer_q1_layer(full_text, chosen_mods)
    return {
        "decision": "include",
        "score": round(top_score, 2),
        "module_tags": ";".join(chosen_mods),
        "q1_layer": layer,
        "source_type": infer_source_type(row),
        "tier1_promoted": "N",
        "reason": f"included_score={top_score:.1f}",
    }


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Screen verified candidates into Tier 2 metadata table with PRISMA log."
    )
    parser.add_argument(
        "--input", type=Path, default=DATA_DIR / "processed" / "candidates_verified.csv"
    )
    parser.add_argument(
        "--out-tier2", type=Path, default=DATA_DIR / "tier2" / "tier2_metadata.csv"
    )
    parser.add_argument(
        "--out-log", type=Path, default=DATA_DIR / "processed" / "screening_decisions.csv"
    )
    parser.add_argument(
        "--tier1", type=Path, default=DATA_DIR / "tier1" / "tier1_extraction.csv",
        help="Optional Tier 1 CSV used to deterministically sync tier1_promoted flags",
    )
    parser.add_argument("--max-tier2", type=int, default=190, help="Cap Tier 2 size (SOP 120-200)")
    parser.add_argument("--min-score", type=float, default=5.0, help="Minimum score for non-seeds")
    parser.add_argument("--dry-run", action="store_true", help="Print stats without writing files")
    args = parser.parse_args()

    tax = load_json(CONFIG_DIR / "taxonomy.json")
    valid_modules = set(tax["module_tags"])
    _, rows = read_csv_rows(args.input)

    # Load actual Tier 1 DOIs & normalized titles for exact promotion sync
    t1_dois: set[str] = set()
    t1_titles: set[str] = set()
    if args.tier1 and args.tier1.exists():
        _, t1_rows = read_csv_rows(args.tier1)
        for tr in t1_rows:
            d = normalize_doi(tr.get("doi"))
            if d:
                t1_dois.add(d)
            nt = normalize_title(tr.get("title"))
            if nt:
                t1_titles.add(nt)

    scored: list[tuple[dict[str, str], dict[str, Any]]] = []
    for r in rows:
        res = score_candidate(r)
        if res["decision"] == "include" and res["score"] < 100.0 and res["score"] < args.min_score:
            res["decision"] = "exclude"
            res["reason"] = "excluded_below_min_score"
        scored.append((r, res))

    # Cross-year title deduplication among included candidates (keep seed > peer_reviewed > preprint)
    priority_rank = {"policy_document": 4, "peer_reviewed": 3, "industry_benchmark": 2, "independent_audit": 1, "preprint": 0}
    best_by_title: dict[str, int] = {}
    for idx_s, (r, res) in enumerate(scored):
        if res["decision"] != "include":
            continue
        nt = normalize_title(r.get("title"))
        if len(nt) < 25:
            continue
        if nt not in best_by_title:
            best_by_title[nt] = idx_s
        else:
            prev_idx = best_by_title[nt]
            pr, pres = scored[prev_idx]
            cur_key = (1 if res["score"] >= 100.0 else 0, priority_rank.get(res["source_type"], 0), int(r.get("cited_by_count") or 0), r.get("year", ""))
            prv_key = (1 if pres["score"] >= 100.0 else 0, priority_rank.get(pres["source_type"], 0), int(pr.get("cited_by_count") or 0), pr.get("year", ""))
            if cur_key > prv_key:
                pres["decision"] = "exclude"
                pres["reason"] = "excluded_duplicate_preprint_or_version"
                best_by_title[nt] = idx_s
            else:
                res["decision"] = "exclude"
                res["reason"] = "excluded_duplicate_preprint_or_version"

    # Separate seeds vs non-seed includes and enforce cap cleanly by score + citation impact
    included_seeds = [(r, res) for r, res in scored if res["decision"] == "include" and res["score"] >= 100.0]
    included_other = [(r, res) for r, res in scored if res["decision"] == "include" and res["score"] < 100.0]
    included_other.sort(
        key=lambda x: (x[1]["score"], int(x[0].get("cited_by_count") or 0), x[0].get("year", "")),
        reverse=True,
    )

    non_seed_cap = max(0, args.max_tier2 - len(included_seeds))
    kept_other = included_other[:non_seed_cap]
    overflow_other = included_other[non_seed_cap:]
    for _, res in overflow_other:
        res["decision"] = "exclude"
        res["reason"] = "excluded_tier2_cap_rank"

    final_includes = included_seeds + kept_other

    # Deterministically sync tier1_promoted against actual Tier 1 CSV
    for r, res in final_includes:
        d = normalize_doi(r.get("doi"))
        nt = normalize_title(r.get("title"))
        res["tier1_promoted"] = "Y" if ((d and d in t1_dois) or (nt and nt in t1_titles)) else "N"

    # Validate module tags against taxonomy
    for _, res in final_includes:
        for tag in res["module_tags"].split(";"):
            if tag and tag not in valid_modules:
                raise ValueError(f"Invalid module_tag generated: {tag}")

    # Build screening log (all rows) and Tier 2 CSV
    log_rows = []
    reason_counts = Counter()
    for r, res in scored:
        reason_counts[res["reason"] if res["decision"] == "exclude" else "included"] += 1
        log_rows.append(
            {
                "candidate_id": r.get("candidate_id", ""),
                "decision": res["decision"],
                "score": str(res["score"]),
                "module_tags": res["module_tags"],
                "q1_layer": res["q1_layer"],
                "reason": res["reason"],
                "year": r.get("year", ""),
                "doi": r.get("doi", ""),
                "title": r.get("title", ""),
            }
        )

    tier2_rows = []
    mod_counts = Counter()
    year_counts = Counter()
    status_counts = Counter()
    for idx, (r, res) in enumerate(final_includes, start=1):
        for t in res["module_tags"].split(";"):
            if t:
                mod_counts[t] += 1
        year_counts[r.get("year", "")] += 1
        status_counts[r.get("verification_status", "")] += 1
        tier2_rows.append(
            {
                "paper_id": f"P{idx:03d}",
                "query_group": r.get("query_groups", ""),
                "first_author": r.get("first_author", ""),
                "year": r.get("year", ""),
                "title": r.get("title", ""),
                "doi": r.get("doi", ""),
                "url": r.get("url", ""),
                "source_type": res["source_type"],
                "module_tags": res["module_tags"],
                "q1_layer": res["q1_layer"],
                "verification_status": r.get("verification_status", "pending"),
                "verified_date": r.get("verified_date", ""),
                "rw_nature": r.get("rw_nature", ""),
                "rw_reason": r.get("rw_reason", ""),
                "oa_is_retracted": r.get("oa_is_retracted", ""),
                "oa_is_pulled": r.get("oa_is_pulled", ""),
                "cited_by_count": r.get("cited_by_count", ""),
                "tier1_promoted": res["tier1_promoted"],
                "screening_note": res["reason"],
            }
        )

    print(f"[SCREEN] Total={len(rows)} -> Included Tier 2={len(tier2_rows)} (Seeds={len(included_seeds)}, Screened={len(kept_other)}, Overflow={len(overflow_other)})")
    print(f"  Decisions: {dict(reason_counts)}")
    print(f"  Modules  : {dict(mod_counts.most_common())}")
    print(f"  Statuses : {dict(status_counts)}")

    if not args.dry_run:
        write_csv_rows(
            args.out_log,
            ["candidate_id", "decision", "score", "module_tags", "q1_layer", "reason", "year", "doi", "title"],
            log_rows,
        )
        write_csv_rows(
            args.out_tier2,
            [
                "paper_id", "query_group", "first_author", "year", "title", "doi", "url",
                "source_type", "module_tags", "q1_layer", "verification_status", "verified_date",
                "rw_nature", "rw_reason", "oa_is_retracted", "oa_is_pulled", "cited_by_count",
                "tier1_promoted", "screening_note",
            ],
            tier2_rows,
        )
        print(f"  -> {args.out_tier2}")
        print(f"  -> {args.out_log}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
