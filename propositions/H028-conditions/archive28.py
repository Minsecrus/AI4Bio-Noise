"""H028 public sources. No network access without --fetch."""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import time
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[1] / "data/raw/tier1_fulltext/H028"
DATA = HERE / "data"
RECORDS = HERE.parent / "H027-rare-states/data/records.csv"
GRAPH = "https://data.rcsb.org/graphql"
PAPER = ("https://storage.googleapis.com/deepmind-media/DeepMind.com/Blog/"
         "alphafold-kinome-mapping-the-internal-wiring-of-the-cell/"
         "Structure-based%20prediction%20of%20kinase%20signalling%20across%20evolution.pdf")
URLS = {
    "afk.pdf": PAPER,
    "coscientist2025.pdf": "https://arxiv.org/pdf/2502.18864v1",
    "coscientist2026.pdf": "https://arxiv.org/pdf/2502.18864v2",
    "kinome.html": "https://deepmind.google/blog/alphafold-kinome-mapping-the-internal-wiring-of-the-cell/",
    "activity.html": "https://antigravity.google/blog/exploring-enzyme-sequence-structure-space-with-gemini/",
    "figure-1-tm-scores.png": "https://antigravity.google/assets/image/blog/casp17-msa/figure-1-tm-scores.png",
    "report.html": "https://antigravity.google/blog/gemini-extends-protein-structure-prediction/",
    "announcement.html": "https://blog.google/innovation-and-ai/models-and-research/google-deepmind/gemini-4-accelerating-science/",
}
QUERY = """query ($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    exptl_crystal_grow { pH temp method }
    symmetry { Int_Tables_number }
    cell { length_a length_b length_c angle_alpha angle_beta angle_gamma }
    polymer_entities {
      rcsb_polymer_entity_container_identifiers { auth_asym_ids }
      entity_poly { pdbx_seq_one_letter_code_can }
    }
  }
}"""
CELL = ("length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma")


def digest(b):
    return hashlib.sha256(b).hexdigest()


def read(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def save(path, rows, check):
    buf = io.StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    if check:
        if path.read_text(encoding="utf-8") != buf.getvalue():
            raise ValueError(f"Mismatch in {path}")
    else:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(buf.getvalue(), encoding="utf-8", newline="")


def source(name, url, ids, fetch, manifest):
    path = RAW / name
    if fetch and not path.exists():
        req = urllib.request.Request(url, headers={"User-Agent": "AI4Bio-Noise-public-metadata/1.0"})
        if ids:
            req.add_header("Content-Type", "application/json")
            req.data = json.dumps({"query": QUERY, "variables": {"ids": ids}}).encode()
        for i in range(4):
            try:
                with urllib.request.urlopen(req, timeout=60) as stream:
                    b = stream.read()
                if ids and (json.loads(b).get("errors") or not json.loads(b).get("data", {}).get("entries")):
                    raise ValueError(b[:240])
                if name.endswith(".pdf") and not b.startswith(b"%PDF"):
                    raise ValueError("Invalid paper")
                if name.endswith(".png") and not b.startswith(b"\x89PNG"):
                    raise ValueError("Invalid figure")
                path.write_bytes(b)
                print(name, len(b), flush=True)
                break
            except (OSError, ValueError):
                if i == 3:
                    raise
                time.sleep(2**i)
    b = path.read_bytes()
    manifest.append(dict(file=name, sha256=digest(b), bytes=len(b), url=url, entry_ids=" ".join(ids)))
    return b


def construct(row, entry):
    seqs = set()
    for chain in row["chain"].split():
        hits = [e for e in entry["polymer_entities"]
                if chain in e["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]]
        if len(hits) != 1:
            return ""
        seq = "".join((hits[0]["entity_poly"]["pdbx_seq_one_letter_code_can"] or "").split()).upper()
        if not seq or set(seq) - set("ACDEFGHIKLMNPQRSTVWY"):
            return ""
        seqs.add(seq)
    return digest(seqs.pop().encode("ascii")) if len(seqs) == 1 else ""


def conditions(row, entry):
    grow = entry["exptl_crystal_grow"] or []
    g = grow[0] if len(grow) == 1 else {}
    method = " ".join((g.get("method") or "").upper().split())
    return dict(protein=row["protein"], pdb=row["pdb"], sequence_sha256=construct(row, entry),
                growth_records=len(grow), ph=g.get("pH"), kelvin=g.get("temp"),
                method="" if method in {"?", ".", "UNKNOWN"} else method,
                space_group=(entry.get("symmetry") or {}).get("Int_Tables_number"),
                **{k: (entry.get("cell") or {}).get(k) for k in CELL})


def rebuild(fetch=False, check=True):
    if fetch:
        RAW.mkdir(exist_ok=True, parents=True)
    records = read(RECORDS)
    manifest, entries = [], {}
    ids = sorted({row["pdb"] for row in records})
    for i in range(0, len(ids), 125):
        group = ids[i:i + 125]
        payload = json.loads(source(f"rcsb_{i // 125:02}.json", GRAPH, group, fetch, manifest))
        if payload.get("errors"):
            raise ValueError(payload["errors"])
        for item in payload["data"]["entries"]:
            key = item["rcsb_id"]
            if key not in group or key in entries:
                raise ValueError(key)
            entries[key] = item
    if set(ids) != set(entries):
        raise ValueError("Missing PDB records")
    for name, url in URLS.items():
        source(name, url, [], fetch, manifest)
    rows = [conditions(r, entries[r["pdb"]]) for r in records]
    save(DATA / "sources.csv", manifest, check)
    save(DATA / "conditions.csv", rows, check)
    print(f"Checked {len(manifest)} sources, {len(entries)} PDB IDs, {len(rows)} protein/entry combinations.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Download missing original inputs into the ignored cache.")
    parser.add_argument("--check", action="store_true", help="Verify the existing tables without overwriting.")
    args = parser.parse_args()
    rebuild(args.fetch, args.check)
