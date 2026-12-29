"""Fetch public RCSB metadata only on request. Retain accession IDs, not sequences."""
import argparse
from collections import Counter, defaultdict
import hashlib
import json
from pathlib import Path
import re
import runpy
import time
import unicodedata
import urllib.request

HERE = Path(__file__).resolve().parent
H28 = HERE.parent / "H028-conditions"
RAW = HERE.parents[1] / "data/raw/tier1_fulltext"
DATA = HERE / "data"
h = runpy.run_path(str(H28 / "analyze.py"))
read, save = h["read"], h["save"]
URL = "https://data.rcsb.org/graphql"
QUERY = """query ($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    audit_author {name}
    rcsb_primary_citation {rcsb_authors}
    polymer_entities {
      rcsb_polymer_entity_container_identifiers {
        auth_asym_ids
        reference_sequence_identifiers {database_name database_accession}
      }
      entity_poly {pdbx_seq_one_letter_code type}
    }
  }
}"""


def digest(data):
    return hashlib.sha256(data).hexdigest()


def cohort():
    new = read(H28 / "results/predictions.csv")
    keep = {r["protein"] for r in new}
    later = {(r["protein"], r["pdb"]) for r in new}
    return [r for r in read(h["src"]["RECORDS"]) if r["protein"] in keep and
            (r["released"][:4] <= "2021" or (r["protein"], r["pdb"]) in later)]


def sources(rows, fetch):
    ids = sorted({r["pdb"] for r in rows})
    entries, manifest = {}, []
    path = RAW / "H032" / "meta"
    if fetch:
        path.mkdir(exist_ok=True, parents=True)
    for i in range(0, len(ids), 80):
        batch = ids[i:i+80]
        file = path / f"records_{i//80:03}.json"
        if fetch and not file.exists():
            req = urllib.request.Request(URL, json.dumps({"query": QUERY, "variables": {"ids": batch}}).encode(),
                                         headers={"Content-Type": "application/json", "User-Agent": "AI4Bio-Noise/1.0"})
            for trial in range(5):
                try:
                    with urllib.request.urlopen(req, timeout=60) as response:
                        blob = response.read()
                    data = json.loads(blob)
                    if data.get("errors") or sorted(r["rcsb_id"] for r in data["data"]["entries"]) != batch:
                        raise ValueError(blob[:160])
                    file.write_bytes(blob)
                    print(file.name, len(blob), flush=True)
                    break
                except (OSError, ValueError):
                    if trial == 4:
                        raise
                    time.sleep(2**trial)
        raw = file.read_bytes()
        results = json.loads(raw)["data"]["entries"]
        if sorted(r["rcsb_id"] for r in results) != batch:
            raise ValueError(file)
        entries.update({r["rcsb_id"]: r for r in results})
        manifest.append(dict(file=file.name, sha256=digest(raw), bytes=len(raw), url=URL, ids=" ".join(batch)))
    return entries, manifest


def ligands():
    table = {}
    for s in read(h["src"]["RECORDS"].parent / "sources.csv"):
        if not re.fullmatch(r"klifs_\d+\.json", s["file"]):
            continue
        raw = (RAW / "H027" / s["file"]).read_bytes()
        if digest(raw) != s["sha256"]:
            raise ValueError(s["file"])
        for r in json.loads(raw):
            table[str(r["structure_ID"])] = r
    return table


def author_key(name):
    norm = unicodedata.normalize("NFKD", name).casefold()
    return "".join(c for c in norm if c.isalnum())


def profiles(rows, records, klifs):
    keys = {}
    out = []
    for r in rows:
        target = r["protein"]
        pdb = r["pdb"]
        e = records[pdb]
        people = {a["name"] for a in (e.get("audit_author") or [])}
        people.update((e.get("rcsb_primary_citation") or {}).get("rcsb_authors") or [])
        people = sorted({author_key(p) for p in people if p and author_key(p)})
        for p in people:
            keys.setdefault(p, str(len(keys) + 1))
        chains = set(r["chain"].split())
        partners, marks, seen = set(), set(), set()
        for entity in e["polymer_entities"]:
            meta = entity["rcsb_polymer_entity_container_identifiers"]
            codes = {ref["database_accession"] for ref in (meta["reference_sequence_identifiers"] or [])
                     if ref["database_name"] == "UniProt"}
            hit = chains.intersection(meta["auth_asym_ids"])
            polymer = entity["entity_poly"]
            if hit:
                seen.update(hit)
                tokens = re.findall(r"\((TPO|SEP|PTR)\)", polymer["pdbx_seq_one_letter_code"] or "")
                marks.add("+".join(sorted(tokens)) or "none")
            if target in codes or hit:
                codes.discard(target)
                partners.update(codes)
            else:
                partners.update(codes or {"unmapped-" + polymer["type"].replace(" ", "_")})
        if seen != chains:
            raise ValueError(pdb)
        ids = set()
        for key in r["klifs"].split():
            obs = klifs[key]
            if obs["pdb"].upper() != pdb or obs["chain"] not in chains:
                raise ValueError(key)
            ids.update(str(obs[k]) for k in ("ligand", "allosteric_ligand") if obs[k] and str(obs[k]) != "0")
        out.append(dict(protein=target, gene=r["gene"], pdb=pdb, partners="+".join(sorted(partners)) or "none",
                        phosphorylation=next(iter(marks)) if len(marks) == 1 else "",
                        ligands="+".join(sorted(ids)), authors=" ".join(keys[p] for p in people)))
    return out


def main(fetch=False, check=True):
    rows = cohort()
    records, manifest = sources(rows, fetch)
    table = profiles(rows, records, ligands())
    save(DATA / "sources.csv", manifest, check)
    save(DATA / "context.csv", table, check)
    print(len(manifest), "batches,", len(records), "entries,", len(table), "rows")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--fetch", action="store_true")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    main(args.fetch, args.check)
