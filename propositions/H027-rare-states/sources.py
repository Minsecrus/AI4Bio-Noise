"""Retrieve public tables and archive metadata. The network is only used with --fetch."""
from __future__ import annotations

import csv
import hashlib
import json
import re
import time
import urllib.request
import xml.etree.ElementTree as ET
import zipfile
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[1] / "data/raw/tier1_fulltext/H027"
GIT = ("https://raw.githubusercontent.com/Harmonic-Discovery/AF2-kinase-conformational-landscape/"
       "3820e80f0dcbc3795054164d26fabe33d8a04a87/inputs/")
KLIFS = "https://klifs.net/api_v2/"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
GRAPH = "https://data.rcsb.org/graphql"
S1 = "m-11-00938-sup2.xlsx"
PAIRS = "41467_2024_51801_MOESM4_ESM.xlsx"
URLS = {
    "human.json": KLIFS + "kinase_names?species=Human",
    **{name: GIT + name for name in ("AF_metadata.csv", "alphafold_predictions.csv", "PDB_predictions.csv")},
    **{f"PMC{n}.1.xml": f"{PMC}PMC{n}.1/PMC{n}.1.xml" for n in (10541651, 11344769, 11533997)},
    S1: PMC + "PMC11533997.1/" + S1,
    PAIRS: PMC + "PMC11344769.1/" + PAIRS,
}
QUERY = """query ($ids: [String!]!) {
  entries(entry_ids: $ids) {
    rcsb_id
    rcsb_accession_info { initial_release_date }
    rcsb_entry_info { resolution_combined }
    exptl { method }
    rcsb_primary_citation { pdbx_database_id_DOI pdbx_database_id_PubMed }
    polymer_entities {
      rcsb_polymer_entity_container_identifiers {
        auth_asym_ids reference_sequence_identifiers { database_name database_accession }
      }
      rcsb_polymer_entity { pdbx_mutation }
    }
  }
}"""


def batches(values, n):
    for start in range(0, len(values), n):
        yield values[start:start + n]


def source(name, url, manifest, fetch, ids=None, query=QUERY):
    p = RAW / name
    if not p.exists() and fetch:
        if name == S1 and (old := RAW.parent / "pdb_revision_pilot" / S1).exists():
            p.write_bytes(old.read_bytes())
        else:
            req = urllib.request.Request(url)
            if ids:
                req.add_header("Content-Type", "application/json")
                req.data = json.dumps({"query": query, "variables": {"ids": ids}}).encode()
            for attempt in range(4):
                try:
                    with urllib.request.urlopen(req, timeout=75) as response:
                        body = response.read()
                    if name.endswith(".json"):
                        obj = json.loads(body)
                        if ids and (obj.get("errors") or obj.get("data", {}).get("entries") is None):
                            raise ValueError(str(obj)[:250])
                        if not ids and not isinstance(obj, list):
                            raise ValueError(str(obj)[:250])
                    p.write_bytes(body)
                    break
                except (OSError, ValueError):
                    if attempt == 3:
                        raise
                    time.sleep(2 ** attempt)
    body = p.read_bytes()
    manifest.append(dict(file=name, sha256=hashlib.sha256(body).hexdigest(), bytes=len(body),
                         url=url, entry_ids=" ".join(ids or [])))
    return body


def acquire(fetch):
    RAW.mkdir(exist_ok=True, parents=True)
    manifest = []
    for name, url in URLS.items():
        source(name, url, manifest, fetch)
    human = json.loads((RAW / "human.json").read_bytes())
    keys = sorted(int(row["kinase_ID"]) for row in human)
    if len(keys) != len(set(keys)) or any(row["species"] != "Human" for row in human):
        raise ValueError("KLIFS human index changed")
    records = []
    for n, group in enumerate(batches(keys, 35)):
        url = KLIFS + "structures_list?kinase_ID=" + ",".join(map(str, group))
        data = json.loads(source(f"klifs_{n:02}.json", url, manifest, fetch))
        if any(int(row["kinase_ID"]) not in group or row["species"] != "Human" for row in data):
            raise ValueError(url)
        records.extend(data)
    if len(records) != len({row["structure_ID"] for row in records}):
        raise ValueError("Repeated KLIFS record")
    entries = {}
    pdbs = sorted({row["pdb"].upper() for row in records})
    if fetch:
        print(f"KLIFS rows {len(records)}, PDB IDs {len(pdbs)}", flush=True)
    for n, group in enumerate(batches(pdbs, 150)):
        data = json.loads(source(f"rcsb_{n:03}.json", GRAPH, manifest, fetch, group))
        for entry in data["data"]["entries"]:
            if entry is None:
                continue
            key = entry["rcsb_id"]
            if key not in group or key in entries:
                raise ValueError(key)
            entries[key] = entry
    if fetch:
        print(f"RCSB entries {len(entries)}", flush=True)
    return manifest, human, records, entries


def read_csv(name):
    with (RAW / name).open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def primary(entry):
    cit = entry.get("rcsb_primary_citation") or {}
    return (cit.get("pdbx_database_id_DOI") or "").strip().lower(), cit.get("pdbx_database_id_PubMed")


def map_chain(entry, chain, acc):
    hits = []
    for entity in entry.get("polymer_entities") or []:
        ids = entity["rcsb_polymer_entity_container_identifiers"]
        if chain in ids["auth_asym_ids"]:
            refs = {r["database_accession"] for r in ids["reference_sequence_identifiers"] or []
                    if r["database_name"] == "UniProt"}
            hits.append((refs, bool(entity["rcsb_polymer_entity"]["pdbx_mutation"])))
    return hits[0][1] if len(hits) == 1 and hits[0][0] == {acc} else None


def kinase_tables(human, records, entries):
    """Keep one row per protein/entry after excluding mixed experimental states."""
    humans = {r["Entry"] for r in read_csv("AF_metadata.csv") if r["Organism"] == "Homo sapiens (Human)"}
    models = {}
    for row in read_csv("alphafold_predictions.csv"):
        acc = re.fullmatch(r"AF-([^-]+)-F1-model_v2", row["pdb_id"]).group(1)
        if acc in humans and row["Class"] in ("cidi", "codi", "cido", "codo"):
            if acc in models:
                raise ValueError(acc)
            models[acc] = row["Class"]
    comparator = {}
    for row in read_csv("PDB_predictions.csv"):
        code, ch = row["pdb_id"].split("_")
        comparator[code.upper(), ch] = row["Class"]
    kinase = {int(r["kinase_ID"]): r for r in human}
    counts = Counter(r["accession"] for r in human)
    aliases = {}
    for entry in entries.values():
        doi, pmid = primary(entry)
        if doi and pmid and aliases.setdefault(pmid, doi) != doi:
            raise ValueError("Conflicting primary references")
    if len(set(aliases.values())) != len(aliases):
        raise ValueError("Multiple PMIDs per DOI")
    excluded = Counter()
    groups = defaultdict(list)
    for row in records:
        meta = kinase[int(row["kinase_ID"])]
        acc, pdb, chain = meta["accession"], row["pdb"].upper(), row["chain"]
        if acc not in models or counts[acc] != 1:
            excluded["no_single_model_or_kinase"] += 1
            continue
        if row["curation_flag"] is not False or not {row["aC_helix"], row["DFG"]} <= {"in", "out"}:
            excluded["curation_or_state"] += 1
            continue
        if pdb not in entries:
            excluded["missing_entry"] += 1
            continue
        entry = entries[pdb]
        res = entry["rcsb_entry_info"]["resolution_combined"] or []
        if ({m["method"] for m in entry["exptl"]} != {"X-RAY DIFFRACTION"}
                or len(res) != 1 or not 0 < res[0] <= 2.5):
            excluded["method_or_resolution"] += 1
            continue
        doi, pmid = primary(entry)
        if not (doi or pmid):
            excluded["no_reference"] += 1
            continue
        mutated = map_chain(entry, chain, acc)
        if mutated is None:
            excluded["chain_identity"] += 1
            continue
        state = "c" + row["aC_helix"][0] + "d" + row["DFG"][0]
        groups[acc, pdb].append(dict(
            protein=acc, gene=meta["gene_name"], kinase=meta["kinase_ID"], model=models[acc],
            pdb=pdb, released=entry["rcsb_accession_info"]["initial_release_date"][:10],
            paper=doi or aliases.get(pmid, f"PMID:{pmid}"), state=state, resolution=res[0],
            mutation=int(mutated), chain=chain, klifs=row["structure_ID"],
            other=comparator.get((pdb, chain), ""), quality=row["quality_score"]))
    kept, mixed = [], 0
    for key, items in sorted(groups.items()):
        if len({r["state"] for r in items}) != 1:
            mixed += 1
            excluded["mixed_entry"] += len(items)
            continue
        base = items[0]
        other = {r["chain"]: r["other"] for r in items if r["other"]}
        kept.append({**base, "mutation": max(r["mutation"] for r in items),
                     "chain": " ".join(sorted({r["chain"] for r in items})),
                     "klifs": " ".join(sorted(str(r["klifs"]) for r in items)),
                     "other": " ".join(f"{ch}={s}" for ch, s in sorted(other.items())),
                     "quality": min(r["quality"] for r in items)})
    retained = sum(len(r["klifs"].split()) for r in kept)
    if retained + sum(excluded.values()) != len(records):
        raise ValueError("KLIFS counts do not balance")
    checks = dict(human_ids=len(human), human_with_records=len({r["kinase_ID"] for r in records}),
                  klifs_pdb_ids=len({r["pdb"].upper() for r in records}), rcsb_ids=len(entries),
                  human_af_metadata=len(humans), four_state_models=len(models),
                  klifs_rows=len(records), **{f"dropped_rows_{k}": v for k, v in sorted(excluded.items())},
                  retained_rows=retained, mixed_entries=mixed, retained_protein_entries=len(kept),
                  retained_proteins=len({r["protein"] for r in kept}))
    return kept, checks


def first_sheet(file, cols):
    """Read only designated columns of the first worksheet, keeping original row numbers."""
    def value(x):
        return "".join(x.itertext())

    with zipfile.ZipFile(RAW / file) as z:
        strings = [value(e) for e in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        root = ET.fromstring(z.read("xl/worksheets/sheet1.xml"))
        for row in root.findall(".//{*}row"):
            cells = {}
            for c in row.findall("{*}c"):
                letter = re.sub(r"\d", "", c.get("r"))
                if letter not in cols:
                    continue
                v = c.findtext("{*}v") or ""
                if c.get("t") == "s":
                    v = strings[int(v)]
                if v:
                    cells[letter] = v.strip()
            if cells and int(row.get("r")) > 1:
                yield int(row.get("r")), cells


RANGES = "range_fs_pairs_all.txt"
RANGE_URL = "https://raw.githubusercontent.com/ncbi/AF2_benchmark/876ca82596842402b363076a35b23932fd2667fe/SPEACH_AF/SPEACH_AF_contacts/" + RANGES
MAP_QUERY = """query ($ids: [String!]!) {
 entries(entry_ids:$ids) { rcsb_id struct {title}
  rcsb_primary_citation {title pdbx_database_id_DOI pdbx_database_id_PubMed}
  polymer_entities { rcsb_polymer_entity_container_identifiers {entity_id auth_asym_ids asym_ids}
  rcsb_polymer_entity {pdbx_description}
  polymer_entity_instances { rcsb_polymer_entity_instance_container_identifiers {auth_asym_id auth_to_entity_poly_seq_mapping} }
  }
 }
 }"""


def crosswalk(fetch, manifest):
    source(RANGES, RANGE_URL, manifest, fetch)
    pairs, by_pdb = [], defaultdict(list)
    for i, cells in first_sheet(PAIRS, "AB"):
        a, b = cells["A"], cells["B"]
        if not all(re.fullmatch(r"\w{5}", s) for s in (a, b)):
            raise ValueError(i)
        pairs.append(dict(sheet_row=i, first=a, second=b))
        for s in (a, b):
            by_pdb[s[:4].upper()].append((i, s[4:]))
    chain_map = {}
    for line in (RAW / RANGES).read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split(",")
        for i in (0, 1):
            if "_" in parts[i]:
                pdb, chain = parts[i].split("_")
                chain_map[pdb.upper(), chain] = (parts[i + 2], parts[i + 4] if len(parts) > i + 4 else "")
    hits, ids, n = [], set(), 0
    for i, row in first_sheet(S1, "BH"):
        code, ch = row["B"].split(":")
        pdb = code.upper()
        ids.add(pdb)
        n += 1
        for target, chain in by_pdb.get(pdb, []):
            hits.append(dict(s1_row=i, sheet_row=target, pdb=pdb, chain=chain, s1_chain=ch,
                             alert=row["H"].replace(" ", ""), matched=int(chain == ch)))
    same = sorted({r["pdb"] for r in hits if r["matched"]})
    data = json.loads(source("numbering.json", GRAPH, manifest, fetch, same, MAP_QUERY))
    mappings = {}
    for entry in data["data"]["entries"]:
        for ent in entry["polymer_entities"]:
            for inst in ent["polymer_entity_instances"]:
                info = inst["rcsb_polymer_entity_instance_container_identifiers"]
                mappings[entry["rcsb_id"], info["auth_asym_id"]] = info["auth_to_entity_poly_seq_mapping"]
    for row in hits:
        row.update(author="", entity="", pred="", overlap_entity="", overlap_author="")
        if row["matched"]:
            key = row["pdb"], row["chain"]
            author, pred = chain_map[key]
            mapping = mappings[key]
            a, b = map(int, author.split("-"))
            index = [i for i, v in enumerate(mapping, 1) if v and a <= int(v) <= b]
            if [int(mapping[i-1]) for i in index] != list(range(a, b+1)):
                raise ValueError("Non-contiguous author mapping")
            if index != list(range(index[0], index[-1]+1)):
                raise ValueError("Non-contiguous sequence mapping")
            first, last = map(int, row["alert"].split("-"))
            alert = set(range(first, last+1))
            row.update(author=author, entity=f"{index[0]}-{index[-1]}", pred=pred,
                       overlap_entity=len(alert.intersection(index)),
                       overlap_author=len(alert.intersection(range(a, b+1))))
    calibration = {"5C1V", "6GZ3"}
    fresh = [r for r in pairs if not calibration.intersection(
        {r["first"][:4].upper(), r["second"][:4].upper()})]
    fresh_ids = {r[k][:4].upper() for r in fresh for k in ("first", "second")}
    checks = dict(fold_pairs=len(pairs), fold_pdb_ids=len(by_pdb), nonpilot_pairs=len(fresh),
                  nonpilot_ids=len(fresh_ids), nonpilot_shared=len(fresh_ids & ids), s1_rows=n, s1_ids=len(ids),
                  s1_contains_5c1v=int("5C1V" in ids), shared_ids=len(set(by_pdb) & ids),
                  shared_chains=len(same), overlap_entity=sum(bool(r["overlap_entity"]) for r in hits),
                  overlap_author=sum(bool(r["overlap_author"]) for r in hits))
    return pairs, hits, checks


def load_sources(fetch=False):
    manifest, human, records, entries = acquire(fetch)
    kept, checks = kinase_tables(human, records, entries)
    pairs, hits, overlap = crosswalk(fetch, manifest)
    article = ET.parse(RAW / "PMC11533997.1.xml")
    body = " ".join("".join(p.itertext()) for p in article.findall(".//body//p"))
    match = re.search(r"CC improved in (\d+) of the (\d+) cryo-EM.*?RSCC improved in (\d+) of the (\d+) MX", body)
    em, nem, mx, nmx = map(int, match.groups())
    fits = [dict(method=name, improved=count, total=total, not_improved=total-count)
            for name, count, total in [("EM_CC", em, nem), ("MX_RSCC", mx, nmx)]]
    return dict(records=kept, folds=pairs, crosswalk=hits, fit=fits, sources=manifest,
                checks=[dict(item=key, n=n) for key, n in {**checks, **overlap}.items()])


def validation(records, main_pairs, manifest, fetch):
    """Resolve four KLIFS positions to author numbers, then use deposited validation metrics only."""
    import gzip

    klifs = {}
    for file in manifest:
        if re.fullmatch(r"klifs_\d+\.json", file["file"]):
            klifs.update({str(r["structure_ID"]): r for r in json.loads((RAW / file["file"]).read_bytes())})
    by_key = {(r["protein"], r["pdb"]): r for r in records}
    metrics = []
    for pair in main_pairs:
        for role in ("common", "minor"):
            rec = by_key[pair["protein"], pair[role + "_best_pdb"]]
            pdb = rec["pdb"].lower()
            key = min(rec["klifs"].split(), key=int)
            ann = klifs[key]
            chain, pocket = ann["chain"], ann["pocket"]
            url = KLIFS + "structure_get_pocket?structure_ID=" + key
            content = source(f"klifs_{key}.mol2", url, manifest, fetch).decode()
            section = content.split("@<TRIPOS>SUBSTRUCTURE")[1].split("@<TRIPOS>")[0]
            names = [s.split()[1] for s in section.splitlines() if re.match(r"^\s*\d+\s+", s)]
            if len(names) != len(pocket.replace("_", "")) or len(pocket) != 85:
                raise ValueError("Index mismatch " + pdb)
            filename = f"{pdb}_validation.xml.gz"
            url = f"https://files.wwpdb.org/pub/pdb/validation_reports/{pdb[1:3]}/{pdb}/{filename}"
            report = ET.fromstring(gzip.decompress(source(filename, url, manifest, fetch)))
            for pos, one, three in ((17, "K", "LYS"), (24, "E", "GLU"), (81, "D", "ASP"), (82, "F", "PHE")):
                code = names[len(pocket[:pos].replace("_", "")) - 1]
                if pocket[pos-1] != one or not re.fullmatch(three + r"\d+", code):
                    raise ValueError((pdb, pos, code))
                hits = [x for x in report.iter("ModelledSubgroup")
                        if x.get("chain") == chain and x.get("model") == "1" and x.get("resname") == three
                        and x.get("resnum") == code[3:] and not x.get("icode", "").strip()]
                def worst(field, func):
                    if not hits or any(not x.get(field) for x in hits):
                        return ""
                    return func(float(x.get(field)) for x in hits)

                metrics.append(dict(protein=rec["protein"], gene=rec["gene"], group=role, pdb=rec["pdb"],
                                    klifs=key, chain=chain, position=pos, author=code[3:], n=len(hits),
                                    max_rsrz=worst("rsrz", max), min_rscc=worst("rscc", min)))
    return metrics
