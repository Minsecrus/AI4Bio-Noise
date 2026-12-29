"""H033 revision lineage. Read-only source checks unless --fetch is requested."""
import argparse
from collections import Counter
import datetime as dt
import gzip
import hashlib
import json
from pathlib import Path
import re
import runpy
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET

HERE = Path(__file__).resolve().parent
BASE = HERE.parents[2]
RAW = BASE / "data/raw/tier1_fulltext"
CACHE = RAW / "H033/history"
H27 = runpy.run_path(str(BASE / "propositions/H027-rare-states/sources.py"))
H33 = runpy.run_path(str(HERE.parent / "analyze.py"))
read, save = H33["read"], H33["save"]
PAPERS = {"PMC4012256.1": "10.1038/nsmb.2797", "PMC7566311.1": "10.1126/science.abb5317"}
TARGETS = ("4MMX", "6VU3", "6X6T", "6XDR")
CUTOFF, SNAPSHOT, PUBLIC = "2018-04-30", "2019-08-28", "2024-10-10"
SEARCH = "https://search.rcsb.org/rcsbsearch/v2/query"
GRAPH = "https://data.rcsb.org/graphql"
PMC = "https://pmc-oa-opendata.s3.amazonaws.com/"
REV = """query($ids: [String!]!) {entries(entry_ids:$ids) {
    rcsb_id rcsb_primary_citation{pdbx_database_id_DOI}
    pdbx_audit_revision_history {ordinal major_revision minor_revision data_content_type revision_date}
    pdbx_audit_revision_details {revision_ordinal provider description type details}
}}"""
COVER = """query($ids: [String!]!) {entries(entry_ids:$ids) {
    rcsb_id rcsb_entry_info {resolution_combined} polymer_entities {rcsb_polymer_entity_container_identifiers {auth_asym_ids}}
}}"""
CHAIN = """query($ids: [String!]!) {entries(entry_ids:$ids) {
    rcsb_id polymer_entities {rcsb_polymer_entity_container_identifiers {auth_asym_ids} entity_poly {pdbx_seq_one_letter_code_can}}
}}"""


def check(condition, key):
    if not condition:
        raise ValueError(key)


def date(node):
    return dt.date(*(int(node.findtext(k)) for k in ("year", "month", "day"))).isoformat()


def text(doc):
    return " ".join(" ".join("".join(p.itertext()).split()) for p in doc.iter("p"))


def digest(data):
    return hashlib.sha256(data).hexdigest()


def versions(entry):
    return {v["ordinal"]: (v["revision_date"][:10], str(v["major_revision"])+"."+str(v["minor_revision"]))
            for v in entry["pdbx_audit_revision_history"] if v["data_content_type"] == "Structure model"}


def events(entry):
    rev = versions(entry)
    return sorted([(*rev[d["revision_ordinal"]], d["description"], d["details"])
                   for d in entry["pdbx_audit_revision_details"] or []
                   if d["type"] == "Coordinate replacement" and d["provider"] == "author"])


def field(body, key):
    return re.search("^"+re.escape(key)+r"\s+([^\s]+)", body, flags=re.M)[1]


def produce(fetch):
    sources = []

    def load(name, url, body=None, root=CACHE):
        path = root / name
        if fetch and not path.exists():
            check(root == CACHE, f"Missing original {path}. Restore H027 or the H033 pilot files first.")
            path.parent.mkdir(exist_ok=True, parents=True)
            request = urllib.request.Request(url, json.dumps(body).encode() if body else None,
                                             headers={"Content-Type": "application/json"} if body else {})
            for n in range(4):
                try:
                    with urllib.request.urlopen(request, timeout=60) as response:
                        blob = response.read()
                    if name.endswith(".json"):
                        check("errors" not in json.loads(blob), name)
                    path.write_bytes(blob)
                    break
                except (ValueError, OSError):
                    if n == 3:
                        raise
                    time.sleep(2**n)
        blob = path.read_bytes()
        sources.append(dict(file=path.relative_to(RAW).as_posix(), bytes=len(blob), sha256=digest(blob), url=url))
        return blob

    def entries(ids, name, query):
        body = {"query": query, "variables": {"ids": sorted(ids)}}
        doc = json.loads(load(name+".json", GRAPH, body))["data"]["entries"]
        check(sorted(ids) == sorted(r["rcsb_id"] for r in doc), name)
        return {r["rcsb_id"]: r for r in doc}

    def paper(pmc):
        name = pmc+".xml"
        doc = ET.fromstring(load(name, PMC+pmc+"/"+name, root=RAW/"H027" if pmc == "PMC11533997.1" else CACHE))
        return doc, text(doc)

    af, af_text = paper("PMC8371605.1")
    check("maximum release date of 30 April 2018" in af_text and "downloaded on 28 August 2019" in af_text, "AF training")
    study, study_text = paper("PMC11533997.1")
    check(date(study.find('.//article-meta/pub-date[@pub-type="epub"]')) == PUBLIC, "study date")
    check(date(study.find('.//article-meta/history/date[@date-type="received"]')) == "2024-07-08", "submission")
    check("original CASP14 model preset" in study_text and "only one prediction" in study_text
          and "5 April 2022" in study_text, "study methods")
    _, prior = paper("PMC9716559.1")
    check("models submitted to the EM modelling challenges" in prior, "earlier classifier")
    wrapper = H27["S1"]
    blob = load(wrapper, PMC+"PMC11533997.1/"+wrapper, root=RAW/"H027")
    check(digest(blob) == "fa97b1c8b3b17d9293e9f84997c03ccae5d949d6ad94077de8f250b3416e7db8", wrapper)
    all_s1 = [(i,c) for i,c in H27["first_sheet"](wrapper, "BFHJ")]
    by_id = Counter(c["B"].split(":")[0].upper() for i,c in all_s1)
    selected = [(i,c) for i,c in all_s1 if c["F"] in ("7417","4231")]
    alarms = {c["B"].split(":")[0].upper(): (i,c) for i,c in selected}
    check(len(selected) == len(alarms) == 133, "S1 clusters")
    groups = entries(alarms, "clusters", REV.replace("pdbx_database_id_DOI}", "pdbx_database_id_DOI pdbx_database_id_PubMed}"))
    chains = {}
    for pos in range(0, len(alarms), 40):
        chains.update(entries(sorted(alarms)[pos:pos+40], "chains_"+str(pos//40), CHAIN))
    similar = []
    for pdb, (i,c) in sorted(alarms.items()):
        chain = c["B"].split(":")[1]
        seqs = ["".join(item["entity_poly"]["pdbx_seq_one_letter_code_can"].split()).upper()
                for item in chains[pdb]["polymer_entities"]
                if chain in item["rcsb_polymer_entity_container_identifiers"]["auth_asym_ids"]]
        check(len(seqs)==1, pdb)
        release = min(versions(groups[pdb]).values())[0]
        similar.append(dict(pdb=pdb, chain=chain, row=i, cluster=c["F"], span=c["H"], shift=c["J"],
                            canonical_sha256=digest(seqs[0].encode()), released=release, by_cutoff=int(release<=CUTOFF),
                            author_replacements=" ".join(e[0] for e in events(groups[pdb]))))
    studies = {}
    for pmc, doi in PAPERS.items():
        doc, prose = paper(pmc)
        check(doc.findtext('.//article-meta/article-id[@pub-id-type="doi"]') == doi, pmc)
        body = {"query":{"type":"terminal","service":"text","parameters":{
                    "attribute":"rcsb_primary_citation.pdbx_database_id_DOI","operator":"exact_match","value":doi}},
                "return_type":"entry","request_options":{"return_all_hits":True}}
        peers = json.loads(load(doi.split("/")[-1]+".json", SEARCH, body))["result_set"]
        for peer in peers:
            pdb = peer["identifier"]
            check(pdb in prose and pdb not in studies, (pmc, pdb))
            studies[pdb] = doi
    revisions = entries(studies, "revision", REV)
    coverage = entries(studies, "coverage", COVER)
    papers, replacements = [], {}
    for pdb, doi in sorted(studies.items()):
        entry = revisions[pdb]
        check(entry["rcsb_primary_citation"]["pdbx_database_id_DOI"] == doi, pdb)
        if pdb == "4MMX":
            check(versions(entry)[5] == ("2020-07-29", "2.0") and
                  any(d["revision_ordinal"] == 5 and d["provider"] == "repository" and
                      d["description"] == "Carbohydrate remediation"
                      for d in entry["pdbx_audit_revision_details"]), "earlier remediation")
        res, = coverage[pdb]["rcsb_entry_info"]["resolution_combined"]
        replaced = events(entry)
        if pdb in groups:
            check(replaced == events(groups[pdb]), pdb)
        papers.append(dict(pdb=pdb, doi=doi, resolution_A=res, within_3_to_5=int(3 <= res <= 5),
                           s1_rows=by_id[pdb], s1_cluster=alarms[pdb][1]["F"] if pdb in alarms else "",
                           dates=" ".join(e[0] for e in replaced), reasons="|".join(e[2] for e in replaced),
                           after_publication=sum(e[0]>PUBLIC for e in replaced)))
        for event in replaced:
            if event[0] > PUBLIC:
                check(pdb not in replacements, pdb)
                replacements[pdb] = event
    check(set(replacements) == set(TARGETS), "replacement cohort")
    pilot = {r["pdb"]:r for r in read(BASE/"docs/audit/pdb_regions.csv") if r["pdb"] in TARGETS}
    detail, archived = [], []
    for pdb in TARGETS:
        reform, version, reason, extra = replacements[pdb]
        check(not extra, pdb)
        ver = versions(revisions[pdb])
        before = max(v for v in ver.values() if v[0]<reform)
        at_snapshot = [v for v in ver.values() if v[0]<=SNAPSHOT]
        filenames = [(pilot[pdb]["archive_"+side], pilot[pdb]["sha256_"+side]) for side in ("before","after")]
        if pdb == "4MMX":
            filenames.insert(0, ("pdb_00004mmx_xyz_v1-3.cif.gz", None))
        for name, sha in filenames:
            url = H33["BASE"]+pdb[1:3].lower()+"/pdb_0000"+pdb.lower()+"/"+name
            raw = load(name, url, root=RAW/"pdb_revision_pilot" if sha else CACHE)
            check(not sha or digest(raw)==sha, name)
            body = gzip.decompress(raw).decode()
            v = name.split("_v")[-1].replace(".cif.gz","").replace("-",".")
            when, = [day for day, version_id in ver.values() if version_id==v]
            if name == pilot[pdb]["archive_before"]:
                check(before==(when,v), (pdb,"pre"))
            if name == pilot[pdb]["archive_after"]:
                check("'Coordinate replacement' '"+reason+"'" in body and reform in body, (pdb,"post"))
                if v != version:
                    groups_after = re.findall(r"(?m)^\d+\s+5 'Structure model'\s+'([^']+)'\s*$", body)
                    check(groups_after == ["Data collection", "_em_admin.last_update"], (pdb, groups_after))
            crystal = pdb=="4MMX"
            emdb = "" if crystal else field(body, "_pdbx_database_related.db_id")
            rec = dict(pdb=pdb, version=v, date=when,
                       resolution_A=field(body, "_refine.ls_d_res_high" if crystal else "_em_3d_reconstruction.resolution"),
                       obs=field(body,"_refine.ls_number_reflns_obs") if crystal else "",
                       free=field(body,"_refine.ls_number_reflns_R_free") if crystal else "",
                       r_work=field(body,"_refine.ls_R_factor_R_work") if crystal else "",
                       r_free=field(body,"_refine.ls_R_factor_R_free") if crystal else "",
                       emdb=emdb, map_release="", map_record_update="")
            if emdb and name == pilot[pdb]["archive_after"]:
                em = json.loads(load(emdb+".json","https://www.ebi.ac.uk/emdb/api/entry/"+emdb))
                check(pdb in {r["pdb_id"].upper() for r in em["crossreferences"]["pdb_list"]["pdb_reference"]},pdb)
                rec.update(map_release=em["admin"]["key_dates"]["map_release"][:10],
                           map_record_update=em["admin"]["key_dates"]["update"][:10])
            archived.append(rec)
        query = pdb+' AND ("conkit-validate" OR "register errors" OR "register shift")'
        response = json.loads(load(pdb+".json","https://www.ebi.ac.uk/europepmc/webservices/rest/search?query="
                                   +urllib.parse.quote(query)+"&format=json"))
        check(response["request"]["queryString"]==query,pdb)
        detail.append(dict(pdb=pdb, initial=min(ver.values())[0],
                           at_af_training_snapshot=max(at_snapshot)[1] if at_snapshot else "",
                           previous=before[1], previous_date=before[0], replacement=version, date=reform,
                           days_after_online=(dt.date.fromisoformat(reform)-dt.date.fromisoformat(PUBLIC)).days,
                           reason=reason, details=extra or "", search_hits=response["hitCount"]))
    return {"sources":sources,"clusters":similar,"peers":papers,"revisions":detail,"archived":archived}


def summary(tables):
    by_cluster = []
    for key, span, sign in [("7417","566 - 571","-1"),("4231","51 - 74","1")]:
        rows = [r for r in tables["clusters"] if r["cluster"]==key]
        earlier = [r for r in rows if int(r["by_cutoff"])]
        check(len({r["canonical_sha256"] for r in rows})==1,key)
        peers = [r for r in tables["peers"] if r["doi"] == list(PAPERS.values())[int(key=="4231")]]
        by_cluster.append(dict(cluster=key, flagged=len(rows), by_cutoff=len(earlier),
                               earlier_same_span_shift=sum(r["span"]==span and r["shift"]==sign for r in earlier),
                               same_study=len(peers), in_resolution=sum(int(r["within_3_to_5"]) for r in peers),
                               same_study_flagged=sum(int(r["s1_rows"])>0 for r in peers),
                               subsequent_changes=sum(int(r["after_publication"]) for r in peers)))
    return by_cluster


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    for key in ("check","verify-local","fetch"):
        parser.add_argument("--"+key, action="store_true")
    args = parser.parse_args()
    if args.verify_local or args.fetch:
        tables = produce(args.fetch)
        for name, rows in tables.items():
            save(HERE/(name+".csv"), rows, args.check)
    else:
        tables = {key:read(HERE/(key+".csv")) for key in ("clusters","peers")}
    output = summary(tables)
    save(HERE/"summary.csv", output, args.check)
    print(output)
