"""Check file identity, reader roles, cohort membership and published counts for H034."""
from base64 import b64encode
from collections import Counter, defaultdict
from decimal import Decimal
import hashlib
import json
from pathlib import Path
import re
import runpy
from statistics import median
from xml.etree import ElementTree as ET
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
H = runpy.run_path(str(HERE.parent/"heldout/analyze.py"))
A = H["A"]
require, records, index = A["require"], A["records"], A["index"]
RAW = A["RAW"]/"H034"
LOCAL = RAW/"five"
IMAGE, PERSON, VISIT = A["IMAGE"], A["PERSON"], A["VISIT"]
KEY, READER, AB = "Image ID", "Reader ID", "Abnormal"
FINDINGS = ("Atelectasis", "Cardiomegaly", "Effusion", "Infiltration", "Mass", "Nodule",
            "Pneumonia", "Pneumothorax", "Consolidation", "Edema", "Emphysema", "Fibrosis",
            "Pleural Thickening", "Hernia")
FIELDS = (AB, *FINDINGS, "Other")
REF = ("4343882785", "4343883593", "4343883996")
PAIR = ("4343880271", "4343882583")
REV = "e5597f2abc6c8dcb0fb6e4884720cd5965e2ddd4"
SCOPES = ("all", "one_per_patient")


def manifest(local):
    items = index(records(HERE/"sources.csv"), "file")
    require(len(items) == 19, "source inventory")
    for name, r in items.items():
        require(re.fullmatch(r"[a-zA-Z0-9_.-]+", name) and int(r["bytes"]) > 0 and
                re.fullmatch("[a-f0-9]{64}", r["sha256"]) and r["url"].startswith("https://"),
                "invalid file metadata")
        if local:
            data = (LOCAL/name).read_bytes()
            require(len(data) == int(r["bytes"]) and hashlib.sha256(data).hexdigest() == r["sha256"], name)
    for name in ("test_individual_readers.csv", "test_labels.csv"):
        require(items[name]["sha256"] == items["g-"+name]["sha256"], "release versus mirror")
    if not local:
        return
    tree = json.loads((LOCAL/"tree.json").read_bytes())
    commit = json.loads((LOCAL/"commit.json").read_bytes())
    require(tree["sha"] == commit["sha"] == REV and not tree["truncated"] and
            commit["committer"]["date"].startswith("2021-09-01"), "mirror revision")
    blobs = index(tree["tree"], "path")
    catalog = index(json.loads((LOCAL/"catalog.json").read_bytes())["items"], "name")
    for name, entry in items.items():
        if not name.startswith("g-"):
            continue
        data = (LOCAL/name).read_bytes()
        mirror = (LOCAL/name[2:]).read_bytes()
        obj = catalog["nih-cxr-14/labels/"+entry["object"]]
        relative = items[name[2:]]["url"].split(REV+"/")[1]
        require(relative.replace("/", "_") == entry["object"] and
                int(obj["size"]) == len(data) and
                b64encode(hashlib.md5(data).digest()).decode() == obj["md5Hash"], "official object")
        require(blobs[relative]["sha"] == hashlib.sha1(
            f"blob {len(mirror)}\0".encode()+mirror).hexdigest(), "archived blob")
        require(data.rstrip(b"\r\n") == mirror.rstrip(b"\r\n"), "different contents")
    docs = [(RAW/"google.html").read_text("utf8"), (LOCAL/"g-README.md").read_text("utf8")]
    require(all(word in doc for doc in docs for word in (*REF, "4,050", "test_individual_readers.csv")),
            "published panel")
    for split in ("test", "validation"):
        require(records(LOCAL/f"g-four-{split}_labels.csv") == records(RAW/f"{split[0]}-labels.zip"),
                "earlier four-finding copy")


def decode(row, individual):
    cols = (KEY, PERSON, READER, *FIELDS) if individual else (KEY, PERSON, *FIELDS)
    require(tuple(row) == cols and row[KEY] and row[PERSON], "columns or image identity")
    values = {}
    for name in FIELDS:
        # The distributed individual Abnormal column actually uses numeric flags.
        flags = ("0", "1") if individual and name == AB else ("NO", "YES")
        require(row[name] in flags, "missing or invalid "+name)
        values[name] = int(row[name] == flags[1])
    require(values[AB] == any(values[c] for c in FIELDS[1:]), "abnormal status")
    return values


def majority(votes):
    require(len(votes) == 3, "panel size")
    result = {c: int(sum(v[c] for v in votes) >= 2) for c in FIELDS}
    if result[AB] and not any(result[c] for c in FINDINGS):
        result["Other"] = 1
    return result


def verify_votes(individual, published, old):
    raw = index(published, KEY)
    labels = {k: decode(r, False) for k, r in raw.items()}
    group = defaultdict(dict)
    for r in individual:
        k, reader = r[KEY], r[READER]
        require(k in raw and r[PERSON] == raw[k][PERSON] == old[k][PERSON], "patient mismatch")
        require(reader not in group[k], "duplicate image-reader pair")
        group[k][reader] = decode(r, True)
    require(group.keys() == labels.keys(), "missing image")
    for k, rows in group.items():
        require(rows.keys() == set(REF+PAIR), "incomplete or changed reader set")
        require(majority([rows[a] for a in REF]) == labels[k], "majority mismatch")
    return labels, group


def old_fields(row):
    fields = {c: Decimal(row[c.replace(" ", "_")]) for c in FINDINGS}
    require(all(v in (0, 1) for v in fields.values()), "nonbinary old flag")
    return {c for c, v in fields.items() if v}


def paper(labels, votes, test, old):
    article = ET.parse(LOCAL/"article2.xml")
    tables = {t.get("id"): [["".join(c.itertext()) for c in r] for r in t.iter("tr")]
              for t in article.iter("table-wrap")}
    require("10.1038/s41598-021-93967-2" in set(article.getroot().itertext()), "article DOI")
    demo = {r[0]: r[2] for r in tables["Tab1"] if len(r) > 2}
    require([demo[c].split()[0] for c in ("No. images", "No. patients", "No. female (%)",
             "Median age (IQR)", "PA images", "No. abnormal images (%)")] ==
            ["810", "532", "375", "49.5", "810", "578"], "published Table 1")
    row = next(i for i, r in enumerate(tables["Tab3"]) if r[0].startswith("CXR-14"))
    expected = {tuple(c.split()[0] for c in r[-6:]) for r in tables["Tab3"][row:row+2]}
    stats = []
    for name, reader in zip("AB", PAIR):
        cnt = Counter((votes[k][reader][AB], labels[k][AB]) for k in labels)
        tp, tn, fp, fn = (cnt[p] for p in [(1, 1), (0, 0), (1, 0), (0, 1)])
        stats.append(dict(reader=name, tp=tp, tn=tn, fp=fp, fn=fn))
        expected.remove((str(tn+fn), f"{tn/(tn+fn):.2f}", f"{tp/(tp+fn):.2f}",
                         str(tp+fp), f"{tp/(tp+fp):.2f}", f"{tn/(tn+fp):.2f}"))
    require(not expected, "published Table 3")
    with ZipFile(LOCAL/"supp1.docx") as archive:
        doc = ET.fromstring(archive.read("word/document.xml"))
    def table(i):
        return [["".join(c.itertext()).strip() for c in row.findall("{*}tc")]
                for row in doc.findall(".//{*}tbl")[i].findall("{*}tr")]
    positive, matrix = table(4)[2:], table(11)
    require([(r[0], int(r[1])) for r in positive] ==
            [(c, sum(v[c] for v in labels.values())) for c in FIELDS[1:]], "supplementary Table 4")
    names = [*FIELDS[1:], "No Finding"]
    require([x.strip("*") for x in matrix[0][1:]] ==
            [r[0].strip("*") for r in matrix[1:]] == names and
            all(len(r) == 17 for r in matrix), "supplementary Table 7 headers")
    # Multiple conditions can occur on either axis. Do not sum rows or columns.
    nlp = {k: set(test[k]["Finding Labels"].replace("_", " ").split("|")) for k in labels}
    training = {k: old_fields(old[k]) or {"No Finding"} for k in labels}
    require(all(row <= set(FINDINGS) or row == {"No Finding"} for row in nlp.values()), "NLP fields")
    mismatch = []
    for source, rows in (("NLP", nlp), ("Zech", training)):
        diff = 0
        for i, c in enumerate(names, 1):
            keys = [k for k, v in labels.items() if (v[c] if c != "No Finding" else not v[AB])]
            for j, b in enumerate(names, 1):
                diff += int(matrix[i][j]) != sum(b in rows[k] for k in keys)
        mismatch.append(dict(source=source, cells=256, different=diff))
    require(mismatch[0]["different"] == 0, "supplementary Table 7")
    return stats, mismatch, {k for k in labels if nlp[k] != training[k]}


def four_counts(test, keys, scored):
    raw = records(LOCAL/"g-four-individual_readers.csv")
    groups = {"test": test, "val": index(records(RAW/"v-labels.zip"), IMAGE)}
    people = defaultdict(list)
    for r in raw:
        split, k = r["Set ID"], r[KEY]
        require(r[READER] and r[PERSON] == groups[split][k][PERSON], "four-finding reader linkage")
        people[k].append(r[READER])
    require(people.keys() == set(test) | groups["val"].keys() and
            test.keys().isdisjoint(groups["val"]), "four-finding coverage")
    counts = []
    for name, ids in (("test", test), ("val", groups["val"]), ("test_scored", test.keys() & scored),
                      ("five", keys), ("five_scored", keys & scored)):
        n = Counter(len(people[k]) for k in ids)
        distinct = Counter(len(set(people[k])) for k in ids)
        require(max(n) <= 5 and max(distinct) <= 3, "unexpected fourth distinct reader")
        counts.append(dict(scope=name, images=len(ids), rows=sum(i*v for i,v in n.items()),
                           readers=len({a for k in ids for a in people[k]}),
                           **{"rows_"+str(i): n[i] for i in range(1, 6)},
                           **{"distinct_"+str(i): distinct[i] for i in range(1, 4)}))
    return counts


def load():
    manifest(True)
    A["provenance"](A["manifest"](True))
    old, scores, _, _ = A["historical"](RAW)
    test = index(records(RAW/"t-labels.zip"), IMAGE)
    labels, votes = verify_votes(records(LOCAL/"g-test_individual_readers.csv"),
                                 records(LOCAL/"g-test_labels.csv"), old)
    keys = set(labels)
    candidates = {k for k, r in test.items() if r["View Position"] == "PA" and int(r["Patient Age"]) >= 18}
    require(len(keys) == 810 and keys <= candidates and len(candidates) == 813, "membership")
    for k in candidates:
        require(all(test[k][c] == old[k][c] for c in (PERSON, VISIT, "View Position", "Patient Gender"))
                and old[k]["Patient Age"] == f"{int(test[k]['Patient Age']):03d}Y", "metadata mismatch")
    readers, paper_check, changed = paper(labels, votes, test, old)
    ids = keys & scores.keys()
    require(all(old[k]["fold"] == test[k]["Set Id"] == "test" for k in ids), "not held out")
    first = H["first_visits"]({k: old[k] for k in ids})
    scopes = dict(zip(SCOPES, (ids, first)))
    cohorts, targets = [], []
    for name, subset in (("candidate", candidates), ("extra", candidates-keys), ("published", keys),
                         *scopes.items()):
        cohorts.append(dict(scope=name, images=len(subset), patients=len({old[k][PERSON] for k in subset}),
                            female=sum(test[k]["Patient Gender"] == "F" for k in subset),
                            median_age=median(int(test[k]["Patient Age"]) for k in subset),
                            **{f: sum(old[k]["fold"] == f for k in subset) for f in ("train","val","test")}))
        if name in ("candidate", "extra"):
            continue
        other = {k for k in subset if labels[k]["Other"]}
        only = {k for k in other if not any(labels[k][c] for c in FINDINGS)}
        targets.append(dict(scope=name, images=len(subset), old_changed=len(subset & changed),
                            abnormal=sum(labels[k][AB] for k in subset), other=len(other),
                            other_added=sum(sum(votes[k][r]["Other"] for r in REF) < 2 for k in other),
                            other_only=len(only), other_only_unmarked=sum(not old_fields(old[k]) for k in only),
                            union_extra=sum(not (labels[k]["Nodule"] or labels[k]["Mass"]) and
                                sum(votes[k][r]["Nodule"] or votes[k][r]["Mass"] for r in REF) >= 2
                                for k in subset)))
    meta = dict(cohorts=cohorts, definitions=targets, readers=readers, supplement=paper_check,
                four_readers=four_counts(test, keys, scores.keys()))
    return meta, scopes, old, scores, votes, test
