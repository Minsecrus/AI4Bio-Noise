"""Availability audit for H034. No image reads or external code execution."""
import argparse
from collections import Counter, defaultdict
import csv
from fractions import Fraction as F
import gzip
import hashlib
from io import BytesIO, StringIO
from itertools import combinations, groupby
import json
from pathlib import Path
import re
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[1] / "data/raw/tier1_fulltext"
IMAGE, PERSON, VISIT = "Image Index", "Patient ID", "Follow-up #"
PTX, MASS, AIR = "Pneumothorax", "Nodule or mass", "Airspace opacity"
TASKS = {PTX: ("Pneumothorax",), MASS: ("Nodule", "Mass")}
TABLES = ("splits", "auc", "overlap", "margins", "readers", "pilot", "deletions")


def require(ok, name):
    if not ok:
        raise ValueError(name)


def records(path):
    data = path.read_bytes()
    if path.suffix == ".gz":
        data = gzip.decompress(data)
    elif path.suffix == ".zip":
        with ZipFile(BytesIO(data)) as z:
            member, = z.namelist()
            data = z.read(member)
    return list(csv.DictReader(StringIO(data.decode("utf-8-sig"))))


def index(rows, column):
    d = {r[column]: r for r in rows}
    require(len(rows) == len(d) and all(d), "missing or repeated " + column)
    return d


def write(name, data, check):
    buf = StringIO()
    w = csv.DictWriter(buf, list(data[0]), lineterminator="\n")
    w.writeheader()
    w.writerows(data)
    dst = HERE/"results"/(name+".csv")
    if check:
        require(dst.read_text("utf8") == buf.getvalue(), "outdated " + name)
    else:
        dst.write_bytes(buf.getvalue().encode())


def manifest(local):
    catalog = records(HERE/"data/sources.csv")
    require(len(index(catalog, "file")) == 34, "source count")
    for entry in catalog:
        require(re.fullmatch("H034/[A-Za-z0-9_.-]+", entry["file"]) and int(entry["bytes"]) > 0
                and re.fullmatch("[a-f0-9]{64}", entry["sha256"]) and entry["url"].startswith("https://"),
                "invalid source metadata")
        if local:
            b = (RAW/entry["file"]).read_bytes()
            require(len(b) == int(entry["bytes"]) and hashlib.sha256(b).hexdigest() == entry["sha256"],
                    entry["file"])
    meta = {Path(r["file"]).name: r for r in catalog}
    for name in ("old", "test"):
        require(meta[name+".csv"]["sha256"] == meta[name+"-copy.csv"]["sha256"], "2022 copy")
    return meta


def provenance(meta):
    def js(name):
        return json.loads((RAW/"H034"/(name+".json")).read_bytes())
    def text(name):
        return (RAW/"H034"/name).read_text("utf8")

    visit, snap, rev = map(js, ("git-archive", "snapshot", "revision"))
    require(visit["date"][:10] == "2018-10-16" and visit["status"] == "full"
            and visit["origin"] == "https://github.com/jrzech/reproduce-chexnet"
            and visit["snapshot"] == snap["id"] and snap["branches"]["HEAD"]["target"] == rev["id"]
            and rev["directory"] in meta["dir.json"]["url"], "2018 public archive")
    top = index(js("dir"), "name")
    require(top["pretrained"]["target"] in meta["pretrained.json"]["url"], "directory chain")
    files = {**top, **index(js("pretrained"), "name")}
    for name in ("old.csv", "test.csv", "auc.csv", "cxr.txt", "eval.txt", "model.txt", "log.txt"):
        raw = files[meta[name]["url"].split("/")[-1]]
        require(js("git18")["sha"] in meta[name]["url"] and raw["length"] == int(meta[name]["bytes"])
                and raw["checksums"]["sha256"] == meta[name]["sha256"], name)
    for year, day in (("18", "2018-04-30"), ("20", "2020-05-15"), ("22", "2022-10-18")):
        require(js("git"+year)["committer"]["date"][:10] == day, year)
    require(all(js("git20")["sha"] in meta[k]["url"] for k in ("t-labels.zip", "v-labels.zip")),
            "review copies")
    comment = js("label-issue")[0]
    require(comment["user"]["login"] == "jrzech" and "11/10/2017" in comment["body"], "old release")
    require("nih_labels.csv" in text("cxr.txt") and "fold='train'" in text("model.txt")
            and 'fold="test"' in text("eval.txt") and 'thisrow["Image Index"]' in text("eval.txt")
            and "shuffle=False" in text("eval.txt"), "source declarations")
    for source, doi, day in [("article19", "10.1148/radiol.2019191293", "2019-12-03"),
                             ("rsna-study", "10.1148/ryai.2019180041", "2019-01-30")]:
        rec, = js(source)["resultList"]["result"]
        require(rec["doi"] == doi and rec["firstPublicationDate"] == day, source)
    g = " ".join(re.sub(r"<[^>]*>", " ", text("google.html")).split())
    require(all(word in g for word in ("1,962", "2,412", "4,374", "three radiologists", "five rounds")),
            "official counts and review")
    require(all(meta[name]["url"] in text("rsna.html") for name in ("rsna-map.json", "rsna-final.json")),
            "RSNA links")


def rank_auc(items):
    """Return the number of positives and AUC with exact half credit for ties."""
    count = before = wins = 0
    for _, group in groupby(sorted(items), key=lambda x: x[0]):
        flags = [y for s, y in group]
        p = sum(flags)
        n = len(flags)-p
        wins += p*(2*before+n)
        before += n
        count += p
    require(count and before, "missing AUC class")
    return count, F(wins, 2*count*before)


def historical(folder):
    old = index(records(folder/"old.csv"), IMAGE)
    scores = index(records(folder/"test.csv"), IMAGE)
    require(len(old) == len({(r[PERSON], r[VISIT]) for r in old.values()}) == 112120, "original rows")
    folds, people = [], set()
    for name in ("train", "val", "test"):
        ids = {key for key, r in old.items() if r["fold"] == name}
        pt = {old[k][PERSON] for k in ids}
        require(pt.isdisjoint(people), "patient overlap")
        people.update(pt)
        folds.append(dict(fold=name, images=len(ids), patients=len(pt), scored=len(ids & scores.keys())))
        if name == "test":
            require(ids == scores.keys(), "prediction membership")
    aucs = []
    for row in records(folder/"auc.csv"):
        col = row["label"]
        pairs = [(float(r["prob_"+col]), float(old[k][col])) for k, r in scores.items()]
        require(all(0 <= s <= 1 and y in (0, 1) for s, y in pairs), col)
        n, a = rank_auc((s, int(y)) for s, y in pairs)
        ref = row["retrained auc"]
        require(abs(a-F(ref)) <= F(1, 20000), col)
        aucs.append(dict(label=col, positives=n, n=len(scores), recomputed=f"{float(a):.8f}", archived=ref))
    return old, scores, folds, aucs


def rsna(folder):
    mapping = json.loads((folder/"rsna-map.json").read_bytes())
    require(len(index(mapping, "img_id")) == len(index(mapping, "SOPInstanceUID")) == 30000,
            "RSNA image identity")
    by_study = index(mapping, "StudyInstanceUID")
    project = json.loads((folder/"rsna-final.json").read_bytes())
    labels = index(project["labelGroups"], "name")
    # File content, not the human-readable page captions, identifies this release.
    reader = {x["id"]: x["name"].strip() for x in labels["Team 1"]["labels"]}
    calc = {x["id"] for x in labels["Calculated"]["labels"]}
    scale = ("Normal", "No Lung Opacity / Not Normal", "Lung Opacity (Low Prob)",
             "Lung Opacity (Med Prob)", "Lung Opacity (High Prob)")
    require(set(scale) <= set(reader.values()), "Team 1 scale")
    human, excluded, computed = defaultdict(list), set(), set()
    for a in project["datasets"][0]["annotations"]:
        row = by_study[a["StudyInstanceUID"]]
        k = row["img_id"]
        col = a["labelId"]
        if a.get("SOPInstanceUID"):
            require(row["SOPInstanceUID"] == a["SOPInstanceUID"], "RSNA instance")
        if col in calc:
            computed.add(k)
        if reader.get(col) == "Exclude":
            excluded.add(k)
        if reader.get(col) in scale:
            require(not a["machineLearningModelId"] and a["createdAt"][:4] == "2018", "reader metadata")
            human[k].append((a["createdById"], scale.index(reader[col])))
    return {r["img_id"] for r in mapping}, human, excluded, computed


def reader_coverage(split, reviewed, rs):
    ids, human, exclude, computed = rs
    subset = ids & reviewed.keys()
    counts = Counter()
    for k in subset:
        entries = human.get(k, [])
        if k in exclude:
            counts["excluded"] += 1
        elif len({i for i, v in entries}) != 1:
            counts["unusable"] += 1
        else:
            counts[max(v for i, v in entries)] += 1
    use = sum(counts[j] for j in range(5))
    require(use == len(subset), "verify reader exclusions before counting outcomes")
    return dict(split=split, mapped=len(subset), patients=len({reviewed[k][PERSON] for k in subset}),
                excluded=counts["excluded"], unusable=counts["unusable"], rated=use,
                normal=counts[0], other=counts[1], low=counts[2], medium=counts[3], high=counts[4],
                calculated=len(computed & subset), air_yes=sum(reviewed[k][AIR]=="YES" for k in subset),
                air_no=sum(reviewed[k][AIR]=="NO" for k in subset))


def margins(split, subset, old):
    """Report margins only. Do not pass any prediction values to this function."""
    for endpoint, cols in TASKS.items():
        markers = {k for k in subset if any(float(old[k][c]) for c in cols)}
        later = {k for k, r in subset.items() if set(r["Finding Labels"].split("|")) & set(cols)}
        yes = sum(r[endpoint] == "YES" for r in subset.values())
        yield dict(split=split, task=endpoint, images=len(subset), old_yes=len(markers),
                   old_no=len(subset)-len(markers), version_disagreements=len(markers ^ later),
                   reviewed_yes=yes, reviewed_no=len(subset)-yes)


def coverage(folder, old, pred_ids):
    grouped = {label:index(records(folder/file), IMAGE)
               for label, file in [("test", "t-labels.zip"), ("val", "v-labels.zip")]}
    a, b = grouped.values()
    require(a.keys().isdisjoint(b) and {x[PERSON] for x in a.values()}.isdisjoint(x[PERSON] for x in b.values()),
            "overlapping review splits")
    require({**a, **b} == index(records(folder/"combined.csv.gz"), IMAGE), "combined copy")
    rs = rsna(folder)
    earlier = {(r[PERSON], int(r[VISIT])) for r in old.values()}
    align, counts, readers = [], [], []
    for label, group in grouped.items():
        for k, row in group.items():
            require(row["Set Id"] == label and all(row[v] == old[k][v] for v in
                    (PERSON, VISIT, "View Position", "Patient Gender")), "key mismatch")
            require(all(row[f] in ("YES", "NO") for f in (PTX, MASS, AIR, "Fracture")), "missing review")
        subset = {k:r for k, r in group.items() if k in pred_ids}
        assigned = Counter(old[k]["fold"] for k in group)
        mismatch = sum(any((f in r["Finding Labels"].split("|")) != bool(float(old[k][f]))
                           for f in list(old[k])[6:-1]) for k, r in subset.items())
        align.append(dict(split=label, documented=1962 if label=="test" else 2412,
                          archived=len(group), train=assigned["train"], tuning=assigned["val"],
                          held_out=len(subset), patients=len({r[PERSON] for r in subset.values()}),
                          previous=sum((r[PERSON], int(r[VISIT])-1) in earlier for r in subset.values()),
                          altered_any=mismatch))
        counts.extend(margins(label, subset, old))
        readers.append(reader_coverage(label, subset, rs))
    return align, counts, readers, {k:r for k,r in b.items() if k in pred_ids}


def budget(pairs):
    k = len(pairs)//4
    if not k:
        return 0, None
    cut = sorted((s for s, flag in pairs), reverse=True)[k-1]
    ties = [flag for s, flag in pairs if s == cut]
    above = [flag for s, flag in pairs if s > cut]
    return k, sum(above) + F((k-len(above))*sum(ties), len(ties))


def pilot(subset, old, scores):
    # Refuse to evaluate the reserved review test split, even if passed by mistake.
    require(subset and all(r["Set Id"] == "val" for r in subset.values()), "reserved reviews")
    first = {}
    for k in sorted(subset, key=lambda i:int(old[i][VISIT])):
        first.setdefault(old[k][PERSON], k)
    for task, cols in TASKS.items():
        for scope, rows in (("all", subset.keys()), ("one_per_patient", first.values())):
            for group in (0, 1):
                ids = [k for k in rows if int(any(float(old[k][c]) for c in cols)) == group]
                pairs = [(max(float(scores[k]["prob_"+c]) for c in cols), int(subset[k][task] == "YES"))
                         for k in ids]
                y = sum(v for s, v in pairs)
                k, found = budget(pairs)
                yield dict(split="val", task=task, scope=scope, old=group, images=len(ids),
                           patients=len({old[i][PERSON] for i in ids}), yes=y, no=len(ids)-y, k=k,
                           top_yes=str(found) if k else "", top_no=str(k-found) if k else "",
                           rest_yes=str(y-found if k else y), rest_no=str(len(ids)-k-y+found if k else len(ids)-y),
                           random_expected=f"{k*y/len(ids):.5f}" if k else "")


def removal_limits(flags, removed):
    """For a fixed strict ranking, all possible deletions outside k+removed are equivalent."""
    n = len(flags)
    k = (n-removed)//4
    prefix = [0]
    for value in flags[:k+removed]:
        prefix.append(prefix[-1]+value)
    values = []
    for inside in range(max(0, removed-(n-k-removed)), removed+1):
        for dropped in combinations(range(k+removed), inside):
            end = k
            for i in dropped:
                if i < end:
                    end += 1
            values.append(prefix[end]-sum(flags[i] for i in dropped if i < end))
    return k, min(values), max(values)


def sensitivity(dev, old, scores):
    require(all(r["Set Id"] == "val" for r in dev.values()), "reserved reviews")
    cols = TASKS[MASS]
    ordered = sorted(((max(float(scores[k]["prob_"+c]) for c in cols), k) for k in dev
                      if not any(float(old[k][c]) for c in cols)), reverse=True)
    require(len(ordered) == len({s for s, k in ordered}), "deletion check requires strict ordering")
    flags = [int(dev[k][MASS] == "YES") for s, k in ordered]
    for n in range(3):
        k, low, high = removal_limits(flags, n)
        yield dict(removed=n, remaining=len(flags)-n, budget=k, low=low, high=high,
                   hit_patients=len({dev[i][PERSON] for s, i in ordered[:k] if dev[i][MASS]=="YES"}) if not n else "")


def extract():
    folder = RAW/"H034"
    old, scores, splits, aucs = historical(folder)
    align, counts, readers, dev = coverage(folder, old, set(scores))
    dev_scores = {k:scores[k] for k in dev}
    return dict(splits=splits, auc=aucs, overlap=align, margins=counts, readers=readers,
                pilot=list(pilot(dev, old, dev_scores)), deletions=list(sensitivity(dev, old, dev_scores)))


def offline():
    groups = {n:records(HERE/"results"/(n+".csv")) for n in TABLES}
    def number(row, *keys):
        return sum(int(row[k]) for k in keys)
    require([int(r["scored"]) for r in groups["splits"]] == [0,0,22433] and
            sum(int(r["images"]) for r in groups["splits"]) == 112120, "split")
    require(len(index(groups["auc"], "label")) == 14 and all(
        abs(float(r["recomputed"])-float(r["archived"])) <= .00005 for r in groups["auc"]), "AUC")
    sizes = index(groups["overlap"], "split")
    require({k:int(v["held_out"]) for k,v in sizes.items()} == {"test":408,"val":527}, "review splits")
    for split, r in sizes.items():
        require(int(r["archived"]) == number(r,"train","tuning","held_out")
                and int(r["archived"])-int(r["documented"]) == (2 if split=="val" else 0), "availability")
    for r in groups["readers"]:
        require(number(r,"normal","other","low","medium","high") == int(r["rated"])
                == number(r,"air_yes","air_no") == int(r["mapped"]), "reader counts")
    for r in groups["margins"]:
        require(number(r,"old_yes","old_no") == number(r,"reviewed_yes","reviewed_no") ==
                int(r["images"]) == int(sizes[r["split"]]["held_out"]), "margins")
    require(len(groups["pilot"]) == 8 and len(groups["margins"]) == 4 and len(groups["readers"]) == 2, "length")
    for r in groups["pilot"]:
        n, y, k = (int(r[x]) for x in ("images","yes","k"))
        require(r["split"] == "val" and k == n//4 and int(r["no"]) == n-y, "pilot counts")
        if k:
            require(F(r["top_yes"])+F(r["top_no"]) == k and F(r["top_yes"])+F(r["rest_yes"]) == y
                    and F(r["top_no"])+F(r["rest_no"]) == n-y
                    and f"{k*y/n:.5f}" == r["random_expected"], "pilot choices")
        else:
            require(not r["top_yes"] and not r["top_no"] and not r["random_expected"]
                    and int(r["rest_yes"]) == y and int(r["rest_no"]) == n-y, "no slot")
    for r in groups["margins"]:
        if r["split"] != "val":
            continue
        detail = [x for x in groups["pilot"] if x["task"] == r["task"] and x["scope"] == "all"]
        require([int(x["images"]) for x in detail] == [int(r["old_no"]), int(r["old_yes"])]
                and sum(int(x["yes"]) for x in detail) == int(r["reviewed_yes"]), "pilot totals")
    sub, = (x for x in groups["pilot"] if x["task"] == MASS and x["scope"] == "all" and x["old"] == "0")
    for r in groups["deletions"]:
        n = int(r["remaining"])
        require(n+int(r["removed"]) == int(sub["images"]) and int(r["budget"]) == n//4 and
                0 <= int(r["low"]) <= int(r["high"]) <= min(n//4, int(sub["yes"])), "sensitivity")
    require(len(groups["deletions"]) == 3 and groups["deletions"][0]["low"] ==
            groups["deletions"][0]["high"] == sub["top_yes"], "full cohort")
    return groups


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    meta = manifest(args.verify_local)
    if args.verify_local:
        provenance(meta)
        for name, data in extract().items():
            write(name, data, args.check)
        print("Verified archive and rebuilt all aggregates from 34 pinned files.")
    groups = offline()
    for r in groups["overlap"]:
        print(r["split"], r["held_out"], "images,", r["patients"], "patients")
    print("Validation-only pilot. No expert-test ranking evaluated.")
