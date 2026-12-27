"""Read published scores only. No sequence or model is needed for offline checks."""
import csv
import gzip
import hashlib
import io
from math import fsum
import zipfile
import xml.etree.ElementTree as ET

ARCHIVE = "41467_2019_11713_MOESM4_ESM.zip"
DIGESTS = {
    "H021/"+ARCHIVE: "577db269f98bf9c0698e4dbd5ac1adfa16f6eaab0ebc80efe5758a409c393e19",
    "H022/PMC11211211.xml": "4e4cabfa9f133d6c2369a7d83b9bb6da8974e047a8e70e5ca739ed4d53a0f53e",
    "H022/btae375_supplementary_data.pdf": "1a0e1f2cc49a3f631ea463c33df24912aac24d33969c1feff79ab85e07ea924a",
}
FEATURES = {
    "meanCurrent": "current",
    "meanCurrentmis3del3q3": "joint",
    "mis3del3q3": "errors",
    "mis3q3": "mis_q",
    "mis3": "mis",
    "del3": "del",
    "q3": "q",
    "q1q2q3q4q5": "q5",
    "del1del2del3del4del5": "del5",
    "mis1mis2mis3mis4mis5": "mis5",
}
KNOWN_COUNT = 363


def check(ok, note):
    if not ok:
        raise ValueError(note)


def records(outer, figure, name):
    with zipfile.ZipFile(io.BytesIO(outer.read(f"SourceData_Figure{figure}.zip"))) as z:
        with z.open(f"SourceData_Figure{figure}/{name}.csv.gz") as compressed:
            with gzip.open(compressed, "rt", encoding="utf-8") as f:
                yield from csv.DictReader(f)


def score(row):
    p = float(row["ProbM"])
    check(0 <= p <= 1 and abs(p+float(row["ProbU"])-1) < 1e-6, "probabilities")
    return p


def positions(archive):
    pairs = {}
    for r in records(archive, 2, "Epinano_model_comparison"):
        k = r["Ref"], r["Window"], r["Kmer"]
        arm, y = FEATURES[r["#Features"]], r["sample"]
        check(y in ("mod", "unm") and r["prediction"] in ("mod", "unm"), "labels")
        pos = pairs.setdefault(k, {})
        check((arm, y) not in pos, "duplicate prediction")
        pos[arm, y] = score(r), int(r["prediction"] == "mod")
    check(len(pairs) == 97, "site count")
    rows = [["ref", "pair", "state", *FEATURES.values(), "positive_calls"]]
    for idx, ((ref, _, _), d) in enumerate(sorted(pairs.items()), 1):
        for label in ("unm", "mod"):
            values = [d[a, label] for a in FEATURES.values()]
            calls = "".join(str(v[1]) for v in values)
            rows.append([ref.split("_")[1], idx, int(label == "mod"), *[v[0] for v in values], calls])
    return rows


def sample(archive, name):
    obs = {}
    for row in records(archive, 3, "epinano/"+name+".m6a"):
        key = (row["Ref"], row["Window"], row["Kmer"])
        check(key not in obs, "duplicate yeast coordinate")
        check(row["sample"] == ("mod" if name.startswith("wt") else "unm"), name)
        coverage = [int(k) for k in row["Coverage"].split(":")]
        check(len(coverage) == 5 and coverage[2] >= 1, "coverage")
        obs[key] = score(row), coverage[2]
    return obs


def yeast(archive):
    names = [tag+str(i) for tag in ("ko", "wt") for i in (1, 2, 3)]
    data = [sample(archive, name) for name in names]
    keys = sorted(set.intersection(*(set(a) for a in data)))
    check(len(keys) == 61163, "six-way intersection")
    counts = [["sample", "all", "shared"], *[[k, len(v), len(keys)] for k, v in zip(names, data)]]
    rows = [["min_depth", "n", "ko1", "ko2", "ko3", "all_ko", "within_context_expected",
             "within_depth_expected", "depth_strata", "singletons"]]
    control = [["min_depth", "held_out", "n", "global_sse", "same_position_sse"]]
    transfer = [["min_depth", "wt_out", "ko_out", "n", "wt_global_sse", "wt_site_sse",
                 "ko_site_sse", "ko_plus_global_difference_sse"]]
    moments = [["min_depth", "wt_out", "ko_out", "n", "target_sum", "estimate_sum",
                "target_sq", "estimate_sq", "cross"]]
    contributions = [["group", "n", "min_gain", "max_gain", "sum_gain"]]
    for cutoff in (1, 5, 10):
        selected = [key for key in keys if min(a[key][1] for a in data) >= cutoff]
        n = len(selected)
        check(n > 0, "empty depth group")
        groups, strata = {}, {}
        scores = [[a[k][0] for a in data] for k in selected]
        for key, v in zip(selected, scores):
            # Preserve the three marginal call frequencies within each sequence context.
            depth = tuple(a[key][1].bit_length()-1 for a in data[:3])
            for bins in (groups.setdefault(key[2], [0]*4),
                         strata.setdefault((key[2], depth), [0]*4)):
                bins[0] += 1
                for i in range(3):
                    bins[1+i] += int(v[i] > .5)
        expected = fsum(a*b*c/(m*m) for m, a, b, c in groups.values())
        stratified = fsum(a*b*c/(m*m) for m, a, b, c in strata.values())
        rows.append([cutoff, n, *[sum(v[i] > .5 for v in scores) for i in range(3)],
                     sum(min(v[:3]) > .5 for v in scores), expected, stratified,
                     len(strata), sum(v[0] == 1 for v in strata.values())])
        for k in range(3):
            est = [(sum(v[:3])-v[k])/2 for v in scores]
            avg = fsum(est)/n
            control.append([cutoff, k+1, n, fsum((v[k]-avg)**2 for v in scores),
                            fsum((v[k]-e)**2 for v, e in zip(scores, est))])
        if cutoff == 1:
            per_site = [0.0]*n
        for w in range(3):
            for k in range(3):
                target = [v[3+w]-v[k] for v in scores]
                estimate = [(sum(v[3:])-v[3+w]-sum(v[:3])+v[k])/2 for v in scores]
                moments.append([cutoff, w+1, k+1, n, fsum(target), fsum(estimate),
                                fsum(t*t for t in target), fsum(e*e for e in estimate),
                                fsum(t*e for t, e in zip(target, estimate))])
                # Post-hoc: can two negative controls predict a third, wild-type score?
                other_wt = [(sum(v[3:])-v[3+w])/2 for v in scores]
                other_ko = [(sum(v[:3])-v[k])/2 for v in scores]
                avg, shift = fsum(other_wt)/n, fsum(estimate)/n
                y = [v[3+w] for v in scores]
                if cutoff == 1:
                    for i,(p,e) in enumerate(zip(y,other_ko)):
                        per_site[i] += ((p-avg)**2 - (p-e)**2)/9
                transfer.append([cutoff, w+1, k+1, n, fsum((p-avg)**2 for p in y),
                                 fsum((p-e)**2 for p,e in zip(y,other_wt)),
                                 fsum((p-e)**2 for p,e in zip(y,other_ko)),
                                 fsum((p-e-shift)**2 for p,e in zip(y,other_ko))])
        if cutoff == 1:
            # Any equally sized subset can remove at most the sum of the largest gains.
            per_site.sort(reverse=True)
            rest = per_site[KNOWN_COUNT:]
            for tag, values in (("largest", per_site[:KNOWN_COUNT]),
                                ("other_positive", [u for u in rest if u > 0]),
                                ("nonpositive", [u for u in rest if u <= 0])):
                contributions.append([tag, len(values), min(values), max(values), fsum(values)])
    return {"samples": counts, "recurrence": rows, "moments": moments, "control": control,
            "transfer": transfer, "contributions": contributions}


def extract(root, red):
    for path, digest in DIGESTS.items():
        check(hashlib.sha256((root/path).read_bytes()).hexdigest() == digest, path)
    article = ET.parse(root/"H022/PMC11211211.xml")
    tab = article.find(".//table-wrap[@id='btae375-T1']")
    body = [[("".join(node.itertext())).strip() for node in tr] for tr in tab.findall(".//tr")]
    check(body[0] == ["Dataset", "Feature", "ACC", "SEN", "SPE", "AUC", "AUPR"], "Table 1 header")
    check(len(body) == 7 and len(red) == 9, "Table 1 rows")
    for a, stored in zip(body[1:], red[:6]):
        if a[0]:
            dataset = a[0]
        check([dataset, *a[1:]] == list(stored.values()), "Table 1 transcription")
    # Supplement p.7 visually transcribed; digest and secondary numeric check, no PDF dependency.
    check([tuple(v.values()) for v in red[6:]] == [
        ("IVT", "BE", "0.9107", "0.951", "0.8705", "0.9715", "0.9685"),
        ("IVT", "RS", "0.9073", "0.9367", "0.8779", "0.967", "0.9663"),
        ("IVT", "BE+RS", "0.9545", "0.9705", "0.9386", "0.9908", "0.9906")
    ], "S9 transcription")
    with zipfile.ZipFile(root/"H021"/ARCHIVE) as z:
        return {"paired": positions(z), **yeast(z)}
