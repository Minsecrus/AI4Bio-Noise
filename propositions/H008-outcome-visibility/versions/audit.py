"""Verify the archived public US registration pages without accessing private or internal APIs."""
import argparse
import csv
import hashlib
import io
import json
import re
from datetime import datetime
from pathlib import Path
from urllib.request import urlopen
from lxml import html

HERE = Path(__file__).resolve().parent
RAW = HERE.parents[2] / "data/raw/tier1_fulltext/H008/versions"
# Compact labels are interpretive codes. The script checks each against the archived text.
CODES = {
    "NCT03194217": ("ESS absolute change", ["Mean absolute change", "Epworth Sleepiness Scale"]),
    "NCT04251910": ("AEs|lab abnormalities|vital sign abnormalities|ECG findings",
                    ["Incidence of AEs", "abnormal laboratory", "abnormal vital signs", "abnormal ECG"]),
    "NCT03861143": ("total Mayo <=2; all subscores <=1", ["total Mayo score ≤ 2 with all subscores ≤ 1"]),
    "NCT03870334": ("CDAI <150|SES-CD reduction 50%", ["CDAI score <150", "50% reduction", "SES-CD"]),
    "NCT03449446": ("AEs|lab abnormalities|fibrosis improvement >=1 stage without worsening NASH",
                    ["Adverse Events", "Laboratory Abnormalities", "1-Stage Improvement", "without worsening of NASH"]),
    "NCT04999839": ("PASI-75", ["PASI-75"]),
}


def source(path, url, manifest, fetch):
    if fetch and not path.exists():
        RAW.mkdir(parents=True, exist_ok=True)
        with urlopen(url, timeout=45) as stream:
            data = stream.read()
        if path.suffix == ".json":
            json.loads(data)
        elif b"Outcome Measures" not in data:
            raise ValueError(path)
        path.write_bytes(data)
    data = path.read_bytes()
    manifest.append(dict(file=path.name, url=url, sha256=hashlib.sha256(data).hexdigest(), size=len(data)))
    return data


def timeframes(s):
    return "|".join(re.findall(r"\[ Time Frame: (.*?) \]", s))


def day(s):
    return datetime.strptime(s, "%B %d, %Y").date().isoformat()


def submitted(section):
    return day(re.search(r"submitted: ([A-Za-z]+ \d+, \d+)", section)[1])


def page(nct, record, manifest, fetch):
    suffix = "record" if record else ""
    target = "clinicaltrials.gov/ct2/show/" + ("record/" if record else "") + nct
    url = "https://archive.org/wayback/available?url=" + target.replace("/","%2F") + "&timestamp=20170101"
    info = json.loads(source(RAW/(nct+suffix+".json"), url, manifest, fetch))
    if info["url"] != target or info["timestamp"] != "20170101":
        raise ValueError(nct)
    if not info["archived_snapshots"]:
        return "", ""
    capture = info["archived_snapshots"]["closest"]
    u = capture["url"].replace("http://web.archive.org/", "https://web.archive.org/")
    if not u.startswith("https://web.archive.org/web/"+capture["timestamp"]+"/") or not u.endswith("/"+nct):
        raise ValueError(u)
    tree = html.fromstring(source(RAW/(nct+suffix+".html"),u,manifest,fetch))
    for node in tree.xpath("//style|//script"):
        node.drop_tree()
    text = " ".join(tree.text_content().split())
    if nct not in text:
        raise ValueError(nct)
    return capture["timestamp"], text


def check_row(nct, manifest, fetch):
    captured, snapshot = page(nct, False, manifest, fetch)
    pattern = r"([A-Za-z]+ \d+, \d+)"
    first, last = re.search("First Posted : "+pattern+" Last Update Posted : "+pattern, snapshot).groups()
    primary = re.split("Secondary Outcome Measures :|Eligibility Criteria Go to",
                       snapshot.split("Primary Outcome Measures : ")[1])[0]
    record_day, tab = page(nct, True, manifest, fetch)
    submit = later = curr = ""
    kind = "early_only"
    if tab:
        current, original = tab.split("Current Primary Outcome Measures ICMJE ")[1].split(
            " Change History")[0].split(" Original Primary Outcome Measures ICMJE ")
        later, curr = submitted(current), timeframes(current)
        kind = "original_explicit"
        if original == "Same as current":
            kind, original = "original_same_as_current", current
        submit = submitted(original)
        if timeframes(original) != timeframes(primary):
            raise ValueError(nct)
        if nct == "NCT03870334":
            if "SES-CD" in current or curr != "12 weeks" or "CDAI score <150" not in current:
                raise ValueError(current)
            for label in ("Original", "Current"):
                part = tab.split(label+" Secondary Outcome Measures ICMJE")[1].split(" Outcome Measures ICMJE")[0]
                if "Endoscopic Response" not in part or "SES-CD" not in part:
                    raise ValueError(part)
    codes, anchors = CODES[nct]
    if len(timeframes(primary).split("|")) != len(codes.split("|")):
        raise ValueError(nct)
    if not all(anchor in primary and (not tab or anchor in original) for anchor in anchors):
        raise ValueError(nct)
    return dict(nct=nct, captured_utc=captured, first_posted=day(first), last_update_posted=day(last),
                record_utc=record_day, evidence=kind, original_submission=submit, outcomes=codes,
                windows=timeframes(primary), record_current_submission=later, record_current_windows=curr)


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    manifest = []
    rows = [check_row(k, manifest, args.fetch) for k in CODES]
    for file, data in [("sources.csv",manifest), ("versions.csv",rows)]:
        path = HERE/file
        buf = io.StringIO(newline="")
        out = csv.DictWriter(buf, fieldnames=list(data[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(data)
        if args.check:
            if path.read_text(encoding="utf-8") != buf.getvalue():
                raise ValueError(path)
        else:
            path.write_text(buf.getvalue(), encoding="utf-8", newline="")
    print(len(manifest), "sources,", len(rows), "registrations")


if __name__ == "__main__":
    main()
