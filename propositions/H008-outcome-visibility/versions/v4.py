"""Inspect the only recovered historical listing for NCT03861143."""
import argparse
import csv
import io
from pathlib import Path
import runpy
from lxml import html

BASE = Path(__file__).resolve().parent
mod = runpy.run_path(str(BASE/"audit.py"))
URL = "https://web.archive.org/web/20210521105056/https://clinicaltrials.gov/ct2/history/NCT03861143?V_4=View"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    manifests = []
    raw = mod["source"](mod["RAW"]/"NCT03861143_v4.html",URL,manifests,args.fetch)
    tree = html.fromstring(raw)
    for item in tree.xpath("//style|//script"):
        item.drop_tree()
    text = " ".join(tree.text_content().split())
    for item in ("Study NCT03861143 Submitted Date: January 3, 2020 (v4)",
                 "Primary Outcome Measures: 1. Clinical remission rateClinical remission defined by "
                 "total Mayo score ≤ 2 with all subscores ≤ 1 [Time Frame: 12 weeks] Secondary Outcome Measures:"):
        if item not in text:
            raise ValueError(item)
    rows = []
    for tr in tree.xpath("//tr"):
        cells = [" ".join(c.text_content().split()) for c in tr.xpath("./td")]
        if len(cells) == 5 and cells[0].isdigit():
            rows.append(dict(version=int(cells[0]), submitted=mod["day"](cells[3]),
                             changes_outcomes=int("Outcome Measures" in cells[4])))
    if [r["version"] for r in rows] != list(range(1,11)) or [r["version"] for r in rows if r["changes_outcomes"]] != [8]:
        raise ValueError(rows)
    for name, data in [("history_v4.csv",rows), ("source_v4.csv",manifests)]:
        stream = io.StringIO(newline="")
        writer = csv.DictWriter(stream, fieldnames=list(data[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
        path = BASE/name
        if args.check:
            if path.read_text(encoding="utf-8") != stream.getvalue():
                raise ValueError(path)
        else:
            path.write_text(stream.getvalue(),encoding="utf-8",newline="")
    print("NCT03861143 v4 primary and 10 history rows verified")


if __name__ == "__main__":
    main()
