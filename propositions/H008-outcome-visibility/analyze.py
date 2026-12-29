"""Join six prespecified time windows to archived outcomes and manual report review."""
import argparse
import csv
import io
from collections import Counter, defaultdict
from datetime import date
from pathlib import Path

HERE = Path(__file__).resolve().parent


def require(condition, key):
    if not condition:
        raise ValueError(key)


def read(name):
    with (HERE / name).open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f))


def unique(rows):
    result = {r["nct"]: r for r in rows}
    require(len(rows) == len(result), "duplicate registration")
    return result


def join():
    cohort = [r for r in read("t015/windows.csv") if r["scope"] == "II"]
    require(len(unique(cohort)) == 11 and len({r["asset"] for r in cohort}) == 10, "trial links")
    windows = unique([r for r in cohort if r["window"] == "complete"])
    original = unique(read("versions/versions.csv"))
    review = unique(read("review.csv"))
    require(windows.keys() == original.keys() == review.keys(), "outcome review coverage")
    rows = []
    for folder, file in [("paired","outcomes"), ("omilancor","registry"), ("registry","results")]:
        by_trial = defaultdict(list)
        for r in read(f"{folder}/{file}.csv"):
            by_trial[r["nct"]].append(r)
        require(set(by_trial) == {n for n,r in review.items() if r["evidence"] == folder}, folder)
        for n, group in by_trial.items():
            w, e, v = windows[n], original[n], review[n]
            report = v["report"]
            journal = report == "journal"
            require(journal == (folder == "paired"), n)
            year, ref = v["conference_year"], v["conference_ref"]
            if report == "conference":
                # Conservative when only a conference year is available.
                require(ref and date(int(year), 12, 31) <= date.fromisoformat(w["end_24m"]), n)
            else:
                require(not year and not ref, n)
            require((v["body"] != "NA") == journal and (v["abstract"] != "NA") == journal, n)
            pmid = pub = ""
            if journal:
                pmid, pub = group[0]["pmid"], group[0]["publication"]
                require(all((r["pmid"],r["publication"],r["posted"],r["deadline"]) ==
                        (pmid,pub,w["first_us"],w["end_24m"]) for r in group), n)
                require(date.fromisoformat(pub) <= date.fromisoformat(w["end_24m"]), n)
            elif folder == "omilancor":
                require(all((r["first_result"],r["cutoff"]) == (w["first_us"],w["end_24m"])
                            for r in group), n)
            rows.append(dict(nct=n, asset=w["asset"], linkage=w["linkage"], start=w["first_us"],
                             deadline=w["end_24m"], historical_basis=e["evidence"],
                             early_outcomes=e["outcomes"], early_timing=e["windows"],
                             registry=v["registry_result"], report=report, pmid=pmid,
                             publication=pub, conference_year=year, conference_ref=ref,
                             body=v["body"], abstract=v["abstract"],
                             unresolved_trial_rule=v["decision"], source=f"{folder}/{file}.csv"))
    return sorted(rows, key=lambda r:r["nct"])


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    rows = join()
    counts = Counter(r["report"] for r in rows)
    require(counts == {"not_located":1,"conference":3,"journal":2}, counts)
    buf = io.StringIO(newline="")
    out = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    out.writeheader()
    out.writerows(rows)
    dest = HERE / "results.csv"
    if args.check:
        require(dest.read_text(encoding="utf8") == buf.getvalue(), dest)
    else:
        dest.write_text(buf.getvalue(), encoding="utf8", newline="")
    print("H008", dict(counts), "initial field", sum(
        r["historical_basis"].startswith("original_") for r in rows))


if __name__ == "__main__":
    main()
