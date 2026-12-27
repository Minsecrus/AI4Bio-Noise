"""Read the immutable public eLife S3 file and reproduce per-plate summaries (stdlib)."""
import argparse
import csv
import hashlib
import io
import re
import statistics as st
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
FILENAME = "elife-60352-supp3.xlsx"
URL = "https://pmc-oa-opendata.s3.amazonaws.com/PMC7746236.1/" + FILENAME
SHA = "1a796da5a6e8a46d49cc40e49251a7b0488af30f0c21f1d8701714ec8b1a9bd3"
SOURCE = HERE.parents[1] / "data/raw/tier1_fulltext/H013" / FILENAME
OUTPUT = HERE / "data/plates.csv"
# Nominal batch IDs only. The second date is a serial value with ambiguous day/month order.
DATES = {"21/01/2016 23:00": 1, "42554.958333333336": 2, "21/04/2016 00:00": 3}
HEADER = "Barcode Date_Created Scan_ID Date_Scanned Cell_ID COSMIC_ID Cell_Line_Name Seeding_Density Drugset_ID Assay Duration Position Tag Drug_ID Drug_Name Concentration Intensity".split()


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def raw_rows(path):
    require(hashlib.sha256(path.read_bytes()).hexdigest() == SHA, "附件与登记的 SHA-256 不符")
    with ZipFile(path) as z:
        sheets = ET.fromstring(z.read("xl/workbook.xml")).find("{*}sheets")
        require(len(sheets) == 1 and sheets[0].get("name") == "GP_Supplementary_Table_S3", "工作表名改变")
        strings = ["".join(t.itertext()) for t in ET.fromstring(z.read("xl/sharedStrings.xml"))]
        with z.open("xl/worksheets/sheet1.xml") as sheet:
            for _, row in ET.iterparse(sheet):
                if not row.tag.endswith("}row"):
                    continue
                index = int(row.get("r"))
                if index > 1:
                    values = []
                    for i, c in enumerate(row):
                        v = c.findtext("{*}v")
                        if v is None:
                            continue
                        require(c.get("r") == f"{chr(65 + len(values))}{index}", f"原表 {index} 行缺列")
                        values.append(strings[int(v)] if c.get("t") == "s" else v)
                    require(len(values) == 17, "列数改变")
                    if index == 2:
                        require(values == HEADER, "表头改变")
                    else:
                        yield values
                row.clear()


def extract(path):
    names, plates, scans = {}, {}, {}
    controls, signals = defaultdict(list), defaultdict(dict)
    seen = set()
    for r in raw_rows(path):
        plate, batch, cell, tag = r[0], DATES[r[1]], r[4], r[12]
        require(plates.setdefault(plate, (batch, cell)) == (batch, cell), "板标识冲突")
        require(scans.setdefault(plate, r[2]) == r[2], "扫描号冲突")
        key = (plate, r[11])
        require(key not in seen, f"重复位置 {key}")
        seen.add(key)
        if tag == "NC-1":
            controls[plate].append(int(r[16]))
        elif re.fullmatch(r"L\d+-D[1-7]-S", tag):
            drug = r[13]
            require(names.setdefault(drug, r[14]) == r[14], "药物编号冲突")
            level = tag.split("-")[1]
            require(level not in signals[plate, drug], "重复信号")
            signals[plate, drug][level] = int(r[16])
    require((len(seen), len(plates), len(set(scans.values())), len(names)) == (58652, 86, 86, 26),
            f"原始汇总不符 {len(seen)}, {len(plates)}, {len(set(scans.values()))}, {len(names)}")
    counts = Counter(plates.values())
    require(len(counts) == 30 and set(counts.values()) == {2, 3}, "技术重复不符")
    out = io.StringIO()
    wr = csv.writer(out, lineterminator="\n")
    wr.writerow("batch,plate,cell,drug,n_reference,reference_sum,reference_median,signal_sum,signal_median".split(","))
    for plate, (batch, cell) in sorted(plates.items()):
        ref = controls[plate]
        require(len(ref) == 126 and min(st.median(ref), sum(ref)) > 0, "对照数或分母异常")
        for drug in sorted(names):
            sig = list(signals[plate, drug].values())
            require(len(sig) == 7, f"记录不全 {plate} {drug}")
            wr.writerow([batch, plate, cell, drug, len(ref), sum(ref), st.median(ref), sum(sig), st.median(sig)])
    return out.getvalue()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    parser.add_argument("--download", action="store_true", help="仅在缺少原件时下载，核对哈希后保存")
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.download and not args.source.exists():
        with urllib.request.urlopen(URL, timeout=90) as reply:
            data = reply.read()
        require(hashlib.sha256(data).hexdigest() == SHA, "公开附件版本有变化")
        args.source.parent.mkdir(parents=True, exist_ok=True)
        args.source.write_bytes(data)
    text = extract(args.source)
    if args.check:
        require(OUTPUT.read_text(encoding="utf-8") == text, "plates.csv 与原始附件不符")
    else:
        OUTPUT.parent.mkdir(exist_ok=True)
        OUTPUT.write_text(text, encoding="utf-8", newline="\n")
    print("H014 原表 58,652 行，86 板，2,236 条板内汇总")


if __name__ == "__main__":
    main()
