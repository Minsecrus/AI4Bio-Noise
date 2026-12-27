"""Check the two CSVs against Table 7 and the aggregate comparison against Tables 5–6."""
import argparse
import csv
import hashlib
from pathlib import Path
import xml.etree.ElementTree as ET


HERE = Path(__file__).resolve().parent
SHA256 = "5d43fbe8591e1ad48b1124b0c872fca029eb2e7ca2fc176867ddb04a57a7087d"
T5 = (904136, 5981, 23960, 68862)
T6 = (12354, 25731, 17578, 992904)  # TP, FN, FP, TN
# Observation index, score, AH, VK, disagreement in published order.
T7 = (
    (41485, 0, 2, 1, 1),
    (41486, 0, 2, 1, 1),
    (47862, 0, 2, 2, 0),
    (47864, 0, 2, 1, 1),
    (47865, 0, 2, 1, 1),
    (47866, 0, 2, 1, 1),
    (47867, 0, 2, 1, 1),
    (47868, 0, 2, 1, 1),
    (47869, 0, 2, 1, 1),
    (47870, 0, 2, 1, 1),
)


def require(ok, message):
    if not ok:
        raise ValueError(message)


def check_source(path):
    raw = path.read_bytes()
    require(hashlib.sha256(raw).hexdigest() == SHA256, "Unexpected JATS SHA-256")
    root = ET.fromstring(raw)
    for field, expected in (("pmcid-ver", "PMC12293725.1"), ("doi", "10.3390/diagnostics15141735")):
        require(root.findtext(f"./front/article-meta/article-id[@pub-id-type='{field}']") == expected,
                f"Unexpected {field}")

    def rows(number):
        table, = root.findall(f".//table-wrap[@id='diagnostics-15-01735-t{number:03d}']")
        require(table.findtext("label") == f"Table {number}", "Unexpected table label")
        return [["".join(cell.itertext()).strip() for cell in row.findall("td")]
                for row in table.findall("./table/tbody/tr")]

    a, b = rows(5), rows(6)
    require([r[0] for r in a] == ["Background (1)", "Vessel (2)"], "Table 5 categories")
    require([r[0] for r in b] == ["True", "False"], "Table 6 rows")
    require([s.split()[1] for r in b for s in r[1:]] == ["(TP)", "(FN)", "(FP)", "(TN)"],
            "Table 6 cell meanings")
    for number, table, expected in ((5, a, T5), (6, b, T6)):
        counts = tuple(int(s.split()[0].replace(",", "")) for r in table for s in r[1:])
        require(counts == expected, f"Table {number} counts")
    require(tuple(tuple(int(s.replace(",", "")) for s in row) for row in rows(7)) == T7,
            "Table 7 pixel data")


def check_example():
    def read(name, fields):
        with (HERE / name).open(encoding="utf-8", newline="") as stream:
            reader = csv.reader(stream, strict=True)
            require(next(reader, []) == fields, f"Unexpected header in {name}")
            return list(reader)

    changes = read("changes.csv", ["record_id", "old_id", "new_id", "stratum"])
    reference = read("reference.csv", ["record_id", "reference_id"])
    require(len({r[0] for r in T7}) == len(T7) == 10, "Expected ten distinct pixels")
    before = after = 0
    for (idx, score, ah, vk, issue), change, ref in zip(T7, changes, reference, strict=True):
        key = f"im0001-{idx}"
        require(score == 0 and ah == 2 and issue == int(ah != vk), f"Invalid source row {key}")
        require(change == [key, "label-2", "label-1", "im0001"], f"Unexpected proposal {key}")
        require(ref == [key, f"label-{vk}"], f"Unexpected reference {key}")
        before += change[1] != ref[1]
        after += change[2] != ref[1]
    require((before, after, after-before) == (9, 1, -8), "Table 7 disagreement counts")
    tp, _, fp, _ = T6
    require((tp+fp, fp-tp) == (29932, 5224), "Table 6 flagged pixels")
    require((sum(T5), sum(T6), sum(T6)-sum(T5)) == (1002939, 1048567, 45628), "Matrix totals")
    require(T5[1]+T5[2] == 29941 and T5[1]+T5[2]-(tp+fp) == 9, "Matrix discrepancy")
    print(f"Verified {len(changes)} proposals. Disagreement changes {after-before:+d} for Table 7, "
          f"{fp-tp:+d} for all {tp+fp} flags in Table 6.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", required=True, help="validate without writing")
    parser.add_argument("--source", type=Path, help="also verify a local PMC12293725.1.xml")
    args = parser.parse_args()
    if args.source is not None:
        check_source(args.source)
    check_example()
