"""Independent check of PRISM primary and MFI analyses from four original CSV files.

Uses NumPy. Does not import the extractor, prediction routines or report generator.
The queries for each complete group share every possible subset of training IDs.
"""

import argparse
import csv
import hashlib
import itertools
import math
import re
import statistics
from collections import Counter, defaultdict
from decimal import Decimal
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[2] / "data/raw/tier1_fulltext/H014-prism"
HASHES = {
    "cell-line-info": "c17174f48264fea0adb3eb4b2b1f2daf61b83999b0db6e4965338e3bd6a9fde2",
    "replicate-treatment-info": "00a6021d06c28c18035fbea9539499c8032b89c80fc2a9aef544e83114600fdf",
    "logfold-change": "b15c36e90d9cccbd7caaa21c0c2b910cbadf6c4416457e781650f03412703f13",
    "primary-mfi": "a97166f56122b417e2d658c324e2782bde29172144c9bc71b0bf1b25fb389a77",
}
EXCLUDE = set("A375 HCT15 MHHES1 C32 A549 SW620 U2OS PC14 SNUC2B HT29".split())
METHODS = ("1NN", "3NN", "mean")


def require(ok, message):
    if not ok:
        raise ValueError(message)


def source(root, label):
    path = root / f"primary-screen-{label}.csv"
    require(hashlib.sha256(path.read_bytes()).hexdigest() == HASHES[label], str(path))
    return path.open("r", encoding="utf-8-sig", newline="")


def key(label, identifier):
    return hashlib.sha256(f"H014P:{label}:{identifier}".encode()).digest()


def primary_drugs(root, headers):
    # Each location must be the same treatment in exactly one of each X1/X2/X3.
    wells = defaultdict(list)
    with source(root, "replicate-treatment-info") as f:
        for r in csv.DictReader(f):
            if (r["screen_id"] == "HTS" and r["perturbation_type"] == "experimental_treatment"
                    and Decimal(r["dose"]) == Decimal("2.5")):
                wells[r["compound_plate"], r["well"]].append(r)
    candidates = []
    for (plate, well), rows in wells.items():
        names = tuple(f"{plate}_X{j}:{well}::HTS" for j in (1, 2, 3))
        if sorted(r["column_name"] for r in rows) != list(names) or not headers.issuperset(names):
            continue
        keys = {(r["broad_id"], r["name"], r["smiles"]) for r in rows}
        if len(keys) != 1:
            continue
        broad, name, smiles = keys.pop()
        if any(v in ("", "NA") for v in (broad, name, smiles)):
            continue
        candidates.append((plate, broad, names, tuple(broad.split("-")[:2]), name.casefold(), smiles))
    frequencies = [Counter(row[k] for row in candidates) for k in (3, 4, 5)]
    plates = defaultdict(list)
    for plate, broad, names, *values in candidates:
        if all(freq[v] == 1 for freq, v in zip(frequencies, values)):
            plates[plate].append((key("drug", broad), names))
    return {plate: [names for _, names in sorted(items)[:26]]
            for plate, items in sorted(plates.items()) if len(items) >= 26}


def mfi_matrix(root, cells, drugs):
    """Recompute plate-specific log ratios with no information from other replicates."""
    vehicles = defaultdict(list)
    with source(root, "replicate-treatment-info") as f:
        for r in csv.DictReader(f):
            if r["screen_id"] == "HTS" and r["perturbation_type"] == "vehicle_control":
                vehicles[r["detection_plate"]].append(r["column_name"])
    ratios = np.full((len(cells), len(drugs), 26, 3), np.nan)
    position = {cell: i for i, cell in enumerate(cells)}
    with source(root, "primary-mfi") as f:
        rows = csv.reader(f)
        index = {s: i for i, s in enumerate(next(rows))}
        require(len(index) == 17059, "MFI header")
        for r in rows:
            if r[0] not in position:
                continue
            line = position.pop(r[0])
            for plate, (name, items) in enumerate(drugs.items()):
                for j in range(3):
                    controls = [r[index[c]] for c in vehicles[f"{name}_X{j+1}"]]
                    numbers = (float(v) for v in controls if v not in ("", "NA"))
                    valid = [v for v in numbers if math.isfinite(v) and v > 0]
                    if len(valid) < 16:
                        continue
                    baseline = statistics.median(valid)
                    for drug, triplet in enumerate(items):
                        value = r[index[triplet[j]]]
                        if value not in ("", "NA") and float(value) > 0:
                            ratios[line, plate, drug, j] = math.log2(float(value)/baseline)
    require(not position, "Missing MFI cell ID")
    return ratios


def primary_panels(root):
    cells = set()
    with source(root, "cell-line-info") as f:
        for r in csv.DictReader(f):
            name = re.sub("[^A-Z0-9]", "", r["ccle_name"].split("_")[0].upper())
            if (r["passed_str_profiling"] == "TRUE" and r["row_name"] == r["depmap_id"]
                    and name not in EXCLUDE):
                cells.add(r["row_name"])
    with source(root, "logfold-change") as f:
        rows = csv.reader(f)
        header = next(rows)
        index = {s: i for i, s in enumerate(header)}
        require(len(header) == len(index) == 14082, "Column IDs")
        drugs = primary_drugs(root, set(index))
        cols = [index[col] for items in drugs.values() for triplet in items for col in triplet]
        matrix = {}
        for r in rows:
            if r[0] in cells:
                require(r[0] not in matrix and len(r) == len(header), "Cell IDs")
                matrix[r[0]] = [float(r[i]) if r[i] not in ("", "NA") else np.nan for i in cols]
    require(matrix.keys() == cells, "Cell metadata")
    order = sorted(cells, key=lambda c: key("cell", c))
    values = np.asarray([matrix[c] for c in order]).reshape(len(cells), len(drugs), 26, 3)
    require(len(drugs) == 13 and len(cells) == 559, "PRISM primary pool")
    mfi = mfi_matrix(root, order, drugs)
    included = set()
    for j, plate in enumerate(drugs):
        complete = np.flatnonzero(np.isfinite(values[:, j]).all(axis=(1, 2)))
        print(plate, "complete cells", len(complete), "included groups", len(complete)//10, flush=True)
        if len(complete) < 10:
            continue
        # ID order inside each group determines how equal distances are sorted.
        keep = complete[:len(complete)//10*10].reshape(-1, 10)
        group = np.take_along_axis(keep, np.argsort(np.asarray(order)[keep], axis=1), axis=1)
        included.update(group.flat)
        # Every main group is complete in the pinned MFI release. Check the intersection.
        require(np.isfinite(mfi[group, j]).all(), f"MFI sample changed for {plate}")
        yield "main", plate, values[group, j].transpose(0, 3, 2, 1)
        yield "mfi", plate, mfi[group, j].transpose(0, 3, 2, 1)
    require(len(included) == 450, "Distinct cell count")


def enumerate_groups(x, k):
    """x axes: group, replicate, 26 drugs, 10 cells. Returns C, F, uniform by model."""
    subsets = np.array(list(itertools.combinations(range(10), k)))
    hit = (np.arange(10)[:, None, None] == subsets).any(axis=2)
    require(np.all(hit.sum(axis=1)*10 == k*len(subsets)), "Inclusion frequency")
    # Explicit feature deletion avoids using the target, including in a full distance matrix.
    delta = (x[..., :, None] - x[..., None, :]) ** 2
    distances = np.stack([np.delete(delta, j, axis=2).sum(axis=2) for j in range(26)], axis=2)
    # Sort the k training objects separately for each query and training subset.
    near = distances[..., subsets].argsort(axis=-1, kind="stable")[..., :3]
    train = x[..., subsets]
    labels = np.take_along_axis(train[..., None, :, :], near, axis=-1)
    estimates = (labels[..., 0], labels.mean(axis=-1), train.mean(axis=-1)[..., None, :])
    output = []
    for pred in estimates:
        losses = sum((pred - np.roll(x, shift, axis=1)[..., None]) ** 2 for shift in (1, 2)) / 2
        first, second = (losses[..., mask].mean(axis=(2, 3)) for mask in (~hit, hit))
        direct = losses.mean(axis=(2, 3, 4))
        np.testing.assert_allclose(direct, first*(1-k/10) + second*k/10, rtol=1e-12)
        output.append(np.stack([first, second, direct], axis=-1))
    return np.stack(output, axis=2)


def recompute(root):
    for endpoint, plate, samples in primary_panels(root):
        for k in (8, 4):
            values = np.concatenate([enumerate_groups(samples[i:i+3], k)
                                     for i in range(0, len(samples), 3)])
            yield (endpoint, plate, k), values


def compare(results, path):
    """Check every primary panel and the first group against rounded published means."""
    expected = {}
    for (endpoint, plate, k), scores in results.items():
        samples = {endpoint: scores}
        if endpoint == "main":
            samples["common"] = scores
        if endpoint == "main" and plate == "PREP001":
            samples["first"] = scores[:1]
        for design, subset in samples.items():
            for source_id, matrix in enumerate(subset.mean(axis=0), 1):
                for model, row in zip(METHODS, matrix):
                    expected[design, plate, source_id, k, model] = len(subset), row
    checked = 0
    with path.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            if r["design"] not in {"main", "first", "mfi", "common"}:
                continue
            identifier = r["design"], r["panel"], int(r["source"]), int(r["k"]), r["model"]
            require(identifier in expected, f"Unexpected or repeated row {identifier}")
            n, row = expected.pop(identifier)
            require(n == int(r["blocks"]), f"Wrong denominator {identifier}")
            clean, forced = float(r["heldout_mse"]), float(r["exposed_mse"])
            mixed = clean + int(r["k"]) / 10 * (forced - clean)
            np.testing.assert_allclose(row, [clean, forced, mixed], rtol=0, atol=1e-12,
                                       err_msg=str(identifier), equal_nan=False)
            checked += 1
    require(not expected, f"Missing rows {list(expected)[:3]}")
    print(f"PRISM independent enumeration verified {checked} rows.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=SOURCE)
    args = parser.parse_args()
    results = dict(recompute(args.source))
    require(len(results) == 9*2*2, "Primary panel count")
    for name, k in itertools.product(("main", "mfi"), (8, 4)):
        values = np.concatenate([scores for (endpoint, _, budget), scores in results.items()
                                 if endpoint == name and k == budget])
        require(values.shape == (93, 3, 3, 3), "Primary group count")
        summary = values.mean(axis=(0, 1))
        print(f"{name}, k={k}, {len(values)*260} combinations, 1NN / mean - 1 on unseen: "
              f"{summary[0, 0]/summary[2, 0]-1:+.6%}")
    compare(results, HERE / "errors.csv")


if __name__ == "__main__":
    main()
