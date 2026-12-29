"""Read-only check of the plotted Figure 2D targets and thesis Figure 28."""
import argparse
import csv
import hashlib
from pathlib import Path
from statistics import mean


BASE = Path(__file__).resolve().parent
RAW = BASE.parents[3] / "data/raw/tier1_fulltext"
GROUPS = ("control", "SLZ1", "NPL3", "PAB1")
CONDITIONS = ("DMSO", "IAA")
# Page coordinates in points and embedded image rows in pixels, top to bottom.
PDF_TICKS = (255.070, 280.901, 306.732, 332.563)
IMAGE_TICKS = (36, 108, 179.5, 251)
IMAGE_COLUMNS = (286, 349, 410, 479, 540, 604, 667, 735)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(name):
    with (BASE / name).open(encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def scale(y, ticks):
    return (ticks[-1] - float(y)) * 6 / (ticks[-1] - ticks[0])


def check_table(rows):
    keys = [(r["group"], r["condition"]) for r in rows]
    require(keys == [(g, c) for g in GROUPS for c in CONDITIONS], "group order")
    for ticks in (PDF_TICKS, IMAGE_TICKS):
        require(all(abs(scale(y, ticks) - label) < 0.014
                    for y, label in zip(ticks, (6, 4, 2, 0))), "axis calibration")
    gaps, differences = [], []
    for r in rows:
        bar, low, high = [scale(r[f"{name}_y_pt"], PDF_TICKS)
                          for name in ("bar", "low", "high")]
        other = scale(r["thesis_bar_y_px"], IMAGE_TICKS)
        for field, value in zip(("bar", "low", "high", "thesis_bar"), (bar, low, high, other)):
            require(r[field] == f"{value:.5f}", (field, r))
        require(0 < low < high < 7 and 0 < bar < 7, r)
        gaps.append(abs(bar - (low + high) / 2))
        differences.append(abs(bar - other))
    require(round(max(gaps), 5) == 0.08264 and keys[gaps.index(max(gaps))] == ("PAB1", "IAA"),
            "largest bar vs point-mean gap")
    require(round(max(differences), 5) == 0.01137, "largest cross-figure gap")
    print(f"Figure 2D: {len(rows)} bars, {2 * len(rows)} unlabelled points. "
          f"Max |bar - point mean| = {max(gaps):.5f}, "
          f"max |bar - Figure 28| = {max(differences):.5f}")


def check_vectors(page, rows):
    words = page.get_text("words")
    groups = sorted((x, word) for x, y, _, _, word, *_ in words
                    if 335 < y < 350 and word in GROUPS)
    require(tuple(label for _, label in groups) == GROUPS, "panel D labels")
    labels = sorted((y, word) for x, y, _, _, word, *_ in words
                    if 277 < x < 283 and 245 < y < 330)
    require([label for _, label in labels] == ["6", "4", "2", "0"], "axis labels")
    require("n = 2 biological repeats" in " ".join(page.get_text().split()), "caption")
    ticks, bars, points = [], [], []
    for path in page.get_drawings():
        rect, items = path["rect"], path["items"]
        if 283 < rect.x0 < rect.x1 < 285 and len(items) == 4:
            ticks.extend(round(a.y, 3) for op, a, b in items if op == "l" and a.y == b.y)
        if not (285 < rect.x0 < rect.x1 < 467 and 240 < rect.y0 < 332 and path["fill"]):
            continue
        if len(items) == 1 and items[0][0] == "re" and abs(rect.y1 - PDF_TICKS[-1]) < 0.001:
            bars.append((rect.x0, rect.x1, rect.y0, round(path["fill"][0], 1)))
        if len(items) == 4 and all(item[0] == "c" for item in items) and max(path["fill"]) == 0:
            points.append(((rect.x0 + rect.x1) / 2, (rect.y0 + rect.y1) / 2))
    require(tuple(sorted(ticks)) == PDF_TICKS, "tick positions")
    require(len(bars) == 8 and len(points) == 16, "panel D paths")
    for r, (left, right, y, shade) in zip(rows, sorted(bars)):
        require(shade == (1 if r["condition"] == "DMSO" else 0.6), "bar fill")
        centers = sorted((cy for cx, cy in points if left < cx < right), reverse=True)
        require(len(centers) == 2, "points per bar")
        for field, value in zip(("bar_y_pt", "low_y_pt", "high_y_pt"), (y, *centers)):
            require(abs(float(r[field]) - value) < 0.0002, (field, r))


def check_raster(doc, rows, fitz):
    page = doc[115]
    require("Figure 28:" in page.get_text(), "thesis caption")
    [(xref, mask)] = [(x, m) for x, m, w, h, *_ in page.get_images() if (w, h) == (974, 336)]
    color, alpha = fitz.Pixmap(doc, xref), fitz.Pixmap(doc, mask)

    def ink(x, stop):
        # Red channel below 128 after compositing the soft mask over white.
        return [y for y in range(stop)
                if (255 - color.pixel(x, y)[0]) * alpha.pixel(x, y)[0] > 127 * 255]

    ticks = ink(268, 256)
    require((ticks[0], ticks[1], mean(ticks[2:-1]), ticks[-1]) == IMAGE_TICKS, "image ticks")
    for r, x in zip(rows, IMAGE_COLUMNS):
        top = ink(x, 245)
        require(2 <= len(top) <= 3 and top[-1] - top[0] == len(top) - 1, ("bar top", x))
        require(mean(top) == float(r["thesis_bar_y_px"]), ("image row", x))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="read-only, also the default")
    parser.add_argument("--verify-local", action="store_true")
    args = parser.parse_args()
    rows = read("targets.csv")
    check_table(rows)
    if args.verify_local:
        import pymupdf as fitz

        sources = read("sources.csv")
        for r in sources:
            path = RAW / r["file"]
            require(hashlib.sha256(path.read_bytes()).hexdigest() == r["sha256"], path)
        article, thesis = [RAW / r["file"] for r in sources]
        with fitz.open(article) as doc:
            check_vectors(doc[4], rows)
        with fitz.open(thesis) as doc:
            check_raster(doc, rows, fitz)
        print("PDF hashes, Figure 2D vectors and Figure 28 raster verified")


if __name__ == "__main__":
    main()
