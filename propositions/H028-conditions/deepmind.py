"""Audit Google figure denominators. Derive approximate TM-scores from heights, never fill missing bars."""
from statistics import mean, median

SPAN = 422.4
ZERO = 578.9


def check_image(path, rows):
    from PIL import Image
    with Image.open(path) as image:
        if image.size != (2048, 701):
            raise ValueError("Expected original figure dimensions")
        for row in rows:
            for side in ("baseline", "agent"):
                if row["target"] == "H2424" and side == "baseline":
                    continue  # N/S is a textual annotation, not a bar.
                x = int(row[side+"_x"])
                y = next(y for y in range(155, 577) if image.getpixel((x, y))[0] < 225)
                if y != int(row[side+"_y"]):
                    raise ValueError(f"Different bar for {row['target']} {side}")


def scores(rows):
    def convert(y):
        return (ZERO - int(y) - .5) / SPAN
    if ([r["target"] for r in rows if not r["baseline_y"]] != ["H2424"]
            or len({r["target"] for r in rows}) != len(rows)):
        raise ValueError("Check missingness and target identity against the figure")
    values = []
    for row in rows:
        y, z = row["baseline_y"], row["agent_y"]
        values.append(dict(target=row["target"], case=row["case"], baseline=convert(y) if y else "",
                           agent=convert(z), difference=(int(y) - int(z))/SPAN if y else ""))
    return values


def summarize(rows):
    paired = [r for r in rows if r["difference"] != ""]
    panels = dict(paired=paired, highlighted=[r for r in paired if r["case"]],
                  remaining=[r for r in paired if not r["case"]])
    for name, block in panels.items():
        diffs = [r["difference"] for r in block]
        yield dict(group=name, pairs=len(block), baseline=mean(r["baseline"] for r in block),
                   agent=mean(r["agent"] for r in block), mean_change=mean(diffs), median_change=median(diffs),
                   share_of_total=sum(diffs)/sum(r["difference"] for r in paired),
                   up=sum(d > 0 for d in diffs), down=sum(d < 0 for d in diffs),
                   min_1px=mean(diffs)-2/SPAN, max_1px=mean(diffs)+2/SPAN)


def kinome(rows):
    for row in rows:
        for method in ("afk", "pssm", "random"):
            a, b = float(row[method+"_raw"]), float(row[method+"_context"])
            yield dict(cohort=row["cohort"], sites=row["sites"], pairs=row["pairs"], model=method,
                       raw_mtkr=a, context_mtkr=b, decrease=a-b, relative_decrease=(a-b)/a)


def ablation_coords(pdf_path):
    """Extract Fig. 2c geometric objects from this PDF version, in PDF points."""
    import pymupdf
    models = ("no_lora", "no_pairwise_ranking", "no_motif", "no_cropping",
              "no_self_training", "no_agentic_filter")
    with pymupdf.open(pdf_path) as pdf:
        boxes = [obj["rect"] for obj in pdf[4].get_drawings()]
        ticks = sorted(b.x0 for b in boxes if 130 < b.x0 < 193 and abs(b.width) < .01
                       and abs(b.y0 - 385.92) < .02 and abs(b.height - 2.09) < .02)
        marks = sorted((b for b in boxes if 119 < b.x0 < 190 and 267 < b.y0 < 380
                        and abs(b.height - 4.656) < .02 and abs(b.width - 4.656) < .02), key=lambda b: b.y0)
        if len(ticks) != 4 or len(marks) != 6:
            raise ValueError("Check Fig. 2c layout")
        for name, mark in zip(models, marks):
            y = (mark.y0 + mark.y1) / 2
            bar, = [b for b in boxes if 119 < b.x0 < b.x1 < 194 and abs(b.y0-y) < .01 and b.height < .01]
            values = ticks + [y, bar.x0, (mark.x0 + mark.x1)/2, bar.x1]
            keys = ("minus15", "minus7_5", "zero", "plus7_5", "row_y", "left", "point", "right")
            yield dict(omitted=name, **{k: f"{v:.3f}" for k, v in zip(keys, values)})


def ablations(rows):
    for r in rows:
        scale = 22.5 / (float(r["plus7_5"])-float(r["minus15"]))
        def change(key):
            return (float(r[key])-float(r["zero"])) * scale
        yield dict(omitted=r["omitted"], sites=617, relative_change_pct=change("point"),
                   lower_pct=change("left"), upper_pct=change("right"))


def audit(data, raw, read, verify):
    bars = read(data / "casp_pixels.csv")
    coords = read(data / "kinome_fig2c.csv")
    if verify:
        check_image(raw / "figure-1-tm-scores.png", bars)
        if list(ablation_coords(raw / "afk.pdf")) != coords:
            raise ValueError("The AFK figure has changed")
    table = scores(bars)
    counts, = read(data / "negative_counts.csv")
    n, removed, kept = (int(counts[k]) for k in ("candidate_decoys", "removed", "retained"))
    if n != removed + kept:
        raise ValueError("Negative counts do not balance")
    return dict(casp_scores=table, casp_summary=list(summarize(table)),
                kinome_filter=[dict(**counts, removed_fraction=removed/n)],
                kinome_ranks=list(kinome(read(data/"kinome.csv"))), kinome_ablations=list(ablations(coords)))
