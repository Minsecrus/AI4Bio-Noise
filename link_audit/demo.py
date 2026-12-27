"""Offline examples using the same plan, return and scoring steps as a real batch."""
import csv
import json
from pathlib import Path
from tempfile import TemporaryDirectory

from .batch import FIELDS, REVIEW, plan_batch, report_batch, to_csv
from .render import overview

HERE = Path(__file__).resolve().parent
UPSTREAM = HERE.parent / "propositions" / "H019-review-dependence" / "results"
READER = HERE / "examples" / "second_reader"


def _read(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def _profiles():
    matched = _read(UPSTREAM / "matched.csv")
    edge = next(row for row in _read(UPSTREAM / "conditional.csv") if row["x"] == "364")
    for key, letter, label, delta in [("a", "A", "甲", -3611), ("edge", "B", "临界", -1),
                                      ("b", "B", "乙", 1455)]:
        blocks = []
        for row in matched:
            vote = row["vote"]
            if row["profile"] == letter and vote.count("1") >= 2:
                good = int(edge["G111" if vote == "111" else "G011"] if key == "edge" else row["G"])
                blocks.append((vote, good, int(row["total"])-good, 0))
        note = "同一票簿的整数构造，多数通过的提案按票型计数展开，仅作流程测试。"
        yield key, blocks, dict(title=f"多数通过的提案 · {label}", short=label, truth=delta, note=note)
    blocks = [(r["vote"], int(r["sourceG"])+int(r["modelG"]), int(r["B"]), int(r["S"]))
              for r in _read(UPSTREAM / "patterns.csv")
              if (r["panel"], r["seed"], r["scenario"]) == ("prism", "1701", "gap50")]
    yield "prism", blocks, dict(title="PRISM 模拟 · 全部 50,665 条提案", truth=33761,
                                note="历史读数模拟的计数展开。保留所有票型，按赞成票数比例抽查 500 条。"
                                     "若全部写入，模拟中会净增 33,761 条错链。")


def _expand(blocks):
    changes, reference = [], {}
    # IDs encode only a position. Align the same vote slots across alternative assignments.
    for vote, good, bad, neutral in sorted(blocks):
        for pos in range(good+bad+neutral):
            rid = f"R{len(changes)+1:06}"
            changes.append((rid, "old", "new", f"{vote.count('1')} 票"))
            reference[rid] = "new" if pos < good else "old" if pos < good+bad else "other"
    return to_csv(FIELDS, changes), reference


def _run(folder, source, reference, budget, method, info):
    plan = plan_batch(source, folder, budget=budget, method=method, seed=1701)
    # Only the sampled IDs are returned. The full answer is never supplied to the estimator.
    answers = ((rid, reference[rid]) for rid in plan["first"]["ids"])
    (folder / "review-complete.csv").write_bytes(to_csv(REVIEW, answers))
    (folder / "example.json").write_text(json.dumps(info, ensure_ascii=False), encoding="utf-8")
    return report_batch(folder)


def demo(out):
    out = Path(out).absolute()
    if out.exists():
        raise FileExistsError(f"拒绝覆盖已有目录 {out}")
    out.parent.mkdir(parents=True, exist_ok=True)
    results = {}
    with TemporaryDirectory(dir=out.parent) as scratch:
        root = Path(scratch) / "demo"
        source = Path(scratch) / "source.csv"
        for name, blocks, info in _profiles():
            changes, reference = _expand(blocks)
            source.write_bytes(changes)
            if sum(b-g for _, g, b, _ in blocks) != info["truth"]:
                raise ValueError(f"示例与来源计数不一致 {name}")
            method = "proportional" if name == "prism" else "srs"
            results[name] = _run(root / name, source, reference, 500, method, info)
        ref = {row["record_id"]: row["reference_id"] for row in _read(READER / "reference.csv")}
        info = dict(title="同图十个像素 · 与第二位标注者比较", truth=-8, reader=True,
                    note="假设翻转表 7 的十个标签，与第二位标注者的不一致减少 8 个。"
                         "表 6 全部 29,932 个标疑像素若同样翻转，反而增加 5,224 个。"
                         "第二位标注者参与上游计算，十例不能代表总体或独立真值。")
        results["reader"] = _run(root / "reader", READER / "changes.csv", ref, 10, "srs", info)
        reader = results["reader"]
        if (reader["n"], reader["bad"], reader["good"]) != (10, 1, 9):
            raise ValueError("第二标注者示例与表 7 不一致")
        (root / "index.html").write_bytes(overview(results).encode())
        root.rename(out)
    return results
