"""File workflow. Only the returned reference IDs supply outcome information."""
from collections import defaultdict
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import random
import secrets
import tempfile

from .sampling import COUNTS, allocate, evaluate, followup, pilot_quotas
from .stats import radius

FIELDS = ("record_id", "old_id", "new_id", "stratum")
REVIEW = ("record_id", "reference_id")
ACTIONS = {"bad": "保留旧 ID", "good": "支持新 ID", "neutral": "另核第三个 ID", "unknown": "保留待查"}
FORMAT = "link-audit/1"


def _csv(data, headers):
    reader = csv.reader(io.StringIO(data.decode("utf-8-sig"), newline=""), strict=True)
    head = next(reader, [])
    if tuple(head) not in headers:
        raise ValueError("表头或列顺序不符，需要 " + " 或 ".join(",".join(h) for h in headers))
    for row in reader:
        if len(row) != len(head) or not all(row):
            raise ValueError(f"第 {reader.line_num} 行有空值或列数错误，未决请在 reference_id 填 ?")
        for field, value in zip(head, row):
            if value == "？":
                raise ValueError(f"第 {reader.line_num} 行请用半角 ? 表示未决")
            if (value != value.strip() or not value.isprintable() or value[0] in "=+-@＝＋－＠"
                    or (value == "?" and field != "reference_id")):
                raise ValueError(f"第 {reader.line_num} 行 {field} 有空白、保留符或不安全的起始字符")
        yield row


def to_csv(header, rows):
    data = io.StringIO(newline="")
    writer = csv.writer(data, lineterminator="\r\n")
    writer.writerow(header)
    writer.writerows(rows)
    return data.getvalue().encode("utf-8-sig")


def _json(data):
    return (json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False, sort_keys=True)+"\n").encode()


def _digest(data):
    return sha256(data).hexdigest()


def _publish(folder, files):
    """Publish only complete new directories. Never edit or replace an earlier run."""
    folder = Path(folder).absolute()
    if folder.exists():
        raise FileExistsError(f"目录已存在，拒绝覆盖 {folder}")
    folder.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=folder.parent) as scratch:
        stage = Path(scratch) / "files"
        stage.mkdir()
        for name, content in files.items():
            (stage / name).write_bytes(content)
        stage.rename(folder)


def _changes(data, method):
    rows, pools = {}, defaultdict(list)
    for row in _csv(data, (FIELDS, FIELDS[:3])):
        rid, old, new = row[:3]
        if rid in rows or old == new:
            raise ValueError(f"{rid} 重复，或新旧 ID 相同")
        group = row[3] if len(row) == 4 and method != "srs" else "全部"
        rows[rid] = (old, new, group)
        pools[group].append(rid)
    if not rows:
        raise ValueError("清单没有记录")
    return rows, {g: sorted(pools[g]) for g in sorted(pools)}


def _draw(pools, quotas, seed, wave):
    # A distinct random stream per wave. Shuffling hides stratum blocks in the task sheet.
    rng = random.Random(f"{FORMAT}/{seed}/{wave}")
    sampled, design = [], []
    for (group, ids), count in zip(pools.items(), quotas, strict=True):
        sampled.extend(rng.sample(ids, count))
        design.append(dict(name=group, size=len(ids), quota=count))
    rng.shuffle(sampled)
    return dict(groups=design, ids=sampled)


def _prepare(data, *, budget, method, seed, alpha, tolerance):
    if type(seed) is not int or seed < 0 or type(tolerance) is not int:
        raise ValueError("种子须为非负整数，容忍上限须为整数条")
    rows, pools = _changes(data, method)
    sizes = list(map(len, pools.values()))
    adaptive = method == "adaptive"
    quotas = pilot_quotas(sizes, budget) if adaptive else allocate(sizes, budget, method)
    width = radius(sizes, quotas, alpha)
    config = dict(budget=budget, method=method, seed=seed, alpha=alpha, tolerance=tolerance)
    plan = dict(format=FORMAT, config=config, changes_sha256=_digest(data), n=len(rows),
                first=_draw(pools, quotas, seed, 1),
                half_width_bound=None if adaptive and sum(quotas) < budget else width)
    return plan, rows, pools


def _task(draw):
    return to_csv(REVIEW, ((rid, "") for rid in draw["ids"]))


def plan_batch(source, out, *, budget, method="srs", seed=None, alpha=0.05, tolerance=0):
    data = Path(source).read_bytes()
    plan, _, _ = _prepare(data, budget=budget, method=method, alpha=alpha, tolerance=tolerance,
                          seed=secrets.randbits(128) if seed is None else seed)
    encoded = _json(plan)
    _publish(out, {"changes.csv": data, "plan.json": encoded,
                   "plan.sha256": (_digest(encoded)+"\n").encode(), "review.csv": _task(plan["first"])})
    return plan


def _restore(folder):
    encoded = (folder / "plan.json").read_bytes()
    if _digest(encoded) != (folder / "plan.sha256").read_text(encoding="ascii").strip():
        raise ValueError("计划指纹不一致，请使用抽样时的原件")
    decoded = json.loads(encoded)
    config = decoded.get("config") if isinstance(decoded, dict) else None
    if not isinstance(config, dict) or set(config) != {"method", "seed", "alpha", "tolerance", "budget"}:
        raise ValueError("计划格式不符")
    restored = _prepare((folder / "changes.csv").read_bytes(), **config)
    if encoded != _json(restored[0]):
        raise ValueError("无法重放计划，请检查冻结清单、工具及 Python 版本")
    return restored


def _read_reviews(data, draw):
    selected = set(draw["ids"])
    answers = {}
    for rid, ref in _csv(data, (REVIEW,)):
        if rid not in selected or rid in answers:
            raise ValueError(f"{rid} 未抽中或重复返回")
        answers[rid] = ref
    if selected != answers.keys():
        raise ValueError("核验表漏行，请保留每一条抽中的记录")
    return answers


def _returned(folder, draw):
    template = (folder / "review.csv").read_bytes()
    complete = folder / "review-complete.csv"
    if complete.exists():
        if template != _task(draw):
            raise ValueError("核验模板已编辑且同时存在 review-complete.csv，无法确定使用哪份答案")
        return complete.name, complete.read_bytes()
    return "review.csv", template


def _outcome(old, new, ref):
    if ref == "?":
        return "unknown"
    if ref == old:
        return "bad"
    return "good" if ref == new else "neutral"


def _counts(rows, pools, answers):
    groups = {g: dict(name=g, size=len(pool), **dict.fromkeys(COUNTS, 0)) for g, pool in pools.items()}
    for rid, ref in answers.items():
        old, new, group = rows[rid]
        groups[group][_outcome(old, new, ref)] += 1
    return list(groups.values())


def _additional(plan, pools, first, answers, data):
    cfg = plan["config"]
    left = {g: [rid for rid in ids if rid not in answers] for g, ids in pools.items()}
    quotas = followup(list(map(len, pools.values())), cfg["budget"], first)
    bound = (None if any(g["unknown"] for g in first) else
             radius([len(ids) for ids in left.values() if ids], [n for n in quotas if n], cfg["alpha"]))
    return dict(plan_sha256=_digest(_json(plan)), pilot_sha256=_digest(data), half_width_bound=bound,
                second=_draw(left, quotas, cfg["seed"], 2))


def next_batch(folder):
    folder = Path(folder)
    plan, rows, pools = _restore(folder)
    if len(plan["first"]["ids"]) == plan["config"]["budget"]:
        raise ValueError("本计划无需追加核验，请直接使用 report")
    _, data = _returned(folder, plan["first"])
    answers = _read_reviews(data, plan["first"])
    stage = _additional(plan, pools, _counts(rows, pools, answers), answers, data)
    _publish(folder / "round2", {"plan.json": _json(stage), "review.csv": _task(stage["second"])})
    return stage


def _actions(rows, answers, draws):
    quotas = [{g["name"]: (g["quota"], g["size"]) for g in wave["groups"]} for wave in draws]
    stages = {rid: i for i, wave in enumerate(draws) for rid in wave["ids"]}
    for rid, ref in sorted(answers.items()):
        old, new, group = rows[rid]
        outcome = _outcome(old, new, ref)
        i = stages[rid]
        yield rid, old, new, group, ref, outcome, ACTIONS[outcome], i+1, *quotas[i][group]


def report_batch(folder, *, verify=False):
    from .render import render
    folder = Path(folder)
    plan, rows, pools = _restore(folder)
    cfg = plan["config"]
    name, data = _returned(folder, plan["first"])
    answers = _read_reviews(data, plan["first"])
    hashes = {"plan.json": _digest(_json(plan)), name: _digest(data)}
    draws = [plan["first"]]
    first = None
    if len(answers) < cfg["budget"]:
        first = _counts(rows, pools, answers)
        stage = _additional(plan, pools, first, answers, data)
        wave = folder / "round2"
        if not wave.is_dir():
            raise ValueError("请先使用 next 并完成第二轮核验")
        if (wave / "plan.json").read_bytes() != _json(stage):
            raise ValueError("试抽答案或追加计划有变，拒绝合并")
        name, data = _returned(wave, stage["second"])
        answers.update(_read_reviews(data, stage["second"]))
        draws.append(stage["second"])
        hashes.update({"round2/plan.json": _digest(_json(stage)), "round2/"+name: _digest(data)})
    result = evaluate(_counts(rows, pools, answers), alpha=cfg["alpha"], tolerance=cfg["tolerance"],
                      pilot=first)
    result.update(method=cfg["method"], hashes=hashes, changes_sha256=plan["changes_sha256"])
    if (folder / "example.json").is_file():
        result["example"] = json.loads((folder / "example.json").read_bytes())
    header = (*FIELDS[:3], "sampling_group", "reference_id", "outcome", "action",
              "round", "draw_n", "pool_n")
    files = {"summary.json": _json(result), "index.html": render(result).encode(),
             "dispositions.csv": to_csv(header, _actions(rows, answers, draws))}
    target = folder / "report"
    if verify:
        for name, content in files.items():
            if (target / name).read_bytes() != content:
                raise ValueError(f"{name} 与当前计划、核验结果或工具版本不符")
    else:
        _publish(target, files)
    return result


def minimum_budget(n, half_width=None, alpha=0.05, *, detect=None):
    """SRS. Both R and N-n are decreasing in n on either side of N/2."""
    if type(n) is not int or n < 1:
        raise ValueError("清单大小须为正整数")
    if detect is not None:
        if half_width is not None or type(detect) is not int or not 1 <= detect <= n:
            raise ValueError("检出目标须为 1 至清单总量间的整数，不能同时指定半宽")
    elif type(half_width) is not int or half_width < 0:
        raise ValueError("半宽须为非负整数条")
    lo, hi = 1, n
    while lo < hi:
        mid = (lo+hi)//2
        bound = radius([n], [mid], alpha)
        # If the interval covers Delta and its length is strictly less than
        # Delta - tolerance, then its lower endpoint must exceed tolerance.
        if (bound <= half_width if detect is None else 2*bound < detect):
            hi = mid
        else:
            lo = mid+1
    return lo, radius([n], [lo], alpha)
