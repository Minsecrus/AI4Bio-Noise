"""Run with python -m link_audit from the checkout root."""
import argparse
import csv
from datetime import datetime
from math import ceil
from pathlib import Path

from .batch import minimum_budget, next_batch, plan_batch, report_batch
from .render import DECISIONS, number
from .sampling import METHODS


def parse(argv):
    parser = argparse.ArgumentParser(prog="python -m link_audit", description="离线审核一批拟写入的 ID 修改")
    cmds = parser.add_subparsers(dest="command", required=True)
    plan = cmds.add_parser("plan", help="冻结清单并生成第一轮核验表")
    plan.add_argument("changes", type=Path, help="UTF-8 CSV 修改清单")
    plan.add_argument("--budget", type=int, required=True, help="两轮合计核验条数")
    plan.add_argument("--out", required=True, type=Path, help="新建的审核目录")
    plan.add_argument("--seed", type=int, help="非负整数，仅复现用，默认随机生成")
    plan.add_argument("--method", choices=METHODS, default="srs", help="默认 srs 简单随机")
    plan.add_argument("--tolerance", type=int, default=0, help="可容忍的净增条数，默认 0")
    budget = cmds.add_parser("budget", help="按区间半宽或检出目标反推简单随机的固定预算")
    budget.add_argument("--size", type=int, required=True, help="提案总条数")
    goal = budget.add_mutually_exclusive_group(required=True)
    goal.add_argument("--half-width", type=int, help="允许的区间半宽，单位为条")
    goal.add_argument("--detect", type=int, help="要求检出的净增条数，按上限为零规划")
    for cmd in (plan, budget):
        cmd.add_argument("--alpha", type=float, default=0.05, help="双侧风险，默认 0.05")
    for key, label in [("next", "锁定试抽结果，生成第二轮核验表"),
                       ("report", "核对答案并生成报告"), ("verify", "复算并核对已有报告")]:
        cmds.add_parser(key, help=label).add_argument("folder", type=Path, help="第一轮审核目录")
    example = cmds.add_parser("demo", help="用项目内五份示例完整走一遍流程")
    example.add_argument("--out", type=Path, help="新建演示目录，默认放到 audit_runs 下")
    example.add_argument("--open", action="store_true", help="用默认浏览器打开演示")
    return parser.parse_args(argv)


def _bound(width):
    if width == 0:
        print("全查且无未决时，净增条数可以直接确定。")
    elif width is not None:
        print(f"若全部抽中项都能查清，区间半宽至多 {ceil(width*100)/100:,.2f} 条。"
              "靠近上限仍可能证据不足。")


def main(argv=None):
    args = parse(argv)
    try:
        if args.command == "budget":
            count, width = minimum_budget(args.size, args.half_width, args.alpha, detect=args.detect)
            print(f"简单随机抽样满足该保守界的最小预算为 {count:,} / {args.size:,} 条。")
            if args.detect:
                print(f"固定一次抽样、核验无误且无未决，净增至少 {args.detect:,} 条时，"
                      f"按零上限暂停的概率至少为 1 − {args.alpha}。")
            _bound(width)
        elif args.command == "plan":
            plan = plan_batch(args.changes, args.out, budget=args.budget, method=args.method,
                              seed=args.seed, alpha=args.alpha, tolerance=args.tolerance)
            first = len(plan["first"]["ids"])
            print(f"已冻结 {plan['n']:,} 条提案。请仅交付 {args.out / 'review.csv'}，本轮 {first} 条。")
            print("按独立来源填写 reference_id，未决填 ? 。")
            print("填完后使用", "next" if first < args.budget else "report", args.out)
            _bound(plan["half_width_bound"])
        elif args.command == "next":
            stage = next_batch(args.folder)
            print(f"请核验剩余 {len(stage['second']['ids'])} 条，填写 {args.folder / 'round2' / 'review.csv'}")
            if stage["half_width_bound"] is None:
                print("试抽有未决，不能沿用无未决时的半宽保证。")
            _bound(stage["half_width_bound"])
        elif args.command == "demo":
            from .demo import demo
            out = args.out or Path("audit_runs") / datetime.now().strftime("demo-%Y%m%d-%H%M%S-%f")
            for result in demo(out).values():
                label = "仅比较十例" if result["example"].get("reader") else DECISIONS[result["decision"]]
                print(result["example"]["title"], label, result["low"], "至", result["high"])
            index = (out / "index.html").resolve()
            print(index)
            if args.open:
                import webbrowser
                webbrowser.open(index.as_uri())
        else:
            result = report_batch(args.folder, verify=args.command == "verify")
            if args.command == "verify":
                print("复算与三份报告文件一致。")
            label = "仅比较十例" if result.get("example", {}).get("reader") else DECISIONS[result["decision"]]
            print(label, "净增", number(result["estimate"], True),
                  "区间", result["low"], "至", result["high"], "未决", result["unknown"])
            print((args.folder / "report" / "index.html").resolve())
    except (OSError, ValueError, csv.Error, OverflowError) as exc:
        raise SystemExit(f"审核未完成。{exc}") from exc


if __name__ == "__main__":
    main()
