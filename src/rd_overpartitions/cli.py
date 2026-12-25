"""Command-line interface."""

from __future__ import annotations

import argparse
import json
import os
import sys
from collections.abc import Sequence
from dataclasses import asdict
from math import gcd

from . import __version__, bijections, core, reproduce
from .core import Overpartition

NOTATION = "A trailing * marks an overlined part: 2*+1 is the overpartition 2-bar + 1."


def _integer(text: str) -> int:
    try:
        return int(text)
    except ValueError:
        raise argparse.ArgumentTypeError(f"expected an integer, got {text!r}") from None


def nonnegative(text: str) -> int:
    """Argument type for n."""
    value = _integer(text)
    if value < 0:
        raise argparse.ArgumentTypeError(f"must be a non-negative integer, got {value}")
    return value


def at_least_two(text: str) -> int:
    """Argument type for s and t."""
    value = _integer(text)
    if value < 2:
        raise argparse.ArgumentTypeError(f"must be an integer >= 2, got {value}")
    return value


def _print_json(payload: object) -> None:
    print(json.dumps(payload, indent=2))


def _as_json(pi: Overpartition) -> dict[str, object]:
    return {
        "text": str(pi),
        "overlined": list(pi.overlined),
        "nonoverlined": list(pi.nonoverlined),
    }


def _count(args: argparse.Namespace) -> int:
    value = core.rd(args.n, args.s, args.t)
    if args.json:
        _print_json({"n": args.n, "s": args.s, "t": args.t, "count": value})
    else:
        print(value)
    return 0


def _list(args: argparse.Namespace) -> int:
    objects = core.rd_overpartitions(args.n, args.s, args.t)
    if args.json:
        items = [_as_json(pi) for pi in objects]
        _print_json(
            {"n": args.n, "s": args.s, "t": args.t, "count": len(items), "overpartitions": items}
        )
    else:
        for pi in objects:
            print(pi)
    return 0


def _table(args: argparse.Namespace) -> int:
    rows = [
        (s, t, core.series_rd(s, t, args.max_n))
        for s in range(2, args.s_max + 1)
        for t in range(2, args.t_max + 1)
    ]
    if args.json:
        _print_json(
            {
                "max_n": args.max_n,
                "rows": [{"s": s, "t": t, "values": values} for s, t, values in rows],
            }
        )
        return 0
    lines = [["s", "t", *(f"n={n}" for n in range(args.max_n + 1))]]
    lines += [[str(s), str(t), *map(str, values)] for s, t, values in rows]
    widths = [max(map(len, column)) for column in zip(*lines, strict=True)]
    for line in lines:
        print("  ".join(cell.rjust(width) for cell, width in zip(line, widths, strict=True)))
    return 0


def _series(args: argparse.Namespace) -> int:
    coefficients = core.series_rd(args.s, args.t, args.max_n)
    if args.json:
        _print_json({"s": args.s, "t": args.t, "max_n": args.max_n, "coefficients": coefficients})
    else:
        for n, value in enumerate(coefficients):
            print(f"{n} {value}")
    return 0


def _bijection(args: argparse.Namespace) -> int:
    chains = [
        bijections.merge_steps(pi, args.s, args.t)
        for pi in core.c_overpartitions(args.n, args.s, args.t)
    ]
    if args.json:
        rows = [
            {"source": _as_json(c[0]), "target": _as_json(c[-1]), "steps": [str(pi) for pi in c]}
            for c in chains
        ]
        _print_json({"n": args.n, "s": args.s, "t": args.t, "count": len(rows), "rows": rows})
        return 0
    print(f"C_{{{args.s},{args.t}}}({args.n}) -> RD_{{{args.s},{args.t}}}({args.n})")
    for chain in chains:
        suffix = "" if len(chain) > 1 else "  (no step)"
        print("  " + " -> ".join(str(pi) for pi in chain) + suffix)
    print(f"{len(chains)} pairs")
    return 0


def _reproduce(args: argparse.Namespace) -> int:
    if args.json:
        results = reproduce.run_all()
        passed = all(result.passed for result in results)
        _print_json({"passed": passed, "checks": [asdict(result) for result in results]})
        return 0 if passed else 1
    results = []
    for key, name, check in reproduce.CHECKS:
        result = reproduce.run_check(key, name, check)
        results.append(result)
        print(f"{'PASS' if result.passed else 'FAIL'}  [{key}] {name}")
        print(f"      {result.comparisons} comparisons; {result.detail}", flush=True)
        for failure in result.failures:
            print(f"      failure: {failure}")
    good = sum(result.passed for result in results)
    print(f"\n{good}/{len(results)} checks passed")
    return 0 if good == len(results) else 1


def build_parser() -> argparse.ArgumentParser:
    """Construct the argument parser."""
    parser = argparse.ArgumentParser(
        prog="rd-overpartitions",
        description=(
            "Exact computations with RD_{s,t}(n), the number of overpartitions of n with no "
            "part divisible by s and fewer than t non-overlined copies of each part "
            "(arXiv:2612.39548v1)."
        ),
        epilog=NOTATION,
    )
    parser.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    commands = parser.add_subparsers(dest="command", required=True, metavar="COMMAND")

    json_flag = argparse.ArgumentParser(add_help=False)
    json_flag.add_argument("--json", action="store_true", help="print JSON instead of text")
    moduli = argparse.ArgumentParser(add_help=False)
    moduli.add_argument("--s", type=at_least_two, required=True, help="regularity, s >= 2")
    moduli.add_argument("--t", type=at_least_two, required=True, help="distinctness, t >= 2")
    size = argparse.ArgumentParser(add_help=False)
    size.add_argument("n", metavar="N", type=nonnegative, help="integer to partition, N >= 0")
    max_n = argparse.ArgumentParser(add_help=False)
    max_n.add_argument("--max-n", type=nonnegative, required=True, help="largest n, >= 0")

    command = commands.add_parser(
        "count", allow_abbrev=False, parents=[size, moduli, json_flag], help="print RD_{s,t}(N)"
    )
    command.set_defaults(run=_count)

    command = commands.add_parser(
        "list",
        allow_abbrev=False,
        parents=[size, moduli, json_flag],
        help="list the overpartitions counted by RD_{s,t}(N)",
        epilog=NOTATION,
    )
    command.set_defaults(run=_list)

    command = commands.add_parser(
        "table",
        allow_abbrev=False,
        parents=[max_n, json_flag],
        help="table of RD_{s,t}(n) for ranges of s, t, n",
    )
    command.add_argument("--s-max", type=at_least_two, required=True, help="largest s, >= 2")
    command.add_argument("--t-max", type=at_least_two, required=True, help="largest t, >= 2")
    command.set_defaults(run=_table)

    command = commands.add_parser(
        "series",
        allow_abbrev=False,
        parents=[moduli, max_n, json_flag],
        help="coefficients of the generating function (1.2), one 'n value' pair per line",
    )
    command.set_defaults(run=_series)

    command = commands.add_parser(
        "bijection",
        allow_abbrev=False,
        parents=[size, moduli, json_flag],
        help="show the correspondence of Theorem 3.2 (needs gcd(s, t) = 1)",
        epilog=NOTATION,
    )
    command.set_defaults(run=_bijection)

    command = commands.add_parser(
        "reproduce", allow_abbrev=False, parents=[json_flag], help="verify the results of the paper"
    )
    command.set_defaults(run=_reproduce)
    return parser


def main(argv: Sequence[str] | None = None) -> int:
    """Entry point. Exit codes: 0 success, 1 failed check, 2 invalid input."""
    parser = build_parser()
    args = parser.parse_args(argv)
    if args.command == "bijection" and gcd(args.s, args.t) != 1:
        parser.error(
            f"bijection requires gcd(s, t) = 1, got gcd({args.s}, {args.t}) = {gcd(args.s, args.t)}"
        )
    try:
        status: int = args.run(args)
        sys.stdout.flush()
    except BrokenPipeError:
        # The reader (e.g. `head`) went away; avoid a second error at interpreter exit.
        os.dup2(os.open(os.devnull, os.O_WRONLY), sys.stdout.fileno())
        return 1
    return status
