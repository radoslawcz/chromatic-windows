"""Find and verify extremal local equality bounds in periodic words."""
import argparse
import json
from pathlib import Path

from checker import verify


def compact_summary(cert):
    t, k, s = (cert[key] for key in ("colors", "radius", "gap"))
    if t > k:
        return f"period_length={k+1}  cycle through {k+1} distinct colors once"
    q = t-1
    m, r = divmod(s, q)
    if not r:
        return f"period_length={t*m}  cycle through {t} colors in runs of {m}"
    return (f"period_length={t*s}  cycle through {t} colors, repeating "
            f"{r} of length {m+1}, then {q-r} of length {m}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="action", required=True)
    solve = commands.add_parser("solve", help="find a bound and a periodic witness")
    solve.add_argument("--colors", type=int, required=True)
    weight = solve.add_mutually_exclusive_group(required=True)
    weight.add_argument("--radius", type=int, help="unit weights at distances 1 through k")
    weight.add_argument("--weights", help="comma-separated integer weights at distances 1,2,...")
    solve.add_argument("--method", choices=("auto", "unit", "diagram", "gaps", "binary", "orbits"), default="auto")
    solve.add_argument("--max-states", type=int, default=20000, help="limit for each search graph")
    solve.add_argument("--max-nodes", type=int, default=1200000, help="limit for decision diagram search")
    solve.add_argument("--out", type=Path, help="write the complete checkable JSON certificate")
    compact = commands.add_parser("compact", help="solve a unit-weight radius using a succinct run schedule")
    compact.add_argument("--colors", type=int, required=True)
    compact.add_argument("--radius", type=int, required=True)
    compact.add_argument("--out", type=Path, help="write a certificate without expanding the word")
    check = commands.add_parser("verify", help="check a saved certificate without running discovery")
    check.add_argument("certificate", type=Path)
    future = commands.add_parser("future", help="find an optimal binary continuation at sharp unit-weight prices")
    future.add_argument("--history", required=True, help="last k bits, oldest first (length sets the radius)")
    future.add_argument("--colors", type=int, required=True, help="alphabet size for the supporting prices")
    args = parser.parse_args()
    try:
        if args.action == "future":
            from fractions import Fraction
            from two_runs import best_future
            from unit_runs import run_candidate
            if args.colors < 2 or not args.history or set(args.history)-{"0", "1"}:
                raise ValueError("need at least two colors and a nonempty binary history")
            k = len(args.history)
            if args.colors > k:
                slope, hole, scale = 0, 0, 1
            else:
                _, _, slope, hole, scale = run_candidate(args.colors, k)
            cost, word = best_future(list(map(int, args.history)), slope, hole, scale)
            print(f"radius={k}  alpha={Fraction(slope-hole,scale)}  beta={Fraction(hole,scale)}")
            print(f"cost={cost}  length={len(word)}  future={''.join(map(str,word)) or '(stop)'}")
            return
        if args.action == "verify":
            cert = json.loads(args.certificate.read_text())
        elif args.action == "compact":
            from unit_runs import compact_certificate
            cert = compact_certificate(args.colors, args.radius)
        else:
            from discover import solve as discover
            weights = ([1] * args.radius if args.radius is not None
                       else [int(w) for w in args.weights.split(",")])
            if min(args.max_states, args.max_nodes) <= 0:
                raise ValueError("search limits must be positive")
            cert = discover(args.colors, weights, args.method, args.max_states, args.max_nodes)
        lower, upper, transitions = verify(cert)
        if args.action in ("solve", "compact") and args.out:
            args.out.write_text(json.dumps(cert, separators=(",", ":")) + "\n")
        if cert["format"] == "chromatic-windows-compact-v1":
            print(f"colors={cert['colors']}  radius={cert['radius']}  gap={cert['gap']}")
            print(f"optimum={upper}  exact={lower == upper}")
            print(compact_summary(cert))
            return
        print(f"colors={cert['colors']}  radius={len(cert['weights'])}  method={cert['proof']['kind']}")
        if cert["proof"]["kind"] == "two-block":
            checks = f"checked_run_and_gap_terms={2*(len(cert['weights'])+1)}"
        else:
            checks = f"checked_transitions={transitions}"
        print(f"lower={lower}  upper={upper}  exact={lower == upper}  {checks}")
        word = cert["word"]
        display = " ".join(map(str, word[:48])) + (" ..." if len(word) > 48 else "")
        print(f"period_length={len(word)}  word={display}")
    except (OSError, ValueError, ZeroDivisionError, KeyError, TypeError) as err:
        parser.exit(2, f"error: {err}\n")


if __name__ == "__main__":
    main()
