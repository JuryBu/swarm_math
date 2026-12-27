from __future__ import annotations

import argparse
import ast
import hashlib
import itertools
import math
import numbers
import random
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(flag, message):
    if not flag:
        raise ValueError(message)


def data(q, den):
    check(len(q) >= 2, "dimension")
    check(all(a > 0 for a in q), "positive drift")
    check(math.gcd(*q) == 1, "primitive numerators")
    check(den >= 1, "denominator")
    return tuple(a * den for a in q), sum(q) * den


def prescore(x, drift):
    return tuple(a + b for a, b in zip(x, drift))


def admissible(s):
    peak = max(s)
    return tuple(i for i, v in enumerate(s) if v == peak)


def choose(s, policy):
    ties = admissible(s)
    if policy == 0:
        return ties[0]
    if policy == 1:
        return ties[-1]
    if policy == 2:
        mask = sum(1 << i for i in ties)
        return ties[mask % len(ties)]
    check(policy == 3, "policy")
    rank = sum((2 * i + 1) * a for i, a in enumerate(s)) + min(s)
    return ties[rank % len(ties)]


def pay(s, w, unit):
    return tuple(a - (unit if i == w else 0) for i, a in enumerate(s))


def step(x, drift, unit, policy):
    s = prescore(x, drift)
    w = choose(s, policy)
    return pay(s, w, unit), w


def orbit(q, den, x, policy):
    drift, unit = data(q, den)
    seen, states, wins = {}, [], []
    while x not in seen:
        check(len(states) < 1000000, "simulation guard (not a proof bound)")
        seen[x] = len(states)
        states.append(x)
        x, w = step(x, drift, unit, policy)
        wins.append(w)
    first = seen[x]
    return first, states[first:], wins[first:]


def peak_min(rows):
    return min(max(row) for row in rows)


def above(a, h, unit):
    return a > h - unit


def in_window(a, h, unit):
    return above(a, h, unit) and a <= h


def difference(start, end):
    return tuple(b - a for a, b in zip(start, end))


def cycle_certificate(q, den, cyc, wins):
    drift, unit = data(q, den)
    period, block = len(cyc), sum(q)
    check(period % block == 0, "torus period")
    rows = [prescore(x, drift) for x in cyc]
    h = peak_min(rows)
    t = next(j for j, row in enumerate(rows) if max(row) == h)
    for i in range(len(q)):
        check(wins.count(i) * block == period * q[i], "cycle balance")
    check(all(above(a, h, unit) for s in rows for a in s), "global strict floor")
    check(all(in_window(a, h, unit) for a in rows[t]), "pivot window")
    other = rows[(t + block) % period]
    d = difference(rows[t], other)
    check(all(v % unit == 0 for v in d), "integer displacement")
    check(all(v >= 0 for v in d), "no coordinate can fall")
    check(sum(d) == 0 and other == rows[t], "pin phase")
    check(period == block, "least period from first repeat")
    return t, h


def oracle(q, den, x, policy):
    # Separate rational calculation; tie selection does not call choose().
    total = sum(q)
    scores = [Fraction(v, total * den) + Fraction(a, total) for v, a in zip(x, q)]
    tied = [i for i in range(len(q)) if all(scores[i] >= r for r in scores)]
    ints = [int(v * total * den) for v in scores]
    if policy == 0:
        idx = 0
    elif policy == 1:
        idx = len(tied) - 1
    elif policy == 2:
        idx = sum(2 ** i for i in tied) % len(tied)
    else:
        idx = (sum(ints[i] * (i + i + 1) for i in range(len(q))) + min(ints)) % len(tied)
    winner = tied[idx]
    scores[winner] -= 1
    return tuple(int(v * total * den) for v in scores), winner


def core():
    for bad, den in [((1,), 1), ((0, 1), 1), ((-1, 2), 1), ((2, 4), 1), ((1, 2), 0)]:
        try:
            data(bad, den)
        except ValueError:
            continue
        raise ValueError("accepted invalid parameters")
    check(data((2, 3), 4) == ((8, 12), 20), "exact scaling")
    for s in itertools.product(range(-2, 3), repeat=3):
        q = (1, 2, 3)
        x = tuple(v - a for v, a in zip(s, q))
        for p in range(4):
            check(step(x, q, 6, p) == oracle(q, 1, x, p), "rational transition oracle")
    check(choose((3, 3, 1, 0), 3) != choose((3, 3, 2, 0), 3), "state rule not merely a tie-set rule")
    check(not above(-2, 3, 5) and above(-1, 3, 5), "strict left endpoint")
    check(in_window(3, 3, 5) and not in_window(4, 3, 5), "closed right endpoint")
    check(peak_min(((0, 7), (4, 3))) == 4, "minimum of maxima")
    check(difference((4, 2), (7, 1)) == (3, -1), "signed displacement")
    drift, unit = data((1, 1), 1)
    a = step((0, 0), drift, unit, 0)[0]
    b = step((0, 2), drift, unit, 0)[0]
    check(a == (-1, 1) and b == (1, 1), "integer translation witness")
    check(b != (a[0], a[1] + 2), "noncommutation")
    first, cyc, wins = orbit((1, 2), 1, (30, -30), 0)
    check(first == 15 and cyc == [(0, 0), (1, -1), (-1, 1)] and wins == [1, 0, 1], "tail and cycle")
    check(cycle_certificate((1, 2), 1, cyc, wins) == (0, 2), "minimum witness")
    # A nonstationary choice at zero can produce the four-state walk 0,A,0,B.
    nonmap = [(0, 0), (-1, 1), (0, 0), (1, -1)]
    for t, w in enumerate((0, 1, 1, 0)):
        s = prescore(nonmap[t], drift)
        check(w in admissible(s) and pay(s, w, unit) == nonmap[(t + 1) % 4], "history boundary")
    check(nonmap[1] != nonmap[3], "not two-periodic")
    # A real counterexample to checking integer displacement at every transient point.
    x = (30, -30)
    for _ in range(3):
        x = step(x, (1, 2), 3, 0)[0]
    check(difference((30, -30), x) == (-6, 6), "nonzero transient displacement")


def sweep():
    rng = random.Random(1305)
    for m in range(2, 6):
        counts = [0, 0, 0, 0, 0, 0, 0]
        digest = hashlib.sha256()
        for q in itertools.product(range(1, 5), repeat=m):
            if math.gcd(*q) != 1:
                continue
            counts[0] += 1
            for case in range(6):
                den = m + 1 if case == 2 else 1
                unit = sum(q) * den
                if case == 0:
                    x = (0,) * m
                elif case == 1:
                    x = tuple(-a for a in q)
                elif case == 2:
                    x = tuple(den * rng.randint(-unit, unit) + j for j in range(m))
                elif case == 3:
                    x = tuple(rng.randint(-3 * unit, 3 * unit) for _ in q)
                elif case == 4:
                    x = tuple((17 if j % 2 == 0 else -17) * unit for j in range(m))
                else:
                    x = tuple(rng.randint(-2, 2) for _ in q)
                for policy in range(4):
                    f, c, w = orbit(q, den, x, policy)
                    cycle_certificate(q, den, c, w)
                    d, _ = data(q, den)
                    tied = sum(len(admissible(prescore(y, d))) > 1 for y in c)
                    if case == 2:
                        check(tied == 0, "distinct residues modulo den")
                    counts[1] += 1
                    counts[2] += f + len(c)
                    counts[3] += tied
                    counts[4] += int(case == 2)
                    counts[5] = max(counts[5], f)
                    counts[6] += int(case == 4)
                    digest.update(bytes([len(c), sum(w) % 256, f % 256]))
        print("m=%d vectors=%d orbits=%d steps=%d cycle_ties=%d generic=%d max_tail=%d high=%d"
              % tuple([m] + counts))
        print("trace=" + digest.hexdigest())


# The source of each test subject is physically edited and executed in another interpreter.
MUTATIONS = [
    ("len(q) >= 2", "len(q) >= 1"),
    ("a > 0 for a in q", "a >= 0 for a in q"),
    ("math.gcd(*q) == 1", "math.gcd(*q) >= 1"),
    ("den >= 1", "den >= 0"),
    ("a * den for a in q", "a + den for a in q"),
    ("q), sum(q) * den", "q), max(q) * den"),
    ("a + b for a, b in zip(x, drift)", "a - b for a, b in zip(x, drift)"),
    ("peak = max(s)", "peak = min(s)"),
    ("if v == peak", "if v <= peak"),
    ("return ties[0]", "return ties[-1]"),
    ("return ties[-1]", "return ties[0]"),
    ("mask = sum(1 << i for i in ties)", "mask = sum(1 << (i + 1) for i in ties)"),
    ("ties[mask % len(ties)]", "ties[(mask + 1) % len(ties)]"),
    ("+ min(s)", "+ max(s)"),
    ("(2 * i + 1) * a", "(2 * i + 2) * a"),
    ("a - (unit if i == w else 0)", "a + (unit if i == w else 0)"),
    ("unit if i == w else 0", "unit if i != w else 0"),
    ("w = choose(s, policy)", "w = choose(x, policy)"),
    ("first = seen[x]", "first = seen[x] + 1"),
    ("states[first:], wins[first:]", "states[first:-1], wins[first:-1]"),
    ("min(max(row) for row in rows)", "max(max(row) for row in rows)"),
    ("min(max(row) for row in rows)", "min(min(row) for row in rows)"),
    ("a > h - unit", "a >= h - unit"),
    ("a <= h", "a < h"),
    ("b - a for a, b in zip(start, end)", "a - b for a, b in zip(start, end)"),
    ("period, block = len(cyc), sum(q)", "period, block = len(cyc), sum(q) + 1"),
    ("period * q[i]", "period * q[i] + 1"),
    ("(t + block) % period", "(t + block + 1) % period"),
    ("s = prescore(x, drift)", "s = tuple(x)"),
    ("return pay(s, w, unit), w", "return pay(s, w, unit), (w + 1) % len(x)"),
]


def mutation_run():
    raw = Path(__file__).read_text(encoding="ascii")
    prefix, sep, suffix = raw.partition("# The source of each test subject")
    check(bool(sep), "partition")
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp, "changed.py")
        for idx, (old, new) in enumerate(MUTATIONS, 1):
            check(prefix.count(old) == 1, "ambiguous edit " + str(idx))
            edited = prefix.replace(old, new) + sep + suffix
            target.write_bytes(edited.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            trial = subprocess.run(cmd + [str(target), "--core"], capture_output=True)
            check(trial.returncode != 0 and b"ValueError:" in trial.stderr, "surviving edit " + str(idx))
            print("mutant %02d caught" % idx)
    print("physical mutants: %d/%d" % (len(MUTATIONS), len(MUTATIONS)))


def graph_sweep():
    # All simple directed cycles, not merely sampled choices, in these reachable graphs.
    for m in range(2, 6):
        for kind in range(2):
            q = (1,) * m if kind == 0 else (1,) * (m - 1) + (2,)
            drift, unit = data(q, 1)
            root = (0,) * m if kind == 0 else tuple(-a for a in q)
            states = [root]
            ids = {root: 0}
            edges = []
            for state in states:
                s = prescore(state, drift)
                arcs = []
                for w in admissible(s):
                    dest = pay(s, w, unit)
                    if dest not in ids:
                        ids[dest] = len(states)
                        states.append(dest)
                    arcs.append((ids[dest], w))
                edges.append(arcs)
            found = []
            for base in range(len(states)):
                def visit(path, wins):
                    for dest, w in edges[path[-1]]:
                        if dest == base:
                            cert = [states[i] for i in path]
                            cycle_certificate(q, 1, cert, wins + [w])
                            found.append(len(path))
                        elif dest > base and dest not in path:
                            visit(path + [dest], wins + [w])
                visit([base], [])
            check(found and set(found) == {sum(q)}, "all simple cycles")
            if kind == 0:
                check(len(found) == math.factorial(m), "uniform simple cycles")
            print("graph m=%d kind=%d states=%d arcs=%d simple_cycles=%d" %
                  (m, kind, len(states), sum(map(len, edges)), len(found)))


def audit_source():
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    check(b"\r" not in raw and raw.endswith(b"\n"), "LF")
    check(all(len(line) <= 115 for line in src.splitlines()), "line width")
    tree = ast.parse(src, feature_version=(3, 9))
    forbidden = (ast.Div, ast.Assert)
    check(not any(isinstance(node, forbidden) for node in ast.walk(tree)), "disallowed syntax")
    check(not any(isinstance(node, ast.Constant) and isinstance(node.value, numbers.Number)
                  and not isinstance(node.value, int)
                  for node in ast.walk(tree)), "non-integer literal")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--core", action="store_true")
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    core()
    if args.core:
        return
    audit_source()
    if args.mutate:
        mutation_run()
    else:
        sweep()
        graph_sweep()
    print("PASS")


if __name__ == "__main__":
    main()
