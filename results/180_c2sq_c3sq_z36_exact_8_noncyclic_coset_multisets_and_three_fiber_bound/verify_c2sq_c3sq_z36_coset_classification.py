"""Exact integer verification for C2^2 x C3^2 vs C36 disjoint coset classification."""
import subprocess
import sys
import tempfile
from functools import lru_cache
from itertools import combinations_with_replacement as cwr
from pathlib import Path


class CheckFail(Exception):
    pass


def ck(cond):
    if not cond:
        raise CheckFail()


def half(x):
    return x >> 1


SIZE = (2, 3, 4, 6, 9, 12, 18, 36)
UNITS = tuple(1 << (5 * i) for i in range(8))


def components(x):
    return tuple((x >> (5 * j)) % 32 for j in range(8))


def volume(x):
    return sum(n * w for n, w in zip(components(x), SIZE))


@lru_cache(None)
def cyclic(a, b):
    order = (1 << a) * pow(3, b)
    fam = {0}
    if order in SIZE:
        fam.add(UNITS[SIZE.index(order)])
    for x, y, children in ((a - 1, b, 2), (a, b - 1, 3)):
        if min(x, y) >= 0:
            fam.update(map(sum, cwr(cyclic(x, y), children)))
    return fam


def ag23_lines():
    return sorted({
        tuple(3 * x + y for x in range(3) for y in range(3) if (a * x + b * y) % 3 == z)
        for a, b in ((0, 1), (1, 0), (1, 1), (1, 2))
        for z in range(3)
    })


def rowtypes(edges):
    masks = {0}
    for e in edges:
        parallel = [j for j, h in enumerate(edges) if h == e or set(h).isdisjoint(e)]
        for x in range(8):
            masks.add(sum(1 << j for i, j in enumerate(parallel) if (x >> i) & 1))
    rows = [(m, sum(1 << x for i, e in enumerate(edges) if (m >> i) & 1 for x in e), 0) for m in masks]
    return rows + [(0, 511, 1)]


def stats(counts):
    return sum(counts), sum(half(y) for y in counts), counts.count(4)


def build_table(rows):
    tab = set()
    for rr in cwr(rows, 4):
        k = sum(row[2] for row in rr)
        h = [sum((row[0] >> j) & 1 for row in rr) for j in range(12)]
        c = [4 - sum((row[1] >> j) & 1 for row in rr) for j in range(9)]
        tab.add((k,) + stats(h) + stats(c))
    return tab


def realize(x, tab):
    two, three, four, six, nine, twelve, eighteen, full = components(x)
    for k, h, hp, hq, _c, cp, cq in tab:
        if k != nine + 2 * eighteen + 4 * full:
            continue
        if h != three + 2 * six + 4 * twelve or hp < six + 2 * twelve or hq < twelve:
            continue
        if cp >= two + 2 * four and cq >= four:
            return True
    return False


def verify_small():
    ck(components(UNITS[2] + 7 * UNITS[1]) == (0, 7, 1, 0, 0, 0, 0, 0))
    ck(volume(UNITS[3] + UNITS[6]) == 24)
    ck(stats([1, 2, 3, 4, 4]) == (14, 6, 2))
    edges = ag23_lines()
    ck(len(edges) == 12 and all(len(e) == 3 for e in edges))
    ck(len(rowtypes(edges)) == 30)
    ck(len(cyclic(2, 2)) == 1488)
    ck(realize(UNITS[4] + UNITS[6], [(3, 0, 0, 0, 9, 0, 0)]))
    ck(not realize(UNITS[3] + UNITS[5], [(0, 6, 2, 1, 18, 8, 0)]))
    ck(not realize(2 * UNITS[0] + UNITS[2], [(0, 0, 0, 0, 12, 3, 1)]))


def verify_full():
    verify_small()
    tab = build_table(rowtypes(ag23_lines()))
    ck(len(tab) == 203)
    cy = cyclic(2, 2)
    outer = {x + u for x in cy for u, w in zip(UNITS, SIZE) if volume(x) + w <= 36} - cy
    mins = [x for x in outer if all(not n or x - u in cy for n, u in zip(components(x), UNITS))]
    ck((len(outer), len(mins)) == (708, 133))
    good = sorted(components(x) for x in mins if realize(x, tab))
    cores = [(6, 5, 2), (7, 7, 0), (8, 5, 1), (10, 5, 0)]
    ck(good == [r + (0,) * 5 for r in cores])
    # All 4 cores have volume 35, so adding 0 or 1 singleton gives exactly 8 multisets across k=13..16.
    by_k = {}
    for r in cores:
        ck(2 * r[0] + 3 * r[1] + 4 * r[2] == 35)
        k0 = sum(r)
        by_k[k0] = by_k.get(k0, 0) + 1
        by_k[k0 + 1] = by_k.get(k0 + 1, 0) + 1
    ck(by_k == {13: 1, 14: 3, 15: 3, 16: 1})


def mutation_specs():
    return [
        ("5 * j)) ", "% 32", "% 2"),
        ("return sum(n ", "* w for n, w in zip", "+ w for n, w in zip"),
        ("if h == e or ", "set(h).isdisjoint(e)", "set(h) == set(e)"),
        ("return sum(counts), ", "sum(half(y) for y in counts)", "sum(counts)"),
        ("(a - 1, b, 2), ", "(a, b - 1, 3)", "(a, b - 1, 2)"),
        ("if k != nine + ", "2 * eighteen", "3 * eighteen"),
        ("or hp < six + ", "2 * twelve", "twelve"),
        ("if cp >= two + ", "2 * four", "four"),
    ]


def run_mutants():
    src = Path(__file__).read_text(encoding="ascii")
    flags = ["-B", "-S", "-O"] if sys.flags.optimize else ["-B", "-S"]
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp).joinpath("mut.py")
        for pre, old, new in mutation_specs():
            anchor = pre + old
            ck(src.count(anchor) == 1)
            out.write_bytes(src.replace(anchor, pre + new, 1).encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(out), "check"], capture_output=True)
            ck(res.returncode == 39 and res.stdout == b"" and res.stderr == b"")
    return len(mutation_specs())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "check":
        try:
            verify_small()
        except CheckFail:
            return 39
        return 0
    verify_full()
    killed = run_mutants()
    print("C2SQ_C3SQ_Z36_VERIFIED | cyclic=1488 | sigs=203 | cores=4 | total_exc=8 | mutants=" + str(killed))
    return 0


if __name__ == "__main__":
    sys.exit(main())
