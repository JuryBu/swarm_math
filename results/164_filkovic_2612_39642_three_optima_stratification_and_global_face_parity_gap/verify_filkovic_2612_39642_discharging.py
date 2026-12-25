import ast
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path


class Reject(Exception):
    pass


def eq(a, b, tag):
    if a != b:
        raise Reject(tag)


def ceiln(n, c):
    return divmod(n + c - 1, c)[0] if c else 0


def caps(d):
    a = 0 if d < 18 else (2 if d == 18 else 3)  # m06
    b = 0 if d < 16 else (3 if d == 16 else 8)  # m07
    c = 4 if d == 14 else (6 if d == 16 else 10)  # m08
    return a, b, c


def budget(h, o, t, z, a, b, c):
    kh, ko, kt, kz = ceiln(h, a), ceiln(o, b), ceiln(t, c), ceiln(z, 12)
    k = kh + ko + kt + kz  # m09
    w = 6 * kh + 4 * ko + 2 * kt  # m10
    return h + o + t + z + (max(k, w) if k >= 2 else 0)  # m11


def score(h, o, t, z):
    return 61 * h + 31 * o + 13 * t + z  # m12


def local():
    eq(caps(14), (0, 0, 4), "cap")
    eq(caps(16), (0, 3, 6), "cap")
    eq(caps(18), (2, 8, 10), "cap")
    eq(caps(20), (3, 8, 10), "cap")
    eq(budget(0, 0, 0, 24, 3, 8, 10), 26, "buffer")
    eq(budget(0, 0, 8, 2, 0, 0, 4), 14, "buffer")
    eq(budget(3, 0, 0, 0, 3, 8, 10), 3, "buffer")
    eq(score(1, 1, 1, 1), 106, "price")
    rows = []
    for d in range(14, 26, 2):
        a, b, c = caps(d)
        best = -1
        for h in range(d + 1 if a else 1):
            for o in range(d - h + 1 if b else 1):
                for t in range(d - h - o + 1):
                    for z in range(d - h - o - t + 1):
                        if budget(h, o, t, z, a, b, c) <= d:
                            best = max(best, score(h, o, t, z))
        rows.append(best)
        if d > 14:
            eq(24 * (59 * d - 720 - best) >= d, True, "global-gap")
        eq(best <= 59 * d - 720, True, "charge")
    eq(rows, [106, 188, 310, 400, 434, 496], "table")
    eq(59 * 14 - 720, score(0, 0, 8, 2), "tight")
    eq(61 <= 31 * 3 and 2 * 31 <= 31 * 3 and 5 * 13 <= 31 * 6, True, "tail")
    eq(24 * ((59 - 31) * 26 - 720) >= 26, True, "tail")
    eq(24 * (59 - 31) > 1, True, "tail-slope")
    eq(divmod(10, 4), (2, 2), "incompatible")
    eq(14 * 12 + 24, 192, "global-gap")
    eq(7 * 960 * 59, 21 * 18880, "global-gap")


def paths(s):
    edges = []
    v = 4
    routes = [(0, 1, divmod(s, 2)[0]), (2, 3, divmod(s, 2)[0])] * 2
    routes += [(0, 2, 12 - s), (1, 3, 12 - s)]  # m13
    lines = []
    for u, z, length in routes:
        seq = [u] + list(range(v, v + length - 1)) + [z]  # m14
        v += length - 1
        start = len(edges)
        edges.extend(zip(seq, seq[1:]))
        lines.append(frozenset(range(start, len(edges))))
    return edges, lines


def graph():
    for s in (6, 8, 10):
        edges, lin = paths(s)
        norm = {tuple(sorted(e)) for e in edges}
        vs = set(itertools.chain.from_iterable(edges))
        eq((len(vs), len(norm), len(edges)), (22, 24, 24), "graph")
        core = [(0, 1), (2, 3), (0, 1), (2, 3), (0, 2), (1, 3)]
        cycles = []
        for mask in range(1, 64):
            deg = [0] * 4
            used = []
            for i, (u, v) in enumerate(core):
                if mask & (1 << i):
                    deg[u] += 1
                    deg[v] += 1
                    used.append(i)
            if any(i not in (0, 2) for i in deg) or mask == 15:
                continue
            cyc = frozenset().union(*(lin[i] for i in used))
            cycles.append(cyc)
        eq(sorted(map(len, cycles)), [s, s] + [24 - s] * 4, "cycles")
        for c, d in itertools.combinations(cycles, 2):
            x = set(itertools.chain.from_iterable(edges[i] for i in c))
            y = set(itertools.chain.from_iterable(edges[i] for i in d))
            if x & y:
                eq(len(x | y) >= 17, True, "small")
                eq(len(x & y) != 1, True, "lobe")
            else:
                eq(len(x | y) + (12 - s) - 1 >= 17, True, "barbell")
        sizes = [len(lin[0] | lin[2]), len(lin[1] | lin[3])]
        sizes += [len(lin[0] | lin[1] | lin[4] | lin[5]), len(lin[2] | lin[3] | lin[4] | lin[5])]
        eq(sizes, [s, s, 24 - s, 24 - s], "faces")


def run():
    local()
    graph()


MUT = [
    ("06", "else 3)", "else 4)"),
    ("07", "else 8)", "else 7)"),
    ("08", "4 if", "5 if"),
    ("09", "+ kz", "+ 0"),
    ("10", "2 * kt", "1 * kt"),
    ("11", "k >= 2", "k >= 1"),
    ("12", "61 * h", "60 * h"),
    ("12", "31 * o", "30 * o"),
    ("12", "13 * t", "12 * t"),
    ("12", "+ z", "+ 2 * z"),
    ("13", "12 - s", "13 - s"),
    ("14", "length - 1", "length"),
]


def mutants():
    src = Path(__file__).read_bytes()
    eq(src.isascii() and 13 not in src and src.endswith(bytes([10])), True, "source-format")
    lines = src.decode("ascii").splitlines()
    eq(max(map(len, lines)) <= 115, True, "width")
    eq(all(c not in src for c in (bytes([47]), bytes([92]), bytes([42, 42]))), True, "punctuation")
    tree = ast.parse(src)
    eq(any(isinstance(t, ast.Assert) for t in ast.walk(tree)), False, "unguarded")
    eq(any(isinstance(t, ast.Constant) and isinstance(t.value, float) for t in ast.walk(tree)), False, "number")
    eq(b".bit" + b"_count" not in src, True, "api")
    checked = 0
    with tempfile.TemporaryDirectory() as tmp:
        for ix, (tag, old, new) in enumerate(MUT):
            ids = [i for i, line in enumerate(lines) if line.endswith("# m" + tag)]
            eq(len(ids), 1, "mutation-site")
            k = ids[0]
            eq(old in lines[k], True, "mutation-token")
            seq = lines.copy()
            seq[k] = seq[k].replace(old, new, 1)
            name = Path(tmp).joinpath("case" + str(ix) + ".py")
            name.write_bytes(bytes([10]).join(s.encode("ascii") for s in seq) + bytes([10]))
            for opt in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + opt + [str(name), "child"]
                res = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=45)
                if res.returncode != 23 or res.stderr or not res.stdout.startswith(b"REJECT "):
                    raise Reject("mutant-" + str(ix + 1) + "-" + tag)
            checked += 1
    return checked


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        run()
        if sys.argv[1:] != ["child"]:
            n = mutants()
            print("FILKOVIC_DISCHARGING_GLOBAL_GAP: PASS")
            print("Independent physical mutations, both modes rejected:", n)
        return 0
    except Reject as err:
        print("REJECT", err)
        return 23


if __name__ == "__main__":
    sys.exit(main())
