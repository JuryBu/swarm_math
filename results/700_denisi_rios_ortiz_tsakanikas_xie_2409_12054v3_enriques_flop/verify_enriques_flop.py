"""Finite arithmetic checks for the wall, cover, and canonical-character arguments.

Not a proof of the complex-geometric results; see the accompanying mathematical note.
No external data. Run with -B -S or -B -S -O, optionally appending --mutate.
"""
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Rejected(Exception):
    pass


def check(condition, label):
    if not condition:
        raise Rejected(label)


def pairing(x, y):
    return x[0] * y[0] - sum(a * b for a, b in zip(x[1:], y[1:]))  # m01


def root(d, k, sheet, i, j):
    v = [0] * (1 + d * k)
    v[1 + sheet * k + i] = 1  # m02
    v[1 + sheet * k + j] = -1  # m03
    return tuple(v)


def rotate(v, k):
    return v[:1] + v[-k:] + v[1:-k]  # m04


def total(orbit):
    return tuple(sum(coords) for coords in zip(*orbit))  # m05


def supporting(k, d, sheet):
    v = list(range(1, k + 1)) * d
    v[sheet * k + 1] = v[sheet * k]  # m06
    return (1 + sum(v),) + tuple(v)


def wall_checks():
    counts = [0, 0, 0]
    for d, k in itertools.product((2, 3, 4, 6), (2, 3, 4)):
        roots = [(a, i, j, root(d, k, a, i, j))
                 for a in range(d) for i, j in itertools.combinations(range(k), 2)]
        chamber_vectors = []
        for p in itertools.permutations(range(1, k + 1)):
            v = (1 + d * sum(p),) + tuple(p) * d  # m07
            check(rotate(v, k) == v and pairing(v, v) > 0, "source ample model")
            chamber_vectors.append((v, p))
            counts[0] += 1
        for a, i, j, w in roots:
            check(pairing(w, w) == -2 and sum(w) == 0, "primitive wall")
            orbit = [w]
            for step in range(1, d):
                orbit.append(rotate(orbit[-1], k))  # m08
                check(orbit[-1] == root(d, k, (a + step) % d, i, j), "sheet cycle")
            norm = total(orbit)
            check(len(set(orbit)) == d and rotate(orbit[-1], k) == w, "order")
            check(pairing(w, norm) == -2 and pairing(norm, norm) == -2 * d, "restricted wall")
            for v, p in chamber_vectors:
                c = pairing(v, w)
                check(c == p[j] - p[i] and c != 0, "open chamber avoids all root hyperplanes")
                check(pairing(v, norm) == d * c, "restriction scales degree")
                counts[1] += 1
        for a in range(d):
            l = supporting(k, d, a)
            zeros = {(s, i, j) for s, i, j, w in roots if pairing(l, w) == 0}
            check(zeros == {(a, 0, 1)} and pairing(l, l) > 0, "exposed rational wall")
            check(all(pairing(l, w) >= 0 for s, i, j, w in roots), "nef model")
            counts[2] += 1
    return tuple(counts)


def add_sheet(s, g, d):
    return (s + g) % d  # m09


def hol_order(a, d):
    return d // math.gcd(a, d)  # m10


def subgroup(step, d):
    return set(range(0, d, step))  # m11


def cover_checks():
    rows = [0, 0, 0, 0]
    for d in range(2, 19):
        for h in range(1, d + 1):
            if d % h:
                continue
            stabilizer = subgroup(h, d)
            orbit = {g % h for g in range(d)}  # m12
            check(len(stabilizer) * h == d and len(orbit) == h, "orbit-stabilizer")
            check((len(orbit) == d) == (stabilizer == {0}), "unique full-degree connected cover")
            rows[0] += 1
        for g in range(d):
            fixed = [s for s in range(d) if add_sheet(s, g, d) == s]
            check(len(fixed) == (0 if g else d), "all powers act freely")
            order = hol_order(g, d)
            check(order * g % d == 0 and all(j * g % d != 0 for j in range(1, order)), "order")
            for m in range(1, 5):
                n = d * m - 1  # m13
                top = n * g % d  # m14
                check(top == (-g) % d and hol_order(top, d) == order, "top form character")
                multiplicities = [0] * d
                for j in range(n + 1):
                    multiplicities[(g * j) % d] += 1  # m15
                support = set(range(0, d, math.gcd(g, d)))
                check({x for x in range(d) if multiplicities[x]} == support, "eigencharacters")
                check(all(multiplicities[x] * order == n + 1 for x in support), "balanced trace")
                rows[1] += 1
            for t in range(d):
                check(add_sheet(add_sheet(1, g, d), t, d) == (1 + g + t) % d, "torsor law")
                rows[2] += 1
        for n in range(1, 3 * d + 1):
            counts = [0] * d
            for j in range(n + 1):
                counts[j % d] += 1  # m16
            check((len(set(counts)) == 1) == ((n + 1) % d == 0), "index divisibility boundary")
            rows[3] += 1
    return tuple(rows)


def perm3(v, step):
    for _ in range(step % 3):
        v = ((v << 1) & 7) | (v >> 2)  # m17
    return v


def inc(v, h):
    return sum((v >> i & 1) * (h >> i & 1) for i in range(3)) % 2 == 0  # m18


def lift(s, x, g, d):
    t = add_sheet(s, g, d)
    return t, perm3(x, t - s)  # m19


def incidence_checks():
    # Over F_2, nonzero triples label both projective points and projective covectors.
    pts = range(1, 8)
    flags = [(v, h) for v in pts for h in pts if inc(v, h)]
    check(len(flags) == 21 and all(not inc(v, 1) if v & 1 else inc(v, 1) for v in pts), "flags")
    check(all(sum(inc(v, h) for h in pts) == 3 for v in pts), "fibers")
    check([perm3(v, 1) for v in (1, 2, 4)] == [2, 4, 1], "basis chart relabeling")
    nflags = 0
    for d in (2, 3, 4, 6):
        for s, g in itertools.product(range(d), repeat=2):
            for v, h in flags:
                t, vp = lift(s, v, g, d)
                u, hp = lift(s, h, g, d)
                check(t == u and inc(vp, hp), "incidence descent")
                check(perm3(vp, -t) == perm3(v, -s), "point chart")
                check(perm3(hp, -u) == perm3(h, -s), "dual chart")
                check(((u, hp) == (s, h)) == (g == 0), "no fixed dual point")
                check(lift(t, vp, -g, d) == (s, v), "inverse on points")
                nflags += 1
    return nflags


def verify():
    w = wall_checks()
    c = cover_checks()
    f = incidence_checks()
    print("wall (invariant chamber samples, nonzero pairings, exposed faces):", *w)
    print("cover (subgroups, character rows, torsor tests, index boundaries):", *c)
    print("equivariant incidence flags checked:", f)
    print("PASS: finite models only; the geometric theorem is not computed.")


CHANGES = (
    ("m01", "y[0] - sum", "y[0] + sum"),
    ("m02", "= 1 ", "= -1 "),
    ("m03", "= -1 ", "= 1 "),
    ("m04", "v[-k:] + v[1:-k]", "v[1:-k] + v[-k:]"),
    ("m05", "sum(coords)", "max(coords)"),
    ("m06", "v[sheet * k] ", "v[sheet * k] + 1 "),
    ("m07", "tuple(p) * d", "tuple(reversed(p)) * d"),
    ("m08", "rotate(orbit[-1], k)", "orbit[-1]"),
    ("m09", "s + g", "s - g"),
    ("m10", "d // math.gcd(a, d)", "math.gcd(a, d)"),
    ("m11", "range(0, d, step)", "range(1, d, step)"),
    ("m12", "g % h", "g % d"),
    ("m13", "d * m - 1", "d * m + 1"),
    ("m14", "n * g", "(n + 1) * g"),
    ("m15", "(g * j) % d", "(g + j) % d"),
    ("m16", "j % d", "0"),
    ("m17", "((v << 1) & 7) | (v >> 2)", "((v << 2) & 7) | (v >> 1)"),
    ("m18", "range(3)", "range(2)"),
    ("m19", "t - s", "s - t"),
)


def mode():
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    return flags


def mutate():
    code = Path(__file__).read_bytes().decode("ascii")
    with tempfile.TemporaryDirectory(prefix="enriques-wall-") as td:
        for tag, old, new in CHANGES:
            lines = code.splitlines(keepends=True)
            idx = [i for i, line in enumerate(lines) if line.rstrip().endswith("# " + tag)]
            check(len(idx) == 1 and lines[idx[0]].count(old) == 1, "unique mutation target " + tag)
            lines[idx[0]] = lines[idx[0]].replace(old, new)
            child = Path(td, tag + ".py")
            child.write_bytes("".join(lines).encode("ascii"))
            env = dict(os.environ)
            env["WALL_CHECK_MODE"] = ",".join(mode())
            proc = subprocess.run([sys.executable, *mode(), str(child), "--child"], env=env, capture_output=True)
            check(proc.returncode == 9 and proc.stdout.startswith(b"REJECT ") and proc.stderr == b"", tag)
            print(tag + ": " + proc.stdout.decode("ascii").strip())
    print("physical one-line mathematical changes rejected:", len(CHANGES))


def main():
    args = sys.argv[1:]
    if args == ["--child"]:
        if ",".join(mode()) != os.environ.get("WALL_CHECK_MODE"):
            return 8
    elif args not in ([], ["--mutate"]):
        return 2
    try:
        verify()
        if args == ["--mutate"]:
            mutate()
    except Rejected as exc:
        print("REJECT " + str(exc))
        return 9
    return 0


if __name__ == "__main__":
    sys.exit(main())
