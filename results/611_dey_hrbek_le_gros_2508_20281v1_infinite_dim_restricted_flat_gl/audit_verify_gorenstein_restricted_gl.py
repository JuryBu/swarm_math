"""Independent finite homogeneous-strand experiments over the field with two elements.
Run with no arguments for the cases. Add --mutate for physical negative controls.
Finite computations are not a proof for unrestricted noetherian rings.
"""
import itertools
import math
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path


class Failure(Exception):
    pass


def eq(x, y, tag):
    if x != y:
        raise Failure("%s: %r != %r" % (tag, x, y))


def rank_basis(columns):
    piv = {}
    keep = []
    for col in columns:
        work = set(col)
        while work:
            top = max(work)
            if top not in piv:
                piv[top] = work
                keep.append(col)
                break
            work.symmetric_difference_update(piv[top])
    return keep


def rank(columns):
    return len(rank_basis(columns))


def toggle(vec, row):
    if row in vec:
        vec.remove(row)
    else:
        vec.add(row)


@lru_cache(None)
def mons(d, j):
    if j < 0:
        return ()
    if d == 0:
        return ((),) if j == 0 else ()
    return tuple((h,) + t for h in range(j + 1) for t in mons(d - 1, j - h))


@lru_cache(None)
def wedges(e, i):
    return tuple(itertools.combinations(range(e), i))


# d polynomial coordinates, epsilon absent if s=-1; otherwise
# epsilon squared and x[0],...,x[s-1] times epsilon are zero.
# kill is a tuple of coordinates set to zero in the coefficient module.
def basis(d, s, kill, j):
    if j < 0:
        return ()
    eps = (0, 1) if s >= 0 else (0,)
    return tuple((v, x) for v in eps for x in mons(d, j - v)
                 if not any(x[i] for i in kill) and not (v and any(x[:s])))


def act(d, s, kill, i, m):
    ep, x = m
    if i == d:
        if ep or any(x[:s]):  # M01
            return None
        return (1, x)  # M02
    if i in kill or (ep and i < s):  # M03
        return None
    y = list(x)
    y[i] += 1  # M04
    return (ep, tuple(y))


def chain_check(mats):
    for i in range(2, len(mats)):
        for col in mats[i].values():
            v = set()
            for w in col:
                eq(w in mats[i - 1], True, "boundary in target")
                v.symmetric_difference_update(mats[i - 1][w])
            eq(v, set(), "d squared")


def kos(d, s, kill, top):
    e = d + int(s >= 0)  # M05
    hom = [0] * (e + 1)
    for n in range(top + 1):
        mats = []
        for i in range(e + 1):
            mat = {}
            for w in wedges(e, i):
                for m in basis(d, s, kill, n - i):
                    out = set()
                    for t, v in enumerate(w):
                        u = act(d, s, kill, v, m)
                        if u is not None:
                            toggle(out, (w[:t] + w[t + 1:], u))
                    mat[w, m] = out
            mats.append(mat)
        chain_check(mats)
        ranks = [rank(z.values()) for z in mats] + [0]
        for i, mat in enumerate(mats):
            hom[i] += len(mat) - ranks[i] - ranks[i + 1]  # M06
    return tuple(hom)


def last(h):
    return max((i for i, n in enumerate(h) if n), default=-1)  # M07


def test_k():
    cases = 0
    for d in range(4):
        for s in [-1] + list(range(d + 1)):
            # s=d is precisely D semidirect its residue field.
            # For s<d, append ordinary polynomial variables to this example.
            e = d + (s >= 0)
            dep = d if s < 0 else d - s  # M08
            ring = kos(d, s, (), e + 1)
            b = last(ring)
            eq(b, e - dep, "Koszul depth")
            eq(ring[0], 1, "residue")
            if s == -1:
                eq(ring, (1,) + (0,) * d, "regular Koszul resolution")
            else:
                # Exact sequence of Koszul complexes for the epsilon-ideal and
                # polynomial quotient. Connecting map sends [epsilon wedge] to epsilon.
                model = tuple([1] + [math.comb(s + 1, i) if i <= s + 1 else 0
                                     for i in range(1, e + 1)])
                eq(ring, model, "idealization Koszul vector")
            for a in range(dep + 1):
                cut = tuple(range(d - a, d))  # M09
                y = kos(d, s, cut, e + 1)
                # Quotient by a regular coordinate sequence. Its free Koszul
                # resolution reduced modulo m has zero differential.
                tor = tuple(len(wedges(a, i)) for i in range(a + 1))
                eq(tor, tuple(math.comb(a, i) for i in range(a + 1)), "residue Tor")
                aa = last(tor)
                eq(aa, a, "last residue Tor")
                actual = last(y)
                eq(actual, aa + b, "corner survives")
                eq(y[actual], ring[b] * tor[aa], "corner rank")
                eq(aa + b <= e, True, "truncation")
                table = {(u, v): i * j for u, i in enumerate(tor) for v, j in enumerate(ring) if i and j}
                for r in range(2, e + 3):
                    inc = (aa + r, b - r + 1)  # M10
                    out = (aa - r, b + r - 1)  # M11
                    eq((inc[0] + inc[1], out[0] + out[1]), (aa + b + 1, aa + b - 1), "page degree")
                    eq((inc in table, out in table), (False, False), "corner arrows")
                cases += 1
    eq(last(()), -1, "empty module")
    return cases


@lru_cache(None)
def syz_piece(d, h, degree):
    # Image of d_h of the minimal homogeneous Koszul resolution of k,
    # inside the shifted rank-binomial free module indexed by (h-1)-wedges.
    cols = []
    for w in wedges(d, h):
        for x in mons(d, degree - h):
            v = set()
            for t, j in enumerate(w):
                y = list(x)
                y[j] += 1  # M12
                toggle(v, (w[:t] + w[t + 1:], tuple(y)))
            cols.append(v)
    return rank_basis(cols)


def syz_hom(d, h):
    ans = [0] * (d + 1)
    for n in range(d + 2):
        sizes = []
        ranks = []
        for i in range(d + 1):
            data = syz_piece(d, h, n - i)  # M13
            cols = []
            for w in wedges(d, i):
                for col in data:
                    v = set()
                    for t, j in enumerate(w):
                        for label, x in col:
                            y = list(x)
                            y[j] += 1  # M14
                            toggle(v, (w[:t] + w[t + 1:], label, tuple(y)))
                    cols.append(v)
            sizes.append(len(cols))
            ranks.append(rank(cols))
        ranks.append(0)
        for i in range(d + 1):
            ans[i] += sizes[i] - ranks[i] - ranks[i + 1]  # M15
            dim = sizes[i] - ranks[i] - ranks[i + 1]
            ref = math.comb(d, h + i) if h + i <= d and n == h + i else 0
            eq(dim, ref, "syzygy graded support")
    return tuple(ans)


def test_s():
    count = 0
    for d in range(1, 5):
        for h in range(1, d + 1):
            got = syz_hom(d, h)
            want = tuple(math.comb(d, h + i) if h + i <= d else 0 for i in range(d + 1))
            eq(got, want, "syzygy Koszul vector")
            measured = d - last(got)  # M16
            eq(measured, h, "syzygy depth")
            count += 1
    return count


def test_w():
    count = 0
    for d in range(2, 6):
        eps = (1, (0,) * d)
        one = (0, (0,) * d)
        for h in range(d):
            # p=(x_1,...,x_h,epsilon); choose x_d not in p. Multiplying
            # by that unit after localization kills the entire epsilon-ideal.
            eq(act(d, d, (), d - 1, eps), None, "embedded ideal localizes to zero")
            eq(act(d, d, (), d, one), eps, "nonzero socle")
            if h:
                eq(act(d, d, (), 0, eps), None, "first regular element fails on R")
            for i in range(h):
                seen = set()
                domain = basis(d, -1, tuple(range(i)), 2)
                for m in domain:
                    u = act(d, -1, tuple(range(i)), i, m)  # M17
                    eq(u is not None, True, "regular variable not killed")
                    eq(sum(u[1]), 3, "regular map lands in next degree")
                    seen.add(u)
                eq(len(seen), len(domain), "injectivity on quotient strand")
            # Over the residue coefficient field at the coordinate generic point
            # the h remaining variables form a regular system of parameters;
            # killing all h gives exactly k(p).
            ku = kos(h, -1, tuple(range(h)), h + 1)
            eq(ku, tuple(math.comb(h, i) for i in range(h + 1)), "coordinate witness depth zero")
            eq(h - last(ku), 0, "witness local depth")
            count += 1
    return count


def prod(a, b):
    u, v = a
    w, z = b
    if (u and w) or (v and z):  # M18
        return None
    return (u or w, v or z)  # M19


def words(rad, n):
    return itertools.product(rad, repeat=n)


def bartables(rad, lim):
    mats = []
    for n in range(lim + 1):
        mat = {}
        for w in words(rad, n):
            col = set()
            for i in range(n - 1):  # M20
                u = prod(w[i], w[i + 1])
                if u is not None:
                    toggle(col, w[:i] + (u,) + w[i + 2:])  # M21
            mat[w] = col
        mats.append(mat)
    return mats


def test_a():
    alg = tuple(itertools.product(range(3), repeat=2))
    rad = tuple(i for i in alg if i != (0, 0))  # M22
    eq(len(rad), 8, "radical dimension")
    for a in alg:
        eq(prod((0, 0), a), a, "unit")
        for b in alg:
            eq(prod(a, b), prod(b, a), "commutative")
            for c in alg:
                ab, bc = prod(a, b), prod(b, c)
                l = None if ab is None else prod(ab, c)  # M23
                r = None if bc is None else prod(a, bc)  # M24
                eq(l, r, "associative")
    r2 = {prod(a, b) for a in rad for b in rad} - {None}  # M25
    r3 = {prod(a, b) for a in rad for b in r2} - {None}  # M26
    layers = (len(alg) - len(rad), len(rad) - len(r2), len(r2) - len(r3))  # M27
    eq(layers, (1, 4, 4), "radical layers")
    eq(r3, set(), "cube zero")
    joint = [{(g, prod(g, a)) for g in rad if prod(g, a) is not None} for a in alg]
    soc = len(alg) - rank(joint)  # M28
    eq(soc, 4, "common annihilator")
    eq(r2, {(1, 1), (1, 2), (2, 1), (2, 2)}, "mixed product basis")
    mats = bartables(rad, 4)
    chain_check(mats)
    rr = [rank(z.values()) for z in mats]
    got = tuple(len(mats[i]) - rr[i] - rr[i + 1] for i in range(4))  # M29
    eq(got, (1, 4, 12, 32), "bar Tor")
    eq(tuple(rr), (0, 0, 4, 48, 432), "bar ranks")
    return got


FAMILIES = {"algebra": test_a, "witness": test_w, "shift": test_s, "koszul": test_k}

# Each tuple changes one expression on a tagged line in a new physical source
# file, never the baseline or the expected vectors. A crash does not count.
MUT = (
    ("koszul", 1, "ep or", "ep and"), ("witness", 2, "(1, x)", "(0, x)"),
    ("koszul", 3, "i < s", "i <= s"), ("witness", 4, "+= 1", "+= 0"),
    ("koszul", 5, "s >= 0", "s > 0"), ("koszul", 6, "- ranks[i + 1]", "+ ranks[i + 1]"),
    ("koszul", 7, "max(", "min("), ("koszul", 8, "d - s", "d"),
    ("koszul", 9, "d - a, d", "d, d"), ("koszul", 10, "b - r + 1", "b - r"),
    ("koszul", 11, "b + r - 1", "b + r"), ("shift", 12, "+= 1", "+= 0"),
    ("shift", 13, "n - i", "n"), ("shift", 14, "y[j]", "y[0]"),
    ("shift", 15, "- ranks[i + 1]", "+ ranks[i + 1]"), ("shift", 16, "d - last", "d + last"),
    ("witness", 17, "i, m)", "0, m)"), ("algebra", 18, " or ", " and "),
    ("algebra", 19, "u or w", "u"), ("algebra", 20, "range(n - 1)", "range(n - 2)"),
    ("algebra", 21, "w[i + 2:]", "w[i + 1:]"), ("algebra", 22, "!=", "=="),
    ("algebra", 23, "prod(ab, c)", "ab"), ("algebra", 24, "prod(a, bc)", "bc"),
    ("algebra", 25, "for b in rad", "for b in rad[:1]"),
    ("algebra", 26, "b in r2", "b in rad"),
    ("algebra", 27, "len(r2) - len(r3)", "len(rad) - len(r3)"),
    ("algebra", 28, "len(alg) - rank", "len(rad) - rank"),
    ("algebra", 29, "- rr[i + 1]", "+ rr[i + 1]"),
    ("koszul", 4, "+= 1", "+= 2"), ("koszul", 6, "- ranks[i] ", "+ ranks[i] "),
    ("shift", 12, "y[j]", "y[0]"), ("shift", 13, "n - i", "n - i - 1"),
    ("algebra", 19, "v or z", "z"), ("algebra", 28, "rank(joint)", "rank(joint[:1])"),
    ("algebra", 29, "- rr[i] ", "+ rr[i] "),
)


def mutations():
    p = Path(__file__)
    lines = p.read_bytes().decode("ascii").splitlines(True)
    tweaks = set()
    with tempfile.TemporaryDirectory() as td:
        for j, (family, num, before, after) in enumerate(MUT):
            tag = "# M%02d" % num
            ids = [i for i, line in enumerate(lines) if line.rstrip().endswith(tag)]
            eq(len(ids), 1, "source location")
            i = ids[0]
            edit = lines[i].replace(before, after)
            eq(lines[i].count(before), 1, "unique expression")
            eq((i, edit) not in tweaks, True, "distinct physical mutant")
            tweaks.add((i, edit))
            mutant = Path(td, "variant_%02d.py" % j)
            mutant.write_bytes(("".join(lines[:i]) + edit + "".join(lines[i + 1:])).encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            proc = subprocess.run(args + [str(mutant), "--family", family], capture_output=True, timeout=90)
            eq((proc.returncode, proc.stdout, proc.stderr.startswith(b"MISMATCH: ")), (2, b"", True),
               "undetected mutation %02d %r" % (j + 1, proc.stderr[:130]))
    return len(tweaks)


def main(args):
    if not sys.version_info >= (3, 9):
        raise SystemExit("Python 3.9 or later required")
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if len(args) == 2 and args[0] == "--family" and args[1] in FAMILIES:
        FAMILIES[args[1]]()
        return
    if args not in ([], ["--mutate"]):
        raise SystemExit("usage: verify_blind_audit.py [--mutate]")
    for name, fn in FAMILIES.items():
        print("%s: %s" % (name, fn()))
    if args:
        print("physical single-line mutations rejected: %d of %d" % (mutations(), len(MUT)))


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Failure as exc:
        sys.stderr.write("MISMATCH: %s\n" % exc)
        sys.exit(2)
