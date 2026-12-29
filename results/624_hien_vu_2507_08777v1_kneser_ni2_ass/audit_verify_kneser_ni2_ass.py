"""Offline independent auditor. Run with no option, or with --mutate."""
import hashlib
import itertools
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathMismatch(Exception):
    pass


def check(ok, name):
    if not ok:
        raise MathMismatch(name)


def weight(mask):
    return bin(mask).count("1")


def singles(mask):
    while mask:
        b = mask & -mask
        yield b
        mask ^= b


def graph(n, k):
    full = (1 << n) - 1  # m01
    vs = tuple(x for x in range(full + 1) if weight(x) == k)  # m02
    check(len(vs) == math.comb(n, k), "vertex-count")
    check(all(weight(x) == k and 0 < x < (1 << n) for x in vs), "ground-cardinality")
    idx = {x: i for i, x in enumerate(vs)}
    bits = {x: 1 << i for x, i in idx.items()}  # m03
    rows = {}
    for x in vs:
        r = sum(bits[y] for y in vs if x == y or not (x & y))  # m04
        alt = {x}
        alt.update(sum(z) for z in itertools.combinations(singles(full ^ x), k))  # m05
        check(alt.issubset(idx), "valid-neighbors")
        check(r == sum(1 << idx[y] for y in alt), "two-row-models")
        size = 1 + math.comb(n - k, k)  # m06
        check(weight(r) == size, "row-size")
        rows[x] = r
    return full, vs, bits, rows


def products(vs, rows):
    pairs = list(itertools.combinations_with_replacement(vs, 2))  # m07
    check(len(pairs) == len(vs) * (len(vs) + 1) // 2, "square-pair-count")
    gens = []
    for a, b in pairs:
        one = rows[a] | rows[b]  # m08
        two = rows[a] & rows[b]  # m09
        check(weight(one) + weight(two) == weight(rows[a]) + weight(rows[b]), "ordinary-product-degree")
        gens.append((one, two))
    return tuple(gens)


def member(gens, one, two):
    return any(not (a & ~one) and not (b & ~two) for a, b in gens)  # m10


def multiply(one, two, x):
    hi = two | (one & x)  # m11
    lo = one | x  # m12
    return lo, hi


def small(n, k, verbose):
    _, vs, bits, rows = graph(n, k)
    v = len(vs)
    gens = products(vs, rows)
    allx = (1 << v) - 1  # m13
    # Independent direct exponent-array representation of all products, using ground-set adjacency.
    exp = [[int(x == a or x & a == 0) for x in vs] for a in vs]
    vectors = {tuple(i + j for i, j in zip(a, b)) for a in exp for b in exp}
    decoded = {tuple(int(bool(a & x)) + int(bool(b & x)) for x in bits.values()) for a, b in gens}
    check(decoded == vectors, "exponent-generators")
    witnesses = []
    controls = 0
    sftested = 0
    control_cases = set()
    for u in range(allx + 1):
        sftested += 1
        e = tuple(int(bool(u & x)) for x in bits.values())  # m14
        check(u == sum(i << j for j, i in enumerate(e)), "exponent-encoding")
        # The quotient of each generator by its gcd with f: unit iff f is in the square;
        # variable iff that multiplication newly enters it. Independent of member/multiply.
        costs = [tuple(max(0, t - s) for t, s in zip(g, e)) for g in vectors]  # m15
        indiv = any(sum(c) == 0 for c in costs)  # m16
        check(indiv == member(gens, u, 0), "direct-membership")
        via = []
        for i, x in enumerate(bits.values()):
            yes = member(gens, *multiply(u, 0, x))
            linear = any(c[i] == 1 and sum(c) == 1 for c in costs)  # m17
            check(yes == (indiv or linear), "all-dilations")
            via.append(yes)
            if u & x:
                # Degrees 2 and 3: multiplication of the repeated coordinate cannot create membership.
                base = tuple(t + int(h == i) for h, t in enumerate(e))  # m18
                trip = tuple(t + int(h == i) for h, t in enumerate(base))  # m19
                check(base[i] == 2 and trip[i] == 3, "nonsquare-control-degree")
                inside = member(gens, u, x)
                bumped = member(gens, *multiply(u, x, x))
                check(inside == bumped, "repeat-coordinate")
                local = [g for g in vectors if all(g[j] <= base[j] for j in range(v) if i != j)]
                before = any(g[i] <= base[i] for g in local)  # m20
                after = any(g[i] <= trip[i] for g in local)
                check(before == inside and after == bumped, "nonsquare-exponent-oracle")
                control_cases.add(inside)
                controls += 1
        if not indiv and all(via):  # m21
            witnesses.append(u)
    check(sftested == 2 ** v and controls == v * 2 ** (v - 1), "enumeration")
    if n < 2 * k:
        expected = sorted(bits.values())  # m22
    elif n == 3 * k - 1 and k > 1:
        expected = [allx]  # m23
    else:
        expected = []
    check(witnesses == expected, "exact-socle")
    if (n, k) == (5, 2):
        check(control_cases == {False, True}, "both-control-classes")
    if verbose:
        print("small", n, k, "vertices", v, "squarefree", sftested,
              "double-to-triple", controls, "witness-masks", witnesses)


def boundary(n, k, verbose):
    _, vs, bits, rows = graph(n, k)
    gens = products(vs, rows)
    allx = sum(bits.values())
    check(not member(gens, allx, 0), "boundary-f")
    freq = {x: 0 for x in bits.values()}
    for a, b in itertools.combinations(vs, 2):
        j = rows[a] & rows[b]  # m24
        check(j != 0, "boundary-intersect")
        if j in freq:
            freq[j] += 1
            check(weight(a & b) == 1, "boundary-singletons")
    count = (2 * k - 1) * math.comb(2 * k - 2, k - 1) // 2  # m25
    for x in bits.values():
        check(freq[x] == count and member(gens, *multiply(allx, 0, x)), "boundary-count")
    if verbose:
        print("boundary", n, k, "all", len(vs), "singleton-certificates-per-variable", count)


def critical(n, k, verbose):
    full, vs, bits, rows = graph(n, k)
    v = len(vs)
    covers = {t: [] for t in vs}
    bybit = {bits[t]: t for t in vs}
    # Literal singleton row intersections, not guessed complement certificates.
    for a, b in itertools.combinations_with_replacement(vs, 2):
        overlap = rows[a] & rows[b]  # m26
        if overlap in bybit:
            t = bybit[overlap]
            check(a != b and a & b and (a | b) == full ^ t, "singleton-implies-complement")
            covers[t].append((a, b))
        # Conversely, exclude equal/disjoint centers first.
        rem = full ^ (a | b)  # m27
        geom = a != b and bool(a & b) and weight(rem) == k  # m28
        check((overlap in bybit) == geom, "singleton-iff")
    h = n - k
    choices = math.comb(h, k) * math.comb(k, h - k) // 2  # m29
    check(all(len(p) == choices for p in covers.values()), "all-covers")
    pairs = swaps = certs = forced = 0
    for a in vs:
        for b in vs:
            if a & b:  # m30
                continue
            pairs += 1
            for p in singles(b):
                outside = full ^ (a | b)  # m31
                for z in singles(outside):
                    t = (b ^ p) | z  # m32
                    check(t in bits and not (t & a) and rows[a] & bits[t], "swap-neighbor")
                    check((b & ~t) == p and (t & ~b) == z, "swap-difference")
                    swaps += 1
                    for c, d in covers[t]:
                        certs += 1
                        check((c | d) & p and not ((c | d) & t), "cover-hits-deletion")
                        for e in (c, d):
                            if e & p:  # m33
                                check((e & b) == p and e != b, "forced-intersection-one")
                                size = weight(full ^ (e | b))  # m34
                                check(size == n - 2 * k + 1 and size < k, "forced-complement-size")
                                check((rows[e] & rows[b]) == 0, "forced-disjoint-rows")
                                forced += 1
    wantpairs = v * math.comb(n - k, k)  # m35
    wantswaps = wantpairs * k * (n - 2 * k)  # m36
    check(pairs == wantpairs and swaps == wantswaps, "ordered-swaps-count")
    check(certs == wantswaps * choices, "all-swap-certificates")
    wantforced = wantswaps * math.comb(h - 1, k - 1) * math.comb(k, h - k)  # m37
    check(forced == wantforced, "all-forced-centers")
    if verbose:
        print("critical", n, k, "ordered-disjoint", pairs, "swaps", swaps,
              "cover-pair-visits", certs, "forced-center-visits", forced)


def suite(quick):
    for n, k in ((3, 2), (2, 1), (5, 2)):
        small(n, k, not quick)
    boundary(5, 2, not quick)
    critical(7, 3, not quick)
    if not quick:
        for n, k in ((4, 3), (3, 1), (4, 2)):
            small(n, k, True)
        boundary(8, 3, True)
        critical(9, 4, True)
        critical(10, 4, True)


# One identifiable, single physical source-line mathematical edit per experiment.
EDITS = (
    ("- 1", "- 2"), ("== k", "== k - 1"), ("1 << i", "2 << i"),
    ("x == y or", "x == y and"), ("full ^ x", "x"), ("1 + math", "2 + math"),
    ("combinations_with_replacement", "combinations"), (" | ", " & "), (" & ", " | "),
    (" and not", " or not"), ("one & x", "one | x"), ("one | x", "one & x"),
    ("- 1", "- 2"), ("bool(u & x)", "bool(u | x)"), ("t - s", "s - t"),
    ("== 0", "== 1"), ("sum(c) == 1", "sum(c) == 2"), ("h == i", "h != i"), ("h == i", "h != i"),
    ("<= base[i]", "< base[i]"), ("all(via)", "any(via)"), ("sorted(bits.values())", "[allx]"),
    ("[allx]", "[0]"), (" & ", " | "), ("2 * k - 1", "2 * k"), (" & ", " | "),
    ("a | b", "a & b"), ("== k", "== k - 1"), ("// 2", "// 3"), ("if a & b", "if not (a & b)"),
    ("a | b", "a & b"), ("b ^ p", "b | p"), ("if e & p", "if not (e & p)"), ("e | b", "e & b"),
    ("n - k", "n"), ("n - 2 * k", "n - k"), ("h - 1, k - 1", "h - 1, k"),
)


def modes():
    f = sys.flags
    return (int(f.dont_write_bytecode), f.no_site, f.optimize)


def tags():
    return ",".join(map(str, modes()))


def mutate():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = (["-B"] if modes()[0] else []) + (["-S"] if modes()[1] else []) + ["-O"] * modes()[2]
    seen = set()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(EDITS, 1):
            mark = "# m%02d" % i
            pos, = (j for j, line in enumerate(lines) if line.rstrip().endswith(mark))
            if lines[pos].count(old) != 1:
                raise ValueError("ambiguous edit: " + mark)
            copy = lines[:]
            copy[pos] = copy[pos].replace(old, new)
            raw = "".join(copy).encode("ascii")
            sig = hashlib.sha256(raw).hexdigest()
            if sig in seen:
                raise ValueError("duplicate mutant")
            seen.add(sig)
            path = os.path.join(tmp, "variant_%02d.py" % i)
            Path(path).write_bytes(raw)
            res = subprocess.run([sys.executable] + flags + [path, "--child", tags()], capture_output=True)
            prefix = ("mode=" + tags() + "\nMATH-MISMATCH ").encode("ascii")
            if res.returncode != 17 or res.stderr or not res.stdout.startswith(prefix):
                raise RuntimeError("%s not math-killed: %s %r %r" % (mark, res.returncode, res.stdout, res.stderr))
            print("killed", i, res.stdout[len(prefix):].decode("ascii").strip(), sig)
    print("physical-distinct-math-kills", len(seen))


def main():
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--child":
        if tags() != args[1]:
            raise RuntimeError("different interpreter flags")
        print("mode=" + tags())
        try:
            suite(True)
        except MathMismatch as exc:
            print("MATH-MISMATCH", exc)
            return 17
        return 0
    if args not in ([], ["--mutate"]):
        raise ValueError("use no option or --mutate")
    suite(False)
    print("PASS exact finite checks")
    if args:
        mutate()
    return 0


if __name__ == "__main__":
    sys.exit(main())
