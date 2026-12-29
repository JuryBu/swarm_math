"""Finite and symbolic checks for labeled topological descent; see --help."""
import itertools
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, label):
    if not ok:
        raise ValueError(label)


def pairs(n):
    return tuple(itertools.product(range(n), repeat=2))


def preorders(n):
    off = [(i, j) for i, j in pairs(n) if i != j]
    diag = {(i, i) for i in range(n)}
    for mask in range(1 << len(off)):
        rel = diag | {e for i, e in enumerate(off) if mask & (1 << i)}
        if all((a, d) in rel for a, b in rel for c, d in rel if b == c):
            yield frozenset(rel)



def opens(n, rel):
    return {s for s in range(1 << n) if all(not s >> j & 1 or s >> i & 1 for i, j in rel)}


def shadow(n, op):
    return {(i, j) for i, j in pairs(n) if all(not s >> j & 1 or s >> i & 1 for s in op)}


def image_open(f, s):
    return sum(1 << i for i, z in enumerate(f) if s >> z & 1)


def mono(r, t, f):
    return all((f[i], f[j]) in t for i, j in r)


def homs(n, m, r, t):
    return [f for f in itertools.product(range(m), repeat=n) if mono(r, t, f)]


def chain(n):
    return {(i, j) for i, j in pairs(n) if i <= j}


def diag(n):
    return {(i, i) for i in range(n)}


def blocks(edges, singles=()):
    f = tuple(x for e in edges for x in e) + tuple(singles)
    return f, diag(len(f)) | {(2 * i, 2 * i + 1) for i in range(len(edges))}


def lift(r, t, f, length):
    m = len({i for i, j in t})
    n = len(f)
    def paths(k, op):
        return [u for u in itertools.product(range(k), repeat=length)
                if all(e in op for e in zip(u, u[1:]))]
    seen = {tuple(f[i] for i in u) for u in paths(n, r)}
    return all(v in seen for v in paths(m, t))


def quotient(r, t, f):
    m = len({i for i, j in t})
    ra = opens(len(f), r)
    final = {s for s in range(1 << m) if image_open(f, s) in ra}
    return set(f) == set(range(m)) and final == opens(m, t)


class Lattice:
    def __init__(self, rel):
        self.rel = set(rel)
        self.n = len({i for i, j in rel})
        self.down = [tuple(i for i in range(self.n) if (i, j) in rel) for j in range(self.n)]
        self.mt = {}
        for i, j in pairs(self.n):
            lower = set(self.down[i]) & set(self.down[j])
            self.mt[i, j] = next(k for k in lower if all((h, k) in rel for h in lower))

    def join(self, xs):
        upper = [y for y in range(self.n) if all((x, y) in self.rel for x in xs)]
        return next(z for z in upper if all((z, y) in self.rel for y in upper))


def matching(lat, al, v):
    return all(lat.mt[al[i], v[j]] == lat.mt[al[j], v[i]] for i, j in pairs(len(al)))


def fiber(lat, al, b):
    lo = lat.down[b]
    images = {z: tuple(lat.mt[a, z] for a in al) for z in lo}
    patches = {v for v in itertools.product(*(lat.down[a] for a in al)) if matching(lat, al, v)}
    reflects = all((x, y) in lat.rel or any((a, b) not in lat.rel for a, b in zip(images[x], images[y]))
                   for x in lo for y in lo)
    return reflects, set(images.values()) == patches


def principal(lat, r, t, f, al, be):
    for i, j in t:
        edge = [(a, b) for a, b in r if f[a] == i and f[b] == j]
        for u in lat.down[be[i]]:
            for v in lat.down[be[j]]:
                if (u, v) not in lat.rel and all((lat.mt[al[a], u], lat.mt[al[b], v]) in lat.rel
                                                  for a, b in edge):
                    return False
    return True


def levels(r, t, f, al, be):
    for i, j in t:
        if not any(f[a] == i and f[b] == j and al[a] >= be[i] for a, b in r):
            return False
    return True


def classify(lat, r, t, f, al, be):
    available = [tuple(al[i] for i, x in enumerate(f) if x == b) for b in range(len(be))]
    fib = [fiber(lat, u, b) for u, b in zip(available, be)]
    ref = all(i for i, j in fib)
    onto = all(j for i, j in fib)
    top = lift(r, t, f, 3)
    ult = principal(lat, r, t, f, al, be)
    reg = quotient(r, t, f) and all(be[j] == lat.join([al[i] for i in range(len(f)) if (f[i], j) in t])
                                     for j in range(len(be)))
    desc = lift(r, t, f, 2) and ref
    fam = set(f) == set(range(len(be))) and ref and onto
    return reg, desc, top and ref and onto and ult, fam, top, ref and onto, ult


def test_pullbacks():
    lab = Lattice(chain(3))
    r, s, q = chain(3), chain(2), chain(2)
    count = 0
    for f in homs(3, 2, r, q):
        for g in homs(2, 2, s, q):
            p = [(i, j) for i, j in itertools.product(range(3), range(2)) if f[i] == g[j]]
            for aa in homs(3, 3, r, lab.rel):
                for cc in homs(2, 3, s, lab.rel):
                    ls = [lab.mt[aa[i], cc[j]] for i, j in p]
                    op = {(k, h) for k, (i, j) in enumerate(p) for h, (v, w) in enumerate(p)
                          if (i, v) in r and (j, w) in s}
                    check(mono(op, lab.rel, ls), "meet label continuity")
                    for z in range(3):
                        cones = {(i, j) for i, j in itertools.product(range(3), range(2))
                                 if f[i] == g[j] and (z, aa[i]) in lab.rel and (z, cc[j]) in lab.rel}
                        check(cones == {x for x, h in zip(p, ls) if (z, h) in lab.rel}, "point cones")
                    for i, v in r:
                        for j, w in s:
                            if f[i] == g[j] and f[v] == g[w]:
                                check((p.index((i, j)), p.index((v, w))) in op, "pair cones")
                    count += 1
    return count


def reduced():
    r = {(i, j) for i, j in pairs(3) if (i > 1) <= (j > 1)}
    op = opens(3, r)
    check(op == {0, 3, 7}, "indistinguishable open atoms")
    q = (0, 0, 1)
    nums = 0
    for n in range(4):
        for t in preorders(n):
            for a in itertools.product(range(3), repeat=n):
                aa = tuple(q[i] for i in a)
                result = all(image_open(a, s) in opens(n, t) for s in op)
                check(result == mono(t, chain(2), aa), "reflection continuity")
                for b in itertools.product(range(3), repeat=n):
                    check(all((i, j) in r for i, j in zip(a, b)) == all(q[i] <= q[j] for i, j in zip(a, b)),
                          "reflection arrows")
                nums += 1
    return nums


def seq_closed(v):
    return not (v & 4) or bool(v & 8)


def sequence():
    # Bits 0,1,2,3 stand for n=0, n=1, all n>=2, and infinity.
    values = range(16)
    closed = [v for v in values if seq_closed(v)]
    check(len(closed) == 12 and 7 not in closed and 15 in closed, "convergent sequence closure")
    check(seq_closed(8) and not seq_closed(4) and seq_closed(3), "isolated and limit points")
    count = 0
    for t in preorders(2):
        for fam in itertools.product(values, repeat=2):
            # Neighborhood test in the product Y x D at each missing point.
            ok = True
            for j, k in itertools.product(range(2), range(4)):
                if fam[j] >> k & 1:
                    continue
                below = [i for i in range(2) if (i, j) in t]
                if any(fam[i] >> k & 1 or (k == 3 and fam[i] & 4) for i in below):
                    ok = False
            hyperspace = all(v in closed for v in fam) and all(fam[i] & ~fam[j] == 0 for i, j in t)
            check(ok == hyperspace, "closed incidence / upper Vietoris")
            count += 1
    return count


def fixtures():
    one = Lattice(chain(1))
    s = Lattice(chain(2))
    diamond = Lattice(diag(5) | {(0, i) for i in range(5)} | {(i, 4) for i in range(5)})
    check(len(list(preorders(3))) == 29, "preorder count")
    check(shadow(2, {0, 1, 3}) == chain(2), "order is dual specialization")
    check(quotient(diag(2), chain(2), (0, 1)) is False, "quotient topology")
    check(not quotient(set(), diag(1), ()), "quotient surjective")
    check(fiber(diamond, (1, 2, 3), 4) == (True, False), "M3 incompatible global glue")
    check(fiber(diamond, (1, 2), 4) == (False, True), "M3 missing atom")
    check(fiber(diamond, (4, 1, 3), 4) == (True, True), "top present")
    check(not matching(s, (1, 1), (0, 1)), "matching overlap")
    check(s.mt[0, 1] == 0 and diamond.mt[2, 3] == 0 and diamond.join([1, 3]) == 4, "meet join")
    check(diamond.join([]) == 0, "empty join")
    for es, want in [(((0, 1), (1, 2)), (True, False, False)),
                     (((0, 1), (1, 2), (0, 2)), (True, True, False))]:
        f, r = blocks(es)
        out = classify(one, r, chain(3), f, (0,) * len(f), (0, 0, 0))
        check(out[:3] == want, "quotient / descent / effectiveness")
        check(out[3] and out[5] and out[6], "trivial label tests")
    f, r = blocks(((0, 1),), (0, 1))
    a, b = (0, 0, 1, 1), (1, 1)
    out = classify(s, r, chain(2), f, a, b)
    check(out == (True, True, False, True, True, True, False), "top stratum not biquotient")
    check(not levels(r, chain(2), f, a, b), "upper stratum")
    out = classify(diamond, diag(3), diag(1), (0, 0, 0), (1, 2, 3), (4,))
    check(out == (True, True, False, False, True, False, True), "matching-only obstruction")
    out = classify(s, diag(1), diag(1), (0,), (0,), (1,))
    check(out[:4] == (False, False, False, False), "strict label deficit")
    out = classify(one, set(), set(), (), (), ())
    check(out[:4] == (True, True, True, True), "empty identity")
    return test_pullbacks(), sequence()


def exhaustive():
    hist = [0] * 4
    total = 0
    for n, m in itertools.product(range(4), range(3)):
        for r in preorders(n):
            for t in preorders(m):
                check(shadow(n, opens(n, r)) == r, "order roundtrip")
                for size in (1, 2, 3):
                    lat = Lattice(chain(size))
                    for f in homs(n, m, r, t):
                        for a in homs(n, size, r, lat.rel):
                            for b in homs(m, size, t, lat.rel):
                                if any(a[i] > b[f[i]] for i in range(n)):
                                    continue
                                out = classify(lat, r, t, f, a, b)
                                alt = lift(r, t, f, 3) and levels(r, t, f, a, b)
                                check(out[2] == alt, "frame stratum independent criterion")
                                check(not out[2] or out[1] and out[3], "ED implies D and Fam for finite X")
                                check(not out[1] or out[0], "D implies reg epi")
                                for i in range(4):
                                    hist[i] += int(out[i])
                                total += 1
    return total, tuple(hist)


# MUTATION BOUNDARY
CHANGES = [
    ("if i != j]", "if i == j]"),
    ("diag | {e for", "diag & {e for"),
    ("if b == c):", "if b != c):"),
    ("if all(not s >> j & 1 or s >> i & 1 for i, j in rel)",
     "if all(not s >> i & 1 or s >> j & 1 for i, j in rel)"),
    ("if all(not s >> j & 1 or s >> i & 1 for s in op)", "if all(not s >> i & 1 or s >> j & 1 for s in op)"),
    ("1 << i for i, z in enumerate(f)", "1 << z for i, z in enumerate(f)"),
    ("return all((f[i], f[j])", "return all((f[j], f[i])"),
    ("if i <= j}", "if i < j}"),
    ("2 * i + 1) for i", "2 * i) for i"),
    ("tuple(f[i] for i in u)", "tuple(reversed([f[i] for i in u]))"),
    ("and final == opens(m, t)", "and final >= opens(m, t)"),
    ("set(self.down[i]) & set(self.down[j])", "set(self.down[i]) & set(self.down[i])"),
    ("next(k for k in lower if all((h, k)", "next(k for k in lower if all((k, h)"),
    ("all((x, y) in self.rel for x in xs)", "all((y, x) in self.rel for x in xs)"),
    ("lat.mt[al[i], v[j]] ==", "lat.mt[al[j], v[i]] =="),
    ("for z in lo}", "for z in lo[:1]}"),
    ("if matching(lat, al, v)}", "if True}"),
    ("and all((lat.mt[al[a], u]", "and any((lat.mt[al[a], u]"),
    ("lat.mt[al[b], v]) in lat.rel", "lat.mt[al[a], u]) in lat.rel"),
    ("and al[a] >= be[i]", "and al[b] >= 0"),
    ("top = lift(r, t, f, 3)", "top = lift(r, t, f, 2)"),
    ("desc = lift(r, t, f, 2) and ref", "desc = quotient(r, t, f) and ref"),
    ("and ref and onto and ult, fam", "and ref and onto, fam"),
    ("and ref and onto and ult, fam", "and ref and ult, fam"),
    ("and ref and onto\n    return reg", "and ref\n    return reg"),
    ("ls = [lab.mt[aa[i], cc[j]]", "ls = [aa[i]"),
    ("if (i, v) in r and (j, w) in s}", "if (v, i) in r and (j, w) in s}"),
    ("if (i > 1) <= (j > 1)}", "if (i > 1) >= (j > 1)}"),
    ("return not (v & 4) or bool(v & 8)", "return not (v & 8) or bool(v & 4)"),
    ("k == 3 and fam[i] & 4", "k == 2 and fam[i] & 8"),
    ("fam[i] & ~fam[j] == 0", "fam[j] & ~fam[i] == 0"),
]


def mutation(index):
    with open(__file__, "rb") as handle:
        src = handle.read().decode("ascii")
    head, rest = src.split("# MUTATION BOUNDARY", 1)
    old, new = CHANGES[index]
    check(head.count(old) == 1, "unique source site " + str(index + 1))
    edited = head.replace(old, new, 1) + "# MUTATION BOUNDARY" + rest
    with tempfile.TemporaryDirectory() as name:
        path = os.path.join(name, "changed.py")
        with open(path, "wb") as handle:
            handle.write(edited.encode("ascii"))
        flags = [] if __debug__ else ["-O"]
        run = subprocess.run([sys.executable, "-B", "-S"] + flags + [path, "--quick"], capture_output=True)
        check(run.returncode != 0 and b"SyntaxError" not in run.stderr, "undetected mutation " + str(index + 1))
    return run.returncode


def main():
    args = sys.argv[1:]
    if args == ["--help"]:
        print("Default: exhaustive finite tests. --mutate: certify all physical single-line mutants.")
        print("--mutate N: run one numbered mutant and return its nonzero exit status.")
    elif args == ["--mutate"]:
        for index in range(len(CHANGES)):
            mutation(index)
        print("physically rejected single-line source mutants:", len(CHANGES))
    elif len(args) == 2 and args[0] == "--mutate":
        number = int(args[1])
        check(1 <= number <= len(CHANGES), "mutation range")
        return mutation(number - 1)
    elif args in ([], ["--quick"]):
        pb, seq = fixtures()
        print("pullback squares:", pb, "symbolic incidence families:", seq)
        print("non-T0 labeled assignments:", reduced())
        if args == []:
            n, hist = exhaustive()
            print("finite labeled maps:", n, "regular/descent/effective/Fam-effective:", *hist)
    else:
        raise ValueError("unknown arguments")
    return 0


if __name__ == "__main__":
    sys.exit(main())
