"""Exact chain, character and elementary-basis checks. Run with --mutate for physical source tests."""
import collections
import fractions
import functools
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile

Q = fractions.Fraction
memo = functools.lru_cache(None)
prod = itertools.product
perms = itertools.permutations
fac = math.factorial


class Disagreement(Exception):
    pass


def ck(test, note):
    if not test:
        raise Disagreement(note)


def pm(j):
    return 1 if j % 2 == 0 else -1


def wt(x):
    return bin(x).count("1")


def act(x, g):
    return sum(1 << g[i] for i in range(len(g)) if (x >> i) & 1)


def le(a, b):
    return all((x & y) == x for x, y in zip(a, b))


@memo
def chainset(n, t, J):
    levels = []
    for r in J:
        masks = [x for x in range(1, (1 << n) - 1) if wt(x) == r]
        levels.append(tuple(prod(masks, repeat=t)))
    faces = [()]
    for level in levels:
        faces += [f + (v,) for f in faces for v in level if not f or le(f[-1], v)]
    return tuple(faces)


def move(f, gg):
    return tuple(tuple(act(x, g) for x, g in zip(v, gg)) for v in f)


def chains_trace(faces, gg, k):
    return sum(pm(k - len(f)) for f in faces if move(f, gg) == f)


def project(f):
    return tuple(v[:-1] for v in f)


def lift(f):
    return tuple(v + (v[-1],) for v in f)


def kernel(faces, k):
    # Columns: top oriented simplices. Rows: oriented codimension-one faces, including augmentation.
    cols = [f for f in faces if len(f) == k]
    subs = [f for f in faces if len(f) == k - 1]
    ix = {f: i for i, f in enumerate(subs)}
    mat = [[Q(0) for _ in cols] for _ in subs]
    for j, f in enumerate(cols):
        for i in range(k):
            mat[ix[f[:i] + f[i + 1:]]][j] += pm(i)
    piv = []
    for j in range(len(cols)):
        r = len(piv)
        a = next((i for i in range(r, len(mat)) if mat[i][j]), None)
        if a is None:
            continue
        mat[r], mat[a] = mat[a], mat[r]
        scale = Q(1, mat[r][j])
        mat[r] = [v * scale for v in mat[r]]
        for i, row in enumerate(mat):
            if i != r and row[j]:
                mat[i] = [u - row[j] * v for u, v in zip(row, mat[r])]
        piv.append(j)
    basis = []
    for j in range(len(cols)):
        if j in piv:
            continue
        vec = [Q(0)] * len(cols)
        vec[j] = 1
        for i, p in enumerate(piv):
            vec[p] = -mat[i][j]
        basis.append((j, vec))
    return cols, basis


def ktrace(data, gg):
    cols, basis = data
    index = {move(f, gg): i for i, f in enumerate(cols)}
    return sum(vec[index[cols[j]]] for j, vec in basis)


def parts(n, cap):
    if not n:
        yield ()
    for i in range(1, min(n, cap) + 1):
        for s in parts(n - i, i):
            yield (i,) + s


def cycles(g):
    seen = set()
    ans = []
    for i in range(len(g)):
        if i in seen:
            continue
        j, k = i, 0
        while j not in seen:
            seen.add(j)
            j, k = g[j], k + 1
        ans.append(k)
    return tuple(sorted(ans, reverse=True))


def rep(lam):
    r, seq = 0, []
    for a in lam:
        seq.extend(range(r + 1, r + a))
        seq.append(r)
        r += a
    return tuple(seq)


@memo
def assign(mu, alpha):
    if not mu:
        return int(not any(alpha))
    total = 0
    for i, a in enumerate(alpha):
        if a >= mu[0]:
            rem = alpha[:i] + (a - mu[0],) + alpha[i + 1:]
            total += assign(mu[1:], rem)
    return total


def cuts(n, J):
    for r in range(len(J) + 1):
        for I in itertools.combinations(J, r):
            ends = (0,) + I + (n,)
            yield r, tuple(b - a for a, b in zip(ends, ends[1:]))


def flag_trace(mu, t, J):
    return sum(pm(len(J) - r) * assign(mu, a) ** t for r, a in cuts(sum(mu), J))


def z(mu):
    return math.prod(i ** k * fac(k) for i, k in collections.Counter(mu).items())


@memo
def newton(m):
    # p_m as an elementary polynomial, by Newton's identities.
    out = collections.Counter({(m,): pm(m - 1) * m})
    for i in range(1, m):
        for s, a in newton(m - i).items():
            key = tuple(sorted((i,) + s, reverse=True))
            out[key] += pm(i - 1) * a
    return out


def eexpand(chars):
    out = collections.Counter()
    for mu, v in chars.items():
        pol = {(): Q(v, z(mu))}
        for b in mu:
            now = collections.Counter()
            for s, a in pol.items():
                for r, c in newton(b).items():
                    now[tuple(sorted(s + r, reverse=True))] += a * c
            pol = now
        out.update(pol)
    ck(all(a.denominator == 1 for a in out.values()), "integral coefficients")
    return {s: int(a) for s, a in out.items() if a}


def esign_trace(lam, mu):
    return pm(sum(mu) - len(mu)) * assign(mu, lam)


def gaussian(n, k, q):
    v = 1
    for i in range(1, k + 1):
        v = (v * (q ** (n - k + i) - 1)) // (q ** i - 1)
    return v


def qbetti(n, t, J, q):
    ans = 0
    for r, alpha in cuts(n, J):
        h, a = n, 1
        for b in alpha:
            a *= gaussian(h, b, q)
            h -= b
        ans += pm(len(J) - r) * a ** t
    return ans


def field_subspaces():
    spaces = {frozenset({0})}
    while True:
        ext = {s | {a ^ v for a in s} for s in spaces for v in range(16)}
        if len(ext) == len(spaces):
            break
        spaces = ext
    return spaces


def times_x(v):
    return ((v << 1) ^ (19 if v & 8 else 0)) & 15


def space_trace(spaces, power, t, J):
    step = list(range(16))
    for _ in range(power):
        step = [times_x(v) for v in step]
    fixed = [s for s in spaces if frozenset(step[v] for v in s) == s]
    packed = [(s, sum(1 << v for v in s)) for s in fixed]
    vals = []
    for r in J:
        level = [m for s, m in packed if len(s) == 1 << r]
        layer = []
        for v in prod(level, repeat=t):
            w = -1 - sum(a for u, a in vals if le(u, v))
            layer.append((v, w))
        vals.extend(layer)
    return pm(len(J) - 1) * (-1 - sum(a for u, a in vals))


def swap_lines(q):
    def line(x, y):
        if x % q:
            return (1, y * pow(x, -1, q) % q)
        return (0, 1)
    lines = {(0, 1)} | {(1, i) for i in range(q)}
    return sum(line(b, a) == (a, b) for a, b in lines)


def first_sign(faces, gs, tail, k):
    n = len(gs[0])
    return Q(sum(pm(n - len(cycles(g))) * chains_trace(faces, (g,) + tail, k) for g in gs), fac(n))


def run():
    for n in range(1, 7):
        pp = list(parts(n, n))
        J = tuple(range(1, n))
        for mu in pp:
            ck(cycles(rep(mu)) == mu, "cycle representative")
        for t in range(1, 5):
            tab = {mu: flag_trace(mu, t, J) for mu in pp}
            poly = eexpand(tab)
            ck(poly.get((n,)) == 1, "top elementary")
            for mu in pp:
                ck(sum(a * esign_trace(l, mu) for l, a in poly.items()) == tab[mu], "basis round trip")
            if n == 4 and t == 2:
                ck(poly == {(4,): 1, (2, 2): 1, (2, 1, 1): -1, (1, 1, 1, 1): 9}, "square expansion")
                ck(tab[(1, 1, 1, 1)] == 211, "square dimension")
            if t == 1:
                ck(poly == {(n,): 1}, "boolean sphere")
    for n, t in ((1, 1), (2, 1), (2, 2), (3, 1), (3, 2), (3, 3), (4, 2)):
        reps = [rep(s) for s in parts(n, n)]
        for mask in range(1 << (n - 1)):
            J = tuple(i for i in range(1, n) if mask & (1 << (i - 1)))
            F = chainset(n, t, J)
            for g in reps:
                tr = chains_trace(F, (g,) * t, len(J))
                ck(tr == flag_trace(cycles(g), t, J), "augmented face trace")
                if cycles(g) == (n,):
                    ck(pm(n - 1) * tr == pm(n - 1 + len(J)), "selected-rank sign")
            if n <= 3 and t <= 2:
                data = kernel(F, len(J))
                gs = list(perms(range(n)))
                for g in gs:
                    ck(ktrace(data, (g,) * t) == flag_trace(cycles(g), t, J), "kernel action")
                F2 = set(chainset(n, t + 1, J))
                for f in F:
                    ck(lift(f) in F2 and project(lift(f)) == f, "simplicial retraction")
                    for g in gs:
                        ck(move(lift(f), (g,) * (t + 1)) == lift(move(f, (g,) * t)), "equivariance")
    G = tuple(perms(range(4)))
    for g in G:
        fixed = sum(tuple(g[x] for x in h) == h for h in G)
        for t in range(1, 8):
            ck(fixed ** t == 24 ** (t - 1) * fixed, "regular tensor power")
    for t in range(1, 8):
        chars = {mu: flag_trace(mu, t, (1, 2, 3)) for mu in parts(4, 4)}
        e = eexpand(chars)
        k = 2 ** (t - 1) - 1
        dim = 24 ** t - 3 * 12 ** t + 6 ** t + 2 * 4 ** t - 1
        gamma = Q(dim - 1 + 6 * k, 24)
        ck(gamma == (0, 9, 375, 11309, 301085, 7591669, 186637045)[t - 1], "quartic correction")
        ck(e == {s: a for s, a in [((4,), 1), ((2, 2), k), ((2, 1, 1), -k), ((1,) * 4, gamma)] if a},
           "quartic family")
    for n in range(1, 8):
        for d in range(1, n + 1):
            if n % d:
                continue
            m = n // d
            for t in (1, 2, 3):
                for mask in range(1 << (n - 1)):
                    J = tuple(r for r in range(1, n) if mask & (1 << (r - 1)))
                    K = tuple(r // d for r in J if r % d == 0)
                    ck(flag_trace((d,) * m, t, J) == pm(len(J) - len(K)) * flag_trace((1,) * m, t, K),
                       "equal cycle length compression")
    n, J = 3, (1, 2)
    gs = list(perms(range(n)))
    unit = tuple(range(n))
    F = chainset(n, 2, J)
    for h in gs:
        ck(first_sign(F, gs, (h,), 2) == fac(n) * (h == unit), "square regular module")
    F = chainset(n, 3, J)
    for g, h in prod((unit, (1, 0, 2), (1, 2, 0)), repeat=2):
        ck(first_sign(F, gs, (g, h), 2) == fac(n) ** 2 * (g == h == unit), "product regular module")
    spaces = field_subspaces()
    ck(len(spaces) == 67, "binary subspace count")
    for power, d in ((1, 4), (3, 4), (5, 2), (15, 1)):
        for mask in range(8):
            J = tuple(r for r in (1, 2, 3) if mask & (1 << (r - 1)))
            K = tuple(r // d for r in J if r % d == 0)
            for t in range(1, 2 + int(d > 1)):
                expect = pm(len(J) - len(K)) * qbetti(4 // d, t, K, 2 ** d)
                ck(space_trace(spaces, power, t, J) == expect, "Singer power")
    for q in (2, 3, 5, 7):
        ck(swap_lines(q) == (1 if q == 2 else 2), "coordinate transposition")
    return "PASS: direct chains, kernel traces, e expansions, retractions, regular sectors, Singer powers."


# Physical edits are applied only to the mathematical section above.
EDITS = (
    ("1 if j % 2 == 0 else -1", "1 if j % 2 == 1 else -1"),
    ('return bin(x).count("1")', 'return bin(x).count("1") + 1'),
    ("1 << g[i] for i", "1 << i for i"),
    ("(x & y) == x", "(x & y) == y"),
    ("if wt(x) == r]", "if wt(x) != r]"),
    ("if not f or le(f[-1], v)", "if not f or f[-1] == v"),
    ("pm(k - len(f)) for f", "pm(k) for f"),
    ("tuple(v[:-1] for v in f)", "tuple(v[:1] for v in f)"),
    ("v + (v[-1],) for v", "v + (0,) for v"),
    ("+= pm(i)", "+= int(i == 0)"),
    ("vec[j] = 1", "vec[j] = -1"),
    ("vec[p] = -mat[i][j]", "vec[p] = mat[i][j]"),
    ("vec[index[cols[j]]]", "vec[j]"),
    ("ans.append(k)", "ans.append(k + 1)"),
    ("seq.append(r)", "seq.append(r + a - 1)"),
    ("return int(not any(alpha))", "return int(any(alpha))"),
    ("if a >= mu[0]:", "if a > mu[0]:"),
    ("assign(mu[1:], rem)", "2 * assign(mu[1:], rem)"),
    ("tuple(b - a for a, b", "tuple(b + a for a, b"),
    ("assign(mu, a) ** t", "assign(mu, a) * t"),
    ("i ** k * fac(k)", "i ** k"),
    ("pm(m - 1) * m", "pm(m - 1)"),
    ("out[key] += pm(i - 1) * a", "out[key] -= pm(i - 1) * a"),
    ("Q(v, z(mu))", "Q(v, z(mu) + 1)"),
    ("pm(sum(mu) - len(mu))", "pm(sum(mu))"),
    ("a *= gaussian(h, b, q)", "a += gaussian(h, b, q)"),
    ("q ** (n - k + i) - 1", "q ** (n - k + i) + 1"),
    ("a ^ v for a in s", "a | v for a in s"),
    ("(19 if v & 8 else 0)", "(17 if v & 8 else 0)"),
    ("if frozenset(step[v] for v in s) == s", "if frozenset(step[v] for v in s) != s"),
    ("w = -1 - sum(a", "w = 1 - sum(a"),
    ("line(b, a) == (a, b)", "line(a, b) == (a, b)"),
    ("pm(n - len(cycles(g))) * chains_trace", "pm(n) * chains_trace"),
)


def flags():
    f = sys.flags
    return (["-B"] if f.dont_write_bytecode else []) + (["-S"] if f.no_site else []) + ["-O"] * f.optimize


def info():
    f = sys.flags
    return "%d,%d,%d" % (f.dont_write_bytecode, f.no_site, f.optimize)


def mutate():
    source = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, sep, tail = source.partition("# Physical edits")
    ck(bool(sep), "edit boundary")
    env = dict(os.environ, SEGRERUN=info())
    with tempfile.TemporaryDirectory(prefix="segre-face-edits-") as path:
        for i, (a, b) in enumerate(EDITS):
            ck(head.count(a) == 1 and a != b, "edit location %d" % i)
            f = pathlib.Path(path).joinpath("variant_%02d.py" % i)
            f.write_bytes((head.replace(a, b) + sep + tail).encode("ascii"))
            res = subprocess.run([sys.executable] + flags() + [str(f)], capture_output=True, env=env,
                                 timeout=60, check=False)
            killed = res.returncode == 3 and res.stdout.startswith(b"DIFFERENCE: ") and not res.stderr
            ck(killed, "survivor or harness error %d: %r %r" % (i + 1, res.stdout, res.stderr))
    return "PASS: %d physical single-line mathematical mutations rejected by value checks." % len(EDITS)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    expected = os.environ.get("SEGRERUN")
    if expected and expected != info():
        raise RuntimeError("child interpreter flags changed")
    try:
        if sys.argv[1:] == ["--mutate"]:
            print(mutate())
        elif not sys.argv[1:]:
            print(run())
        else:
            raise ValueError("usage: [--mutate]")
    except Disagreement as exc:
        print("DIFFERENCE: " + str(exc))
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
