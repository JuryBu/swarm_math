import sys

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

from collections import Counter
from functools import lru_cache
from itertools import permutations, product, accumulate
from math import comb, factorial, gcd, prod
from pathlib import Path
import subprocess
import tempfile

memo = lru_cache(None)
# Kronecker substitution. Counts per coefficient <= 18!, and <= 27!! in surgery.
X = 1 << 64


def ck(ok, name):
    if not ok:
        raise ValueError(name)


@memo
def pts(n, m):
    if not n:
        return ((),)
    return tuple((j,) + q for j in range(min(n, m), 0, -1) for q in pts(n - j, j))


@memo
def central(b):
    return prod(j ** e * factorial(e) for j, e in Counter(b).items())


@memo
def beta(shape):
    return tuple(t + len(shape) - 1 - i for i, t in enumerate(shape))


@memo
def char(beads, b):
    if not b:
        return int(all(t == len(beads) - 1 - i for i, t in enumerate(beads)))
    ans = 0
    for i, t in enumerate(beads):
        end = t - b[0]
        if end < 0 or end in beads:
            continue
        new = tuple(sorted(beads[:i] + beads[i + 1:] + (end,), reverse=True))
        crossed = sum(end < p < t for p in beads)
        ans += (-1) ** crossed * char(new, b[1:])
    return ans


@memo
def col(b):
    return tuple(char(beta(s), b) for s in pts(sum(b), sum(b)))


@memo
def content(s):
    return prod(X + j - i for i, t in enumerate(s) for j in range(t))


@memo
def weighted(a):
    return tuple((i, w * content(s)) for i, (s, w) in enumerate(zip(pts(sum(a), sum(a)), col(a))) if w)


@memo
def raw(a, b):
    v = col(b)
    return sum(w * v[i] for i, w in weighted(a) if v[i])


@memo
def D(a, b):
    p = raw(max(a, b), min(a, b))
    q, r = divmod(p, central(b))
    ck(not r, "class denominator")
    return q


@memo
def splits(a, point):
    out = {}
    freq = tuple(Counter(a).items())
    for sizes in product(*(range(int(point and i == 0), k + 1) for i, (_, k) in enumerate(freq))):
        left = tuple(t for (t, _), u in zip(freq, sizes) for _ in range(u))
        if not left or len(left) == len(a):
            continue
        right = tuple(t for (t, k), u in zip(freq, sizes) for _ in range(k - u))
        ways = prod(comb(k - int(i == 0), u - int(i == 0)) for i, ((_, k), u) in enumerate(zip(freq, sizes))) \
            if point else 1
        out.setdefault(sum(left), []).append((left, right, ways))
    return out


@memo
def T(a, b):
    n = sum(a)
    if len(a) + len(b) > n + 1:
        return 0
    total = D(a, b)
    sb = splits(b, False)
    for weight, designs in splits(a, True).items():
        for l, r, w in designs:
            for bl, br, _ in sb.get(weight, ()):
                h = T(l, bl)
                if h:
                    total -= w * h * D(r, br)
    ck(total >= 0, "component recurrence")
    return total


def expand(t):
    a = []
    while t:
        t, j = divmod(t, X)
        a.append(j)
    return tuple(a)


def prim(p):
    while p and not p[-1]:
        p.pop()
    g = gcd(*p) if p else 1
    return [v // g for v in p]


def sturm(q):
    a = prim(list(q))
    chain = [a]
    b = prim([i * a[i] for i in range(1, len(a))])
    while b:
        chain.append(b)
        r = a[:]
        while len(r) >= len(b):
            shift = len(r) - len(b)
            s = 1 if b[-1] > 0 else -1
            top = r[-1] * s
            r = [abs(b[-1]) * v for v in r]
            for j, v in enumerate(b):
                r[j + shift] -= top * v
            r = prim(r)
        a, b = b, [-v for v in r]
    return chain


def changes(seq):
    t = [v > 0 for v in seq if v]
    return sum(a != b for a, b in zip(t, t[1:]))


def realdata(q):
    chain = sturm(q)
    v = changes([p[-1] * (-1) ** (len(p) - 1) for p in chain])
    w = changes([p[0] for p in chain])
    return v, w, len(q) - len(chain[-1])


def lc(q):
    return all(b * b >= a * c for a, b, c in zip(q, q[1:], q[2:]))


def reduced(a):
    j = next(i for i, c in enumerate(a) if c)
    ck(not any(a[j + 1::2]), "parity")
    return a[j::2]


failpairs = {((9, 9), (6, 6, 6)), ((6, 6, 6), (5, 5, 4, 4))}


def census():
    zeros = [0, 1, 2, 5, 9, 19, 33, 62, 105, 184, 301, 503, 799, 1282, 1989, 3092, 4686, 7105]
    for n in range(1, 19):
        ps = pts(n, n)
        total = z = lc_bad = 0
        bad = set()
        for i, a in enumerate(ps):
            for b in ps[i:]:
                total += 1
                vals = expand(T(a, b))
                if not vals:
                    z += 1
                    continue
                ck(sum(vals) <= factorial(n) // central(b), "total bound")
                q = reduced(vals)
                v, w, degree = realdata(q)
                if v - w != degree:
                    bad.add((a, b))
                if not lc(tuple(t for t in q if t)):
                    lc_bad += 1
        print(n, total, z, len(bad), lc_bad, flush=True)
        ck(z == zeros[n - 1] and not lc_bad, "census counts")
        ck(bad == (failpairs if n == 18 else set()), "census exceptions")


def cycles(p):
    seen = set()
    lens = []
    for i in range(len(p)):
        if i in seen:
            continue
        u, k = i, 0
        while u not in seen:
            seen.add(u)
            u, k = p[u], k + 1
        lens.append(k)
    return tuple(sorted(lens, reverse=True))


def check_small(n, fixed=None):
    alltypes = pts(n, n)
    table = [(p, cycles(p)) for p in permutations(range(n))]
    for a in alltypes if fixed is None else (fixed,):
        g, i = [], 0
        for m in a:
            g.extend(tuple(range(i + 1, i + m)) + (i,))
            i += m
        un, tr = Counter(), Counter()
        for p, b in table:
            if fixed and b != fixed:
                continue
            prodtype = cycles(tuple(p[v] for v in g))
            val = X ** len(prodtype)
            un[b] += val
            got, stack = {0}, [0]
            while stack:
                k = stack.pop()
                for u in (g[k], p[k]):
                    if u not in got:
                        stack.append(u)
                        got.add(u)
            if len(got) == n:
                tr[b] += val
        for b in alltypes if fixed is None else (fixed,):
            ck(D(a, b) == un[b], "direct unrestricted")
            ck(T(a, b) == tr[b], "direct transitive")
        if not fixed:
            for d in range(1, n + 1):
                b = (d,) + (1,) * (n - d)
                denom = comb(n, d) * factorial(d)
                ck(hook_symbol(a, d) * (factorial(n) // central(b)) == tr[b] * denom, "hook")


def hook_symbol(a, d):
    # Build the bivariate coefficient table, then divide the symbol by 1-z.
    tab = {(0, 0): 1}
    for m in a:
        nr = Counter()
        for (t, j), v in tab.items():
            for k in range(1, min(m, d - t) + 1):
                w = v * comb(m, k)
                nr[t + k, j] += w
                nr[t + k, j + k] -= w
        tab = nr
    f = [tab.get((d, j), 0) for j in range(d + 1)]
    ck(sum(f) == 0, "symbol division")
    ck(f[::-1] == [(-1) ** len(a) * v for v in f], "symbol reciprocity")
    if len(a) <= d:
        ck(f[0] > 0 and f[-1] != 0, "symbol endpoints")
    g = tuple(accumulate(f))[:-1]
    return sum(w * prod(X - j + k for k in range(d)) for j, w in enumerate(g))


@memo
def pair(ds):
    if not ds:
        return 1
    i, rest = ds[0], ds[1:]
    if not i:
        return X * pair(rest)
    ans = 0
    for pos, j in enumerate(rest):
        vals = rest[:pos] + rest[pos + 1:] + (i + j - 2,)
        ans += j * pair(tuple(sorted(vals)))
    for s in range(i - 1):
        vals = rest + (s, i - 2 - s)
        ans += pair(tuple(sorted(vals)))
    return ans


def paired(k):
    # Both odd vertices must be together; choose that component's bivalent vertices.
    res = pair(tuple(sorted((13, 11) + (2,) * k)))
    for j in range(k):
        res -= comb(k, j) * paired(j) * pair((2,) * (k - j))
    return res


Q = ((3610454400, 19185227248, 10124616600, 1327259241, 57771725, 936999, 5775, 12),
     (130015872, 690582792, 364558648, 47760755, 2074425, 33125, 175),
     (1479780, 2565299, 873400, 92532, 3520, 44))


def transpose(s):
    return tuple(sum(t > j for t in s) for j in range(s[0]))


def subs(s):
    v = {0}
    for j in s:
        v |= {i + j for i in v}
    return v - {0, sum(s)}


def signs(vals):
    return "".join("+" if v > 0 else "-" if v < 0 else "0" for v in vals)


def checks(full):
    a, b, c = (9, 9), (6, 6, 6), (5, 5, 4, 4)
    ck((subs(a), subs(b), subs(c)) == ({9}, {6, 12}, {4, 5, 8, 9, 10, 13, 14}), "subsets")
    ck(central(b) == 1296, "class size")
    cols = [col(t) for t in (a, b, c)]
    for i, s in enumerate((a, b, c)):
        for j, t in enumerate((a, b, c)):
            ck(sum(u * v for u, v in zip(cols[i], cols[j])) == (central(t) if i == j else 0), "orthogonality")
    vals = {s: u * v for s, u, v in zip(pts(18, 18), *cols[:2]) if u * v}
    hw = [1] * 6 + [-2] * 3 + [2] * 3 + [-1] * 6
    wanted = {(18 - i,) + (1,) * i: w for i, w in enumerate(hw)}
    for s in ((9, 7, 1, 1), (8, 6, 2, 1, 1), (7, 5, 2, 2, 1, 1)):
        wanted[s] = -6
        wanted[transpose(s)] = 6
    ck(vals == wanted, "character support")
    for i, (s, t, factor) in enumerate(((a, b, 144), (b, c, 3240))):
        ev = sum(v * X ** (1 + 2 * j) for j, v in enumerate(Q[i]))
        ck(T(s, t) == D(s, t) == factor * ev, "witness")
    example = (3, 3, 2)
    ck(D(example, example) == 660 * X ** 2 + 424 * X ** 4 + 35 * X ** 6 + X ** 8, "Stanley")
    ck(T(example, example) == 648 * X ** 2 + 360 * X ** 4, "correction")
    ck(central(example) * 1120 == factorial(8), "example denominator")
    consts = (("++++----", "++++----", 6, 1), ("+++++--", "++++---", 5, 1), ("++++--", "++++--", 4, 1))
    for i, q in enumerate(Q):
        chain = sturm(q)
        ck([len(p) for p in chain] == list(range(len(q), 0, -1)), "squarefree")
        v, w, deg = realdata(q)
        ck((signs(p[0] for p in chain), signs(p[-1] for p in chain), v, w) == consts[i], "Sturm signs")
        ck(v - w == deg - 2 and lc(q), "one complex pair and LC")
    base = paired(0)
    ck(base == X ** 2 * 63063 * sum(v * X ** (2 * j) for j, v in enumerate(Q[2])), "base coefficients")
    ck(sum(expand(base)) == prod(range(1, 24, 2)) and gcd(*expand(base)) == 63063, "pairing mass")
    for k, lift in enumerate((1, 24, 624)):
        ck(paired(k) == lift * base and lift == comb(k + 11, 11) * factorial(k) * 2 ** k, "subdivision")
    ck(realdata([1, 2, 1]) == (1, 0, 1), "repeated root")
    for n in range(1, 8 if full else 5):
        check_small(n)
    if full:
        check_small(8, example)
    print("witnesses 5/7 4/6 3/5; correction 648 360; lifts 1 24 624; direct and hook OK")


def mutants():
    return (
        ("return prod(j ** e * factorial(e)", "return prod(j ** e * (1 + factorial(e))"),
        ("end = t - b[0]", "end = t - b[0] - 1"),
        ("if end < 0 or", "if end <= 0 or"),
        ("crossed = sum(end < p < t", "crossed = sum(end < p <= t"),
        ("(-1) ** crossed * char", "1 ** crossed * char"),
        ("prod(X + j - i", "prod(X + j + i"),
        ("w * v[i] for i, w", "w * abs(v[i]) for i, w"),
        ("divmod(p, central(b))", "divmod(p, central(b) + 1)"),
        ("total = D(a, b)", "total = 2 * D(a, b)"),
        ("total -= w * h * D(r, br)", "total -= 2 * w * h * D(r, br)"),
        ("len(a) + len(b) > n + 1", "len(a) + len(b) >= n + 1"),
        ("i * a[i] for i in range", "(i + 1) * a[i] for i in range"),
        ("b, [-v for v in r]", "b, [v for v in r]"),
        ("p[-1] * (-1) ** (len(p) - 1)", "p[-1]"),
        ("return v, w, len(q) - len(chain[-1])", "return v, w, len(q) - 1"),
        ("return all(b * b >= a * c", "return all(b * b <= a * c"),
        ("val = X ** len(prodtype)", "val = X ** (1 + len(prodtype))"),
        ("for u in (g[k], p[k]):", "for u in (g[k], g[k]):"),
        ("if len(got) == n:", "if len(got) < n:"),
        ("comb(n, d) * factorial(d)", "comb(n, d) * factorial(d - 1)"),
        ("w = v * comb(m, k)", "w = v"),
        ("nr[t + k, j] += w", "nr[t + k, j] -= w"),
        ("nr[t + k, j + k] -= w", "nr[t + k, j + k] += w"),
        ("g = tuple(accumulate(f))[:-1]", "g = tuple(accumulate(f))[1:]"),
        ("prod(X - j + k for k", "prod(X + j + k for k"),
        ("return X * pair(rest)", "return pair(rest)"),
        ("ans += j * pair(tuple(sorted(vals)))", "ans += pair(tuple(sorted(vals)))"),
        ("for s in range(i - 1):", "for s in range(1, i - 1):"),
        ("res -= comb(k, j) * paired(j)", "res -= paired(j)"),
        ("wanted[s] = -6", "wanted[s] = 6"),
        ("wanted[transpose(s)] = 6", "wanted[transpose(s)] = -6"),
        ("(a, b, 144), (b, c, 3240)", "(a, b, 145), (b, c, 3240)"),
        ("648 * X ** 2 + 360 * X ** 4", "618 * X ** 2 + 387 * X ** 4 + 3 * X ** 6"),
        ("((1, 24, 624)):", "((1, 24, 625)):"),
        ("63063 * sum(v * X", "63064 * sum(v * X"),
    )


def mutate():
    base = Path(__file__).read_bytes().decode("ascii")
    head, tail = base.split("\ndef mutants():\n", 1)
    count = 0
    positions = set()
    with tempfile.TemporaryDirectory() as tmp:
        for a, b in mutants():
            ls = head.splitlines(True)
            ids = [i for i, s in enumerate(ls) if a in s]
            ck(len(ids) == 1, "ambiguous mutant " + a)
            i = ids[0]
            ck(i not in positions, "repeated target line")
            positions.add(i)
            ls[i] = ls[i].replace(a, b)
            changed = "".join(ls) + "\ndef mutants():\n" + tail
            compile(changed, "<physical-mutation>", "exec")
            path = Path(tmp).joinpath("mutant_" + str(i) + ".py")
            path.write_bytes(changed.encode("ascii"))
            receipts = []
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(path), "--probe"]
                r = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
                ok_out = r.stdout.startswith(b"AUDIT_REJECT: ") and r.stdout.count(b"\n") == 1
                ck(r.returncode == 9 and ok_out and not r.stderr, "survived or invalid kill " + a)
                receipts.append(r.stdout)
            ck(receipts[0] == receipts[1], "mode-dependent kill")
            count += 1
    print("physical single-line mutants:", count, "killed in both normal and optimized interpreters")


if __name__ == "__main__":
    try:
        mode = tuple(sys.argv[1:])
        if mode == ("--census",):
            census()
        elif mode == ("--mutate",):
            mutate()
        elif mode in ((), ("--probe",)):
            checks(not mode)
        else:
            sys.exit(2)
    except ValueError as err:
        print("AUDIT_REJECT:", err)
        sys.exit(9)
