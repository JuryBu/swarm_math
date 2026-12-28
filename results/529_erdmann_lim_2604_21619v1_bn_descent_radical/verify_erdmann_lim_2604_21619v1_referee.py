"""Independent finite audit. Default: full ranks and dual-mode physical mutation campaign."""
import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def check(yes, name):
    if not yes:
        raise Mismatch(name)


def cuts(n, mask):
    p = [i for i in range(n) if mask & (1 << i)] + [n]
    return tuple(y - x for x, y in zip(p, p[1:]))


def desc(g):
    return sum(1 << i for i, (a, b) in enumerate(zip((0,) + g, g)) if a > b)


def inverse(g):
    h = [0] * len(g)
    for i, v in enumerate(g, 1):
        h[abs(v) - 1] = i if v > 0 else -i
    return tuple(h)


def group_table(n, qs):
    # For fixed z and each u, v=u^{-1}z. Histogram by exact descent pairs.
    # Boolean zeta on both factors gives the coefficient of z in every x_J x_K.
    # Inverse upper zeta on the product recovers its integral Solomon coordinates.
    group = [tuple(i * s for i, s in zip(p, h)) for p in itertools.permutations(range(1, n + 1))
             for h in itertools.product((-1, 1), repeat=n)]
    d = 1 << n
    hist = {}
    # Reindex signed letters as 0,...,2n-1 for fast window composition.
    ix = {g: desc(g) for g in group}
    lookup = [(ix[g], inverse(g)) for g in group]
    alphabet = tuple(range(-n, 0)) + tuple(range(1, n + 1))
    encoded = {a: i for i, a in enumerate(alphabet)}
    lookup = [(k, tuple(h[a-1] if a > 0 else -h[-a-1] for a in alphabet)) for k, h in lookup]
    for z in group:
        code = [encoded[a] for a in z]
        h = [0] * (d * d)
        if n == 5:
            a, b, c, e, f = code
            for row, t in lookup:
                col = ix[t[a], t[b], t[c], t[e], t[f]]
                h[row * d + col] += 1
        else:
            for row, t in lookup:
                col = ix[tuple(t[i] for i in code)]
                h[row * d + col] += 1
        dz = ix[z]
        if dz in hist:
            check(hist[dz] == h, "group-ring closure")
        else:
            hist[dz] = h
    check(len(hist) == d and len(group) == d * math.factorial(n), "group size and all descents")
    for h in hist.values():
        for step in range(2 * n):
            bit = 1 << step
            for k in range(d * d):
                if k & bit:
                    h[k] += h[k ^ bit]
    for step in range(n):
        bit = 1 << step
        for k in range(d):
            if not k & bit:
                hist[k] = [a - b for a, b in zip(hist[k], hist[k | bit])]
    return {(p, q): {r: hist[j][i*d+k] for j, r in enumerate(qs) if hist[j][i*d+k]}
            for i, p in enumerate(qs) for k, q in enumerate(qs)}


@lru_cache(None)
def fills(caps, size):
    if not caps:
        return ((),) if size == 0 else ()
    return tuple((x,) + a for x in range(min(caps[0], size) + 1) for a in fills(caps[1:], size - x))


def positive(v):
    return tuple(x for x in v if x)


@lru_cache(None)
def column(caps, size, first):
    # First column is unsigned. Every interior entry otherwise has TWO independent colors.
    # Read negative rows in reverse order, then center, then positive rows forwards.
    opts = Counter()
    for used in fills(caps, size):
        remain = tuple(a - b for a, b in zip(caps, used))
        if first:
            opts[remain, positive(used[1:])] += 1
        else:
            for neg in itertools.product(*(range(x + 1) for x in used[1:])):
                pos = tuple(x - y for x, y in zip(used[1:], neg))
                opts[remain, positive(neg[::-1] + used[:1] + pos)] += 1
    return opts


@lru_cache(None)
def suffix(caps, qs):
    if not qs:
        return {(): 1} if not any(caps) else {}
    ans = Counter()
    for (tail, left), a in column(caps, qs[0], False).items():
        for right, b in suffix(tail, qs[1:]).items():
            ans[left + right] += a * b
    return ans


def matrix(n, p, q):
    caps = (n - sum(p),) + p
    ans = Counter()
    for (tail, left), a in column(caps, n - sum(q), True).items():
        for right, b in suffix(tail, q).items():
            ans[left + right] += a * b
    return ans


def tuples(n, t, q):
    # Separate enumeration of (2), not used by matrix or group_table.
    choices = [[(u, v, x-u-v) for u in range(x+1) for v in range(x-u+1)] for x in q]
    for triples in itertools.product(*choices):
        used = sum(u + w for u, v, w in triples)
        h = t - used
        if 0 <= h <= n - sum(q):
            yield h, triples


def output(term):
    h, groups = term
    return positive((h,) + sum(groups, ()))


def toggle(term):
    h, groups = term
    for i, (u, v, w) in enumerate(groups):
        if v == 0 and bool(u) != bool(w):
            return h, groups[:i] + ((w, v, u),) + groups[i+1:]
    raise Mismatch("no selected monochromatic interval")


def graded(n, t, q):
    a = Counter()
    if t <= n - sum(q):
        a[(t,) + q] += 1
    for i, x in enumerate(q):
        for l in range(1, x):
            r = x - l
            key = q[:i] + (l, r) + q[i+1:]
            a[key] += int(t == l) + int(t == r) + int(t == x)
    return {k for k, v in a.items() if v % 2}


def vector(qs, xs):
    return sum(1 << i for i, q in enumerate(qs) if xs.get(q, 0) % 2)


def add(v, basis):
    while v:
        pivot = v.bit_length() - 1
        if pivot not in basis:
            basis[pivot] = v
            return
        v ^= basis[pivot]


def apply(cols, v):
    out = 0
    while v:
        bit = v & -v
        out ^= cols[bit.bit_length()-1]
        v -= bit
    return out


def radical(n, qs, mats):
    # Start with kernel of group-ring augmentation, a genuine algebra map.
    # Its nilpotence is tested, not assumed. Multiply full subspaces, not just pivots' coordinates.
    order = (1 << n) * math.factorial(n)
    null = []
    for i, q in enumerate(qs):
        b = n - sum(q)
        denom = (1 << b) * math.factorial(b) * math.prod(math.factorial(k) for k in q)
        if (order // denom) % 2 == 0:
            null.append(i)
    check(len(null) + 1 == len(qs) and 0 not in null, "augmentation kernel")
    space = {j: 1 << j for j in range(len(qs))}
    dims = []
    for m in range(n + 2):
        mask = sum(1 << j for j, q in enumerate(qs) if len(q) >= m)
        check(len(space) == bin(mask).count("1"), "power dimension")
        check(all((v & ~mask) == 0 for v in space.values()), "power subspace containment")
        dims.append(len(space))
        newer = {}
        for i in null:
            for v in space.values():
                add(apply(mats[i], v), newer)
        space = newer
    check(dims[-1] == 0, "nilpotent kernel")
    layers = tuple(a-b for a, b in zip(dims, dims[1:]))
    check(layers == tuple(math.comb(n, m) for m in range(n+1)), "all radical layers")
    return layers


def audit(n, use_group):
    qs = [cuts(n, i) for i in range(1 << n)]
    check(len(set(qs)) == 1 << n and qs[0] == (), "composition indexing")
    perm = group_table(n, qs) if use_group else None
    mats = []
    generators = {}
    full = (1 << n) - 1
    for p in qs:
        row = []
        for q in qs:
            m = matrix(n, p, q)
            if perm is not None:
                check(perm[p, q] == m, "permutation vs signed matrix")
            if not p or not q:
                check(m == {p + q: 1}, "two sided identity")
            if len(p) == 1:
                t = p[0]
                terms = set(tuples(n, t, q))
                check(Counter(output(x) for x in terms) == m, "coatom tuples")
                for x in terms:
                    r = output(x)
                    check(sum(r) == sum(q) + x[0] and len(r) >= len(q), "weight and length")
                    if len(r) == len(q):
                        y = toggle(x)
                        check(y != x and y in terms and toggle(y) == x and output(y) == r, "involution")
                check(all(sum(r) <= t + sum(q) for r in m), "weight bound")
                if sum(p+q) <= n:
                    top = {r: v for r, v in m.items() if sum(r) == sum(p+q)}
                    check(top == {p+q: 1}, "unit pivot")
                check(all(v % 2 == 0 for r, v in m.items() if len(r) <= len(q)), "strict raising")
                lead = {r for r, v in m.items() if len(r) == len(q)+1 and v % 2}
                check(lead == graded(n, t, q), "graded action")
                generators[t, q] = m
            row.append(vector(qs, m))
        mats.append(row)
    words = {(): {(): 1}}
    for q in sorted(qs[1:], key=len):
        acc = Counter()
        for s, a in words[q[1:]].items():
            for r, b in generators[q[0], s].items():
                acc[r] += a * b
        check(acc.get(q) == 1 and all(r == q or sum(r) < sum(q) for r in acc), "integral words")
        words[q] = acc
    layers = radical(n, qs, mats)
    if n == 2:
        for i in (1, 2):
            for j in (1, 2):
                check(vector(qs, generators[i, (j,)]) == ((1 << full) if i == j else 0), "n=2 multiplication")
    suffix.cache_clear()
    column.cache_clear()
    return layers

# PHYSICAL PATCH TABLE
# Patches are applied only above this marker, to distinct arithmetic/structural expressions.
PATCHES = (
    ("if a > b)", "if a < b)"),
    ("i if v > 0 else -i", "-i if v > 0 else i"),
    ("h[k] += h[k ^ bit]", "h[k] -= h[k ^ bit]"),
    ("[a - b for a, b in zip(hist", "[a + b for a, b in zip(hist"),
    ("hist[k | bit])]", "hist[(d-1) ^ k])]"),
    ("if size == 0 else ()", "if size == 1 else ()"),
    ("min(caps[0], size) + 1", "min(caps[0], size)"),
    ("zip(caps, used))", "zip(caps, reversed(used)))"),
    ("positive(used[1:])", "positive(used)"),
    ("range(x + 1) for x in used[1:]", "range(max(1, x)) for x in used[1:]"),
    ("positive(neg[::-1] + used[:1] + pos)", "positive(neg[::-1] + pos + used[:1])"),
    ("x - y for x, y in zip(used[1:], neg)", "x + y for x, y in zip(used[1:], neg)"),
    ("not any(caps) else {}", "any(caps) else {}"),
    ("ans[left + right] += a * b", "ans[right + left] += a * b"),
    ("(n - sum(p),) + p", "(n - sum(p),) + p[::-1]"),
    ("column(caps, n - sum(q), True)", "column(caps, n - sum(q), False)"),
    ("x-u-v) for u", "x-u) for u"),
    ("sum(u + w for u, v, w", "sum(u + v for u, v, w"),
    ("h = t - used", "h = t + used"),
    ("0 <= h <= n - sum(q)", "0 < h <= n - sum(q)"),
    ("positive((h,) + sum(groups, ()))", "positive(sum(groups, ()) + (h,))"),
    ("((w, v, u),)", "((u, v, w),)"),
    ("if t <= n - sum(q):", "if t < n - sum(q):"),
    ("a[(t,) + q] += 1", "a[q + (t,)] += 1"),
    ("range(1, x):", "range(1, x-1):"),
    ("int(t == l) + int(t == r)", "int(t == l) + int(t != r)"),
    ("+ int(t == x)", "+ int(t != x)"),
    ("if v % 2}", "if v % 2 == 0}"),
    ("if xs.get(q, 0) % 2", "if xs.get(q, 0) % 2 == 0"),
    ("(order // denom) % 2 == 0", "(order // denom) % 2 == 1"),
    ("out ^= cols[bit.bit_length()-1]", "out ^= cols[0]"),
    ("for r, b in generators[q[0], s].items()", "for r, b in generators[q[-1], s].items()"),
    ("acc[r] += a * b", "acc[r] += a + b"),
)


def smoke():
    for n in range(1, 4):
        audit(n, True)


def campaign():
    here = pathlib.Path(__file__)
    source = here.read_bytes().decode("ascii")
    code, tail = source.split("\n# PHYSICAL PATCH TABLE\n")
    flagsets = (("-B", "-S"), ("-B", "-S", "-O"))
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(PATCHES, 1):
            check(old in code and "\n" not in old+new, "patch target")
            # Replace first physical occurrence only, even when a formula occurs in two branches.
            changed = code.replace(old, new, 1) + "\n# PHYSICAL PATCH TABLE\n" + tail
            check(sum(x != y for x, y in zip(source.splitlines(), changed.splitlines())) == 1, "one line")
            file = pathlib.Path(tmp, "mut_%02d.py" % i)
            file.write_bytes(changed.encode("ascii"))
            results = []
            for flags in flagsets:
                cp = subprocess.run([sys.executable, *flags, str(file), "--smoke"], capture_output=True,
                                    timeout=120)
                results.append((cp.returncode, cp.stdout, cp.stderr))
            check(results[0] == results[1] == (7, b"MATHEMATICAL MISMATCH\n", b""), "survivor %d" % i)
    return len(PATCHES)


def main():
    if sys.argv[1:] == ["--smoke"]:
        try:
            smoke()
        except Mismatch:
            print("MATHEMATICAL MISMATCH")
            return 7
        print("SMOKE OK")
        return 0
    if sys.argv[1:] == ["--mutations"]:
        print("physical dual-mode kills:", campaign())
        return 0
    check(sys.argv[1:] in ([], ["--ranks"]), "arguments")
    src = pathlib.Path(__file__).read_bytes()
    check(b"\r" not in src and src.endswith(b"\n") and max(map(len, src.splitlines())) <= 115, "source form")
    tree = ast.parse(src.decode("ascii"))
    check(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "source grammar")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "integer")
    for n in range(1, 8):
        layers = audit(n, n <= 5)
        print("rank %d; pairs %d; ring %s; layers %s" % (n, 4**n, "yes" if n <= 5 else "matrix", layers))
    if len(sys.argv) == 1:
        print("physical dual-mode kills:", campaign())
    return 0


if __name__ == "__main__":
    sys.exit(main())
