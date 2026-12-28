"""Exact type B descent products. A normal invocation includes physical mutation testing."""
import ast
import hashlib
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


def check(value, label):
    if not value:
        print("MATH_MISMATCH " + label)
        raise SystemExit(17)


def parts(n, mask):
    cuts = [j for j in range(n) if mask & (1 << j)]
    ends = cuts[1:] + [n]
    return tuple(v - u for u, v in zip(cuts, ends))


def bitset(q, n):
    pos = n - sum(q)
    mask = 0
    for t in q:
        mask |= 1 << pos
        pos += t
    return mask


def positives(xs):
    return tuple(x for x in xs if x > 0)


@lru_cache(None)
def splits(q, t):
    if not q:
        return (((),), ())[t != 0]
    b = q[0]
    out = []
    for neg in range(min(b, t) + 1):
        for pos in range(min(b - neg, t - neg) + 1):
            mid = b - neg - pos
            pref = positives((neg, mid, pos))
            r = t - neg - pos
            for suffix in splits(q[1:], r):
                out.append(pref + suffix)
    return tuple(out)


def coatom(n, t, q):
    b = n - sum(q)
    out = Counter()
    for h in range(min(t, b) + 1):
        for s in splits(q, t - h):
            v = positives((h,)) + s
            out[v] += 1
    return out


def singleton_layer(n, t, q):
    b = n - sum(q)
    ans = Counter()
    if t <= b:
        ans[(t,) + q] += 1
    for j, z in enumerate(q):
        for u in range(1, z):
            v = z - u
            mult = int(t == u) + int(t == v) + int(t == z)
            ans[q[:j] + (u, v) + q[j + 1:]] += mult
    return {w for w, k in ans.items() if k % 2}


def vector(counter, ids):
    out = 0
    for s, k in counter.items():
        if k % 2:
            out ^= 1 << ids[s]
    return out


def coords(vec):
    while vec:
        bit = vec & -vec
        yield bit.bit_length() - 1
        vec ^= bit


def apply(op, vec):
    out = 0
    for j in coords(vec):
        out ^= op[j]
    return out


def echelon(vectors):
    piv = {}
    for a in vectors:
        while a:
            p = a.bit_length() - 1
            if p not in piv:
                piv[p] = a
                break
            a ^= piv[p]
    return tuple(piv.values())


def inv(w):
    out = [0] * len(w)
    for j, u in enumerate(w, 1):
        out[abs(u) - 1] = j if u > 0 else -j
    return tuple(out)


def desc(w):
    prev = 0
    mask = 0
    for j, u in enumerate(w):
        if u < prev:
            mask |= 1 << j
        prev = u
    return mask


def conjugate(w, j):
    # Index of w s_j w^{-1} if it is simple; -1 otherwise.
    if j == 0:
        return 0 if abs(w[0]) == 1 else -1
    u, v = w[j-1], w[j]
    if u * v > 0 and abs(abs(u) - abs(v)) == 1:
        return min(abs(u), abs(v))
    return -1


def supers(mask, n):
    other = ((1 << n) - 1) ^ mask
    sub = other
    while True:
        yield sub | mask
        if not sub:
            return
        sub = (sub - 1) & other


def direct(n):
    # Literal Coxeter double-coset sum, integral coefficients, no products of words.
    N = 1 << n
    allbits = N - 1
    full = [[Counter() for j in range(N)] for i in range(N)]
    for perm in itertools.permutations(range(1, n + 1)):
        for signs in itertools.product((-1, 1), repeat=n):
            w = tuple(u * v for u, v in zip(perm, signs))
            leftcuts, rightcuts = desc(inv(w)), desc(w)
            trans = [conjugate(w, j) for j in range(n)]
            for i in supers(leftcuts, n):
                leftset = allbits ^ i
                keep = sum(1 << j for j, h in enumerate(trans) if h >= 0 and leftset & (1 << h))
                for k in supers(rightcuts, n):
                    out = allbits ^ (keep & (allbits ^ k))
                    full[i][k][out] += 1
    return full


def table(n, oracle=False):
    N = 1 << n
    qs = tuple(parts(n, m) for m in range(N))
    ids = {q: i for i, q in enumerate(qs)}
    check(all(sum(q) <= n and all(t > 0 for t in q) for q in qs), "valid_parts")
    check(len(ids) == N and all(bitset(q, n) == i for i, q in enumerate(qs)), "cuts")
    basis = [[1 << i for i in range(N)]] + [None] * (N - 1)
    one = direct(n) if oracle else None
    for t in range(1, n + 1):
        op = []
        for i, q in enumerate(qs):
            c = coatom(n, t, q)
            if oracle:
                d = {qs[j]: v for j, v in one[ids[(t,)]][i].items()}
                check(c == d, "integer_coatom")
            check(all(sum(w) <= t + sum(q) for w in c), "weight_bound")
            if t + sum(q) <= n:
                tops = {w: v for w, v in c.items() if sum(w) == t + sum(q)}
                check(tops == {(t,) + q: 1}, "weight_pivot")
            odd = {w for w, v in c.items() if v % 2}
            check(all(len(w) > len(q) for w in odd), "strict_length")
            layer = {w for w in odd if len(w) == len(q) + 1}
            check(layer == singleton_layer(n, t, q), "degree_one")
            op.append(vector(c, ids))
        basis[ids[(t,)]] = op
    for q in sorted(qs, key=sum):
        if len(q) < 2:
            continue
        t, tail = q[0], q[1:]
        op = basis[ids[(t,)]]
        err = op[ids[tail]] ^ (1 << ids[q])
        check(all(sum(qs[j]) < sum(q) for j in coords(err)), "correction")
        row = [apply(op, col) for col in basis[ids[tail]]]
        for j in coords(err):
            row = [u ^ v for u, v in zip(row, basis[j])]
        basis[ids[q]] = row
    for i, q in enumerate(qs):
        check(basis[i][0] == 1 << i, "unit")
        for k, r in enumerate(qs):
            col = basis[i][k]
            check(all(len(qs[j]) >= len(q) + len(r) for j in coords(col)), "filtered")
            if oracle:
                ref = one[i][k]
                bits = sum(1 << j for j, v in ref.items() if v % 2)
                check(col == bits, "full_direct")
    if n == 2:
        x, y = ids[(1,)], ids[(2,)]
        check(basis[x][y] == basis[y][x] == 0, "mixed")
        check(basis[x][x] == basis[y][y] == 1 << ids[(1, 1)], "squares")
    return basis, qs



@lru_cache(None)
def column(size, caps, labels):
    # Distinct slots count separately even when they draw from the same ordinary row.
    if not labels:
        return ((caps, ()),) if size == 0 else ()
    i = labels[0]
    out = []
    for z in range(min(caps[i], size) + 1):
        rest = caps[:i] + (caps[i] - z,) + caps[i + 1:]
        for new, word in column(size - z, rest, labels[1:]):
            out.append((new, (z,) + word))
    return tuple(out)


@lru_cache(None)
def template(caps, demands, core):
    if not demands:
        return frozenset([()]) if not any(caps) else frozenset()
    d = len(caps) - 1
    labels = tuple(range(d + 1))
    # In an ordinary singleton column, each choice of a noncentral row pairs with its other sign.
    if not core and demands[0] == 1:
        if not caps[0]:
            return frozenset()
        smaller = (caps[0] - 1,) + caps[1:]
        return frozenset((1,) + s for s in template(smaller, demands[1:], False))
    if not core:
        labels = tuple(range(d, 0, -1)) + labels
    odds = set()
    for rest, pieces in column(demands[0], caps, labels):
        prefix = positives(pieces[1:] if core else pieces)
        for s in template(rest, demands[1:], False):
            term = prefix + s
            if term in odds:
                odds.remove(term)
            else:
                odds.add(term)
    return frozenset(odds)


def matrix_audit(n, rows, qs):
    count = 0
    for i, p in enumerate(qs):
        if i % 16 == 0:
            column.cache_clear()
            template.cache_clear()
        for j, q in enumerate(qs):
            want = template((n - sum(p),) + p, (n - sum(q),) + q, True)
            got = {qs[k] for k in coords(rows[i][j])}
            check(got == want, "independent_signed_matrix")
            count += 1
    column.cache_clear()
    template.cache_clear()
    return count


def powers(n, basis, qs):
    # R is the span of all nonempty q. Compute R times the ACTUAL previous span.
    current = tuple(1 << j for j in range(len(qs)))
    dims = [len(current)]
    for k in range(1, n + 2):
        current = echelon(apply(op, c) for op in basis[1:] for c in current)
        exact = [1 << i for i, q in enumerate(qs) if len(q) >= k]
        check(len(echelon(current + tuple(exact))) == len(exact) == len(current), "power_space")
        dims.append(len(current))
    layers = [a - b for a, b in zip(dims, dims[1:])]
    check(layers == [math.comb(n, k) for k in range(n + 1)], "layers")
    return layers


def signature(n, rows):
    width = ((1 << n) + 7) // 8
    h = hashlib.sha256()
    for row in rows:
        for col in row:
            h.update(col.to_bytes(width, "little"))
    return h.hexdigest()


def smoke():
    check(conjugate((-1, 2), 0) == 0 and conjugate((-1, 2), 1) == -1, "simple_reflections")
    check(desc((1, 2, 3)) == 0 and desc((-3, -2, -1)) == 1, "signed_descents")
    for n in range(1, 5):
        rows, qs = table(n, True)
        powers(n, rows, qs)
        matrix_audit(n, rows, qs)


# Unique exact production lines, replaced one at a time. All replacements are valid Python.
EDITS = [
    ("labels = tuple(range(d, 0, -1)) + labels", "labels = labels + tuple(range(d, 0, -1))"),
    ("prefix = positives(pieces[1:] if core else pieces)", "prefix = positives(pieces)"),
    ("term = prefix + s", "term = s + prefix"),
    ("odds.remove(term)", "odds.add(term)"),
    ("ends = cuts[1:] + [n]", "ends = cuts[1:] + [n + 1]"),
    ("return tuple(v - u for u, v in zip(cuts, ends))", "return tuple(v + u for u, v in zip(cuts, ends))"),
    ("pos = n - sum(q)", "pos = n"),
    ("pos += t", "pos += 1"),
    ("return (((),), ())[t != 0]", "return (((),), ())[t == 0]"),
    ("for neg in range(min(b, t) + 1):", "for neg in range(min(b, t)):"),
    ("for pos in range(min(b - neg, t - neg) + 1):", "for pos in range(min(b - neg, t - neg)):"),
    ("mid = b - neg - pos", "mid = b - neg"),
    ("pref = positives((neg, mid, pos))", "pref = positives((neg, pos, mid))"),
    ("r = t - neg - pos", "r = t - neg"),
    ("out.append(pref + suffix)", "out.append(suffix + pref)"),
    ("for h in range(min(t, b) + 1):", "for h in range(min(t, b)):"),
    ("for s in splits(q, t - h):", "for s in splits(q, t):"),
    ("v = positives((h,)) + s", "v = s + positives((h,))"),
    ("out[v] += 1", "out[v] += 2"),
    ("if t <= b:", "if t < b:"),
    ("ans[(t,) + q] += 1", "ans[q + (t,)] += 1"),
    ("for u in range(1, z):", "for u in range(2, z):"),
    ("v = z - u", "v = z"),
    ("mult = int(t == u) + int(t == v) + int(t == z)", "mult = int(t == u) + int(t == v)"),
    ("ans[q[:j] + (u, v) + q[j + 1:]] += mult", "ans[q[:j] + (u, v) + q[j + 1:]] += 2 * mult"),
    ("if k % 2:", "if not k % 2:"),
    ("out ^= 1 << ids[s]", "out ^= 1"),
    ("out ^= op[j]", "out ^= op[0]"),
    ("out[abs(u) - 1] = j if u > 0 else -j", "out[abs(u) - 1] = j"),
    ("if u < prev:", "if u > prev:"),
    ("prev = u", "prev = abs(u)"),
    ("return 0 if abs(w[0]) == 1 else -1", "return 0 if w[0] == 1 else -1"),
    ("if u * v > 0 and abs(abs(u) - abs(v)) == 1:", "if abs(abs(u) - abs(v)) == 1:"),
    ("return min(abs(u), abs(v))", "return max(abs(u), abs(v))"),
    ("yield sub | mask", "yield sub"),
    ("leftcuts, rightcuts = desc(inv(w)), desc(w)", "leftcuts, rightcuts = desc(w), desc(inv(w))"),
    ("leftset = allbits ^ i", "leftset = i"),
    ("out = allbits ^ (keep & (allbits ^ k))", "out = allbits ^ (keep & k)"),
    ("full[i][k][out] += 1", "full[i][k][out] += 2"),
    ("row = [u ^ v for u, v in zip(row, basis[j])]", "row = [u for u, v in zip(row, basis[j])]"),
    ("basis[ids[q]] = row", "basis[ids[q]] = [0] * N"),
    ("return tuple(piv.values())", "return tuple(piv.values())[1:]"),
]


def flags():
    f = ["-B", "-S"]
    if sys.flags.optimize:
        f.append("-O")
    return f


def mutate(source):
    lines = source.splitlines(True)
    start = next(i for i, line in enumerate(lines) if line.startswith("# Unique exact production"))
    with tempfile.TemporaryDirectory() as folder:
        f = pathlib.Path(folder, "copy.py")
        for old, replacement in EDITS:
            hits = [i for i, line in enumerate(lines[:start]) if line.strip() == old]
            if len(hits) != 1:
                raise RuntimeError(("nonunique mutation", old, hits))
            i = hits[0]
            copy = lines[:]
            copy[i] = copy[i].replace(old, replacement)
            f.write_bytes("".join(copy).encode("ascii"))
            res = subprocess.run([sys.executable] + flags() + [str(f), "probe", str(sys.flags.optimize)],
                                 capture_output=True, timeout=30)
            if res.returncode != 17 or not res.stdout.startswith(b"MATH_MISMATCH ") or res.stderr:
                raise RuntimeError(("not mathematically killed", old, res.returncode, res.stdout, res.stderr))
    return len(EDITS)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "probe":
        if not sys.flags.dont_write_bytecode or not sys.flags.no_site or int(sys.argv[2]) != sys.flags.optimize:
            raise RuntimeError("child interpreter flag mismatch")
        smoke()
        print("PROBE_OK")
        return
    source = pathlib.Path(__file__).read_bytes()
    text = source.decode("ascii")
    if b"\r" in source or not source.endswith(b"\n") or max(map(len, text.splitlines())) > 115:
        raise ValueError("source format")
    if any(isinstance(x, (ast.Div, ast.Assert)) or
           (isinstance(x, ast.Constant) and isinstance(x.value, float)) for x in ast.walk(ast.parse(text))):
        raise ValueError("inexact source")
    previous = None
    for n in range(1, 9):
        rows, qs = table(n, n <= 5)
        if previous:
            # beta kills exactly cut masks with bit zero set, otherwise shifts down one place.
            for i, row in enumerate(rows):
                for j, value in enumerate(row):
                    image = sum(1 << (v >> 1) for v in coords(value) if not v & 1)
                    expected = 0 if (i | j) & 1 else previous[i >> 1][j >> 1]
                    check(image == expected, "rank_quotient")
        previous = rows
        audited = matrix_audit(n, rows, qs)
        layers = powers(n, rows, qs)
        print("signed_matrix_pairs=%d" % audited)
        print("B%d products=%d layers=%s table_sha256=%s" % (n, len(qs) ** 2, layers, signature(n, rows)))
    print("Physical single-line mathematical mutants killed:", mutate(text))


if __name__ == "__main__":
    main()
