"""Independent certificate for the three glued circle manifolds. No external data or dependencies."""
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from hashlib import sha256

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Refuted(Exception):
    pass


def check(ok, explanation):
    if not ok:
        raise Refuted(explanation)


# Base characters, fiber twists, fiber tensor powers of the line, sign relative to complex orientation.
BUNDLES = {
    "A": ((0, 1), (0, 1, 4), (0, 1, 0), 1),
    "B": ((0, 4), (0, 1, 2), (0, -1, 1), 1),
    "C": ((0, 1), (0, 1, 2, 3), (0, 0, 0, 1), 1),
    "D": ((0, 1, 4), (0, 1, 3), (0, 0, 1), -1),
}

# Explicit real maps: row-block j copies complex plane abs(h)-1 with conjugation just when h<0.
SEAMS = [
    ("A10", "B00", (3, -1, 2)),
    ("A12", "B02", (-2, 3, 1)),
    ("A00", "B01", (3, -1, 2)),
    ("C10", "D01", (-1, 4, -2, 3)),
    ("C00", "C03", (1, -4, -3, -2)),
    ("C01", "C02", (1, -4, 2, 3)),
    ("C13", "D02", (-1, -2, 3, 4)),
]

# Independent coordinate-chart table. Used to check construction, never to supply missing point data.
CHARTS = {
    "A": [(1, 1, 4), (1, -1, 3), (1, -4, -3), (-1, 2, 4), (-1, -2, 2), (-1, -4, -2)],
    "B": [(4, 1, 2), (4, -1, 1), (4, -2, -1), (-4, -3, 6), (-4, 3, 9), (-4, -6, -9)],
    "C": [(1, 1, 2, 3), (1, -1, 1, 2), (1, -2, -1, 1), (1, -3, -2, -1),
          (-1, 1, 2, 4), (-1, -1, 1, 3), (-1, -2, -1, 2), (-1, -4, -3, -2)],
    "D": [(1, 4, 1, 3), (1, 4, -1, 2), (1, 4, -3, -2),
          (-1, 3, 1, 4), (-1, 3, -1, 3), (-1, 3, -4, -3),
          (-4, -3, 1, 7), (-4, -3, -1, 6), (-4, -3, -7, -6)],
}


def diffs(values, j):
    return tuple(value - values[j] for k, value in enumerate(values) if k != j)


def charts(name):
    b, a, d, o = BUNDLES[name]
    check(len(a) == len(d) and len(set(b)) == len(b), "base is not simple or ranks disagree")
    data = {}
    for i, beta in enumerate(b):
        f = [h + beta * v for h, v in zip(a, d)]
        check(len(set(f)) == len(f), "fiber is not simple at a coordinate point")
        for j in range(len(f)):
            weights = diffs(b, i) + diffs(f, j)
            check(all(weights), "trivial tangent summand")
            sign = o * (-1 if math.prod(weights) < 0 else 1)
            data[name + str(i) + str(j)] = (weights, sign)
    check([pair[0] for pair in data.values()] == CHARTS[name], "coordinate-character table mismatch")
    check(any(1 in map(abs, w) for w, s in data.values()), "missing primitive character")
    return data


def zero(n):
    return [[0] * n for unused in range(n)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def mul(a, b):
    return [[sum(x * y for x, y in zip(row, col)) for col in zip(*b)] for row in a]


def rot(w):
    a = zero(2 * len(w))
    for j, k in enumerate(w):
        a[2*j][2*j+1] = -k
        a[2*j+1][2*j] = k
    return a


def det(a):
    if not a:
        return 1
    return sum((-1)**i * v * det([r[:i] + r[i+1:] for r in a[1:]]) for i, v in enumerate(a[0]) if v)


def realmap(h):
    m = zero(2 * len(h))
    check(sorted(map(abs, h)) == list(range(1, len(h) + 1)), "plane map is not a permutation")
    for j, entry in enumerate(h):
        k = abs(entry) - 1
        m[2*j][2*k] = 1
        m[2*j+1][2*k+1] = 1 if entry > 0 else -1
    return m


def orient(name, n):
    # matrix taking a manifold-positive orthonormal frame into ordinary complex coordinates
    a = eye(n)
    a[0][0] = BUNDLES[name[0]][3]
    return a


def even_axes(w):
    return [i for i in range(2 * len(w)) if w[i//2] % 2 == 0]


def seam_check(data, seam):
    p, q, h = seam
    w, s = data[p]
    v, r = data[q]
    check(s == -r and sorted(map(abs, w)) == sorted(map(abs, v)), "incompatible signed fixed point data")
    check(len(h) == len(w) == len(v), "seam dimension")
    m = realmap(h)
    i = eye(len(m))
    check(mul(m, list(zip(*m))) == i, "nonisometric boundary map")
    check(mul(m, rot(w)) == mul(rot(v), m), "circle infinitesimal equivariance fails")
    # The Lie algebra equality exponentiates for every circle angle, not just a finite sample.
    lframe, rframe = orient(p, len(m)), orient(q, len(m))
    oriented = mul(rframe, mul(m, lframe))
    check(det(oriented) == -1, "seam does not reverse the given manifold orientations")
    check(det(rot(w)) != 0 and det(rot(v)) != 0, "neck sphere has circle fixed points")
    even = [[m[j][k] for k in even_axes(w)] for j in even_axes(v)]
    return det(m), det(oriented), det(even)


def pmul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] += x * y
    return c


def factor(k, a):
    return [1] + [0] * (k - 1) + [a]


def radix(counts, sign):
    p = [1]
    for k, number in sorted(counts.items()):
        for unused in range(number):
            p = pmul(p, factor(k, sign))
    return p


def index(data, signature, characteristic=None):
    rows = [(tuple(map(abs, w)), s) for w, s in data.values()]
    check(all(s in (-1, 1) for w, s in rows), "point sign outside allowed set")
    n = len(rows[0][0])
    envelope = Counter()
    for w, s in rows:
        envelope |= Counter(w)
    den = radix(envelope, -1)
    lhs = [0] * len(den)
    for w, s in rows:
        ww = Counter(w)
        term = pmul(radix(ww, 1), radix(envelope - ww, -1))
        # Local certificate in addition to the complete symbolic global coefficient comparison.
        at_two = sum(c * (2**j) for j, c in enumerate(term))
        local_den = math.prod(1 - 2**k for k in w)
        local_num = math.prod(1 + 2**k for k in w)
        dc = math.prod((1 - 2**k)**r for k, r in envelope.items())
        check(at_two * local_den == local_num * dc, "local signature numerator or denominator incorrect")
        for i, y in enumerate(term):
            lhs[i] += s * y
    check(lhs == [signature * v for v in den], "G-signature polynomial coefficient mismatch")
    # ABBV: with parameter u in degree 2, multiply both sides by K*u^n in Z[u].
    # All contributions for a given homogeneous class have the indicated single power.
    scale = math.lcm(*(math.prod(w) for w, s in rows))
    degrees = [0, 2, n] if n == 3 else [0, 2, n, 4, 4]
    expected = [0, 0, len(rows)]
    if n == 4:
        expected += list(characteristic)
    lhs = [[0] * (n + 1) for d in degrees]
    for w, s in rows:
        e = math.prod(w)
        sq = [k * k for k in w]
        first = sum(sq)
        vals = [1, first, s * e]
        if n == 4:
            second = sum(x * y for x, y in itertools.combinations(sq, 2))
            vals += [first**2, second]
        for i, (v, power) in enumerate(zip(vals, degrees)):
            lhs[i][power] += s * (scale // e) * v
    for row, target in zip(lhs, expected):
        check(row == [0] * n + [target * scale], "ABBV polynomial coefficient mismatch")
    if n == 4:
        a, b = characteristic
        check(7 * b - a == 45 * signature, "degree-eight L-genus mismatch")
    return len(den) - 1, scale


def surgery(data, pieces, seams):
    current = data.copy()
    comps = [{name} for name in pieces]
    for p, q, h in seams:
        check(p != q and p in current and q in current, "removed point missing or reused")
        lp = next(c for c in comps if p[0] in c)
        rq = next(c for c in comps if q[0] in c)
        if lp != rq:
            lp.update(rq)
            comps.remove(rq)
        del current[p]
        del current[q]
    check(len(comps) == 1, "result of sewing is disconnected")
    return current


def inventory(data):
    return Counter(k for w, s in data.values() for k in map(abs, w))


def twice(data, point, count):
    check(len(data) == count, "wrong fixed-set cardinality")
    v = {p: tuple(map(abs, w)).count(2) for p, (w, s) in data.items()}
    check({p: m for p, m in v.items() if m} == {point: 2}, "weight two not confined to one point")
    check(1 in map(abs, data[point][0]), "effectiveness witness missing")
    allw = inventory(data)
    check(all(n % 2 == 0 for n in allw.values()), "total weight parity")
    for p, (w, s) in data.items():
        for k, val in Counter(map(abs, w)).items():
            check(not (k % 2 and 2 * val > allw[k]), "odd-weight distinct pairing obstruction")
    return dict(sorted(allw.items()))


def run():
    tables = {k: charts(k) for k in BUNDLES}
    ab = dict(tables["A"], **tables["B"])
    cd = dict(tables["C"], **tables["D"])
    results = []
    residues = []
    for j, e in enumerate(SEAMS):
        results.append(seam_check(ab if j < 3 else cd, e))
    check([r[0] for r in results] == [-1, -1, -1, 1, -1, -1, 1], "complex-frame determinant")
    check([r[2] for r in results[:2]] == [1, -1], "incompatible involution-stratum seam audit")
    single = surgery(ab, "AB", SEAMS[:1])
    twos = {p: tuple(map(abs, w)).count(2) for p, (w, s) in single.items() if 2 in map(abs, w)}
    check(twos == {"A11": 2, "A12": 1, "B02": 1}, "first seam common-neighbor obstruction")
    # On the first glued orientable four-stratum, use the complex orientation on A, its opposite on B.
    fs = {}
    for p in twos:
        ws = single[p][0]
        sign = (-1)**sum(k < 0 for k in ws if k % 2 == 0)
        fs[p] = sign if p[0] == "A" else -sign
    check(fs == {"A11": -1, "A12": 1, "B02": 1}, "first-seam restricted point signs")
    m8p = surgery(ab, "AB", SEAMS[:2])
    m6p = surgery(ab, "AB", SEAMS[:3])
    m9p = surgery(cd, "CD", SEAMS[3:])
    plans = [
        ("A", tables["A"], 0, None), ("B", tables["B"], 0, None),
        ("C", tables["C"], 0, (0, 0)), ("-D", tables["D"], -1, (-25, -10)),
        ("6d-10", single, 0, None), ("6d-8", m8p, 0, None),
        ("6d-6", m6p, 0, None), ("8d-9", m9p, -1, (-25, -10)),
    ]
    for label, ps, sig, ch in plans:
        deg, scale = index(ps, sig, ch)
        residues.append("%s:%s/%s" % (label, deg, scale))
    counts = [twice(m8p, "A11", 8), twice(m6p, "A11", 6), twice(m9p, "C12", 9)]
    strata = {}
    for p, (w, s) in m8p.items():
        ev = tuple(sorted(abs(k) // 2 for k in w if k % 2 == 0))
        if len(ev) == 2:
            strata[p] = ev
    check(strata == {"A11": (1, 1), "B10": (2, 3), "B12": (2, 3)}, "residual involution component")
    return ("29 coordinate tangent charts; seven seams in manifold frames det=-1; restricted signs +,-\n"
            + "signature-denominator degrees / ABBV integer scales: " + ", ".join(residues) + "\n"
            + "positive weight inventories: " + str(counts) + "\n"
            + "fixed sets 8,6,9; locations A11,A11,C12; multiplicities 2,2,2; all exact checks pass")


# Physical faults change one mathematical input or operation in the executable prefix, not a test bypass.
def mutations():
    cases = [
        ('"A": ((0, 1)', '"A": ((0, 0)', 'base'),
        ('(0, 1, 4), (0, 1, 0), 1)', '(0, 1, 3), (0, 1, 0), 1)', 'coordinate'),
        ('(0, 1, 4), (0, 1, 0), 1)', '(0, 1, 4), (0, -1, 0), 1)', 'fiber'),
        ('"B": ((0, 4)', '"B": ((0, 5)', 'coordinate'),
        ('(0, 1, 2), (0, -1, 1)', '(0, 2, 2), (0, -1, 1)', 'fiber'),
        ('(0, 1, 2), (0, -1, 1)', '(0, 1, 2), (0, 1, 1)', 'coordinate'),
        ('"C": ((0, 1)', '"C": ((0, 2)', 'coordinate'),
        ('(0, 1, 2, 3), (0, 0, 0, 1)', '(0, 1, 2, 4), (0, 0, 0, 1)', 'coordinate'),
        ('(0, 1, 2, 3), (0, 0, 0, 1)', '(0, 1, 2, 3), (0, 0, 0, -1)', 'fiber'),
        ('"D": ((0, 1, 4)', '"D": ((0, 3, 4)', 'coordinate'),
        ('(0, 1, 3), (0, 0, 1), -1)', '(0, 1, 3), (0, 0, 2), -1)', 'coordinate'),
        ('(0, 1, 3), (0, 0, 1), -1)', '(0, 1, 3), (0, 0, 1), 1)', 'incompatible'),
        ('value - values[j]', 'values[j] - value', 'coordinate'),
        ('h + beta * v', 'h - beta * v', 'fiber'),
        ('diffs(b, i) + diffs(f, j)', 'diffs(f, j) + diffs(b, i)', 'coordinate'),
        ('if math.prod(weights) < 0', 'if math.prod(weights) > 0', 'G-signature'),
        ('"A10", "B00", (3, -1, 2)', '"A10", "B00", (3, 1, 2)', 'circle'),
        ('"A12", "B02", (-2, 3, 1)', '"A12", "B02", (-3, 2, 1)', 'circle'),
        ('"A00", "B01", (3, -1, 2)', '"A00", "B01", (3, -1, 1)', 'plane map'),
        ('"C10", "D01", (-1, 4, -2, 3)', '"C10", "D01", (1, 4, -2, 3)', 'circle'),
        ('"C00", "C03", (1, -4, -3, -2)', '"C00", "C03", (1, -3, -4, -2)', 'circle'),
        ('"C01", "C02", (1, -4, 2, 3)', '"C01", "C02", (1, -4, -2, 3)', 'circle'),
        ('"C13", "D02", (-1, -2, 3, 4)', '"C13", "D02", (-1, -2, 4, 3)', 'circle'),
        ('"A12", "B02", (-2, 3, 1)', '"A11", "B02", (-2, 3, 1)', 'incompatible'),
        ('"C13", "D02", (-1, -2, 3, 4)', '"C12", "D02", (-1, -2, 3, 4)', 'incompatible'),
        ('m[2*j][2*k] = 1', 'm[2*j][2*k] = 2', 'nonisometric'),
        ('1 if entry > 0 else -1', '-1 if entry > 0 else 1', 'circle'),
        ('a[0][0] = BUNDLES[name[0]][3]', 'a[0][0] = 1', 'seam does not reverse'),
        ('w[i//2] % 2 == 0', 'w[i//2] % 2 == 1', 'incompatible involution'),
        ('radix(ww, 1)', 'radix(ww, -1)', 'local signature'),
        ('lhs[i] += s * y', 'lhs[i] += y', 'G-signature'),
        ('[1] + [0] * (k - 1) + [a]', '[1] + [0] * k + [a]', 'local signature'),
        ('s * (scale // e) * v', '(scale // e) * v', 'ABBV'),
        ('[1, first, s * e]', '[1, first, e]', 'ABBV'),
        ('[first**2, second]', '[first, second]', 'ABBV'),
        ('[first**2, second]', '[first**2, 2 * second]', 'ABBV'),
        ('7 * b - a == 45', '7 * b + a == 45', 'degree-eight'),
        ('del current[q]', 'current.get(q)', 'first seam'),
        ('SEAMS[:3])', 'SEAMS[:2])', 'fixed-set'),
        ('-sign\n    check(fs', 'sign\n    check(fs', 'first-seam'),
        ('abs(k) // 2 for k', 'abs(k) for k', 'residual'),

        ('c[i+j] += x * y', 'c[i+j] += x * (y if j == 0 else -y)', 'local signature'),
        ('sq = [k * k for k in w]', 'sq = [k for k in w]', 'ABBV'),
        ('rot(v), m)', 'rot(tuple(-k for k in v)), m)', 'circle'),
        ('second = sum(x * y', 'second = sum(x + y', 'ABBV'),
        ('del current[p]', 'current.get(p)', 'first seam'),
    ]
    source = pathlib.Path(__file__).read_bytes()
    prefix, rest = source.split(b"# Physical faults", 1)
    seen = set()
    with tempfile.TemporaryDirectory() as td:
        path = pathlib.Path(td, "fault.py")
        for j, (before, after, reason) in enumerate(cases, 1):
            a, b = before.encode("ascii"), after.encode("ascii")
            check(prefix.count(a) == 1, "ambiguous mutation location %d" % j)
            body = prefix.replace(a, b, 1) + b"# Physical faults" + rest
            digest = sha256(body).digest()
            check(digest not in seen and body != source, "mutation not distinct")
            seen.add(digest)
            path.write_bytes(body)
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True)
            check(proc.returncode == 7 and not proc.stderr, "mutation not cleanly rejected %d" % j)
            check(proc.stdout.startswith(b"REJECT: ") and reason.encode() in proc.stdout,
                  "unexpected mathematical rejection %d: %s" % (j, proc.stdout))
    return ("%d distinct source mutations, fresh subprocesses, all mathematically rejected; stderr 0 bytes"
            % len(seen))


def main():
    if sys.argv[1:] == ["--mutations"]:
        run()
        print(mutations())
    elif not sys.argv[1:]:
        print(run())
    else:
        raise SystemExit("usage: python verify_r26_a1567_referee.py [--mutations]")


if __name__ == "__main__":
    try:
        main()
    except Refuted as exc:
        print("REJECT: " + str(exc))
        sys.exit(7)
