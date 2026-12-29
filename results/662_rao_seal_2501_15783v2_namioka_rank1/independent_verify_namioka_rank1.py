"""Exact finite certificates for the referee report; not a decision procedure for Banach spaces."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(ok, msg):
    if not ok:
        raise Failure(msg)


def z(a=0, b=0):
    return (Q(a), Q(b))


def plus(a, b):
    return (a[0] + b[0], a[1] + b[1])


def times(a, b):
    return (a[0]*b[0] - a[1]*b[1], a[0]*b[1] + a[1]*b[0])  # M01


def conjugate(a):
    return (a[0], -a[1])  # M02


def by(t, a):
    return (t*a[0], t*a[1])


def sq(a):
    return a[0]**2 + a[1]**2  # M03


def ip(a, b):
    return plus(times(a[0], conjugate(b[0])), times(a[1], conjugate(b[1])))


def norm2(a):
    return sq(a[0]) + sq(a[1])


def add(a, b):
    return (plus(a[0], b[0]), plus(a[1], b[1]))


def scale(t, a):
    return (by(t, a[0]), by(t, a[1]))


def sub(a, b):
    return add(a, scale(-1, b))


def apply(m, h):
    return tuple(plus(times(row[0], h[0]), times(row[1], h[1])) for row in m)


def avg(w, x):
    return sum(a*b for a, b in zip(w, x))


def frame():
    a = Q(-3, 5)  # M04
    b = Q(4, 5)  # M05
    k = ((z(1), z()), (z(a), z(b)), (z(a), z(-b)))
    w = (Q(6, 16), Q(5, 16), Q(5, 16))  # M06
    need(all(norm2(h) == 1 for h in k), "unit vectors")
    need(sum(w) == 1 and min(w) > 0, "barycentric weights")
    need(all(avg(w, [h[j][0] for h in k]) == 0 for j in (0, 1)), "barycenter")
    cov = [[avg(w, [h[j][0]*h[l][0] for h in k]) for j in (0, 1)] for l in (0, 1)]
    need(cov == [[Q(3, 5), 0], [0, Q(2, 5)]], "covariance")
    gram = [ip(x, y)[0] for x, y in itertools.combinations(k, 2)]
    need(gram == [Q(-3, 5), Q(-3, 5), Q(-7, 25)], "Gram")
    return k, w


def identities(k, w, m, v):
    cols = tuple(zip(*m))
    ak = [apply(m, h) for h in k]
    tested = [add(y, v) for y in ak]
    delta = [sub(y, h) for y, h in zip(ak, k)]
    errs = [norm2(sub(y, h)) for y, h in zip(tested, k)]
    ru = avg(w, [ip(y, h)[0] for y, h in zip(ak, k)])
    lhs = avg(w, errs)
    rhs = avg(w, [norm2(y) for y in tested]) + 1 - 2*ru  # M07
    need(lhs == rhs, "expansion against the predual")
    centered = avg(w, [norm2(h) for h in delta]) + norm2(v)  # M08
    need(lhs == centered, "centering")
    dcols = (sub(cols[0], (z(1), z())), sub(cols[1], (z(), z(1))))
    trace = Q(3, 5)*norm2(dcols[0]) + Q(2, 5)*norm2(dcols[1])  # M09
    need(centered == trace + norm2(v), "complex covariance trace")
    hs = sum(norm2(h) for h in dcols)
    need(trace >= Q(2, 5)*hs, "HS lower bound")
    if max(map(norm2, tested)) <= 1:
        need(lhs <= 2*(1 - ru), "sum of generator errors")
        need(max(errs) <= Q(32, 5)*(1 - ru), "generator slice bound")
    return 1 - ru, max(errs), tested


def sharp(k, w):
    p = (z(-1), z(2))
    def d(h):
        return scale(Q(-11, 40)*ip(h, p)[0], p)  # M10
    e = ((z(1), z()), (z(), z(1)))
    cols = [add(h, d(h)) for h in e]
    m = tuple(zip(*cols))
    v = scale(Q(-11, 40), p)  # M11
    # Real entries define a complex-linear matrix on C^2 as well.
    r = (z(2), z(1))
    need(ip(r, p) == z() and norm2(p) == norm2(r) == 5, "orthogonal splitting")
    need(apply(m, r) == r and apply(m, p) == scale(Q(-3, 8), p), "contraction")
    deficit, gerr, tested = identities(k, w, m, v)
    need(tested == [k[0], (z(Q(7, 25)), z(Q(-24, 25))), k[2]], "sharp reflection")
    need(all(norm2(h) == 1 for h in tested), "sharp generator contractions")
    slice_c = Q(32, 5)  # M12
    head = Q(11, 8)**2
    need(deficit == Q(121, 200) and max(head, gerr) == slice_c*deficit, "attained slice constant")


def disks(k):
    t = Q(19, 20)  # M13
    rad = Q(1, 40)  # M14
    coh = max(abs(ip(x, y)[0]) for x, y in itertools.combinations(k, 2))
    need(1-t*t == Q(39, 400) and (t-coh)**2 == Q(49, 400) and t > coh, "Riesz estimate")
    need(1-t*t < (t-coh)**2 and t + 2*rad == 1, "strict gap and reserve")
    phase = (z(1), z(-1), z(0, 1), z(Q(3, 5), Q(4, 5)))
    roots = [(z(), z()), (z(Q(1, 2)), z(0, Q(1, 2)))]
    for h, g in itertools.product(k, phase):
        roots.append(tuple(times(g, a) for a in h))
    roots += [(z(Q(24, 25)), z(0, Q(7, 25))), (z(t), z())]
    for h in roots:
        need(norm2(h) <= 1, "Riesz vector in ball")
        vals = [ip(a, h) for a in k]
        high = [a for a in vals if sq(a) > t*t]
        need(len(high) <= 1, "isolated large coefficient")
        center = by(-rad, high[0]) if high else z()  # M15
        need(max(sq(plus(a, center)) for a in vals) <= (1-rad)**2, "closed inscribed disk")
        ends = (plus(center, z(rad)), plus(center, z(-rad)))  # M16
        sep = plus(ends[0], by(-1, ends[1]))
        need(sq(sep) == (2*rad)**2, "endpoint separation")
        for ell in (z(), z(0, 3), center, plus(center, z(rad))):
            far = max(sq(plus(e, by(-1, ell))) for e in ends)
            need(far >= rad**2, "tail witness")
        for e in ends:
            need(max(sq(plus(a, e)) for a in vals) <= 1, "feasible constant tails")
    return len(roots)


def verify():
    k, w = frame()
    need(times(z(0, 1), z(0, 1)) == z(-1) and ip((z(0, 1), z()), (z(0, 1), z())) == z(1),
         "complex multiplication and conjugation")
    need(sq(z(3, 4)) == 25, "complex modulus")
    sharp(k, w)
    n = 0
    for i, j in itertools.product(range(-2, 3), repeat=2):
        a = z(Q(i, 4), Q(j, 5))
        b = z(Q(j, 4), Q(-i, 5))
        for v in ((z(), z()), (z(Q(1, 8)), z(0, Q(-1, 6)))):
            identities(k, w, ((a, b), (by(-1, conjugate(b)), conjugate(a))), v)
            n += 1
    nf = disks(k)
    # A geometric majorant for the l1-tail used by an illustrative test profile.
    for n0 in range(7):
        prefix = sum(Q(1, 2**j) for j in range(1, n0+1))
        tail = Q(1, 2**n0)  # M17
        need(prefix + tail == 1, "moving tail majorant")
    # Verify evaluation compatibility for one nonreal normalized range vector.
    v = (z(0, Q(3, 5)), z(Q(4, 5)))
    a = z(2, -3)
    image = tuple(times(a, q) for q in v)
    need(ip(image, v) == a and norm2(v) == 1, "rank-one left inverse")
    print("PASS: frame, sharp real/complex witness, %d energy cases, %d disks, moving tails, retraction" % (n, nf))


MUT = [
    ("01", " - a[1]*b[1]", " + a[1]*b[1]"),
    ("02", "-a[1]", "a[1]"),
    ("03", "+ a[1]**2", "- a[1]**2"),
    ("04", "-3, 5", "-2, 5"),
    ("05", "4, 5", "3, 5"),
    ("06", "6, 16", "7, 16"),
    ("07", "- 2*ru", "- ru"),
    ("08", "+ norm2(v)", "- norm2(v)"),
    ("09", "Q(2, 5)", "Q(3, 5)"),
    ("10", "-11, 40", "-9, 40"),
    ("11", "-11, 40", "11, 40"),
    ("12", "32, 5", "31, 5"),
    ("13", "19, 20", "18, 20"),
    ("14", "1, 40", "1, 38"),
    ("15", "by(-rad", "by(rad"),
    ("16", "z(-rad)", "z(rad)"),
    ("17", "2**n0", "3**n0"),
]


def flags():
    result = []
    if sys.dont_write_bytecode:
        result.append("-B")
    if sys.flags.no_site:
        result.append("-S")
    if sys.flags.optimize:
        result.append("-" + "O"*sys.flags.optimize)
    return result


def mutate():
    original = Path(__file__).read_bytes()
    src = original.decode("ascii")
    need(b"\r" not in original and original.endswith(b"\n"), "LF")
    lines = src.splitlines(keepends=True)
    need(max(map(len, src.splitlines())) <= 115, "line length")
    tree = ast.parse(src)
    need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "source discipline")
    with tempfile.TemporaryDirectory() as folder:
        for num, before, after in MUT:
            ix = [i for i, line in enumerate(lines) if line.rstrip().endswith("# M" + num)]
            need(len(ix) == 1 and lines[ix[0]].count(before) == 1, "unique mutation")
            alt = lines.copy()
            alt[ix[0]] = alt[ix[0]].replace(before, after)
            need(sum(a != b for a, b in zip(alt, lines)) == 1, "one changed line")
            p = Path(folder, "M" + num + ".py")
            p.write_bytes("".join(alt).encode("ascii"))
            child = subprocess.run([sys.executable] + flags() + [os.fspath(p)], capture_output=True, timeout=30)
            need(child.returncode == 27 and child.stdout.startswith(b"MATH FAILURE: ") and not child.stderr,
                 "surviving mutant or infrastructural error: " + num)
    print("MUTANTS: %d/%d rejected by mathematical checks in fresh processes" % (len(MUT), len(MUT)))


if __name__ == "__main__":
    try:
        if sys.argv[1:] not in ([], ["--mutate"]):
            raise SystemExit(2)
        verify()
        if sys.argv[1:]:
            mutate()
    except Failure as exc:
        print("MATH FAILURE: " + str(exc))
        raise SystemExit(27)
