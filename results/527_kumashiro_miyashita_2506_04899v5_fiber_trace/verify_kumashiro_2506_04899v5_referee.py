"""Independent graded-slice audit. No author code. Run with --mutations for physical negative tests."""
from fractions import Fraction
from functools import lru_cache
from math import gcd
from pathlib import Path
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
ONE = (-1, 0, 0)
CAP = 7
P = 0


class BadMath(Exception):
    pass


def ck(ok, why):
    if not ok:
        raise BadMath(why)


def red(x):
    return x % P if P else x


def inv(x):
    return pow(int(x), -1, P) if P else Fraction(1, x)


def add(v, k, x):
    y = red(v.get(k, 0) + x)
    if y:
        v[k] = y
    else:
        v.pop(k, None)


def axpy(v, a, u):
    for k, x in u.items():
        add(v, k, a * x)


def rref(rows):
    piv = {}
    for raw in rows:
        v = dict(raw)
        for k in sorted(piv):
            if k in v:
                axpy(v, -v[k], piv[k])
        if not v:
            continue
        k = min(v)
        a = inv(v[k])
        v = {i: red(x * a) for i, x in v.items()}
        for u in piv.values():
            if k in u:
                axpy(u, -u[k], v)
        piv[k] = v
    return piv


def ker(rows, cols):
    p = rref(rows)
    out = []
    for j in cols:
        if j not in p:
            v = {j: 1}
            for k, u in p.items():
                if j in u:
                    v[k] = red(-u[j])
            out.append(v)
    return out


# Monomials (i,b,a) = z_i^a e_b with b=0 for the unit family.
# A: obstructed double line; D: double; R: regular; E: embedded point on R.
# V: radical square zero with two free radical basis vectors; K: cusp.
# F,G,H: finite length two, radical square zero of rank two, length three.
ART = "FGH"
FREE = dict(R=(0,), E=(0,), A=(0, 1), D=(0, 1), V=(0, 1, 2), K=(0, 1))
EXTRA = dict(A=(2,), E=(1,), F=(1,), G=(1, 2), H=(1, 2))


class Ring:
    def __init__(self, spec):
        self.sp = tuple(spec)
        self.live = [i for i, (b, _) in enumerate(spec) if b not in ART]
        h = 1
        for i in self.live:
            w = self.sp[i][1]
            h = h * w // gcd(h, w)
        self.h = h
        self.step = {i: h // self.sp[i][1] for i in self.live}
        self.zs = [(i, 0, self.step[i]) for i in self.live]
        self.gs = []
        for i, (b, _) in enumerate(spec):
            if i in self.live:
                self.gs.append((i, 0, 1))
            if b != "R":
                self.gs.append((i, 1, 0))
            if b in "VG":
                self.gs.append((i, 2, 0))

    def deg(self, m):
        if m == ONE:
            return 0
        i, b, a = m
        typ, w = self.sp[i]
        wt = 3 if typ == "K" and b else 1 if b else 0
        if b == 2 and typ in "AH":
            wt = 2
        return a * w + wt

    @lru_cache(None)
    def basis(self, d):
        if d <= 0:
            return (ONE,) if d == 0 else ()
        out = []
        for i, (b, w) in enumerate(self.sp):
            for e in FREE.get(b, ()):
                left = d - self.deg((i, e, 0))
                if left >= 0 and left % w == 0:
                    out.append((i, e, left // w))
            for e in EXTRA.get(b, ()):
                if self.deg((i, e, 0)) == d:
                    out.append((i, e, 0))
        return tuple(out)

    @lru_cache(None)
    def mul(self, m, n):
        if m == ONE:
            return n
        if n == ONE:
            return m
        i, b, a = m
        j, c, f = n
        if i != j:
            return None
        k = a + f
        typ = self.sp[i][0]
        if b and c:
            if typ == "K":
                return (i, 0, k + 3)
            if typ in "AH" and b == c == 1 and k == 0:
                return (i, 2, 0)
            return None
        e = b + c
        if k and e in EXTRA.get(typ, ()):
            return None
        return (i, e, k)

    def mult(self, g, v):
        u = {}
        for m, x in v.items():
            n = self.mul(g, m)
            if n is not None:
                add(u, n, x)
        return u

    def param(self, v, k):
        if k == 0:
            return v
        u = {}
        for i, _, a in self.zs:
            axpy(u, 1, self.mult((i, 0, a * k), v))
        return u

    def sat(self, m):
        if m is None or m == ONE:
            return m
        i, b, _ = m
        if b not in FREE.get(self.sp[i][0], ()):
            return None
        return m


class Dual:
    # P-dual of the saturation (W,C), or P-dual of its branch maximal ideal (U).
    def __init__(self, ring, ideal=False):
        self.r = r = ring
        self.ideal = ideal
        self.cols = [] if ideal else [ONE]
        if len(r.live) == 2 or ideal:
            self.cols.append(r.zs[0])
        for i in r.live:
            for b in FREE[r.sp[i][0]]:
                for a in range(r.step[i]):
                    if b or a:
                        self.cols.append((i, b, a))
        self.ds = [r.h - r.deg(x) for x in self.cols]
        self.act = {}
        for g in r.gs:
            for j, m in enumerate(self.cols):
                n = r.sat(r.mul(g, m))
                for v, t, coef in self.coords(n):
                    self.act.setdefault((g, v), []).append((j, t, coef))

    def coords(self, m):
        r = self.r
        if m is None:
            return []
        if m == ONE:
            return [(0, 0, 1)]
        i, b, a = m
        t, rem = divmod(a, r.step[i])
        if b or rem:
            return [(self.cols.index((i, b, rem)), t, 1)]
        if self.ideal:
            return [(0, t - 1, 1)]
        if len(r.live) == 1:
            return [(0, t, 1)]
        if i == r.live[0]:
            return [(1, t - 1, 1)]
        return [(0, t, 1), (1, t - 1, -1)]


def hom(src, shift, positive=False):
    # Column unknowns are f(dual generator)_m in the true target degree.
    # Generator intertwiners in TRUE next slices; no clipping of equations.
    r = src.r
    cols = [(j, m) for j, d in enumerate(src.ds) for m in r.basis(d + shift) if not positive or m != ONE]
    rows = {}
    for j, m in cols:
        for g in r.gs:
            n = r.mul(g, m)
            if n is not None:
                add(rows.setdefault((j, g, n), {}), (j, m), 1)
            for v in range(len(src.ds)):
                for l, t, c in src.act.get((g, v), []):
                    if l == j:
                        for n, a in r.param({m: 1}, t).items():
                            add(rows.setdefault((v, g, n), {}), (j, m), -c * a)
    return ker(rows.values(), cols)


def piece(f, j):
    return {n: a for (i, n), a in f.items() if i == j}


def collect(src, positive=False):
    hits = {d: [] for d in range(CAP + 1)}
    spaces = {}
    for s in range(-max(src.ds), CAP - min(src.ds) + 1):
        fs = hom(src, s, positive)
        spaces[s] = fs
        for f in fs:
            for j, d in enumerate(src.ds):
                v = piece(f, j)
                if v and 0 <= d + s <= CAP:
                    hits[d + s].append(v)
    for d in range(CAP + 1):
        for g in src.r.gs:
            j = d - src.r.deg(g)
            if j >= 0:
                hits[d].extend(src.r.mult(g, v) for v in hits[j])
        hits[d] = list(rref(hits[d]).values())
    return spaces, hits


def span_eq(a, b, msg):
    ck(rref(a) == rref(b), msg)


def expected(r, m, mode):
    if mode == "unit":
        return True
    if m == ONE:
        return False
    i, b, a = m
    typ = r.sp[i][0]
    if typ == "A" and mode == "product":
        return a + b >= 2
    if typ == "V":
        return b != 0
    if typ == "H":
        return b == 2
    return True


def tracecheck(r, hits, mode):
    for d, vs in hits.items():
        want = [{m: 1} for m in r.basis(d) if expected(r, m, mode)]
        span_eq(vs, want, ("trace", r.sp, mode, d))


def triples(r, shift):
    # Choose p=dual(x), q=-dual(y), e=dual(z_A); order p,q,e.
    Z = lambda a: (0, 0, a)
    X = lambda a: (0, 1, a)
    W = lambda a: (1, 0, a)
    Y = lambda a: (1, 1, a)
    out = []
    if shift >= 2:
        out.append({(0, Z(shift)): 1, (2, X(shift - 1)): 1})
        out.append({(0, X(shift - 1)): 1})
    if shift >= 1:
        out.append({(1, W(shift)): 1, (2, Y(shift - 1)): 1})
        out.append({(1, Y(shift - 1)): 1})
    if shift == 2:
        for j in range(3):
            out.append({(j, (0, 2, 0)): 1})
    return out


def minimal(src, spaces):
    for shift, fs in spaces.items():
        vv = []
        for f in fs:
            v = {}
            for j, m in enumerate(((0, 1, 0), (1, 1, 0), (0, 0, 1))):
                for n, a in piece(f, src.cols.index(m)).items():
                    add(v, (j, n), -a if j == 1 else a)
            vv.append(v)
        span_eq(vv, triples(src.r, shift), ("entire Hom slice", shift))
        ck(len(rref(vv)) == len(fs), ("faithful triple", shift))


def twoline(r, C, U, ih, jh):
    # Independent eq.(2) calculation: p=f(1), v=f(x/z), use z v = x p, x v=0.
    # Derive C = S(0), represent N as positive monomials in the unsaturated branch.
    x, z = (0, 1, 0), (0, 0, 1)
    qlost = 0
    for d in range(CAP + 1):
        bas = [m for m in r.basis(d) if m != ONE]
        cols = [(i, m) for i in range(2) for m in bas]
        rows = {}
        for m in bas:
            for i, h, b, c in ((0, x, 0, 1), (1, z, 0, -1), (1, x, 1, 1)):
                n = r.mul(h, m)
                if n is not None:
                    add(rows.setdefault((b, n), {}), (i, m), c)
        sol = ker(rows.values(), cols)
        span_eq([piece(f, 0) for f in sol], jh[d], ("eq2 restrictions", d))
        span_eq(jh[d], [piece(f, i) for f in sol for i in (0, 1)], ("full vs restricted", d))
        xx = [r.mult(x, {m: 1}) for m in bas]
        zz = [r.mult(z, {m: 1}) for m in bas if r.mul(x, m) is None]
        cor = len(rref(xx + zz)) - len(rref(zz))
        ck(len(ih[d]) - len(jh[d]) == cor, ("cor3", d))
        qlost += cor
    ck(qlost == (2 if r.sp[0][0] == "A" else 0), "rank defect")


def extensions(C, U, hspaces, uspaces, ih, jh):
    r = C.r
    j0 = 0
    active = {d: [] for d in ih}
    for s, hs in hspaces.items():
        us = uspaces.get(s, [])
        restrict = []
        for f in us:
            v = {}
            for j in range(len(U.cols)):
                part = piece(f, j)
                if j == j0:
                    part = r.param(part, 1)
                for n, a in part.items():
                    add(v, (j, n), a)
            restrict.append(v)
        # Unknowns: coordinates of f in a kernel basis of Hom(C,N), plus lift value in degree s.
        vs = [m for m in r.basis(s) if m != ONE]
        cols = list(range(len(hs) + len(vs)))
        rows = {}
        for g in r.gs:
            for i, f in enumerate(hs):
                val = {}
                for j, t, a in U.act.get((g, j0), []):
                    power = t - int(j == j0)
                    ck(power >= 0, "positive generator lands in C")
                    axpy(val, a, r.param(piece(f, j), power))
                for m, b in val.items():
                    add(rows.setdefault((g, m), {}), i, b)
            for j, n in enumerate(vs):
                m = r.mul(g, n)
                if m is not None:
                    add(rows.setdefault((g, m), {}), len(hs) + j, -1)
        lifted = []
        for u in ker(rows.values(), cols):
            v = {}
            for j, f in enumerate(hs):
                axpy(v, u.get(j, 0), f)
            lifted.append(v)
        span_eq(restrict, lifted, ("general eq2", r.sp, s))
        for f in lifted:
            for j, d in enumerate(C.ds):
                if d + s in active:
                    active[d + s].append(piece(f, j))
    if r.sp[0][0] in "RE":
        return
    for d in sorted(ih):
        mi = []
        for g in r.gs:
            s = d - r.deg(g)
            if s >= 0:
                mi.extend(r.mult(g, v) for v in ih[s])
        # Products by positive ring elements vanish in I/mI, so generator evaluations suffice here.
        eps = len(rref(mi + active[d])) - len(rref(mi))
        defect = len(ih[d]) - len(rref(mi)) - eps
        ck(defect == len(ih[d]) - len(jh[d]), ("epsilon rank", r.sp, d))
        span_eq(mi + active[d], jh[d], ("extended evaluations", r.sp, d))


def branch(typ, w):
    r = Ring([(typ, w)])
    C, U = Dual(r), Dual(r, True)
    hspaces, ih = collect(C, True)
    uspaces, jh = collect(U, True)
    extensions(C, U, hspaces, uspaces, ih, jh)
    tracecheck(r, ih, "branch")
    tracecheck(r, jh, "product")
    for d in range(CAP + 1):
        mi = []
        for g in r.gs:
            s = d - r.deg(g)
            if s >= 0:
                mi.extend(r.mult(g, v) for v in ih[s])
        ck(len(rref(mi + jh[d])) == len(jh[d]), "mI subset J")
        ck(len(rref(ih[d] + jh[d])) == len(ih[d]), "J subset I")
    if typ in "AD" and w == 1:
        twoline(r, C, U, ih, jh)
    return sum(len(ih[d]) - len(jh[d]) for d in ih)


def go(p):
    global P
    P = p
    cases = [
        ("A", 1, "D", 1), ("D", 1, "D", 1), ("A", 1, "A", 1),
        ("E", 1, "E", 1), ("R", 2, "R", 3), ("D", 1, "K", 2),
        ("V", 1, "D", 1), ("R", 2, "D", 1), ("D", 2, "V", 3),
        ("A", 1, "F", 1), ("A", 1, "G", 1), ("A", 1, "H", 1),
        ("V", 1, "G", 1), ("F", 1, "D", 1), ("R", 2, "H", 1),
    ]
    for a, w, b, v in cases:
        r = Ring([(a, w), (b, v)])
        src = Dual(r)
        spaces, h = collect(src)
        mode = "unit" if a == b == "R" else "branch" if a in ART or b in ART else "product"
        tracecheck(r, h, mode)
        if a == "A" and b == "D":
            minimal(src, spaces)
    for a, w in (("A", 1), ("D", 1), ("V", 1), ("E", 1), ("R", 3), ("K", 2), ("D", 2)):
        ck(branch(a, w) == (2 if a == "A" else 0), "single-branch defect")
    print("field=%s products=15 branches=7 graded_trace=0..%d OK" % (p or "Q", CAP))

# Physical substitutions: one mathematical line per file copy.
MUTATIONS = [
    ("if i != j:",
     "if i == j:"),
    ("if typ == \"K\":",
     "if typ == \"K\" and k > 0:"),
    ("return (i, 0, k + 3)",
     "return (i, 0, k + 2)"),
    ("if typ in \"AH\" and b == c == 1 and k == 0:",
     "if typ == \"H\" and b == c == 1 and k == 0:"),
    ("if typ in \"AH\" and b == c == 1 and k == 0:",
     "if typ == \"A\" and b == c == 1 and k == 0:"),
    ("return (i, 2, 0)",
     "return None"),
    ("if k and e in EXTRA.get(typ, ()):",
     "if k > 1 and e in EXTRA.get(typ, ()):"),
    ("if b == 2 and typ in \"AH\":",
     "if b == 2 and typ == \"H\":"),
    ("return a * w + wt",
     "return a + wt"),
    ("return [(0, t, 1), (1, t - 1, -1)]",
     "return [(0, t, 1)]"),
    ("return [(0, t, 1), (1, t - 1, -1)]",
     "return [(1, t - 1, -1)]"),
    ("return [(0, t, 1), (1, t - 1, -1)]",
     "return [(0, t, 1), (1, t - 1, 1)]"),
    ("return [(1, t - 1, 1)]",
     "return [(1, t, 1)]"),
    ("return [(0, t - 1, 1)]",
     "return [(0, t, 1)]"),
    ("if k == 0:",
     "if k <= 1:"),
    ("axpy(u, 1, self.mult((i, 0, a * k), v))",
     "axpy(u, 1, self.mult((i, 0, a), v))"),
    ("v[k] = red(-u[j])",
     "v[k] = red(u[j])"),
    ("axpy(v, -v[k], piv[k])",
     "axpy(v, v[k], piv[k])"),
    ("add(rows.setdefault((j, g, n), {}), (j, m), 1)",
     "add(rows.setdefault((j, g, n), {}), (j, m), -1)"),
    ("add(rows.setdefault((v, g, n), {}), (j, m), -c * a)",
     "add(rows.setdefault((v, g, n), {}), (j, m), 0)"),
    ("if l == j:",
     "if l == j and t == 0:"),
    ("if d <= 0:",
     "if d < 0:"),
    ("if typ == \"A\" and mode == \"product\":",
     "if typ == \"A\" and mode != \"unit\":"),
    ("return a + b >= 2",
     "return a + b >= 1"),
    ("return a + b >= 2",
     "return a + b >= 3"),
    ("return b != 0",
     "return True"),
    ("return b == 2",
     "return b == 1"),
    ("out.append({(0, Z(shift)): 1, (2, X(shift - 1)): 1})",
     "out.append({(0, Z(shift)): 1})"),
    ("out.append({(0, X(shift - 1)): 1})",
     "out.append({(2, X(shift - 1)): 1})"),
    ("out.append({(1, W(shift)): 1, (2, Y(shift - 1)): 1})",
     "out.append({(1, W(shift)): 1})"),
    ("out.append({(1, Y(shift - 1)): 1})",
     "out.append({(2, Y(shift - 1)): 1})"),
    ("if shift == 2:",
     "if shift == 1:"),
    ("for j in range(3):",
     "for j in (0, 2):"),
    ("add(v, (j, n), -a if j == 1 else a)",
     "add(v, (j, n), a)"),
    ("for i, h, b, c in ((0, x, 0, 1), (1, z, 0, -1), (1, x, 1, 1)):",
     "for i, h, b, c in ((0, x, 0, 1), (1, z, 0, -1)):"),
    ("for i, h, b, c in ((0, x, 0, 1), (1, z, 0, -1), (1, x, 1, 1)):",
     "for i, h, b, c in ((0, x, 0, 1), (1, x, 1, 1)):"),
    ("xx = [r.mult(x, {m: 1}) for m in bas]",
     "xx = [r.mult(z, {m: 1}) for m in bas]"),
    ("zz = [r.mult(z, {m: 1}) for m in bas if r.mul(x, m) is None]",
     "zz = [r.mult(z, {m: 1}) for m in bas]"),
    ("cor = len(rref(xx + zz)) - len(rref(zz))",
     "cor = len(rref(xx))"),
    ("part = r.param(part, 1)",
     "part = r.param(part, 0)"),
    ("power = t - int(j == j0)",
     "power = t"),
    ("add(rows.setdefault((g, m), {}), len(hs) + j, -1)",
     "add(rows.setdefault((g, m), {}), len(hs) + j, 0)"),
    ("eps = len(rref(mi + active[d])) - len(rref(mi))",
     "eps = len(rref(mi + active[d]))"),
    ("return b != 0",
     "return b == 1"),
    ("return a + b >= 2",
     "return a >= 2"),
    ("if mode == \"unit\":",
     "if mode == \"unit\" and m != ONE:"),
]


def mutate():
    exe = sys.executable
    src = Path(__file__).read_text(encoding="ascii")
    code = src.split("# Physical substitutions:", 1)[0]
    lines = code.splitlines()
    flags = (["-B", "-S"], ["-B", "-S", "-O"])
    def run(f, path):
        return subprocess.run([exe] + f + [str(path)], capture_output=True)
    with tempfile.TemporaryDirectory() as root:
        normal = [run(f, Path(__file__).resolve()) for f in flags]
        ck(all(z.returncode == 0 and not z.stderr for z in normal), "clean baseline")
        ck(normal[0].stdout == normal[1].stdout, "baseline mode mismatch")
        good = []
        for idx, (before, after) in enumerate(MUTATIONS, 1):
            matches = [i for i, l in enumerate(lines) if l.strip() == before]
            ck(len(matches) == 1, ("not a single line", idx))
            i = matches[0]
            variant = lines[:]
            variant[i] = lines[i].replace(before, after)
            ck(sum(a != b for a, b in zip(variant, lines)) == 1, "physical difference")
            path = Path(root, "mut%02d.py" % idx)
            with open(path, "wb") as _wf:
                _wf.write(("\n".join(variant) + "\n" + src[len(code):]).encode("ascii"))
            rr = [run(f, path) for f in flags]
            valid = all(z.returncode == 7 and z.stdout.splitlines()[-1].startswith(b"MATH_REJECT ")
                        and not z.stderr for z in rr) and rr[0].stdout == rr[1].stdout
            if valid:
                good.append(idx)
            else:
                print("survived/error", idx, [(z.returncode, z.stderr[-160:]) for z in rr], flush=True)
        print("physical kills:", good)
        ck(len(good) == len(MUTATIONS) and len(good) >= 25, "mutation score")


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutations"]:
            mutate()
        else:
            ck(not sys.argv[1:], "unexpected arguments")
            for characteristic in (2, 3, 5, 0):
                go(characteristic)
    except BadMath as err:
        print("MATH_REJECT", err)
        sys.exit(7)

