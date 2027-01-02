"""Exact two-row test for the zero-low-block polynomial coefficient system."""
import hashlib
import json
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, name):
    if not ok:
        raise ValueError(name)


def p(r=0, s=0):
    return F(r), F(s)


Z = p()
INF = 10 ** 6


def plus(x, y):
    return x[0] + y[0], x[1] + y[1]


def scale(k, x):
    return k * x[0], k * x[1]


def prod(x, y):
    return x[0] * y[0] + 6 * x[1] * y[1], x[0] * y[1] + x[1] * y[0]


def divide(x, y):
    norm = y[0] ** 2 - 6 * y[1] ** 2
    return scale(F(norm.denominator, norm.numerator), prod(x, (y[0], -y[1])))


def ord2(n):
    return (n & -n).bit_length() - 1


def depth(x):
    return min([2 * (ord2(z.numerator) - ord2(z.denominator)) + i for i, z in enumerate(x) if z] + [INF])


def sval(f):
    return depth(p(f))


def row_digest(rows):
    payload = "".join("{},{}\n".format(r, s) for r, s in rows).encode("ascii")
    return hashlib.sha256(payload).hexdigest()


class Jet:
    def __init__(self, q):
        self.q = q
        self.d = 2 * q + 1
        self.n = self.d + 2
        a = [F(-1)]
        for n in range(1, self.n + 1):
            conv = sum((a[i] * a[n-i] for i in range(1, n)), F(0))
            a.append(F(1, 2*n-1) * ((n-1) * conv + 3 * (n == 1)))
        self.a = a
        h = [F(1)]
        for n in range(1, self.n + 1):
            h.append(2 * sum((a[i] * h[n-i] for i in range(1, n+1)), F(0)))
        self.h = h

    @lru_cache(maxsize=None)
    def lin(self, j, k):
        return F(2, 3) * sum(self.h[k-i] * ((i+j+2) * self.a[i] + (i == 0)) for i in range(k+1))

    @lru_cache(maxsize=None)
    def quad(self, i, j, k):
        t = sum(self.h[k-a-b] * self.lin(i, a) * self.lin(j, b) for a in range(k+1) for b in range(k-a+1))
        return F(2, 3) * (1+j) * self.h[k] - t

    def w(self, n, terms):
        out = p(-self.a[n])
        for i, x in terms.items():
            if i <= n:
                out = plus(out, scale(self.lin(i, n-i), x))
            for j, y in terms.items():
                if i+j <= n:
                    out = plus(out, scale(self.quad(i, j, n-i-j), prod(x, y)))
        return out

    def pc(self, n, terms):
        return plus(p(self.a[n]), terms.get(n, Z))

    def tail(self, n, terms):
        ext = dict(terms)
        for j in range(self.d+1, n+1):
            ext[j] = p(-self.a[j])
        return self.w(n, ext)

    def terminal(self, terms):
        d = self.d
        lam = p(0, 4)
        num = plus(prod(lam, self.pc(d, terms)), scale(-1, self.w(d, terms)))
        den = plus(p(self.lin(d, 0)), scale(-1, lam))
        return divide(num, den)


def conv(i, xs, ys):
    lo, hi = max(0, i-len(ys)+1), min(i+1, len(xs))
    ans = Z
    for j in range(lo, hi):
        ans = plus(ans, prod(xs[j], ys[i-j]))
    return ans


def elt(xs, i):
    return xs[i] if i < len(xs) else Z


def prefix(ps, nmax):
    # Direct original coefficient recursion; no use of the transfer kernel.
    ds = [scale(j+1, x) for j, x in enumerate(ps)]
    ds[0] = plus(ds[0], p(1))
    w = [p(1)]
    for n in range(1, nmax+1):
        omit = conv(n-2, w[1:], w[1:]) if n >= 2 else Z
        rhs = plus(p(n == 1), scale(F(2, 3), conv(n, ps, ds)))
        w.append(plus(rhs, scale(-1, omit)))
    return w


def row(n, ps, ws, ds):
    wpart = plus(conv(n, ws, ws), scale(-1, plus(elt(ws, n), p(n == 1))))
    return plus(scale(3, wpart), scale(-2, conv(n, ps, ds)))


def int_poly_conv(xs, ys):
    # Independent cleared-denominator integer convolution over Z[rho]/(rho^2-6).
    def clear(vec):
        lcm_d = 1
        for a, b in vec:
            for c in (a, b):
                lcm_d = lcm_d // math.gcd(lcm_d, c.denominator) * c.denominator
        return lcm_d, [(int(a * lcm_d), int(b * lcm_d)) for a, b in vec]
    dx, px = clear(xs)
    dy, py = clear(ys)
    out = [[0, 0] for _ in range(len(px) + len(py) - 1)]
    for i, (a, b) in enumerate(px):
        for j, (c, e) in enumerate(py):
            out[i + j][0] += a * c + 6 * b * e
            out[i + j][1] += a * e + b * c
    den = dx * dy
    return [(F(u, den), F(v, den)) for u, v in out]


def direct_all_rows(ps, ws, ds):
    ww = int_poly_conv(ws, ws)
    pd = int_poly_conv(ps, ds)
    total = len(ps) + len(ds) - 1
    res = []
    for n in range(total):
        wn = ws[n] if n < len(ws) else Z
        tn = p(1) if n == 1 else Z
        res.append(plus(scale(3, plus(ww[n], scale(-1, plus(wn, tn)))), scale(-2, pd[n])))
    return res


def controls():
    root = p(0, 1)
    need(prod(root, root) == p(6) and divide(p(6), root) == root, "field")
    need([depth(x) for x in (p(2), root, p(0, F(1, 16)), p(1, F(1, 2)), Z)] == [2, 1, -7, -1, INF], "value")
    for q in (7, 11):
        j = Jet(q)
        x = {q: p(0, F(1, 16)), q+1: p(F(1, 3)), q+2: p(1, 2), q+3: p(3, -1), j.d: p(F(1, 32))}
        ps = [j.pc(n, x) for n in range(j.d+1)]
        ws_full = prefix(ps, j.n)
        ws = ws_full[:j.d+1]
        ds = [scale(i+1, t) for i, t in enumerate(ps)]
        ds[0] = plus(ds[0], p(1))
        need(j.a[:4] == [F(-1), F(3), F(3), F(36, 5)], "base")
        for n in range(q):
            need(ws_full[n] == scale(-1, ps[n]), "base")
        for n in range(j.d+1):
            need(j.w(n, x) == ws_full[n], "jet")
        for n in range(j.d+1, j.n+1):
            need(j.tail(n, x) == ws_full[n], "tail")
        # Nonzero-carry exact identity check at d+2 and full row-vector parity check:
        e_d1 = row(j.d+1, ps, ws, ds)
        e_d2 = row(j.d+2, ps, ws, ds)
        h_d1 = j.tail(j.d+1, x)
        h_d2 = j.tail(j.d+2, x)
        carry_rhs = scale(-3, plus(h_d2, scale(2, prod(ws[1], h_d1))))
        need(e_d1 != Z and e_d1 == scale(-3, h_d1), "carry-identity")
        need(e_d2 == carry_rhs and e_d2 != scale(-3, h_d2), "carry-identity")
        rows_all = [row(n, ps, ws, ds) for n in range(2*j.d+1)]
        rows_ind = direct_all_rows(ps, ws, ds)
        need(rows_all == rows_ind, "row-vector")
        need(sval(j.lin(j.d, 2)) == 2, "linear-face")
        low = [(0, 0, 3, 4), (0, 1, 2, 2), (0, 2, 1, 3), (0, 3, 0, 1), (1, 1, 1, 2), (1, 2, 0, 1)]
        for u, v, k, bound in low:
            coeff = j.quad(q+u, q+v, k)
            if u != v:
                coeff += j.quad(q+v, q+u, k)
            need(sval(coeff) >= 2*bound, "valuation-table")


def tables():
    for q in (7, 11, 15, 31, 47, 71):
        j = Jet(q)
        b = ord2(q+1)
        need(j.lin(q, 0) == F(-2*(q+1), 3), "L0")
        need(j.lin(q, 1) == 2*(1-q) and j.lin(q, 2) == 2*(8-7*q), "L12")
        need(sval(j.quad(q, q, 0)) == 2*(1+b), "center")
        even = [(0, 0, 2, 4), (0, 1, 1, 2), (0, 2, 0, 2), (1, 1, 0, 1)]
        odd = [(0, 0, 3, 4), (0, 1, 2, 2), (0, 2, 1, 3), (0, 3, 0, 1), (1, 1, 1, 2), (1, 2, 0, 1)]
        for i, k, shift, v in even+odd:
            c = j.quad(q+i, q+k, shift)
            if i != k:
                c += j.quad(q+k, q+i, shift)
            need(sval(c) >= 2*v, "coupling")
            if (i, k, shift) == (0, 2, 0) or (b >= 3 and i == k == 0):
                need(sval(c) == 2*v, "exact-carry")


def make_witness():
    j = Jet(71)
    q, d = j.q, j.d
    x = {q: p(0, F(1, 16)), q+1: p(1, F(1, 2)), d-4: p(F(1, 16)), d-3: p(F(1, 2)), d-2: p(F(1, 8))}
    x[d] = j.terminal(x)
    y = dict(x)
    del y[d]
    y[q+2] = p(1)
    y[d] = j.terminal(y)
    h = j.tail(d+1, x)
    slope = plus(j.tail(d+1, y), scale(-1, h))
    fix = divide(scale(-1, h), slope)
    z = dict(x)
    del z[d]
    z[q+2] = fix
    z[d] = j.terminal(z)
    need([depth(h), depth(slope), depth(fix)] == [-5, -3, -2], "repair-slope")
    return j, x, z


def initials(ps, ws, ds):
    d = len(ps)-1
    def face(arr, pred):
        found = [(depth(z), i) for i, z in enumerate(arr) if pred(i) and z != Z]
        m = min(v for v, i in found)
        return m, [i for v, i in found if v == m]
    need(face(ps, lambda i: True) == (-10, [d]), "P-face")
    need(face(ps, lambda i: i % 2 == 0) == (-2, [d-3]), "even-face")
    need(face(ds, lambda i: True) == (-4, [d-4, d-2]), "D-face")
    need(face(ws, lambda i: True) == (-6, [d-2, d-1]), "W-face")
    need(depth(ws[d]) == -5 and depth(ds[d]) == -2, "inactive")


def snapshot(j, x, repaired):
    d = j.d
    ps = [j.pc(n, x) for n in range(d+1)]
    ws = prefix(ps, d)
    need(ws == [j.w(n, x) for n in range(d+1)], "direct-prefix")
    ds = [scale(i+1, t) for i, t in enumerate(ps)]
    ds[0] = plus(ds[0], p(1))
    initials(ps, ws, ds)
    rows = [row(n, ps, ws, ds) for n in range(2*d+1)]
    leak = next(i for i, t in enumerate(rows) if t != Z)
    expect = d+2 if repaired else d+1
    need(leak == expect and rows[2*d] == Z, "physical-rows")
    need(depth(rows[leak]) == (-8 if repaired else -5), "leak-depth")
    need(all(depth(t) > -12 for t in rows) and all(depth(t) > -10 for t in rows[1::2]), "projections")
    need(rows[leak] == scale(-3, j.tail(leak, x)), "residual-sign")
    # Explicit carried identity check at d+2 on both witnesses (nonzero carry on unrepaired!)
    h_d1 = j.tail(d+1, x)
    h_d2 = j.tail(d+2, x)
    need(rows[d+2] == scale(-3, plus(h_d2, scale(2, prod(ws[1], h_d1)))), "carry-identity")
    if not repaired:
        need(rows[d+2] != scale(-3, h_d2), "carry-nonzero")
    # Pin exact full 287-row vector digest against independent direct evaluation
    need(rows == direct_all_rows(ps, ws, ds), "row-vector")
    rsha = row_digest(rows)
    check = [(71, -7), (139, -8), (140, -2), (141, -6), (143, -10)]
    need(all(depth(ps[i]) == v for i, v in check), "layers")
    need(ws[d] == prod(p(0, 4), ps[d]), "terminal-branch")
    return {"first_nonzero_E": leak, "twice_v_E": depth(rows[leak]), "terminal_E": ["0", "0"],
            "first_residual": [str(z) for z in rows[leak]],
            "row_count": len(rows), "row_vector_sha256": rsha,
            "X": {str(i): [str(z) for z in t] for i, t in sorted(x.items())}}


# MUTATION TABLE
MUT = [
    ("field-square", "+ 6 * x[1] * y[1]", "+ 5 * x[1] * y[1]", "field"),
    ("field-norm", "- 6 * y[1] ** 2", "+ 6 * y[1] ** 2", "field"),
    ("value-coset", "+ i for i, z in enumerate(x)", "+ 2*i for i, z in enumerate(x)", "value"),
    ("value-scale", "return min([2 * (ord2", "return min([4 * (ord2", "value"),
    ("base-denominator", "F(1, 2*n-1)", "F(1, 2*n+1)", "base"),
    ("base-symmetry", "(n-1) * conv", "n * conv", "base"),
    ("base-source", "3 * (n == 1)", "4 * (n == 1)", "base"),
    ("inverse-sign", "h.append(2 * sum", "h.append(-2 * sum", "jet"),
    ("linear-scale", "return F(2, 3) * sum", "return F(1, 3) * sum", "jet"),
    ("linear-weight", "(i+j+2) * self.a[i]", "(i+j+1) * self.a[i]", "jet"),
    ("linear-constant", "self.a[i] + (i == 0)", "self.a[i] - (i == 0)", "jet"),
    ("inverse-index", "self.h[k-i] * ((i+j+2)", "self.h[k] * ((i+j+2)", "jet"),
    ("quad-weight", "(1+j) * self.h[k]", "(2+j) * self.h[k]", "jet"),
    ("quad-sign", "* self.h[k] - t", "* self.h[k] + t", "jet"),
    ("quad-scale", "F(2, 3) * (1+j)", "F(4, 3) * (1+j)", "jet"),
    ("quad-h-inverse", "self.h[k-a-b] * self.lin", "self.h[0] * self.lin", "jet"),
    ("truncation", "ext[j] = p(-self.a[j])", "ext[j] = p(self.a[j])", "tail"),
    ("root-branch", "out = p(-self.a[n])", "out = p(self.a[n])", "jet"),
    ("direct-derivative", "ds = [scale(j+1, x)", "ds = [scale(j+2, x)", "base"),
    ("direct-quadratic", "scale(-1, omit)", "scale(1, omit)", "base"),
    ("direct-source", "rhs = plus(p(n == 1)", "rhs = plus(p(n == 2)", "base"),
    ("direct-rhs", "F(2, 3), conv(n, ps, ds)", "F(1, 3), conv(n, ps, ds)", "base"),
    ("carry-deletion", "return plus(scale(3, wpart), scale(-2, conv(n, ps, ds)))",
     "out = plus(scale(3, wpart), scale(-2, conv(n, ps, ds)))\n"
     "    return plus(out, scale(-2, prod(ws[1], row(n-1, ps, ws, ds)))) if n == len(ps)+1 else out",
     "carry-identity"),
    ("high-row-shift", "return plus(scale(3, wpart), scale(-2, conv(n, ps, ds)))",
     "out = plus(scale(3, wpart), scale(-2, conv(n, ps, ds)))\n"
     "    return plus(out, p(1)) if n == 2*len(ps)-3 else out",
     "row-vector"),
]


def mutations():
    src = Path(__file__).read_text(encoding="utf-8")
    head, tail = src.split("# MUTATION TABLE", 1)
    runner = ("import runpy,sys\n"
              "try: runpy.run_path(sys.argv[1])['controls']()\n"
              "except ValueError as e: print('FAIL '+str(e)); sys.exit(1)")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize > 0 else [])
    with tempfile.TemporaryDirectory() as td:
        for name, old, new, expected in MUT:
            need(head.count(old) == 1, "mutation-target:" + name)
            target = Path(td, name + ".py")
            target.write_bytes((head.replace(old, new) + "# MUTATION TABLE" + tail).encode("utf-8"))
            child = subprocess.run([sys.executable] + flags + ["-c", runner, str(target)], capture_output=True)
            need(child.returncode == 1 and child.stdout == ("FAIL "+expected+"\n").encode("ascii")
                 and child.stderr == b"", "mutation-survived-or-wrong-reason:" + name)


def metadata():
    j, before, after = make_witness()
    return {"field": "Q(rho), rho^2=6; pairs [r,s] mean r+s*rho", "q": j.q, "d": j.d,
            "base": "A_0=-1; (2n-1)A_n=(n-1)*sum(A_i*A_(n-i),1<=i<n)+3*[n=1]; P=trunc_d(A+X)",
            "W": "W_0=1; direct ascending coefficient recursion in E for n=1..d; W_n=0 above d",
            "baseline_provenance": "Independent exact rational construction in Q(sqrt(6))",
            "unrepaired": snapshot(j, before, False), "repaired": snapshot(j, after, True),
            "projection_tests": "all E_n have 2v>-12; all odd E_n have 2v>-10; zero has infinite value",
            "physical_negative_controls": [{"id": name, "required_failure": expected}
                                           for name, _, _, expected in MUT]}


def main():
    if len(sys.argv) != 1:
        print("BadCLI", file=sys.stderr)
        return 2
    controls()
    tables()
    obj = metadata()
    need(obj["repaired"]["first_nonzero_E"] == 145, "delivery")
    wpath = Path(__file__).with_name("witness_f01_row144_coupling.json")
    need(wpath.is_file(), "witness-missing")
    def _no_float(s):
        raise ValueError("witness-float:" + s)
    def _no_const(s):
        raise ValueError("witness-const:" + s)
    def _no_dup_pairs(pairs):
        d = {}
        for k, v in pairs:
            need(k not in d, "witness-dup-key:" + k)
            d[k] = v
        return d
    loaded = json.loads(
        wpath.read_text(encoding="utf-8"),
        parse_float=_no_float,
        parse_constant=_no_const,
        object_pairs_hook=_no_dup_pairs,
    )
    need(isinstance(loaded, dict), "witness-type")
    need(set(loaded.keys()) == set(obj.keys()), "witness-keys")
    need(loaded == obj, "witness-mismatch")
    mutations()
    print("PASS: exact Q(sqrt(6)); 287-row digests & carry verified; first leaks 144/145.")
    print("PASS: 24 physical mutations; extremal 2q+3 obstruction, no assertion of full JC2.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
