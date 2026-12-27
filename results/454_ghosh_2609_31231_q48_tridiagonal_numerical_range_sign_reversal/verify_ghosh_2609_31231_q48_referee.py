"""Independent sparse polynomial and ordered-sign audit; no third-party input at runtime."""

import ast
import hashlib
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction
from math import isqrt
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))


class Fail(Exception):
    pass


def need(cond, label):
    if not cond:
        raise Fail(label)


Z = (0, 0, 0, 0, 0)


class Poly:
    """Exact sparse polynomials in a,s,r,x,l. Drop terms only at exact zero."""

    def __init__(self, data):
        if not isinstance(data, dict):
            data = {Z: data}
        self.m = {k: v for k, v in data.items() if v}

    def __add__(self, other):
        o = poly(other)
        res = self.m.copy()
        for k, v in o.m.items():
            res[k] = res.get(k, 0) + v
        return Poly(res)

    __radd__ = __add__

    def __neg__(self):
        return Poly({k: -v for k, v in self.m.items()})

    def __sub__(self, other):
        return self + (-poly(other))

    def __rsub__(self, other):
        return poly(other) + (-self)

    def __mul__(self, other):
        res = {}
        for k, v in self.m.items():
            for j, w in poly(other).m.items():
                key = tuple(map(int.__add__, k, j))
                res[key] = res.get(key, 0) + v*w
        return Poly(res)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            raise ValueError("negative polynomial power")
        out = poly(1)
        for _ in range(n):
            out = out*self
        return out

    def __eq__(self, other):
        return self.m == poly(other).m

    def c(self, axis, degree):
        out = {}
        for k, v in self.m.items():
            if k[axis] == degree:
                out[k[:axis] + (0,) + k[axis+1:]] = v
        return Poly(out)

    def at(self, axis, t):
        return sum((self.c(axis, k)*t**k for k in {idx[axis] for idx in self.m}), poly(0))


def poly(obj):
    return obj if isinstance(obj, Poly) else Poly(obj)


a, s, r, x, lam = (Poly({tuple(int(i == j) for j in range(5)): 1}) for i in range(5))


def offdiag():
    return (r, s*r**2, r**3, s*r**4)


def printed_betas():
    y, t = a**2, r
    b1 = 4*y + s**2*t**8 + t**6 + t**2 + s**2*t**4
    b2 = 2*a*t*(s*t**3+1+s*t+t**2)
    b3 = (4*y**2 + (1+6*y*s**2-4*y)*t**4 + (s**4-2+2*y*s**2)*t**8 + (1-2*s**4)*t**12
          + s**4*t**16 + 4*y*s*t**3 + 4*y*s*t**7 + 2*s**2*t**14 + 2*y*t**2 + (6*y-4*y*s**2+2*s**2)*t**6)
    b4 = 4*a*t**2*(s**3*t**10 + (s-s**3)*t**8 + s**2*t**9 + (-s+s**3)*t**4 + (1-s**2)*t**7
                   + (s-s**3)*t**6 + (2*y+1)*t + (s**2-1)*t**3 + 2*y*s + s*t**2 + (s**2-1)*t**5)
    b5 = 2*y*t**2*(s**2*t**6+2*s*t**5-2*s**2*t**4+t**4+s**2*t**2-2*t**2+2*s*t+1)
    return b1, b2, b3, b4, b5


def printed_columns(y, s):
    # Transcribed independently from the versioned TeX, including the absent t^14.
    return {
        19: 2*s**5,
        18: s**2-3*s**4,
        17: 2*s**3-2*s**5,
        16: 2*s**4-2*s**2,
        15: 4*s**3-2*s**5,
        14: 0,
        13: -2*y*s**3-8*s**3+2*s**5+2*s,
        12: -2*y*s**4,
        11: 2*y*s+4*s**3-2*s,
        10: 2*s**2+4*y*s**4-4*y*s**2-2*s**4,
        9: 8*y*s**3-2*s-4*y*s+2*s**3,
        8: -2*y*s**4-2*y-2*s**2,
        7: 8*y*s+2*s-4*y*s**3,
        6: 2*y**2*s**2-4*y*s**2+4*y,
        5: 2*y*s**3+4*y**2*s,
        4: -2*y-4*y**2*s**2,
        3: -2*y*s-4*y**2*s,
        2: -4*y**2,
        1: 4*y**2*s,
        0: 2*y**2,
    }


def determinant(u):
    # Diagonal l, upper -1, lower -U_j. Every nonzero permutation uses adjacent pairs.
    out = poly(0)
    for p in itertools.permutations(range(5)):
        if any(abs(i-j) > 1 for i, j in enumerate(p)):
            continue
        inv = sum(i > j for k, i in enumerate(p) for j in p[k+1:])
        term = poly((-1)**inv)
        for i, j in enumerate(p):
            term = term*(lam if i == j else -1 if i < j else -u[j])
        out += term
    return out


def classify(k, j):
    if k < 0 and j < 0:
        return -1
    if k <= 0 and j == 0:
        return 0
    return 1


def numerators(b3, d, h):
    return 8*h*(b3-h)-d**2


def correction(y, s, t):
    return 32*y*s**2*(s**2-1)*t**20


def sign(n):
    return (n > 0) - (n < 0)


def build():
    z = offdiag()
    u = tuple(a**2+v**2+2*a*v*x for v in z)
    det = determinant(u)
    pm = -det.c(4, 3)
    qm = det.c(4, 1)
    need(det == lam**5-pm*lam**3+qm*lam, "char")
    need(pm == sum(u) and qm == u[0]*u[2]+u[0]*u[3]+u[1]*u[3], "pair")
    prev, cur = poly(1), lam
    for edge in u:
        prev, cur = cur, lam*cur-edge*prev
    need(cur == det, "continuant")
    disc = pm**2-4*qm
    need(disc == (u[0]+u[1]-u[2]-u[3])**2+4*u[1]*u[2], "sos")
    h = disc.c(3, 2)*Fraction(1, 2)
    b = (pm.c(3, 0), pm.c(3, 1), disc.c(3, 0)+h, disc.c(3, 1), h)
    for i, (got, want) in enumerate(zip(b, printed_betas())):
        need(got == want, "beta"+str(i+1))
    b1, b2, b3, d, h = b
    need(disc == b3+d*x+h*(2*x**2-1), "chebyshev")
    gamma = numerators(b3, d, h)
    aa = [t.c(3, 0) for t in u]
    bb = [t.c(3, 1) for t in u]
    f = aa[0]+aa[1]-aa[2]-aa[3]
    g = bb[0]+bb[1]-bb[2]-bb[3]
    rhs2 = 16*((f*bb[1]-g*aa[1])*(f*bb[2]-g*aa[2])-(aa[1]*bb[2]-aa[2]*bb[1])**2)
    need(gamma == rhs2, "gamma2")
    y = a**2
    tab = printed_columns(y, s)
    corr = correction(y, s, r)
    for j in range(20):
        need(gamma.c(2, j+2) == 32*y*tab[j]+corr.c(2, j+2), "column"+str(j))
    v = sum(tab[j]*r**j for j in range(20))
    need(gamma == 32*y*r**2*v+corr, "allpowers")
    need(gamma.c(2, 20) == -64*y*s**4, "r20")
    need(corr.at(0, 1).at(1, 2).at(2, 1) == 384, "spot")
    need(8*h*disc-(d+4*h*x)**2 == gamma, "perfect")
    for e in [-1, 1]:
        pe, qe = pm.at(3, e), qm.at(3, e)
        need(all(ui.at(3, e) == (a+e*zi)**2 for ui, zi in zip(u, z)), "endU")
        k = d+4*e*h
        je = h*qe-y*r**20*s**2*(1-s**2)
        need(8*h*pe**2-k**2 == 32*je+32*y*r**2*v, "endgap")
        need(8*h*pe**2-k**2 == 32*h*qe+gamma, "endgap2")
    return b, v


def witnesses(b, v):
    y = a**2
    for num, A, B, C, k, lo, hi, vals, h0 in [
            (1, 22, 7844, -524097, -16, 57, 58, (-5511, 4863), 296),
            (2, 37, 11996, -1542942, -14, 98, 99, (-11986, 7299), -304)]:
        def at(p):
            return p.at(1, Fraction(num, 9)).at(2, -3)
        need(3*at(v) == k*(A*y**2+B*y+C), "quadratic"+str(num))
        need(tuple(A*t*t+B*t+C for t in [lo, hi]) == vals and vals[0] < 0 < vals[1], "bracket")
        need(lo > 0 and A > 0 and B > 0, "unique")
        need(at(b[4]) == h0*y, "hroot"+str(num))
        if num == 1:
            formula = (4*y+820, -40*a, 4*(y**2+804*y+160729), -16*a*(13*y+2849), 296*y)
            need(tuple(at(p) for p in b) == formula, "witnessbeta")
            need(2*at(b[4]) == (4*a)**2*37, "positive_radical")
            delta = B**2-4*A*C
            need(isqrt(delta)**2 < delta, "irrational")
            # Expand 8*a*sqrt(37)*E_e, by basis 1,sqrt(37), directly from the endpoints.
            for e in (1, -1):
                ppart = 8*a*(at(b[0])+e*at(b[1]))
                rational = at(b[3])+4*e*at(b[4])
                need(ppart == 8*a*(4*y+820-40*e*a), "radpart")
                need(rational == -16*a*(13*y+2849)+8*37*4*e*y, "ratpart")
    # Strictness comes from the open y interval and positive square-root bounds.
    need(6**2 < 37 and 37*12**2 < 73**2 and 73 < 10*12 and 58 < 8**2, "rootbounds")
    upper = 73*(4*58+820+16*8)-24*(13*57+2849)
    need(upper == -20, "endpoint_bound")
    b0 = tuple(p.at(2, 0) for p in b)
    need(b0 == (4*y, poly(0), 4*y**2, poly(0), poly(0)) and v.at(2, 0) == 2*y**2, "rzero")
    need(b0[0]+2*y == 6*y and (2*y)**2 == b0[2], "prime")
    bone = tuple(p.at(0, 1).at(1, 1).at(2, 1).m.get(Z, 0) for p in b)
    p0, p1, b3, d, h = bone
    need(v.at(0, 1).at(1, 1).at(2, 1) == 0 and numerators(b3, d, h) == 0, "hermlocus")
    need(h > 0 and 2*h == 4**2, "hermrad")
    need([8*(p0+e*p1)+d+4*e*h for e in [1, -1]] == [8*24, 0], "herm")
    # Order reduction, not an assumed distribution of possible parameter sign cases:
    # n = 2*sqrt(2h)*P >= 0; sign(J)=sign(n^2-k^2). Include all equality types.
    types = set()
    for n in range(5):
        for k in range(-5, 6):
            sig = sign(n*n-k*k)
            types.add((sign(n), sign(k), sig))
            need(classify(k, sig) == sign(n+k), "signcase")
    need(len(types) == 10, "types")


def core():
    b, v = build()
    witnesses(b, v)


# MUTATION HARNESS
def mutate_suite(source):
    # Write and execute altered files, not runtime monkey patches. Only verified check
    # failures count. A syntax/import/runtime failure does not kill a mutant.
    body, trailer = source.split(chr(10)+"# MUTATION HARNESS"+chr(10), 1)
    probes = []
    for k in range(20):
        prefix = "        "+str(k)+": "
        probes.append((prefix, prefix+"1 + ", "column"+str(k)))
    probes += [
        ("s*r**4)", "s*r**3)", "beta1"),
        ("4*y + s**2*t**8", "5*y + s**2*t**8", "beta1"),
        ("2*a*t*(s*t**3", "3*a*t*(s*t**3", "beta2"),
        ("1+6*y*s**2", "1+5*y*s**2", "beta3"),
        ("4*a*t**2*(s**3", "3*a*t**2*(s**3", "beta4"),
        ("2*y*t**2*(s**2", "4*y*t**2*(s**2", "beta5"),
        ("-1 if i < j", "1 if i < j", "pair"),
        ("lam*cur-edge*prev", "lam*cur+edge*prev", "continuant"),
        ("disc = pm**2-4*qm", "disc = pm**2-3*qm", "sos"),
        ("return 8*h*(b3-h)", "return 8*h*(b3+h)", "gamma2"),
        ("s**2-1)*t**20", "1-s**2)*t**20", "column18"),
        ("k = d+4*e*h", "k = d-4*e*h", "endgap"),
        ("je = h*qe-y*r**20", "je = h*qe+y*r**20", "endgap"),
        ("if k < 0 and j < 0", "if k < 0 and j <= 0", "signcase"),
        ("if k <= 0 and j == 0", "if k < 0 and j == 0", "signcase"),
        ("if k <= 0 and j == 0", "if j == 0", "signcase"),
        ("(1, 22, 7844", "(1, 22, 7845", "quadratic1"),
        ("(2, 37, 11996", "(2, 37, 11997", "quadratic2"),
        ("7299), -304", "7299), 304", "hroot2"),
        ("upper = 73*(4*58", "upper = 72*(4*58", "endpoint_bound"),
        ("8*(p0+e*p1)", "8*(p0-e*p1)", "herm"),
        ("rational = at(b[3])+4*e", "rational = at(b[3])-4*e", "ratpart"),
        ("b0[0]+2*y", "b0[0]-2*y", "prime"),
    ]
    flags = ["-B", "-S"]+(["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new, label) in enumerate(probes):
            need(body.count(old) == 1, "unique-change:"+old)
            modified = body.replace(old, new, 1)+chr(10)+"# MUTATION HARNESS"+chr(10)+trailer
            fn = Path(tmp, "m%02d.py" % i)
            fn.write_bytes(modified.encode("ascii"))
            trial = subprocess.run([sys.executable]+flags+[str(fn), "--core"], capture_output=True)
            need(trial.returncode == 17 and not trial.stderr, "invalid-run:"+str(i))
            need(trial.stdout == ("FAIL:"+label+chr(10)).encode("ascii"), "wrong-gate:"+str(i))
    return len(probes)


def lint(raw):
    need(raw.endswith(b"\n") and b"\r" not in raw and not raw.startswith(b"#!"), "bytes")
    src = raw.decode("ascii")
    need(max(map(len, src.splitlines())) <= 115, "width")
    for node in ast.walk(ast.parse(src)):
        need(not isinstance(node, (ast.Div, ast.Assert)), "ast-policy")
        need(not (isinstance(node, ast.Constant) and type(node.value) is float), "number-policy")
    return src


def main():
    if sys.argv[1:] == ["--core"]:
        core()
        return
    need(len(sys.argv) == 1, "args")
    raw = Path(__file__).read_bytes()
    source = lint(raw)
    core()
    cnt = mutate_suite(source)
    print("PASS det5, beta1..5, v[0..19], gamma residual, real domains, strict-bound=-20/73")
    print("PASS two endpoint identities, 10 order cells, singular and Hermitian boundaries")
    print("physical mutations killed: %d/%d; unexpected exits: 0" % (cnt, cnt))
    print("source sha256: "+hashlib.sha256(raw).hexdigest())


if __name__ == "__main__":
    try:
        main()
    except Fail as error:
        print("FAIL:"+str(error))
        sys.exit(17)
