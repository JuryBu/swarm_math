"""Exact arithmetic companion. Finite checks do not decide log canonicity."""
import ast
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter

sys.stdout.reconfigure(encoding="utf-8", newline="\n")


def need(ok, why):
    if not ok:
        raise ValueError(why)


def digest(buf):
    return hashlib.sha256(buf).hexdigest()


def numerical():
    rows = []
    for d in range(5):
        hmax = 0 if d == 0 else (2 if d == 4 else 1)
        kmax = 2 if d >= 3 else 1
        for h in range(hmax + 1):
            for k in range(1, kmax + 1):
                m = k + 4 - d
                n = 5 - d + h
                for rho in range(min(m, n) + 1):
                    r = h + m - rho
                    if 0 <= r <= 3:
                        rows.append((d, h, k, n, m, rho, r))
    # Independent specification by endpoint data and ranges, not a second filtered loop.
    plan = [
        (0,0,1,5,5,2,5), (1,0,1,4,4,1,4), (2,0,1,3,3,0,3),
        (3,0,1,2,2,0,2), (3,0,2,2,3,0,2), (4,0,1,1,1,0,1), (4,0,2,1,2,0,1),
        (1,1,1,5,4,2,4), (2,1,1,4,3,1,3), (3,1,1,3,2,0,2), (4,1,1,2,1,0,1),
        (3,1,2,3,3,1,3), (4,1,2,2,2,0,2), (4,2,1,3,1,0,1), (4,2,2,3,2,1,2),
    ]
    truth = {(d,h,k,n,m,i,k+n-i-1) for d,h,k,n,m,a,b in plan for i in range(a,b+1)}
    need(len(rows) == 43 and set(rows) == truth, "rank census")
    tally = Counter((h,k) for d,h,k,n,m,i,r in rows)
    need((tally[0,1]+tally[0,2],tally[1,1],tally[1,2],tally[2,1],tally[2,2])
         == (22,11,6,2,2), "strata counts")
    for d,h,k,n,m,i,r in rows:
        ambient = 5 - m + k - 1 + n
        need(ambient == 5+h and r+1-k == n-i, "ambient and kernel")
    return sorted(rows)


def geometry():
    # The inequality cuts off all larger e; no conjecture from a finite search.
    largest = 7 // 3
    candidates = [(e,(3*e+7)//2) for e in range(largest+1) if (3*e+7) % 2 == 0]
    need(candidates == [(1,5)], "ruling parity and positivity")
    e,b = candidates[0]
    meet = b - 3*e
    adj = 4*b - 6*e - 6
    need((meet,adj) == (2,8) and 8-3*3 == -1, "scroll adjunction")
    # Dimensions match the wedge argument, the pencil trick, and the finite subbundle bound.
    wedge_kernel = 4*3//2 - 4
    product_rank = 2*3 - 1
    rr_after_three = 4 - (9-3+1-5)
    need(wedge_kernel == 2 and product_rank == 5 and rr_after_three == 2, "stable bounds")
    max_saturated = 1 + 2
    hom_upper = 2 if 3*2//2 > 2 else 3
    need((max_saturated,hom_upper) == (3,2), "wedge and lifting")
    twist_dim = 1
    generic_fiber = 1-1
    exceptional_twists = 0
    exceptional_fiber = hom_upper-1
    locus_dim = max(twist_dim+generic_fiber,exceptional_twists+exceptional_fiber)
    need((locus_dim, 2-locus_dim) == (1,1), "curve-center specialization")
    for n,h,expect in [(3,1,2),(2,1,1),(3,2,1)]:
        ambient_coeff = n-1
        row_sum = h
        retained = 1 + ambient_coeff - row_sum
        need(retained == expect, "exceptional discrepancy")
        if h == 2:
            need(ambient_coeff-row_sum == 0, "crepant codimension two")


class Poly:
    """Sparse integral polynomials; a monomial is a sorted tuple of variable names."""
    def __init__(self, d):
        if isinstance(d, Poly):
            d = d.terms
        if isinstance(d, int):
            d = {(): d}
        if isinstance(d, str):
            d = {(d,): 1}
        self.terms = {k: v for k,v in d.items() if v}

    def __add__(self, other):
        sums = Counter(self.terms)
        sums.update(Poly(other).terms)
        return Poly(sums)

    def __mul__(self, other):
        sums = Counter()
        for x,a in self.terms.items():
            for y,b in Poly(other).terms.items():
                sums[tuple(sorted(x+y))] += a*b
        return Poly(sums)

    __rmul__ = __mul__
    __radd__ = __add__

    def __neg__(self):
        return Poly({m:-a for m,a in self.terms.items()})

    def __sub__(self, other):
        return self + (-Poly(other))

    def __eq__(self, other):
        return self.terms == Poly(other).terms

    def sub(self, **values):
        out = Poly(0)
        for m,a in self.terms.items():
            term = Poly(a)
            for k in m:
                term = term * values.get(k, Poly(k))
            out = out + term
        return out

    def coeff(self, name, degree):
        return Poly({tuple(k for k in m if k != name):a
                     for m,a in self.terms.items() if m.count(name) == degree})

    def dd(self, name):
        out = Counter()
        for m,a in self.terms.items():
            if name in m:
                mm = list(m)
                mm.remove(name)
                out[tuple(mm)] += m.count(name)*a
        return Poly(out)


def syms(names):
    return [Poly(i) for i in names.split()]


def pfacts():
    a,b,c,t,u,w,k,j,z,lam = syms("a b c t u w k j z lam")
    # Chart-wise generic jets. M0 changes the lifted base t_b, not its exceptional restriction.
    A,B,C = syms("A B C")
    q0,q1,q2,q3,q4 = syms("q0 q1 q2 q3 q4")
    v = [A,B,C]
    q = [q0,q1,q2,q3,q4]
    map0 = (0,1,3)
    map1 = (1,2,4)
    poly0 = sum((e*q[i] for e,i in zip(v,map0)),Poly(0))
    poly1 = sum((e*q[i] for e,i in zip(v,map1)),Poly(0))
    need((poly0,poly1) == (A*q0+B*q1+C*q3,A*q1+B*q2+C*q4), "scroll tensor coordinates")
    for fixed in "ABC":
        rep = {fixed: 1}
        lens = [x.sub(**rep) for x in v]
        # Pull back the schematic product V(t)b, with independent linear and quadratic remainders.
        lp,mu = syms("lp mu")
        for row,idx in [(poly0,map0),(poly1,map1)]:
            raw = Poly(0)
            for i in range(3):
                e = lens[i]
                rv = q[idx[i]] + mu*(i+1)*e + lam*(lp*lp + mu*k)
                raw = raw + mu*e*rv
            need(raw.coeff("mu",0) == 0, "blowup center")
            normal = raw.coeff("mu",1)
            rest = sum((x*lam*lp*lp for x in lens),Poly(0))
            need(normal == row.sub(**rep)+rest, "transformed jet at exceptional divisor")
            # Scale every tangent coordinate, leaving the affine direction free.
            scaled = normal.sub(**{**{str("q")+str(i):t*q[i] for i in range(5)}, "lp":t*lp})
            need(scaled.coeff("t",0) == 0, "relative family has no negative power")
            need(scaled.coeff("t",1) == row.sub(**rep), "relative leading form")
        # General h=1 test hyperplanes; the chart over a zero has a free coefficient derivative.
        linear = A + z*B + C
        lf = linear.sub(**rep)
        dzrow = -z*lf
        need(dzrow.dd("z").sub(z=0) == -lf.sub(z=0), "one-row direction not frozen")
        need(lf != 0 and any(lf.dd(cn) != 0 for cn in "ABC" if cn != fixed), "projective charts")
        # Rank-zero: pair changes by an invertible chart unit; global SNC test has B,C hyperplanes.
        diagprod = (t*B*u*C).sub(**rep)
        need(diagprod != 0 and all(max((m.count(nm) for m in diagprod.terms),default=0) <= 1
                                    for nm in ("t","u","B","C")), "rank-zero diagonal test")
        # Rank-one contained: F = (C*t, D*t+B*u+C*w); D(v0)=1. Exact elimination, no denominator.
        unit = A + k*B + j*C
        first = C*t
        second = unit*t + B*u + C*w
        elim = unit*first - C*second
        need(elim.sub(**rep) == (-C*(B*u+C*w)).sub(**rep), "pencil resultant")
        factor = -(B*u+C*w)
        if fixed != "C":
            need(factor.sub(**rep).sub(C=0) == (-B*u).sub(**rep), "contained rank-one section")
        else:
            need(C.sub(**rep) == 1, "outside auxiliary Cartier divisor")
    # Rank one, non-contained: f_beta=t(1+a k)+ac j, f_alpha=a(c+t w) on a test slice.
    unit = 1+a*k
    f = a*(c+t*w)
    g = t*unit + a*c*j
    residual = unit*f - a*w*g
    need(residual == a*c*(1+a*(k-w*j)), "transverse rank-one section")
    # The rank-zero normal form works for either possible rank of the one relation.
    for delta in (0,1):
        relation = ((0,1),(delta,0))
        need(relation[0][0] == relation[1][1] == 0 and relation[0][1] == 1, "diagonal lifts")
        need(relation[0][0]*relation[1][1]-relation[1][0]*relation[0][1] == -delta, "tensor ranks")
    # h=1 comparison: freezing v=0 would leave a square on the distinguished slice.
    unfrozen = z*(z-a)
    need(unfrozen.sub(a=0) == z*z and unfrozen.dd("a") == -z, "nonreduced frozen direction")

def span2(vecs):
    base = {0}
    for v in vecs:
        base.update({u ^ v for u in base})
    return frozenset(base)


def prod2(a,v):
    # K=(X^2 r, XY r, Y^2 r, Xw, Yw); V=(Xr,Yr,w); P=(X,Y).
    part0 = ((v & 3) + ((v & 4) << 1)) if (a & 1) else 0
    part1 = (((v & 3) << 1) + ((v & 4) << 2)) if (a & 2) else 0
    return part0 ^ part1


def exhaustive():
    # Exhaust all projective directions and all I over F_2, as a separate finite calibration.
    Vs = tuple(range(8))
    Ps = (1,2,3)
    planes = set()
    lines = {span2([a]) for a in range(1,32)}
    for a,b in itertools.combinations(range(1,32),2):
        planes.add(span2([a,b]))
    need((len(planes),len(lines)) == (155,31), "Grassmannian census")
    counts = Counter()
    for I in lines | planes:
        for v0 in Vs[1:]:
            pv = {prod2(a,v0) for a in Ps}
            need(len(pv) == 3 and 0 not in pv, "pencil at every direction")
            kernel = [a for a in Ps if prod2(a,v0) in I]
            if len(kernel) == 0:
                counts["two"] += 1
                continue
            if len(kernel) == 3:
                need(len(I) == 4 and pv|{0} == I, "rank zero requires full pencil plane")
                # Recover the projected kernel in a tensor basis; it must be one nonzero relation.
                vec = next(w for w in Vs[1:] if w != v0)
                vec2 = next(w for w in Vs[1:] if w not in span2([vec,v0]))
                cols = [prod2(c,w) for c in (1,2) for w in (vec,vec2)]
                rel = []
                for mask in range(1,16):
                    val = 0
                    for i,col in enumerate(cols):
                        if (1 << i) & mask:
                            val ^= col
                    if val in I:
                        rel.append(mask)
                need(len(rel) == 1, "unique projected relation")
                m = rel[0]
                determinant = ((m & 1)*((m >> 3) & 1)) ^ (((m >> 1) & 1)*((m >> 2) & 1))
                counts["zero"+str(1+determinant)] += 1
                continue
            need(len(kernel) == 1, "rank-one kernel")
            alpha = kernel[0]
            beta = next(a for a in Ps if a != alpha)
            D = span2(list(I)+list(pv))
            image = {prod2(alpha,w) for w in Vs}
            if not image <= D:
                counts["one_transverse"] += 1
                need(any(prod2(alpha,w) not in D for w in Vs), "moving direction")
                continue
            counts["one_contained"] += 1
            need(len(I) == 4 and image == D, "contained equality")
            trapped = {w for w in Vs if prod2(beta,w) in D}
            need(trapped == {0,v0}, "unique trapped direction")
            moving = [w for w in Vs if w not in trapped and prod2(alpha,w) in I]
            need(len(moving) == 2 and all(prod2(beta,w) not in D for w in moving), "Cartier factor")
    need(sum(counts.values()) == 1302 and len(counts) == 5, "all ranks hit")
    return sorted(counts.items())


def hygiene(p):
    raw = p.read_bytes()
    need(raw.endswith(b"\n") and b"\r" not in raw and not raw.startswith(b"#!"), "LF and header")
    need(max(map(len,raw.splitlines())) <= 115, "width")
    src = raw.decode("ascii")
    tree = ast.parse(src)
    for item in ast.walk(tree):
        need(not isinstance(item,(ast.Div,ast.Assert)), "division or bare assertion")
        if isinstance(item,ast.Constant):
            need(not isinstance(item.value,(float,complex)), "inexact literal")
    return src


def run():
    rows = numerical()
    geometry()
    pfacts()
    counts = exhaustive()
    print("TRIGONAL G5: numeric cover 43 = 22 smooth + 11 suspension + 3+3+2+2 residual")
    print("TABLE_SHA256="+digest(repr(rows).encode("ascii")))
    print("Maroni e=1; bounds r<=3, max subbundles<=3; residual degree-three locus<=1")
    print("Exact three-chart pullback, relative jets, rank-one resultant, rank-zero SNC: OK")
    print("F2 rank census (calibration only): "+repr(counts))
    print("Discrepancy gains 2,1,1; finite tests are not the geometric proof.")


# Mutations are physical edits to the implementation prefix only.
MUTATIONS = [
    ("(2 if d == 4 else 1)", "(1 if d == 4 else 1)"),
    ("2 if d >= 3 else 1", "2 if d >= 4 else 1"),
    ("m = k + 4 - d", "m = k + 5 - d"),
    ("n = 5 - d + h", "n = 5 - d - h"),
    ("range(min(m, n) + 1)", "range(min(m, n))"),
    ("r = h + m - rho", "r = h + m + rho"),
    ("if 0 <= r <= 3:", "if 0 <= r <= 4:"),
    ("+ k - 1 + n", "+ k - 1 + n - i"),
    ("(3*e+7) % 2 == 0", "(3*e+7) % 2 == 1"),
    ("meet = b - 3*e", "meet = b - 2*e"),
    ("adj = 4*b - 6*e - 6", "adj = 4*b - 5*e - 6"),
    ("4*3//2 - 4", "4*3//2 - 3"),
    ("product_rank = 2*3 - 1", "product_rank = 2*3 - 2"),
    ("4 - (9-3+1-5)", "4 - (9-2+1-5)"),
    ("max_saturated = 1 + 2", "max_saturated = 1 + 3"),
    ("generic_fiber = 1-1", "generic_fiber = 2-1"),
    ("exceptional_fiber = hom_upper-1", "exceptional_fiber = hom_upper"),
    ("ambient_coeff = n-1", "ambient_coeff = n"),
    ("row_sum = h", "row_sum = 1"),
    ("map0 = (0,1,3)", "map0 = (0,2,3)"),
    ("map1 = (1,2,4)", "map1 = (1,3,4)"),
    ("mu*e*rv", "mu*mu*e*rv"),
    ('"lp":t*lp', '"lp":lp'),
    ("dzrow = -z*lf", "dzrow = -z*z"),
    ("diagprod = (t*B*u*C)", "diagprod = (t*B*u*B)"),
    ("first = C*t", "first = B*t"),
    ("second = unit*t + B*u + C*w", "second = unit*t + B*t + C*w"),
    ("factor = -(B*u+C*w)", "factor = -(B*w+C*w)"),
    ("f = a*(c+t*w)", "f = a*(t+c*w)"),
    ("relation = ((0,1),(delta,0))", "relation = ((1,1),(delta,0))"),
    ("unfrozen = z*(z-a)", "unfrozen = z*z"),
    ("return part0 ^ part1", "return part0 | part1"),
    ("val ^= col", "val |= col"),
]


def mutations(src):
    here = pathlib.Path(__file__).resolve()
    modes = [[],["-O"]]

    def invoke(path, mode):
        return subprocess.run([sys.executable,"-B","-S"]+mode+[str(path)],
                              stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)

    base = [invoke(here,m) for m in modes]
    need(all(v.returncode == 0 for v in base) and base[0].stdout == base[1].stdout, "baseline modes")
    prefix,suffix = src.split("# Mutations are physical",1)
    with tempfile.TemporaryDirectory() as folder:
        for i,(old,new) in enumerate(MUTATIONS):
            need(prefix.count(old) == 1, "mutation anchor "+str((i,old,prefix.count(old))))
            mutant = prefix.replace(old,new)+"# Mutations are physical"+suffix
            compile(mutant,"physical mutant","exec")
            dst = pathlib.Path(folder).joinpath("m%02d.py" % i)
            dst.write_bytes(mutant.encode("ascii"))
            for mode in modes:
                v = invoke(dst,mode)
                need(v.returncode != 0 and b"ValueError:" in v.stderr, "survivor "+str(i))
                need(b"width" not in v.stderr.splitlines()[-1], "hygiene-only kill")
    print("MUTANTS %d/%d killed in each of -B -S and -B -S -O" % (len(MUTATIONS),len(MUTATIONS)))
    print("BASE_STDOUT %d bytes SHA256=%s" % (len(base[0].stdout),digest(base[0].stdout)))


if __name__ == "__main__":
    src = hygiene(pathlib.Path(__file__))
    run()
    if sys.argv[1:] == ["--mutate"]:
        mutations(src)
    elif sys.argv[1:]:
        raise SystemExit("usage: verifier [--mutate]")
