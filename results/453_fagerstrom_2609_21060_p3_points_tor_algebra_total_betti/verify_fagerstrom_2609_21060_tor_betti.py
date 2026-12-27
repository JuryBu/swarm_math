"""Independent exact verifier for Fagerstrom 2609.21060v1 Question 5.3."""
import itertools
import sys
from fractions import Fraction as F
from collections import Counter
from math import comb, factorial
from itertools import combinations, product
from pathlib import Path
import ast
import tempfile
import subprocess

sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))


def demand(ok, msg):
    if not ok:
        raise ValueError(msg)


def ax(a, b, c):
    for i, x in b.items():
        a[i] = a.get(i, 0) + c * x
        if not a[i]:
            del a[i]


def sc(a, x):
    return {i: y * x for i, y in a.items() if y * x}


class Space:
    def __init__(self):
        self.d = {}

    def reduce(self, v, rep=None):
        for i in sorted(self.d):
            if i in v:
                u, w = self.d[i]
                c = -v[i]
                ax(v, u, c)
                if rep is not None:
                    ax(rep, w, c)

    def add(self, v, rep=None):
        v = dict(v)
        w = dict(rep or {})
        self.reduce(v, w)
        if v:
            i = min(v)
            c = F(1, v[i])
            self.d[i] = (sc(v, c), sc(w, c))
            return None
        return w


def degs(d):
    return [(a, b, d - a - b) for a in range(d + 1) for b in range(d - a + 1)]


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def pop(m):
    return bin(m).count("1")


zero = (0, 0, 0)
unit=[(1,0,0),(0,1,0),(0,0,1)]


def shell(k):
    return list(itertools.chain.from_iterable(degs(j) for j in range(k + 1)))


def alg(pts):
    s = Space()
    base = []
    vals = {}
    dims = []
    for d in range(5):
        for a in degs(d):
            v = {i: val for i, p in enumerate(pts) if (val := p[0]**a[0] * p[1]**a[1] * p[2]**a[2])}
            w = s.add(v, {a: 1})
            if w is None:
                base.append(a)
                vals[a] = {a: 1}
            else:
                vals[a] = {b: -c for b, c in w.items() if b != a and sum(b)==d}
        dims.append(len(base))
    return base, vals, dims


def calc(base, vals, full=False):
    def mult(a, b):
        return vals.get(add(a, b), {})

    def diff(u):
        a, m = u
        v = {}
        for j in range(3):
            if (m >> j) & 1:
                n = m ^ (1 << j)
                t=(-1)**pop(m% (1<<j))
                for b, c in mult(a, unit[j]).items():
                    v[b, n] = t * c
        return v

    def mul(u, v):
        w = {}
        for (a, m), c in u.items():
            for (b, n), d in v.items():
                if m&n:continue
                t=(-1)**sum(pop(n% (1<<j)) for j in range(3) if (m>>j)&1)
                ax(w, {(e, m | n): h for e,h in mult(a,b).items()}, c * d * t)
        return w

    C = [[(a, m) for m in range(8) if pop(m) == i for a in base] for i in range(4)]
    for group in C:
        for u in group:
            w = {}
            for t, n in diff(u).items():
                ax(w, diff(t), n)
            demand(not w, "Koszul differential squared")
    B = [Space() for _ in range(5)]
    Z = [[] for _ in range(4)]
    for i in range(4):
        for u in C[i]:
            w = B[i - 1].add(diff(u), {u: 1})
            if w:
                Z[i].append(w)
    H = []
    hdata = []
    test = []
    for i in range(4):
        # Discard preimage labels on boundaries and extend by cycles.
        S = Space()
        for v, _ in B[i].d.values():
            S.add(v)
        h = []
        for z in Z[i]:
            if S.add(z, {len(h): 1}) is None:
                h.append(z)
        H.append(h)
        hdata.append(tuple(sorted(Counter(sum(next(iter(z))[0]) + i for z in h).items())))
        test.append(S)
    pqr = []
    products = []
    dual = Space()
    for i, j in [(1, 1), (1, 2)]:
        span = Space()
        ps = {}
        for u, z in enumerate(H[j]):
            dv = {}
            for v, y in enumerate(H[i]):
                w = mul(y, z)
                r = {}
                test[i + j].reduce(w, r)
                demand(not w, "product reduction")
                a = sc(r, -1)
                if a:
                    ps[v, u] = a
                span.add(a)
                ax(dv, {(v, k): b for k, b in a.items()}, 1)
            if j==2:dual.add(dv)
        pqr.append(len(span.d))
        products.append(ps)
    pqr.append(len(dual.d))
    for (i, j), w in products[0].items():
        demand(products[0].get((j, i), {}) == sc(w, -1), "odd anticommutativity")
    if full:
        return hdata, pqr, H, products
    return tuple(hdata), tuple(pqr)


PENS = [
    "xx-zz,yy-zz", "yz,xx-zz", "xy,zz", "xy,xz-yy",
    "xx,xz-yy", "xy,xz", "xx,xy", "xx,yy",
]
NETS = [
    "xy,xx+yz,yy+xz", "zz,xx-yz,yy-xz", "xx+yz,xy,xz", "xx+yz,xy,zz",
    "xx+yz,yy,zz", "xy,yz,xz", "xx,yz+zz,xy", "xz,xx+zz,yz",
    "xx,yy,zz", "xy,xz,zz", "yy,zz,xy", "xx+yz,xy,yy",
    "xx,yy,xy", "xx,xy,xz",
]


def quad(s):
    out = {}
    for t in s.replace("-", "+-").split("+"):
        if not t:
            continue
        val = -1 if t.startswith("-") else 1
        out[tuple(t.count(x) for x in "xyz")] = val
    return out


def normal(spec, dual):
    mon = degs(2)
    vec = list(map(quad, spec.split(",")))
    L = Space()
    for v in vec:
        L.add(v)
    if dual:
        R = Space()
        K = Space()
        for a in mon:
            f = 1
            for j in a:
                f *= factorial(j)
            w = R.add({j: f * v[a] for j, v in enumerate(vec) if a in v}, {a: 1})
            if w:
                K.add(w)
        L = K
    rem = {a: {a: 1} for a in mon}
    for w in rem.values():
        L.reduce(w)
    base = shell(1) + [x for x in mon if x not in L.d]
    vals = {a: {a: 1} for a in shell(1)}
    vals.update(rem)
    return base, vals


# Taylor incidence matrices with multidegree shifts. Entries are scalars
# multiplying the unique possible monomial for a given pair of shifts.
def le(a, b):
    return all(x <= y for x, y in zip(a, b))


def gens(D):
    border = {add(a, e) for a in D for e in unit} - set(D)
    return sorted(a for a in border if not any(a != b and le(b, a) for b in border))


def resolution(D):
    G = gens(D)
    deg = {}
    bd = {}
    cols = {}
    for m in range(1 << len(G)):
        ix = [j for j in range(len(G)) if m & (1 << j)]
        deg[m] = tuple(max([0] + [G[j][k] for j in ix]) for k in range(3))
        bd[m] = {m^(1<<j):(-1)**h for h, j in enumerate(ix)}
        cols[m] = pop(m)
    start = len(bd)
    while True:
        piv = next(
            ((m, t, c) for m, col in bd.items() for t,c in col.items() if deg[t]==deg[m]),
            None,
        )
        if piv is None:
            break
        m, t, c = piv
        for n in list(bd):
            if n in (m, t):
                continue
            if t in bd[n]:
                ax(bd[n], bd[m], -F(bd[n][t],c))
            bd[n].pop(m, None)
        del bd[t], bd[m]
    for n, col in bd.items():
        w = {}
        for t, c in col.items():
            ok = cols[n] == cols[t] + 1 and le(deg[t], deg[n]) and deg[t] != deg[n]
            demand(ok, "minimal graded differential")
            ax(w, bd[t], c)
        demand(not w, "Taylor differential squared")
    hist = tuple(
        tuple(sorted(Counter(sum(deg[n]) for n in bd if cols[n] == i).items()))
        for i in range(4)
    )
    demand(max(cols[n] for n in bd) == 3, "projective dimension")
    cap = [max(a[k] for a in G) for k in range(3)]
    strands = 0
    for a in product(*[range(x + 1) for x in cap]):
        inc = [n for n in bd if le(deg[n],a)]; spaces = [Space() for _ in range(5)]
        for n in inc:
            spaces[cols[n]].add(bd[n])
        for i in range(4):
            dim = sum(cols[n] == i for n in inc)
            h=dim-len(spaces[i].d)-len(spaces[i+1].d)
            demand(h == int(i==0 and a in D), "multigraded strand exactness")
        strands += 1
    return hist, strands, (start - len(bd)) // 2


D8=[a for a in shell(2) if a not in [(2,0,0),(0,2,0)]]
D14=shell(2)+[(2,1,0),(0,2,1),(1,0,2),(1,1,1)]
HS8=(((0,1),),((2,2),(3,4)),((4,9),),((5,4),))
HS14=(((0,1),),((3,6),),((4,3),(5,6)),((6,4),))


def witness(D, expect, ranks):
    s = len(D)
    demand(len(set(D)) == s and all(min(a) >= 0 for a in D), "distinct nonnegative triples")
    demand(all(t in D for a in D for t in product(*[range(x + 1) for x in a])), "order ideal")
    base, vals, ds = alg(D)
    demand(ds == [min(s,comb(j+3,3)) for j in range(5)], "point evaluation ranks")
    demand(set(base) == set(D), "coordinate basis")
    for a, v in vals.items():
        demand(v == ({a: 1} if a in D else {}), "Artinian monomial reduction")
    # Newton border equations must vanish on every advertised point.
    for g in gens(D):
        for p in D:
            h = 1
            for i in range(3):
                for j in range(g[i]):h*=p[i]-j
            demand(h == 0, "Newton equation on point")
    b, r, H, prods = calc(base, vals, True)
    demand(tuple(b) == expect and tuple(r) == ranks, "witness Koszul invariants")
    if s == 8:
        demand(prods[0] == {(3,0):{3:-1},(0,3):{3:1}} and prods[1] == {}, "witness mult table")
    else:
        demand(prods == [{}, {}], "witness zero table")
    res, n, c = resolution(D)
    demand(res == expect, "Taylor vs Koszul Betti")
    print(
        "points", s, "Hilbert", ds, "Betti", tuple(b),
        "pqr", ranks, "strands", n, "unit-cancellations", c,
    )


def check():
    witness(D8,HS8,(1,0,0))
    witness(D14,HS14,(0,0,0))
    # Orbit labels complemented by source ranks; see manuscript row key.
    families = [
        (["xx", "xx+yy", "xx+yy+zz"], True, "ABG"),
        (PENS,True, "CCBCBCAA"),
        (NETS,False, "TTDTTADDTADAAA"),
        (PENS,False, "EEEEEAAE"),
    ]
    # A has zero products but more than one possible vector-space format.
    codes = {
        "A": (0, 0, 0), "B": (1, 1, 2), "G": (0, 1, 5),
        "C": (3, 2, 2), "D": (2, 1, 1), "E": (1, 0, 0), "T": (3, 0, 0),
    }
    rows = [
        "68 56 55",
        "45 45 56 45 56 45 68 68",
        "46 46 57 46 46 68 57 57 46 68 57 68 68 7:10",
        "69 69 69 69 69 7:10 7:10 69",
    ]
    num = 0
    maps = {}
    for k, (specs, dual, labels) in enumerate(families):
        demand(len(specs) == len(labels) == len(rows[k].split()), "normal form count")
        for spec, label, dims in zip(specs, labels, rows[k].split()):
            base, vals = normal(spec, dual)
            demand(len(base) == 5+k,"normal form Hilbert function")
            b, r = calc(base, vals)
            total = tuple(sum(n for j, n in h) for h in b)
            pair = tuple(map(int, dims.split(":") if ":" in dims else dims))
            demand(total == (1, pair[0], pair[1], 1 + pair[1] - pair[0]), "normal form format")
            demand(r == codes[label], "normal form product ranks")
            key = (5 + k, total)
            demand(maps.setdefault(key, label) == label, "fixed cardinality uniqueness")
            num += 1
    demand(num == 33, "orbit coverage")
    print(
        "quadratic normal forms", num, "fixed-size formats", len(maps),
        "continuous family: see uniform proof",
    )


# Each edit changes the saved source, not an in-memory switch. Writing a copy
# then invoking a fresh interpreter also verifies that checks survive -O.
EDITS = [
    ("D8=[a for a in shell(2)", "D8=[a for a in shell(1)"),
    ("[(2,0,0),(0,2,0)]]", "[(2,0,0),(0,0,1)]]"),
    ("D14=shell(2)+[(2,1,0)", "D14=shell(2)+[(1,1,0)"),
    ("(1,0,2),(1,1,1)]", "(1,0,2),(0,0,4)]"),
    ("range(g[i]):h*=p[i]-j", "range(g[i]):h*=p[i]+j"),
    ("min(s,comb(j+3,3))", "min(s,comb(j+2,2))"),
    ("p[2]**a[2]", "p[2]**a[1]"),
    ("and sum(b)==d", "and sum(b)<d"),
    ("unit=[(1,0,0),(0,1,0),(0,0,1)]", "unit=[(1,0,0),(0,1,0),(1,0,0)]"),
    ("t=(-1)**pop(m% (1<<j))", "t=1"),
    ("for e,h in mult(a,b).items()", "for e,h in mult(a,zero).items()"),
    ("t=(-1)**sum(pop(n%", "t=(+1)**sum(pop(n%"),
    ("if m&n:continue", "if not (m&n):continue"),
    ("if j==2:dual.add(dv)", "if j==1:dual.add(dv)"),
    ("pqr.append(len(span.d))", "pqr.append(len(ps))"),
    ("t,c in col.items() if deg[t]==deg[m]", "t,c in col.items() if False"),
    ("m^(1<<j):(-1)**h", "m^(1<<j):1"),
    ("-F(bd[n][t],c)", "+F(bd[n][t],c)"),
    ("le(deg[n],a)]; spaces", "le(a,deg[n])]; spaces"),
    ("h=dim-len(spaces[i].d)-len(spaces[i+1].d)", "h=dim-len(spaces[i].d)"),
    ("int(i==0 and a in D)", "int(i==0)"),
    ("((2,2),(3,4)),((4,9),)", "((2,3),(3,3)),((4,9),)"),
    ("HS14=(((0,1),),((3,6),)", "HS14=(((0,1),),((3,7),)"),
    ("witness(D8,HS8,(1,0,0))", "witness(D8,HS8,(0,0,0))"),
    ("witness(D14,HS14,(0,0,0))", "witness(D14,HS14,(1,0,0))"),
    ("{(3,0):{3:-1},(0,3):{3:1}}", "{(3,0):{3:1},(0,3):{3:-1}}"),
    ("(PENS,True,", "(PENS,False,"),
    ("(NETS,False,", "(NETS,True,"),
    ('"EEEEEAAE"', '"EEEEEAEE"'),
    ('"CCBCBCAA"', '"CCCCBCAA"'),
    ('5+k,"normal form Hilbert function"', '6+k,"normal form Hilbert function"'),
    ("3:-1},(0,3):{3:1}", "3:-1},(0,3):{2:1}"),
]


def mutate():
    src = Path(__file__).read_bytes()
    demand(all(x < 128 for x in src) and b"\r" not in src, "ASCII LF")
    tree = ast.parse(src)
    bad_ast = any(
        isinstance(x, (ast.Div, ast.Assert))
        or (isinstance(x, ast.Constant) and isinstance(x.value, float))
        for x in ast.walk(tree)
    )
    demand(not bad_ast, "syntax constraints")
    code, tests = src.decode("ascii").split("# Each edit changes", 1)

    def run(path, opt):
        args = [sys.executable, "-B", "-S"] + (["-O"] if opt else []) + [str(path), "--check"]
        return subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)

    with tempfile.TemporaryDirectory() as d:
        path = Path(d).joinpath("case.py")
        path.write_bytes(src)
        good = [run(path, j) for j in (False, True)]
        ok_good = all(x.returncode == 0 and not x.stderr for x in good)
        demand(ok_good and good[0].stdout == good[1].stdout, "clean dual modes")
        for i, (old, new) in enumerate(EDITS):
            demand(code.count(old) == 1, "mutation anchor " + str(i + 1))
            mut_src = (code.replace(old, new) + "# Each edit changes" + tests).encode("ascii")
            path.write_bytes(mut_src)
            outs = [run(path, j) for j in (False, True)]
            ok_kill = all(
                x.returncode != 0
                and b"Traceback" in x.stderr
                and b"SyntaxError" not in x.stderr
                and b"IndentationError" not in x.stderr
                for x in outs
            )
            demand(ok_kill, "survivor or syntax " + str(i + 1))
            demand(
                (outs[0].stdout, outs[0].stderr) == (outs[1].stdout, outs[1].stderr),
                "mutation mode divergence " + str(i + 1),
            )
    print("physical semantic edits killed in both modes:", len(EDITS))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:] == ["--check"]:
        check()
    elif not sys.argv[1:]:
        check()
        mutate()
    else:
        raise SystemExit("use --check or --mutate")
