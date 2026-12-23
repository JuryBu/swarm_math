import ast
import itertools
import json
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


O = (0, 0, 0)
I = {O: 1}
X = {(1, 0, 0): 1}
Y = {(0, 1, 0): 1}
Z = {(0, 0, 1): 1}
XYZ = (X, Y, Z)


def add(p, q, scale):
    pool = dict(p)
    for e, c in q.items():
        pool[e] = (pool.get(e, 0) + scale * c) % 5
    return {e: c for e, c in pool.items() if c != 0}


def mul(p, q):
    pool = {}
    for i, c in p.items():
        for j, b in q.items():
            e = tuple(i[k] + j[k] for k in range(3))
            pool[e] = (pool.get(e, 0) + b * c) % 5
    return {e: c for e, c in pool.items() if c}


def power(p, n):
    v = I
    for _ in range(n):
        v = mul(v, p)
    return v


def derivative(p, k):
    ans = {}
    for e, c in p.items():
        b = (c * e[k]) % 5
        if b:
            j = list(e)
            j[k] -= 1
            ans[tuple(j)] = b
    return ans


def minor(p, q, a, b):
    left = mul(derivative(p, a), derivative(q, b))
    right = mul(derivative(p, b), derivative(q, a))
    return add(left, right, -1)


def pull(p, frame):
    ans = {}
    for e, c in p.items():
        v = {O: c}
        for k in range(3):
            v = mul(v, power(frame[k], e[k]))
        ans = add(ans, v, 1)
    return ans


def face(p, w):
    weights = {e: sum(i * j for i, j in zip(e, w)) for e in p}
    n = max(weights.values(), default=-1)
    return n, {e: c for e, c in p.items() if weights[e] == n}


def divide(p, lam):
    q = {}
    rem = {}
    for (i, j, k), value in p.items():
        c = value
        for _ in range(j // 2):
            j -= 2
            q = add(q, {(i, j, k): c}, 1)
            i += 3
            c = (lam * c) % 5
        rem = add(rem, {(i, j, k): c}, 1)
    return q, rem


def frame(sign):
    delta = add(mul(X, Z), power(Y, 2), 1)
    yd = mul(Y, delta)
    zd = mul(Z, delta)
    first = add(add(X, yd, -2 * sign), mul(zd, delta), -1)
    return first, add(Y, zd, sign), Z


def prepared(f, g, h, a, b, c):
    first = add(f, h, b)
    second = add(add(g, mul(h, h), a), h, c)
    return first, second


def independent(a, b):
    return a[0]*b[2] != a[2]*b[0] or a[1]*b[2] != a[2]*b[1] or a[0]*b[1] != a[1]*b[0]


# END CORE


def need(ok, reason):
    if not ok:
        raise CheckError(reason)


def test(g, full):
    plus, times, pw, dx, wedge, ev, top, div, make, prep, rank2 = (g[n] for n in NAMES)
    x, y, z = XYZ
    unit = (1, 1, 1)
    need(plus(X, X, 4) == {} and plus(Y, X, 2) == {(0, 1, 0): 1, (1, 0, 0): 2}, "field addition")
    need(times({(2, 0, 0): 2}, {(0, 1, 1): 3}) == {(2, 1, 1): 1}, "sparse product")
    need(pw(x, 0) == I and pw(y, 2) == {(0, 2, 0): 1}, "natural powers")
    need(dx({(1, 3, 2): 4, (0, 5, 1): 2}, 1) == {(1, 2, 2): 2}, "ordinary derivative")
    need(wedge(x, y, 0, 1) == I and wedge(y, x, 0, 1) == {O: 4}, "alternating determinant")
    need(ev({(0, 1, 1): 3}, (y, z, x)) == {(1, 0, 1): 3}, "coordinate substitution")
    need(top({}, unit) == (-1, {}) and top(plus(x, y, 1), (2, 1, 3)) == (2, x), "weighted leading face")
    need(div({(0, 4, 0): 2}, 2) == ({(0, 2, 0): 2, (3, 0, 0): 4}, {(6, 0, 0): 3}), "monic cusp division")
    ff, gg, zz = make(1)
    need(ff.get((1, 1, 1)) == 3 and ff.get((0, 4, 1)) == 4 and gg.get((1, 0, 2)) == 1 and zz == z, "Nagata signs")
    aa, bb = prep(x, y, z, 2, 3, 4)
    need(aa == {(1, 0, 0): 1, (0, 0, 1): 3} and bb == {(0, 1, 0): 1, (0, 0, 2): 2, (0, 0, 1): 4}, "normalized preliminary pair")
    need(rank2((1, 0, 0), (0, 0, 1)) and rank2((0, 1, 0), (0, 0, 1)) and not rank2((2, 2, 0), (3, 3, 0)), "exponent rank")
    inv = make(-1)
    need(tuple(ev(v, inv) for v in (ff, gg, zz)) == XYZ and tuple(ev(v, (ff, gg, zz)) for v in inv) == XYZ, "both inverses")
    key = plus(times(x, z), pw(y, 2), 1)
    need(ev(key, (ff, gg, zz)) == key, "preserved quadratic")
    wt = (2, 3, 1)
    divisions = 0
    for a, b in itertools.product(range(1, 5) if full else [2], repeat=2):
        l = (b*b*pow(pow(a, 3, 5), 3, 5)) % 5
        curve = plus(pw(y, 2), pw(x, 3), -l)
        source = (plus({}, pw(z, 2), a), plus({}, pw(z, 3), b), I)
        for i, j in itertools.product(range(8 if full else 3), repeat=2):
            h = {(i, j, 0): 2}
            mixed = plus(times(curve, h), {(i + 2, j + 3, 0): 4}, 1)
            for p in (times(curve, h), mixed):
                q, rem = div(p, l)
                need(plus(times(curve, q), rem, 1) == p and all(e[1] < 2 for e in rem), "division with unique remainder")
                need(ev(p, source) == ev(rem, source) and (ev(p, source) == {}) == (rem == {}), "kernel parity")
                divisions += 1
    f = pw(x, 2)
    g0 = plus(plus(pw(x, 3), pw(x, 2), 1), y, 1)
    f0 = (f, g0, z)
    cusp = plus(pw(y, 2), pw(x, 3), -1)
    physical = ev(cusp, f0)
    corrected = plus(cusp, times(x, y), -2)
    need((top(physical, unit)[0], top(ev(corrected, f0), unit)[0]) == (5, 4), "top cancellation without a gap")
    need(wedge(f, g0, 0, 1) == {(1, 0, 0): 2} and wedge(f, physical, 0, 1) == plus({}, times(g0, wedge(f, g0, 0, 1)), 2), "wedge identity")
    need(wedge(x, plus(y, pw(z, 2), 1), 0, 2) == {(0, 0, 1): 2} and not wedge(x, y, 0, 2), "noninvariance")
    count = 0
    for m in (0, 1, 2, 3, 4, 5, 10, 15, 25) if full else (1, 5):
        form = times(pw(cusp, m), times(x, y))
        n = 6*m+5
        need(top(form, wt)[0] == n, "weighted homogeneous order")
        val = ev(form, f0)
        need(top(val, unit)[0] == 5*m+5 and n-5*m+3*m <= top(val, unit)[0], "all-order homogeneous test")
        low = plus(x, y, 2)
        v = ev(plus(form, low, 1), f0)
        need(top(v, unit)[0] == top(val, unit)[0], "strict gap")
        count += 1
    faces = 0
    for w in itertools.product(range(1, 7) if full else (1, 3), repeat=3):
        h, head = top(key, w)
        aa = plus({}, times(z, pw(head, 2)), -1)
        bb = times(z, head)
        need(h == max(w[0]+w[2], 2*w[1]), "quadratic face")
        need(top(ff, w) == (w[2]+2*h, aa) and top(gg, w) == (w[2]+h, bb), "all three weight chambers")
        need(2*(w[2]+2*h) > 3*(w[2]+h), "nonresonance")
        faces += 1
    pairs = ((1, 2), (0, 2), (0, 1))
    targets = (
        {(0, 0, 0): 1, (0, 1, 1): 2}, {(0, 0, 2): 1}, {},
        {(0, 2, 0): 4, (0, 3, 1): 1, (1, 0, 1): 3, (1, 1, 2): 1},
        {O: 1, (0, 1, 1): 3, (0, 2, 2): 3, (1, 0, 3): 3}, {},
        {(0, 5, 1): 3, (1, 1, 0): 2, (1, 2, 1): 4, (1, 3, 2): 1, (2, 0, 2): 4, (2, 1, 3): 3},
        {(0, 2, 0): 1, (0, 3, 1): 3, (0, 4, 2): 4, (1, 0, 1): 2, (1, 1, 2): 3, (1, 2, 3): 3, (2, 0, 4): 4}, I)
    fgz = (ff, gg, zz)
    computed = tuple(wedge(fgz[i], fgz[j], a, b) for i, j in pairs for a, b in pairs)
    need(computed == targets and computed[-1] == I, "nine polynomial minors; unit determinant")
    transverse = 0
    for d in (1, 2, 3, 4) if full else (1,):
        a, b = pw(x, 2*d), plus(pw(x, 3*d), y, 1)
        det = wedge(a, b, 0, 1)
        hd = top(det, unit)[0]+2
        for m in (1, 4, 5, 6, 10, 25) if full else (5,):
            main = times(pw(cusp, m), y)
            n = 6*m+3
            # This lower row has degree close to the virtual maximum and need not satisfy the strict-gap test.
            for lowterm in (pw(x, (n-1)//2), times(pw(cusp, m-1), pw(y, 2)), plus(pw(y, 2*m), x, 2)):
                need(top(lowterm, wt)[0] < n, "virtual lower layer")
                poly = plus(main, lowterm, -1)
                val = ev(poly, (a, b, z))
                need(top(val, unit)[0] >= (n-5*m)*d + m*hd, "transverse arbitrary-order lower bound")
                transverse += 1
    normalizations = 0
    weights = list(itertools.product(range(1, 4), repeat=3)) if full else [unit]
    scalars = list(itertools.product(range(5), repeat=3)) if full else [(1, 2, 3)]
    for f1, f2, f3 in itertools.permutations(fgz):
        for alpha, beta, gamma in scalars:
            aa, bb = prep(f1, f2, f3, alpha, beta, gamma)
            for w in weights:
                n1, fa = top(aa, w)
                if n1 == top(f1, w)[0]:
                    eb = max(top(bb, w)[1])
                    need(rank2(max(fa), eb), "prepared faces independent")
                    normalizations += 1
    return divisions, count, faces, transverse, normalizations


NAMES = ("add", "mul", "power", "derivative", "minor", "pull", "face", "divide", "frame", "prepared", "independent")
CHANGES = {
    "add": ((" + scale * c", " - scale * c"), ("if c != 0", "if c == 0")),
    "mul": (("i[k] + j[k]", "i[k] + 2*j[k]"), (" + b * c", " + b + c")),
    "power": (("v = I", "v = {}"), ("for _ in range(n):", "for _ in range(n+1):")),
    "derivative": (("c * e[k]", "c + e[k]"), ("j[k] -= 1", "j[k] -= 2")),
    "minor": (("derivative(q, b))", "derivative(q, a))"), ("add(left, right, -1)", "add(left, right, 1)")),
    "pull": (("v = {O: c}", "v = {O: 1}"), ("power(frame[k], e[k])", "power(frame[(k+1)%3], e[k])")),
    "face": (("i * j for i, j", "i + j for i, j"), ("default=-1", "default=0")),
    "divide": (("i += 3", "i += 2"), ("lam * c", "lam + c")),
    "prepared": (("add(f, h, b)", "add(f, h, c)"), ("mul(h, h), a", "mul(h, h), b")),
    "independent": (("a[0]*b[2] !=", "a[0]*b[2] =="), ("a[1]*b[2] !=", "a[1]*b[2] ==")),
    "frame": (("-2 * sign", "2 * sign"), ("add(Y, zd, sign)", "add(Y, zd, -sign)")),
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = Path(__file__).read_text(encoding="utf-8").split("# END CORE")[0]
    nodes = [n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef)]
    need(tuple(n.name for n in nodes) == NAMES and set(CHANGES) == set(NAMES), "complete function inventory")
    divisions, orders, faces, transverse, normalizations = test(globals(), True)
    killed = 0
    for node in nodes:
        local = ast.get_source_segment(src, node)
        sites = CHANGES[node.name]
        need(len({x for x, _ in sites}) >= 2, "independent mutation sites")
        for old, new in sites:
            need(old in local and src.count(old) == 1 and old != new, "unique mutation anchor: "+node.name)
            scope = {}
            exec(compile(src.replace(old, new), "<polynomial>", "exec"), scope)
            try:
                test(scope, False)
            except CheckError:
                killed += 1
            else:
                raise CheckError("survived: "+node.name)
    print(json.dumps({"functions": len(nodes), "mutants": killed, "divisions": divisions, "orders": orders, "positive_weights": faces, "exact_minors": 9, "transverse_tests": transverse, "normalizations": normalizations}, sort_keys=True))


if __name__ == "__main__":
    main()
