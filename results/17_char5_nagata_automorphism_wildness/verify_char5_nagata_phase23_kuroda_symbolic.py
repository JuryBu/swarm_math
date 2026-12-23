import ast
import itertools
import json
import math
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


O = (0, 0, 0)
XYZ = tuple({tuple(int(i == j) for i in range(3)): 1} for j in range(3))


def add(a, b, k):
    ans = dict(a)
    for key, val in b.items():
        ans[key] = (ans.get(key, 0) + k * val) % 5
    return {key: val for key, val in ans.items() if val}


def product(a, b):
    ans = {}
    for i, c in a.items():
        for j, d in b.items():
            e = tuple(v + w for v, w in zip(i, j))
            ans[e] = (ans.get(e, 0) + c * d) % 5
    return {e: c for e, c in ans.items() if c}


def power(p, n):
    val = {O: 1}
    for _ in range(n):
        val = product(val, p)
    return val


def pull(p, t):
    ans = {}
    for e, c in p.items():
        term = {O: c}
        for i, n in enumerate(e):
            term = product(term, power(t[i], n))
        ans = add(ans, term, 1)
    return ans


def shear(f, inv, a, q):
    g = list(f)
    g[a] = add(f[a], pull(q, f), 1)
    coords = list(XYZ)
    coords[a] = add(coords[a], q, -1)
    return tuple(g), tuple(pull(v, coords) for v in inv)


def reconstruct(f, inv, axes, target):
    for a in axes:
        src = pull(target[a], inv)
        q = {key: v for key, v in src.items() if key[a] == 0}
        f, inv = shear(f, inv, a, q)
    return f, inv


def divide(row, lam):
    carry = 0
    tail = []
    for c in reversed(row):
        tail.append(carry)
        carry = (c + lam * carry) % 5
    return carry, list(reversed(tail[1:]))


def chart(row, lam, a, b):
    c = pow(lam, 3, 5)
    result = {}
    size = len(row) - 1
    for j, v in enumerate(row):
        exponent = a + b + 3 * (size - j) + 2 * j
        for i in range(exponent + 1):
            value = v * math.comb(exponent, i) * pow(c, exponent - i, 5)
            result[i] = (result.get(i, 0) + value) % 5
    return {i: x for i, x in result.items() if x}


def degree(p, w):
    return max((sum(i * j for i, j in zip(k, w)) for k in p), default=0)


def partial(p, a):
    out = {}
    for i, c in p.items():
        if i[a] % 5:
            j = list(i)
            j[a] -= 1
            out[tuple(j)] = (c * i[a]) % 5
    return out


def chart_eval(row, a, b, low):
    y, t, z = XYZ
    f = add(power(t, 2), y, 1)
    h = product(t, f)
    entries = dict(low)
    for j, c in enumerate(row):
        key = (a + 3 * (len(row) - 1 - j), b + 2 * j, 0)
        entries[key] = c
    return pull(entries, (f, h, z))


def replay_hidden(f, back, a, b, anchor, goal):
    intermediate = list(f)
    intermediate[a] = anchor
    h, inv = reconstruct(f, back, (a,), intermediate)
    return reconstruct(h, inv, (b, a), goal)


# END CORE
def require(cond, msg):
    if not cond:
        raise CheckError(msg)


def test(g, full):
    plus, times, pw, ev, sh, recon, div, ch, deg = [g[k] for k in NAMES[:9]]
    x, y, z = XYZ
    require(plus(x, x, 4) == {} and plus({}, y, 3) == {(0, 1, 0): 3}, "signed addition")
    require(times(plus(x, y, 1), plus(x, y, -1)) == {(2, 0, 0): 1, (0, 2, 0): 4}, "convolution")
    require(pw(plus(x, y, 1), 5) == {(5, 0, 0): 1, (0, 5, 0): 1} and pw(z, 0) == {O: 1}, "fifth layer")
    require(ev(plus(x, y, 2), (z, x, y)) == {(0, 0, 1): 1, (1, 0, 0): 2}, "substitution")
    require(deg(plus(x, pw(z, 3), 1), (8, 2, 3)) == 9 and deg({}, (1, 1, 1)) == 0, "rank")
    require(div([1, 2, 3], 2) == (2, [3, 3]), "synthetic division")
    require(ch([1, 0], 2, 0, 0) == {0: 2, 1: 2, 2: 4, 3: 1}, "chart translation")
    rows = 0
    for lam in (range(1, 5) if full else [2]):
        for n in (range(1, 5) if full else [3]):
            for row in itertools.product(range(5), repeat=n):
                if not any(row):
                    continue
                a, b = (sum(row) % 3, n % 2)
                m = 0
                t = list(row)
                while t:
                    r, t = div(t, lam)
                    if r:
                        break
                    m += 1
                result = ch(row, lam, a, b)
                require(bool(result) and m == min(result), "exact cusp order")
                rows += 1
    for m in (5, 10, 25):
        row = [math.comb(m, j) * (-2) ** (m-j) % 5 for j in range(m+1)]
        result = ch(row, 2, 2, 1)
        require(bool(result) and min(result) == m, "inseparable order")
    family = 0
    for abc in itertools.permutations(range(3)):
        a, b, c = abc
        for k in (range(1, 5) if full else [2]):
            f, inv = sh(XYZ, XYZ, b, pw(XYZ[a], 6))
            u, ui = sh(f, inv, a, plus({}, pw(XYZ[c], 2), k))
            q = plus({}, pw(plus(XYZ[a], pw(XYZ[c], 2), -k), 6), -1)
            t, ti = sh(u, ui, b, q)
            expect = list(XYZ)
            expect[a] = plus(XYZ[a], pw(XYZ[c], 2), k)
            require(t == tuple(expect), "cross cancellation")
            require(tuple(sum(deg(v, (1, 1, 1)) for v in s) for s in (f, u, t)) == (8, 9, 4), "nonmonotone pair")
            hp, hi = recon(f, inv, (a, b), t)
            require(hp == t and hi == ti and tuple(ev(v, hi) for v in hp) == XYZ, "endpoint reconstruction")
            target, target_back = sh(t, ti, c, plus(XYZ[a], XYZ[b], 1))
            v, vb = recon(f, inv, abc, target)
            require(v == target and vb == target_back, "three coordinates")
            require(recon(f, inv, (b,), t)[0] != t, "unreachable one-axis target")
            for i in range(3):
                require(ev(target[i], target_back) == XYZ[i] and ev(target_back[i], target) == XYZ[i], "two-sided inverse")
            family += 1
    deriv, actual, repeat = (g[n] for n in NAMES[9:])
    require(deriv({(5, 0, 0): 2, (2, 3, 0): 4}, 0) == {(1, 3, 0): 3}, "formal derivative")
    require(deriv(y, 0) == {} and deriv(x, 0) == {O: 1}, "partial directions")
    f = plus(pw(y, 2), x, 1)
    h = times(y, f)
    det = plus(times(deriv(f, 0), deriv(h, 1)), times(deriv(f, 1), deriv(h, 0)), -1)
    require(det == f and deg(det, (1, 1, 1)) + 2 == 4, "actual two-form degree")
    example = [(0, 1, [1, 2, 3]), (1, 1, [4, 1]), (0, 2, [1, 3, 1])]
    if full:
        example.extend((1, 0, r) for r in itertools.product(range(5), repeat=3) if any(r))
    for m in (5, 10, 25):
        example.append((0, 0, [math.comb(m, j) * (-1)**(m-j) % 5 for j in range(m+1)]))
    for a, b, row in example:
        n = 2*a+3*b+6*(len(row)-1)
        residue = ch(row, 1, a, b)
        m = min(residue)
        low = {(0, 0, 0): 3, (1, 0, 0): 2, (0, 1, 0): 4}
        pol = actual(row, a, b, low)
        require(pol.get((m, n-2*m, 0), 0) == residue[m], "physical chart entry")
        require(all(pol.get((j, n-2*j, 0), 0) == 0 for j in range(m)), "vanishing chart prefix")
        require(pol.get(O) == 3, "retained lower layers")
        for v, d in ((1, 1), (3, 2), (2, 3)):
            wedge = deg(det, (v, d, 1))+v+d
            require(wedge == 3*d+v and n*d+m*wedge <= deg(pol, (v, d, 1))+5*m*d, "physical degree")
    aba = 0
    for a, b, c in itertools.permutations(range(3)):
        for k in (range(1, 5) if full else [2]):
            first, undo = sh(XYZ, XYZ, a, plus({}, pw(XYZ[b], 2), k))
            mid, undo2 = sh(first, undo, b, plus(XYZ[c], XYZ[a], 1))
            target, undo3 = sh(mid, undo2, a, pw(XYZ[b], 2))
            rr, rb = repeat(XYZ, XYZ, a, b, first[a], target)
            require(rr == target and rb == undo3 and tuple(ev(p, rb) for p in rr) == XYZ, "ABA symmetric inverse")
            require(recon(XYZ, XYZ, (a, b), target)[0] != target and recon(XYZ, XYZ, (b, a), target)[0] != target, "genuine three-letter word")
            require(repeat(XYZ, XYZ, a, b, XYZ[a], target)[0] != target, "final coordinate cannot replace hidden state")
            aba += 1
    return rows, family, len(example), aba


NAMES = ("add", "product", "power", "pull", "shear", "reconstruct", "divide", "chart", "degree", "partial", "chart_eval", "replay_hidden")
CHANGES = {
    "add": [(" + k * val", " - k * val"), ("if val}", "if not val}")],
    "product": [("v + w for", "v + 2*w for"), (" + c * d", " + c + d")],
    "power": [("val = {O: 1}", "val = {O: 2}"), ("range(n):", "range(n+1):")],
    "pull": [("term = {O: c}", "term = {O: 1}"), ("power(t[i], n)", "power(t[(i+1)%3], n)")],
    "shear": [("pull(q, f), 1", "pull(q, f), -1"), ("coords[a], q, -1", "coords[a], q, 1")],
    "reconstruct": [("target[a], inv", "target[a], f"), ("if key[a] == 0", "if key[a] != 0")],
    "divide": [("c + lam * carry", "c - lam * carry"), ("reversed(tail[1:])", "reversed(tail[:-1])")],
    "chart": [("a + b + 3 *", "a + b + 2 *"), ("pow(lam, 3, 5)", "pow(lam, 2, 5)")],
    "partial": [("j[a] -= 1", "j[a] -= 2"), ("(c * i[a]) % 5", "(c + i[a]) % 5")],
    "chart_eval": [("b + 2 * j, 0", "b + j, 0"), ("entries = dict(low)", "entries = {}")],
    "replay_hidden": [("intermediate[a] = anchor", "intermediate[b] = anchor"), ("(b, a), goal", "(a, b), goal")],
    "degree": [("sum(i * j for", "sum(i + j for"), ("default=0", "default=1")],
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = Path(__file__).read_text(encoding="utf-8", errors="replace").split("# END CORE")[0]
    names = [n.name for n in ast.parse(src).body if isinstance(n, ast.FunctionDef)]
    require(tuple(names) == NAMES and set(CHANGES) == set(names), "production coverage")
    rows, routes, physical, aba = test(globals(), True)
    mutants = 0
    for name in names:
        node = next(n for n in ast.parse(src).body if isinstance(n, ast.FunctionDef) and n.name == name)
        local = ast.get_source_segment(src, node)
        for before, after in CHANGES[name]:
            require(src.count(before) == 1 and before in local and before != after, "unique site " + name)
            scope = {}
            exec(compile(src.replace(before, after), "<model>", "exec"), scope)
            try:
                test(scope, False)
            except CheckError:
                mutants += 1
            else:
                raise CheckError("survived: " + name)
    print(json.dumps({"functions": len(names), "mutants": mutants, "weighted_faces": rows, "axis_paths": routes, "actual_faces": physical, "irreducible_ABA": aba}, sort_keys=True))


if __name__ == "__main__":
    main()

