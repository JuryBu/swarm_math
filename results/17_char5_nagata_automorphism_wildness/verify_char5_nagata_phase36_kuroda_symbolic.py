"""Finite exact F5 polynomial model; not a field-generic proof."""
import sys
from pathlib import Path

class CheckError(Exception):
    pass

def ck(test, name):
    if not test:
        raise CheckError(name)

def poly(items):
    ans = {}
    for key, c in items:
        ans[key] = (ans.get(key, 0) + c) % 5
    return {key: c for key, c in ans.items() if c != 0}

O = (0, 0, 0)
ONE = {O: 1}
V = tuple({tuple(int(j == i) for j in range(3)): 1} for i in range(3))

def plus(p, q):
    return poly(list(p.items()) + list(q.items()))

def scale(a, p):
    return poly((k, a * c) for k, c in p.items())

def times(p, q):
    return poly((tuple(i + j for i, j in zip(k, l)), c * d) for k, c in p.items() for l, d in q.items())

def power(p, n):
    r = ONE
    for _ in range(n):
        r = times(r, p)
    return r

def ev(p, F):
    ans = {}
    for k, c in p.items():
        v = {O: c}
        for i, n in enumerate(k):
            v = times(v, power(F[i], n))
        ans = plus(ans, v)
    return ans

def apply(F, letter):
    i, a, p = letter
    out = list(F)
    out[i] = plus(scale(a, F[i]), ev(p, F))
    return tuple(out)

def execute(F, word):
    for b in word:
        F = apply(F, b)
    return F

def inv(b):
    i, a, p = b
    u = pow(a, 3, 5)
    return i, u, scale(-u, p)

def read(p, i):
    return any(k[i] > 0 for k in p)

def first(word, i):
    for j, (k, a, p) in enumerate(word):
        if k == i:
            return j, "write"
        if read(p, i):
            return j, "read"
    return len(word), "clear"

def pull(a, b):
    return a[0], a[1], ev(a[2], apply(V, inv(b)))

def carry(a, word):
    for b in word:
        a = pull(a, b)
    return a

def back(a, b):
    return b[0], b[1], ev(b[2], apply(V, a))

def merge(a, c):
    return a[0], (c[1] * a[1]) % 5, plus(scale(c[1], a[2]), c[2])

def rank(F):
    return sum(max((sum(k) for k in p), default=0) for p in F)

def profile(F, word):
    vals = [rank(F)]
    for b in word:
        F = apply(F, b)
        vals.append(rank(F))
    return len(word), max(vals), vals.count(max(vals))

def checks():
    x, y, z = V
    xx, zz = power(x, 2), power(z, 2)
    ck(poly([(O, 4), (O, 3)]) == {O: 2}, "combine")
    ck(poly([(O, 2), (O, 3)]) == {}, "zero")
    ck(scale(3, {O: 2}) == ONE, "scale")
    ck(times(x, z) == {(1, 0, 1): 1}, "product")
    ck(xx == {(2, 0, 0): 1} and power(z, 0) == ONE, "power")
    ck(ev(x, (z, x, y)) == z, "evaluation")
    u = (0, 2, zz)
    ck(apply(V, u)[0] == plus(scale(2, x), zz), "update")
    ck(inv(u) == (0, 3, scale(2, zz)), "inverse")
    ck(read(x, 0) and not read(x, 2), "dependence")
    ck(first([(2, 1, {}), (1, 1, x), u], 0) == (1, "read"), "index")
    ck(first([u], 0) == (0, "write"), "active revisit")
    ck(first([], 0) == (0, "clear"), "empty")
    shift = (2, 1, ONE)
    ck(pull(u, shift)[2] == plus(zz, plus(scale(3, z), ONE)), "inverse pull")
    w = (1, 1, x)
    ck(back(u, w)[2] == plus(scale(2, x), zz), "back conjugation")
    ck(merge(u, (0, 3, y))[2] == plus(scale(3, zz), y), "merge")
    ck(rank((times(x, y), zz, z)) == 5, "coordinate degrees")
    ck(profile(V, [u, inv(u)]) == (2, 4, 1), "profile")
    count = 0
    for n in (8, 11, 15):
        for lp, rp in ((0, 0), (0, 3), (3, 0), (4, 6), (13, 11), (25, 20)):
            a = (0, 2, power(z, n))
            # Translation/scaling of z changes the correction that has to cross the read.
            pre = [(2, 2, ONE)] * lp
            post = [(1, 2, z)] * rp
            A = carry(a, pre)
            # Input to the read really contains x; its high part cancels only after substitution.
            b = (1, 3, plus(x, scale(-1, A[2])))
            C = carry(A, post)
            c = inv(C)
            old = [a] + pre + [b] + post + [c]
            new = pre + [back(A, b)] + post + [merge(C, c)]
            ck(first(pre + [b] + post, 0) == (lp, "read"), "least live coefficient")
            ck(not read(A[2], b[0]) and read(b[2], a[0]), "opposite dependency")
            ck(execute(V, old) == execute(V, new), "formal endpoint")
            ck(profile(V, old) == (len(old), n + 2, len(old) - 1), "connected global roof")
            ck(profile(V, new) < profile(V, old), "descent")
            for F in (V, (plus(x, y), z, plus(x, ONE))):
                U = execute(apply(F, a), pre)
                ck(U == apply(execute(F, pre), A), "prefix transport")
                ck(apply(U, b) == apply(apply(execute(F, pre), back(A, b)), A), "crossed site")
            count += 1
    return count

def controls(src):
    # Split every anchor so each physical mutation touches exactly one production expression.
    table = [
        ("ans.get(key, 0) " + "+ c", "ans.get(key, 0) - c"),
        ("in ans.items() if c " + "!= 0", "in ans.items() if c == 0"),
        ("(k, a " + "* c)", "(k, a + c)"),
        ("tuple(i " + "+ j for i, j", "tuple(i for i, j"),
        ("for _ in range(" + "n):", "for _ in range(n + 1):"),
        ("power(F[" + "i], n)", "power(F[(i + 1) % 3], n)"),
        ("plus(scale(a, " + "F[i]), ev", "plus(scale(1, F[i]), ev"),
        ("pow(a, " + "3, 5)", "pow(a, 2, 5)"),
        ("any(k[i] " + "> 0", "any(k[i] == 0"),
        ('return j, ' + '"read"', 'return j + 1, "read"'),
        ('return j, ' + '"write"', 'return j, "clear"'),
        ("apply(V, " + "inv(b)))", "apply(V, b))"),
        ("ev(b[2], " + "apply(V, a))", "ev(b[2], apply(V, inv(a)))"),
        ("plus(scale(c[1], " + "a[2]), c[2])", "plus(scale(1, a[2]), c[2])"),
        ("sum(max((sum(" + "k)", "sum(max((max(k)"),
        ("vals.count(" + "max(vals))", "vals.count(min(vals))"),
    ]
    for old, new in table:
        # Only the production half is rewritten; the independent specifications stay fixed.
        body, tail = src.split("def " + "checks():", 1)
        ck(body.count(old) == 1, "mutation anchor")
        ns = {"__name__": "coupled_model_mutant"}
        exec(compile(body.replace(old, new) + "def checks():" + tail, "<coupled-model>", "exec"), ns)
        try:
            ns["checks"]()
        except ns["CheckError"]:
            continue
        raise CheckError("surviving mutation: " + old)
    return len(table)

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    ck(sys.version_info[:2] >= (3, 9), "Python 3.9+")
    n = checks()
    m = controls(Path(__file__).read_text(encoding="utf-8"))
    print("coupled_roofs={} exact_mutants={} maximum_interior=46".format(n, m))

if __name__ == "__main__":
    main()
