"""Blind referee: exact algebra and term-function checks. No input data or third-party modules."""
import ast
import itertools
import math
import os
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def need(ok, reason):
    if not ok:
        raise Failed(reason)


class Alg:
    def __init__(self, rows, swap, unit=0):
        self.rows = rows
        self.inv = swap
        self.e = unit
        self.U = tuple(range(len(rows)))

    def m(self, x, y):
        return self.rows[x][y]

    def s(self, x):
        return self.inv[x]


# Figure 2 (e,a,b), prime_e fixes e. In C: a=true; b=false.
C = Alg(((0, 1, 2), (1, 1, 2), (2, 2, 2)), (0, 2, 1))
L = Alg(((0, 1, 2), (1, 1, 1), (2, 2, 2)), (0, 2, 1))
R = Alg(((0, 1, 2), (1, 1, 2), (2, 1, 2)), (0, 2, 1))
LZ = Alg(((0, 0), (1, 1)), (0, 1))
RZ = Alg(((0, 1), (0, 1)), (0, 1))
BA = Alg(((0, 0), (0, 1)), (1, 0), 1)
Q = Alg(((0, 1), (1, 1)), (0, 1))
GEN = {"C": C, "L": L, "R": R}
E = "e"


def M(a, b):
    return ("m", a, b)


def I(a):
    return ("i", a)


def J(a, b):
    return I(M(I(a), I(b)))


def D(a):
    return J(a, I(a))


def P(a, b):
    return J(a, M(I(D(b)), I(D(a))))


def blocks(kind):
    x, y, w = "xyw"
    out = [(M(M(x, y), w), M(x, M(y, w))), (M(x, x), x), (I(I(x)), x)]
    if kind != "C":
        out.append((I(M(x, y)), M(I(x), I(y))))
        if kind == "L":
            out.append((M(M(x, y), I(x)), M(x, y)))
        else:
            out.append((M(I(x), M(y, x)), M(y, x)))
        return out
    out += [(M(x, y), M(y, x)), (D(E), E), (D(I(x)), D(x))]
    out += [(D(M(x, y)), M(D(x), D(y))), (D(D(x)), D(x))]
    out += [(D(P(x, y)), M(D(x), D(y))), (P(x, D(x)), x)]
    z = M(M(D(x), D(y)), D(w))
    X, Y, W = [P(v, z) for v in (x, y, w)]
    out += [(M(X, J(X, Y)), X), (M(X, J(Y, W)), J(M(X, Y), M(X, W)))]
    h = M(D(x), D(w))
    out += [(P(E, D(w)), I(D(w))), (M(P(x, h), P(I(x), h)), I(h))]
    N = J(P(I(x), z), P(I(y), z))
    out += [(P(M(x, y), z), M(J(X, Y), I(N))), (P(I(M(x, y)), z), N)]
    return out


def names(t):
    if isinstance(t, str):
        return set() if t == E else {t}
    return set.union(*(names(a) for a in t[1:]))


def evaluator(a, env):
    @lru_cache(None)
    def go(t):
        if isinstance(t, str):
            return a.e if t == E else env[t]
        return a.s(go(t[1])) if t[0] == "i" else a.m(go(t[1]), go(t[2]))
    return go


def populations(a, pair):
    xx = sorted(names(pair[0]) | names(pair[1]))
    out = Counter()
    for val in itertools.product(a.U, repeat=len(xx)):
        go = evaluator(a, dict(zip(xx, val)))
        out[(go(pair[0]), go(pair[1]))] += 1
    return out, len(xx)


# Each block has a FRESH variable alphabet. Compress all full joint assignments with multiplicities.
# States are ordered pairs. Merging equal prefixes is exact even on a nonassociative magma.
def judge(a, kind):
    states = Counter({(a.s(a.e), a.s(a.e)): 1})
    total_vars = 0
    singles = []
    for pair in blocks(kind):
        outcomes, n = populations(a, pair)
        singles.append(all(x == y for x, y in outcomes))
        total_vars += n
        after = Counter()
        for (l, r), v in states.items():
            for (x, y), w in outcomes.items():
                after[(a.m(l, x), a.m(r, y))] += v * w
        states = after
    fin = Counter()
    for (l, r), v in states.items():
        fin[(a.m(l, a.s(a.e)), a.m(r, a.s(a.e)))] += v
    need(sum(fin.values()) == len(a.U) ** total_vars, "packed multiplicities")
    bad = sum(cnt for (l, r), cnt in fin.items() if l != r)
    first = [all(a.m(a.e, x) == x for x in a.U), all(a.m(x, a.e) == x for x in a.U), a.s(a.e) == a.e]
    return first + [bad == 0], singles, total_vars, bad


def monoids():
    for k, g in GEN.items():
        tests, singles, n, bad = judge(g, k)
        need(len(singles) == (16 if k == "C" else 5), "block count")
        need(all(tests + singles), "generator identities " + k)
        print("basis", k, len(singles), "independent variables", n, "packed assignments", 3 ** n)
        opposite = L if k in ("C", "R") else R
        falses = []
        for j, a in enumerate((LZ, RZ, BA, opposite)):
            tests, _, _, bad = judge(a, k)
            need(tests == [i != j for i in range(4)], "drop-one " + k + str(j))
            falses.append(bad)
        print("independence", k, "4/4; packed mismatches in final witness", falses[-1])
        tests, singles, _, _ = judge(Q, k)
        need(all(tests + singles), "quotient model")
        q = (0, 1, 1)
        need(set(q) == set(Q.U) and q[g.e] == Q.e, "quotient surjective")
        need(all(q[g.s(i)] == Q.s(q[i]) for i in g.U), "quotient neg")
        need(all(q[g.m(i, j)] == Q.m(q[i], q[j]) for i in g.U for j in g.U), "quotient mul")
        fixed = {i for i in g.U if g.s(i) == i}
        need(fixed == {g.e} and all(Q.s(i) == i for i in Q.U), "fixed point obstruction")
        maps = []
        for f in itertools.product(g.U, repeat=2):
            if f[0] == g.e and all(f[Q.s(i)] == g.s(f[i]) for i in Q.U):
                if all(f[Q.m(i, j)] == g.m(f[i], f[j]) for i in Q.U for j in Q.U):
                    maps.append(f)
        need(maps == [(0, 0)], "no separating coordinate")
    # Exhaust all unital 3-point magmas with fixed-point e and fixed test unary swap.
    # Unpack an arbitrary selected block, testing dummy e before and after it explicitly.
    nonassoc = 0
    for i, j, k, l in itertools.product(range(3), repeat=4):
        a = Alg(((0, 1, 2), (1, i, j), (2, k, l)), (0, 2, 1))
        triples = itertools.product(a.U, repeat=3)
        nonassoc += int(any(a.m(a.m(x, y), z) != a.m(x, a.m(y, z)) for x, y, z in triples))
        one = evaluator(a, dict.fromkeys("xyw", a.e))
        for pairs in (blocks("C"), blocks("L"), blocks("R")):
            ground = [(one(s), one(t)) for s, t in pairs]
            need(set(ground) == {(a.e, a.e)}, "e-specialized block")
            for pos, (s, t) in enumerate(pairs):
                for x, y in itertools.product(a.U, repeat=2):
                    gl = gr = a.s(a.e)
                    for h, (p, q) in enumerate(ground):
                        gl = a.m(gl, x if h == pos else p)
                        gr = a.m(gr, y if h == pos else q)
                    need((a.m(gl, a.s(a.e)), a.m(gr, a.s(a.e))) == (x, y), "unpack nonassoc")
    need(nonassoc > 0, "nonassociative controls")
    print("packing controls 81 unital tables;", nonassoc, "nonassociative")


def product_model(a, b):
    uv = list(itertools.product(a.U, b.U))
    lookup = {s: i for i, s in enumerate(uv)}
    rows = [[lookup[a.m(i, p), b.m(j, q)] for p, q in uv] for i, j in uv]
    return Alg(rows, [lookup[a.s(i), b.s(j)] for i, j in uv], lookup[a.e, b.e])


def section5(a):
    m, s, e = a.m, a.s, a.e

    def plus(x, y):
        return s(m(s(x), s(y)))

    def dom(x):
        return plus(x, s(x))

    def pad(x, d):
        return plus(x, m(s(dom(d)), s(dom(x))))

    def below(u, v):
        return m(u, v) == v

    image = set(map(dom, a.U))
    need(e in image and dom(e) == e, "empty support")
    for u, v, w in itertools.product(image, repeat=3):
        need(m(u, v) in image and m(u, u) == u and m(u, e) == u, "D monoid")
        need(m(u, v) == m(v, u) and m(m(u, v), w) == m(u, m(v, w)), "D semilattice")
        need(below(u, u) and (not (below(u, v) and below(v, u)) or u == v), "D order")
        need(not (below(u, v) and below(v, w)) or below(u, w), "order transitive")
        need(below(u, m(u, v)) and below(v, m(u, v)), "subterm direction")
        need(not (below(u, w) and below(v, w)) or below(m(u, v), w), "least upper bound")
    need(any(below(e, d) and not below(d, e) for d in image), "strict direction witness")
    for x, y in itertools.product(a.U, repeat=2):
        need(dom(s(x)) == dom(x) and dom(m(x, y)) == m(dom(x), dom(y)), "support recursion")
        need(pad(x, dom(x)) == x, "full support unpad")
    for d in image:
        b = [x for x in a.U if dom(x) == d]
        bot = s(d)
        need(d in b and bot in b and dom(d) == d, "fiber ends")
        need(pad(e, d) == bot and pad(s(e), d) == bot, "constant rails")
        for x, y, w in itertools.product(b, repeat=3):
            need(m(x, y) in b and s(x) in b and plus(x, y) in b, "fiber closure")
            need(m(m(dom(x), dom(y)), dom(w)) == d and pad(x, d) == x, "fiber anchor")
            need(m(x, plus(x, y)) == x and plus(x, m(x, y)) == x, "dual absorption")
            need(m(x, plus(y, w)) == plus(m(x, y), m(x, w)), "distribute")
            need(plus(x, m(y, w)) == m(plus(x, y), plus(x, w)), "dual distribute")
            need(m(x, y) == m(y, x) and plus(x, y) == plus(y, x), "fiber commute")
            need(m(x, x) == plus(x, x) == x and s(s(x)) == x, "fiber involution and idempotence")
            need(m(m(x, y), w) == m(x, m(y, w)) and plus(plus(x, y), w) == plus(x, plus(y, w)), "fiber assoc")
            need(s(plus(x, y)) == m(s(x), s(y)) and s(m(x, y)) == plus(s(x), s(y)), "De Morgan")
            need(plus(x, s(x)) == d and m(x, s(x)) == bot, "fiber complements")
            need(m(x, d) == x and plus(x, bot) == x and m(x, bot) == bot and plus(x, d) == d, "fiber bounds")
        supported = [x for x in a.U if below(dom(x), d)]
        for x, y in itertools.product(supported, repeat=2):
            tx, fx, ty, fy = pad(x, d), pad(s(x), d), pad(y, d), pad(s(y), d)
            need(tx in b and fx in b and pad(s(s(x)), d) == tx, "rail type and swap")
            h = m(dom(x), dom(d))
            z = m(m(dom(x), dom(y)), dom(d))
            need(h == z == d and m(tx, fx) == bot, "padding anchor and disjoint rails")
            fjoin = plus(fx, fy)
            truth = m(plus(tx, ty), s(fjoin))
            need(fjoin == pad(s(m(x, y)), d) and truth == pad(m(x, y), d), "rail calculus")
            groups = [(tx, fx, s(plus(tx, fx))), (ty, fy, s(plus(ty, fy)))]
            pieces = [m(v, w) for v, w in itertools.product(*groups)]
            top = bot
            for i, p in enumerate(pieces):
                need(all(m(p, q) == bot for q in pieces[:i]), "partition disjoint")
                top = plus(top, p)
                # True/false/absent are local coordinates inside B_d, even when d=e.
                cx, cy = ((1, 2, 0)[j] for j in divmod(i, 3))
                rv = C.m(cx, cy)
                need(m(p, truth) == (p if rv == 1 else bot), "partition product true")
                need(m(p, fjoin) == (p if rv == 2 else bot), "partition product false")
                for u, v in ((tx, cx), (ty, cy)):
                    need(m(p, u) == (p if v == 1 else bot), "partition variable")
                need(m(p, fx) == (p if cx == 2 else bot), "partition prime")
            need(top == d, "partition covers anchored TOP")


def opvec(a, x, y):
    return bytes(a.rows[i][j] for i, j in zip(x, y))


def negvec(a, x):
    return bytes(a.inv[i] for i in x)


def closure(a, vals):
    # Enumerate pairs of (term function, *formal* support); never infer a term's support to build its label.
    n = len(vals[0])
    seed = [(bytes([a.e]) * len(vals), 0)] + [(bytes(v[i] for v in vals), 1 << i) for i in range(n)]
    seen = set(seed)
    arr = list(seed)
    j = 0
    while j < len(arr):
        x, u = arr[j]
        cand = [(negvec(a, x), u)]
        for i in range(j + 1):
            y, v = arr[i]
            cand.append((opvec(a, x, y), u | v))
            if i != j and a is not C:
                cand.append((opvec(a, y, x), u | v))
        for p in cand:
            if p not in seen:
                arr.append(p)
                seen.add(p)
        j += 1
    return seen


def forms_lr(kind, vals, n):
    result = set()
    for k in range(n + 1):
        for perm in itertools.permutations(range(n), k):
            sup = sum(1 << i for i in perm)
            for sig in itertools.product((0, 1), repeat=k):
                signed = list(zip(perm, sig))
                if kind == "R":
                    signed.reverse()
                table = []
                for v in vals:
                    active = [(v[j], s) for j, s in signed if v[j] != 0]
                    if active:
                        value, sign = active[0]
                        table.append(3 - value if sign else value)
                    else:
                        table.append(0)
                alg = GEN[kind]
                for v, expected in zip(vals, table):
                    direct = alg.e
                    for i, inv in zip(perm, sig):
                        direct = alg.m(direct, alg.s(v[i]) if inv else v[i])
                    need(direct == expected, "signed word evaluation")
                key = (bytes(table), sup)
                need(key not in result, "signed separation")
                result.add(key)
    return result


def forms_c(vals, n):
    out = set()
    for mask in range(1 << n):
        digits = [j for j in range(n) if mask & (1 << j)]
        subval = [tuple(v[i] for i in digits) for v in vals]
        patterns = [v for v in itertools.product(range(3), repeat=len(digits)) if any(v)]
        # Build the proposed D, padded rails, ternary atoms, and selected joins AS TERM TREES.
        vv = ["v" + str(j) for j in digits]
        anchor = E
        for name in vv:
            anchor = M(anchor, D(name))
        bot = I(anchor)
        atoms = []
        for pattern in patterns:
            term = anchor
            for name, state in zip(vv, pattern):
                t, f = P(name, anchor), P(I(name), anchor)
                lit = (I(J(t, f)), t, f)[state]
                term = M(term, lit)
            atoms.append(term)
        ev = [evaluator(C, {"v" + str(i): c for i, c in enumerate(v)}) for v in vals]
        images = [(bytes(go(bot) for go in ev), names(bot))]
        for atom in atoms:
            img = bytes(go(atom) for go in ev)
            # Join is a term; compute its value and its literal support separately.
            ac = names(atom)
            negatom = negvec(C, img)
            images += [(negvec(C, opvec(C, negvec(C, b), negatom)), ss | ac) for b, ss in images]
        anchor_img = bytes(go(anchor) for go in ev)
        need(names(anchor) == set(vv) and names(bot) == set(vv), "exact anchor syntax")
        for bits, (candidate, ss) in enumerate(images):
            need(ss | names(anchor) == set(vv), "realization syntax after anchoring")
            idx = {p: i for i, p in enumerate(patterns)}
            target = bytes((1 if bits & (1 << idx[v]) else 2) if any(v) else 0 for v in subval)
            need(opvec(C, candidate, anchor_img) == target, "exact supported table realization")
            out.add((target, mask))
    return out


def check_closures():
    for kind, a in GEN.items():
        high = 2 if kind == "C" else 3
        for n in range(high + 1):
            vals = list(itertools.product(a.U, repeat=n))
            actual = closure(a, vals)
            for table, mask in actual:
                for v, r in zip(vals, table):
                    active = any((mask & (1 << j)) and v[j] != 0 for j in range(n))
                    need((r != 0) == active, "support equals definedness")
            if kind == "C":
                formal = forms_c(vals, n)
                total = sum(math.comb(n, k) * 2 ** (3 ** k - 1) for k in range(n + 1))
            else:
                formal = forms_lr(kind, vals, n)
                total = sum(2 ** k * math.factorial(n) // math.factorial(n - k) for k in range(n + 1))
            need(actual == formal and len(actual) == total, "closure vs normal form " + kind + str(n))
            need(len({t for t, _ in actual}) == total, "support distinguishable")
            print("free", kind, n, total)


def local_lr():
    for a in (L, R):
        def m(x, y):
            return a.m(x, y) if a is L else a.m(y, x)
        for x, y in itertools.product(a.U, repeat=2):
            sx = a.s(x)
            need(m(sx, x) == sx, "opposite deletion at unit")
            xy = m(x, y)
            chain = [m(xy, x), m(m(xy, sx), x), m(xy, m(sx, x)), m(xy, sx), xy]
            need(len(set(chain)) == 1, "local derivation chain")
            need(a.s(xy) == m(sx, a.s(y)), "push prime")
        for l, u, v, r in itertools.product(a.U, repeat=4):
            pre = m(m(l, u), v)
            need(m(m(pre, u), r) == m(pre, r) == m(m(pre, a.s(u)), r), "local substitution in context")


def core():
    need(sys.version_info >= (3, 9), "Python 3.9+ required")
    monoids()
    local_lr()
    for a in (C, Q, product_model(C, C), product_model(C, Q)):
        section5(a)
    print("section 5 models: C, Q, C^2, C x Q; ternary partitions and both rail inductions")
    check_closures()


# Targets address a unique, executable line in the prefix preceding this sentinel.
MUTATIONS = [
    ("C = Alg(((0, 1, 2), (1, 1, 2)", "C = Alg(((0, 1, 2), (1, 1, 1)"),
    ("L = Alg(((0, 1, 2), (1, 1, 1)", "L = Alg(((0, 1, 2), (1, 1, 2)"),
    ("R = Alg(((0, 1, 2), (1, 1, 2)", "R = Alg(((0, 1, 2), (1, 2, 2)"),
    ("LZ = Alg(((0, 0), (1, 1))", "LZ = Alg(((0, 0), (0, 1))"),
    ("RZ = Alg(((0, 1), (0, 1))", "RZ = Alg(((0, 1), (1, 1))"),
    ("(1, 0), 1)", "(0, 1), 1)"),
    ("q = (0, 1, 1)", "q = (0, 0, 1)"),
    ("return I(M(I(a), I(b)))", "return M(I(a), I(b))"),
    ("return J(a, I(a))", "return J(a, a)"),
    ("return J(a, M(I(D(b)), I(D(a))))", "return J(a, M(D(b), I(D(a))))"),
    ("(M(x, x), x), (I(I(x)), x)", "(M(x, x), I(x)), (I(I(x)), x)"),
    ("M(M(x, y), I(x)), M(x, y)", "M(M(x, y), I(x)), I(M(x, y))"),
    ("M(I(x), M(y, x)), M(y, x)", "M(I(x), M(y, x)), M(x, y)"),
    ("h = M(D(x), D(w))", "h = M(D(x), I(D(w)))"),
    ("N = J(P(I(x), z), P(I(y), z))", "N = J(P(x, z), P(I(y), z))"),
    ("M(J(X, Y), I(N))", "M(J(X, Y), N)"),
    ("out.append((I(M(x, y)), M(I(x), I(y))))", "out.append((I(M(x, y)), M(I(y), I(x))))"),
    ("after[(a.m(l, x), a.m(r, y))]", "after[(a.m(l, x), a.m(y, r))]"),
    ("a.m(r, a.s(a.e)))]", "a.m(a.s(a.e), r))]"),
    ("opposite = L if k in", "opposite = C if k in"),
    ("return m(u, v) == v", "return m(u, v) == u"),
    ("bot = s(d)", "bot = d"),
    ("h = m(dom(x), dom(d))", "h = m(dom(x), dom(x))"),
    ("fjoin = plus(fx, fy)", "fjoin = m(fx, fy)"),
    ("truth = m(plus(tx, ty), s(fjoin))", "truth = m(m(tx, ty), s(fjoin))"),
    ("(ty, fy, s(plus(ty, fy)))", "(ty, fy, plus(ty, fy))"),
    ("(1, 2, 0)[j]", "(1, 0, 2)[j]"),
    ("cand = [(negvec(a, x), u)]", "cand = [(x, u)]"),
    ("(opvec(a, x, y), u | v)", "(opvec(a, x, y), u & v)"),
    ("3 - value if sign else value", "value if sign else value"),
    ("active[0]", "active[-1]"),
    ("lit = (I(J(t, f)), t, f)[state]", "lit = (J(t, f), t, f)[state]"),
    ("2 ** (3 ** k - 1)", "2 ** (3 ** k)"),
    ("2 ** k * math.factorial(n)", "1 ** k * math.factorial(n)"),
]


def mutate():
    with open(__file__, "rb") as f:
        source = f.read().decode("ascii")
    prefix, rest = source.split("# Targets address", 1)
    flags = ["-B", "-S"]
    if sys.flags.optimize:
        flags += ["-" + "O" * sys.flags.optimize]
    need(sys.dont_write_bytecode and sys.flags.no_site, "run mutation gate with -B -S")
    with tempfile.TemporaryDirectory() as folder:
        for k, (old, new) in enumerate(MUTATIONS, 1):
            need(prefix.count(old) == 1 and old != new, "mutation location " + str(k))
            altered = prefix.replace(old, new, 1) + "# Targets address" + rest
            compile(altered, "physical-mutant", "exec")
            path = os.path.join(folder, "mutant_%02d.py" % k)
            with open(path, "wb") as f:
                f.write(altered.encode("ascii"))
            out = subprocess.run([sys.executable] + flags + [path], capture_output=True, timeout=90)
            need(out.returncode == 7 and out.stderr.startswith(b"FAIL: "), "mutant not killed " + str(k))
            print("mutation %02d killed: %s" % (k, out.stderr.decode("ascii").strip()[6:]))
    print("mutations killed", len(MUTATIONS))


def hygiene():
    with open(__file__, "rb") as f:
        code = f.read()
    lines = code.decode("ascii").splitlines()
    need(not code.startswith(b"#!") and b"\r" not in code and code.endswith(b"\n"), "LF ASCII source")
    need(max(map(len, lines)) <= 115, "source width")
    for n in ast.walk(ast.parse(code)):
        need(not isinstance(n, (ast.Div, ast.Assert)), "forbidden node")
        if isinstance(n, ast.Constant):
            need(not isinstance(n.value, float), "floating literal")
        if isinstance(n, ast.Attribute):
            need(n.attr not in ("bit_" + "count", "write_text"), "unsupported method")


if __name__ == "__main__":
    try:
        # Do not let source-style diagnostics masquerade as a mathematical mutant kill.
        if not os.path.basename(__file__).startswith("mutant_"):
            hygiene()
        core()
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            need(not sys.argv[1:], "unrecognized options")
        print("PASS")
    except Failed as exc:
        print("FAIL: " + str(exc), file=sys.stderr)
        sys.exit(7)
