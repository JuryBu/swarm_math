"""Independent finite audit. Generator 0 is the primed fork; ordinary generators are 1,...,r-1."""
import ast
from collections import deque
from functools import lru_cache
from math import factorial
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fail(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Fail(msg)


def one(r):
    return tuple(range(1, r + 1))


def neg(w):
    return tuple(-x for x in w)


def at(w, x):
    return w[x - 1] if x > 0 else -w[-x - 1]


def mult(x, y):
    return tuple(at(x, j) for j in y)


@lru_cache(None)
def inv(x):
    w = [0] * len(x)
    for j, n in enumerate(x, 1):
        w[abs(n) - 1] = j if n > 0 else -j
    return tuple(w)


@lru_cache(None)
def step(w, g):
    v = list(w)
    if g == 0:
        v[0], v[1] = -v[1], -v[0]
    else:
        v[g - 1], v[g] = v[g], v[g - 1]
    return tuple(v)


@lru_cache(None)
def size(w):
    return sum((x > y) + (-x > y) for j, y in enumerate(w) for x in w[:j])


@lru_cache(None)
def right(w):
    d = {j for j in range(1, len(w)) if w[j - 1] > w[j]}
    if w[0] + w[1] < 0:
        d.add(0)
    return frozenset(d)


def left(w):
    return right(inv(w))


def line(r, k, a):
    return frozenset([0] + list(range(2, k))) if a else frozenset(range(1, r))


def sorted_coset(w, k, a):
    if not a:
        return tuple(sorted(w))
    v = sorted((-w[0],) + w[1:k])
    return (-v[0],) + tuple(v[1:]) + w[k:]


def word(r, letters):
    w = one(r)
    for g in letters:
        w = step(w, g)
    return w


def atom(r, g):
    return step(one(r), g)


def reduce_word(w):
    out = []
    while right(w):
        g = min(right(w))
        out.append(g)
        w = step(w, g)
        ck(len(out) <= len(w) ** 2, "word descent")
    ck(w == one(len(w)), "word bottom")
    return list(reversed(out))


def meet(x, y):
    peeled = []
    while right(x) & right(y):
        g = min(right(x) & right(y))
        x, y = step(x, g), step(y, g)
        peeled.append(g)
        ck(len(peeled) <= len(x) ** 2, "meet descent")
    return word(len(x), reversed(peeled))


def join(x, y):
    return neg(meet(neg(x), neg(y)))


def suffix(s, x):
    return size(mult(x, inv(s))) + size(s) == size(x)


def lattice(r, say):
    u, top = one(r), neg(one(r))
    level, todo, order, edges = {u: 0}, deque([u]), [], 0
    while todo:
        w = todo.popleft()
        order.append(w)
        h = level[w]
        ck(size(w) == h and mult(w, inv(w)) == u, "independent BFS rank")
        for g in range(r):
            t = step(w, g)
            if t not in level:
                level[t] = h + 1
                todo.append(t)
            ck((level[t] == h - 1) == (g in right(w)), "cover orientation")
            ck(abs(level[t] - h) == 1 and step(t, g) == w, "cover adjacency")
            ck(inv(t) == mult(atom(r, g), inv(w)) and size(inv(t)) == level[t], "suffix lattice cover")
            edges += int(level[t] < h)
    ck(len(order) == factorial(r) * 2 ** (r - 1) and size(top) == r * (r - 1), "full weak lattice")
    ck(edges * 2 == r * len(order), "edge count")
    pairs = 0
    for j, w in enumerate(order):
        if r == 4 or j % 97 == 0:
            t = order[(j * 193 + 29) % len(order)]
            wr = reduce_word(w)
            ck(word(r, wr) == w and len(wr) == size(w), "positive reduced lift")
            m, b = meet(w, t), join(w, t)
            ck(suffix(m, w) and suffix(m, t) and suffix(w, b) and suffix(t, b), "divisor bounds")
            ck(not (right(mult(w, inv(m))) & right(mult(t, inv(m)))), "no next common atom")
            ck(join(w, m) == w and meet(w, b) == w, "absorption")
            pairs += 1
    for k in range(3, r):
        for a in (False, True):
            J, roots = line(r, k, a), {}
            for w in order:
                ds = right(w) & J
                via = {roots[step(w, g)] for g in ds} if ds else {w}
                ck(via == {sorted_coset(w, k, a)}, "all parabolic descent paths")
                roots[w] = next(iter(via))
                tail = mult(inv(roots[w]), w)
                ck(size(roots[w]) + size(tail) == size(w), "simple tail length")
    if say:
        print("lattice D%d vertices=%d covers=%d parabolic_residuals=%d meet_join_samples=%d" %
              (r, len(order), edges, len(order) * 2 * (r - 3), pairs))


def norm(fs):
    """Transfer one terminal atom of an earlier simple to the left side of its successor."""
    if not fs:
        return ()
    unit = one(len(fs[0]))
    fs = [s for s in fs if s != unit]
    budget = sum(map(size, fs)) * (len(fs) + 1)
    while True:
        for j in range(len(fs) - 1):
            x, y = fs[j:j + 2]
            moves = right(x) - left(y)
            if not moves:
                continue
            g = min(moves)
            u, v = step(x, g), inv(step(inv(y), g))
            ck(size(u) + 1 == size(x) and size(v) == size(y) + 1, "transfer is reduced")
            ck(mult(x, y) == mult(u, v), "transfer product")
            fs[j:j + 2] = [z for z in (u, v) if z != unit]
            budget -= 1
            ck(budget >= 0, "transfer bound")
            break
        else:
            return tuple(fs)


def same(xs, ys, why):
    ck(norm(xs) == norm(ys), why)


def extract(fs, J):
    fs, letters = norm(fs), []
    while fs and right(fs[-1]) & J:
        g = min(right(fs[-1]) & J)
        letters.append(g)
        fs = norm(list(fs[:-1]) + [step(fs[-1], g)])
    return fs, letters


def audit_power(r, k, p):
    u, top = one(r), neg(one(r))
    A, B = line(r, k, True), line(r, k, False)
    fs = (top,) * p
    ck(norm(fs) == fs, "normal form of full power")
    blocks = []
    while fs:
        J = B if len(blocks) % 2 else A
        before = fs
        fs, peel = extract(fs, J)
        ck(peel or not blocks, "empty internal alternating block")
        letters = list(reversed(peel))
        blocks.append(letters)
        same(list(fs) + [atom(r, g) for g in letters], before, "positive tail reconstruction")
        ck(len(blocks) <= 2 + p * r * r, "no exhaustion")
    ck(sum(map(len, blocks)) == r * (r - 1) * p, "homogeneous power length")
    ck(len(blocks) == 2 + p * (r - 2), "exact greedy breadth")
    if p == 1:
        last = word(r, blocks[-1])
        expected = step(atom(r, 1), 3) if k == 3 else atom(r, 1)
        ck(last == expected and size(last) == len(blocks[-1]), "top positive lift")
        boundary = {g for g in B - A if any(step(atom(r, g), h) != step(atom(r, h), g) for h in A)}
        ck(boundary == {1, k} and all(mult(top, atom(r, g)) == mult(atom(r, g), top) for g in boundary),
           "Phi boxminus")
        ck(left(last) == ({1, 3} if k == 3 else {1}), "top left divisors")
    return len(blocks) // 2


def theta(w):
    v = tuple(-n if abs(n) == 1 else n for n in w)
    return (-v[0],) + v[1:]


def longest_J(r, J):
    u = one(r)
    for _ in range(r * r + 1):
        possible = J - right(u)
        if not possible:
            return u
        u = step(u, min(possible))
    raise Fail("longest parabolic")


def pos_lift(x, y):
    z = mult(x, y)
    ck(size(z) == size(x) + size(y), "positive simple lift")
    return z


def ribbon(r, k):
    u, d = one(r), neg(one(r))
    core = frozenset(range(k))
    K = longest_J(r, core)
    F = longest_J(r, line(r, k, True))
    T = longest_J(r, frozenset(range(k + 1, r)))
    V = tuple(range(-r, -k))
    W = (k,) + tuple(range(1 - k, -1)) + (1,)
    H = ((-1,) if k % 2 else (1,)) + u[1:k] + V
    C = W + V
    Q = ((-k,) + W[1:] if k % 2 else W) + u[k:]
    delta = theta if k % 2 else (lambda w: w)
    ck(pos_lift(H, pos_lift(K, T)) == d, "HKT = D")
    ck(pos_lift(C, pos_lift(F, T)) == d, "CFT = D")
    ck(pos_lift(F, Q) == K and pos_lift(Q, delta(F)) == K, "ordered core complement")
    ck(pos_lift(Q, H) == C, "QH = C")
    ck(not ((right(H) | left(H)) & core), "bi-minimal H")
    for g in core:
        same([H, atom(r, g)], [delta(atom(r, g)), H], "core atom transport")
    same([C, T], [T, C], "free T")
    same([H, C], [delta(C), H], "H C transport")
    same([C, C, C], [Q, delta(C), delta(C), H], "three-fold separation")
    for j in range(max(2, k)):
        b = (j % (k - 2)) % 2 if k % 2 else 0
        h = j % (k - 2) if k % 2 else 0
        t = k - 1 - h
        X = set(range(1 if b else 2, t + 1))
        Z = X - {t} if k % 2 else X
        z = tuple(sorted(-a if a in Z else a for a in u))
        c = theta(C) if b else C
        q = theta(Q) if b else Q
        cb = delta(c)
        zz = pos_lift(H, z)
        same([c, c, z], [q, cb, zz], "actual positive boundary transport")
        ext = set(range(k + 1, r + 1))
        actual = {abs(a) for a in sorted_coset(zz, k, False) if a < 0}
        ck(actual == ext | (Z ^ {1} if k % 2 else Z), "boundary restart signs")
        if t == 2 and k % 2:
            ck(z == u and sorted_coset(c, k, False) == tuple(sorted(C)), "direct reset")
    return r * (r - 1)


def pass_check(r, k, p):
    """Compare the independently computed whole residual at every predicted outer-pass start."""
    d, u = neg(one(r)), one(r)
    A, B = line(r, k, True), line(r, k, False)
    F, K = longest_J(r, A), longest_J(r, frozenset(range(k)))
    T = longest_J(r, frozenset(u[k:-1]))
    C = mult(d, inv(mult(F, T)))
    Q = mult(inv(F), K)
    fs, _ = extract((d,) * p, A)
    fs, _ = extract(fs, B)
    U, n = [], r - k
    for j in range(1, p + 1):
        h = (j - 1) % (k - 2) if k % 2 else 0
        b, t = h % 2, k - 1 - h
        X = set(range(1 if b else 2, t + 1)) | set(range(k + 1, r + 1))
        w = tuple(sorted(-a if a in X else a for a in u))
        c, q = (theta(C), theta(Q)) if b else (C, Q)
        same(U + [c] * (p - j) + [w], fs, "whole pass start")
        for _ in range((n + k % 2) // 2):
            fs, a = extract(fs, A)
            fs, e = extract(fs, B)
            ck(a and e, "nonempty exterior blocks")
        if not (k % 2 and t == 2):
            U.append(q)
    remaining = 0
    while fs:
        fs, cut = extract(fs, B if remaining % 2 else A)
        ck(bool(cut), "nonempty terminal core block")
        remaining += 1
    ck(remaining == p * (k - 2 - k % 2), "core post-boundary count")


def canary():
    lattice(4, False)
    for r, k in ((4, 3), (6, 4), (6, 5)):
        ribbon(r, k)
        for p in (1, 2):
            ck(audit_power(r, k, p) == 1 + p * (r // 2 - 1), "canary depth")


def full():
    for r in (4, 6):
        lattice(r, True)
        pairs = 0
        for k in range(3, r):
            ds = {p: audit_power(r, k, p) for p in range(1, 9)}
            for p in ds:
                ck(ds[p] == 1 + p * (r // 2 - 1), "depth")
                for t in range(1, 8 // p + 1):
                    ck(ds[p * t] - 1 == t * (ds[p] - 1), "finite Condition A")
                    pairs += 1
        print("D%d powers=%d Condition_A_pairs=%d" % (r, (r - 3) * 8, pairs))
    for r in (8, 10):
        for k in range(3, r):
            ribbon(r, k)
            for p in sorted({2, 3, k - 2, k - 1}):
                pass_check(r, k, p)
        print("D%d ribbon/core all %d coverings checked in positive normal form" % (r, r - 3))


MUTANTS = (
    ("-w[-x - 1]", "w[-x - 1]"),
    ("j if n > 0 else -j", "j if n > 0 else j"),
    ("-v[1], -v[0]", "v[1], v[0]"),
    ("v[g], v[g - 1]", "v[g - 1], v[g]"),
    ("(x > y) + (-x > y)", "(x > y) + (x > y)"),
    ("for x in w[:j]", "for x in w[:j + 1]"),
    ("w[j - 1] > w[j]", "w[j - 1] < w[j]"),
    ("w[0] + w[1] < 0", "w[0] - w[1] < 0"),
    ("return right(inv(w))", "return right(w)"),
    ("range(2, k))) if a", "range(2, k - 1))) if a"),
    ("else frozenset(range(1, r))", "else frozenset(range(2, r))"),
    ("return tuple(sorted(w))", "return tuple(sorted(w, reverse=True))"),
    ("sorted((-w[0],) + w[1:k])", "sorted((w[0],) + w[1:k])"),
    ("return (-v[0],) + tuple(v[1:])", "return (v[0],) + tuple(v[1:])"),
    ("return word(len(x), reversed(peeled))", "return word(len(x), peeled)"),
    ("return neg(meet(neg(x), neg(y)))", "return meet(neg(x), neg(y))"),
    ("size(mult(x, inv(s))) + size(s)", "size(mult(inv(s), x)) + size(s)"),
    ("level[t] = h + 1", "level[t] = h"),
    ("edges += int(level[t] < h)", "edges += int(level[t] <= h + 1)"),
    ("tail = mult(inv(roots[w]), w)", "tail = mult(w, inv(roots[w]))"),
    ("moves = right(x) - left(y)", "moves = right(x) & left(y)"),
    ("inv(step(inv(y), g))", "step(y, g)"),
    ("while fs and right(fs[-1]) & J:", "while fs and right(fs[-1]) <= J and right(fs[-1]) & J:"),
    ("fs = (top,) * p", "fs = (top,) * 1"),
    ("J = B if len(blocks) % 2 else A", "J = A if len(blocks) % 2 else B"),
    ("letters = list(reversed(peel))", "letters = list(peel)"),
    ("return len(blocks) // 2", "return (len(blocks) + 2) // 2"),
    ("-n if abs(n) == 1 else n", "n if abs(n) == 1 else n"),
    ("return (-v[0],) + v[1:]", "return (v[0],) + v[1:]"),
    ("possible = J - right(u)", "possible = J & right(u)"),
    ("K = longest_J(r, core)", "K = longest_J(r, core - {0})"),
    ("F = longest_J(r, line(r, k, True))", "F = longest_J(r, line(r, k, False))"),
    ("range(k + 1, r)))", "range(k, r)))"),
    ("V = tuple(range(-r, -k))", "V = tuple(reversed(range(-r, -k)))"),
    ("((-1,) if k % 2", "((1,) if k % 2"),
    ("((-k,) + W[1:] if k % 2", "((k,) + W[1:] if k % 2"),
    ("delta = theta if k % 2", "delta = theta if not k % 2"),
    ("q = theta(Q) if b else Q", "q = Q"),
    ("cb = delta(c)", "cb = c"),
    ("zz = pos_lift(H, z)", "zz = pos_lift(z, H)"),
    ("actual = {abs(a) for a in sorted_coset(zz, k, False) if a < 0}",
     "actual = {abs(a) for a in sorted_coset(zz, k, False) if a > 0}"),
)


def hygiene(data):
    ck(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "source encoding")
    ck(not data.startswith(b"#!") and max(map(len, data.splitlines())) <= 115, "source layout")
    for node in ast.walk(ast.parse(data)):
        ck(not isinstance(node, (ast.Div, ast.Assert)), "forbidden AST")
        ck(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float literal")


def mutations():
    source = Path(__file__).read_text(encoding="ascii")
    head, tail = source.split("\nMUTANTS = (", 1)
    rows = []
    with tempfile.TemporaryDirectory() as base:
        for i, (before, after) in enumerate(MUTANTS, 1):
            ck(head.count(before) == 1, "nonunique edit %d" % i)
            data = head.replace(before, after, 1) + "\nMUTANTS = (" + tail
            path = Path(base, "physical_%02d.py" % i)
            path.write_bytes(data.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            out = subprocess.run(args + [os.fspath(path), "--canary"], capture_output=True, timeout=25)
            ck(out.returncode == 7 and out.stdout.startswith(b"REFUTED ") and not out.stderr,
               "survived or invalid mutation %d (%r, %r)" % (i, out.stdout[:80], out.stderr[:80]))
            rows.append(out.stdout.decode("ascii").strip()[8:])
    print("physical mutations killed=%d/%d" % (len(rows), len(MUTANTS)))
    print("; ".join("%02d %s" % (i, s) for i, s in enumerate(rows, 1)))


def main():
    args = sys.argv[1:]
    if args == ["--canary"]:
        canary()
    elif args == ["--mutations"]:
        hygiene(Path(__file__).read_bytes())
        canary()
        mutations()
    elif not args:
        hygiene(Path(__file__).read_bytes())
        canary()
        full()
    else:
        raise Fail("invalid option")


if __name__ == "__main__":
    try:
        main()
    except Fail as e:
        print("REFUTED", e)
        sys.exit(7)
