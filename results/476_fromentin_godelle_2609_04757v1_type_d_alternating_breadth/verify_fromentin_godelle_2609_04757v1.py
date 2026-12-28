"""Finite exact tests for alternating parabolic tails in even type D."""
import ast
import hashlib
import math
import subprocess
import sys
import tempfile
from collections import deque
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def one(r):
    return tuple(range(1, r + 1))


def signed(w, j):
    return w[j - 1] if j > 0 else -w[-j - 1]


def mul(w, v):
    return tuple(signed(w, j) for j in v)


@lru_cache(None)
def inv(w):
    ans = [0] * len(w)
    for j, a in enumerate(w, 1):
        ans[abs(a) - 1] = j if a > 0 else -j
    return tuple(ans)


@lru_cache(None)
def length(w):
    return sum(int(x > y) + int(-x > y) for j, y in enumerate(w) for x in w[:j])


@lru_cache(None)
def flip(w, s):
    a = list(w)
    if s == 0:
        a[0], a[1] = -a[1], -a[0]
    else:
        a[s - 1], a[s] = a[s], a[s - 1]
    return tuple(a)


def descent(w, s):
    if s == 0:
        return w[0] + w[1] < 0
    return w[s - 1] > w[s]


def right(w):
    return {s for s in range(len(w)) if descent(w, s)}


def left(w):
    return right(inv(w))


def theta(w):
    v = tuple(-a if abs(a) == 1 else a for a in w)
    return (-v[0],) + v[1:]


def alpha(w, k):
    u = sorted((-w[0],) + w[1:k])
    return (-u[0],) + tuple(u[1:]) + w[k:]


def beta(w):
    return tuple(sorted(w))


def color(r, k, layer):
    return (0,) + tuple(range(2, k)) if layer % 2 else tuple(range(1, r))


def greedy_simple(w, J):
    while True:
        s = next((a for a in J if descent(w, a)), None)
        if s is None:
            return w
        w = flip(w, s)


@lru_cache(None)
def normalize_pair(x, y):
    for a in range(len(x)):
        if descent(x, a) and not descent(inv(y), a):
            return normalize_pair(flip(x, a), inv(flip(inv(y), a)))
    return x, y


def normalize(seq):
    q = list(seq)
    i = 0
    while i + 1 < len(q):
        x, y = normalize_pair(q[i], q[i + 1])
        if x == q[i]:
            i += 1
        else:
            q[i:i + 2] = [x, y]
            i = max(0, i - 1)
    return q


def active(seq):
    return tuple(w for w in seq if w != one(len(w)))


def power(r, k, p):
    d = tuple(-x for x in one(r))
    P = [d] * p
    removed = 0
    rows = []
    while P[-1] != one(r):
        layer = len(rows) + 1
        J = color(r, k, layer)
        atoms = []
        while True:
            s = next((z for z in J if descent(P[-1], z)), None)
            if s is None:
                break
            P[-1] = flip(P[-1], s)
            P = normalize(P)
            atoms.append(s)
        need(atoms, "empty layer")
        removed += len(atoms)
        need(removed + sum(map(length, P)) == p * r * (r - 1), "positive length ledger")
        need(all(right(x) <= left(y) for x, y in zip(P, P[1:])), "right normal")
        rows.append((active(P), tuple(atoms)))
    need(removed == p * r * (r - 1), "endpoint")
    return rows


def negatives(r, X):
    return tuple(sorted(-j if j in X else j for j in one(r)))


def sim(r, k, p):
    rows = power(r, k, p)
    need(len(rows) == 2 + p * (r - 2), "power breadth")
    if p == 1:
        top = one(r)
        for s in reversed(rows[-1][1]):
            top = flip(top, s)
        target = flip(one(r), 1)
        if k == 3:
            target = flip(target, 3)
        need(top == target, "top factor")
        need(left(top) == ({1, 3} if k == 3 else {1}), "starred left atoms")
    n = r - k
    E = set(range(k + 1, r + 1))
    outside = tuple(range(-r, -k))
    c = (k,) + tuple(range(1 - k, -1)) + (1,) + outside
    core = c[:k] + one(r)[k:]
    H = ((-1 if k % 2 else 1),) + one(r)[1:k] + outside
    q0 = ((-core[0],) + core[1:]) if k % 2 else core
    F = theta(tuple(range(k, 0, -1)) + one(r)[k:])
    B = tuple(reversed(one(r)))
    K = ((1 if k % 2 else -1),) + tuple(range(-2, -k - 1, -1)) + one(r)[k:]
    T = one(r)[:k] + tuple(reversed(one(r)[k:]))
    D = tuple(-x for x in one(r))
    need(right(F) == set(color(r, k, 1)) and right(B) == set(color(r, k, 2)), "longest parabolics")
    need(mul(c, mul(F, T)) == D and mul(H, mul(K, T)) == D, "parabolic complements")
    need(length(c) + length(F) + length(T) == length(D), "positive C lift")
    need(length(H) + length(K) + length(T) == length(D), "positive H lift")
    need(mul(inv(F), K) == q0, "orientation of Q")
    need(mul(q0, H) == c and length(q0) + length(H) == length(c), "positive C=QH")
    need(theta(H) == H, "theta(H)")
    for s in range(k):
        g = flip(one(r), s)
        tv = theta(g) if k % 2 else g
        need(mul(H, g) == mul(tv, H), "ribbon transport")
        need(length(mul(H, g)) == length(H) + 1, "transport simple")
    U = []
    idx = 1
    for j in range(1, p + 1):
        h = (j - 1) % (k - 2) if k % 2 else 0
        b = h % 2
        f = 1 - b
        t = k - 1 - h
        X = set(range(1 if b else 2, t + 1))
        C = theta(c) if b else c
        Q = theta(q0) if b else q0
        v = p - j
        need(left(C) == right(C) == {k, f}, "C gate")
        need(left(Q) == {f}, "Q left gate")
        need(right(Q) == ({b} if k % 2 else {1}), "Q right gate")
        prefix = U + [C] * v
        w = negatives(r, E | X)
        need(rows[idx][0] == tuple(prefix + [w]), "pass start")
        for l in range((n + 1) // 2):
            w = alpha(w, k)
            idx += 1
            need(rows[idx][0] == tuple(prefix + [w]), "odd gate residual")
            need({f, k} <= left(w), "odd inverse descents")
            w = beta(w)
            idx += 1
            if l + 1 < (n + 1) // 2:
                need(rows[idx][0] == tuple(prefix + [w]), "even gate residual")
        X1 = X - {t} if k % 2 else X
        need(w == negatives(r, X1), "terminal core")
        if v:
            if not (k % 2 and t == 2):
                vnew = mul(H, w)
                need(length(vnew) == length(H) + length(w), "simple restart")
                Xnew = X1 ^ {1} if k % 2 else X1
                need(beta(vnew) == negatives(r, E | Xnew), "sorted restart")
                U.append(Q)
            else:
                need(w == one(r) and b == 0, "reset")
        else:
            rest = p * (k - 3 if k % 2 else k - 2)
            need(len(rows) - idx - 1 == rest, "core count")
            if w != one(r):
                need(rows[idx][0] == tuple(U + [w]), "core boundary")
            if k % 2:
                need(len(U) == p - 1 - (p - 1) // (k - 2), "Q count")
                need(len(U) * (k - 2) + t - 2 == rest, "overlap count")
    return rows


def lattice(r):
    identity = one(r)
    dist = {identity: 0}
    front = deque([identity])
    tests = 0
    while front:
        w = front.popleft()
        known = dist[w]
        need(length(w) == known, "BFS length")
        need(mul(w, inv(w)) == identity, "inverse")
        for a in range(r):
            v = flip(w, a)
            need(flip(v, a) == w, "involution")
            if v not in dist:
                dist[v] = known + 1
                front.append(v)
            need(descent(w, a) == (dist[v] < known), "BFS right descent")
            need(descent(inv(w), a) == (length(inv(flip(inv(w), a))) < known), "left descent")
            tests += 1
        for k in range(3, r):
            for layer in (1, 2):
                v = greedy_simple(w, color(r, k, layer))
                need(v == (alpha(w, k) if layer == 1 else beta(w)), "coset minimum")
                tail = mul(inv(v), w)
                need(length(v) + length(tail) == known, "parabolic length addition")
    need(len(dist) == (1 << (r - 1)) * math.factorial(r), "W order")
    return len(dist), tests


def laws(r):
    for x in range(r):
        for y in range(x):
            u = flip(one(r), x)
            v = flip(one(r), y)
            edge = (x == 2 and y == 0) or (y > 0 and x == y + 1)
            z = mul(u, v)
            if edge:
                need(mul(z, u) == mul(v, mul(u, v)) and mul(z, u) != u, "braid")
            else:
                need(z == mul(v, u), "commutation")


def fast():
    laws(6)
    for r, k, p in [(4, 3, 1), (6, 4, 3), (6, 5, 4), (6, 5, 3), (8, 7, 6), (10, 5, 7), (10, 6, 2)]:
        sim(r, k, p)


def full():
    fast()
    print("Coxeter BFS / directed simple edges")
    for r in (4, 6):
        print("D" + str(r), *lattice(r))
    count = 0
    trace = hashlib.sha256()
    for r in (4, 6, 8, 10):
        for k in range(3, r):
            depths = {}
            for p in range(1, 13):
                rows = sim(r, k, p)
                depths[p] = len(rows) // 2
                count += 1
                trace.update(repr((r, k, p, rows)).encode("ascii") + b"\n")
            for p, depth in depths.items():
                for t in range(1, 12 // p + 1):
                    need(depths[p * t] - 1 == t * (depth - 1), "Condition A pair")
        print("D" + str(r), "i=1.." + str(r - 3), "p=1..12")
    print("positive power traces", count, trace.hexdigest())
    print("PASS finite tests; universal argument is in the manuscript")


def probe():
    # Explicit generator and parity anchors independent of the transition implementation.
    need(flip((1, 2, 3, 4), 0) == (-2, -1, 3, 4), "signed swap")
    need(flip((1, 2, 3, 4), 2) == (1, 3, 2, 4), "ordinary swap")
    need(length((-1, -2, -3, -4)) == 12, "D4 roots")
    need(inv((-2, 3, -1, 4)) == (-3, -1, 2, 4), "inverse anchor")
    need(theta((-2, 3, -1, 4)) == (2, 3, 1, 4), "fork exchange")
    need(lattice(4) == (192, 768), "D4 complete")
    fast()


CHANGES = (
    ("else -w[-j - 1]", "else w[-j - 1]"),
    ("j if a > 0 else -j", "-j if a > 0 else j"),
    ("int(x > y) + int(-x > y)", "int(x < y) + int(-x > y)"),
    ("int(x > y) + int(-x > y)", "int(x > y) + int(-x < y)"),
    ("-a[1], -a[0]", "a[1], a[0]"),
    ("-a[1], -a[0]", "-a[0], -a[1]"),
    ("a[s], a[s - 1]", "a[s - 1], a[s]"),
    ("w[0] + w[1] < 0", "w[0] + w[1] > 0"),
    ("w[s - 1] > w[s]", "w[s - 1] < w[s]"),
    ("return right(inv(w))", "return right(w)"),
    ("abs(a) == 1 else a", "abs(a) == 2 else a"),
    ("return (-v[0],) + v[1:]", "return (v[0],) + v[1:]"),
    ("sorted((-w[0],) + w[1:k])", "sorted((w[0],) + w[1:k])"),
    ("return (-u[0],) + tuple", "return (u[0],) + tuple"),
    ("return tuple(sorted(w))", "return tuple(sorted(w, reverse=True))"),
    ("tuple(range(2, k)) if layer", "tuple(range(2, k - 1)) if layer"),
    ("tuple(range(1, r))\n", "tuple(range(2, r))\n"),
    ("return normalize_pair(flip(x, a), inv(flip(inv(y), a)))", "return x, y"),
    ("P = [d] * p", "P = [d] * (p + 1)"),
    ("2 + p * (r - 2)", "2 + p * (r - 1)"),
    ("target = flip(one(r), 1)", "target = flip(one(r), 2)"),
    ("target = flip(target, 3)", "target = flip(target, 2)"),
    ("{1, 3} if k == 3", "{0, 3} if k == 3"),
    ("n = r - k", "n = r - k + 1"),
    ("E = set(range(k + 1, r + 1))", "E = set(range(k + 2, r + 1))"),
    ("tuple(range(-r, -k))", "tuple(reversed(range(-r, -k)))"),
    ("tuple(range(1 - k, -1))", "tuple(reversed(range(1 - k, -1)))"),
    ("(-1 if k % 2 else 1)", "(1 if k % 2 else -1)"),
    ("((-core[0],) + core[1:])", "((core[0],) + core[1:])"),
    ("tv = theta(g) if k % 2 else g", "tv = g"),
    ("(j - 1) % (k - 2) if k % 2", "(j - 1) % (k - 1) if k % 2"),
    ("b = h % 2", "b = (h + 1) % 2"),
    ("t = k - 1 - h", "t = k - 2 - h"),
    ("range(1 if b else 2, t + 1)", "range(2, t + 1)"),
    ("C = theta(c) if b else c", "C = c"),
    ("Q = theta(q0) if b else q0", "Q = q0"),
    ("v = p - j", "v = p - j + 1"),
    ("range((n + 1) // 2)", "range(n // 2)"),
    ("X - {t} if k % 2 else X", "X - {1} if k % 2 else X"),
    ("if not (k % 2 and t == 2):", "if t != 3:"),
    ("vnew = mul(H, w)", "vnew = mul(w, H)"),
    ("X1 ^ {1} if k % 2 else X1", "X1 | {1} if k % 2 else X1"),
    ("U.append(Q)", "U.insert(0, Q)"),
    ("k - 3 if k % 2 else k - 2", "k - 2 if k % 2 else k - 3"),
    ("p - 1 - (p - 1) // (k - 2)", "p - 1 - p // (k - 2)"),
    ("len(U) * (k - 2) + t - 2", "len(U) * (k - 2) + t - 1"),
    ("(1 << (r - 1)) * math.factorial(r)", "(1 << r) * math.factorial(r)"),
)


def integrity(raw):
    need(not raw.startswith(b"#!") and raw.isascii() and b"\r" not in raw, "encoding")
    need(raw.endswith(b"\n") and max(map(len, raw.splitlines())) <= 115, "width")
    for n in ast.walk(ast.parse(raw, feature_version=(3, 9))):
        need(not isinstance(n, (ast.Div, ast.Assert)), "syntax policy")
        need(not (isinstance(n, ast.Constant) and isinstance(n.value, float)), "exact integer arithmetic")


def mutations(raw):
    source = raw.decode("ascii")
    head, tail = source.split("\nCHANGES = ", 1)
    flags = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    dig = hashlib.sha256()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(CHANGES, 1):
            need(head.count(before) == 1 and before != after, "unique mutant " + str(i))
            mutated = head.replace(before, after, 1) + "\nCHANGES = " + tail
            path = Path(tmp).joinpath("m%02d.py" % i)
            path.write_bytes(mutated.encode("ascii"))
            ast.parse(path.read_bytes())
            run = subprocess.run(flags + [str(path), "--probe"], capture_output=True, timeout=30)
            need(run.returncode == 23 and run.stdout.startswith(b"REJECT ") and not run.stderr,
                 "surviving or invalid mutant " + str(i) + ": " + repr((run.stdout, run.stderr)))
            dig.update(("%02d " % i).encode("ascii") + run.stdout)
    print("physical source mutants", len(CHANGES), "killed", len(CHANGES), dig.hexdigest())


def main():
    mode = sys.argv[1:]
    if mode == ["--probe"]:
        try:
            probe()
        except ValueError as err:
            print("REJECT", str(err))
            return 23
        print("PASS probe")
        return 0
    raw = Path(__file__).read_bytes()
    integrity(raw)
    if mode == ["--mutations"]:
        probe()
        mutations(raw)
    elif not mode:
        full()
    else:
        raise SystemExit("usage: python verify.py [--mutations]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
