import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def check(ok, label):
    if not ok:
        raise ValueError("math:" + label)


NEG = (0, 2, 1)
C = ((0, 1, 2), (1, 1, 2), (2, 2, 2))
L = ((0, 1, 2), (1, 1, 1), (2, 2, 2))
R = ((0, 1, 2), (1, 1, 2), (2, 1, 2))
A = (0, 1, 2)


def cprod(x, y):
    return max(x, y)


def left(x, y):
    return x if x else y


def right(x, y):
    return y if y else x


def inv(x):
    return NEG[x]


def join(x, y):
    return inv(cprod(inv(x), inv(y)))


def dom(x):
    return join(x, inv(x))


def over(x, y):
    return join(x, cprod(y, inv(dom(x))))


def pad(x, z):
    return over(x, inv(dom(z)))


def pos(x, z):
    return pad(x, z)


def neg(x, z):
    return pad(inv(x), z)


def binary_flags(x, y, z):
    n = join(neg(x, z), neg(y, z))
    t = cprod(join(pos(x, z), pos(y, z)), inv(n))
    return t, n


def first(word):
    used = set()
    result = []
    for v in word:
        if abs(v) not in used:
            used.add(abs(v))
            result.append(v)
    return tuple(result)


def nf_right(word):
    return first(word[::-1])[::-1]


def wordval(w, a, tab):
    r = 0
    for v in w:
        x = a[abs(v) - 1]
        r = tab[r][x if v > 0 else inv(x)]
    return r


def audit_small():
    for x, y, w in itertools.product(A, repeat=3):
        c = cprod(x, y)
        check((c, left(x, y), right(x, y)) == (C[x][y], L[x][y], R[x][y]), "products")
        check(inv(x) == (0 if not x else 3 - x), "involution")
        check(join(x, y) == (1 if 1 in (x, y) else max(x, y)), "dual")
        check(dom(x) == int(bool(x)), "domain")
        check(over(x, y) == (x or y), "override")
        check(pad(x, y) == (x or (2 if y else 0)), "padding")
        check(pos(x, y) == pad(x, y) and neg(x, y) == pad(inv(x), y), "flags")
        check(inv(inv(x)) == x and inv(0) == 0 and C[x][0] == x, "point")
        check(C[x][y] == C[y][x] and C[x][x] == x and C[C[x][y]][w] == C[x][C[y][w]], "base")
        check(dom(inv(x)) == dom(x) and dom(c) == cprod(dom(x), dom(y)), "support-hom")
        check(dom(dom(x)) == dom(x) and dom(0) == 0, "support-retract")
        check(dom(pad(x, y)) == cprod(dom(x), dom(y)) and pad(x, dom(x)) == x, "pad-retract")
        z = cprod(cprod(dom(x), dom(y)), dom(w))
        check(binary_flags(x, y, z) == (pos(c, z), neg(c, z)), "product-translation")
        check(pos(0, dom(w)) == inv(dom(w)), "empty-translation")
        d = cprod(dom(x), dom(w))
        check(cprod(pos(x, d), neg(x, d)) == inv(d), "disjoint")
        X, Y, W = (pad(v, z) for v in (x, y, w))
        check(cprod(X, join(X, Y)) == X, "absorb")
        check(cprod(X, join(Y, W)) == join(cprod(X, Y), cprod(X, W)), "distribute")
        for op in (L, R):
            check(op[op[x][y]][w] == op[x][op[y][w]] and op[x][0] == op[0][x] == x, "monoid")
            check(op[x][x] == x and inv(op[x][y]) == op[inv(x)][inv(y)], "automorphism")
        check(L[L[x][y]][inv(x)] == L[x][y] and R[inv(x)][R[y][x]] == R[y][x], "signed-deletion")
        for tab in (C, L, R):
            check(bool(tab[x][y]) == (bool(x) or bool(y)) and bool(inv(x)) == bool(x), "quotient")
    for image in A:
        check((image == inv(image)) == (image == 0), "fixed-point")
    check(wordval((1,), (1, 0, 2), L) == 1 and wordval((-1,), (1, 0, 2), R) == 2, "projection")
    w = (1, -2, -1, 2)
    check(first(w) == (1, -2) and nf_right(w) == (-1, 2), "signed-forms")


def domain_rows(n):
    return tuple(itertools.product(A, repeat=n))


def signed(n):
    rows = domain_rows(n)
    signed_letters = tuple(range(1, n + 1)) + tuple(range(-n, 0))
    for tab, reduce_word in ((L, first), (R, nf_right)):
        seen = {}
        forms = [()]
        for k in range(1, n + 1):
            for ids in itertools.permutations(range(1, n + 1), k):
                for signs in itertools.product((-1, 1), repeat=k):
                    forms.append(tuple(a * b for a, b in zip(ids, signs)))
        for w in forms:
            vec = tuple(wordval(w, a, tab) for a in rows)
            check(vec not in seen, "nf-injective")
            seen[vec] = w
            for k in signed_letters:
                u = w + (k,)
                r = reduce_word(u)
                check(r in forms, "nf-closed")
                check(all(wordval(u, a, tab) == wordval(r, a, tab) for a in rows), "nf-append")
            u = tuple(-k for k in w)
            check(all(inv(wordval(w, a, tab)) == wordval(u, a, tab) for a in rows), "nf-inversion")
        check(len(seen) == 79, "nf-size")


def addvectors(a, b):
    return bytes(C[x][y] for x, y in zip(a, b))


def cclosure(rows):
    n = len(rows[0])
    base = {bytes(len(rows))}
    base.update(bytes(a[i] for a in rows) for i in range(n))
    fresh = set(base)
    while fresh:
        old = tuple(base)
        nxt = {bytes(inv(v) for v in x) for x in fresh}
        nxt.update(addvectors(x, y) for x in fresh for y in old)
        fresh = nxt - base
        base.update(fresh)
    return base


def mask_body(mask, a):
    return any(a[i] for i in range(len(a)) if (mask >> i) & 1)


def theoretical(rows):
    n = len(rows[0])
    want = set()
    for mask in range(1 << n):
        ids = [i for i in range(n) if (mask >> i) & 1]
        local = [r for r in domain_rows(len(ids)) if any(r)]
        for pattern in itertools.product((1, 2), repeat=len(local)):
            table = dict(zip(local, pattern))
            vec = bytes(table.get(tuple(a[i] for i in ids), 0) for a in rows)
            check(all(bool(v) == mask_body(mask, a) for v, a in zip(vec, rows)), "mask")
            check(vec not in want, "support-unique")
            want.add(vec)
    return want


def check_dnf(rows):
    full = list(rows[1:])
    for bits in range(1 << len(full)):
        for a in rows:
            d = cprod(dom(a[0]), dom(a[1]))
            out = inv(d)
            for k, b in enumerate(full):
                if (bits >> k) & 1:
                    atom = d
                    for x, state in zip(a, b):
                        t, f = pos(x, d), neg(x, d)
                        absent = inv(join(t, f))
                        atom = cprod(atom, (absent, t, f)[state])
                    out = join(out, atom)
            wanted = 0 if not any(a) else (1 if (bits >> full.index(a)) & 1 else 2)
            check(out == wanted, "dnf-interpolation")



def block_values(kind, table, prime, x, y, w):
    def m(a, b):
        return table[a][b]

    def i(a):
        return prime[a]

    def j(a, b):
        return i(m(i(a), i(b)))

    def d(a):
        return j(a, i(a))

    def p(a, b):
        return j(a, m(i(d(b)), i(d(a))))

    laws = [(m(m(x, y), w), m(x, m(y, w))), (m(x, x), x), (i(i(x)), x)]
    if kind in ("L", "R"):
        laws += [(i(m(x, y)), m(i(x), i(y)))]
        if kind == "L":
            laws += [(m(m(x, y), i(x)), m(x, y))]
        else:
            laws += [(m(i(x), m(y, x)), m(y, x))]
        return laws
    laws += [(m(x, y), m(y, x)), (d(0), 0), (d(i(x)), d(x)), (d(m(x, y)), m(d(x), d(y)))]
    laws += [(d(d(x)), d(x)), (d(p(x, y)), m(d(x), d(y))), (p(x, d(x)), x)]
    z = m(m(d(x), d(y)), d(w))
    X, Y, W = (p(v, z) for v in (x, y, w))
    laws += [(m(X, j(X, Y)), X), (m(X, j(Y, W)), j(m(X, Y), m(X, W)))]
    h = m(d(x), d(w))
    laws += [(p(0, d(w)), i(d(w))), (m(p(x, h), p(i(x), h)), i(h))]
    n = j(p(i(x), z), p(i(y), z))
    t = m(j(X, Y), i(n))
    laws += [(p(m(x, y), z), t), (p(i(m(x, y)), z), n)]
    return laws


def independent(kind, table, prime):
    els = tuple(range(len(prime)))
    groups = []
    for x, y, w in itertools.product(els, repeat=3):
        entries = block_values(kind, table, prime, x, y, w)
        if not groups:
            groups = [set() for entry in entries]
        for group, entry in zip(groups, entries):
            group.add(entry)
    cap = prime[0]
    pairs = {(cap, cap)}
    for opt in groups:
        pairs = {(table[a][x], table[b][y]) for a, b in pairs for x, y in opt}
    pairs = {(table[a][cap], table[b][cap]) for a, b in pairs}
    return (all(table[0][x] == x for x in els), all(table[x][0] == x for x in els),
            cap == 0, all(a == b for a, b in pairs))


def audit_independence():
    lzero = ((0, 0), (1, 1))
    rzero = ((0, 1), (0, 1))
    meet = ((0, 1), (1, 1))
    for kind, gen, other in (("C", C, L), ("L", L, R), ("R", R, L)):
        check(all(independent(kind, gen, NEG)), "packed-generator")
        check(independent(kind, L, (1, 0, 2)) == (True, True, False, True), "left-cap")
        tests = [(lzero, (0, 1)), (rzero, (0, 1)), (meet, (1, 0)), (other, NEG)]
        for k, (table, prime) in enumerate(tests):
            wanted = tuple(j != k for j in range(4))
            check(independent(kind, table, prime) == wanted, "independence")

def verify():
    audit_small()
    audit_independence()
    rows = domain_rows(2)
    actual = cclosure(rows)
    expected = theoretical(rows)
    check(actual == expected and len(actual) == 265, "closure")
    check_dnf(rows)
    signed(3)
    print("C: rank=2 exact term vectors=265; full-support Boolean tables=256")
    print("L,R: rank=3 signed forms=79 each; all append and involution transitions checked")
    print("independent 4-equation bases: 3 generators, 12 drop-one countermodels, all assignments")
    print("basic and anchored identities, quotient and fixed-point obstruction: OK")


def cases():
    pairs = [
        ("(0, 2, 1)", "(0, 1, 2)"),
        ("return max(x, y)", "return min(x, y)"),
        ("return x if x else y", "return y if y else x"),
        ("return y if y else x", "return x if x else y"),
        ("return NEG[x]", "return x"),
        ("return inv(cprod(inv(x), inv(y)))", "return cprod(inv(x), inv(y))"),
        ("return join(x, inv(x))", "return cprod(x, inv(x))"),
        ("return join(x, cprod(y, inv(dom(x))))", "return join(y, cprod(x, inv(dom(y))))"),
        ("return over(x, inv(dom(z)))", "return over(x, dom(z))"),
        ("return pad(x, z)", "return pad(inv(x), z)"),
        ("return pad(inv(x), z)", "return pad(x, z)"),
        ("n = join(neg(x, z), neg(y, z))", "n = cprod(neg(x, z), neg(y, z))"),
        ("t = cprod(join(pos(x, z), pos(y, z)), inv(n))", "t = join(pos(x, z), pos(y, z))"),
        ("return t, n", "return n, t"),
        ("if abs(v) not in used:", "if v not in used:"),
        ("used.add(abs(v))", "used.add(v)"),
        ("result.append(v)", "result.append(abs(v))"),
        ("return first(word[::-1])[::-1]", "return first(word)"),
        ("x = a[abs(v) - 1]", "x = a[-abs(v)]"),
        ("r = tab[r][x if v > 0 else inv(x)]", "r = tab[r][x]"),
        ("return bytes(C[x][y] for x, y in zip(a, b))", "return bytes(L[x][y] for x, y in zip(a, b))"),
        ("return any(a[i] for i in range(len(a)) if (mask >> i) & 1)", "return any(a)"),
        ("absent = inv(join(t, f))", "absent = join(t, f)"),
        ("atom = cprod(atom, (absent, t, f)[state])", "atom = cprod(atom, (absent, f, t)[state])"),
        ("out = join(out, atom)", "out = cprod(out, atom)"),
        ("pairs = {(table[a][cap], table[b][cap]) for a, b in pairs}", "pairs = set(pairs)"),
        ("cap = prime[0]", "cap = 0"),
        ("pairs = {(cap, cap)}", "pairs = {(0, 0)}"),
        ("return j(a, m(i(d(b)), i(d(a))))", "return j(a, m(d(b), d(a)))"),
        ("atom = d", "atom = inv(d)"),
        ("out = inv(d)", "out = d"),
    ]
    return pairs


def mutated():
    source = Path(__file__).read_bytes().decode("ascii")
    head, tail = source.split("def cases():", 1)
    kills = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(cases(), 1):
            check(head.count(before) == 1, "ambiguous-source-" + str(i))
            modified = head.replace(before, after) + "def cases():" + tail
            path = os.path.join(tmp, "m" + str(i) + ".py")
            with open(path, "wb") as stream:
                stream.write(modified.encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args.append("-O")
            run = subprocess.run(args + [path], capture_output=True, timeout=40)
            check(run.returncode != 0 and b"ValueError: math:" in run.stderr, "mutant-survived-" + str(i))
            tag = run.stderr.decode("utf8").strip().split("ValueError: math:")[-1]
            print("mutant %02d: %s" % (i, tag))
            kills += 1
    print("physical one-line semantic mutants killed: %d" % kills)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--mutate"]:
        verify()
        mutated()
    elif not sys.argv[1:]:
        verify()
    else:
        raise SystemExit("unexpected arguments")


if __name__ == "__main__":
    main()
