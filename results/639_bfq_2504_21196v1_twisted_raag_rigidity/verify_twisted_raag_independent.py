"""Independent finite audits. No input files. Integers encode vectors by low bit first."""
import ast
import collections
import itertools as it
import os
from pathlib import Path
import subprocess
import sys
import tempfile


class Mismatch(Exception):
    pass


def ck(b, label):
    if not b:
        raise Mismatch(label)


def bit(x, i):
    return (x >> i) & 1


def supp(x):
    return [i for i in range(x.bit_length()) if bit(x, i)]


def weight(x):
    return bin(x).count("1")


def rowq(a, b, directed, s, n):
    p, q = 1 - 2 * bit(s, a), 1 - 2 * bit(s, b)
    r = [0] * n
    r[a] = 1 + p * q if directed else 1 - q  # @01
    r[b] = p - 1  # @02
    return r


def relation(a, b, directed):
    a, b = 1 + a, 1 + b
    if directed:
        return [a, b, a, -b]  # @03
    return [a, b, -a, -b]  # @04


def wordrow(w, s, n):
    r, sign = [0] * n, 1
    for g in w:
        j = abs(g) - 1
        z = 1 - 2 * bit(s, j)
        r[j] += sign if g > 0 else -sign * z  # @05
        sign *= z
    ck(sign == 1, "relator sign")
    return r


def qrank(rows, n):
    # Fraction-free forward elimination. Entries stay integral, pivots nonzero over Q.
    rows = [r[:] for r in rows]
    h = 0
    for j in range(n):
        p = next((t for t in range(h, len(rows)) if rows[t][j]), None)
        if p is None:
            continue
        rows[p], rows[h] = rows[h], rows[p]
        for i in range(h + 1, len(rows)):
            p, q = rows[h][j], rows[i][j]
            rows[i] = [p * x - q * y for x, y in zip(rows[i], rows[h])]
        h += 1
    return h


def cup(w, x, y):
    # Upper unitriangular lift (u,v,z); central extension cocycle u*v'.
    u, v, z = 0, 0, 0
    for g in w:
        j = abs(g) - 1
        a, b = bit(x, j), bit(y, j)
        invterm = a & b if g < 0 else 0  # @06
        z ^= invterm ^ (u & b)  # @07
        u ^= a
        v ^= b
    ck(u == v == 0, "closed relator")
    return z


def span(vs):
    out = {0}
    for v in vs:
        out |= {q ^ v for q in out}
    return out


def act(cols, v):
    out = 0
    for j in supp(v):
        out ^= cols[j]
    return out


def prod(a, b):
    return tuple(act(a, v) for v in b)


def comp(n):
    return list(it.combinations(range(n), 2))


def ext(x, y, pairs):
    return sum(((bit(x, i) & bit(y, j)) ^ (bit(x, j) & bit(y, i))) << k  # @08
               for k, (i, j) in enumerate(pairs))


def decode(n, types):
    edges = []
    for (i, j), t in zip(comp(n), types):
        if t:
            a, b = (j, i) if t == 3 else (i, j)  # @09
            edges.append((a, b, t != 1))
    return edges


def mix(n, types, thorough=True):
    E = decode(n, types)
    N = [0] * n
    tail, head, und = 0, 0, 0
    for a, b, d in E:
        N[a] |= 1 << b
        N[b] |= 1 << a
        if d:
            tail |= 1 << a  # @10
            head |= 1 << b  # @11
        else:
            und |= (1 << a) | (1 << b)
    iso = sum(1 << i for i, v in enumerate(N) if not v)  # @12
    special = not (head & (tail | und))  # @13
    words = [relation(a, b, d) for a, b, d in E]
    expected = {head | v for v in range(1 << n) if not v & ~iso} if special else set()  # @14
    sig = set()
    for s in range(1 << n):
        R = [rowq(a, b, d, s, n) for a, b, d in E]
        if thorough:
            ck(R == [wordrow(w, s, n) for w in words], "crossed word vs closed form")
        if qrank(R, n) == 0:
            sig.add(s)
    ck(sig == expected, "affine marked set")
    if thorough:
        pairs = list(it.product(range(1 << n), repeat=2))
    else:
        pairs = [(1 << i, 1 << j) for i in range(n) for j in range(i, n)]
    for x, y in pairs:
        for (a, b, d), w in zip(E, words):
            cross = (bit(x, a) & bit(y, b)) ^ (bit(x, b) & bit(y, a))  # @15
            diag = d & bit(x, a) & bit(y, a)  # @16
            ck(cup(w, x, y) == cross ^ diag, "central extension cup")
    if not special:
        return None
    base = [1 << i for i in range(n)]
    full = range(1 << n)
    ff = [x for x in full if all(not cup(w, x, x) for w in words)]
    ck(set(ff) == {x for x in full if not (x & tail)}, "F by squaring")
    ck(sig <= set(ff), "mark in F")
    F = [x for x in base if x in ff]
    def vec(x, y):
        return sum(cup(w, x, y) << k for k, w in enumerate(words))
    w0 = span(vec(x, y) for x in F for y in F)  # @17
    w1 = span(vec(x, y) for x in F for y in base)  # @18
    layers = [bit(tail, a) + bit(tail, b) for a, b, d in E]  # @19
    ck(w0 == span(1 << k for k, j in enumerate(layers) if j == 0), "weight zero")
    ck(w1 == span(1 << k for k, j in enumerate(layers) if j <= 1), "weight one")
    for x in base:
        ck(vec(x, x) in w1, "alternating after grading")
    for k, (i, j) in enumerate(comp(n)):
        u = vec(1 << i, 1 << j)
        ck(bool(u) == bool(types[k]) and weight(u) <= 1, "nonedge kernel")
    satellites = [(i, j) for i in range(n) for j in supp(head) if i != j and N[i] and
                  not bit(N[j], i) and not (N[i] & ~N[j])]  # @20
    alternate = [(i, j) for j in supp(head) for i in range(n) if j != i and not bit(N[i], j)
                 and (N[i] & N[j]) and all(bit(N[j], u) for u in supp(N[i]))]
    ck(set(alternate) == set(satellites), "distance-two satellite")
    for i, j in satellites:
        # Nielsen replacement v'=vw for satellite i=v, head j=w.
        # For each u in N(v), conjugation on u is +/-1 for v and -1 for w.
        # Check both local conjugation actions and both inverse free substitutions.
        old = -1 if bit(head, i) else 1
        new = -old  # @21
        for u in supp(N[i]):
            ck((u, j, True) in E, "shared neighbor is inverted")
            ck(((u, i, True) in E) == (old == -1), "old edge relation")
            ck(old * -1 == new and new * -1 == old, "Nielsen actions")
        ck(freered((1, 2, -2)) == (1,) and freered((1, -2, 2)) == (1,), "inverse substitutions")
        fresh = head ^ (1 << i)  # @22
        oldcount = sum(bit(head, a) + bit(head, b) for a, b, d in E)
        newcount = sum(bit(fresh, a) + bit(fresh, b) for a, b, d in E)
        ck(abs(oldcount - newcount) == weight(N[i]) > 0, "different arrow counts")
    edge = sum((1 << k) for k, t in enumerate(types) if t)
    return edge, tail, head, iso, tuple(sorted(sig)), bool(satellites)


def freered(word):
    out = []
    for g in word:
        if out and out[-1] == -g:
            out.pop()
        else:
            out.append(g)
    return tuple(out)


def graph(n, e, c):
    nb = [0] * n
    for k, (i, j) in enumerate(comp(n)):
        if bit(e, k):
            nb[i] |= 1 << j
            nb[j] |= 1 << i
    limits = []
    for j in range(n):
        ok = lambda i: bit(c, i) == bit(c, j) and not (nb[i] & ~(nb[j] | (1 << j)))  # @23
        limits.append(sum(1 << i for i in range(n) if ok(i)))
    for j in range(n):
        for i in supp(limits[j]):
            ck(limits[i] & ~limits[j] == 0, "transitivity")
    return limits


def pat(A, lim):
    return all(not (v & ~lim[j]) for j, v in enumerate(A))  # @24


def colors(A, c, d):
    return all(v & ~(d if bit(c, j) else ~d) == 0 for j, v in enumerate(A))


def tangent(M, e, pairs):
    for k, (j, l) in enumerate(pairs):
        if not bit(e, k):
            image = ext(M[j], 1 << l, pairs) ^ ext(1 << j, M[l], pairs)  # @25
            if e & image:
                return False
    return True


def sends(A, e, ep, pairs):
    if weight(e) != weight(ep):
        return False
    return all(not (ext(A[i], A[j], pairs) & ep) for k, (i, j) in enumerate(pairs) if not bit(e, k))  # @26


def inverse(A):
    n = len(A)
    tab = {act(A, v): v for v in range(1 << n)}
    return tuple(tab[1 << j] for j in range(n)) if len(tab) == 1 << n else None


def factor(A, ai, lim, lip, e, ep, c, cp, pairs):
    n = len(A)
    I = tuple(1 << i for i in range(n))
    blocks = sorted({sum(1 << i for i in supp(lip[j]) if bit(lip[i], j)) for j in range(n)})  # @27
    owner = []
    used = set()
    qs = []
    for i in range(n):
        Q = tuple(A[i] if bit(v, i) else 0 for v in ai)  # @28
        ck(prod(Q, Q) == Q and pat(Q, lip) and len(span(Q)) == 2, "projector")
        which = []
        for C in blocks:
            diag = span(Q[j] & C for j in supp(C))  # @29
            ck(len(diag) <= 2, "block rank")
            if len(diag) == 2:
                which.append(C)
        ck(len(which) == 1, "idempotent rank budget")
        C = which[0]
        avail = [j for j in supp(C) if j not in used]
        ck(bool(avail), "block cardinality")
        j = avail[0]
        used.add(j)
        owner.append(1 << j)
        qs.append(Q)
    for i, Q in enumerate(qs):
        for j, R in enumerate(qs):
            if i != j:
                ck(not any(prod(Q, R)), "orthogonal projectors")
    for j in range(n):
        ck(act(tuple(q[j] for q in qs), (1 << n) - 1) == I[j], "complete projectors")
    P = tuple(owner)
    pi = inverse(P)
    hp = prod(A, pi)  # @30
    h = prod(pi, A)  # @31
    ck(pat(hp, lip) and pat(h, lim), "pattern factors")
    ck(pat(inverse(h), lim) and prod(P, h) == A, "A=P H")
    ck(colors(P, c, cp) and sends(P, e, ep, pairs), "graph permutation")
    return P, h


def main_tests():
    ck(decode(2, (2,)) == [(0, 1, True)] and decode(2, (3,)) == [(1, 0, True)], "arrow convention")
    ck(qrank([[2, -2], [1, -1]], 2) == 1 and qrank([[2, 2], [2, -2]], 2) == 2, "rational rank")
    cnt = collections.Counter()
    for n in range(4):
        pairs = comp(n)
        ec = range(1 << len(pairs))
        cc = range(1 << n)
        records = []
        for t in it.product(range(4), repeat=len(pairs)):
            r = mix(n, t)
            cnt["mixed_0to3"] += 1
            if r is not None:
                records.append(r)
                cnt["special_0to3"] += 1
        limits = {(e, c): graph(n, e, c) for e in ec for c in cc}
        mats = []
        for A in it.product(cc, repeat=n):
            ai = inverse(A)
            if ai is not None:
                mats.append((A, ai))
            for e in ec:
                d = tangent(A, e, pairs)
                for c in cc:
                    if colors(A, c, c):
                        ck(d == pat(A, limits[e, c]), "D vs domination")
                        cnt["color_linear_deriv_tests"] += 1
                        if ai is not None and pat(A, limits[e, c]):
                            ck(pat(ai, limits[e, c]) and sends(A, e, e, pairs), "pattern unit")
        wanted = collections.defaultdict(list)
        for r in records:
            wanted[r[:2]].append(r)
        for A, ai in mats:
            for e in ec:
                for ep in ec:
                    if not sends(A, e, ep, pairs):
                        continue
                    for c in cc:
                        # The image of the sum need not have full support: recover color by union of columns.
                        cp = 0
                        for j in supp(c):
                            cp |= A[j]  # @32
                        ck(supp(cp) == sorted({i for j in supp(c) for i in supp(A[j])}), "color support")
                        if not colors(A, c, cp):
                            continue
                        P, h = factor(A, ai, limits[e, c], limits[ep, cp], e, ep, c, cp, pairs)
                        cnt["colored_factorizations"] += 1
                        for _, _, head, iso, sig, sat in wanted[e, c]:
                            if sat:
                                continue
                            ck((act(h, head) ^ head) & ~iso == 0, "head modulo isolated")
                            image = {act(A, x) for x in sig}
                            for _, _, dest, di, dsig, _ in wanted[ep, cp]:
                                if image == set(dsig):
                                    ck(act(P, head) == dest and act(P, iso) == di, "marked mixed isomorphism")
                                    cnt["marked_comparisons_pass"] += 1
    # Every labelled 4-vertex mixed graph, independent of graph-isomorphism enumeration.
    for t in it.product(range(4), repeat=6):
        r = mix(4, t, False)
        cnt["mixed_4"] += 1
        if r is not None:
            cnt["special_4"] += 1
            cnt["with_satellite_4"] += int(r[-1])
    return ";".join("%s=%d" % (k, cnt[k]) for k in sorted(cnt))


CHANGES = [
    ("1 + p * q", "1 - p * q"), ("p - 1", "1 - p"), ("[a, b, a, -b]", "[b, a, b, -a]"),
    ("[a, b, -a, -b]", "[a, -b, -a, b]"), ("-sign * z", "-sign"), ("a & b if", "0 if"),
    ("u & b", "u & a"), ("bit(y, i)", "bit(y, j)"), ("t == 3", "t == 2"),
    ("1 << a", "1 << b"), ("1 << b", "1 << a"), ("if not v", "if v"),
    ("(tail | und)", "tail"), ("head | v", "v"), ("bit(y, b)", "bit(y, a)"),
    ("bit(y, a)", "bit(y, b)"), ("in F for y in F", "in F for y in base"),
    ("in F for y in base", "in F for y in F"), ("+ bit(tail, b)", "+ bit(tail, a)"),
    ("not (N[i] & ~N[j])", "not (N[j] & ~N[i])"), ("-old", "old"), ("^ (1 << i)", "| (1 << i)"),
    ("nb[j] | (1 << j)", "nb[j]"), ("v & ~lim[j]", "v & lim[j]"),
    ("ext(1 << j, M[l], pairs)", "0"), ("if not bit(e, k)", "if bit(e, k)"),
    ("bit(lip[i], j)", "bit(lip[j], i)"), ("bit(v, i)", "bit(v, 0)"),
    ("Q[j] & C", "Q[j]"), ("prod(A, pi)", "prod(pi, A)"), ("prod(pi, A)", "prod(A, pi)"),
    ("cp |= A[j]", "cp ^= A[j]"),
]


def stamp():
    f = sys.flags
    return "%d:%d:%d" % (f.dont_write_bytecode, f.no_site, f.optimize)


def mutate():
    src = Path(__file__).read_bytes()
    ck(src.isascii() and b"\r" not in src and src.endswith(b"\n"), "ASCII LF")
    lines = src.decode("ascii").splitlines()
    ck(max(map(len, lines)) <= 115 and not lines[0].startswith("#!"), "width and header")
    nodes = list(ast.walk(ast.parse(src)))
    ck(not any(isinstance(x, (ast.Assert, ast.Div)) for x in nodes), "static nodes")
    ck(not any(isinstance(x, ast.Constant) and type(x.value).__name__ == "float" for x in nodes), "literals")
    opts = (["-B"] if sys.flags.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    opts += ["-O"] * sys.flags.optimize
    env = dict(os.environ, AUDIT_EXPECT=stamp())
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp, "edited.py")
        for k, (old, new) in enumerate(CHANGES, 1):
            marker = "# @%02d" % k
            picks = [i for i, s in enumerate(lines) if s.endswith(marker)]
            ck(len(picks) == 1 and lines[picks[0]].count(old) == 1, "unique mutation %d" % k)
            copy = lines[:]
            copy[picks[0]] = copy[picks[0]].replace(old, new)
            f.write_bytes(("\n".join(copy) + "\n").encode("ascii"))
            run = subprocess.run([sys.executable] + opts + [str(f), "--child"], env=env, capture_output=True)
            ck(run.returncode == 19 and not run.stderr and
               run.stdout.startswith(("MATH-REJECT " + stamp() + " ").encode()), "mutation %d: %r" %
               (k, (run.returncode, run.stdout[-120:], run.stderr[-200:])))
            label = run.stdout.decode("ascii").strip().split(" ", 2)[2]
            print("M%02d %s" % (k, label))
    print("mathematical single-line mutations rejected=%d" % len(CHANGES))


if __name__ == "__main__":
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:] == ["--child"]:
        if stamp() != os.environ.get("AUDIT_EXPECT"):
            sys.exit(91)
        try:
            print(main_tests())
        except Mismatch as err:
            print("MATH-REJECT " + stamp() + " " + str(err))
            sys.exit(19)
    elif len(sys.argv) == 1:
        print(main_tests())
    else:
        sys.exit(2)
