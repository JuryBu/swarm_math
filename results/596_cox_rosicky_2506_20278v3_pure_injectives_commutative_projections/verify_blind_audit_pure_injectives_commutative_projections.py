"""Independent finite checks. No input files or network. Run with -B -S, optionally -O and/or --mutate."""
import collections
import itertools
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def ck(test, label):
    if not test:
        raise Mismatch(label)


def pprod(n, k):
    return itertools.product(range(n), repeat=k)


def d_axioms(p, q):
    return all(p[a] == a and q[b] == b and q[a] == p[b] for a, b in zip(p, q))


def finite_pp(p, q, old):
    # Complete positive atomic diagram, with old variables pinned. In a FINITE T
    # this single pp test implies reflection of every finite pp system by substitution.
    n = len(p)
    free = [x for x in range(n) if x not in old]
    for guess in itertools.product(old, repeat=len(free)):
        val = dict(zip(free, guess))
        val.update((x, x) for x in old)
        if all(p[val[x]] == val[p[x]] and q[val[x]] == val[q[x]] for x in range(n)):
            return True
    return False


def criterion(p, q, old):
    n = len(p)
    nonempty = not n or bool(old)  # m01
    inside = {(p[x], q[x]) for x in old}  # m02
    needed = {(a, b) for a, b in zip(p, q) if a in old and b in old}  # m03
    return nonempty and needed == inside  # m04


def table(p, q, old, counts):
    if not p:
        return {}
    fixed = p[q[min(old)]]  # m05
    witness = {(p[i], q[i]): i for i in sorted(old)}
    r = {}
    for x, (u, v) in enumerate(zip(p, q)):
        b = q[u]  # m06
        if x in old:
            row, image = 0, x  # m07
        elif b not in old:
            row, image = 1, fixed  # m08
        elif u in old and v in old:
            row, image = 2, witness[u, v]  # m09
        elif u in old:
            row, image = 3, u  # m10
        elif v in old:
            row, image = 4, v  # m11
        else:
            row, image = 5, b  # m12
        counts[row] += 1
        r[x] = image
    return r


def exhaustive():
    tally = []
    rows = collections.Counter()
    for n in range(5):
        ids = [s for s in pprod(n, n) if all(s[s[i]] == s[i] for i in range(n))]
        acts = subs = pure = multibase = 0
        for p, q in itertools.product(ids, repeat=2):
            if not d_axioms(p, q):
                continue
            acts += 1
            multibase += len({q[u] for u in p}) > 1
            for mask in range(1 << n):
                a = {i for i in range(n) if (mask >> i) & 1}
                if any(p[i] not in a or q[i] not in a for i in a):
                    continue
                subs += 1
                ok = finite_pp(p, q, a)
                ck(ok == criterion(p, q, a), "canonical pp vs incidence")
                if ok:
                    pure += 1
                    verify_table(p, q, a, rows)
        tally.append((n, acts, subs, pure, multibase))
    # Test a five-row nontrivial choice in a disjoint union of two four-element regular acts.
    p = (0, 1, 0, 1, 4, 5, 4, 5, 1)
    q = (0, 0, 2, 2, 4, 4, 6, 6, 2)
    ck(d_axioms(p, q), "extended example")
    for a in ({0, 1, 2, 3}, {0, 1}, {0, 2}, {0}, {0, 1, 2, 8}):
        ck(finite_pp(p, q, a) == criterion(p, q, a), "large finite diagram")
        verify_table(p, q, a, rows)
    ck(set(rows) == set(range(6)), "all rows exercised")
    return tally, sorted(rows.items())


def verify_table(p, q, a, rows):
    r = table(p, q, a, rows)
    ck(all(r[t] in a for t in r) and all(r[t] == t for t in a), "table retraction image/pins")
    for f in (p, q, tuple(p[v] for v in q)):
        ck(all(r[f[x]] == f[r[x]] for x in r), "table equivariance")


def star(k):
    # 0=b; 1..k are old; k+1=u; k+2..2k+1 are edges.
    u = k + 1
    p = [0] * (k + 1) + [u] + [u] * k  # m13
    q = [0] + list(range(1, k + 1)) + [0] + list(range(1, k + 1))  # m14
    r = list(range(k + 1)) + [0] + list(range(1, k + 1))  # m15
    return p, q, r, set(range(k + 1)), u


def neigh(p, q, old, u):
    return {v for a, v in zip(p, q) if a == u and v in old}  # m16


def hom(f, dom, tar):
    return all(f[a[x]] == c[f[x]] for a, c in zip(dom, tar) for x in range(len(f)))


def sizes():
    counts = []
    for k in (1, 2, 7, 31):
        p, q, r, a, u = star(k)
        ck(d_axioms(p, q) and set(q[x] for x in p) == {0}, "star algebra")
        ck(set(r) == a and all(r[i] == i for i in a) and hom(r, (p, q), (p, q)), "star split")
        ck(neigh(p, q, a, u) == a and len(a) == k + 1, "star neighbour count")
        # Adjoin an extra old right vertex and identify old v_i by residue mod 2.
        # Compute the set pushout by explicit classes in disjoint union T + A'.
        h = [0] + [1 + (i % 2) for i in range(1, k + 1)]  # m17
        c, d = [0] * 4, list(range(4))
        ck(hom(h, (p, q), (c, d)), "base change map")
        blocks = [{("a", v)} for v in range(4)] + [{("t", x)} for x in range(u, len(p))]
        for i in a:
            blocks[h[i]].add(("t", i))
        lookup = {x: j for j, block in enumerate(blocks) for x in block}
        action = []
        for ft, fa in ((p, c), (q, d)):
            images = []
            for block in blocks:
                vals = {lookup[(s, (ft if s == "t" else fa)[x])] for s, x in block}
                ck(len(vals) == 1, "pushout map well-defined")
                images.append(next(iter(vals)))
            action.append(images)
        pp, qq = action
        emb = [lookup["t", x] for x in range(len(p))]
        ck(len(set(emb[u:])) == len(p) - u and set(emb[u:]).isdisjoint(range(4)), "unique new lifts")
        ns = neigh(pp, qq, set(range(4)), emb[u])
        ck(ns == {h[x] for x in a}, "pushout exact old image")
        rr = list(range(4)) + [h[r[i]] for i in range(u, len(p))]  # m18
        ck(hom(rr, action, (c, d)), "pushout retraction")
        # Arrow retract of the larger inclusion restricted to first old right vertices:
        # collapse all omitted v_i to b and x_i to u. Both image and complement tested.
        m = min(2, k)
        lp, lq, lr, la, lu = star(m)
        sec = list(range(m + 1)) + [u] + list(range(u + 1, u + m + 1))  # m19
        ret = [i if i <= m else 0 for i in range(k + 1)] + [lu]
        ret += [lu + i if i <= m else lu for i in range(1, k + 1)]  # m20
        ck(hom(sec, (lp, lq), (p, q)) and hom(ret, (p, q), (lp, lq)), "arrow retract maps")
        ck([ret[i] for i in sec] == list(range(len(lp))), "arrow retract identity")
        ck(all((x in la) == (sec[x] in a) for x in range(len(sec))), "arrow pullback on old/new")
        ck({sec[t] for t in neigh(lp, lq, la, lu)} <= neigh(p, q, a, sec[lu]), "retract bound")
        counts.append((k, len(ns), len(la)))
    # Successor chain: initial old right part, star, then duplicate every edge;
    # final-to-middle collapses copies, middle-to-initial is the star splitting.
    p, q, r, a, u = star(7)
    ep = p + [u] * 7
    eq = q + list(range(1, 8))
    mid = list(range(len(p))) + list(range(u + 1, u + 8))  # m21
    back = [r[i] for i in mid]
    ck(hom(mid, (ep, eq), (p, q)) and hom(back, (ep, eq), (p, q)), "successor composition")
    ck(mid[:len(p)] == list(range(len(p))) and back[:len(r)] == r, "chain compatibility")
    ck(neigh(ep, eq, a, u) == neigh(p, q, a, u), "birth bound")
    return counts


LETTERS = "UVMN"


def left(x):
    t, i = x
    return (i >= 0) == (t in "UV")


def orient(x, y):
    return (x, y) if left(x) else (y, x)


def model(k):
    data = {(t, i) for t in LETTERS for i in range(k)}
    markers = {(t, i) for t in LETTERS for i in (-1, -2)}
    e = set()
    for i in range(k):
        e.add((("U", i), ("M", i)))  # m22
        e.add((("V", i), ("M", i)))  # m23
        e.add((("V", i), ("N", i)))  # m24
        for j in range(k):
            if i != j:  # m25
                e.add((("U", j), ("N", i)))
        for t in LETTERS:
            for idx in (-1, -2):  # m26
                e.add(orient((t, i), (t, idx)))
    return data | markers, e


def colours(universe, relation):
    groups = {}
    for t in LETTERS:
        def valid(x):
            for marker in ((t, -1), (t, -2)):
                pair = (x, marker) if t in "UV" else (marker, x)  # m27
                if pair not in relation:
                    return False
            return True
        groups[t] = {x for x in universe if valid(x)}
    return groups


def f_reln(g, edges):
    ans = {}
    for a, b in itertools.product(g["U"], repeat=2):
        sol = {(m, v, n) for m, v, n in itertools.product(g["M"], g["V"], g["N"])
               if (a, m) in edges and (v, m) in edges and (v, n) in edges and (b, n) in edges}
        if sol:
            ans[a, b] = sol
    return ans


def check_colours(k, universe, edges):
    g = colours(universe, edges)
    ck(all(g[t] == {(t, i) for i in range(k)} for t in LETTERS), "exact colours")
    ans = f_reln(g, edges)
    oracle = {(("U", i), ("U", j)): {(("M", i), ("V", i), ("N", i))}
              for i in range(k) for j in range(k) if i != j}
    ck(ans == oracle, "pp inequality and unique path")
    return len(ans)


def graphs():
    stats = []
    for k in (0, 1, 2, 3, 5):
        v, e = model(k)
        ck(len(v) == 4 * k + 8, "markers")
        ck(len(e) == k * k + 10 * k and all(left(l) and not left(r) for l, r in e), "typed graph")
        count = check_colours(k, v, e)
        # A separate edge copy for the one-sorted act. Products of all pairs of
        # the three nonidentity operations must send every element to the SAME base.
        b = ("base",)
        edges = {("edge", l, r) for l, r in e}
        dom = edges | v | {b}
        p = {x: x[1] if x in edges else b for x in dom}  # m28
        q = {x: x[2] if x in edges else b for x in dom}  # m29
        z = dict.fromkeys(dom, b)
        ck(all(f[h[x]] == b for f, h in itertools.product((p, q, z), repeat=2) for x in dom), "S products")
        er = {(p[x], q[x]) for x in dom}  # m30
        ck(er == e | {(b, b)}, "S exact support")
        ck(check_colours(k, dom, er) == count, "S marker safety")
        stats.append((k, len(e), count))
    return stats


def closure(n, covers):
    r = set(covers) | {(i, i) for i in range(n)}
    while True:
        nxt = r | {(a, c) for a, b in r for b2, c in r if b == b2}
        if nxt == r:
            return r
        r = nxt


def kind(t, rel, x, y, z):
    if (x, t) not in rel:
        return "0"
    flag = ((y, t) in rel, (z, t) in rel)  # m31
    return {(False, False): "E", (True, False): "L", (False, True): "R", (True, True): "1"}[flag]


def transition(k, h, s):
    if k == h:
        return s
    if h == "1":
        return "*"  # m32
    if k == "E" and h in ("L", "R"):
        idx = 0 if h == "L" else 1  # m33
        return s[idx]
    raise Mismatch("impossible transition")


def posets():
    graphs0 = ((3, [(0, 1), (0, 2)]),
               (4, [(0, 1), (0, 2), (1, 3), (2, 3)]),
               (5, [(0, 2), (1, 2), (1, 3), (3, 4)]),
               (6, [(0, 3), (1, 2), (2, 3), (2, 4), (3, 5), (4, 5)]))
    v, e = model(3)
    levels = {"0": set(), "E": e, "L": {s for s in v if left(s)}, "R": {s for s in v if not left(s)},
              "1": {"*"}}
    stats = []
    for n, covers in graphs0:
        rel = closure(n, covers)
        tests = forks = 0
        for x, y, z in itertools.permutations(range(n), 3):
            if (x, y) not in rel or (x, z) not in rel or (y, z) in rel or (z, y) in rel:
                continue
            forks += 1
            k = [kind(t, rel, x, y, z) for t in range(n)]
            ck((k[x], k[y], k[z]) == ("E", "L", "R"), "recover span")
            for a, b in rel:
                for s in levels[k[a]]:
                    val = transition(k[a], k[b], s)
                    ck(val in levels[k[b]], "map typed")
                    if a == b:
                        ck(val == s, "identity")
                    for c in range(n):
                        if (b, c) in rel:
                            out = transition(k[b], k[c], val)
                            ck(out == transition(k[a], k[c], s), "functoriality")
                            tests += 1
            relation = {(transition(k[x], k[y], s), transition(k[x], k[z], s)) for s in levels[k[x]]}
            ck(check_colours(3, v, relation) == 6, "lifted graph obstruction")
        stats.append((n, forks, tests))
    return stats


def renaming():
    # A finite surrogate of I infinite: pin one old index; allocate distinct
    # fresh indices for the rest of the witness support, including edge endpoints.
    bigv, bige = model(4)
    smv, sme = model(3)
    count = 0
    for pin in range(3):
        for support in itertools.combinations(range(4), 3):
            if pin not in support:
                continue
            rho = dict(zip(sorted(set(support) - {pin}), sorted(set(range(3)) - {pin})))
            rho[pin] = pin  # m34

            def ren(v):
                t, i = v
                return (t, i if i < 0 else rho[i])

            used = {v for v in bigv if v[1] < 0 or v[1] in support}
            for s in used:
                ck(ren(s) in smv, "rename sorts")
                if s[1] in (-1, -2, pin):
                    ck(ren(s) == s, "fixed pins")
            for l, r in bige:
                if l in used and r in used:
                    ck((ren(l), ren(r)) in sme, "rename edge operations")
                    if all(a[1] in (-1, -2, pin) for a in (l, r)):
                        ck((ren(l), ren(r)) == (l, r), "fixed edge pins")
                    count += 1
    return count


def suite():
    return sizes(), graphs(), posets(), renaming(), exhaustive()


# Each pair edits ONE physical formula in an independently executed temporary copy.
EDITS = (
    ("not n or bool(old)", "bool(old)"),
    ("for x in old", "for x in range(n)"),
    ("a in old and b in old", "a in old or b in old"),
    ("nonempty and", "nonempty or"),
    ("p[q[min(old)]]", "min(old)"),
    ("q[u]", "u"),
    ("0, x", "0, fixed"),
    ("1, fixed", "1, b"),
    ("2, witness[u, v]", "2, b"),
    ("3, u", "3, v"),
    ("4, v", "4, u"),
    ("5, b", "5, u"),
    ("[u] * k", "[0] * k"),
    ("+ [0] +", "+ [u] +"),
    ("+ [0] +", "+ [k] +"),
    ("a == u", "a != u"),
    ("[0] +", "[1] +"),
    ("h[r[i]]", "0"),
    ("[u] +", "[0] +"),
    ("else lu for", "else 0 for"),
    ("u + 1, u + 8", "u, u + 7"),
    ('("U", i)', '("V", i)'),
    ('("M", i)', '("N", i)'),
    ('("V", i)', '("U", i)'),
    ("i != j", "i == j"),
    ("(-1, -2)", "(-1,)"),
    ('t in "UV"', 't in "UM"'),
    ("x[1]", "x[2]"),
    ("else b", "else x"),
    ("(p[x], q[x])", "(q[x], p[x])"),
    ("(y, t) in rel", "(t, y) in rel"),
    ('return "*"', "return s"),
    ('h == "L"', 'h == "R"'),
    ("= pin", "= (pin + 1) % 3"),
)


def mutate():
    with open(__file__, "rb") as fp:
        lines = fp.read().decode("ascii").splitlines(keepends=True)
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    parent = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    ck(parent[:2] == (1, 1), "mutation requires -B -S")
    spec = ":".join(map(str, map(int, parent)))
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(EDITS, 1):
            ident = "m%02d" % i
            [idx] = [j for j, l in enumerate(lines) if l.endswith("  # " + ident + "\n")]
            line = lines[idx]
            ck(line.count(before) == 1, "nonunique edit " + ident)
            changed = lines[:]
            changed[idx] = line.replace(before, after)
            dest = os.path.join(tmp, ident + ".py")
            with open(dest, "wb") as fp:
                fp.write("".join(changed).encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [dest, "--worker", spec], capture_output=True)
            ck(proc.returncode == 79 and proc.stdout.startswith(b"MATH:") and not proc.stderr,
               "not mathematically killed: " + ident + " " + repr((proc.returncode, proc.stdout, proc.stderr)))
    return len(EDITS)


def main():
    if sys.argv[1:2] == ["--worker"]:
        actual = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if sys.argv[2] != ":".join(map(str, map(int, actual))):
            sys.exit(78)
        try:
            suite()
        except Mismatch as err:
            print("MATH:", err)
            sys.exit(79)
        return
    result = suite()
    for label, val in zip(("star", "graphs", "posets", "rename", "D"), result):
        print(label, val)
    if sys.argv[1:] == ["--mutate"]:
        print("physical mathematical mutations killed", mutate())
    elif sys.argv[1:]:
        sys.exit("unexpected flags")


if __name__ == "__main__":
    main()
