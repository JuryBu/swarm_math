"""Finite witnesses and exact graph/presentation checks. No group-theorem oracle."""
import itertools
import sys
from fractions import Fraction


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def pairs(xs):
    return set(itertools.combinations(sorted(xs), 2))


def relation_set(xs):
    return {(a, b) for a, b in pairs(xs) if b - a > 1}


def span(vals):
    v = {0}
    for x in vals:
        v |= {w ^ x for w in v}
    return v


def pairwise_action(m):
    ident = tuple(range(1, m + 2))
    perm = {}
    for i in range(1, m + 1):
        row = list(ident)
        row[i-1], row[i] = row[i], row[i-1]
        perm[i] = tuple(row)
    def mul(x, y):
        return tuple(x[t-1] for t in y)
    check(all(mul(g, g) == ident for g in perm.values()), 'involution')
    commute = {(i, j) for i, j in pairs(perm) if mul(perm[i], perm[j]) == mul(perm[j], perm[i])}
    check(commute == relation_set(perm), 'Coxeter commutation/noncommutation')
    return ident, perm, mul


def product(*chunks):
    vertex = set().union(*chunks)
    check(len(vertex) == sum(map(len, chunks)), 'factor disjointness')
    rel = set().union(*(relation_set(q) for q in chunks))
    for c, d in itertools.combinations(chunks, 2):
        rel |= {tuple(sorted((x, y))) for x in c for y in d}
    return vertex, rel


def splits():
    u = lambda s: {int(k) for k in s}
    cases = [
        (6, (u('123'), u('56')), (u('12'), u('456')), (u('12'), u('56'))),
        (7, (u('123'), u('567')), (u('12'), u('67'), u('4')), (u('12'), u('67'))),
        (8, (u('1234'), u('678')), (u('123'), u('5678')), (u('123'), u('678'))),
    ]
    for m, lft, rgt, shared in cases:
        lv, lr = product(*lft)
        rv, rr = product(*rgt)
        ev, er = product(*shared)
        check((lv & rv, lr & rr) == (ev, er), 'amalgam intersection')
        check(lv | rv == set(range(1, m+1)) and lr | rr == relation_set(lv | rv), 'full presentation')
        _, pp, mul = pairwise_action(m)
        print('W', m, 'all pairs', len(pairs(pp)), 'commuting', len(lr | rr))
        if m == 8:
            continue
        bits = (1, 2, 2, 8, 8, 4) if m == 6 else (1, 2, 2, 16, 8, 8, 4)
        dims = [span(bits[k-1] for k in group) for group in (lv | rv, lv, rv, ev)]
        need = [16, 16, 16, 16] if m == 6 else [32, 16, 32, 16]
        check(list(map(len, dims)) == need, 'quotient images')
        Q, A, B, C = dims
        def coset(x, subgroup):
            return min(x ^ v for v in subgroup)
        edges = [(coset(x, A), coset(x, B)) for x in sorted({coset(x, C) for x in Q})]
        check(edges == ([(0, 0)] if m == 6 else [(0, 0), (16, 0)]), 'edge incidence')
        check(all((x ^ x) == 0 for x in bits), 'quotient involutions')
        check(all((bits[i-1] ^ bits[j-1]) == (bits[j-1] ^ bits[i-1]) for i, j in lr | rr), 'quotient rels')
        if m == 6:
            check(bits[1] ^ bits[2] == 0, 'witness in kernel')
            image = mul(pp[2], pp[3])
            check(image == (1, 3, 4, 2, 5, 6, 7), 'witness not pure')
            print('s2*s3 has permutation', image)
        print('index', len(Q), 'vertex/edge orders in quotient', need[1:], 'edge endpoints', edges)
    for m in range(6, 13):
        _, pp, _ = pairwise_action(m)
        U = set(pp)
        for i in range(3, m-1):
            S, rel = product(set(range(1, i)), set(range(i+1, m+1)))
            check(S == U - {i} and rel == relation_set(S), 'cut presentation')
            check(all(any(abs(t-x) == 1 for t in S) for x in S), 'no universal finite vertex')
        if m >= 9:
            S, rel = product({1, 2}, {4, 5, 6}, {m-1, m})
            deleted = U - S
            check(deleted <= set(range(3, m-1)) and {4, 6} <= set(range(3, m-1)), 'admissible cuts')
            check(rel == relation_set(S) and len(S) == 7, 'large rank block')
            for j in (4, 6):
                T = set.intersection(*(U-{i} for i in deleted | {j}))
                check(T == S-{j}, 'peripheral intersection')
        print('all rank', m, 'involutions/pairs', m, len(pairs(U)))


def kernel_graphs():
    # After Nielsen, common basis letters p,r represent the embedded edge Z^2.
    def cross(xs, ys):
        return {tuple(sorted((x, y))) for x in xs for y in ys}
    e = cross("px", "r") | cross("p", "ry")
    degrees = sorted(sum(s in edge for edge in e) for s in "pxry")
    check(e == {("p", "r"), ("p", "y"), ("r", "x")} and degrees == [1, 1, 2, 2], 'path RAAG')
    x = cross("px", "ry")
    z = cross("pu", "rv")
    check(x & z == {("p", "r")} and len(x | z) == 7, 'shared coordinate edge in double')
    check(len(set().union(*map(set, x | z))) == 6, 'six vertices in double')
    print('RAAG graphs: four-vertex path; double with six vertices and seven edges')


def chi(xs):
    value = Fraction(0)
    for r in range(len(xs)+1):
        for sub in itertools.combinations(xs, r):
            if all(j - i > 1 for i, j in pairs(sub)):
                value += Fraction((-1)**r, 2**r)
    return value


def euler():
    blocks = [(1, 2, 3), (1, 2, 3, 4), (1, 2, 3, 4, 6, 7, 8), (1, 2, 3, 5, 6, 7, 8), (1, 2, 3, 6, 7, 8)]
    result = list(map(chi, blocks))
    check(result == [Fraction(-1, 4)]*2 + [Fraction(1, 16)]*3, 'clique counts')
    print('virtual Euler characteristics', ','.join(map(str, result)))


def nf(word):
    # Syllables 1,2,3 in V (XOR), and 4 in the other free factor.
    st = []
    for s in word:
        if st and (st[-1] == 4) == (s == 4):
            s ^= st.pop()
        if s:
            st.append(s)
    return tuple(st)


def block():
    a, b, c = 1, 4, 2
    letters = [a, b, c]
    bit = {a: 1, b: 2, c: 2}
    rep = [(), (a,), (c,), (a, c)]
    x, y = (b, c), (a, b, c, a)
    gen = set()
    for q in range(4):
        for s in letters:
            back = rep[q ^ bit[s]][::-1]
            g = nf(rep[q] + (s,) + back)
            if g:
                gen.add(g)
    check(gen == {nf(t) for t in [x, y, x[::-1], y[::-1]]}, 'Schreier basis')
    p = (a, b, a, b)
    check(nf(p) == nf(y + x[::-1]) and nf(p+x) == nf(y), 'Nielsen and inverse')
    t = 0
    axis = []
    for s in p:
        axis.append(t)
        t ^= bit[s]
    check((axis, t) == ([0, 1, 3, 2], 0), 'axis')
    print('B: Schreier basis x=bc, y=abca; p=y*x^-1; labels', axis)


def orbit(x, generators):
    reached = {x}
    todo = [x]
    while todo:
        v = todo.pop()
        for f in generators:
            w = f[v]
            if w not in reached:
                reached.add(w)
                todo.append(w)
    return reached


def red(seq):
    st = []
    for x in seq:
        if st and st[-1] == -x:
            st.pop()
        else:
            st.append(x)
    while len(st) >= 2 and st[0] == -st[-1]:
        st = st[1:-1]
    return tuple(st)


def cyclic_key(seq):
    seq = red(seq)
    check(bool(seq), 'nontrivial circuit')
    inv = tuple(-x for x in reversed(seq))
    return min(s[i:] + s[:i] for s in (seq, inv) for i in range(len(s)))


def covers(k):
    # Coset right B-set on 4*k edges. P is the stabilizer of edge label 0 in this action.
    n = 4*k
    ids = list(range(n))
    a = [t ^ 1 for t in ids]
    c = [t ^ 2 for t in ids]
    b = [-1]*n
    for i in range(k):
        for v, w in [(4*i, 4*((i+1) % k)+2), (4*i+1, 4*i+3)]:
            b[v], b[w] = w, v
    check(all(a[a[t]] == b[b[t]] == c[c[t]] == t and a[c[t]] == c[a[t]] for t in ids), 'B relators')
    check(orbit(0, [a, b, c]) == set(ids), 'index')
    vlabel = [min(orbit(t, [a, c])) for t in ids]
    blabel = [min(t, b[t])+n for t in ids]
    check(all(len(orbit(t, [a, c])) == 4 and b[t] != t for t in ids), 'free vertex actions')
    endpoints = list(zip(vlabel, blabel))
    vertices = set(vlabel+blabel)
    parent = {x: x for x in vertices}
    def root(x):
        while parent[x] != x:
            x = parent[x]
        return x
    chords = []
    for t, (v, w) in enumerate(endpoints):
        v, w = root(v), root(w)
        if v == w:
            chords.append(t)
        else:
            parent[v] = w
    check(len(chords) == 1+n-len(vertices) == 1+k, 'Schreier rank')
    if k == 1:
        check(len(set(vlabel)) == 1 and len(set(blabel)) == 2 and n == 4, 'block quotient')
    seen = set()
    for name, j in [('a', a), ('c', c)]:
        unused = set(ids)
        total = 0
        circuits = []
        while unused:
            start = min(unused)
            path, t = [], start
            for _ in ids:
                path.extend([t, j[t]])
                t = b[j[t]]
                if t == start:
                    break
            check(t == start and len(path) == len(set(path)) and set(path) == orbit(start, [j, b]), 'axis')
            check(set(path) <= unused, 'disjoint D orbits')
            unused -= set(path)
            boundary = set()
            mask = 0
            word = []
            for i, e in enumerate(path):
                v, w = endpoints[e]
                check(endpoints[path[(i+1) % len(path)]][i % 2] == (v, w)[i % 2], 'incidence')
                boundary.symmetric_difference_update((v, w))
                mask ^= 1 << e
                if e in chords:
                    word.append((1 if i % 2 else -1)*(1+chords.index(e)))
            check(not boundary, 'cycle chain')
            total ^= mask
            key = cyclic_key(word)
            check(key not in seen, 'distinct conjugacy classes up to inversion')
            seen.add(key)
            circuits.append((tuple(path), mask, key))
        check(total == (1 << n)-1, 'all-edge mod-two homology')
        print('index', n, 'D_'+name, 'circuits (edges,mask,cyclic key)', circuits, 'sum', total)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    block()
    splits()
    kernel_graphs()
    euler()
    for k in (1, 2, 4):
        covers(k)
    print('PASS')


if __name__ == '__main__':
    main()
