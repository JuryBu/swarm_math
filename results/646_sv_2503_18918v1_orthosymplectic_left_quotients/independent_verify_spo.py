"""Standalone exact checks. Run with Python 3.9 or later. No network or data files."""
import sys
from collections import Counter, defaultdict
from fractions import Fraction as Q
from functools import lru_cache
from itertools import permutations, product
from math import prod


def require(test, label):
    if not test:
        raise ValueError(label)


def sg(a, b):
    return -1 if a * b % 2 else 1


def add(t, v, c=1):
    for k, z in v.items():
        t[k] = t.get(k, 0) + c * z
        if not t[k]:
            del t[k]
    return t


def mm(a, b):
    t = {}
    for (i, j), x in a.items():
        for (k, l), y in b.items():
            if j == k:
                add(t, {(i, l): x * y})
    return t


def bracket(a, b, pa, pb):
    return add(mm(a, b), mm(b, a), -sg(pa, pb))


def symplectic_rows(m):
    g = {(0, 0): 1}
    for j in range(m):
        a, b = 2*j+1, 2*j+2
        g[a, b], g[b, a] = 1, -1
    return g


def matrices(m, n):
    row = 1 + 2*m
    r = 2*n + row
    p = [0]*(2*n+1) + [1]*(2*m)
    g = {(i, i+n): 1 for i in range(n)}
    g.update({(i+n, i): 1 for i in range(n)})
    g.update({(2*n+a, 2*n+b): z for (a, b), z in symplectic_rows(m).items()})
    rows = range(2*n, r)

    @lru_cache(None)
    def d(a, b):
        t = {}
        for j in range(r):
            add(t, {(a, j): g.get((b, j), 0)})
            add(t, {(b, j): g.get((a, j), 0)}, -sg(p[a], p[b]))
        return t

    # Equivariance on the entire natural superspace checks all D-D brackets.
    tests = 0
    for a, b in product(range(r), repeat=2):
        z = d(a, b)
        parity = (p[a]+p[b]) % 2
        za = mm({(j, i): u for (i, j), u in z.items()}, g)
        zb = mm(g, z)
        for (i, j), v in zb.items():
            add(za, {(i, j): v}, sg(parity, p[i]))
        require(not za, "preservation of the form")
        for c, e in product(range(r), repeat=2):
            expected = {}
            for (i, j), u in z.items():
                if j == c:
                    add(expected, d(i, e), u)
                if j == e:
                    add(expected, d(c, i), sg(parity, p[c])*u)
            require(expected == bracket(z, d(c, e), parity, p[c]+p[e]), "D equivariance")
            tests += 1

    for i, j, u, a in product(range(n), range(n), rows, rows):
        x, v = d(i, a), d(j, u)
        expected = add({}, d(i, j), g.get((u, a), 0))
        require(bracket(v, x, p[u], p[a]) == expected, "positive bracket")
        expected = add({}, d(i, j+n), g.get((u, a), 0))
        if i == j:
            add(expected, d(u, a), -1)
        require(bracket(d(j+n, u), x, p[u], p[a]) == expected, "opposite bracket")

    def scalar(z):
        return sum(z.get((b, b), 0) for b in range(n))

    # Commute Y past each ordered product independently; L=[Y,X] acts on the vacuum by ell*trace_E(L).
    inv = {(a, b): g[b, a] for a, b in product(rows, repeat=2) if (b, a) in g}
    ell = -Q(2*m+1, 2)
    checks = negative = 0
    for i, k, j, u in product(range(n), range(n), range(n), rows):
        for shift in [0, 1, -2]:
            out = {}
            for v, w in ([(i, k)] if i == k else [(i, k), (k, i)]):
                for (a, b), coeff in inv.items():
                    y, x, z = d(j+n, u), d(v, a), d(w, b)
                    l = bracket(y, x, p[u], p[a])
                    t = bracket(l, z, p[u]+p[a], p[b])
                    add(t, z, sg(p[u]+p[a], p[b]) * scalar(l) * (ell+shift))
                    add(t, x, sg(p[u], p[a]) * scalar(bracket(y, z, p[u], p[b])) * (ell+shift))
                    add(out, t, coeff)
            expected = {}
            if i == j:
                add(expected, d(k, u), 2*shift)
            if k == j and k != i:
                add(expected, d(i, u), 2*shift)
            require(out == expected, "polarized singularity at original or wrong scalar")
            if shift:
                negative += bool(out)
            else:
                checks += 1
    centers = 0
    for i, k, j, l in product(range(n), repeat=4):
        if j >= l:
            continue
        z = d(l+n, j+n)
        h = 2*n
        require(z == bracket(d(j+n, h), d(l+n, h), 0, 0), "negative center generation")
        total = 0
        for v, w in ([(i, k)] if i == k else [(i, k), (k, i)]):
            for (a, b), coeff in inv.items():
                y = bracket(z, d(v, a), 0, p[a])
                total += coeff * scalar(bracket(y, d(w, b), p[a], p[b])) * ell
        require(total == 0, "negative degree two on relation")
        centers += 1
    return tests, checks, negative, centers


def plus(a, b):
    return tuple(x+y for x, y in zip(a, b))


def unit(dim, i, sign=1):
    return tuple(sign*int(j == i) for j in range(dim))


def rank_rows(rows):
    piv = {}
    for raw in rows:
        v = {k: Q(z) for k, z in raw.items() if z}
        while v:
            p = min(v)
            if p not in piv:
                inv = v[p] ** -1
                piv[p] = {k: z*inv for k, z in v.items()}
                break
            add(v, piv[p], -v[p])
    return len(piv)


def factors(weights, lim, exterior):
    zero = (0,)*len(weights[0])
    d = [{zero: 1}] + [{} for i in range(lim)]
    for w in weights:
        levels = reversed(range(1, lim+1)) if exterior else range(1, lim+1)
        for h in levels:
            for k, z in d[h-1].items():
                add(d[h], {plus(k, w): z})
    return d


def pbw(m, n, shifted, lim):
    r = 2*m+1
    rowform = symplectic_rows(m)
    if not shifted:
        rowform = {(a, b): z*(1 if not b else -1) for (a, b), z in rowform.items()}
    inv = {(b, a): z for (a, b), z in rowform.items()}
    w, p, d, hsign, ksign = [], [], [], [], []
    for i, a in product(range(n), range(r)):
        sign = 1 if a % 2 else -1
        wt = unit(n, i)+(unit(m, (a-1) >> 1, sign) if a else (0,)*m)
        w.append(wt)
        p.append(int(bool(a)) if shifted else int(not a))
        d.append(1)
        hsign.append(1 if a else -1)
        ksign.append(-1 if a else 1)
    nr = n*r
    central = {}
    for i, j in product(range(n), repeat=2):
        if i > j or (shifted and i == j):
            continue
        central[i, j] = len(w)
        w.append(plus(unit(n, i), unit(n, j))+(0,)*m)
        p.append(0)
        d.append(2)
        hsign.append(1)
        ksign.append(1)

    def comm(a, b):
        if max(a, b) >= nr:
            return {}
        i, u = divmod(a, r)
        j, v = divmod(b, r)
        z = rowform.get((u, v), 0)
        if not z or (shifted and i == j):
            return {}
        if shifted and i > j:
            z = -z
        return {(central[min(i, j), max(i, j)],): z}

    @lru_cache(None)
    def normal(word):
        for h, (a, b) in enumerate(zip(word, word[1:])):
            if a < b or (a == b and not p[a]):
                continue
            pre, post = word[:h], word[h+2:]
            t = {}
            for mid, z in comm(a, b).items():
                add(t, normal(pre+mid+post), z*Q(1, 2) if a == b else z)
            if a > b:
                add(t, normal(pre+(b, a)+post), sg(p[a], p[b]))
            return t
        return {word: 1}

    basis = [[()]] + [[] for h in range(lim)]
    for h in range(1, lim+1):
        for a in range(len(w)):
            if h < d[a]:
                continue
            for pre in basis[h-d[a]]:
                if not pre or pre[-1] < a or (pre[-1] == a and not p[a]):
                    basis[h].append(pre+(a,))
    rels = []
    for i, j in product(range(n), repeat=2):
        if i > j or (not shifted and i == j):
            continue
        t = {}
        for (a, b), z in inv.items():
            add(t, normal((i*r+a, j*r+b)), z)
            add(t, normal((j*r+a, i*r+b)), z if shifted else -z)
        require(t, "nonzero relation")
        if not shifted:
            transported = {}
            for (b, a), z in symplectic_rows(m).items():
                u, v = i*r+a, j*r+b
                # One interchange past row b; exchanging two odd column slots introduces a minus.
                fac = -z if b else z
                add(transported, normal((u, v)), fac)
                add(transported, normal((j*r+a, i*r+b)), -fac)
            require(transported == t, "transported quadratic generator")
        rels.append(t)

    def key(word):
        wt = (0,)*(n+m)
        for a in word:
            wt = plus(wt, w[a])
        return wt, sg(1, sum(p[a] for a in word)), prod(ksign[a] for a in word), prod(hsign[a] for a in word)

    prediction = factors(w[:nr], lim, shifted)
    rows_total = 0
    dims = []
    for h in range(lim+1):
        counts = Counter(map(key, basis[h]))
        by_key = defaultdict(list)
        for pre in (basis[h-2] if h >= 2 else []):
            for rel in rels:
                t = {}
                for suffix, z in rel.items():
                    add(t, normal(pre+suffix), z)
                if t:
                    keys = {key(word) for word in t}
                    require(len(keys) == 1, "ideal homogeneous for all torus and signs")
                    by_key[keys.pop()].append(t)
        for k, rows in by_key.items():
            rows_total += len(rows)
            counts[k] -= rank_rows(rows)
        if shifted and h in (2*m+1, 2*m+2):
            for i in range(n):
                word = (i*r,)*h
                rows = by_key[key(word)]
                extra = rank_rows(rows+[{word: 1}]) - rank_rows(rows)
                require(extra == int(h == 2*m+1), "sharp even short-root string")
        char = Counter()
        for (wt, parity, k, h1), z in counts.items():
            require(z >= 0, "negative weight multiplicity")
            require(parity == (k if shifted else sg(h, 1)*k), "PBW intrinsic parity")
            require(h1 == sg(h, 1)*k, "disconnected involution")
            if z:
                char[wt] += z
        require(char == prediction[h], ("PBW quotient weight space", m, n, shifted, h))
        dims.append(sum(char.values()))
    return dims, rows_total


def mul(a, b):
    c = {}
    for k, p in a.items():
        for l, q in b.items():
            add(c, {plus(k, l): p*q})
    return c


def signed_order(p):
    return sg(1, sum(a > b for i, a in enumerate(p) for b in p[i+1:]))


def alt(weights):
    k = len(weights)
    t = {}
    for order in permutations(range(k)):
        for signs in product([1, -1], repeat=k):
            v = tuple(s*weights[j] for j, s in zip(order, signs))
            add(t, {v: signed_order(order)*prod(signs)})
    return t


def outer(a, b):
    return {v+w: c*d for v, c in a.items() for w, d in b.items()}


def kac(m, n):
    # All exponents stored in half-weight units. Compare Laurent polynomials after clearing denominators.
    size = n+m
    num = outer(alt(list(range(2*n, 0, -2))), alt(list(range(2*m-1, 0, -2))))
    den = outer(alt(list(range(2*n-1, 0, -2))), alt(list(range(2*m, 0, -2))))
    e = [unit(size, i) for i in range(n)]
    f = [unit(size, n+j) for j in range(m)]
    zero = (0,)*size

    def times(k, v):
        return tuple(k*x for x in v)

    def odd(v):
        return {v: 1, times(-1, v): 1}

    lhs = num
    for v in f:
        lhs = mul(lhs, odd(v))
    for a, b in product(e, f):
        for sig in [1, -1]:
            lhs = mul(lhs, odd(plus(a, times(sig, b))))
    rhs = mul(den, {(2*m+1,)*n + (0,)*m: 1})
    for a in e:
        for b in [zero]+f+[times(-1, b) for b in f]:
            rhs = mul(rhs, {zero: 1, times(2, plus(times(-1, a), b)): 1})
    require(lhs == rhs and lhs, "full Kac Laurent identity")
    return len(lhs)


def parts(k, bound):
    if not k:
        yield ()
    for h in range(min(k, bound), 0, -1):
        for tail in parts(k-h, h):
            yield (h,)+tail


def trans(lam):
    return tuple(sum(x >= i for x in lam) for i in range(1, max(lam, default=0)+1))


@lru_cache(None)
def ssyt(lam, alpha):
    # Semistandard tableaux, no determinant or Cauchy formula used to obtain Schur functions.
    k = len(alpha[0])
    cells = [(i, j) for i, n in enumerate(lam) for j in range(n)]
    table = {}
    out = {}

    def walk(pos, wt):
        if pos == len(cells):
            add(out, {wt: 1})
            return
        i, j = cells[pos]
        low = max(table.get((i, j-1), 0), 1+table.get((i-1, j), -1))
        for b in range(low, len(alpha)):
            table[i, j] = b
            walk(pos+1, plus(wt, alpha[b]))
    walk(0, (0,)*k)
    return out


def cauchy(m, n, lim):
    cols = tuple(unit(n, i) for i in range(n))
    row = tuple([(0,)*m]+[unit(m, j, s) for j in range(m) for s in [1, -1]])
    weights = [x+y for x, y in product(cols, row)]
    ext, sym = [factors(weights, lim, t) for t in [True, False]]
    count = 0
    for d in range(lim+1):
        a, b = {}, {}
        for lam in parts(d, d):
            r = ssyt(lam, row)
            add(a, outer(ssyt(trans(lam), cols), r))
            add(b, outer(ssyt(lam, cols), r))
        require(a == ext[d] and b == sym[d], "signed Specht transpose and ordinary Cauchy")
        count += len(a)+len(b)
    return count


def tensor_signs(m, n):
    r = 2*m+1
    mismatches = 0
    # Each column of C has exterior monomials on symplectic letters and a single optional odd h.
    # Include the full multigrading and all torus weights when comparing parity-refined bases.
    tar = Counter()
    src = Counter()
    for mask in product([0, 1], repeat=n*r):
        d = sum(mask)
        zero = sum(mask[::r])
        nonzero = d-zero
        k = sg(nonzero, 1)
        h1 = sg(zero, 1)
        cpar = sg(zero, 1)
        qpar = sg(d, 1)*cpar
        rawpar = sg(nonzero, 1)
        require(k == qpar and rawpar == k, "parity-shifted C")
        require(h1 == sg(d, 1)*k == cpar, "disconnected action on C")
        weights = tuple(sum(mask[j:j+r]) for j in range(0, n*r, r))
        for j in range(m):
            weights += (sum(mask[2*j+1::r])-sum(mask[2*j+2::r]),)
        tar[weights, qpar, k, h1] += 1
        src[weights, rawpar, k, h1] += 1
        mismatches += cpar != rawpar
    require(tar == src and mismatches == 2**(n*r-1), "removing the shift must fail")
    return mismatches


def main():
    sys.stdout.reconfigure(encoding="ascii", errors="strict", newline="\n")
    sys.stderr.reconfigure(encoding="ascii", errors="strict", newline="\n")
    print("Exact orthosymplectic audit: coefficients in Z or Q; ordinary traces")
    for m, n in [(0, 1), (0, 2), (1, 1), (1, 2), (2, 1), (1, 3), (2, 2)]:
        dt, singular, negative, center = matrices(m, n)
        lim = 6 if n*(2*m+1) > 6 else max(6, n*(2*m+1)+1)
        dims_a, rows_a = pbw(m, n, False, lim)
        dims_t, rows_t = pbw(m, n, True, lim)
        print("m=%d n=%d D=%d Yq=%d wrong=%d Zq=%d Weyl=%d SSYT=%d oddMismatch=%d"
              % (m, n, dt, singular, negative, center, kac(m, n), cauchy(m, n, 5), tensor_signs(m, n)))
        print("  degrees=0..%d leftRows(A,T)=%d,%d A=%s T=%s" % (lim, rows_a, rows_t, dims_a, dims_t))
    print("PASS")


if __name__ == "__main__":
    main()
