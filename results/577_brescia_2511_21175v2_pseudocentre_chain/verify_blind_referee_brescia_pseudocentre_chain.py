"""Independent finite computations for the descending pseudocentre. No external data."""
import itertools
import subprocess
import sys
import tempfile
from collections import Counter
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

I = (1, 0, 0, 1)
T = ((1, 0, 0), (0, 1, 0), (0, 0, 1))


def need(v, label):
    if not v:
        print("CHECK", label)
        raise SystemExit(73)


def mm(x, y, q):
    a, b, c, d = x
    e, f, g, h = y
    return ((a*e+b*g) % q, (a*f+b*h) % q, (c*e+d*g) % q, (c*f+d*h) % q)


def det(x):
    a, b, c, d = x
    return a*d-b*c


def inv(x, q):
    a, b, c, d = x
    return (d, -b % q, -c % q, a)


def pw(x, k, q):
    y = I
    while k:
        if k & 1:
            y = mm(y, x, q)
        x = mm(x, x, q)
        k >>= 1
    return y


def conj(h, x, q):
    return mm(mm(h, x, q), inv(h, q), q)


def comm(x, y, q):
    return mm(conj(x, y, q), inv(y, q), q)


def lift(x, w, q):
    h, e, f = x
    a, b, c = 1+w*h, w*e, w*f
    return (a % q, b % q, c % q, (1+b*c)*pow(a, -1, q) % q)


def group(w, q):
    return [lift(x, w, q) for x in itertools.product(range(q//w), repeat=3)]


def level(x, w):
    return all((t-s) % w == 0 for t, s in zip(x, I))


def coord(x, w, p):
    need(level(x, w), "layer divisibility")
    a, e, f, d = ((t-s)//w % p for t, s in zip(x, I))
    need((a+d) % p == 0, "layer trace")
    return (a, e, f)


def algebra(x):
    a, e, f = x
    return (a, e, f, -a)


def lie(x, y, p):
    a, e, f = x
    b, g, h = y
    return ((e*h-f*g) % p, 2*(a*g-b*e) % p, 2*(f*b-h*a) % p)


def rank(rows, p):
    basis = {}
    for row in rows:
        v = list(row)
        for i in range(3):
            v[i] %= p
            if not v[i]:
                continue
            if i not in basis:
                scale = pow(v[i], -1, p)
                basis[i] = [a*scale % p for a in v]
                break
            t = v[i]
            v = [(a-t*b) % p for a, b in zip(v, basis[i])]
    return len(basis)


def square_unit(k, p, b):
    s = 1
    w = p
    for i in range(1, b):
        r = (1-s*s*k)//w
        s += (r*pow(2*s*k, -1, p) % p)*w
        w *= p
    return s


def adjusted(x, p, b, a, d, shift):
    q, w, v = p**b, p**a, p**d
    aa = [(t-u)//v + z*(q//v) for t, u, z in zip(x, I, shift)]
    buf = tuple((u+w*t) % q for u, t in zip(I, aa))
    k = det(buf) % q
    need(k % (w*p) == 1, "near unit")
    s = square_unit(k, p, b)
    need(s % (w*p) == 1 and s*s*k % q == 1, "square lift")
    y = tuple(t*s % q for t in buf)
    need(det(y) % q == 1 and mm(x, y, q) == mm(y, x, q), "central lift")
    need(coord(y, w, p) == coord(x, v, p), "same primitive direction")
    return y


def generated(one, gs, mul):
    known = {one}
    front = [one]
    while front:
        x = front.pop()
        for g in gs:
            y = mul(x, g)
            if y not in known:
                known.add(y)
                front.append(y)
    return known


def greedy(one, elems, mul):
    gs = []
    span = {one}
    for x in elems:
        if x not in span:
            gs.append(x)
            span = generated(one, gs, mul)
    return gs, span


def central_intersection(elements, multiply):
    # Integer Cayley table. Every x and every prospective centralizer member is visited.
    idx = {v: i for i, v in enumerate(elements)}
    n = len(elements)
    tab = [[idx[multiply(x, y)] for y in elements] for x in elements]
    one = 0
    need(tab[one] == list(range(n)) and all(t[one] == i for i, t in enumerate(tab)), "neutral")
    im = [t.index(one) for t in tab]
    mul = lambda x, y: tab[x][y]
    gs, whole = greedy(one, range(n), mul)
    need(len(whole) == n, "ambient generated")
    cache = {}
    answer = set(range(n))
    for x in range(n):
        c = tuple(y for y in range(n) if tab[x][y] == tab[y][x])
        if c not in cache:
            cg, ch = greedy(one, c, mul)
            need(ch == set(c), "centralizer subgroup")
            # Conjugation by each ambient element of a generating set for C is sufficient.
            orbit = {tab[tab[h][t]][im[h]] for h in range(n) for t in cg}
            _, norm = greedy(one, sorted(orbit), mul)
            need(all(tab[tab[h][t]][im[h]] in norm for h in gs for t in norm), "normality")
            cache[c] = norm
        answer.intersection_update(cache[c])
    return [elements[i] for i in sorted(answer)], len(cache)


def dihedral(x, y):
    r, s = x % 4, x//4
    t, u = y % 4, y//4
    return (r+(-t if s else t)) % 4 + 4*(s ^ u)


def wreath(x, y):
    a, b, s = x
    c, d, t = y
    if s:
        c, d = d, c
    return (dihedral(a, c), dihedral(b, d), s ^ t)


def chain_d():
    base = list(itertools.product(range(8), range(8), range(2)))
    seq = [len(base)]
    first = None
    for i in range(7):
        nxt, distinct = central_intersection(base, wreath)
        seq.append(len(nxt))
        if first is None:
            first = nxt
        if len(nxt) == len(base):
            break
        base = nxt
    # Actual P as an explicit set, not the discarded draft's proposed direct product.
    return seq, first


def spin(x):
    return (x[0] % 2, x[0]//4, x[1] % 2, x[1]//4, x[2])


def ltest():
    for p in (3, 5, 7):
        hist = Counter()
        for x in itertools.product(range(p), repeat=3):
            if not any(x):
                continue
            a = [lie(x, u, p) for u in T]
            c = [lie(y, v, p) for y in a for v in T]
            for u, w in [(x, u) for u in T] + [(y, v) for y in a for v in T]:
                s, t = mm(algebra(u), algebra(w), p), mm(algebra(w), algebra(u), p)
                ab = [(j-k) % p for j, k in zip(s, t)]
                need(tuple(ab[:3]) == lie(u, w, p) and (ab[0]+ab[3]) % p == 0, "Lie matrix")
            hist[rank([x]+a, p)] += 1
            need(rank([x]+a+c, p) == 3, "two rounds")
        need(sum(hist.values()) == p**3-1, "all directions")
        print("Lie", p, sorted(hist.items()))


def finite_small():
    for b in (2, 3):
        q = 3**b
        g = group(3, q)
        pset, count = central_intersection(g, lambda x, y: mm(x, y, q))
        wanted = [x for x in g if level(x, 3 if b == 2 else 9)]
        need(pset == wanted and len(pset) == 27, "direct small-group intersection")
        print("direct", q, len(g), len(pset), "centralizers", count)
    seq, first = chain_d()
    need(seq == [128, 16, 4, 4], "wreath chain")
    need(all(x[2] == 0 and spin(x)[:2] == spin(x)[2:4] for x in first), "base parity")
    need(Counter(w_order(x) for x in first) == {1: 1, 2: 11, 4: 4}, "wreath orders")
    print("wreath", seq, "first-element-orders", sorted(Counter(w_order(x) for x in first).items()))
    print("wreath-abelianization-pairs", sorted(set(spin(x) for x in first)))


def w_order(x):
    t = (0, 0, 0)
    for i in range(1, 17):
        t = wreath(t, x)
        if t == (0, 0, 0):
            return i
    return 0


def family(p, b, a, d, x, shift):
    q, w = p**b, p**a
    y = adjusted(x, p, b, a, d, shift)
    v = coord(x, p**d, p)
    need(any(v), "primitive")
    if 3*a >= b:
        return ()
    gs = [lift(t, w, q) for t in T]
    z = [pw(y, p**(2*a), q)]
    oracle = [v]
    for g, t in zip(gs, T):
        h = comm(y, g, q)
        z.append(pw(h, p**a, q))
        oracle.append(lie(v, t, p))
        for k, u in zip(gs, T):
            z.append(comm(h, k, q))
            oracle.append(lie(lie(v, t, p), u, p))
    actual = [coord(wt, w**3, p) for wt in z]
    need(actual == oracle and rank(actual, p) == 3, "commutator certificate")
    return z


def all_81():
    p, q = 3, 81
    g = group(3, q)
    target = set(group(27, q))
    need(len(set(g)) == 19683 and len(target) == 27, "81 orders")
    depths = Counter()
    shifts = 0
    word_sets = set()
    for x in g[1:]:
        d = 3 if level(x, 27) else 2 if level(x, 9) else 1
        depths[d] += 1
        baseline = (0, 0, 0, 0)
        zs = family(p, 4, 1, d, x, baseline)
        word_sets.add(tuple(zs))
        need(all(w in target for w in zs), "certificate inside K3")
        # Includes all digit-one perturbations at d=3, without changing x.
        adjusted(x, p, 4, 1, d, (1, -2, 3, 4))
        shifts += 1
    need(sorted(depths.values()) == [26, 702, 18954], "all nonidentity")
    print("81-depth", sorted(depths.items()), "certificates/alternate-lifts", sum(depths.values()), shifts)
    u = (1, 3, 0, 1)
    mul = lambda x, y: mm(x, y, q)
    central = [w for w in g if mul(w, u) == mul(u, w)]
    cg, cspan = greedy(I, central, mul)
    need(cspan == set(central), "81 exact centralizer")
    orbit = {conj(h, z, q) for h in g for z in cg}
    _, normal = greedy(I, sorted(orbit), mul)
    need(target <= normal and all(x[2] % 27 == 0 for x in normal), "81 exact normal closure")
    w, t = (0, q-1, 1, 0), (1, 0, 1, 1)
    common = normal & {conj(w, z, q) for z in normal} & {conj(t, z, q) for z in normal}
    need(common == target, "81 three closures")
    # All 19682 word systems checked, deduplicating only exactly identical matrices.
    need(len(word_sets) == 26, "distinct word tuples")
    for words in word_sets:
        need(generated(I, words, mul) == target, "81 full conjugate word generation")
    print("81-upper", len(central), len(cg), len(orbit), len(normal), len(common), "directions", 26)


def larger():
    for p, b, a in ((3, 5, 1), (3, 9, 2), (5, 6, 1), (7, 10, 2), (5, 7, 2), (3, 6, 3)):
        q, w = p**b, p**a
        cases = 0
        powers = 0
        for d in range(a, b):
            for v in itertools.product(range(p), repeat=3):
                if not any(v):
                    continue
                x = lift(v, p**d, q)
                for shift in ((0, 0, 0, 0), (1, 2, -1, 3)):
                    family(p, b, a, d, x, shift)
                    cases += 1
                if d+1 < b:
                    need(coord(pw(x, p, q), p**(d+1), p) == v, "successive power")
                    powers += 1
                if d+a >= b:
                    need(all(comm(x, lift(t, w, q), q) == I for t in T), "central tail")
        m = max(a, min(3*a, b-a))
        if 2*a < b:
            for h0 in itertools.product(range(p), repeat=3):
                h = lift(h0, w, q)
                e = (0, 1, 0, 0)
                need(conj(h, e, q)[2] == (-h[2]*h[2]) % q, "shear")
                for s in (w, 2*w, w+w*w):
                    z = conj(h, (1, s % q, 0, 1), q)
                    need(z[2] % p**m == 0, "triangular reduction")
        print("ring", p, b, a, "depth-direction-lifts", cases, "power", powers, "m", m)


def checks():
    x, y, q = (1, 2, 3, 7), (3, 1, 8, 3), 25
    need(det(x) == 1 and det(y) == 1, "signed determinant")
    need(mm(x, y, q) == (19, 7, 15, 24), "matrix product")
    need(inv(x, q) == (7, 23, 22, 1), "inverse entries")
    need(pw(x, 5, q) == (9, 10, 15, 14), "exact power")
    need(conj(x, y, q) == (12, 19, 8, 19), "ordered conjugation")
    need(comm(x, y, q) == (9, 20, 22, 24), "commutator orientation")
    need(dihedral(5, 1) == 4 and dihedral(1, 5) == 6, "D8 multiplication")
    need(wreath((1, 4, 1), (5, 2, 0)) == (3, 3, 1), "wreath coordinates")
    need(rank([(1, 1, 1), (2, 2, 2), (0, 0, 1)], 5) == 2, "echelon")
    for p in (3, 5, 7):
        q = p**5
        for t in T + ((1, 1, 2), (2, 1, 1)):
            for d in (1, 2, 4):
                z = lift(t, p**d, q)
                need(det(z) % q == 1 and coord(z, p**d, p) == t, "matrix lift")
                family(p, 5, 1, d, z, (1, 2, 1, -3))
    # A single specified p^1 perturbation of the lift does NOT fix the corrected y.
    xx = (1, 27, 0, 1)
    y0 = adjusted(xx, 3, 4, 1, 3, (0, 0, 0, 0))
    y1 = adjusted(xx, 3, 4, 1, 3, (0, 1, 0, 0))
    need(y0 == (1, 3, 0, 1) and y1 == (1, 12, 0, 1), "alternate lift not identical")
    for u in (2, 4):
        for v in (3, 5):
            z = (u, v, 1, 0)
            for t in T:
                expect = mm(algebra(z[:3]), algebra(t), 7)
                other = mm(algebra(t), algebra(z[:3]), 7)
                need(lie(z[:3], t, 7) == tuple((a-b) % 7 for a, b in zip(expect[:3], other)), "oracle")


def cyclic_control():
    def combine(x, y):
        a, b, i = x
        c, d, j = y
        if i:
            c, d = d, c
        return ((a+c) % 4, (b+d) % 4, i ^ j)
    g = list(itertools.product(range(4), range(4), range(2)))
    actual, cc = central_intersection(g, combine)
    anti = {(a, -a % 4, 0) for a in range(4)}
    need((1, 1, 0) in actual and (1, 1, 0) not in anti, "draft commutator formula")
    print("C4-wr-C2", len(g), len(actual), "top-base-comm", len(anti), "centralizers", cc)


def main():
    checks()
    ltest()
    finite_small()
    cyclic_control()
    all_81()
    larger()


# Each triple identifies a mathematical source line and one substitution within that line.
CHANGES = (
    ("return ((a*e", "a*e+b*g", "a*e-b*g"),
    ("return ((a*e", "a*f+b*h", "a*f-b*h"),
    ("return ((a*e", "c*e+d*g", "c*e-d*g"),
    ("return ((a*e", "c*f+d*h", "c*f-d*h"),
    ("return a*d-b*c", "a*d-b*c", "a*d+b*c"),
    ("return (d, -b", "-b % q", "b % q"),
    ("return (d, -b", "-c % q", "c % q"),
    ("if k & 1:", "& 1", "& 2"),
    ("x = mm(x, x, q)", "mm(x, x", "mm(y, x"),
    ("return mm(mm(h, x", "mm(h, x", "mm(x, h"),
    ("return mm(conj(x, y", "inv(y, q)", "inv(x, q)"),
    ("a, b, c = 1+w*h", "w*e, w*f", "w*f, w*e"),
    ("return (a % q, b % q", "1+b*c", "1-b*c"),
    ("return (a % q, b % q", "pow(a, -1, q)", "a"),
    ("a, e, f, d = ((", "(t-s)//w", "(s-t)//w"),
    ("return (a, e, f, -a)", "-a", "a"),
    ("return ((e*h-f*g", "e*h-f*g", "e*h+f*g"),
    ("return ((e*h-f*g", "2*(a*g-b*e)", "(a*g-b*e)"),
    ("return ((e*h-f*g", "2*(f*b-h*a)", "2*(h*a-f*b)"),
    ("v = [(a-t*b)", "a-t*b", "a+t*b"),
    ("s += (r*pow", "2*s*k", "s*k"),
    ("r = (1-s*s*k)//w", "1-s*s*k", "s*s*k-1"),
    ("aa = [(t-u)//v", "z*(q//v)", "0*(q//v)"),
    ("buf = tuple((u+w*t)", "u+w*t", "u-w*t"),
    ("y = tuple(t*s % q", "t*s", "t"),
    ("return (r+(-t if s", "-t if s", "t if s"),
    ("return (dihedral(a, c)", "dihedral(a, c)", "dihedral(c, a)"),
    ("z = [pw(y, p**(2*a)", "p**(2*a)", "p**a"),
    ("z.append(pw(h, p**a", "p**a", "p**(a+1)"),
    ("z.append(comm(h, k", "comm(h, k", "comm(k, h"),
    ("h = comm(y, g, q)", "comm(y, g", "comm(g, y"),
    ("actual = [coord(wt, w**3", "w**3", "w**2"),
)


def flags():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def mutate():
    raw = Path(__file__).read_bytes()
    lines = raw.decode("ascii").splitlines(keepends=True)
    mode = flags()
    args = [sys.executable]
    if mode[0]:
        args.append("-B")
    if mode[1]:
        args.append("-S")
    if mode[2]:
        args.append("-" + "O"*mode[2])
    with tempfile.TemporaryDirectory() as path:
        for i, (start, old, new) in enumerate(CHANGES, 1):
            loc = [j for j, line in enumerate(lines) if line.lstrip().startswith(start)]
            need(len(loc) == 1 and lines[loc[0]].count(old) == 1, "mutation site %d" % i)
            copy = list(lines)
            copy[loc[0]] = copy[loc[0]].replace(old, new)
            z = Path(path, "m%02d.py" % i)
            z.write_bytes("".join(copy).encode("ascii"))
            need(z.read_bytes() != raw, "mutation write")
            run = subprocess.run(args + [str(z), "--child", *map(str, mode)], capture_output=True, timeout=180)
            good = run.returncode == 73 and not run.stderr and b"CHECK " in run.stdout
            if not good:
                print("unexpected", i, run.returncode, run.stdout[-300:], run.stderr[-300:])
            need(good, "mutant %d" % i)
            print("killed", i, run.stdout.split(b"CHECK ")[-1].strip().decode("ascii"))
    print("physical mutations", len(CHANGES), "all child flags matched")


if __name__ == "__main__":
    if sys.argv[1:2] == ["--child"]:
        if list(map(int, sys.argv[2:])) != list(flags()):
            raise SystemExit(74)
        main()
    elif sys.argv[1:] == ["--mutate"]:
        main()
        mutate()
    elif not sys.argv[1:]:
        main()
    else:
        raise SystemExit(2)
