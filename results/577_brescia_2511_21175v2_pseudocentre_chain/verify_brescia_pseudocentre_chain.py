"""Exact finite-group and congruence-layer checks for iterated pseudocentres."""
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
FAIL = 73


class Mismatch(Exception):
    pass


def need(test, label):
    if not test:
        raise Mismatch(label)


def matrix(x, y, q):
    a, b, c, d = x
    e, f, g, h = y
    return ((a*e+b*g) % q, (a*f+b*h) % q, (c*e+d*g) % q, (c*f+d*h) % q)  # M01


def invmat(x, q):
    a, b, c, d = x
    return (d, -b % q, -c % q, a)  # M02


def det(x, q):
    a, b, c, d = x
    return (a*d-b*c) % q  # M03


def level(a, b):
    return max(a, min(3*a, b-a))  # M04


def congr(p, a, b):
    q = p**b
    t = p**a
    out = []
    for v, y, z in itertools.product(range(0, q, t), repeat=3):
        x = 1+v
        w = (1+y*z)*pow(x, -1, q) % q  # M05
        out.append((x, y, z, w))
    return out, lambda x, y: matrix(x, y, q)


def wr(p):
    words = list(itertools.product(range(p), repeat=p))
    elems = [(u, s) for u in words for s in range(p)]

    def product(x, y):
        u, s = x
        v, t = y
        return (tuple((a+v[(j-s) % p]) % p for j, a in enumerate(u)), (s+t) % p)  # M06
    return elems, product


def ut(p):
    def product(x, y):
        a, b, c = x
        d, e, f = y
        return ((a+d) % p, (b+e) % p, (c+f+a*e) % p)  # M07
    return list(itertools.product(range(p), repeat=3)), product


def dihedral(m):
    def product(x, y):
        a, b = x
        c, d = y
        return ((a+(1-2*b)*c) % m, (b+d) % 2)  # M08
    return list(itertools.product(range(m), range(2))), product


def wr_two(base):
    elems, mul = base

    def product(x, y):
        a, b, t = x
        c, d, s = y
        if t:
            c, d = d, c  # M09
        return mul(a, c), mul(b, d), (t+s) % 2
    return list(itertools.product(elems, elems, range(2))), product


class Table:
    def __init__(self, description):
        elems, mul = description
        lookup = {x: i for i, x in enumerate(elems)}
        self.el = elems
        self.h = frozenset(range(len(elems)))
        self.t = [[lookup[mul(x, y)] for y in elems] for x in elems]
        self.i = [row.index(0) for row in self.t]
        need(all(self.t[0][x] == self.t[x][0] == x for x in self.h), "identity")
        need(all(self.t[self.i[x]][x] == 0 for x in self.h), "inverses")
        self.gs, h = self.generate(self.h)
        need(h == self.h, "generators")

    def conj(self, x, g):
        return self.t[self.i[g]][self.t[x][g]]  # M10

    def generate(self, candidates):
        gens = []
        inside = {0}
        for g in sorted(candidates):
            if g in inside:
                continue
            gens.append(g)
            todo = list(inside)
            for x in todo:
                for s in gens:
                    z = self.t[x][s]  # M11
                    if z not in inside:
                        inside.add(z)
                        todo.append(z)
        return gens, frozenset(inside)

    def centralizer(self, h, x):
        return frozenset(y for y in h if self.t[x][y] == self.t[y][x])  # M12

    def normal(self, h, c):
        gen, subgroup = self.generate(c)
        need(subgroup == c, "centralizer subgroup")
        ambient, _ = self.generate(h)
        if all(self.conj(x, g) in c for x in gen for g in ambient):
            return c
        conj = {self.conj(x, g) for x in gen for g in h}  # M13
        return self.generate(conj)[1]

    def pseudo(self, h):
        left = set(h)
        result = h
        cache = {}
        while left:
            x = min(left)
            left.difference_update(self.conj(x, g) for g in h)
            c = self.centralizer(h, x)
            if c == h:
                continue
            if c not in cache:
                cache[c] = self.normal(h, c)
            result = result.intersection(cache[c])  # M14
        return result

    def chain(self, k):
        r = [self.h]
        for _ in range(k):
            r.append(self.pseudo(r[-1]))  # M15
        return r


def lie(x, y, p):
    h, e, f = x
    k, u, v = y
    return ((e*v-f*u) % p, 2*(h*u-e*k) % p, 2*(f*k-h*v) % p)  # M16


def rank(rows, p):
    data = [list(v) for v in rows]
    r = 0
    for j in range(3):
        i = next((i for i in range(r, len(data)) if data[i][j] % p), None)
        if i is None:
            continue
        data[i], data[r] = data[r], data[i]
        a = pow(data[r][j], -1, p)
        data[r] = [v*a % p for v in data[r]]  # M17
        for k in range(r+1, len(data)):
            c = data[k][j]
            data[k] = [(v-c*w) % p for v, w in zip(data[k], data[r])]  # M18
        r += 1
    return r


def lead(x, t, p):
    a, b, c, d = x
    need((a-1) % t == b % t == c % t == (d-1) % t == 0, "depth")
    return ((a-1)//t % p, b//t % p, c//t % p)  # M19


def lift(v, t, q):
    h, e, f = v
    a, b, c = 1+t*h, t*e, t*f
    return a % q, b % q, c % q, ((1+b*c)*pow(a, -1, q)) % q  # M20


def power(x, n, q):
    y = (1, 0, 0, 1)
    while n:
        if n % 2:
            y = matrix(y, x, q)  # M21
        x = matrix(x, x, q)
        n //= 2  # M26
    return y


def comm(x, y, q):
    z = matrix(x, y, q)
    return matrix(z, invmat(matrix(y, x, q), q), q)  # M22


def lifted_layers(p, a):
    q = p**(3*a+1)
    t = p**a
    basis = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    ys = [lift(w, t, q) for w in basis]
    count = 0
    for v in itertools.product(range(p), repeat=3):  # M23
        if not any(v):
            continue
        x = lift(v, t, q)
        need(det(x, q) == 1 and lead(x, t, p) == v, "lift")
        first = [comm(x, y, q) for y in ys]  # M24
        first_lie = [lie(v, w, p) for w in basis]
        need([lead(z, t*t, p) for z in first] == first_lie, "first commutator")
        rows = [lead(power(x, t*t, q), t**3, p)]
        rows += [lead(power(z, t, q), t**3, p) for z in first]
        for z, w in zip(first, first_lie):
            final = [lead(comm(z, y, q), t**3, p) for y in ys]  # M25
            need(final == [lie(w, u, p) for u in basis], "second commutator")
            rows.extend(final)
        need(rank(rows, p) == 3, "third layer")
        count += 1
    return count


def smoke():
    x, y = (2, 1, 1, 1), (1, 2, 1, 3)
    need(matrix(x, y, 11) == (3, 7, 2, 5), "mul")
    need(invmat(x, 11) == (1, 10, 10, 2) and det(x, 11) == 1, "inverse")
    need(power(x, 3, 11) == (2, 8, 8, 5), "power")
    need(level(1, 4) == 3 and level(2, 5) == 3 and level(3, 4) == 3, "transition")
    need(lie((1, 2, 2), (2, 0, 1), 5) == (2, 2, 1), "Lie")
    need(rank([(2, 2, 4), (1, 1, 2), (1, 0, 1)], 5) == 2, "rank")
    need(rank([(0, 1, 2), (1, 1, 1), (0, 2, 4)], 3) == 2, "rank skip")
    c, _ = congr(3, 1, 2)
    need(len(c) == 27 and all(det(z, 9) == 1 for z in c), "coordinates")
    need(lift((1, 2, 2), 3, 27) == (4, 6, 6, 16), "lift coordinates")
    need(lead((4, 6, 3, 7), 3, 3) == (1, 2, 1), "leading coordinate")
    w, m = wr(3)
    need(m(((0, 0, 0), 1), ((1, 0, 0), 0)) == ((0, 1, 0), 1), "rotation")
    _, m = ut(3)
    need(m((1, 0, 0), (0, 1, 0)) == (1, 1, 1), "transvection")
    _, m = dihedral(8)
    need(m((0, 1), (1, 0)) == (7, 1), "reflection")
    _, m = wr_two(dihedral(4))
    need(m(((0, 0), (0, 0), 1), ((1, 0), (0, 0), 0)) == ((0, 0), (1, 0), 1), "swap")
    g = Table(dihedral(4))
    need(g.generate({2})[1] == {0, 2, 4, 6}, "cyclic closure")
    need(g.conj(2, 1) == 6, "conjugate")
    need(g.centralizer(g.h, 2) == {0, 2, 4, 6}, "centralizer")
    need(g.normal(g.h, frozenset({0, 1})) == {0, 1, 4, 5}, "normal closure")
    need(g.pseudo(g.h) == {0, 4}, "intersection")
    need([len(z) for z in g.chain(4)] == [8, 2, 2, 2, 2], "iterations")
    need(lifted_layers(3, 1) == 26, "layer witnesses")
    need(level(2, 9) == 6, "uncapped")
    need(level(2, 7) == 5, "capped")
    need(level(2, 4) == 2, "abelian boundary")
    need(comm(lift((0, 1, 0), 3, 27), lift((0, 0, 1), 3, 27), 27)[0] == 10, "bracket sign")


def valuation(x, p, b):
    if x == 0:
        return b
    k = 0
    while k < b and x % p == 0:
        k += 1
        x //= p
    return k


def finite_cert(p, a, b):
    q, t = p**b, p**a
    unit = (1, 0, 0, 1)
    u = (1, t, 0, 1)
    if 2*a >= b:
        need(comm(u, (1, 0, t, 1), q) == unit, "abelian truncation")
        return a
    depth = min(3*a, b-a)
    center = (1, 0, p**(b-a), 1)
    need(comm(u, center, q) == unit, "central tail")
    h = (1, 0, t, 1)
    conjugate = matrix(matrix(h, u, q), invmat(h, q), q)
    actual = min(valuation(conjugate[2], p, b), valuation(center[2], p, b))
    need(actual == depth, "sharp lower-left witness")
    if depth == 3*a:
        need(lifted_layers(p, a) == p**3-1, "all primitive directions")
    return actual


def exhaustive_shallow(p, a, b):
    q, t = p**b, p**a
    els, _ = congr(p, a, b)
    sq = {s*s % q: s for s in range(1, q, p)}
    need(len(sq) == q//p, "odd square bijection")
    answer = 0
    u = (1, t, 0, 1)
    carriers = []
    for x in els:
        if x == (1, 0, 0, 1):
            continue
        v = (x[0]-1, x[1], x[2], x[3]-1)
        d = min(valuation(w, p, b) for w in v)
        z = [w//(p**d) for w in v]
        raw = (1+t*z[0], t*z[1], t*z[2], 1+t*z[3])
        scale = sq[pow(det(raw, q), -1, q)]
        y = tuple(w*scale % q for w in raw)
        need(det(y, q) == 1 and matrix(y, x, q) == matrix(x, y, q), "direct primitive centralizer")
        need(any(lead(y, t, p)), "primitive direction")
        if matrix(x, u, q) == matrix(u, x, q):
            carriers.append(x)
        answer += 1
    m = p**level(a, b)
    need(all((x[0]-1) % m == x[2] % m == (x[3]-1) % m == 0 for x in carriers), "root centralizer shape")
    for h in els:
        z = matrix(matrix(h, u, q), invmat(h, q), q)
        need(z[2] % m == 0, "upper-triangular conjugate")
    return answer, len(carriers)+1


def run():
    smoke()
    cases = [("D8", dihedral(4), 2), ("D16", dihedral(8), 4), ("UT3(2)", ut(2), 2),
             ("UT3(3)", ut(3), 3), ("C2wrC2", wr(2), 2), ("C3wrC3", wr(3), 9),
             ("D8wrC2", wr_two(dihedral(4)), 16), ("K1:p3,b2", congr(3, 1, 2), 27),
             ("K1:p3,b3", congr(3, 1, 3), 27)]
    for name, group, expected in cases:
        g = Table(group)
        chain = g.chain(4)
        counts = [len(s) for s in chain]
        if expected is not None:
            need(counts[1] == expected, "direct "+name)
        if name == "D8wrC2":
            need(counts == [128, 16, 4, 4, 4], "two strict drops")
        if name.startswith("K1:"):
            b = int(name[-1])
            for j, subgroup in enumerate(chain):
                a = 1
                for _ in range(j):
                    a = level(a, b)
                coords = set(congr(3, a, b)[0])
                need({g.el[x] for x in subgroup} == coords, "exact congruence set")
        print(name, " ".join(map(str, counts)))
    for p, a in [(3, 2), (3, 3), (3, 9), (3, 27), (5, 1)]:
        print("graded all nonzero leads", p, a, lifted_layers(p, a))
    checked, central = exhaustive_shallow(3, 1, 4)
    need(checked == 19682 and central == 243, "all shallow group elements")
    print("K1:p3,b4 primitive certificates / transvection centralizer size", checked, central)
    for n in range(1, 9):
        a, b = 1, 4*3**(n-1)
        values = [a]
        for _ in range(n):
            a = finite_cert(3, a, b) if n <= 4 else level(a, b)
            values.append(a)
        need(values == [3**j for j in range(n+1)] and level(a, b) == a, "long chain")
        print("formula n,b,levels", n, b, *values)
    print("PASS")


def mutations():
    return [
        ("a*e+b*g", "a*e-b*g"), ("-b % q", "b % q"), ("a*d-b*c", "a*d+b*c"),
        ("3*a", "2*a"), ("1+y*z", "2+y*z"), ("j-s", "j+s"), ("c+f+a*e", "c+f-a*e"),
        ("1-2*b", "1+2*b"), ("d, c", "c, d"), ("self.i[g]", "g"), ("self.t[x][s]", "self.t[x][x]"),
        ("== self.t[y][x]", "!= self.t[y][x]"), ("for g in h", "for g in (0,)"),
        (".intersection(", ".union("), ("self.pseudo(r[-1])", "r[-1]"), ("e*v-f*u", "e*v+f*u"),
        ("v*a % p", "v % p"), ("v-c*w", "v+c*w"), ("b//t % p", "c//t % p"),
        ("1+b*c", "1-b*c"), ("matrix(y, x, q)", "y"), ("invmat(matrix(y, x, q), q)", "invmat(z, q)"),
        ("range(p)", "range(p-1)"), ("comm(x, y, q)", "comm(y, x, q)"),
        ("comm(z, y, q)", "comm(y, z, q)"), ("n //= 2", "n = (n-1)//2")]


def mutate():
    src = pathlib.Path(__file__).read_bytes()
    lines = src.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(mutations(), 1):
            tag = "# M%02d" % i
            where = [j for j, line in enumerate(lines) if line.rstrip().endswith(tag)]
            need(len(where) == 1, "marker")
            j = where[0]
            need(lines[j].count(before) == 1, "edit site "+tag)
            copy = list(lines)
            copy[j] = copy[j].replace(before, after)
            need(sum(a != b for a, b in zip(lines, copy)) == 1, "single physical line")
            path = pathlib.Path(tmp, "m%02d.py" % i)
            path.write_bytes("".join(copy).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if not __debug__:
                cmd.append("-O")
            result = subprocess.run(cmd+[str(path), "--probe"], capture_output=True, timeout=60)
            need(result.returncode == FAIL and not result.stderr, "mutant survived "+tag)
    print("physical single-line mutants rejected:", len(mutations()), "exit", FAIL, "stderr empty")


def main():
    args = sys.argv[1:]
    try:
        if args == ["--mutate"]:
            mutate()
        elif args == ["--probe"]:
            smoke()
        elif not args:
            run()
        else:
            raise Mismatch("arguments")
    except Mismatch as exc:
        print("REJECT:", exc)
        return FAIL
    return 0


if __name__ == "__main__":
    sys.exit(main())
