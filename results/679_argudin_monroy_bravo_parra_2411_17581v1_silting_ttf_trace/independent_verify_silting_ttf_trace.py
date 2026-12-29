"""Finite independent stress tests; no network, external input, or third-party imports."""
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Gate(Exception):
    pass


def ck(value, label):
    if not value:
        raise Gate(label)


def span(vectors):
    out = {0}
    for v in vectors:
        out |= {x ^ v for x in out}  # @span
    return out


def tri(x, y):
    a, b, c = x & 1, (x >> 1) & 1, (x >> 2) & 1
    d, e, f = y & 1, (y >> 1) & 1, (y >> 2) & 1
    return (a * d) | (((a * e) ^ (b * f)) << 1) | ((c * f) << 2)  # @tri


def paths(x, y, edges):
    # Matrix units for the paths of length <= 1 in a fork or a single directed edge.
    ans = 0
    for i, (a, b) in enumerate(edges):
        for j, (c, d) in enumerate(edges):
            if x >> i & y >> j & 1 and b == c:
                ans ^= 1 << edges.index((a, d))  # @paths
    return ans


def prod(A, B):
    return span(tri(x, y) for x in A for y in B)  # @prod


def finite():
    R = set(range(8))
    edges = [(0, 0), (0, 1), (1, 1)]
    ck(all(tri(x, y) == paths(x, y, edges) for x in R for y in R), "A2 path/triangular product")
    fork = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2)]
    pieces = [1 << j for j in range(5)]
    for a, b, c in itertools.product(pieces, repeat=3):
        ck(paths(paths(a, b, fork), c, fork) == paths(a, paths(b, c, fork), fork), "fork associative")
    for x in range(32):
        row = {paths(x, z, fork) for z in (1, 2, 4)}
        ck(span(row) == span(paths(x, z, fork) for z in range(8)), "vertex components")
        ck(paths(x, 7, fork) == x == paths(7, x, fork), "fork unit")
    for e in (1, 2, 4):
        # U=eR, Hom(U,R)=Re by evaluation on e.
        U = {paths(e, r, fork) for r in range(32)}
        dual = {r for r in range(32) if paths(r, e, fork) == r}
        trace = span(paths(y, r, fork) for y in dual for r in range(32))  # @trace
        UI = span(paths(u, i, fork) for u in U for i in trace)  # @ui
        ck(U == UI and len(trace) in (4, 8), "fork projective dual basis")
        ck(trace == span(paths(i, j, fork) for i in trace for j in trace), "idempotent trace")
    subs = {frozenset(span(vs)) for s in range(4) for vs in itertools.combinations(range(1, 8), s)}
    left = [J for J in subs if prod(R, J) == J]
    ideals = [J for J in left if prod(J, R) == J]
    local = [I for I in ideals if all(any(
        X <= J <= L <= I and prod(L, J) == J
        for J in left for L in left) for X in subs if X <= I)]
    ck(set(local) == {I for I in ideals if prod(I, I) == I}, "all finite HP ideals")
    J, L = {0, 2}, {0, 1, 2, 3}
    ck(prod(L, J) == J and prod(J, L) == {0}, "LJ is not JL")
    ck(prod({0, 2}, {0, 2}) == {0} and J not in local, "square-zero radical")
    mid = {0, 1, 2, 3}
    sub = {0, 2}
    radical = {0, 2}
    ck(prod(sub, radical) == {0} and prod(mid, radical) == sub, "extension not killed by square-zero ideal")
    M = ((0, 1), (1, 0))
    def mat(v):
        return tuple(tri(row[0], v[0]) ^ tri(row[1], v[1]) for row in M)  # @matrix
    ck(mat((2, 2)) == (2, 2) and mat((4, 4)) == (0, 0), "column fixed on support")
    ck(all(mat(tuple(tri(z, r) for z in v)) == tuple(tri(z, r) for z in mat(v))
           for v in itertools.product(R, repeat=2) for r in R), "matrix right linear")
    return len(subs), len(ideals), len(local)


def bits(x):
    while x:
        a = x & -x
        yield a.bit_length() - 1
        x ^= a


class Space:
    def __init__(self):
        self.rows = {}

    def red(self, x):
        for i in sorted(self.rows, reverse=True):
            if (x >> i) & 1:
                x ^= self.rows[i]  # @reduce
        return x

    def put(self, x):
        x = self.red(x)
        if x:
            self.rows[x.bit_length() - 1] = x


def linear(cols, x):
    z = 0
    for i in bits(x):
        z ^= cols[i]  # @linear
    return z


def pushout():
    # T2(F2) basis 1=e11, 2=e12, 4=e22. Q=R+e11R; P=(e22R)^3+e11R.
    # Generator and path bases of P: u,v,w,e11,e12. All functionals are listed.
    H = [(u, v, w, g, tri(g, 2)) for u, v, w in itertools.product((0, 2, 4, 6), repeat=3)
         for g in (0, 1)]
    d = (2, 4, 0, 8, 16)  # @diff
    K = {x for x in range(32) if not linear(d, x)}
    ck(K == {0, 4}, "d kernel")
    ck(all(linear(f, 3) == (f[0] ^ f[1]) for f in H), "functionals respect addition")
    # Compute h=1-bd and t(K^A) on P without a finite-generation assumption in the proof.
    bmap = (0, 0, 0, 8, 16)
    hvals = {x: x ^ linear(bmap, linear(d, x)) for x in range(32)}  # @hvals
    Pf = set(range(8)) | {16 + x for x in range(8)}
    Pe = (0, 8)
    # Hom(P,P) images of the three primitive f-generators vary independently in Pf.
    images = {g[2] for g in itertools.product(Pf, Pf, Pf, Pe)}
    ck(images == Pf and set(hvals.values()) <= Pf and all(hvals[k] == k for k in K), "h and endo trace")
    I = span(linear(f, x) for x in K for f in H)  # @evaluation
    ck(I == {0, 2, 4, 6}, "kernel trace")
    rel = Space()
    for i, f in enumerate(H):
        for j, p in enumerate(d):
            rel.put(f[j] ^ (p << (3 + 5 * i)))  # @relation
    dim = 3 + 5 * len(H)
    ck({z for z in range(8) if not rel.red(z)} == I, "kernel of j")
    ck(dim - len(rel.rows) == 1 + len(H), "E dimension: E/jR = T^(H)")
    # Independently form the quotient map to T^(H): keep e11 in each first Q component.
    def quot(x):
        return sum(((x >> (3 + 5 * i)) & 1) << i for i in range(len(H)))  # @quot
    ck(all(not quot(x) for x in rel.rows.values()), "target quotient kills relations")
    basis = [1 << i for i in range(dim) if i not in rel.rows]
    ck({quot(x) for x in basis} == {0} | {1 << i for i in range(len(H))}, "independent quotient")
    def actunit(i, a):
        if i < 3:
            return tri(1 << i, a)
        j, k = divmod(i - 3, 5)
        base = 3 + j * 5
        if k < 3:
            return tri(1 << k, a) << base
        return tri(1 << (k - 3), a) << (base + 3)  # @action
    ck(actunit(6, 2) == 128 and actunit(7, 4) == 128, "Q second-summand path action")
    for a in (1, 2, 4):
        # Descend the actual action, then check every generator of E.
        col = [actunit(i, a) for i in range(dim)]
        ck(all(not rel.red(linear(col, b)) for b in rel.rows.values()), "relation submodule")
        for b in basis:
            ck(rel.red(linear(col, b)) == (b if a == 1 else 0), "E e11=E, E I=0")
    for x in basis:
        # Nonzero tests: Hom(P,E)=E via e11; Q->E zero on R, identity-extension on e11R.
        ext = (0, 0, 0, x, 0)  # @extension
        ck(tuple(linear(ext, di) for di in d) == (0, 0, 0, x, 0), "all c extend by basis")
    for i, f in enumerate(H):
        for j in range(5):
            ck(not rel.red(f[j] ^ (d[j] << (3 + 5 * i))), "jf = inclusion after d")
    # Test D_d independently in submodules and quotients of the regular module.
    hits = 0
    for s in range(4):
        for vs in itertools.combinations(range(1, 8), s):
            N = span(vs)
            if any(tri(x, r) not in N for x in N for r in range(8)):
                continue
            for sub in (False, True):
                pts = N if sub else {min(x ^ b for b in N) for x in range(8)}
                def act(x, r):
                    z = tri(x, r)
                    return z if sub else min(z ^ b for b in N)
                E = {act(x, 1) for x in pts}
                F = {act(x, 4) for x in pts}
                dom = set(itertools.product(F, F, F, E))
                im = {(act(x, 2), act(x, 4), 0, y) for x in pts for y in E}  # @hommap
                killed = all(not act(x, i) for x in pts for i in I)
                ck((im == dom) == killed and (F == {0}) == killed, "Hom(d,X) vs XI=0")
                # Section 4 eval on U=fR indexed by all Re22, with extra zero copy of U.
                evalim = {tuple(act(x, i) for i in sorted(I)) + (0,) for x in pts}  # @evalim
                codim = len(F) ** (len(I) + 1)
                ck((len(evalim) == codim) == killed, "extra zero summand")
                hits += 1
    # Same cokernel R/I, wrong presentation (fR)^2 -> R with components e12,e22.
    # On X=e11R, Hom(d,X) is onto although X is not annihilated by I.
    X = {0, 1, 2, 3}
    F = {tri(x, 4) for x in X}
    wrong = {(tri(x, 2), tri(x, 4)) for x in X}  # @wrong
    ck(wrong == set(itertools.product(F, repeat=2)) and F != {0}, "wrong presentation control")
    return len(H), len(rel.rows), len(basis), hits


def odd_pushout():
    # F3: d(z)=(z,z), T=F3, D_d=all. Enumerate the full (not sampled) presentation kernel.
    rels = set()
    for v in itertools.product(range(3), repeat=3):
        first = sum(i * v[i] for i in range(3)) % 3
        tails = tuple((-a) % 3 for a in v for _ in range(2))  # @oddrel
        rels.add((first,) + tails)
    def nf(z):
        g = (z[0] + sum(i * z[1+2*i] for i in range(3))) % 3  # @oddsign
        return (g,) + tuple((z[2+2*i] - z[1+2*i]) % 3 for i in range(3))
    classes = {}
    kernel = set()
    for z in itertools.product(range(3), repeat=7):
        y = nf(z)
        classes[y] = classes.get(y, 0) + 1
        if y == (0, 0, 0, 0):
            kernel.add(z)
    ck(kernel == rels and set(classes.values()) == {27}, "odd field signed relation kernel")
    ck(len(classes) == 81 and len({y[1:] for y in classes}) == 27, "odd pushout quotient by j")
    for i in range(3):
        z = [0] * 7
        z[1 + 2*i] = z[2 + 2*i] = 1
        ck(nf(z) == (i, 0, 0, 0), "odd field jf equals named inclusion after d")
    return len(kernel), len(classes)


ONE = (1, 0, 0, 1)
ZERO = (0, 0, 0, 0)


def plus(X, Y, sign=1):
    ans = dict(X)
    for w, (a, b) in Y.items():
        c, d = ans.get(w, (0, 0))
        ans[w] = ((c + sign * a) % 3, (d + sign * b) % 3)  # @plus
    return {w: z for w, z in ans.items() if z != (0, 0)}


def q(X):
    out = {}
    for w, (a, b) in X.items():
        if a:
            out[w + (ONE,)] = (a, 0)  # @qa
        if b:
            out[w + (ZERO,)] = (b, 0)  # @qb
    return out


def t(X):
    out = {}
    for w, (a, b) in X.items():
        l, m, n, s = w[-1]
        new = ((l * a + m * b) % 3, (n * a + s * b) % 3)  # @t
        out = plus(out, {w[:-1]: new})
    return out


def h(X):
    return t(q(X))  # @h


def forward(X, d):
    for _ in range(d):
        X = q(X)
    return X


def v(n, m, X):
    if m < n:
        return forward(X, n - m)  # @forward
    out = h(X)
    for _ in range(m - n):
        out = t(out)  # @back
    return out


def telescope():
    # U-stage P over F3: kernel-axis first coord. Full End(P)=M2(F3), 81 labels.
    # q only uses labels 1 and 0; t evaluates every label, including nonzero off-diagonals.
    # Projective modules here are vector spaces; input words are sparse coordinates of direct sums.
    labels = list(itertools.product(range(3), repeat=4))
    cases = [(0, (), (1, 2))]
    for i, lab in enumerate(labels):
        for z in ((0, 1), (2, 0), (1, 2)):
            cases.extend([(1, (lab,), z), (2, (labels[(3*i+1) % 81], lab), z)])
    nz = 0
    counts = [0, 0, 0]
    for m, word, vec in cases:
        X = {word: vec}
        ck(h(X) == ({word: (vec[0], 0)} if vec[0] else {}), "h projects onto K")
        ck(h(q(X)) == q(X), "hq=q")
        ck(q(X) == plus({word + (ONE,): (vec[0], 0)}, {word + (ZERO,): (vec[1], 0)}),
           "two active branches")
        if m:
            l, j, k, s = word[-1]
            xx, yy = vec
            expect = {word[:-1]: ((l*xx + j*yy) % 3, (k*xx + s*yy) % 3)}
            ck(t(X) == plus({}, expect), "evaluation on all endomorphism labels")
        acc, last = {}, {}
        for n in range(6):
            vn = v(n, m, X)
            if n <= m:
                a, b = vec[0], 0
                for l, j, k, s in reversed(word[n:]):
                    a, b = (l * a + j * b) % 3, (k * a + s * b) % 3
                ck(vn == plus({}, {word[:n]: (a, b)}), "explicit reverse matrix product")
            ck(v(n, m + 1, q(X)) == vn, "compatible family")
            counts[0 if m + 1 < n else 1 if m + 1 == n else 2] += 1
            shift = q(last) if n else {}
            sn = plus(vn, shift, -1)  # @section
            if n > m + 1:
                ck(not sn, "finite support beyond m+1")
            if n == m + 1 and sn:
                nz += 1
            acc = plus(q(acc) if n else {}, sn)  # @partial
            ck(acc == vn, "telescoping sum at common stage")
            if n > m:
                ck(acc == forward(X, n - m), "right inverse in colimit")
            last = vn
    ck(nz > 0 and min(counts) > 0, "interface and support witnesses")
    return len(cases), counts, nz


def main():
    print("finite subspaces, ideals, HP witnesses:", finite())
    print("pushout: functionals, relation rank, dimension, module samples:", pushout())
    print("F3 signed pushout: kernel elements, quotient elements:", odd_pushout())
    print("telescope: inputs, three compatibility regimes, nonzero boundary:", telescope())
    print("all independent finite identities passed")


CHANGES = {
    "span": "out |= {v for x in out}",
    "tri": "return (a * d) | ((a * e) << 1) | ((c * f) << 2)",
    "paths": "ans |= 1 << edges.index((a, d))",
    "prod": "return span(tri(y, x) for x in A for y in B)",
    "trace": "trace = span(paths(r, y, fork) for y in dual for r in range(32))",
    "ui": "UI = span(paths(i, u, fork) for u in U for i in trace)",
    "matrix": "return tuple(tri(v[0], row[0]) ^ tri(v[1], row[1]) for row in M)",
    "linear": "z |= cols[i]",
    "diff": "d = (2, 4, 4, 8, 16)",
    "evaluation": "I = span(linear(f, x) for x in K for f in H[:1])",
    "relation": "rel.put(p << (3 + 5 * i))",
    "quot": "return sum(((x >> (4 + 5 * i)) & 1) << i for i in range(len(H)))",
    "action": "return tri(a, 1 << (k - 3)) << (base + 3)",
    "extension": "ext = (0, 0, 0, 0, x)",
    "hommap": "im = {(act(x, 2), act(x, 4), 0, 0) for x in pts for y in E}",
    "oddrel": "tails = tuple(a % 3 for a in v for _ in range(2))",
    "oddsign": "g = (z[0] - sum(i * z[1+2*i] for i in range(3))) % 3",
    "hvals": "hvals = {x: linear(bmap, linear(d, x)) for x in range(32)}",
    "wrong": "wrong = {(tri(x, 2), tri(x, 2)) for x in X}",
    "plus": "ans[w] = ((c + a) % 3, (d + b) % 3)",
    "qa": "out[w + (ONE,)] = (0, a)",
    "qb": "out[w + (ZERO,)] = (0, b)",
    "t": "new = ((l * a + n * b) % 3, (m * a + s * b) % 3)",
    "h": "return X",
    "forward": "return forward(X, n - m - 1)",
    "back": "out = h(t(out))",
    "section": "sn = plus(vn, shift, 1)",
    "partial": "acc = plus(q(acc) if n else {}, sn, -1)",
}


def flags():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def mutate():
    source = pathlib.Path(__file__).read_bytes().decode("ascii").splitlines(True)
    fl = flags()
    opts = (["-B"] if fl[0] else []) + (["-S"] if fl[1] else []) + ["-O"] * fl[2]
    marker = ",".join(map(str, fl))
    with tempfile.TemporaryDirectory(prefix="silting_mut_") as tmp:
        path = pathlib.Path(tmp).joinpath("child.py")
        for tag, new in CHANGES.items():
            lines = list(source)
            idx = [i for i, line in enumerate(lines) if line.rstrip().endswith("  # @" + tag)]
            ck(len(idx) == 1, "mutation missing " + tag)
            i = idx[0]
            line = lines[i]
            lines[i] = line[:len(line) - len(line.lstrip())] + new + "\n"
            ck(sum(a != b for a, b in zip(source, lines)) == 1, "physical edit")
            path.write_bytes("".join(lines).encode("ascii"))
            r = subprocess.run([sys.executable] + opts + [str(path), "--child", marker], capture_output=True)
            ck(r.returncode == 23 and not r.stderr and b"MATHEMATICAL-GATE " in r.stdout,
               "mutation escaped or crashed: " + tag + " " + str((r.returncode, r.stdout[-170:], r.stderr[-170:])))
            print(tag + ": " + r.stdout.decode("ascii").split("MATHEMATICAL-GATE ")[-1].strip())
    print("physical single-line mutants caught:", len(CHANGES))


if __name__ == "__main__":
    child = len(sys.argv) == 3 and sys.argv[1] == "--child"
    if child and sys.argv[2] != ",".join(map(str, flags())):
        sys.exit(42)
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        else:
            main()
    except Gate as error:
        print(("MATHEMATICAL-GATE " if child else "FAIL ") + str(error))
        sys.exit(23 if child else 1)
