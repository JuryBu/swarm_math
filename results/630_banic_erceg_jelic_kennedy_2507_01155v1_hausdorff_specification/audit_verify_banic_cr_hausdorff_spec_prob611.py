"""Independent finite and symbolic checks for the two specification clocks."""
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")

I = None
D = (I, -3, -2, -1, 0, 1, 2, 3)
AL = ("+", "-", "b") + D
ONE = Fraction(1, 1)


class Mismatch(Exception):
    pass


def ck(p, label):
    if not p:
        raise Mismatch(label)


def pow2(q):
    return Fraction(1, 1 << q)


def height(x):
    return 0 if x is I else pow2(abs(x))


def rho(x, y):
    return 0 if x == y else max(height(x), height(y))


def reset(c):
    return c not in ("+", "-", "b")


def da(c, e):
    if reset(c) and reset(e):
        return rho(c, e)
    return int(c != e)


def shift(x, s):
    return I if x is I else x + s


def select(c, a, branch):
    if c == "+":
        return shift(a, 1)
    if c == "-":
        return shift(a, -1)
    if c == "b":
        return (0, I)[branch]
    return c


def succ(S, c):
    return frozenset(select(c, a, b) for a in S for b in (0, 1))


def oracle(S, c):
    if c == "b":
        return {I, 0}
    if reset(c):
        return {c}
    s = {"+": 1, "-": -1}[c]
    return {I if a is I else a + s for a in S}


def journey(word, a):
    hist = [frozenset([a])]
    for c in word:
        hist.append(succ(hist[-1], c))
    return hist


def dword(u, v):
    n = max(len(u), len(v))
    uu = u + ("+",) * (n - len(u))
    vv = v + ("+",) * (n - len(v))
    return max((pow2(j) * da(uu[j], vv[j]) for j in range(n)), default=0)


def point(u, a, v, b):
    return max(dword(u, v), rho(a, b))


def haus(S, T):
    def directed(U, V):
        return max(min(rho(a, b) for b in V) for a in U)
    return max(directed(S, T), directed(T, S))


def geom():
    ck([c for c in AL if reset(c)] == list(D), "four control components")
    for q in range(8):
        for a, b in itertools.product(D, repeat=2):
            # Closed balls at scale 2^-q coalesce the two tails and infinity.
            ta = a if a is not I and abs(a) < q else I
            tb = b if b is not I and abs(b) < q else I
            ck((rho(a, b) <= pow2(q)) == (ta == tb), "ball partition")
    for a, b, c in itertools.product(D, repeat=3):
        ck(rho(a, c) <= max(rho(a, b), rho(b, c)), "strong triangle D")
    for a, b, c in itertools.product(AL, repeat=3):
        ck(da(a, c) <= max(da(a, b), da(b, c)) <= 1, "strong triangle A")
        ck((da(a, c) == 0) == (a == c), "alphabet diagonal")
    for q in range(1, 35):
        u = ("b",) * q
        ck(dword(u, u + ("-",)) == Fraction(1, 2 ** q), "first disagreement")
        ck(point(u, 0, u + ("-",), I) == 1, "vertical coordinate")
        ck(point(u, I, u + ("-",), I) == Fraction(1, 2 ** q), "horizontal coordinate")
    for a, c in itertools.product(D, AL):
        ck(succ({a}, c) == oracle({a}, c), "two-graph image")
        ck(succ({I}, a) == {a}, "prepend a reset")
    for n in range(2, 25):
        for a in (n, -n):
            for j in (0, 1):
                for c in ("+", "-", "b", I, 0):
                    ck(rho(select(c, a, j), select(c, I, j)) <= pow2(n - 1), "translation at limit")
                ck(rho(select(a, 0, j), select(I, 0, j)) == pow2(n), "reset parameter continuity")
    for b in (0, 1):
        ck(select("b", 1, b) == (0, I)[b], "selected fork indices")
    ck(haus({I}, {I, 0}) == 1 and haus({0, I}, {0}) == 1, "both directed distances")


def paths():
    n = 0
    for w in itertools.product(("+", "-", "b", I, -2), repeat=4):
        for a in (I, 0, 3):
            H = journey(w, a)
            ck(len(H) == 5 and H[0] == {a}, "zero iterate")
            P = {(a,)}
            for t, c in enumerate(w, 1):
                P = {p + (x,) for p in P for x in oracle({p[-1]}, c)}
                S = H[t]
                ck(S == {p[-1] for p in P}, "all endpoints, inclusive clocks")
                ck(len(S) == 1 or (len(S) == 2 and I in S), "pair class")
            n += 1
    return n


def build(q, L, gaps, words, initials):
    S = [0]
    for i, gap in enumerate(gaps):
        S.append(S[-1] + L[i] + gap)
    assigned = {}

    def put(t, c):
        ck(t >= 0 and t not in assigned, "overlapping prescriptions")
        assigned[t] = c

    for i, s in enumerate(S):
        if i:
            put(s - 1, initials[i])
        for j in range(L[i] + q):
            put(s + j, words[i][j])
    ck(bool(assigned), "a nonempty specification copies at least one control")
    v = tuple(assigned.get(t, "+") for t in range(max(assigned) + 1))
    return S, v


def initial():
    count = 0
    exact_boundary = False
    for q, length, extra in itertools.product(range(1, 5), range(3), range(3)):
        for n in (1, 2, 3):
            L = [(length + i) % 3 for i in range(n)]
            gaps = [q + 1 + (extra + i) % 3 for i in range(n - 1)]
            aa = [(-4, I, 2)[i] for i in range(n)]
            for seed in range(3):
                def word(i):
                    palette = ("-", "b", I, "+", -1, "b", 2)
                    return tuple(palette[(seed + i * 3 + j) % len(palette)] for j in range(L[i] + q + 3))
                words = [word(i) for i in range(n)]
                S, v = build(q, L, gaps, words, aa)
                H = journey(v, aa[0])
                for i in range(n):
                    s = sum(L[:i]) + sum(gaps[:i])
                    ck(S[i] == s, "source cumulative clock")
                    ck(len(v) >= s + L[i] + q, "copy end")
                    if i:
                        ck(v[s - 1] == aa[i], "preceding reset")
                    W = words[i]
                    T = journey(W[:L[i]], aa[i])
                    for j in range(L[i] + 1):
                        ck(H[s + j] == T[j], "restart all endpoints")
                        d = dword(v[s + j:], W[j:])
                        ck(v[s + j:s + j + q] == W[j:j + q], "q letters including terminal")
                        ck(d <= Fraction(1, 2 ** q), "weak boundary")
                        exact_boundary |= d == Fraction(1, 2 ** q)
                        count += 1
    ck(exact_boundary, "positive equality case")
    return count


# A wildcard singleton covers every reset value and every subsequent translation.
# P contains only the integer coordinates of reachable two-point fibres.
def next_pairs(P):
    return {0} | {z + s for z in P for s in (-1, 1)}


def target(K):
    return ("b",) + ("+",) * (K - 1) + ("-",) * (K - 1)


def translate_end(z, K):
    return z - (K - 1)


def last_budget(K, s):
    return K - 1 - s


# Exact coefficients for 1, last-fork-index minus 1, plus-count, minus-count.
# Applying the same time formulas to indeterminates avoids a cutoff in this certificate.
class Lin(tuple):
    def __add__(self, other):
        v = (other, 0, 0, 0) if isinstance(other, int) else other
        return Lin(a + b for a, b in zip(self, v))

    __radd__ = __add__

    def __neg__(self):
        return Lin(-a for a in self)

    def __sub__(self, other):
        return self + (-other)


def symbolic():
    h, p, m = (Lin(int(i == j) for i in range(4)) for j in (1, 2, 3))
    s = 1 + h
    K = s + 1 + p + m
    ck(last_budget(K, s) == p + m, "symbolic suffix budget")
    final_z = translate_end(p - m, K)
    ck(final_z == (-1, -1, 0, -2), "negative affine certificate for all nonnegative counts")


def obstruction():
    checks = 0
    for N in range(1, 46):
        K = max(2, N)
        terminal = 2 * K - 1
        word = target(K)
        H = journey(word, 32)
        ck(K >= N and terminal >= K and len(word) == terminal, "gap and inclusive endpoint")
        ck(H[1] == {0, I} and H[K] == {K - 1, I} and H[terminal] == {0, I}, "absolute clock")
        ck(word[K:terminal] == ("-",) * (K - 1), "forced word")
        ck([c for c in AL if da(c, 0) <= Fraction(1, 2)] == [0], "first reset forced")
        ck([c for c in AL if da(c, "-") <= Fraction(1, 2)] == ["-"], "return letters forced")
        P = set()
        for t in range(1, K):
            P = next_pairs(P)
            ck(P == set(range(1 - t, t)), "reachable pair dynamic program")
        for s in range(1, K):
            ck(last_budget(K, s) == len(word[s + 1:K]), "last fork budget")
        for z in P:
            f = journey(word[K:], z)[-1]
            a = translate_end(z, K)
            ck(f == {a} and a < 0, "forced terminal displacement")
            ck(haus({I, a}, H[terminal]) == 1, "missing zero in terminal pair")
            checks += 1
        for c in (I, -K, -1, 0, 1, K):
            ck(haus({c}, H[terminal]) == 1, "singletons miss one class")
    return checks


def suite():
    geom()
    p = paths()
    n = initial()
    symbolic()
    a = obstruction()
    return "OK path_words_x_starts=%d HISP_observations=%d HSP_final_pairs=%d affine_certificate=OK" % (p, n, a)


# Mutations of model or construction, never of tests. Each replaces exactly one source line.
MUT = [
    ("Fraction(1, 1 << q)", "Fraction(1, 2 << q)"),
    ("0 if x is I else pow2(abs(x))", "1 if x is I else pow2(abs(x))"),
    ("pow2(abs(x))", "pow2(abs(x) + 1)"),
    ("0 if x == y else max(height(x), height(y))", "0 if x == y else min(height(x), height(y))"),
    ("0 if x == y else max", "1 if x == y else max"),
    ('c not in ("+", "-", "b")', 'c not in ("+", "-")'),
    ("return rho(c, e)", "return 0"),
    ("return int(c != e)", "return 0"),
    ("I if x is I else x + s", "0 if x is I else x + s"),
    ("x + s", "x - s"),
    ("return shift(a, 1)", "return shift(a, 2)"),
    ("return shift(a, -1)", "return shift(a, -2)"),
    ("(0, I)[branch]", "(1, I)[branch]"),
    ("(0, I)[branch]", "(I, I)[branch]"),
    ("    return c", "    return a"),
    ("for a in S for b in (0, 1)", "for a in S for b in (0,)"),
    ("hist = [frozenset([a])]", "hist = [frozenset([I])]"),
    ("succ(hist[-1], c)", "succ(hist[0], c)"),
    ("pow2(j) * da", "pow2(j + 1) * da"),
    ("max(dword(u, v), rho(a, b))", "min(dword(u, v), rho(a, b))"),
    ("max(directed(S, T), directed(T, S))", "directed(S, T)"),
    ("S = [0]", "S = [1]"),
    ("S[-1] + L[i] + gap", "S[-1] + L[i] + gap + 1"),
    ("S[-1] + L[i] + gap", "S[-1] + gap"),
    ("put(s - 1, initials[i])", "put(s - 2, initials[i])"),
    ("put(s - 1, initials[i])", "put(s - 1, initials[0])"),
    ("range(L[i] + q):", "range(L[i] + q - 1):"),
    ("put(s + j, words[i][j])", "put(s + j + 1, words[i][j])"),
    ("put(s + j, words[i][j])", "put(s + j, words[0][j % len(words[0])])"),
    ("{0} | {z + s", "{1} | {z + s"),
    ("for z in P for s in (-1, 1)", "for z in P for s in (1,)"),
    ('("b",) + ("+",) * (K - 1)', '("+",) + ("+",) * (K - 1)'),
    ('("b",) + ("+",) * (K - 1)', '("b",) + ("+",) * K'),
    ('+ ("-",) * (K - 1)', '+ ("-",) * (K - 2)'),
    ("return z - (K - 1)", "return z - K"),
    ("return K - 1 - s", "return K - s"),
]


def mutation_run():
    raw = Path(__file__).read_bytes()
    before, after = raw.decode("ascii").split("\nMUT = [", 1)
    mode = (int(sys.flags.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
    flags = ["-B"] * mode[0] + ["-S"] * mode[1] + ["-O"] * mode[2]
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUT, 1):
            lines = before.splitlines(True)
            if old == "    return c":
                loc = [j for j, line in enumerate(lines) if line.rstrip("\n") == old]
            else:
                loc = [j for j, line in enumerate(lines) if old in line]
            ck(len(loc) == 1, "ambiguous physical mutation %d %r" % (i, old))
            j = loc[0]
            lines[j] = lines[j].replace(old, new)
            data = ("".join(lines) + "\nMUT = [" + after).encode("ascii")
            ck(sum(a != b for a, b in zip(raw.splitlines(), data.splitlines())) == 1, "not a single line")
            dest = Path(folder, "m%d.py" % i)
            dest.write_bytes(data)
            cmd = [sys.executable] + flags + [str(dest), "--child", ",".join(map(str, mode))]
            proc = subprocess.run(cmd, capture_output=True, timeout=30)
            ck(proc.returncode == 9 and proc.stdout.startswith(b"MATH_FAIL ") and not proc.stderr,
               "not a mathematical kill %d %r %r" % (i, proc.stdout, proc.stderr))
            print("M%02d line=%d %s" % (i, j + 1, proc.stdout.decode("ascii").strip()))
    print("verified_physical_mutations=%d" % len(MUT))


if __name__ == "__main__":
    child = sys.argv[1:2] == ["--child"]
    if child:
        mode = (int(sys.flags.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
        if tuple(map(int, sys.argv[2].split(","))) != mode:
            sys.exit(23)
    try:
        print(suite())
        if sys.argv[1:] == ["--mutate"]:
            mutation_run()
    except Mismatch as error:
        print("MATH_FAIL", error)
        sys.exit(9 if child else 1)
