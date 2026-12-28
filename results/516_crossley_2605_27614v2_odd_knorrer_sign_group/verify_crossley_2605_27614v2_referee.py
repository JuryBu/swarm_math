import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import ast
from fractions import Fraction
from functools import lru_cache
from math import comb, prod
from pathlib import Path
import subprocess
import tempfile


class Failed(Exception):
    pass


def need(value, label):
    if not value:
        raise Failed(label)


# A signed product of distinct primes encodes a signed monomial in formal a_i injectively.
# Never add differently encoded monomials as if this were a general polynomial evaluation.
PR = (2, 3, 5, 7, 11, 13)


def wt(mask):
    return bin(mask).count("1")


def sign(k):
    return -1 if k % 2 else 1


def bits(mask):
    return [j for j in range(mask.bit_length()) if mask & (1 << j)]


def alpha(mask):
    return prod(PR[j] for j in bits(mask))


@lru_cache(None)
def table(n):
    dim = 1 << n
    cut = dim - 1

    def cell(q, t):
        u, v = q & cut, t & cut
        crossings = sum(wt(v & ((1 << i) - 1)) for i in bits(u))
        switches = (q >> n) * wt(v)
        coeff = sign(crossings + switches) * alpha(u & v)
        return coeff, q ^ t

    return [[cell(q, t) for t in range(2 * dim)] for q in range(2 * dim)]


def word_cell(n, q, t):
    # Independent insertion normal form; h is the last PBW generator, square 1.
    seq = bits(q) + bits(t)
    c = 1
    while any(i > j for i, j in zip(seq, seq[1:])):
        j = next(i for i in range(len(seq) - 1) if seq[i] > seq[i + 1])
        seq[j], seq[j + 1] = seq[j + 1], seq[j]
        c = -c
    out = 0
    for i in set(seq):
        if seq.count(i) == 2:
            c *= 1 if i == n else PR[i]
        else:
            out |= 1 << i
    return c, out


def structure(n):
    T = table(n)
    size = len(T)
    for p, row in enumerate(T):
        for q, (u, pq) in enumerate(row):
            need((u, pq) == word_cell(n, p, q), "PBW word")
            # Includes every C triple, not only triples involving a generator.
            row2, row3 = T[pq], T[q]
            for r in range(size):
                v, end1 = row2[r]
                w, qr = row3[r]
                x, end2 = row[qr]
                need(u * v == w * x and end1 == end2, "associativity")


def exterior(i, mask):
    # Sparse column (coefficient,row) of l_i + a_i t_i, left wedge convention.
    b = 1 << i
    wedge_sign = sign(wt(mask & (b - 1)))
    scalar = PR[i] if b & mask else 1
    return wedge_sign * scalar, mask ^ b


def matrices(n):
    d = 1 << n
    T = table(n)
    mats = [[exterior(i, q) for q in range(d)] for i in range(n)]
    for q in range(d):
        rows = []
        for i, col in enumerate(mats):
            c, r = col[q]
            need((c, r) == T[1 << i][q], "wedge action")
            need(sign(wt(q)) == -sign(wt(r)), "H sign")
            f, s = col[r]
            need((c * f, s) == (PR[i], q), "square coefficient")
            for j in range(i):
                a, b = mats[j][r]
                e, t = mats[j][q]
                g, u = col[t]
                need(b == u and c * a == -e * g, "mixed coefficient")
        for j in range(d):
            c, r = T[q][j]
            if r == d - 1:
                rows.append((j, c))
        need(len(rows) == 1 and rows[0][0] == (d - 1) ^ q and abs(rows[0][1]) == 1, "top pairing")
    # Commutant upper bound integrally: L_eI(1)=eI with UNIT coefficient, so each column
    # of a commuting map is L_eI applied to the first column. Right multiplication realizes
    # every possible first column, with no division or specialization.
    for q in range(d):
        at = (1, 0)
        for j in reversed(bits(q)):
            c, r = mats[j][at[1]]
            at = (at[0] * c, r)
        need(at == (1, q), "cyclic unit column")
        need(T[0][q] == (1, q), "right first column")
        for i in range(n):
            for v in range(d):
                a, t = T[v][q]
                b, u = mats[i][t]
                c, w = mats[i][v]
                e, y = T[w][q]
                need(a * b == c * e and u == y, "commuting matrices")


def signs(n):
    return [g for g in range(1 << n) if n % 2 or wt(g) % 2 == 0]


def centers(n):
    d = 1 << n
    T = table(n)
    even = [q for q in range(d) if wt(q) % 2 == 0]
    words = [1 << i for i in range(n)]
    ca = [q for q in range(2 * d) if all(T[q][b] == T[b][q] for b in [d] + words)]
    cc = [q for q in even if all(T[q][b] == T[b][q] for b in even)]
    groups = signs(n)
    # Over R, L has basis y_I g. Commuting with y_i excludes all g != 1, because
    # multiplying a parity PBW monomial by y_i never vanishes and is injective on masks.
    survive = [g for g in groups if all((g & b) == 0 for b in words)]
    need(survive == [0], "faithfulness")
    cl = [q for q in range(d) if all(sign(wt(q & g)) == 1 for g in groups)]
    vol = [0] if n % 2 else [0, d - 1]
    need(cl == vol, "cover center")
    need(cc == vol, "even center")
    za = [0] if n % 2 else [0, 2 * d - 1]
    need(ca == za, "cross center")
    v = d - 1
    need(T[v][v] == (sign(n * (n - 1) // 2) * alpha(v), 0), "volume square")
    if n % 2 == 0:
        need(T[v][1] != T[1][v] and T[d | v][1] == T[1][d | v], "w versus wh")


def lcell(n, x, y):
    # y_I h^p times y_J h^q in the simultaneous-sign polynomial smash product.
    d = 1 << n
    u, v = x % d, y % d
    return sign((x // d) * wt(v)) * alpha(u & v), x ^ y


def small_iso(n):
    if n > 2:
        return
    d = 1 << n
    T = table(n)

    def basis(q):
        # e1 -> y1; if n=2, e2 -> i*y2*h; h -> h. Track i as exponent mod 4.
        k = 1 if q & 2 and n == 2 else 0
        return k, q ^ (k * d)

    image = [basis(q) for q in range(2 * d)]
    need(sorted(a for _, a in image) == list(range(2 * d)), "iso bijective")
    for i, (ki, a) in enumerate(image):
        for j, (kj, b) in enumerate(image):
            c, q = T[i][j]
            k, e = image[q]
            f, z = lcell(n, a, b)
            delta = (ki + kj - k) % 4
            need(z == e and delta % 2 == 0 and f * sign(delta // 2) == c, "iso product")


def multiply(T, v, w):
    c, q = T[v[1]][w[1]]
    return v[0] * w[0] * c, q


def quat(n):
    m = (n - 1) // 2
    d = 1 << n
    T = table(n)
    pre = (1, 0)
    generators = []
    cs = []
    for j in range(m):
        pos = 2 * j
        s = sign(pos * (pos - 1) // 2) * prod(cs)
        need(multiply(T, pre, pre) == (s, 0), "prefix square")
        bv = [(1, 1 | (1 << (pos + k))) for k in (1, 2)]
        for k, b in enumerate(bv):
            c = -PR[0] * PR[pos + k + 1]
            cs.append(c)
            gen = multiply(T, pre, b)
            need(multiply(T, gen, gen) == (s * c, 0), "symbol square")
            for idx, other in enumerate(generators):
                a, i = multiply(T, gen, other)
                f, h = multiply(T, other, gen)
                eps = -1 if idx // 2 == j else 1
                need(i == h and a == eps * f, "symbol pair")
            generators.append(gen)
        for b in bv:
            pre = multiply(T, pre, b)
    span = {0}
    for _, mask in generators:
        span = span | {u ^ mask for u in span}
    need(len(span) == 4 ** m, "symbol dimension")
    if n % 2 == 0:
        need(d - 1 not in span, "independent volume")
        span = span | {u ^ (d - 1) for u in span}
    need(span == {q for q in range(d) if wt(q) % 2 == 0}, "symbol span")


def residue(n):
    if n not in (3, 4):
        return
    # Laurent monomials in independent coordinates a1,a2,a3[,u], over C (-1 square).
    zero = (0,) * n
    units = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    plus = lambda x, y: tuple(a + b for a, b in zip(x, y))
    ai = units[:3]
    if n == 4:
        a4 = (-1, -1, -1, 2)
        ai.append(a4)
        product = tuple(sum(v[j] for v in ai) for j in range(n))
        need(product == plus(units[3], units[3]), "independent chart")
        need(a4[1] == -1, "valuation pole")
    f = plus(ai[0], ai[1])
    g = plus(ai[0], ai[2])
    # t(f,g) = (-1)^(v(f)v(g)) f^v(g) g^(-v(f)); modulo squares inverse = original.
    val = lambda mon: mon[1]
    exps = tuple(val(g) * a - val(f) * b for a, b in zip(f, g))
    expected = (1, 0, 1) + (0,) * (n - 3)
    need(tuple(e % 2 for e in exps) == expected and exps[1] == 0, "tame vector")
    need((val(f), val(g)) == (1, 0) and exps != zero and exps[2] % 2 == 1, "residue nonsquare")


def strata(n):
    group = signs(n)
    for c in range(n + 1):
        r = n - c
        live = (1 << r) - 1
        pts = set(range(1 << r))
        ell = 0
        while pts:
            x = min(pts)
            orbit = {x ^ (g & live) for g in group}
            stab = [g for g in group if x ^ (g & live) == x]
            ell += len(stab)
            pts -= orbit
        goal = 2 ** c if n % 2 else (2 if not c else 2 ** (c - 1))
        need(ell == goal, "stratum cover")
        # Kill the null generators. Nonzero a_i are rescaled to 1 over C.
        # The quotient is a twisted group algebra of (Z/2)^(r+1), hence semisimple
        # (Maschke/averaging). Count the center PBW monomials, hence the simples.
        T = table(r)
        gset = [1 << j for j in range(r + 1)]
        count = sum(all(T[q][g] == T[g][q] for g in gset) for q in range(2 << r))
        need(count == 1 + int(r % 2 == 0), "stratum Clifford")


def trim(poly):
    while poly and poly[-1] == 0:
        poly.pop()
    return poly


def hilbert(n):
    if n == 1:
        return
    p = [comb(n, 2 * i) for i in range(n // 2 + 1)]
    den = [sign(i) * comb(n, i) for i in range(n + 1)]
    for j in range(2 * n + 1):
        coeff = sum(a * comb(n - 1 + j - i, n - 1) for i, a in enumerate(p) if i <= j)
        need(coeff == comb(n - 1 + 2 * j, n - 1), "Hilbert PBW")
    need(len(p) > 1 and sum(p) == 2 ** (n - 1), "Hilbert coprime")
    rem = den[:]
    while len(rem) >= len(p):
        k = len(rem) - len(p)
        s = Fraction(rem[-1], p[-1])
        for i, a in enumerate(p):
            rem[k + i] -= s * a
        trim(rem)
    need(bool(rem), "Hilbert nondivisibility")


SUITES = (structure, matrices, centers, small_iso, quat, residue, strata, hilbert)


def run(checks):
    for check in checks:
        for n in range(1, 7):
            check(n)


# Each change acts on a DIFFERENT executable line of the actual algebra implementation.
# Fresh processes run the affected mathematical suite; interpreter/format errors cannot pass.
MUT = {
    "structure": [("wt(v & ((1 << i) - 1))", "wt(v & (1 << i))"),
                  ("(q >> n) * wt(v)", "0"),
                  ("switches) * alpha(u & v)", "switches) * alpha(u | v)"),
                  ("return coeff, q ^ t", "return coeff, q | t")],
    "matrices": [("wt(mask & (b - 1))", "wt(mask & b)"),
                 ("PR[i] if b & mask else 1", "1 if b & mask else PR[i]"),
                 ("scalar, mask ^ b", "scalar, mask | b"),
                 ("if r == d - 1:", "if r == 0:"),
                 ("reversed(bits(q))", "bits(q)")],
    "centers": [("if n % 2 or wt(g) % 2 == 0", "if n % 2 or wt(g) % 2 == 1"),
                ("for b in [d] + words", "for b in words"),
                ("for b in even)", "for b in words)"),
                ("wt(q & g)", "wt(q | g)")],
    "small_iso": [("q & 2 and n == 2", "q & 1 and n == 2"),
                  ("q ^ (k * d)", "q"),
                  ("(x // d) * wt(v)", "(x // d) * wt(u)")],
    "quat": [("pos = 2 * j", "pos = j"),
             ("sign(pos * (pos - 1) // 2)", "1"),
             ("-PR[0] * PR[pos + k + 1]", "PR[0] * PR[pos + k + 1]"),
             ("gen = multiply(T, pre, b)", "gen = b"),
             ("pre = multiply(T, pre, b)", "pre = b"),
             ("idx // 2 == j", "idx == j")],
    "residue": [("a4 = (-1, -1, -1, 2)", "a4 = (-1, 1, -1, 2)"),
                ("g = plus(ai[0], ai[2])", "g = plus(ai[0], ai[1])"),
                ("lambda mon: mon[1]", "lambda mon: mon[2]"),
                ("val(f) * b", "val(f) * a")],
    "strata": [("ell += len(stab)", "ell += 1"),
               ("x ^ (g & live) == x", "x ^ (g & live) != x"),
               ("range(r + 1)]", "range(r)]")],
    "hilbert": [("comb(n, 2 * i)", "comb(n, i)"),
                ("sign(i) * comb(n, i)", "comb(n, i)"),
                ("2 * j, n - 1)", "j, n - 1)")],
}


def physical(source):
    head, rest = source.split("\nMUT = ", 1)
    lines = head.splitlines(keepends=True)
    seen = set()
    with tempfile.TemporaryDirectory(prefix="clifford-ref-") as tmp:
        dst = Path(tmp).joinpath("mutated.py")
        for suite, cases in MUT.items():
            for a, b in cases:
                hits = [i for i, row in enumerate(lines) if a in row]
                need(len(hits) == 1 and hits[0] not in seen, "unique mutation " + a)
                i = hits[0]
                seen.add(i)
                changed = lines[:]
                changed[i] = changed[i].replace(a, b, 1)
                data = ("".join(changed) + "\nMUT = " + rest).encode("ascii")
                dst.write_bytes(data)
                for extra in ([], ["-O"]):
                    args = [sys.executable, "-B", "-S"] + extra + [str(dst), "--part", suite]
                    r = subprocess.run(args, capture_output=True, check=False, timeout=90)
                    need(r.returncode == 1 and not r.stderr and r.stdout.startswith(b"FAIL "),
                         "survivor or dirty termination: " + a)
    return len(seen)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--part":
        check = next(s for s in SUITES if s.__name__ == sys.argv[2])
        run((check,))
        return
    need(len(sys.argv) == 1, "arguments")
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    need(b"\r" not in raw and raw.endswith(b"\n") and not src.startswith("#!"), "file format")
    need(max(map(len, src.splitlines())) <= 115, "line length")
    for node in ast.walk(ast.parse(src)):
        need(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "float literal")
    run(SUITES)
    killed = physical(src)
    print("PASS n=1..6; PBW, matrices, centers, isomorphisms, symbols, residues, strata, Hilbert")
    print("PASS %d distinct physical mutants in both modes; %d clean rejections" % (killed, 2 * killed))


if __name__ == "__main__":
    try:
        main()
    except Failed as err:
        print("FAIL", err)
        sys.exit(1)
