"""Integer certificates for an eleven-term radical inequality and a degree bound."""

import ast
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import defaultdict
from fractions import Fraction

A = (
    (13, 0, 0, 7, 29),
    (-13, 0, 0, 29, 7),
    (720896, 5, 31, 0, 0),
    (-720896, 31, 5, 0, 0),
    (9371648, 23, 9, 2, 2),
    (-9371648, 9, 23, 2, 2),
    (-572, 1, 1, 17, 17),
    (-45760, 3, 3, 15, 15),
    (-304128, 5, 5, 13, 13),
    (-7667712, 11, 11, 7, 7),
    (9371648, 17, 17, 1, 1),
)
B = (
    (11, 0, 0, 5, 31),
    (-11, 0, 0, 31, 5),
    (-2288, 2, 2, 9, 23),
    (2288, 2, 2, 23, 9),
    (-13631488, 29, 7, 0, 0),
    (13631488, 7, 29, 0, 0),
    (-572, 1, 1, 17, 17),
    (1916928, 7, 7, 11, 11),
    (311427072, 13, 13, 5, 5),
    (749731840, 15, 15, 3, 3),
    (149946368, 17, 17, 1, 1),
)
SPEC_A = ((1, 0, 7, 13), (2, 5, 0, -11 * 2**16), (2, 9, 2, 143 * 2**16))
SPEC_B = ((1, 0, 5, 11), (1, 2, 9, -2288), (2, 7, 0, -13 * 4**10))


class Reject(Exception):
    pass


def must(test, reason):
    if not test:
        raise Reject(reason)


def gw(d, j):
    return d * math.comb(d - j, j) // (d - j)


def extract(spec):
    entries = defaultdict(int)
    for typ, a, b, weight in spec:
        d = 18 - a - b
        if typ == 1:
            u, v = (a, a, b, b + 2*d), (a, a, b + 2*d, b)
        else:
            u, v = (a + 2*d, a, b, b), (a, a + 2*d, b, b)
        entries[u] += weight
        entries[v] += weight * (-1)**d
        for j in range(d // 2 + 1):
            slot = a + (d - 2*j if typ == 1 else 2*j)
            scale = 4**(d - 2*j) if typ == 1 else 1
            entries[slot, slot, 18-slot, 18-slot] -= weight * gw(d, j) * scale
    return sorted((w, *ex) for ex, w in entries.items() if w)


def expand(term):
    w, a, b, c, d = term
    pol = [0] * (a + b + c + d + 1)
    for i in range(c+1):
        for j in range(d+1):
            pol[a+i+j] += w * (-1)**(c-i) * math.comb(c, i) * math.comb(d, j)
    return pol


def values(fam, t):
    return [w * t**a * (t-1)**c * (t+1)**d for w, a, b, c, d in fam]


def all_sums(nums):
    sums = [0]
    for n in nums:
        sums += [x+n for x in sums]
    return sums


def root_data(rows):
    zero = [0]*37
    sums = [zero]
    for row in rows:
        sums += [[x+y for x, y in zip(v, row)] for v in sums]
    must(sums[-1] == zero and len(sums) == 2048, "full homogeneous identity")
    best, attaining = Fraction(0), []
    for mask, row in enumerate(sums[1:-1], 1):
        d = max((j for j, x in enumerate(row) if x), default=-1)
        must(d >= 0, "identically zero proper subsum")
        m = max(map(abs, row[:d]), default=0)
        bound = 1 + Fraction(m, abs(row[d]))
        if bound > best:
            best, attaining = bound, []
        if best == bound:
            attaining.append(mask)
    return best, attaining


def prime(p):
    return p >= 2 and all(p % d for d in range(2, math.isqrt(p)+1))


def factors(n, primes):
    n = abs(n)
    must(n > 0, "zero has no finite factorization")
    out = []
    for p in primes:
        e = 0
        while n % p == 0:
            n //= p
            e += 1
        out.append(e)
    must(n == 1, "incomplete prime list")
    return out


def certificate(k, power, primes, rad):
    must(all(prime(p) for p in primes) and sorted(set(primes)) == primes, "composite or repeated factor")
    vals = values(A, 1 << k)
    exps = [factors(x, primes) for x in vals]
    must(all(any(col) for col in zip(*exps)), "extraneous prime")
    h = max(map(abs, vals))
    must(math.prod(primes) == rad and h > rad**power and math.gcd(*vals) == 1, "integer power certificate")
    must(h == vals[0], "height witness")
    print("certificate", k, factors((1 << (2*k))-1, primes), rad, h.bit_length(), (rad**power).bit_length())


def top_slots():
    # Increasing-power coefficient arrays certify the cross-product identity over Z[s].
    def mul(u, v):
        ans = [0]*(len(u)+len(v)-1)
        for i, x in enumerate(u):
            for j, y in enumerate(v):
                ans[i+j] += x*y
        return ans
    lhs = [10*x-3*y for x, y in zip(mul([0, 1], [1, 1]), mul([5, 1], [2, 1]))]
    must(lhs == mul([-3, 1], [10, 7]), "top-slot factorization")
    for s in range(1, 81):
        c, b = 2*s+1, 2*s+7
        must(Fraction(gw(c, s-1), gw(c, s)) == Fraction(s*(s+1), 6), "small top ratio")
        must(Fraction(gw(b, s+1), gw(b, s+2)) == Fraction((s+5)*(s+2), 20), "large top ratio")
    must(gw(13, 4) == 13*gw(7, 2) and gw(13, 5) == 13*gw(7, 3), "upper slots")
    must(gw(13, 2)-13*gw(7, 0) == 4*gw(13, 1), "lower slots")
    # a = first of the two lower slots. With top slots untouched, j=1 or 2.
    # The two residual polynomials in a factor as shown in the text.
    for j in (1, 2):
        gap = [4*j*j-2, 4*j-3, -1]
        want = mul([1, 1], [2, -1]) if j == 1 else mul([2, 1], [7, -1])
        must(gap == want, "lower slot equation")
    a, j = 7, 2
    alpha, d1 = a-2, a+2*j
    must((alpha+13, d1, 6+9-4) == (18, 11, 11), "half-degree and length")


def main_math():
    top_slots()
    # sigma(X,Y)=(X-Y,X+Y); the signed global multiplier is fixed, not fitted.
    dual = sorted((w*(-2)**c*2**d, d, c, a, b) for w, a, b, c, d in A)
    dual_b = sorted(((2**16)*w, a, b, c, d) for w, a, b, c, d in B)
    must(dual == dual_b, "harmonic substitution")
    const = [2, 3, 5, 11, 13]
    must(math.prod(const) == 4290 and math.prod(p for p in const if p != 3) == 1430, "radical support")
    must((4-1) % 3 == 0 and max(abs(s[0]) for s in A+B) < 2**30, "uniform estimates")
    must(all(map(prime, const)), "coefficient prime list")
    for idx, (fam, spec, p, half, lc) in enumerate(((A, SPEC_A, 11, 5, 13), (B, SPEC_B, 13, 6, 11))):
        must(extract(spec) == sorted(fam), "Girard-Waring term collection")
        must(all(sum(s[1:]) == 36 and s[0] for s in fam), "degree or zero term")
        must(len({s[1:] for s in fam}) == len(fam) == 11, "distinct divisors")
        fac = [factors(s[0], const) for s in fam]
        must(all(any(col) for col in zip(*fac)), "coefficient prime union")
        must(max(abs(s[0]) for s in fam if s[2] == 0) == lc, "height leading coefficient")
        must(all(pow(2, j, p) not in (1, p-1) for j in range(1, half)), "premature order")
        must(pow(2, half, p) == p-1, "order endpoint")
        for t in range(1, p):
            hits = all(x % p == 0 for x in values(fam, t))
            must(hits == (t*t % p == 1), "exceptional prime residue support")
        pure = fam[2 if idx == 0 else 5]
        must(abs(pure[0]) == p * 2**(16 if idx == 0 else 20) and pure[3:] == (0, 0), "pure-power gcd cap")
        must(fam[0][1:3] == (0, 0) and abs(fam[0][0]) % 2 == 1, "odd unit")
        if not idx:
            # Ordered affine functions are strictly increasing for k >= 1.
            v = [(s[1], (abs(s[0]) & -abs(s[0])).bit_length()-1) for s in fam[2:]]
            seq = sorted(v, key=lambda pair: sum(pair))
            must(all(i <= j and i+u < j+w for (i, u), (j, w) in zip(seq, seq[1:])), "two-adic separation")
        rows = [expand(term) for term in fam]
        bound, masks = root_data(rows)
        check_bound = ((42615237, 321, 64), (302950109, 717, 16))[idx]
        must((bound, masks[0], len(masks)) == check_bound, "Cauchy maximum")
        print("bound, first mask, multiplicity", idx+1, bound, masks[0], len(masks))
        sums1 = all_sums(values(fam, 2))
        bad1 = [i for i in range(1, 2047) if sums1[i] == 0]
        must(not bad1, "k=1 proper subsum")
        for k in range(1, 61):
            t = 1 << k
            vals = values(fam, t)
            must(all(vals) and not sum(vals), "specialization")
            leader = 0 if k >= 2 else (3, 4)[idx]
            must(max(map(abs, vals)) == abs(vals[leader]), "exact height")
            must(math.gcd(*vals) == (p if k % half == 0 else 1), "specialized gcd")
            if 2 <= k <= 30:
                sums = all_sums(vals)
                good = len(sums) == 2048 and sums[-1] == sum(vals) and 0 not in sums[1:-1]
                must(good, "specialized proper subsum")
    small = [2, 3, 5, 7, 11, 13, 19, 37, 73, 109]
    certificate(18, 17, small, 167980943130)
    certificate(54, 18, small + [87211, 246241, 262657, 279073], 264422525203162518119608609358430)
# Degree search: pack signed coefficients into balanced base 2^96.
# In degrees <=12 the l1 norm of each unscaled column is <= 2^12.
BITS = 96
BASE = 1 << BITS


def first_digit(z):
    power = ((z & -z).bit_length()-1) // BITS
    digit = (z >> (power*BITS)) % BASE
    return power, digit-BASE if digit >= BASE//2 else digit


def degree_scan(deg):
    by = [[] for _ in range(deg+1)]
    expmap = {}
    for a in range(deg+1):
        for c in range(deg-a+1):
            for d in range(deg-a-c+1):
                b = deg-a-c-d
                z = BASE**a * (1-BASE)**c * (1+BASE)**d
                by[a].append(z)
                expmap[z] = (a, b, c, d)
    must(len(expmap) == math.comb(deg+3, 3), "monomial enumeration")
    support = {z: sum((e > 0) << i for i, e in enumerate(ex)) for z, ex in expmap.items()}
    eligible = {(b, mask): [w for w in group if not (mask & support[w])]
                for b, group in enumerate(by) for mask in range(16)}
    pairs = triples = fourths = primitive = 0
    ceilings = [0, 0, 0]
    for x, y in itertools.combinations(by[0], 2):
        f = x-y
        a, h = first_digit(f)
        must(a in (1, 2), "two-unit valuation ceiling")
        ceilings[a] += 1
        pairs += 1
        for z in by[a]:
            g = f-h*z
            if not g:
                continue
            b, j = first_digit(g)
            triples += 1
            mask = support[x] & support[y] & support[z]
            for w in eligible[b, mask]:
                rem = g-j*w
                if not rem:
                    continue
                fourths += 1
                c, q = first_digit(rem)
                if c <= b:
                    continue
                r, mod = divmod(rem, q)
                if mod or r not in expmap or expmap[r][0] != c:
                    continue
                cols = [expmap[i] for i in (x, y, z, w, r)]
                if all(min(s) == 0 for s in zip(*cols)):
                    primitive += 1
    return (pairs, triples, fourths, primitive, ceilings[1], ceilings[2])


def geometry():
    # z=t^2 pulls a three-mark degree-five identity back to four marks.
    witness = ((1, 10, 0, 0, 0), (-1, 0, 0, 5, 5), (-1, 0, 10, 0, 0),
               (-5, 4, 2, 2, 2), (-5, 2, 6, 1, 1))
    rows = [expand(s) for s in witness]
    must(all(sum(col) == 0 for col in zip(*rows)), "degree-ten witness")
    # A nonzero 4x4 minor suffices: the displayed relation has no zero coefficient.
    for cols in itertools.combinations(range(11), 4):
        m = [[r[i] for i in cols] for r in rows[:4]]
        det = sum((-1)**sum(p[i] > p[j] for i in range(4) for j in range(i+1, 4))
                  * math.prod(m[i][p[i]] for i in range(4)) for p in itertools.permutations(range(4)))
        if det:
            break
    must(det != 0 and all(min(s) == 0 for s in zip(*(r[1:] for r in witness))), "primitive circuit")
    for deg in (10, 11, 12):
        result = degree_scan(deg)
        print("degree", deg, result, flush=True)
        records = {10: (2145, 116770, 707250, 6, 2050, 95),
                   11: (3003, 196515, 1183425, 0, 2878, 125),
                   12: (4095, 317112, 1884943, 0, 3934, 161)}
        must(result == records[deg], "high-degree search ledger")
# Physical mutation catalogue. Each replacement is confined to the mathematical source above.
def mutations():
    edits = []
    for tag, fam in (("A", A), ("B", B)):
        for row_no, term in enumerate(fam, 1):
            old = repr(term) + ","
            new = repr((term[0]+1, *term[1:])) + ","
            # Row seven is shared; target one particular table.
            edits.append((tag + str(row_no), tag + " = (", old, new))
    for name, old, new in (
        ("slot-direction", "slot = a + (d - 2*j", "slot = a + (d - j"),
        ("warings", "math.comb(d - j, j)", "math.comb(d - j, j) + 1"),
        ("harmonic", "w*(-2)**c*2**d", "w*2**c*2**d"),
        ("upper-factor", "mul([-3, 1], [10, 7])", "mul([-2, 1], [10, 7])"),
        ("lower-factor", "mul([2, 1], [7, -1])", "mul([3, 1], [7, -1])"),
        ("boundary", "13*gw(7, 3)", "12*gw(7, 3)"),
        ("normalizer", "p * 2**(16 if", "p * 2**(15 if"),
        ("order", "(A, SPEC_A, 11, 5, 13)", "(A, SPEC_A, 11, 4, 13)"),
        ("signed-expansion", "(-1)**(c-i)", "(-1)**i"),
        ("Cauchy", "1 + Fraction(m, abs(row[d]))", "2 + Fraction(m, abs(row[d]))"),
        ("bound-record", "42615237, 321", "42615236, 321"),
        ("second-bound", "302950109, 717", "302950108, 717"),
        ("subsum", "sums += [x+n for x in sums]", "sums += [x-n+1 for x in sums]"),
        ("radical", "math.prod(const) == 4290", "math.prod(const) == 1430"),
        ("cofactor", "87211, 246241", "87213, 246241"),
        ("power", "certificate(18, 17, small", "certificate(18, 18, small"),
        ("second-power", "certificate(54, 18, small", "certificate(54, 19, small"),
        ("radical-value", "167980943130)", "167980943131)"),
        ("witness", "(-5, 2, 6, 1, 1)", "(-4, 2, 6, 1, 1)"),
        ("primitive-filter", "if not (mask & support[w])", "if (mask & support[w])"),
        ("valuation-max", 'a in (1, 2), "two-unit', 'a in (1,), "two-unit'),
    ):
        edits.append((name, "", old, new))
    return edits


def check_format(source):
    must(source.isascii() and "\r" not in source and source.endswith("\n"), "ASCII and LF")
    must(not source.startswith("#!") and max(map(len, source.splitlines())) <= 115, "source layout")
    tree = ast.parse(source)
    must(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "integer-only source")
    must(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "float")


def mutate(source):
    start = "# Physical mutation catalogue."
    mathcode, sep, tail = source.partition(start)
    must(bool(sep), "mutation boundary")
    edits = mutations()
    with tempfile.TemporaryDirectory(prefix="radical_proof_") as d:
        for name, scope, old, new in edits:
            i = mathcode.index(scope) if scope else 0
            j = mathcode.index("\n)", i) if scope else len(mathcode)
            target = mathcode[i:j]
            must(target.count(old) == 1 and old != new, "bad mutation target " + name)
            changed = mathcode[:i] + target.replace(old, new) + mathcode[j:] + sep + tail
            path = pathlib.Path(d).joinpath(name + ".py")
            path.write_bytes(changed.encode("ascii"))
            for opt in ([], ["-O"]):
                proc = subprocess.run([sys.executable, "-B", "-S", *opt, str(path), "--child"],
                                      stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)
                must(proc.returncode == 41 and proc.stderr.startswith(b"MATH REJECT: "),
                     "surviving or invalid mutant " + name + " " + str(opt) + " " + repr(proc.stderr[:180]))
            print("killed both modes:", name, flush=True)
    print("mathematical kills", len(edits), "of", len(edits), "in each mode")


def run():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    args = sys.argv[1:]
    must(args in ([], ["--mutate"], ["--child"]), "usage: [--mutate]")
    if args != ["--child"]:
        raw = pathlib.Path(__file__).read_bytes().decode("ascii")
        check_format(raw)
    main_math()
    geometry()
    if args == ["--mutate"]:
        mutate(raw)
    print("PASS")


if __name__ == "__main__":
    try:
        run()
    except Reject as exc:
        print("MATH REJECT:", exc, file=sys.stderr)
        sys.exit(41)
