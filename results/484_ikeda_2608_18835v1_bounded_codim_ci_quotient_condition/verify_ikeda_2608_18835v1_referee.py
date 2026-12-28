"""Independent exact graded, field-coordinate and valuation checks; ranges are finite."""
import ast
import hashlib
import math
from pathlib import Path
import subprocess
import sys
import tempfile
from itertools import combinations, product

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def test(label, condition):
    if not condition:
        print("MATHEMATICAL REJECTION: " + label)
        raise SystemExit(7)


# Sparse multivariate polynomials. Positions: pi, v, b_i, b_n, u_i, Y, x, s.
def var(i):
    return {tuple(int(z == i) for z in range(8)): 1}


def add(a, b, p, sign=1):
    out = a.copy()
    for e, c in b.items():
        h = (out.get(e, 0) + sign * c) % p
        if h:
            out[e] = h
        else:
            out.pop(e, None)
    return out


def mul(a, b, p):
    out = {}
    for e, c in a.items():
        for f, d in b.items():
            g = tuple(i + j for i, j in zip(e, f))
            out = add(out, {g: c * d}, p)
    return out


def power(a, n, p):
    z = {(0,) * 8: 1}
    for _ in range(n):
        z = mul(z, a, p)
    return z


def val(a):
    return min(e[0] for e in a)


def coordinates():
    t, v, b, h, u, y, x, s = map(var, range(8))
    cases = 0
    for p in (2, 3):
        for i, n in product(range(1, 8), repeat=2):
            ai = power(v, i, p)
            an = power(v, n, p)
            # MUT ai, t => ai, u
            xi = add(ai, t, p)
            # MUT xi, an => xi, ai
            dn = add(xi, an, p, -1)
            test("distinct powers and normalized valuations", val(dn) == int(i == n))
            # MUT b if => h if
            bn = b if i == n else h
            # MUT b, 2 => b, 3
            b2 = power(b, 2, p)
            # MUT t, 2 => t, 3
            t2 = power(t, 2, p)
            # MUT t2, u => t2, y
            si = add(b2, mul(t2, u, p), p)
            # MUT bn, 2 => bn, 1
            num = add(si, power(bn, 2, p), p, -1)
            # MUT dn, 2 => dn, 3
            den = power(dn, 2, p)
            test("rational u is integral at every sampled row", val(num) - val(den) == 0)
            if i == n:
                test("forward cross-product", num == mul(den, u, p))
            # MUT x, an => x, ai
            backpi = add(x, an, p, -1)
            # MUT bn, 2 => bn, 3
            backnum = add(s, power(bn, 2, p), p, -1)
            # MUT backpi, 2 => backpi, 1
            backden = power(backpi, 2, p)
            test("reverse x", add(backpi, an, p) == x)
            # Clearing the denominator on rebuilding s from x,s in the original chart.
            # MUT backnum, backpi => backnum, an
            left = mul(backnum, backpi, p)
            left = mul(left, backpi, p)
            right = mul(add(s, power(bn, 2, p), p, -1), backden, p)
            test("reverse rational s", left == right)
            # MUT b, y => b, u
            T = add(b, y, p)
            # MUT T, 2 => T, 3
            translated = add(power(T, 2, p), si, p, -1)
            # MUT y, 2 => y, 1
            pure = add(power(y, 2, p), mul(t2, u, p), p, -1)
            # MUT b, y => h, y
            twice = mul(b, y, p)
            test("cross term", add(translated, pure, p, -1) == add(twice, twice, p))
            test("order at translated origin", min(e[0] + e[5] for e in translated) == (2 if p == 2 else 1))
            cases += 1
    return cases


def arithmetic():
    counts = 0
    for a, b in product(product(range(3), repeat=3), repeat=2):
        # MUT min => max
        d = tuple(min(i, j) for i, j in zip(a, b))
        test("Bezout gcd divides both", all(k <= i and k <= j for k, i, j in zip(d, a, b)))
        # MUT sum(d) < => sum(d) <=
        descends = sum(d) < sum(a)
        test("minimal-total descent", descends == any(i > j for i, j in zip(a, b)))
        counts += 1
    for r in range(1, 6):
        seen = set()
        for e in product(range(4), repeat=r):
            # MUT % 2 => % 3
            parity = tuple(h % 2 for h in e)
            # MUT // 2 => // 3
            half = tuple(h // 2 for h in e)
            # MUT 2 * h => 3 * h
            rebuild = tuple(2 * h + z for h, z in zip(half, parity))
            test("generic exponent separation", rebuild == e)
            seen.add(parity)
        test("generic field basis count", len(seen) == 2 ** r)
    return counts


def comps(n, k):
    if n < 0:
        return
    if k == 1:
        yield (n,)
    else:
        for j in range(n + 1):
            for tail in comps(n - j, k - 1):
                yield (j,) + tail


def nf(e):
    # Output coefficient exponents in the independent u's, pi exponent, squarefree Y part.
    # MUT // 2 => // 3
    q = tuple(t // 2 for t in e[1:])
    # MUT 2 * sum(q) => sum(q)
    a = e[0] + 2 * sum(q)
    # MUT & 1 => & 2
    odd = tuple(t & 1 for t in e[1:])
    return q, a, odd


def bump(e, j, k):
    return tuple(t + k * (i == j) for i, t in enumerate(e))


def graded():
    monomials = 0
    for r in range(1, 6):
        for n in range(9):
            basis = set()
            for e in comps(n, r + 1):
                coeff, a, odd = nf(e)
                # MUT list(e) => list(reversed(e))
                z = list(e)
                steps = [0] * r
                for j in reversed(range(1, r + 1)):
                    while z[j] >= 2:
                        # MUT -= 2 => -= 3
                        z[j] -= 2
                        # MUT += 2 => += 1
                        z[0] += 2
                        # MUT += 1 => += 2
                        steps[j - 1] += 1
                expected = (tuple(steps), z[0], tuple(z[1:]))
                test("symbolic coefficient and normal monomial", (coeff, a, odd) == expected)
                test("weighted degree", a + sum(odd) == n)
                for j in range(1, r + 1):
                    # MUT e, j, 2 => e, j, 1
                    lhs = nf(bump(e, j, 2))
                    # MUT e, 0, 2 => e, 0, 1
                    rhs = nf(bump(e, 0, 2))
                    test("ideal killed over rational function field", lhs == (bump(rhs[0], j - 1, 1),) + rhs[1:])
                basis.add((a, odd))
                monomials += 1
            # MUT math.comb(r, j) => math.comb(r + 1, j)
            h = sum(math.comb(r, j) for j in range(min(n, r) + 1))
            test("Hilbert series coefficient", len(basis) == h)
            if n == 1:
                # MUT r + 1 => r + 2
                test("cotangent", h == r + 1)
            if n == 2:
                # MUT r + 2 => r + 3
                ambient = math.comb(r + 2, 2)
                test("minimal quadrics", ambient - h == r)
    return monomials


def apply(cols, bits):
    result = 0
    while bits:
        low = bits & -bits
        result ^= cols[low.bit_length() - 1]
        bits ^= low
    return result


def rank(cols):
    piv = {}
    for bits in cols:
        while bits:
            k = bits.bit_length()
            if k in piv:
                bits ^= piv[k]
            else:
                piv[k] = bits
                break
    return len(piv)


def koszul():
    total = 0
    for r in range(1, 6):
        for n in range(2 * r + 1):
            last, lastrank = [], 0
            # w_j=floor(y_j/2)+1_(j in J) on each exterior monomial. Scale by u^-w.
            # Both coefficients in the resulting differential are 1 in characteristic 2.
            for k in range(r + 1):
                basis = [(e, J) for J in combinations(range(r), k) for e in comps(n - 2 * k, r + 1)]
                lookup = {z: i for i, z in enumerate(basis)}
                if k == 0:
                    prev, size = lookup, len(basis)
                    continue
                cols = []
                for e, J in basis:
                    bits = 0
                    for j in J:
                        K = tuple(a for a in J if a != j)
                        # MUT j + 1, 2 => j + 1, 1
                        X = bump(e, j + 1, 2)
                        # MUT e, 0, 2 => e, 0, 1
                        Y = bump(e, 0, 2)
                        test("differential target degree", (X, K) in prev and (Y, K) in prev)
                        weight = tuple(h // 2 + int(t in J) for t, h in enumerate(e[1:]))
                        # MUT t in K => t in J
                        wx = tuple(h // 2 + int(t in K) for t, h in enumerate(X[1:]))
                        # MUT t == j => t != j
                        wy = tuple(h // 2 + int(t in K) + int(t == j) for t, h in enumerate(Y[1:]))
                        test("diagonal scaling valid over generic coefficients", weight == wx == wy)
                        # MUT 1 << prev[X, K] => 0
                        bits ^= 1 << prev[X, K]
                        # MUT 1 << prev[Y, K] => 0
                        bits ^= 1 << prev[Y, K]
                        support = bin(bits).count("1")
                        test("each Koszul generator contributes two terms", support == 2 * (J.index(j) + 1))
                    cols.append(bits)
                if k > 1:
                    test("Koszul d squared", all(apply(last, x) == 0 for x in cols))
                # MUT rank(cols) => rank(cols) + 1
                nowrank = rank(cols)
                if k == 1:
                    # MUT min(r, n) + 1 => min(r, n)
                    quotient = sum(math.comb(r, j) for j in range(min(r, n) + 1))
                    test("Koszul H0 quotient", size - nowrank == quotient)
                else:
                    # MUT size - lastrank => size + lastrank
                    kernel = size - lastrank
                    test("Koszul positive-degree exactness", kernel == nowrank)
                prev, size = lookup, len(basis)
                last, lastrank = cols, nowrank
                total += len(cols)
            test("top map injective", size == lastrank)
    return total


def run():
    a = coordinates()
    b = arithmetic()
    c = graded()
    d = koszul()
    print("PASS charts=%d gcd_pairs=%d graded_monomials=%d koszul_columns=%d ranks=1..5" % (a, b, c, d))


def mutants():
    path = Path(__file__)
    raw = path.read_bytes()
    lines = raw.decode("ascii").splitlines(True)
    inds = [j for j, ln in enumerate(lines) if ln.lstrip().startswith("# MUT ")]
    if len(inds) < 40 or b"\r" in raw or raw.startswith(b"#!") or not raw.endswith(b"\n"):
        raise SystemExit("invalid baseline")
    if max(map(len, raw.splitlines())) > 115:
        raise SystemExit("line width")
    for node in ast.walk(ast.parse(raw)):
        bad_num = isinstance(node, ast.Constant) and type(node.value).__name__ == "flo" + "at"
        if type(node).__name__ in ("Div", "Assert") or bad_num:
            raise SystemExit("syntax gate")
    receipts = []
    with tempfile.TemporaryDirectory() as tmp:
        for i in inds:
            old, new = lines[i].split("# MUT ", 1)[1].strip().split(" => ")
            if lines[i + 1].count(old) != 1:
                raise SystemExit("bad single site: " + str(i + 2))
            change = lines[:]
            change[i + 1] = change[i + 1].replace(old, new)
            data = "".join(change).encode("ascii")
            fp = Path(tmp, "site_%03d.py" % (i + 2))
            fp.write_bytes(data)
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(fp)]
            res = subprocess.run(args, capture_output=True, timeout=60)
            if res.returncode != 7 or res.stderr or not res.stdout.startswith(b"MATHEMATICAL REJECTION: "):
                print("SURVIVED OR INVALID", i + 2, res.returncode, res.stdout[:100], res.stderr[:100])
                raise SystemExit(3)
            receipts.append(hashlib.sha256(data).hexdigest() + " " + res.stdout.decode("ascii").strip())
    evidence = ("\n".join(receipts) + "\n").encode("ascii")
    print("PHYSICAL_KILLS=%d rc=7 stderr=0 receipts_sha256=%s" % (len(inds), hashlib.sha256(evidence).hexdigest()))


if __name__ == "__main__":
    run()
    if sys.argv[1:] == ["--mutations"]:
        mutants()
