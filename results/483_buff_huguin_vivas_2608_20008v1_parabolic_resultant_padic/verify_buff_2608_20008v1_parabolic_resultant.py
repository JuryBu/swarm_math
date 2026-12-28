"""Exact finite checks for a cyclotomic iteration and its ramification argument."""
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(condition, label):
    if not condition:
        print("REJECT:", label)
        raise SystemExit(7)


class Ring:
    def __init__(self, phi, modulus):
        self.phi = phi
        self.e = len(phi) - 1
        self.mod = modulus

    def red(self, a):
        v = list(a) + [0] * max(0, self.e - len(a))
        for i in range(len(v) - 1, self.e - 1, -1):
            t = v[i] % self.mod
            if t:
                for j, c in enumerate(self.phi[:-1]):
                    if c:
                        v[i - self.e + j] -= t * c
        return [u % self.mod for u in v[:self.e]]

    def mul(self, a, b):
        tmp = [0] * (2 * self.e - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                tmp[i + j] += x * y
        return self.red(tmp)

    def xmul(self, a):
        return self.red([0] + a)

    def norm(self, a, n):
        v = self.red([1])
        for j in range(1, n):
            if math.gcd(j, n) == 1:
                b = [0] * n
                for i, x in enumerate(a):
                    b[(i * j) % n] += x
                v = self.mul(v, self.red(b))
        check(not any(v[1:]), "norm rationality")
        return v[0]


def iter_series(ring, n, d):
    # Truncated substitution F(P)=X*(P-P*P), exact carry-free bivariate square.
    e = ring.e
    w = ((d + 1) * e * ring.mod ** 2).bit_length() // 8 + 1
    stride = 2 * e
    block = w * stride
    mask = (1 << (8 * block * (d + 1))) - 1
    a = [ring.red([int(i == 1)]) for i in range(d + 1)]
    for step in range(n):
        pad = bytes(w * e)
        data = b"".join(b"".join(v.to_bytes(w, "little") for v in row) + pad for row in a)
        packed = int.from_bytes(data, "little")
        sq = ((packed * packed) & mask).to_bytes(block * (d + 1), "little")
        result = []
        for i, row in enumerate(a):
            pos = i * block
            t = [-int.from_bytes(sq[j:j + w], "little") for j in range(pos, pos + (stride - 1) * w, w)]
            for j, x in enumerate(row):
                t[j] += x
            result.append(ring.xmul(ring.red(t)))
        a = result
    return a


def classical(p, steps, d):
    f = [0, 1] + [0] * (d - 1)
    for unused in range(steps):
        f = [(f[j] - sum(f[k] * f[j - k] for k in range(1, j))) % p for j in range(d + 1)]
    f[1] -= 1
    return f


def frac_ram(p, r):
    for t in range(r + 1):
        q = sum(p ** k for k in range(t + 1))
        v = classical(p, p ** t, q + 2)
        a = (-1) ** (t + 1) % p
        check(not any(v[:q + 1]), "ramification lower terms")
        check(v[q + 1] == a, "ramification leading term")
        if t:
            check(v[q + 2] == a, "centralizer second term")
        else:
            check(v[q + 2] == 0, "initial cubic term")


def finite_difference(p, q, a, b):
    # Compute the actual first two coefficients of each finite difference by composition.
    d = p * q + 2
    phi = [int(i == 1) for i in range(d + 1)]
    aa, bb = 1, 0
    for k in range(p):
        target = (k + 1) * q + 2
        new = [0] * (d + 1)
        for j, c in enumerate(phi):
            if not c:
                continue
            # [z^(j+l*q+h)] f(z)^j from choosing l nonlinear factors, of which h are b terms.
            for l in range(1, min(j, (d - j) // q) + 1):
                for h in range(min(l, d - j - l * q) + 1):
                    new[j + l * q + h] += c * math.comb(j, l) * math.comb(l, h) * a ** (l - h) * b ** h
        phi = [v % p for v in new]
        m = 1 + k * q
        second = aa * (m * b + int(q == 1) * math.comb(m, 2) * a * a) + bb * (m + 1) * a
        aa, bb = aa * m * a % p, second % p
        check(not any(phi[:target - 1]), "difference lower coefficients")
        check(phi[target - 1:target + 1] == [aa, bb], "two difference recurrences")
    pred = pow(a, p - 1, p) * ((a * a if q == 1 else 0) - b) % p
    check(aa == 0 and bb == pred, "p-fold leading coefficient")


def independent_coeff(ring, n):
    # Gaussian-Pascal recursion for the numerator of the formal linearizing series.
    one = ring.red([1])
    zero = ring.red([])
    seq = [one]
    row = [one]
    mon = [one]
    for k in range(n):
        ans = zero[:]
        for i, qbin in enumerate(row):
            term = ring.mul(qbin, ring.mul(seq[i], seq[k - i]))
            ans = [(u + v) % ring.mod for u, v in zip(ans, term)]
        seq.append(ans)
        mon.append(ring.xmul(mon[-1]))
        new = [one]
        for i in range(1, k + 1):
            t = ring.mul(mon[i], row[i])
            new.append([(u + v) % ring.mod for u, v in zip(row[i - 1], t)])
        row = new + [one]
    return seq[-1]


def determinant(ring, x):
    # Bareiss on a matrix of canonical modular lifts, not on an integer resultant of the iterates.
    cols = [x]
    for j in range(1, ring.e):
        cols.append(ring.xmul(cols[-1]))
    mat = [list(v) for v in zip(*cols)]
    last, sign = 1, 1
    for k in range(ring.e - 1):
        i = next((h for h in range(k, ring.e) if mat[h][k]), None)
        if i is None:
            return 0
        if i != k:
            mat[k], mat[i] = mat[i], mat[k]
            sign = -sign
        lead = mat[k][k]
        for h in range(k + 1, ring.e):
            for j in range(k + 1, ring.e):
                v = lead * mat[h][j] - mat[h][k] * mat[k][j]
                check(v % last == 0, "Bareiss divisibility")
                mat[h][j] = v // last
        last = lead
    return sign * mat[-1][-1] % ring.mod


def local_factors(ring, p, r, n, m, neg):
    # Along the entire multiplier orbit, inspect the leading (1-X)-adic residue mod p.
    e = ring.e
    w = ring.red([1])
    unity = w[:]
    for k in range(1, n):
        w = ring.xmul(w)
        t, j = k, 1
        while t % p == 0:
            t //= p
            j *= p
        poly = [(a - b) % ring.mod for a, b in zip(unity, w)]
        v = [(-1) ** h * sum(math.comb(i, h) * poly[i] for i in range(h, e)) % p for h in range(j + 1)]
        check(v == [0] * j + [t % p], "all small-denominator valuations and residues")
        if k == 1:
            check(ring.norm(poly, n) == p, "uniformizer norm")
        if k == m:
            check(ring.norm(poly, n) == p ** m, "single ramification factor norm")
            factor = poly[:]
            omega = w[:]
    # (1-omega)J=p, omega=X^m. Divide by p only after raising precision in the identity.
    h = unity
    invnum = ring.red([])
    for k in range(p - 1):
        invnum = ring.red([a + (p - k - 1) * b for a, b in zip(invnum, h)])
        h = ring.mul(h, omega)
    check(ring.mul(factor, invnum) == ring.red([p]), "integral inverse numerator")
    prod = ring.mul(neg, invnum)
    check(all(x % p == 0 for x in prod), "factor divides the resonant coefficient")
    u = [x // p for x in prod]
    check(sum(u) % p == p - 1, "adjacent quotient residual unit")
    check(all((x - y) % (ring.mod // p) == 0 for x, y in zip(ring.mul(factor, u), neg)), "local factorization")
    check(ring.norm(u, n) % n == 1, "direct norm of quotient unit")


def pp(p, r):
    n = p ** r
    m = n // p
    e = n - m
    mod = p ** (m + r + 2)
    phi = [int(k % m == 0) for k in range(e + 1)]
    ring = Ring(phi, mod)
    a = iter_series(ring, n, n + 1)
    check(a[1] == ring.red([1]), "primitive multiplier")
    check(not any(any(row) for row in a[2:n + 1]), "all intermediate terms vanish")
    neg = ring.red([-x for x in a[n + 1]])
    local = [sum(math.comb(i, j) * neg[i] for i in range(j, e)) * (-1) ** j % p for j in range(m + 1)]
    check(local == [0] * m + [p - 1], "uniformizer leading residue")
    check(neg == independent_coeff(ring, n), "Gaussian numerator identity")
    norm = ring.norm(neg, n)
    check(norm == determinant(ring, neg), "determinant equals norm")
    check(norm % (p ** m) == 0, "norm divisibility")
    check((norm // (p ** m)) % n == 1, "full unit norm congruence")
    local_factors(ring, p, r, n, m, neg)
    frac_ram(p, r)
    return norm


def other():
    n, p = 15, 3
    phi = [1, -1, 0, 1, -1, 1, 0, -1, 1]
    ring = Ring(phi, p ** 14)
    a = iter_series(ring, n, n + 1)
    y = ring.red([-x for x in a[-1]])
    check(y == independent_coeff(ring, n), "mixed Gaussian identity")
    norm = ring.norm(y, n)
    check(determinant(ring, y) == norm, "mixed norm identity")
    return norm


def orbit_check(p, r):
    # Model the elementary free-action lemma on O/(2) in the cyclotomic power basis.
    n = p ** r
    m = n // p
    e = n - m
    ring = Ring([int(j % m == 0) for j in range(e + 1)], 2)
    seen = set()
    for j in range(1, 2 ** e):
        v = tuple(j >> i & 1 for i in range(e))
        if v in seen:
            continue
        w = v
        for k in range(n):
            check(w not in seen, "orbit has full length")
            seen.add(w)
            w = tuple(ring.xmul(list(w)))
        check(w == v, "orbit closes")
    check(len(seen) == 2 ** e - 1, "orbit exhaustion")


def audit():
    for p in (3, 5, 7):
        for q in (1, 1 + p):
            for a, b in ((1, 2), (2, 0), (-1, -1)):
                finite_difference(p, q, a, b)
    orbit_check(3, 1)
    orbit_check(3, 2)
    orbit_check(5, 1)
    probes = [(3, 1, 21), (5, 1, 55), (7, 1, 350), (3, 2, 513)]
    probes.extend([(3, 3, 2145447), (5, 2, 393750), (7, 2, 888602897)])
    for p, r, expect in probes:
        got = pp(p, r)
        check(got == expect, "independent reference residue")
        print("p=%d r=%d residue=%d unit=%d" % (p, r, got, got // p ** (p ** (r - 1))))
    nonpp = other()
    check(nonpp == 1226907 and nonpp % 3 ** 8 == 0 and nonpp % 3 ** 9 != 0, "mixed-period control")
    print("n=15 residue mod 3^14=1226907; v3=8, lower bound=4")
    print("finite-difference, commutation, uniformizer and norm checks passed")


# BEGIN MUTATION DRIVER
MUT = [
    ("v[i - self.e + j] -= t * c", "v[i - self.e + j] += t * c"),
    ("v[:self.e]]", "v[:self.e][::-1]]"),
    ("tmp[i + j] += x * y", "tmp[i + j] += 2 * x * y"),
    ("return self.red([0] + a)", "return self.red(a + [0])"),
    ("v = self.red([1])", "v = self.red([2])"),
    ("for j in range(1, n):", "for j in range(2, n):"),
    ("math.gcd(j, n) == 1", "math.gcd(j, n) != 1"),
    ("b[(i * j) % n] += x", "b[(i + j) % n] += x"),
    ("return v[0]", "return (-v[0]) % self.mod"),
    ("int(i == 1)]) for i", "int(i == 2)]) for i"),
    ("for step in range(n):", "for step in range(n - 1):"),
    ("packed * packed", "packed + packed"),
    ("t = [-int.from_bytes", "t = [int.from_bytes"),
    ("t[j] += x", "t[j] -= x"),
    ("result.append(ring.xmul(ring.red(t)))", "result.append(ring.red(t))"),
    ("f = [0, 1] +", "f = [0, 2] +"),
    ("for unused in range(steps):", "for unused in range(steps + 1):"),
    ("f[j] - sum", "f[j] + sum"),
    ("f[1] -= 1", "f[1] += 1"),
    ("q = sum(p ** k", "q = 1 + sum(p ** k"),
    ("a = (-1) ** (t + 1) % p", "a = (-1) ** t % p"),
    ("v = lead * mat[h][j] - mat[h][k] * mat[k][j]", "v = lead * mat[h][j] + mat[h][k] * mat[k][j]"),
    ("phi = [int(i == 1)", "phi = [int(i == 2)"),
    ("aa, bb = 1, 0", "aa, bb = 0, 1"),
    ("new[j + l * q + h] +=", "new[j + l * q + h] -="),
    ("math.comb(j, l) * math.comb(l, h)", "math.comb(j - 1, l) * math.comb(l, h)"),
    ("a ** (l - h) * b ** h", "a ** (l - h) * b ** (h + 1)"),
    ("m = 1 + k * q", "m = 2 + k * q"),
    ("m * b + int(q == 1)", "m * b - int(q == 1)"),
    ("bb * (m + 1) * a", "bb * m * a"),
    ("aa * m * a % p", "aa * m * b % p"),
    ("(a * a if q == 1 else 0) - b", "(a * a if q == 1 else 0) + b"),
    ("mod = p ** (m + r + 2)", "mod = p ** m"),
    ("int(k % m == 0)", "int((k + 1) % m == 0)"),
    ("neg = ring.red([-x", "neg = ring.red([x"),
    ("sum(math.comb(i, j) * neg[i]", "sum(neg[i]"),
    ("* (-1) ** j % p", "* (-1) ** (j + 1) % p"),
    ("norm // (p ** m)", "norm // (p ** (m - 1))"),
    ("phi = [1, -1, 0, 1, -1, 1, 0, -1, 1]", "phi = [1, 1, 0, 1, -1, 1, 0, -1, 1]"),
    ("2 ** e - 1, \"orbit exhaustion\"", "2 ** e - 2, \"orbit exhaustion\""),
    ("for k in range(n):\n            check(w", "for k in range(n - 1):\n            check(w"),
    ("(3, 2, 513)", "(3, 2, 514)"),
    ("(5, 2, 393750)", "(5, 2, 393749)"),
    ("(3, 3, 2145447)", "(3, 3, 2145448)"),
]


def mutations():
    src = Path(__file__).read_text(encoding="ascii")
    a, b = src.split("# BEGIN MUTATION DRIVER\n")
    with tempfile.TemporaryDirectory() as base:
        for i, (old, new) in enumerate(MUT, 1):
            check(a.count(old) == 1, "ambiguous site %d" % i)
            out = Path(base, "mut_%02d.py" % i)
            out.write_bytes((a.replace(old, new, 1) + "# BEGIN MUTATION DRIVER\n" + b).encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            child = subprocess.run(cmd + [str(out)], capture_output=True, timeout=60)
            if child.returncode != 7 or child.stderr or b"REJECT: " not in child.stdout:
                print("bad physical mutation", i, child.returncode, child.stdout[-150:], child.stderr[-100:])
                raise SystemExit(9)
    print("physical mutations killed: %d/%d; each rc=7, stderr=0 bytes" % (len(MUT), len(MUT)))


if __name__ == "__main__":
    audit()
    if sys.argv[1:] == ["--mutations"]:
        mutations()
