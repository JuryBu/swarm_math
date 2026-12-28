"""Finite exact checks for a referee's proof audit. Not a test for infinite completeness."""
import ast
import itertools as it
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Fr

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class MathFailure(Exception):
    pass


def ck(ok, label):
    if not ok:
        raise MathFailure(label)


def digits(p):
    h = (p - 1) // 2  # swap p - 1=>p + 1
    bot = [(i, 0) for i in range(1 + h)]  # swap 1 + h=>0 + h
    top = [(i, 1) for i in range(h)]  # swap range(h)=>range(h + 1)
    return bot + top


def corr(n):
    return Counter(a - b for a in range(n) for b in range(n))  # swap a - b=>a + b


def mask(p):
    d = digits(p)
    h = p // 2
    slope = h + 1  # swap h + 1=>h
    ck(len(d) == p, "digit count")
    left = corr(h + 1)  # swap corr(h + 1)=>corr(h)
    left.subtract(corr(h))  # swap subtract=>update
    ck(left == Counter(range(-h, h + 1)), "real Laurent autocorrelation")
    powers = [x + slope * y for x, y in d]  # swap + slope=>- slope
    ck(set(powers) == set(range(p)), "unreduced consecutive powers")
    grid = set()
    for a, b in it.product(range(p), repeat=2):
        # For a p-th root, zero iff the multiplicities are all equal (minimal polynomial).
        mult = {(a * x + b * y) % p for x, y in d}  # swap b * y=>b * x
        if len(mult) == p:
            grid.add((a, b))
    ck(grid == {(a, a * slope % p) for a in range(1, p)}, "full prime grid vs Laurent conclusion")


def vp(x, p):
    n = 0
    while x and x % p == 0:
        n += 1
        x //= p
    return n


def layer(x, y, a, b, p):
    if not x or not y:
        return 0
    m, r = divmod(1 + vp(x, p), vp(a, p))  # swap 1 + vp=>2 + vp
    if r or not m or vp(y, p) != m * vp(b, p) - 1:  # swap - 1:=>+ 1:
        return 0
    u, rx = divmod(p * x, a ** m)  # swap a ** m=>b ** m
    v, ry = divmod(p * y, b ** m)  # swap p * y=>p * x
    if rx or ry or (v - (1 + p // 2) * u) % p:  # swap v - (=>v + (
        return 0
    return m


def shear(x, y, c):
    return (x, y + c * x)  # swap c * x=>c * y


def families(p):
    tests = 0
    for m, j, k in it.product(range(1, 6), range(1, p), (-2, 0, 1)):
        u = j + p * k
        v = (1 + p // 2) * j - p * k  # swap (1 + p // 2)=>(2 + p // 2)
        for a, b, c, survives in ((2*p, p*p, p, False), (p*p, p, 1, True), (p*p, p, -1, True)):
            x = a ** m * u // p  # swap * u // p=>* u
            y = b ** m * v // p  # swap * v // p=>* v
            ck(layer(x, y, a, b, p) == m, "input layer")
            qx, qy = shear(x, y, c)
            ck(layer(qx, qy, a, b, p) == (m if survives else 0), "opposite shears")
            good = Fr(c * a ** m * u, b ** m * p).denominator == 1  # swap * u,=>* (u + 1),
            ck(good == survives, "integer residue transport")
            tests += 1
    return tests


def classify(p):
    for s, t, c, m in it.product((1, 2, 3), (1, 2, 3), (1, p, p*p, -p), range(1, 5)):
        a, b = p ** s, p ** t  # swap p ** t=>p ** s
        x, y = a ** m // p, b ** m * (p // 2 + 1) // p
        same = layer(*shear(x, y, c), a, b, p) == m
        ck(same == (vp(c, p) + m * (s - t) >= 1), "prime-power cutoff")


def canonical(p, a, b, n):
    h = p // 2 + 1
    packet = {(0, 0)}
    for j in range(1, n + 1):
        dx = a ** j // p  # swap a ** j=>a ** (j - 1)
        dy = b ** j // p  # swap b ** j=>b ** (j - 1)
        packet = {(x + dx * i, y + dy * (i * h % p)) for x, y in packet for i in range(p)}
    return packet


def edges(packet, a, b, p, n):
    hist = Counter()
    for (x, y), (u, v) in it.combinations(packet, 2):
        lev = layer(x - u, y - v, a, b, p)
        ck(0 < lev <= n, "finite orthogonal packet")
        hist[lev] += 2
    expected = {m: (p - 1) * p ** (2*n - m) for m in range(1, n + 1)}  # swap 2*n - m=>2*n + m
    ck(hist == expected, "all depth multiplicities")


def auxiliary(n):
    f = {(0, 0)}
    for m in range(1, n + 1):
        s = pow(2, -m, 3)  # swap -m, 3=>0, 3
        g = 6 ** m // 3  # swap // 3=>// 2
        f = {(x + g * (s*j % 3), y + g * (2*j % 3)) for x, y in f for j in range(3)}
    return f


def auxcheck(f, n):
    ck(len(f) == 3 ** n, "auxiliary size")  # swap 3 ** n=>2 ** n
    for c in (-3, 0, 3):
        v = {shear(x, y, c) for x, y in f}
        edges(v, 3, 6, 3, n)
        for (x, y), (u, z) in it.combinations(v, 2):
            m = layer(x - u, y - z, 3, 6, 3)
            den = 6 ** m  # swap 6 ** m=>6 ** (m + 1)
            i, r = divmod(3 * (x - u), den)
            j, t = divmod(3 * (y - z), den)
            ck(not (r or t) and (j - 2 * 2 ** m * i) % 3 == 0, "auxiliary line")


def modsign(n, r, start):
    mod = 1 << n
    for h in range(start, start + mod + 1):
        k = pow(3, h, mod)
        for s in (1, -1):
            if (s * k - r) % mod == 0:
                return s, h
    raise MathFailure("signed power coverage")


def lift(n, r, start):
    mod = 1 << n
    if r % 2:
        return [modsign(n, r, start)]
    a = modsign(n, 1, start)  # swap n, 1, start=>n, -1, start
    b = modsign(n, r - 1, a[1] + 10)  # swap r - 1=>r + 1
    return [a, b]


def shifts():
    for n in range(1, 9):
        mod = 2 ** n
        for r in range(mod):
            w = lift(n, r, 12)
            v = sum(s * pow(3, h, mod) for s, h in w)  # swap s * pow=>1 * pow
            ck((v - r) % mod == 0, "residue of two signed powers")
            ck(all(h >= 12 for s, h in w), "remote powers")
            ck(len(w) == 1 or w[1][1] - w[0][1] >= 10, "power separation")
    for k in range(1, 10):
        ck(vp(3 ** (2 ** k) - 1, 2) == k + 2, "order by squaring")


def quantitative():
    # Rotation to the arc midpoint: Re >= 1 - (pi * phase-width)^2 / 2.
    pi_hi = Fr(22, 7)
    width = Fr(1, 2) * (Fr(1, 2) + Fr(1, 5))  # swap Fr(1, 5)=>Fr(1, 2)
    center = 1 - (pi_hi * width) ** 2 * Fr(1, 2)
    axis_tail = 1 - (pi_hi * Fr(1, 6)) ** 2 * Fr(1, 2)  # swap Fr(1, 6)=>Fr(1, 2)
    # |(2+zeta_3)/3|^2 = 1/3. Use its strict lower bound 1/2 before squaring the product.
    fst = Fr(4 + 1 - 2, 9)  # swap + 1 - 2=>+ 1 + 2
    ck(fst == Fr(1, 3) and fst > Fr(1, 4), "first axial mask")
    axis = axis_tail * Fr(1, 2)
    ck(center > Fr(1, 3) and axis > Fr(1, 4), "compact and axial lower bounds")
    ck(1 - (pi_hi * Fr(1, 6)) ** 2 * Fr(1, 2) == axis_tail, "axial range")
    return center, axis


def centered(r, d):
    return (r + d // 2) % d - d // 2  # swap - d // 2=>+ d // 2


def choose_lifts(f, n):
    center, axis = quantitative()
    out = set()
    d, e = 3 ** n, 6 ** n
    keep = auxiliary(1)
    ck(keep <= f, "old leaves in full packet")
    for x, y in f:
        if (x, y) in keep:
            ck(2*abs(x) <= d and 2*abs(y) <= e, "old leaves in centered square")
            out.add((x, y))
            continue
        u, v = centered(x, d), centered(y, e)
        r = (x - u) // d  # swap // d=>// e
        w = lift(n, r, 15)
        base = Fr(u, d)
        other = Fr(v, e)
        lb = center
        for s, h in w:
            # Uniform independent-tail error <= 4*pi*(|base|/(2*3^h)+|other|/(5*6^h)).
            er = 16 * (abs(base) * Fr(1, 2*3**h) + abs(other) * Fr(1, 5*6**h))
            ck(er < Fr(1, 400), "quantitative tail factorization")
            lb = lb * axis - er  # swap lb * axis - er=>lb * axis - 1
            base += s * 3 ** h  # swap s * 3 ** h=>s * 2 ** h
        ck(lb > Fr(1, 192), "uniform lower bound after lifts")
        nx = d * base  # swap d * base=>e * base
        ck(nx.denominator == 1 and (nx - x) % e == (v - y) % e == 0, "leaf representative")
        out.add((int(nx), v))
    ck(keep <= out, "old leaves unchanged")
    return out


def scalar():
    for q in (1, 2, 3, 7):
        b = 3 * q  # swap 3 * q=>6 * q
        ts = {sum(k * b ** i for i, k in enumerate(v)) for v in it.product((-1, 0, 1), repeat=4)}
        for t in ts:
            x = q * (1 + (b - 1) * t)  # swap 1 + (b - 1)=>1 + b
            if t == 1:
                ck(layer(x, -x, b, b, 3) == 2, "first carry into second layer")
            ck(layer(x, -x, b, b, 3) > 0, "missing fixed scalar frequency")
        for t in ts:
            x, y = q * t, -q * t
            ck((x, -x) == (x, y), "rank-one fixed line")
    for m in range(-24, 25):
        ck(1 - 2 * m != 0, "endpoint odd marginal frequency")  # swap 1 - 2=>2 - 2
    for a in (3, -3):
        for d in (1, 2, 4):
            f = canonical(3, a, -6, d)
            edges(f, a, -6, 3, d)


def finite_trace():
    # Two-word finite product Q=(3,6). Conditional tail phases of e_t have period 36.
    # Trace on the three first-word functions; 9 times squared mask avoids divisions.
    full = canonical(3, 3, 6, 2)
    for f, expected in ((full, 27), (full - {(0, 0)}, 18), ({(0, 0)}, 9)):
        c = [0] * 36
        for x, y in f:
            phases = (0, 4*x, y)
            for u, v in it.product(phases, repeat=2):
                c[(u-v) % 36] += 1
        # Phi_36(z)=z^12-z^6+1, so z^12=z^6-1.
        for j in range(35, 11, -1):
            c[j-6] += c[j]
            c[j-12] -= c[j]
        ck(c[:12] == [expected] + [0]*11, "exact finite cylinder trace in cyclotomic coordinates")


def suite():
    ps = (3, 5, 7, 11, 13, 17, 19)
    tests = 0
    for p in ps:
        mask(p)
        tests += families(p)
        classify(p)
        depth = 3 if p == 3 else 1
        a, b = p*p, p
        f = canonical(p, a, b, depth)
        edges(f, a, b, p, depth)
        edges({shear(x, y, 1) for x, y in f}, a, b, p, depth)
    for a, b, old, new in ((6, 9, (2, 6), (2, 12)), (3, 6, (1, 4), (1, 7))):
        f = canonical(3, a, b, 3)
        ck(old in f and shear(*old, 3) == new and layer(*new, a, b, 3) == 0, "canonical failure")
    finite_trace()
    shifts()
    f = auxiliary(4)
    auxcheck(f, 4)
    g = choose_lifts(f, 4)
    auxcheck(g, 4)
    scalar()
    print("PASS: primes 3,5,7,11,13,17,19; transported edges tested:", tests)
    print("PASS: two 81-leaf base-6 packets; 510 binary residues; Fourier lower bound > 1/192")


def mutations():
    src = pathlib.Path(__file__).read_bytes()
    ck(src.isascii() and b'\r' not in src and not src.startswith(b'#!'), "source format")
    ck(max(map(len, src.splitlines())) <= 115, "line width")
    tree = ast.parse(src)
    ck(not any(isinstance(z, (ast.Assert, ast.Div)) for z in ast.walk(tree)), "syntax gate")
    ck(not any(isinstance(z, ast.Constant) and type(z.value) is float for z in ast.walk(tree)), "float gate")
    lines = src.decode("ascii").splitlines(keepends=True)
    edits = []
    marker = "  # " + "swap "
    for i, line in enumerate(lines):
        if marker in line:
            code, hint = line.rstrip("\n").split(marker)
            a, b = hint.split("=>")
            ck(code.count(a) == 1, "unique edit target")
            edits.append((i, code.replace(a, b) + "\n"))
    ck(len(edits) >= 35, "mutation count")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as folder:
        for index, (i, replacement) in enumerate(edits, 1):
            dest = pathlib.Path(folder, "physical_%02d.py" % index)
            dest.write_bytes(("".join(lines[:i] + [replacement] + lines[i+1:])).encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(dest)], capture_output=True, timeout=40)
            ok = res.returncode == 1 and res.stdout.startswith(b"MATH_FAIL: ") and res.stderr == b""
            if not ok:
                raise MathFailure("mutant %d line %d not killed cleanly: %r" % (index, i+1, res.stdout[:64]))
    print("PASS: %d physical source mutants, fresh processes, explicit math failure, zero stderr" % len(edits))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutations"]:
            mutations()
        elif not sys.argv[1:]:
            suite()
        else:
            raise MathFailure("unknown option")
    except MathFailure as error:
        print("MATH_FAIL:", error)
        sys.exit(1)
