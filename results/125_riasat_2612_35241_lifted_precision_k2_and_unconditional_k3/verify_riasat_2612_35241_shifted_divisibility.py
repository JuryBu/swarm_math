import sys
import math
import subprocess
import tempfile
from pathlib import Path


def need(x, why):
    if not x:
        raise ValueError(why)


def sharp(r, eta):
    return math.lcm(abs((r + 1) * (1 - eta * (r + 2))), abs((r + 2) * (1 - eta * (r + 1))))


def ratio(r, eta):
    if eta == 1:
        return (r + 1) * math.gcd(r, 2)
    return (r + 2) * math.gcd(r + 1, 2)


def sign(r, s):
    v = pow(-1, min(r, s))
    return v if r <= s else -v


def w(r, e, u):
    return 2 * (r + u) - e * (r + 1) * (r + 2) * (r + 3)


def lcm_to(t):
    x = 1
    for i in range(1, t + 1):
        x = math.lcm(x, i)
    return x


def vp(n, p):
    a = 0
    while n % p == 0:
        n = divmod(n, p)[0]
        a += 1
    return a


def factors(n):
    d = 2
    out = []
    while d * d <= n:
        if n % d == 0:
            a = vp(n, d)
            n = divmod(n, pow(d, a))[0]
            out.append((d, a))
        d += 1
    if n > 1:
        out.append((n, 1))
    return out


def scan(cap):
    ordinary = 0
    active = 0
    bins = [0, 0, 0]
    for k in range(5, cap + 1):
        for r in range(2, k - 2):
            s = k - 1 - r
            z = min(r, s)
            eta = sign(r, s)
            q = math.comb(k - 1, z)
            n = k * q + r
            vals = [w(z, eta, u) for u in (1, 2, 3)]
            L = lcm_to(z + 3)
            for p, a in factors(k + 3):
                pa = pow(p, a)
                need(p <= q, 'small prime bound')
                e = vp(L, p)
                ordinary += 1
                if e >= a:
                    continue
                M = pow(p, a - e)
                sg = pow(-1, z)
                need((q - sg * math.comb(z + 3, 3)) % M == 0, 'local binomial')
                for u in (1, 2, 3):
                    v = u if r <= s else 4 - u
                    mult = 1 if r <= s else -1
                    need((2 * (n + u) - mult * vals[v - 1]) % M == 0, 'local branch')
                if n % pa >= pa - 3:
                    need(any(t % M == 0 for t in vals), 'retained branch')
                    active += 1
                    bins[0 if p == 2 else 1 if p == 3 else 2] += 1
    return ordinary, active, bins


def strong(z, eta, h):
    D = (z + 1) * (z + 2)
    A = (z + 1) * (h - eta * (z + 2))
    B = (z + 2) * (h - eta * (z + 1))
    C = math.lcm(abs(A), abs(B))
    q, r = divmod(C, D)
    need(r == 0, 'primitive lcm')
    return q


def verify2(cap):
    count = 0
    live = 0
    for k in range(5, cap + 1):
        for r in range(2, k - 2):
            s = k - 1 - r
            z = min(r, s)
            eta = sign(r, s)
            B = math.comb(k - 1, z)
            D = (z + 1) * (z + 2)
            L = lcm_to(z + 2)
            for p, a in factors(k + 2):
                e = vp(L, p)
                if a <= e:
                    continue
                M = pow(p, a - e + vp(D, p))
                need((2 * B - pow(-1, z) * D) % M == 0, 'lifted precision')
                for h in (1, 2, 3):
                    q, t = divmod(B, h)
                    if t or q <= k or p > q:
                        continue
                    n = q * k + r
                    if n % pow(p, a) < pow(p, a) - 2:
                        continue
                    count += 1
                    need(L * strong(z, eta, h) % pow(p, a) == 0, 'strong local branch')
                    if h == 1:
                        live += 1
    return count, live


def quick():
    need(sharp(3, 1) == 240 and sharp(2, -1) == 240 and strong(2, 1, 1) == 6 and strong(2, -1, 1) == 20, 'lcm branches')
    need(ratio(3, 1) == 4 and ratio(2, 1) == 6 and ratio(3, -1) == 10, 'improvement factor')
    need((sign(2, 2), sign(3, 2), sign(2, 3)) == (1, -1, 1), 'sign')
    need(w(2, 1, 2) == -52 and w(3, -1, 3) == 132, 'cleared numerators')
    need(lcm_to(5) == 60 and vp(72, 2) == 3 and vp(72, 3) == 2, 'valuations')
    need(factors(45) == [(3, 2), (5, 1)] and factors(7) == [(7, 1)], 'prime powers')
    p = factors(math.comb(62, 6))[0][0]
    need(p == 19 and p * 6 > 62 and 6 * math.comb(5, 2) + 2 == 62, 'known exception')
    need((lcm_to(4) * sharp(2, 1)) % 8 == 0 and
         (lcm_to(5) * math.lcm(*(abs(w(2, 1, u)) for u in (1, 2, 3)))) % 9 == 0, 'exception divides')
    scan(26)
    verify2(26)


def comprehensive():
    quick()
    min_ratio = None
    for z in range(2, 161):
        for eta in (-1, 1):
            old = z * (z + 2) * pow(z + 1, 2) if eta == 1 else (z + 1) * pow(z + 2, 2) * (z + 3)
            target = (divmod(z * (z + 1) * (z + 2), math.gcd(z, 2))[0] if eta == 1
                      else divmod((z + 1) * (z + 2) * (z + 3), math.gcd(z + 1, 2))[0])
            rt = ratio(z, eta)
            if min_ratio is None or rt < min_ratio:
                min_ratio = rt
            need(old == sharp(z, eta) and old == target * rt, 'distinct constants')
            need(target % strong(z, eta, 1) == 0, 'stronger conclusion')
    need(min_ratio == 4, ('min ratio', min_ratio))
    sw2 = verify2(160)
    need(sw2 == (1109, 480), ('k+2 sweep totals', sw2))
    sw3 = scan(160)
    need(sw3 == (23449, 796, [120, 125, 551]), ('k+3 sweep totals', sw3))
    return min_ratio, sw2, sw3


def mutations():
    pairs = [
        ('return math.lcm(abs((r + 1)', 'return math.gcd(abs((r + 1)'),
        ('(r + 1) * math.gcd(r, 2)', '(r + 1) * math.gcd(r + 1, 2)'),
        ('(r + 2) * math.gcd(r + 1, 2)', '(r + 2) * math.gcd(r, 2)'),
        ('return v if r <= s else -v', 'return v if r < s else -v'),
        ('return 2 * (r + u) - e *', 'return 3 * (r + u) - e *'),
        ('- e * (r + 1) * (r + 2) * (r + 3)', '- e * (r + 1) * (r + 2) * (r + 2)'),
        ('range(1, t + 1)', 'range(1, t)'),
        ('        a += 1' + chr(10) + '    return a', '        a += 2' + chr(10) + '    return a'),
        ('out.append((n, 1))', 'out.append((n, 2))'),
        ('4 - u' + chr(10), '3 - u' + chr(10)),
        ('1 if r <= s else -1', '1 if r <= s else 1'),
        ('q - sg * math.comb(z + 3, 3)', 'q + sg * math.comb(z + 3, 3)'),
        ('q, r = divmod(C, D)', 'q, r = divmod(C, 1)'),
        ('2 * B - pow(-1, z) * D', '2 * B + pow(-1, z) * D'),
        ('a - e + vp(D, p)', 'a - e + vp(D, p) + 1'),
    ]
    raw = Path(__file__).read_text(encoding='ascii')
    core, sep, harness = raw.partition('def mutations():')
    need(sep != '', 'mutation boundary')
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        for i, (src, dst) in enumerate(pairs):
            need(core.count(src) == 1, ('ambiguous mutation', i, src, core.count(src)))
            variant = core.replace(src, dst) + sep + harness
            path = Path(td, 'mutant' + str(i) + '.py')
            path.write_bytes(variant.encode('ascii'))
            args = [sys.executable, '-B', '-S']
            if not __debug__:
                args.append('-O')
            cp = subprocess.run(args + [str(path), '--leaf'], stdout=subprocess.PIPE, stderr=subprocess.PIPE)
            need(cp.returncode == 7 and cp.stdout.startswith(b'REJECT '),
                 ('surviving or invalid mutation', i, cp.stdout, cp.stderr))
            killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if sys.argv[1:] == ['--leaf']:
        try:
            quick()
        except (ValueError, StopIteration, ZeroDivisionError) as e:
            print('REJECT', type(e).__name__, e)
            return 7
        return 0
    min_ratio, sw2, sw3 = comprehensive()
    killed = mutations()
    print('PASS: RIASAT_2612_35241 MIN_RATIO=' + str(min_ratio) +
          ' K2_SWEEP=' + str(sw2) +
          ' K3_SWEEP=' + str(sw3) +
          ' MUTATIONS=' + str(killed) + '_KILLED')
    return 0


if __name__ == '__main__':
    sys.exit(main())
