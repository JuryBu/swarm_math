"""Exact FK3 calculations, independent of computer algebra software."""
import hashlib
import itertools
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
W = ("", "a", "b", "c", "ab", "ba", "ac", "bc", "abc", "aba", "bac", "abac")
D = tuple(map(len, W))
IX = range(12)
TR = tuple(itertools.product(IX, repeat=3))
PA = tuple(itertools.product(IX, repeat=2))


def check(ok, tag):
    if not ok:
        raise ValueError(tag)


def clean(x):
    return {a: b for a, b in x.items() if b}


@lru_cache(None)
def normal(w):
    if len(w) > 4 or any(k in w for k in ("aa", "bb", "cc")):
        return {}
    if w in W:
        return {W.index(w): 1}
    rules = [("ca", ("ab", "bc"), -1), ("cb", ("ba", "ac"), -1), ("bab", ("aba",), 1)]
    for lhs, rhs, sign in rules:
        if lhs in w:
            total = Counter()
            for term in rhs:
                for i, v in normal(w.replace(lhs, term, 1)).items():
                    total[i] += sign * v
            return clean(total)
    raise ValueError("word not reduced: " + w)


def mul(i, j):
    return normal(W[i] + W[j])


@lru_cache(None)
def act(i, j):
    w = W[j]
    for c in reversed(W[i]):
        x, y = sorted(set("abc") - {c})
        w = w.translate(str.maketrans(x + y, y + x))
    s = (-1) ** (D[i] * D[j])
    return {k: s * v for k, v in normal(w).items()}


@lru_cache(None)
def delta(i):
    terms = {(0, 0): 1}
    for letter in W[i]:
        h = W.index(letter)
        nxt = Counter()
        for (a, b), v in terms.items():
            for z, s in act(b, h).items():
                for l, k in mul(a, z).items():
                    nxt[l, b] += v * s * k
            for l, k in mul(b, h).items():
                nxt[a, l] += v * k
        terms = clean(nxt)
    return terms


@lru_cache(None)
def anti(i):
    if not i:
        return {0: 1}
    ans = Counter({i: -1})
    for (a, b), v in delta(i).items():
        if a and b:
            for j, s in anti(a).items():
                for k, n in mul(j, b).items():
                    ans[k] -= v * s * n
    return clean(ans)


def matrix():
    result = []
    for i, j in PA:
        ans = Counter()
        for (p, c), v in delta(i).items():
            for (a, b), u in delta(p).items():
                for y, s in anti(c).items():
                    for z, f in act(b, y).items():
                        for l, m in mul(a, z).items():
                            for h, n in act(b, j).items():
                                for k, e in mul(l, h).items():
                                    ans[k, b, D[c] + D[j]] += v * u * s * f * m * n * e
        result.append(clean(ans))
    return result


def evaluated(pol, t, slope=False):
    result = []
    for col in pol:
        d = Counter()
        for (a, b, k), v in col.items():
            if not slope:
                d[a, b] += v * t ** k
            elif k:
                d[a, b] += v * k * t ** (k - 1)
        result.append(clean(d))
    return result


def algebra():
    for i, j, k in TR:
        l = Counter()
        r = Counter()
        for p, v in mul(i, j).items():
            for q, w in mul(p, k).items():
                l[q] += v * w
        for p, v in mul(j, k).items():
            for q, w in mul(i, p).items():
                r[q] += v * w
        check(clean(l) == clean(r), "associativity")
    check(mul(1, 1) == mul(2, 2) == mul(3, 3) == {}, "squares")
    for seq in (((1, 2), (2, 3), (3, 1)), ((2, 1), (3, 2), (1, 3))):
        tmp = Counter()
        for i, j in seq:
            tmp.update(mul(i, j))
        check(not clean(tmp), "quadratics")
    check(delta(4) == {(0, 4): 1, (4, 0): 1, (1, 2): 1, (3, 1): -1}, "coproduct")
    check(anti(4) == {4: 1, 7: 1}, "antipode")


def braid(r, seq, ijk):
    acc = {ijk: 1}
    for side in seq:
        nxt = defaultdict(int)
        for (i, j, k), v in acc.items():
            if side == 0:
                for (p, q), u in r[12 * i + j].items():
                    nxt[p, q, k] += u * v
            else:
                for (p, q), u in r[12 * j + k].items():
                    nxt[i, p, q] += u * v
        acc = clean(nxt)
    return acc


def ybe(r):
    for ijk in TR:
        check(braid(r, (0, 1, 0), ijk) == braid(r, (1, 0, 1), ijk), "braid")


import base64
import struct
import zlib

HEAD = (
    (13, 0, 1, 0, 0, 1),
    (13, 1, 1, 0, 0, 1),
    (26, 0, 0, 1, 0, 1),
    (26, 1, 0, 1, 0, 1),
    (32, 0, 0, 1, 1, -1),
    (32, 0, 1, 0, 1, 1),
    (32, 1, 0, 1, 1, -1),
    (32, 1, 1, 0, 1, 1),
    (39, 0, 0, 0, 1, 1),
    (39, 1, 0, 0, 1, 1),
    (45, 0, 0, 1, 1, 1),
    (45, 0, 1, 1, 0, -1),
    (45, 1, 0, 1, 1, 1),
    (45, 1, 1, 1, 0, -1),
    (53, 0, 0, 1, 1, -1),
    (53, 0, 1, 1, 0, 1),
    (53, 1, 0, 1, 1, -2),
    (53, 1, 1, 1, 0, 1),
    (53, 2, 0, 1, 1, -1),
    (54, 0, 1, 0, 1, -1),
    (54, 1, 0, 1, 1, -1),
    (54, 1, 1, 0, 1, -1),
    (54, 1, 1, 1, 0, 1),
    (54, 2, 0, 1, 1, -1),
    (54, 2, 1, 1, 0, 1),
    (64, 0, 0, 1, 1, -1),
    (64, 0, 1, 1, 0, 1),
    (64, 1, 0, 1, 1, -1),
    (64, 1, 1, 0, 1, -1),
    (64, 1, 1, 1, 0, 1),
    (64, 2, 1, 0, 1, -1),
    (67, 0, 0, 1, 1, -1),
    (67, 1, 0, 1, 1, -2),
    (67, 1, 1, 1, 0, 1),
    (67, 2, 0, 1, 1, -1),
    (67, 2, 1, 1, 0, 1),
)
FAM = (
    b"eNpFmwlwluW1x/O+70c2yBdSs9GQaBKWEJYEQhO8EBQJZIiAW6cIXKXV2ymUoR2YapGltIpeW1C0jlqcKB1DjSjq2KhsQ0q9A0FQ6Q"
    b"KVGXChLnNZLioEWpHmvef8/t937zjjf845/7M+z/u8Sz5mZmQEGUE8MyNwuEHSDWkpcLwhI3SYm2HGIJ7rjKBvLhRThlKGLs2T+zwo"
    b"Ds6ZJ8q8NIVgd3isjPgORblDtjsyIlcudFsQLOT/DiHKUFIoKXLpx+Qz8ETxjwltELnyLkW5S1EMrIr4LkUxkESUe2jMwYu/R5XdQ2"
    b"RThoIoBaJQ573KcK8zQyBEMowdQqeEsoWyhbKFspF9rRKtZRJ9a2nFIJTS5xKvVWNrVcTajEQKZEu4bUOGcwzMEgIhkud1kM273uDE"
    b"sM8hDByMEjoYbvCS3D2SeyT3SO6R3BMuHbKqLckhq9PgiHo4onU4ouKPqOpjYh4T84SYJ8Q8IeYJMT9zm0PocEbMM9qKZ8Q8o4Fc0A"
    b"a7oA12AVvfBe2sC0wpvii/i9p8F+V3UZSLaYovY6AtGCsWOVGGUoaSWPdIzEjMCEqfjwqJmEWKUATFJW+sCKYpI0EiBaKwfhXs0qAi"
    b"YL9UsG4Ovl8cQqdEskWyRbJFsiXc/ZaAWd8SMOu5qmWuipirIubSUbzIdQ6hw0/l91P5rZbfavmtlt9q+T2q8TxK0/GjGs+jGs+vpf"
    b"y1pHYNq10O7Zpnuyjt8msXc5OYmzTPTbJt0jwNXHpOtTynWT+HnwGj26rRbQ3CFIQoI0mRJMZzQk2fUNNnWVkDtluvmu7VwvWq6V6V"
    b"W0hFQWFI9hJJJWmJuZSEHAmj0QWj/UoJwtFQTBlJSbdj5D4GioP7jRFlTJpCsCaYBmATSgO2TTPNGoQp8GjNTnEpkuRNxx0hi9phGQ"
    b"y2KO0Wpd2itFuUb2fIJHa6MiPeI+Ye9bBHzD0qcD82B29lvwrcD8WUkSTqPCjmQTEPQuk7SBST/EKIx0Ysx9gocrg+otzrI8q9iU4c"
    b"vMCbokgS5c6NdFuKKGkuSpNIO0/KeZLejWjs3YjGDivm4YjGDivmYTkcI7uBZ49PwHTw0CdgmkSik4pyUpWdxBaeVGUnI67wU2QwiC"
    b"RFKckpp9IUtvAtCdLekiDt3ITuqQn1l4gkkfa2BMO6LcGwlsMMlsM0KZJEouU4mNJHEKwUcyWUcKVsKxMJKSkisx/jyeyXcBjQj2AG"
    b"PpcB/RKSmOeT/VicJ01p8LSYBh7laTENXBqaSZ1DMxMO72dyi30/00+b+APBf2f67Tc+nQaO23PYACTW75+ZHNb/zOQs+GcmHcWZei"
    b"xRsBiHuF8Wt+Z+WVxA/bIYZP8smP2zmHWBKAYerCCLkReIWey2jLg4iyIc7L/BchicRfbBWaztUJTx0KwgBVJS2VCCmZLxDMvi6WKY"
    b"mMPEHEYwg1BSiskg6xW6ngKDerVSr9D1OLgkJgveIIcGZWhQ6AY5NMihQRkm0Fg8gcYMuOIcTJ6axVSnui0EQiRHh9ApoWyhbKFsoW"
    b"wcQdM0rGlqepqGPI3KTBmmQLZQtkhKb6VvGiPom00twWxqAUIkv/E5WKLZlGTg90YgdKXfG4PZ1AJYxtlZHIePaFEfSwM7q13SpjSg"
    b"3KJ136L98oLg9/8PRvm9p80Itmtxtmv3bKeV+A8a6x801j9kcWnv1e7ZqwXfK+ZhMQ+LeVjMw4SOP6TN4ENGDoRIPoIPGblBJFskWy"
    b"RbJBs3vspsWqnMpvgqwdRsup2aTb4Z2SyOgRc4I5vKDHiCxz2eh1/gYPJ35fDdbNbvu9nswYUo44VEMYklXkgwk6KUxEN+NufSYjks"
    b"zg5T4H6L5bBYDouzOVE2q9zONLAA+yUdTAPKD1TuB9kszieq08CDfaLGPlG5p/GLT6ux02rsS5X0JcWbRLlfKcpX1Ongwb5SsK80pa"
    b"+oM75EouCSmJfEvKQpXVJHl9JMPyODpTlUvTSHQ3WZYFUOJa1JA5vhAWwAkh/UwfocMqzPoYj1OYTOy6WVvFwckoKSXIKV5PqxHZfn"
    b"UqCBV1aei5+BR1kLM/7PNDDIp4kZP02w4BlBp0J3QjHgjvASMQ3o9iVCB5X9KamyPw5VgkaUBgRzMMqk/lQ2qT+Tn9SfjbJfDgfTQO"
    b"9zB5B27gDSzhM8kscbxyN5rO1jgo48DqSOPA6kjrxAEntiSx63nhfSwMNwF5IB7l0o4x24BztwN4k2d0NxcNydxw16n/Lty+Ny2pfH"
    b"XnqLyuK35PCWHP6imH8R8y959P6esr+XxwK8L4qDUd4nGGD4kQr8SAV+hIMpvYjgdB5n+em8IAXueDovlBRK4rz+UnP5kgzBl+rvS2"
    b"px4EIgn0lcm+fkcE4TPEfxpsThnBzO5XGNXRbzskZ+WQ6XRbmsmJfFjJlZHIsZixkrdKy5xGkmWyMzmSFwXWjgxMwkTIOUJEokiftK"
    b"ZjIhCk8zA5LcZQYkueMNSHKrcwjcxouAgz8TJTlpByQ5Yh3w8ydBlzzhgCR3mZYka9uSZP1aBXOoM5ijOueozjmqcykOBqzf0iTrtw"
    b"KmAT2sSDL5dUl2z7okF8Kjojj425nafJQ2g41KtBGbSSzORqI4uN9GmCYxkKfk8JRKeoq0psThKTk8xcyCIyrib2lgz59R02fU7eeC"
    b"r0S5lAaY+fm0aeDa/HxaKcrXy3K+XpbzaWUQTAf3G+TKjKAqn01QlU+BVWIOUcwhijlEMYfgENflcxetyw9T4KtZlx9JiiRxp1yaT5"
    b"3L0kDa1ZJ+lgaUGygiMPDsG1T1hnxG91i+zh6V9JhK2ijmRjE35utxOZ91f1qNPafGnoNpEgv+nPrbLuV23E0KJaVsLPj2fDb0LlW2"
    b"S8xdYu5iWCZFUqaYHPdDBmpmA5nZcEHTQOpsGkhHTQMjSeRrHUhjrQO5k8yCEjhYhlkDCe1g+LqYb6SB5dhDPgNO/f8SHFHaI6Ic8S"
    b"gZwQcUEX8wkP4+UOgbCyj3xgIcbhHcWUC5dxZQ7p0FkSTK/T4OBiT6fgGz/hFMA9bhRwVcAYfFPCzme4L/KWAPnk0D7v9Q2n8gGXDr"
    b"+VcBO/JfZI//VcC1suEb1GLARvlGQhKtlF6Be+kVuJcJtlxB6BfSwCRuKuQR7uZCbm7/XsiltqCQF6ofF3KzMeD7Z2EgictpKQ4GOl"
    b"FgxitgmsTMVvB9I/4ZwQy4T68t5NheK+baQoa1VsxfUYuDh/6VHB6RwyPK/oiYj4v5uJiPq4hnVMQzhWzoZ8TcjHuwGXeTuFY204Mp"
    b"Q0kM0sAdOuXQqaY75ddJRw7u0KkPN53y26oJbtXotlJ1vJWS4m2F3AO2FQYp8CN9W2EoKZTEcbFbs96tfLtV527VuVvZdxdyVO5Wnd"
    b"1y6Fad3XLoFrNbdXarzm759WiQPWQIe7SMPVqqHjn0aGY9OPT1KFFPYUIU3rzfoSMDXpreUWMOodu4qznA5KXpHfoDzGjgTTsELnE4"
    b"9i+i6f76utm/KJRE8eVF7IKKIqZbJ2admHVi1onZLEozDrGBL8B0mAbss+lFXEBtRaxYWxFPeTfq2+qNYt5YxOXkYHgrtvhWEplElF"
    b"vJZ8pIEk+4Bk6dL4f5KnC+/OaT1sEd5hPaKPh1qqNOOXSqo0511CVbl2xdsnXJtp3+gl1q5Y/q/Y9FXPYH8AsOqKMDavqAOnpXDu9q"
    b"Su9qSofFPKxyD2sEJ5X9pJQn1ftJ9X5SHZ0sSohJ76fkcErlnpLDKTFPqfdT6v2U/IYWs7bDiim+vpiOGop1IGGLb0ZpwBP8rcVajm"
    b"ItRzHBFom5SMxFxRyjy4qpZVkxRSwT8yfK9xMl+gkxTcnM1hSzk9cUhynwbbqmOJIUSWK3fiq/z5QvKqGWiK+3JkWSyNevBEq/Eoo3"
    b"8LRJfedNljDkZIk+lSnKSkVZqSgrFWU9fvGGEtp8Ig3EfEIx2xWzHb+4vYT7Q/9SXUel+kpVGkliFxSU0sM3SilwWKnWoZQvdKNKmd"
    b"ko/ExiqRwMf1tKLR04xF3K0KUMXcrQpQyvE9qAL3TdMINuxewuZet3K+aMQbxztQ2ilQ8HEcXAbR8OSkiCufCb3LIWf5PeC8t4bKos"
    b"4141pow3mzFl3BgmlnHWTSwL0mA4sYw6p8CMp8hvShlPEA7md51s1xEasP+uE2WWbLMkzZY0W8zZZWzh2bItKONGtKCMv2guUPYFZa"
    b"GUFHGnyr0Th/jOMh4IFlE14Bsad4MwBd7KIrkvKmOHLFHaJWUs492kDe7Gz8Gj3C33u3E3JdNdQe8G9LeijM3wc7n/XGl/zuhcCrCF"
    b"UrJpHQwf1JAfxCF8EIe+B+XwIA6m9HJNGUnJXlqn8azT4qzTeNbJYR0ZgnVyWFfG8h/QSh/QGn2kmZ2V8qyUWYNp2sBjZg0mmIEkhp"
    b"U3mKVy8E8Ygxm5g7knZUsODtPgl6goJdgM9LFjMM9S5SQC/CsH+QyiFHhaB7+BDeYKv1Whv0/2+H7FvF8xH5D0ABQHX80HZOtQYx3q"
    b"yMDzdaijDjLEv5PD7wZzAb2MQ/yySnoZB1Pi8LIqe1klXVTai3Qbh+VIYTlSXjl1lpUzz7LyMA2GZeU0Vlmuj3/lTLAKv6CqnFoa5d"
    b"4oZWM5B8ukclqZVE5lk4jpEl9jyiMp2SEOhi+U6xMpGYLXyhnIWyiDt1TnW+UJKTlDDsh2ACbg9z9RJlSgnFZBSQsqdDVW8IcjAy7R"
    b"ioSUZN+PQ/z3CmL+vYJgn+MXGHidn+MeGkhirP9xJYmWXkmie66kh3uuZNuskLQCigMPz7Ilr9JHtatopf0qlKMrSXukksfzv1eyRm"
    b"cqMwQ8/fYiObixt5JyDXh/kO0f+DnwiiFKVhWXb1YV+8XAm86qCiWxOA6GV4h5hZgGKUm2UEqYpVXkK60iQ5mksqogDb57ZKus4v2h"
    b"soqSKqu4r9SSKKglkYMnqiWRQSiJjWLgxjGKOaaKzTBe7uPxA1CyYuPlPr6KpZpIZcFEajGJFZtSxQFo4H5TlH2K+psi9ylqcwpRgh"
    b"maywwlmgEznAGlbwZ1msSj9AzKNQrbu01+bZpnmwbZRoawDT+TcGiTwy+ZUvyEyt2l/napsV1aql1Veg+X+y65v83kg7fpLz4k6ZAW"
    b"4JBmdki2v0n6WxWX2nH1flxNH1fTxzX54+r9OJUFQ6qJOaSa7VYvqV7S5GrKbUHpwKeramZt4JRW2VrFbMUvaBVlTjWNzakm3w8U+g"
    b"fY4h9Uc3UsqWajGHi3S3AwoM4l+AGGS6op93lFeV4F/pGS4relfFvKj1TnRyrw42rm8rEqO1/NXM5XsycMXDyvfOdV53nlu6DQF+R3"
    b"oZqnoD7cgz7cHTxYH1EMIkkcQQZOvWsI7vcOYSAbhuCwYQj5DFKSMzcMSUiJX+ZQpjRwaCjgmClFcuDTwFBORQO3lclWhp+DU8pE+S"
    b"UOwROyPa+Yz2MLXpT0ovI5WPYXZSsdpnzDCDZuGJRrhjGla4axHO/IdvtwHM4Mh3JmOCU9XsMt5NkaHtOerWGjbK3hRHkNCF6T0sDx"
    b"tRpq2SbbNkk9NVzTPTV66a1h/Xpq9NJbwzz/KoqBr8NfxTSQBPOoYh5VvqNUZpL+pi/bMeo0KaXk8D9Rox+G1DDBUySKT9UEKeCNSB"
    b"kMeDGq4fI9q2BnFeVsDfeA3hpOjV7qDHoVpRd3Bxd7FaVXUb7WsL6mapOYbjCCIoIR+kXSCP08ZQTdBiNCKdlZDoY5OBgwuhyYJvGb"
    b"mhyYQQ5Ms3H/y5WDgStzSRTm4t6Xq0S5I0JJkaSUHx8YZoyg6e+MYPm/M4JNtJIo8UplX6nsBpK4HtaPYHHWy2E9UUzSlSPbBmKalF"
    b"Iy1iekfCIt6e6rubSr3HbNpZ1EDvzWSONpp/j4E2X4QtCn4vtUS6I2ELA1DFxM1LIcWbJlSSqppb+SWjamAxL5hsM0IObwWq7N0bXM"
    b"ZXQtBY7GD/DfDNXq50G13EIc/BVKUX5Ry5DXS/otkoOLHbUMpKOWgXSRIegiQ9ilyroUukuVvY6fAcdMt0rqrg1T4GK3HAx4/6tlwb"
    b"81kgzXjaSW60YyghtG0oqBM28YyV3UQBJ++3CI9+EQ/GkkAzkKxEelNPCSjo7kYDkm2zFJM0aR9jujtM9GkXbhKKIsTEscZAtHMeTF"
    b"si3GwaSUko1yFFt8TrZzuNvbsn5hNYrxOCCxDg+Nxq9iTCQg2NYx+H27jke4b9exKt+r4/D4UR1X8co6nm1W1rExf4HSQKtZx4r9oo"
    b"5a7pXtXkkPSXpIzIeIaRK2h2V7mLQmpZTsgk11XMUGPvlNdYEksjugZG07VGAHGUxiglso1wC/LfLbIr8t8ttSx3VrwB91VcRLyv5S"
    b"Hev3BkU4OOUNopjEDnmDKC55zDfqOIl2Mol4Zx1ru0dF7FERe+S+R9n3yG+P/PZruvthxvup0yROqf3UaRJ7cH8dd66DGs9BjeegGj"
    b"soh4M4hAcJ7ZJsCTlwyOXWsxxX1bPEV9WzwcZI2VpPEa31zMzBsLU+lDKUxM6ahUMwC/fYwbSz6lmA2bLNljRHoeco0Zx6dt1tZDBg"
    b"ngae7zYymDKSxOlm4NTfqNzfKMrv6lmqvQq9V8q9KE1iQ++TbR9+JqWUerJSmx+rv4/V38cUAaCkzU/l/qn8Pq3n8eAs7g5e7lkVf7"
    b"aeLXVWxTv47bOeC69xrL7pCGaNpfj5Yxny/LG4f28sE/wetviOsaS9Yyxp78ZmwHW7Cr941VhGtwp3k0jrYMxVY9kop8bqfUwxe8cy"
    b"gpxxrFjOuJTEgZQzjuMpV7ZcScvHUedymPH946hl0zjSGnAZjoskkd0BJdmzG0ib3UCiqgZC1zXos3kDTTv4t/SGSMpIEjPbjHuwGf"
    b"f41Qay7yBKsEPKHShNYkvtlG2n0u5MK1mx2eMp4vh4HI6Px7bkW9iqG3nKq27kILsaiA08ytWNrMp0UaY3sn7TRblZ0s1pCeZtMOPb"
    b"JC1u5BJd3MhKL24MBUxpqWIubdQvZRpZ22UqYpmUqyStkrRGoddIuaZRP5iR8gEpH0gr9SuaRs4JA35MQxGAvSKubwxl0w9tGlnN9Y"
    b"0cHgZScly8p9DvqaNLjSzjJZV0SVUXNDGCgiakQUgG1DKoiVq+2RQKUD4uh8elNPBJPivls00s47OyvdLEJfpKE3W+0hQJOBLyJ5Ao"
    b"fwLMQf8HHmzQBBINg2JAZROgxBMkTZT7RCknTqDObYqyTZR3ZHtHttuvRrr9avaSg58TKA2QzmKLzyIZ4Lf630IBSgN+LjARh/yJUD"
    b"6fxH3s80lsqUtIwaVJemhrRko064VK0sDmQBLbtELKCikdLNEQlAZ6S27WH8KlHN6sJzkpm5rZIU3NzLqpWb/NbmbWzXJoVpRmOUyW"
    b"crKiTJayVUW0qohWlCbpz+nNbEUD/pzezAP5LPKZFMrGEs9q1l/cm9mKBpL08VZFrFPaVyS9ImmfxuPgz2fK/ifV8idJR+VwVMyjzX"
    b"o+k/KYejgm5fDJgYDQDZIaJLUhxW2T9diEMjbwdfi2lIvksEi2RZOJ+UMpfwgl/qGUR6U8KuZRRTkn5TkpHayjeLJ+OjRZj3eT9Vw3"
    b"mbncdw3M+64h9MNA4GDGh69hAb4W5WtRBl8LxcAzDb4Wyrpr6W+dbFuR4q3YgoYpmsQUbJOR4slTsC24LhIgPTmV58gnp3ID2y5p+1"
    b"Rmth1lvHcq+3NvWuKC/TPM+M+SjsvhuCjHpfxUMT9Fij+Tw2dSfjaVq+oL5ftClC9QBudFOS9l1MJWNOCfv7SwI6OWQEr9Qa0lSoEo"
    b"+oNaC/n6tRCsX0skiVtIUu7JFva1gx2xSQUz4I9tLezrpEInWxIpkI2TdjmhDZj18haavl/K+1s4Q+6XclOL/nVJix6JyWcQSql/ZE"
    b"IGB1E4MY+p+GOKkjON0DnTmNJV01hUAx4LpayBYkC3NdPodiQUA5T3iXKflJsVc7PcX51G1a/K9qocdijDDlF2yn2nlDuVYeZ0pJnT"
    b"2VkGruxBaYD0vijvT8dhSWso4Ig1cNsxKY8hBZdb2fqXZbvcit8rMyIB0vNt7DoDpzzfxjoY8MfENjbt67K93kZjr8v2pvzeFOVN+b"
    b"0pyqE2tpuBr7SDf/hsC6QMUyBbKFskJU/wDraXbr+exXHwO9D1ugNdzxV+RjYDfrAmm4HXtHqmbj0zQ0m6A81kBP8LpJpHew=="
)

MINOR = (
    b"eNocm39cD/b6/q/Xfb3q9UY7QiMKIRSZbC1vEzKhERpte9va52RrhJAthLYTQugQa+QsvE0IbQshNIp+IURFtkwI2WI5C23aOd/P9/"
    b"PP/Xj+ef9zXffjetyPyxloB3QEugJ2YCewBygFzgMXgEtAFXANuA48AJwV2il0UAhQGKYQqPC2gk0hUmG6wgyF2QprFaoVbijcVHio"
    b"8FShwBFnHHHWEYWOKHJEsSNKHFHqiHOOOO+IC45422CywRSDMIN3DN41eM8g3GC6QZRBrMEyg0SD1QZJBmsM1hqsM1hvsNFgk0GqwV"
    b"cGmw22GHxtsM1gu4HdYKfBNwa7DPYaZBocMMgy+NbgO4PvDQ4a5BgcMThqcMwg36DA4IzBWYPzBmUGFw0uGVw2qDK4ZnDdoNrghsGP"
    b"Bj8ZNBo8M/jrf3ezYJUF/7RAWsGhFRxbwdIKm1rhq1bY3ApprdCjNfq1Rv/WONwaOa1xrDWOt8aoNghqg7Ft8FYbXG2Dqja41gbVbT"
    b"DNCbOcMNsJy17C8pew4iUkvoSVL2HVS1j9EpJewpqXsPYlrHsJHn9Dn79hwN9w9G8IbIuRbTGmLQraorAtStrifFu87YwwZ7znjPed"
    b"cdcZ95xx3xkPnfFpO8S1w9J2kPawtEeb9tjYHqntsaU9/tUevTqgdwf06QDvDhjpgjddMMoFQS4Y7YIxLhjrgmAXvOWCcS4Y74LbLr"
    b"jvgkcuiHkZ81/Gwpfh2BErOmJNR6zriA6d0LkT3Drhm07I6IS9nZDZCYNc8bor/F3xhisKXFHkimJXnHfFlM6Y2hkfdMadzqjrjAed"
    b"Ud8Zyg3iBrpBu8HBDY5uMG6wuKGVG1q7oY0bNrphkxu+dEOqG75yw2Y3bHFDmhu2uuFfbvjaDT3c0dMdvdzh6Y7e7ujjjr7u8HKHtz"
    b"v6uaO/Ow6645A7Drsjxx1H3HHUHcfckeuO4+444Y6T7ni3K+53xaOumN8NC7sB3aG6w7E7XuqO5d2R1B3ruqOdB1w80MkDXTywywO7"
    b"PbDHA/s8UNADZ3rgbA8U9kBRDxT3QEkPlPbAuR443wMXeuDtnpjcE1N6Iqwn3umJd3vivZ6w9cTUnni/Jz7oids9cacn7vZEXU/c64"
    b"n7PfGgJ+p74mFP/NITv/bE/F74tBc+64XYXljQCwt7YVEvxPXC4l5Y0gtLe8HZEx09sccTvr0xqDf8e2NYbxT0RnFvjOqDoD4Y2wdv"
    b"9cHVPqjqg2t9UN0H0/piVl/M7otlXljuhRVeSPTCSi+s8sJqLyR5YY0X1nphnRfaeaO9Nzp4w8UbL3ujozc6ecPVG5290cUbbt7Y6Y"
    b"1vvLHLGxne2O2NPd7Y641Mb+zzxn5vHPDGoH54tR9e6we/fni9H/z7YXA/WPthSD+80Q9D++FKP1zrh4j+mNYf0/tjTn88649VPvin"
    b"D9QAOAyA4wC0HoAvB2DrAHw9AD1fgecr6PsKvF7ByIF4cyBGDUTQQIweiDEDMXYgggfirYEYNxDjB+LKQFwdiIqBqByIqoG4NhDXB6"
    b"J6IG4MxI8D8dNATPPFR7742BeRvvjEF9N9McMXUb6Y6YtZvpjtiye++LcvfvdFky+e+uKZL577otkXf/jiT1+88EXKIGwchM2DsG0Q"
    b"eryKPq8i+1UcfRVjXkPBayh6DcWv4fxrmOKHqX74wA93/FDnhwd+qPeD8of4g/7Q/nDwh6M/jD8s/mjlj9b+aOOPjf7Y5I8v/ZHqj6"
    b"/8sdkfW/yR5o+t/viXP772R4/B6DkYvQbDczB6D0afweg7GF6D4T0Y/Qaj/2AcHIxDg3F4MHIG48hgHB2MY4OROxjHB+PEYJwcjJFW"
    b"vGnFKCuCrBhtxRgrxloRbMVbVoyzYrwVV6y4akWFFZVWVFlxzYrrVlRbccOKH634yYppQ/DREHw8BJFD8MkQTB+CGUMQNQQzh2DWEM"
    b"wegidD8O8h+H0Imobg6RA8G4LnQ9A8BH8MwZ9D8GIINr8Bj6HoMRR9hiJ7KI4OxQ9DURCAMwE4G4DCABQFoDgAJQEoDcC5AJwPwIUA"
    b"vD0Mk4dhyjCEDcM7w/DuMLw3DLZhmDoM7w/DB8NwexjuDMPdYagbhnvDcH8YHgxD/TA8HIZfhuHXYZg/HJ8Ox2fDETscC4Zj4XAsGo"
    b"644Vg8HEuGY+lwqBGQEeAI6BFwGAHHETAjYBmBViPQegTajMDGEdg0Al+OQOoIfDUCm0dgywikjcDWEfjXCHw9Aj0C0TMQvQLhGYje"
    b"gegTiL6B8AqEdyD6BaJ/IA4G4lAgDgciJxBHAnE0EMcCkRuI44E4EYiTgQgdibdH4t2RuD8S89/Ewjfx+ZtYNgrLR2HFKCSOwspRWD"
    b"UKq0chaRTWjMLaUVg3Cu2C0D4IHYLgEoSXg9AxCJ2C4BqEzkHoEgS3IOwMwjdB2BWEjCDsDsKeIOwNQmYQ9gVhfxAOBGHQaLw6Gq+N"
    b"ht9ovD4a/qMxeDSsozFkNN4YjaGjUTAaZ0bj7GgUjkbRaBSPRslolI7GudE4PxoXRuPtMZg8BlPGIGwM3hmDd8fgvTGwjcHUMXh/DD"
    b"4Yg9tjcGcM7o5B3RjcG4P7Y/BgDOrH4OEY/DIGv47B/LH4dCw+G4vYsVgwFgvHYtFYxI3F4rFYMhZLx8I5GB2D0TUYO4OxJxjfBsP/"
    b"LYwchzfHYdQ4BI3D6HEYMw5jxyF4HN4ah3HjMH4crozD1XGoGIfKcagah2vjcH0cqsfhxjj8OA4/jcO08fhoPD4ej8jx+GQ8po/HjP"
    b"GIGo+Z4zFrPGaPx5Px+Pd4/D4eTePxdDyejcfz8Wgejz/G48/xeDEey0KwPAQrQpAYgpUhWBWC1SFICsGaEKwNwboQtJuA9hPQYQJc"
    b"JuDlCeg4AZ0mwHUCOk9Alwlwm4CdE/DNBOyagIwJ2D0BeyZg7wRkTsC+Cdg/AQcmYNBEvDoRr02E30S8PhH+EzF4IqwTMWQi3piIoR"
    b"NRMBFnJuLsRBRORNFEFE9EyUSUTsS5iTg/ERcm4u1JmDwJUyYhbBLemYR3J+G9SbBNwtRJeH8SPpiE25NwZxLuTkLdJNybhPuT8GAS"
    b"6ifh4ST8Mgm/TkJCKJaFYlUo/hmKqZPxwWRETsbsyVgzGWsnY91kPJyMpsl4PhmeU/AiDPnvofo91L0Hqw1RNsy0YZYNsTYssGGRDW"
    b"tsWGvDZhu22GC34TsbvrfhhA3FNpTacN6GMhsu2nDJhss2XLPhug3VNtyw4UcbfrKh1oZGG363odVUtJ4Kr6mwTUXMVNRPhev7CH4f"
    b"me+j+n2kfYDKDxAZjvpwuH6IiA9R/SHenoawaXhvGj75CDEf4dOPsPEjpH8El4/h8zHCP8bISBRG4kokaiLxNBIOUXCOQocoDIpCwP"
    b"/OmXh9Jvxn4pNZmD8LX82C02xsnI0js4FouEbDMxrB0ciMRk40LHPgMQfWOQiag7Q5yJ6D0jmonAOvufhgLsLn4u9zMXMuZs1F7lyU"
    b"z8WtuXg2F67zEDwP1fPQOA8qBhIDpxi0jUFUDFJj8FUM0mKQNB+F81E/H0GfIiIO0+KgFyNhMdIWI2MxShfDawn8liBpCexLkLsEhU"
    b"vguhS+SxG8FGFLkbkU1niExqM0Hi/i0RKP/8aj1edo/TlsnyPmc+R+jvrPEfwF4r5AxhfY/QVyvoD1Hyj6B+6sRN1KPFgJrIbraniu"
    b"RvBqxK1G5mrkrEb1angkwZqEoCREJSE7CaVJqExCcxJsaxC5BrlrUL4G9WvQtAbBaxG3FolrUb0WjWthWQeXdYhah/XrsGEdNq7Dpn"
    b"X4eh3S12HHOuxZh9J1aF6HpGTYk3EyGeeScT4Zrv/E6H8i/5+o/ifq/gnLeljXI2o9YtcjbT1q16N5PfQGeG1AzAYkbUDqBuRugGsK"
    b"PFMQl4KUFGSmICcFlo2wbkTQRqRtRPZGlG5E5UZ4bULuJrh+ieAvEfElMr9E9ZfQqQj8GravEfk1kr5G7teo/xpNX8M1HcHpiEhHXD"
    b"oS05GZjup0NKbDsg0u22DdhqhtSNuGjG0o3Qbn7fDaDr/tsG1H7nYUbkf9dvjuQPAOhO1A3A5U70DdDljtiLIj1o5SO2rtaLZD74Rt"
    b"Jz7fiS924h87kbATy3Zi+U6s2IncnajfifPf4ME3+GUXft2Fp7vQJwOzd+PDfVi0D0n7cGQfju5D1T747sfw/Qjaj7H7MWM/ovZj9n"
    b"6c3Y8r+/HHfvy5H3IADgfgeAAeWeiRhdezMDEL/t9i/Xc49B26fY+E75H8PTK+R+33cM7GgGy8kg2/bPhnw5qNodmIzEZMNrKy8V02"
    b"cBC+B5FyEGUH4XII4YeQcQj6MMoPAzmIyEF6DupyEHQECblYkYtvjiPjOPYeR0IBJp9F/lmUnUXdWbgUIrQQ4YWILUR2IRoKoYsQWI"
    b"SYIsQXIbUI5UVAMdyK0bsYYcWIKMaOYuwsxjfFyC3GyWI0FsOjBINK8GoJAkowogQJJXAuRWQpUkvhew7R57DsHJafQ/vzUJfhcBmO"
    b"lxF4BSFXEHkFqVdQfgU1V9B0Bb5XEX0ViVeRfxWNV9FyFS4VCK1AQgVqKxBTCXslmir/f/YeUYWRVXizCrYqfFCFlCqUVWH+NXx6Db"
    b"HX4Hcdgdex8Tryf0bZz6j7GS634HELobcQfguxt5BxCw23oGvhV4uYWsTXIrUWhbXAbTjdhudtRNxG+m3k3EbjbXjcgc8dBN1Bwh3k"
    b"3UHlHTjfReBdpN6F/S5u3cXTu2i+ixd34VkH3zrk16H9PSTcQ/I9ZNxD5T3U3oPzfbjfh999RN5H1n0U3kfTffg+QMADhD1A4gPkP0"
    b"DZA9Q9gEc9wusRW4/setTWo6Ee+iECHyL+IVIfovwh8AsifkHjL4j9FQm/4sqvCGxASAMiG5DaAHsDyhtQ04CmBng+gu8jRD9C4iPk"
    b"PEL+IzQ+QssjuDxG0GOEPkbCYyQ/RsZjVD6G+2/w+w2Rv8H+G7J+Q+FvaPoNAY0Ia0RiI/IbUdaIukZ4PEH4E8Q+QfYTNDyB/jcC/4"
    b"3Cf6P837j0O679jrebYGvCh39i1p9I+hP5f+Lsn6j6E31e4O0XmPwC018g6gVmvsCsF5j9AoFGhRhlMyrLqHKj6o361ahHRj02qtmo"
    b"F0Y5WVSARUVYVLRFzbOoFIsqs6jwVqqhlYpvrXJbq/LWKqCNim6jytqoljYq1EnlOalmJ+X8kkptr0wHNctFLe+iHnRRfm4qxUNleK"
    b"i9PdTPPdTYviq0r/q0r0r3UvBWTt7K1Vv5eqsAbxXtrVK8Vbq3yvRW+d6qzFt59FM+/ZS1nwrtp8L7qbx+qrSfqu2nGvqpkP7K1l9l"
    b"9Vc1/VV9fxXgo6J9VJyPKvNRLT7KMkCFD1DrB6jdA1T2AJU3QDUMUM6vqJBXVPwrymmg+p+BKsFfJfurNH+V7a/y/FWDv3IerNwHK6"
    b"/BKnCwChms7INV1mCVO1iVD1Y1g1WAVQVbVYRVRVtVmVVVW5XPEBU+REUNUXlDVMMQ1TxEhbyh4t9QSW+omjdU9FCVMlTlD1UtQ1Vo"
    b"gAoPUMkBqiZABQ5TIcOUbZiKGabih6msYap8mKoZpuqHKQxXTsNVwHAVMVxFD1dxw1XKcJU+XJUNVy3DlWWE8hihfEao8BEqeYRKG6"
    b"GyR6i8Eco9UHkFqsBAFRKosgJVbqAqD1Q1gSpgpAoeqSJGquiRqmykqh6pfN5UoW+q8DdV1Jsq703V8KZqflOFjFL2USprlKoZpfaM"
    b"VeNC1IwQNTNEzQpRc0LUilD1Y6ia8LbC35Xn31XK31XO35VHhMqOUJURKnKaKp+mIj5SiR8pl49V4Gcq5DNV/pmq+UxFxKroWNUYq5"
    b"wXKvtCtXqxwhLlukR5LlHBS1TKEpWzRFUvUR5LlXWpilqqspeq0qWqcqlqXqoi41VSvCqPV/XxyvVzFfG5SvxcZX6uLF8o6xcq4wtl"
    b"+4fK/YfKT1BlCaouQbksUx7LVOgyFb5MxS5TGctU9jJVu0w1LFN+y1XgchWzXKUuV4XLVfly5blCha1QKStU3QrlkaiCElVsotIrVe"
    b"RKZV+palYq31UqYbVKXq3SVqu81co5SbknqZAkZU9SWUkqN0nVJCnfNSp4jYpeo1rWqNC1KmqtSl6ratcq93UqaZ3KWqcCktU7ySo9"
    b"WVn/qQLXq5D1yrZeRa5X8etV0nqVul7Z16vy9apmvWpar5w2KNcNynOD8t2gIjao6A0qboNK36AyN6icDSp/g2rcoCwpyiVF+aQoa4"
    b"oKSlGhKSojReWlqNIUVZmialOU80bltVGFbFS2jSpyo4rZqOwbVeFGVbNR1W9UTRsVNqngTSp6k4rbpBI3qZRNqm6TatmkLF8qly9V"
    b"+Jcq+UuV9qXK+FI1f6ncU5VXqvJLVeX/C1tVxDYVtU3N3qbmbFNbdqlpe5Xap/KPqrqjKvSYqj2mdK6KyVWpuQrHVc5xFXRCZZ9QlS"
    b"dUwg8q7QflfEp5nVL2Uyr3lPI9rfJPq5gChQvK6YJyvaB8L6iUCyr9gsq8oPIvKI8yZS1ToWUqu0zllanaMhV4UYVcVDEXFS6p6Esq"
    b"5ZJqvKQ8Lqvky8qrXAWWq1/KVf4VVX1F1V1RlqvKelWFXlVRV1XaVVV6VdVeVc1Xla5QXhXKVqFiKlRqhcqtUPUVCpUquFLlVKrqSh"
    b"VVpbKrVGWVaq5S9ddU8HWVeF1VX1cJ1Sq5WmVUq8pq5XxDud9QkTeU/YYqvKGabijfH1XAjyrsR5X4o8r/UZX9qFx+UrE/qYyfVMNP"
    b"yq9GxdSo1BpVWKOcbqqwmyroZxV4S4XcUrZbKvKWirmlkm6p1Fsq95Yqv6Vqbqn6Wwq1yrVWedaq4FoVUavialVirUqpVZm1KqdWVd"
    b"eqxlrVUqtcbiuP28p6WwXdVlG3VcJtlXxbZd9WpbdV5W3VfFv53VGBd5Ttjoq8o5LuqKw7qvyOqr+jmu4o17vK964Ku6si7qq4uyrx"
    b"rsq8q8ruqsa7ylKnXOpUVJ1KqFNpdSqjTul7yvme8rqn/O6p+nsq6rGa/Vg9e6xaHqt8I3VGQi1SaxHdSmJaSWorQWvJaS3ZbaSyjS"
    b"T8TdL+Js5txaut2NtKblvxdZZ8Z4lqJ83tJKa9wF2c3MXVXXzdJcBdot0lxV3S3SXTXfLdpcxdWtzFo6tYu0poVwnvKsldJbur5HWV"
    b"2q7S0FXcu0lgNwnpJjHdJL6boLs4dZfo7pLSXdK7S2N38fAQHw9J9pAGD/HqIYE9JL6H5PeU6p5S11NCe0lUL6ntJc29RHtKjKekeg"
    b"p6S05vye4jlX2kvq8kekmCtyR7S4a3VHqLcz9x7yeR/cTeTwr7SVM/8e0vAf0lrL8k9pf8/lLWX1x8JNZHMnykwUf8BkjMAEkdIIUD"
    b"xOkVCXtFLr4iQQMl0FdCfMXmK5G+EuMr8b6S6itZvlLuKzW+Uu8rGCROg8RzkAQMkohBEjdIEgdJyiBJHyQ5g6RskDQOkpZB4vKqeL"
    b"wqPq9K0KsS/qokvCrJr0r2q5L3qlS+Kg2vit9rEviahLwmka9J/GuS9ZqUvyY1r0nTa+LkJ75+EuYnEX4S7SeJfpLuJ2V+0ugnLX7i"
    b"8rpEvS4Jr0vy65Lxumh/cfYXd3/x85caf/l5uMwcIbNGyJExgsniOVlSJkvOZPGYItlTpHKKRIZJeZhEvCOJ70jgdAmZLuXTpWa6RM"
    b"yQ6BnSOEOSo8R5pthnSsAswRxxnSOecyR4jqTMkZw5Uj1HPOaKda5EzZXsuVI6VyrnSvNciZwnSfOkfJ7UzxPXGImIkcQYyYwRy3yx"
    b"zpeM+fLmp2L7VHI/lfzPpOwzqftMQmMlPFZiY6U2VhpiJWaBpC4Qz4WSslA8FknQIomMk5o4SVgiyUskbYlkL5G8JdKwRJyXivtSCV"
    b"wqIUslfqnYl0rWUsldKuVLpWapOMWLb7wEx0tEvETHS3q8NMZLS7yEfi5Rn0vC55L8udR+Ls5fiPsXkvSF2L+QrC8k4B+S/g9p+YdY"
    b"EyQ5QQKXScgysS2TyGUSs0zil0nSMslaJuXLpGaZNC0TLBen5eK6XAKWS8RyiV4uccslZbmkL5fM5VK2XBqXi2WFuKwQjxXis0KsKy"
    b"R8hWSskOwVkrdCSldIwwpxThSvRAlMlJBEsSVKfKLYE6UwUcoTpSZR6hPFaaUEr5SIlRK9UuJWSvpKqVspjSulZaVYVkn4KklYJcmr"
    b"JG2VNK8S59Xivlq8VkvNagldL/nrpXq91K0XywaJ2iCxGyRtg9RukOYN4pUiSSmSuVE8NknlJnFNlYhUCUyXkHSxpUtMutSnS8Q2id"
    b"smKdukZZtYtovHdknYLgF2Cd0pzt8IdonTLnHdJZ67JGCXBO+SlF2Svksyd0nOLinbJdW7xCNDfDLEmiFBGRKeIVEZkp0heRlSmiGV"
    b"GRKyW2y7pX63xO2Rxj3Sskcse8VlrwTtFfdMKcwU132Sv0+q90ndPgndL1H7JXa/1O6X5v2iD0jMAUk6IKkHBFnimiWZWZKTJR7fiv"
    b"VbCfpWSr+ViO8lIVvSsiUjW0qzxfmgeB0Uv4NiOyj2g5J7UAoPSv1B8T0kwYck7JBUH5LQwxJ1WGIPS/Nh0TmSlCPWoxJ4TEKOie2Y"
    b"lB+TmmNSf0wiciU6V+JypTFXWnLFclwSjkvycUk7Ll4nxH5Cck9IwEkJPimheYJT4nRKXE+J5ynxPSUBpyT4lISdkuhTEndKUk5J+i"
    b"nJPCU5p6TslFSfkpZTYjktHqfF57RYT0vQaQk9LeGnJeq0xJ6W5NOSdlqyT0veaSk9LZWnpfa06HxxzxevfAnMl5B8seVLVr7k5kt5"
    b"vtTnS1O+oEA8CySgQIILJKJA4goksUDKCqS6QBoLpKVALGfE5Yx4nJGgMxJ+RqLOSNoZyTsjzWfE+ax4nZWQs2I7K/azkntWys9K01"
    b"nJL5SyQqkulLpCaSkUS5GEFkl4kUQVSWyRJBdJWpHUFklDkTQXiS4W92LxKpaYYokvlqRiSS0WlIhTibiWSEqJZJZITol4lIq1VIJK"
    b"JbtU8kqltFQqS8V2TmrOSf05cTovrucl7rwkXJDkC5J2QTIuSPYFqbwgzmXiXiZeZeJXJvYyySqT3DIpLJPyMmkqE9+LEnBRgi9K2E"
    b"WJuCiJFyX/opRdlOqLEnpJoi5J7CVJuCQZl6T2kjRfEn1ZYi5L/GVJuiypl8V+WQovi2u5ZJaL9YoEXZHQKxJ7RQKvSshVsV2VyKsS"
    b"c1Xir0rSVUm9KllXJfeqlF+VmqtSf1WaropThbhWSECFBFdIRIVEV0hchSRWSEqFpFdIZoXkVEhZhVRXSGOFtFSIpVJcKsWjUoIqJb"
    b"xSoioloVKSKyWtUhoqpblSnKvEq0r8qiSwSiKrJL5KkqrEXiW5VVJYJU7XxPWa+F6TgGsSfE3CrknENUm8JunXJPOaVF8Tn+tivS6h"
    b"1yX8ukRdl+TrknZd8q5L6XWpvS7N10VXi3O1+FVLSLXYqiWpWj68Jfm3pPqW1N2SqFqJrRV9W2JuS+ptcb0jmXek8q5E3JOE+5J8Xz"
    b"Lui98DyXoghQ/Et17C6qWsXsIfiv5F8KugSVybxLNJUpoks0lymsTjqVifStBTyX4qpU+l8qnYnknkM2l6JhHPJfG5ND4XS7O4NEvh"
    b"H5L/p5T9KXV/SugLCX8hsS+k9oU0vBDdIjEtEt8iqS3i+Zek/yU5f4nHf8TnPxL0H8n+j1T+RyL/K6n/lQTFZMU0xQzFbMVKRWehu9"
    b"BL6CcMFEYK7cIsYa6wUOhLBpDBZBgZQSaS+WQd2Ui6aIZqhmtGacZqJms2aGoHOjvQz4GpDnRypNUwzTDQwhALbRZGWhhvYZKF5RbW"
    b"WFhvYZOFEa0Y3YpxrZjYiumtmNmKja3Y0oqW1nRpTZ/WtLZmQmsmt2Zaa2a0ZnZrOrehXxuGtKGtDQvbMNiJYU6MdmKcE8uc6PESm1"
    b"8i2tKpLV3b0rMtfdsyrC1T2jK9LTPbMqct89uyri09nOnjTKszg5yZ7cw8Z5Y6s9KZtc7U7RjYjiHtaGvHyHaMacfUdixvx5p2rG/H"
    b"pnaMaM/o9kxsz5T2zGnPxva0dKBLByZ3YEYHZndgZQf6ubDQhfkvs+xlVr/MupfZ+DJbXqalI1060qMjrR0Z2pHhHRnVkbEdmdCRGR"
    b"2Z3ZGlHVnbkQ0d2dyRuhPdO9GrEwM70daJMZ0Y34lJnZjaifZOzOrE3E4s7MTyTqzvRLjSyZWurvR0pa8rw1wZ4co4V6a4Mt2Vma7M"
    b"cWWZK6td2ehKS2d6dKZPZwZ1ZmhnxnZmQmemdWZ2Z5Z2ZmVnNnRmc2c6d6FXFwZ2YWQXxnRhahc2daGrGz3dGOHGRDemuzHTjQnuTH"
    b"Znmjsz3JnnzlJ3Onele1d6daVfV9q7Mqsrc7uysCtrurK+K327MaAbg7sxrBujuzGuG/O7sawbq7uxrhtDuzO8O6O6M7Y7k7szrTtr"
    b"u7OhO7UHYzyY5MFUD2Z5MNeDnj2Y04PWngzqyfCejOrJwF4M6UVbL0b2YkwvxvdiUi+m9qK9F3N7sbwXa3qxvhebehGe9PSkryeDPR"
    b"nhyWhPxnky0ZPpnsz0ZL4nqz3Z6MkWT1p606U3PXrTpzetvRnUm6G9GdWbCb2Z3JtpvZnRm9m9Wdmbtb3Z3JvOfejeh1596NeHIX1o"
    b"68OYPkzqQ3sfZvVhYR+W92FTH6IvXfvSty+D+zKsL6P7Mq4vU/oysy/z+7KsL+v6srEvXbzo4UWrF2O9mO3FUi/WerHZi9qb7t708m"
    b"agN23eTPXmGF8mDGbyYGYMZuVgOlvpbmWklVlWFlrZZGXAEJYNoR7KmKFEAOsCGDicIcNpG8744SwfzprhdBrB6BFsGUFLIH0C6TyS"
    b"uSPZ8iZDRxGj6TSanqOZMprpo5kzmh5j6DOGQWOYPYZ5Y1g5hiFjGTmW5WNZM5bRwWwMZkswXd5iwlvMH8+y8awez7rxbBxPlxCGhj"
    b"A8hFEhjA1hQggzQlgbwoYQNodQT6DzBPpNYMwExk9g0gSmTqDTRKZPZOZEekyizyRaJzFoEqMmMW8SI0NpD2V9KBMmM3ky0ybTeQrd"
    b"p9BrCu1TmDWFuVPoG8aAMAaHsSyMoe8w/B1GvcOGd9j8DmPeZfy7THmPgVMZMpWRU5k6leVTWTOVTVPp+T4j3mf0+0x8nznvs/F9tr"
    b"xPlw+Y8AGTP2DGB3QPZ1Y4Az5k2Ics+5CIoFMEXSPoGcGACAZHMCWC6RHMjGBOBMsiWB1Bj2n0mUbrNAZNY/Y05k1j6TRWTmPDNDZP"
    b"Y+BHDPmIkR8x/iMmfcTyj1jzEes/YsTHjP6YcR8z8WOmf8zMj9n4MVs+pkskkyOZEcm8SJZG0v0TZn3C/Oksm87q6aybzsbpdJnB0B"
    b"kMn8GoGYydwYQZzJjB2hlsmMHmGdRRdI6iXxRjohgfxaQopkYRM+k0k54zmTKT6TOZOZMes+gzi9ZZDJrF7FnMm8XKWQyZzZrZrJ9N"
    b"RNMzmtHRTJjD5DlMm8OMOcyew7w5LJ3DyjmsncOGOXSeS/e59JpLv7kMnMuQubTNZeRcxsxl/Fza5zJrLnPnsnAuy+eyaS4xj07z6D"
    b"uPAfMYPI9h8xg9j3HzmDKP6fOYP49l81g3jy3zaImhRwx9Yhgaw/AYRsUwO4Z5MayNYUMMm2Oo59N9Pr3mM3A+Q+YzZj7j5zN1Psvn"
    b"s2Y+8SmdPmXApwz+lCmfMv1T5n/Kuk/p8xlDP2NgLENiaYtlZCxjYhkfy6RYpsbSHsusWJbHsiaW9bFsiiUW0GkBXRfQcwF9FzBgAS"
    b"MWMHoB4xYwcQFTFjBnAfMXsGwBGxewZQEtC+mykD4LaV3I0IUMX8iEhUxeyIyFzFvI0oWsXciGhXReRPdF9FrEmEWMX0T7ImYtYu4i"
    b"Fi5izSLWLyLi6BRH3zgGxDEsjilxTI9jfhzL4lgXx5Y4WhbTYzF9FjN0McMXM2oxExYzYzGzFzNvMRsWM3AJQ5Ywfgnzl7F6GeuWMX"
    b"Q5a5ezeTljVjB1BV0TGbGaCUlMTmJGEp3X0H0N7Wvou5Zhaxm+jvgnAzcwZANtG1i+gTUbGJHCuBQ2pjB3EwO+ZGgqsZlOm+m6mZ6b"
    b"GbCZwZuZspnpm5m5mTmbWbaZ1ZvpsYU+W2jdwqAtDN/CqC3M3sK8LSzdwsotbNjC5i0MTGN5GmvS6LSVrlsZsZWJW5m+lZlb2biVLV"
    b"tp+Rdd/kX3r5mfzrJ0VqezLp2N6XTZxtBtDN/GqG2M3caEbczYxtptbNjG5m3U2+m8nX7bGbOd8duZtJ2p22nfzsLtxA667qDvDobt"
    b"YMoOetjpY6fVziA7s+2stLPWTr2T9TuZsIvJu5i2ixm7mL2LlbvonEH3DHpl0C+DgRmMzKA9g1kZzM1gYQbLM9iUQd/dDNjN4N0M28"
    b"2I3UzczfzdrNvNxt102cPQPQzfw6g9jN3D2j2M2cv4vbTvZeFeOmUycD9D9tO2n5H7Gb+fSftZvp81+1m/n0376XSArgcYcYDRBxh3"
    b"gIkHmH6AmQfYeIAtB2jJoksWfbJozWJCFpOzmJbFjCw6f0u/bxnyLW3f0v4tc79lzbes/5a+37H5e+IgnQ7S9SA9D9L3IAMOMvggww"
    b"4y+iDjDjLlINMPMvMgcw4y/yDLDrL6IOsOsuUgPQ7R5xCthxh0iKGHGH6IUYcYe4jJh5h2iNmHmHeIpYdYeYi1h9hwiM2HqA/T6zAD"
    b"DzPkMG2HGXmYMYeZepjlh1lzmPWH2XSYTjl0zWFwDiNyGJ3DuBwm5jA9h5k5bMxhSw4tR+hyhB5HGHSEUUeYcITOR+l1lPFHaT/K3K"
    b"N0Pcb8Yyw7xupjrDvGxmNsOUZLLl1y6ZFLay5Dcxmey6hcxuYyIZfJuUzLZUYus3NZm8uGXDbnUh+n83G6H6fXcfodp+04Y44z/jiT"
    b"jjP1OO3HmXWcucdZeJzlx1l/nDhBpxN0PUHPE/Q9wbATjDjBlBNMP8HME8w5wbITrD5By0l6nKTPSVpPMugkw08y6iQTTjL7JPNOsv"
    b"QkK0+y9iR1Hr3yGJjHyDza81iex4gfmPgDq39gwikmn2LaKWacYvYp5p1i6SlWnmLtKTacovNpup+m12n6nWbgaYacpu00I08z5jTj"
    b"T9N+mlmnmXuahadZfpo1p1l/mk2n6ZRP33wG5DM4n2H5jMhndD7j8pmYz5R85uezLJ/V+azLZ2M+XQroUcDQAoYXMKqAsQVMLmBaAW"
    b"sL2FDA5gLqM3Q/Q68zDDzDmDOMP8OkM0w9Q/sZFp4hztLpLCPOMuUs08+y5Sw9ChlYxJAi2ooYWcSYIsYXMamIqUW0FzGriLlFLC9i"
    b"TRHri9hURBTTqZiuxfQspm8xA4oZUczoYsYVM7GYKcVML2ZmMXOKWVbM6mI2FrOlmJYSupTQo4Q+JbSWMKiEoSWMKmFCCZNLmFbCjB"
    b"Jml7CyhLUldC6leym9SulXypBS2kqZVEp7KbNKmVvKwlLWlLK+lDhH33MMOMfgcww7x4hzTDzHzHPMP8eyc6w7R4/zDD3P8POMOs+8"
    b"86w9z+bz1Bdou0D3MnYto0cZvcsYcJHDLjLwIm0XOfUiP7jIyIucfpEzLnL2Ra65yLUXue4iqy/yxkXevMiHF9l0kU8v8vlFel5i4V"
    b"UWXWXxVZZcZelVnrvKC1c5q4KLKphYwdUVXFPBtRVcV8H1FdxYwU0VTK3g5gpuqeC2Cm6voL2C31RwVwX3VjCzggcq+G0Fv6vg9xU8"
    b"XMGcCh6r4IkKnqpgQQXPVLC4gucrWFbBixW8VMHLFbxWwesVrK7gjQr+WMGfKni3gnUVfFBBVFJXslUlP63kgkourGRSJZMrmVLJwk"
    b"p6V/GrKqZVMfAac67x2DUev8bw6/zjOmdXc/kNrrjBxBtceYOrbnD1DSbd4JobXHuD625wwI/0/ZFDfmTej/zhR074iWE1fK+G79ew"
    b"pYaf3mTcTS69SY+f6f0zv/2ZvW6x9y32uUXvW3yzlqNqGVTL0bUcU8uxtQyu5Vu1HFfL8bVsqOWjWjbW8vPbfOkOO99h+h3a77DDXX"
    b"a+S7e7fL2O/nV8o4436xh9jzH3eOce6+7xwT3W36N+QIcHNA9oecBWD9j6Ads8YNYDZj/g8Qf0rGfvevapZ996etXTu57965lTzyP1"
    b"PFrPY/XMrefxep6sZ/hDznzIxof0/IVOv9L5V3b+lfZfue9X7m7gvgaeecSzj1j4iEWPWPyIJY9Y+ojnHvH8I154xOjHnPOYMY+5+D"
    b"HvPObdx6x7zHuPef8xHzxm/WM+fMxfHvPXx/z0N372G2N/44LfuPA3LvqNcb9x8W9c8huX/saujcxq5LeNPN7IgCcc9oSBT/jWE158"
    b"wvB/c9bvnP07E5u4somrm5jUxDVNXNvEdU30eUrfpxzylBlPufsp9zzl3qfMfMp9T3ngKf2e8fVn9H/Gwc9ofcYhzzj0GaOfM+Y5Fz"
    b"9ny3O2amZKMwubmfUHs/+g55/s+ye9/uSbLzjqBYNecPQLjnnBsS8Y/IJvveC4Fxz/gg0v+OgFG1/wjxf8qIUftzCyhZ+0cHoLZ7Qw"
    b"qoUzWzirhbNb+O8W/t7CphY+beGzFj5vYXML/2jhny180cL0v7jtL9r/4r6/OOA//OE/DPkvJ/yXU//LaOgY6DvQddAPoOuhtWgH0U"
    b"b0/72tdBvRWaK/FZ0t+rhoT+re1H2p/y/z6X7U/alzqI9QH6P+v2ujT1D/r/GHax2h9UytK7Wu0vqa1te1rtb6htY/aR3voBMc9BoH"
    b"3eSgnzroZw76uYNudtB/OOgXDjrdUecbfc7oJqMLLbrIokssutSiz1n0BYuObqXntNIxrfTiVrqulb7XSj9opetb6Yet9C+t9K+tdG"
    b"xrvaC1XtRax7XWi1vrJa310tbavY32aKO92+jUNvqrNnpzG72ljU5ro7e20V+30QFOOtBJv+Wkc5z0ESd91Ekfc9K5Tvq4kz7ppP94"
    b"Scf/TSf8TS9vq1e01Ylt9cq2elVbvbqtTmqr17TVa9vqdW21j7Me4Kx9nfUQZ/2Ns97lrDOc9W5nvcdZ73XWmc56n7Pe76wPOOtX2+"
    b"nX2mm/dvr1dtq/nR7cTlvb6SHt9Bvt9NB2uqadvtlO17bTD9vpye31lPY6rL1+p71+t71+r722tddT2+v32+sP2uuW9vqv9hoddKsO"
    b"+tMO+rMOOraDXtBBL+ygF3XQcR304g56SQe9tIPu6qI9XLS3i85y0d+66GwXPexlHdRRj+6ox3bUwR31Wx31+I66oaNu7Kj/6KgjO+"
    b"lPOukZnXRUJz2zk57dSTd10k876eeddHMn/Ucn/aKTTnfV21y13VXvc9UunfXLnXWnztq1s+7cWXfprN0667zO+ofOOr+zPtdZ+3XR"
    b"r3fRg7toaxc9pIt+o4se2kXXdNG1XfTDLjraTce46cVuus5N33PT9930Azdd76Yfuulf3XSyu05x11vdtbWbntpNf9BNR3bTs7vpNd"
    b"302m56XTdd2U0/7Kabuunn3bRnd/2ku37hod176DmeeqmnXuOp13rqDZ56s6fe4qm/9tR2T73HU3/nqb/31Dme+pinPuGpCzx1sac+"
    b"76nLPPVFT33JU1/21Nc89XVPXe2pb3jqHz31T57au49u8NHvDdCfvqI3vqLTX9EuA7XPQB0+UI/01YW++oqvrvHVT311Bz89yE8H+O"
    b"kyP/366/oTfz3fX3/lr50G642D9ZHB2m7VO636G6veZdVZVv29VR+36hNWfesN/ewNvXSojh+q/zFUrxqqVYBuG6BTAvSXATo1QH8V"
    b"oPcF6KDhum6U1qP1T2N1zVh9a6y+P1ZnjNO7x+mi8boyVN95Wz94W9un6J1T9K4pOmuK/n6KPj5Fh7+j//6OnvmOnvWOjn9X/+Ndve"
    b"ZdvfZd3d2mPWy6h033smkfmx5o0/42PcSmT9r0OZsePVW7h+vu4do7XPcL1wEf6hEf6rc+1OM+/P9Sr52hb8/Qd2fo9Jl6x0y9b6bO"
    b"m6VPz9LnZuny2frKbH11tq6YrWtm61uz9cPZ+pfZ+os5+h9zdMIcvWyOXjFHT5+nZ8zTa+fpyQv0lAU6bIF+Z4F+d4F+b4H+eoE+sk"
    b"AfXaDzF+izC3Tfhfq1hXrwQj18oQ5aqMcu1OMW6hkL9cyFetZCvXah3r9It47TK5boH5foWUv14Hg9JF6/Ea+z4/XheC2f65DP9aTP"
    b"deVyfX25/nuKnpaiP0rRfTbpvpu09ybdb5M+/6W+larbb9EdtmiXLfrlLbrjFt1piy6x63N2fd6uf9upb32vc7J1WIE+UqyPFuv8Yn"
    b"22WI8o0e+W6KgSPbtE3y7Rd0r0sxLdUKF/q9Cs1Gsq9dpKfblSqyotVXp0jR5To80tveG+/um+9nugZz/QXz/SY3/X83/XF37XE5/r"
    b"0Od6ynM9t1nHNOvPmvX6P3TNn9rLxWGUq8MMV4c5rg4/ujr84erwp6vDL24O690dvLs6zOrqMK63g7fNoZ/NIcTmMMnmMCTS4ecoh4"
    b"iZDlEzHWbPdPhsnsO6eQ5LYxyqdzl4HHGYfsIh6oTD7BMO0Scc1uU7PC1y+Lm145w2jn+0cfyzjeO3no7D3nX8+QPHilWOjhscs/Y4"
    b"/pzl2PGII6sdS+47jmpwfOmZ48UWxw//cnROM+3STMc045Vm7GlmZ5rZk2ZK08z5NHMhzVSlmWtp5nqaeZBmnLeadltNh62mequ5sd"
    b"Xc3GoebjW/bDW/bjVPt5o+/zIF283Z7aZwuynaboq3m5LtpnS7ObfdnN9uLmw3b+8wH+4wETvMtB1m0Q6TtMN8tcN8vcPs3GGydpgj"
    b"O8zRHSZ/hzm7w1TtMI07zLMdxmI37eymi9242U0Pu+lpN552M8BuXrEbX7sZbjcj7CbIbsbazQS7+dBu/sduIuxmht1E2c1su/nMbm"
    b"LtZoHdLLSbRXaTYDcZdrPXbo7ZzVm7KbWbC3ZzxW7q7OZXu/nDbv60G4edxnGnsew0Pb4x/b4x/b8xBd+YUbtM0C4zdpd5a5ep3WUW"
    b"ZpikDJO426zcbVbtNqt3mzW7zdrdZt1u02eP8dtjrHtMwF4zcq8Zs9fE7TWFe835/4VMcy/T3M80DzPNqn2mzX6Tu98MOmBGZplRWS"
    b"Yoy4zOMmOyzNgsE5xl3soy47LM+CxTm2VivjXzvzUL/69g6fqdWfGdWfOdWfed6fG96fO9yfje7P3eZH5vCrJNUbYpzjbns820g2b6"
    b"QdN40KjDhoeNPmwcDhvHw8YcNpbDptVh0/qwaXPYbDxsvjxsUg+brw6bzYfNlsMm7bDZetj867D5+rDxzTGDcox/jgnOMQdzzOEck5"
    b"NjjuSYoznmWI7JzTHHc8yJHHMyx4QeMW8fMVFHTO0RE/N/tU91zDgeM67HTNIxs+6YOZhrCo+bouOm+LgpPW7OHTfnj5sLx03YCfPO"
    b"CfPuCfPeCTP1hHn/hPnghHlywjw7YSwnTexJs+CkWXjSLDppFp80S06apSdNxzwTnGd25pncPDPoB+P/gwn+wQSdMm+dMgtPm6TTZl"
    b"m+WZFvEvPNynyzKt+szjdJ+WZNvlmbb9blm3YFpkOBcSkwLxeYjgWmU4FxLTCdC0yXAuNWYLILzMECc7TAlBaYQWfMa2eM3xnz+hnj"
    b"f8YMPmOsZ8yQM+aNM2boGVN+xkScNdPOmulnTdxZ03jWPDlrLIUmodCoIuNQZByLTOsis7PI7CkyQSVmdIkZU2KCS8xbJWZciRlfYi"
    b"pLTFWJuVZirpeYGyXmxxLzU4mZX2oWlpqkUtNUap6Wmmel5nmp+aPU/FlqXpSajefM5nMm85w5et7UnzcjLxjbBVN0wRRfMOcvmGll"
    b"ZnqZUZcMLxl9yThcMo6XjLlkLJdMq0um9SXT5pLZeMl8ecmkXjJfXTKbL5ktl0zaJbP1kvnXJfP1JeN72Qy6bPwvm+DL5uBlc/iyyb"
    b"lsjlw2Ry+bY5dN7mVz/LI5cdmcvGxGlptR5Sao3IwuN2PKzdhyE1xu3io348rN+HJTW25ul5v75aa53Ey7Yj6+YiKvmE+umOlXzIwr"
    b"JuqKmXnFzLpiZl8xuGrUVeN41bheNSlXjUeF6VFh+lSY7ApztMKUVpjCSlNUaYorzblKc77SXKg0YVXmnSrzbpWxVZmpVeb9KvNBlW"
    b"msMk+qzLMqY7lmYq+ZBdfMwmsm7ppZfM0suWaWXjP6unG4bhyvG3PdtLpuWl83ba6bndfNnusm97rxrDa9q02fatO32nhXm37Vpn+1"
    b"Kag2xdWmutq8fcO8e8M03zCJP5mVP5lVP5k1P5m1P5l1PxmXGvNyjelYY1xrTOca06XGuNWY7BpzsMYcrTGlNcbvpnn9pvG/aaw3zZ"
    b"Cb5o2bZuhNU3jTFN00xTdNyU1z7qY5f9NcuGmm/Wym/2zifjZ1P5t7P5v7P5sHP5uHP5tffja//myW3TKrbpm0W6ZjrfGqNcG1ZtBt"
    b"E3THjL5jxtwxb90x4+6Y8XdM5R1Tdcdcu2Nu3DE/3jE/3THz75qFd03SXdN01zy9a57dNX/cNX/eNS/umsQ6s7LOrKozSXVmTZ1ZW2"
    b"fW1RmPe6bHPdPnnrHeMxn3zO57Zs89k3nP7Ltn9t8zB+6ZwPtm5H0z5r6x3TeF903RfVN835TcN+fum/P3zYX7ZtoDM/2BiXtgnjww"
    b"zx4YS71ZVm9W1Zu0elP60Jx/aC48NHcemrsPjfMvpt0vpsMvZtOvptsjM7vRRDeaOY1mbqOZ12i+bjRFjeZco+nyxLg9Mb5PzPAnZs"
    b"QT8+ET8z9PTMQTM+OJiXpiZj8xy56Y5U/Mviem5Im5/cTceWIanpjfnpidz82u5ybjudn93Ox5bvY+N8OazXvN5mKz6fGH6fTCTHth"
    b"xraYf7YY9Zdp95fp+pe5+Zf55D9m+n/MfFg+h+VbWJSyXFSW+WLZKZYCWq7QcpOWoQ6WAAfLCAfLU0fLc0dLs6PlhaNljrH0b2Wpa2"
    b"O518Zyv43l+t8sW162pL1s+fply6ROlmmdLR93tkR2tnzS2TK9s2VGZ8v/4+jM/3JKH/9/LdGp6+g6t3N3n7tz6q5OdYr7zoSQsRXZ"
    b"mbGEEGWEtEcSQqi0UWRpKIpKYsiePbSp0KCUrSg7IyO74fv+fH95PZ6Px+tfeC39JMZgzyR2Z151Z9brmUQ9k+fM5DszBc5Ml55MsB"
    b"sT5sZU/8q8HMC8GsB8GMAoA5kpA5mgQUyiB5Piwez1YPZ5MIc8mOMezAkP5qQHc8qDKfVgyjyYax7MdQ+mzoOp92DueDCNHkyTB3PX"
    b"g7nnwXQexlwYxth6Mn08md88mSnDmY0jmKMjGN1Ipscoxm0Uc2sUEz2GyZvI9JrBTJrJvPNh/vVhvvsw//kwP3yYnz4MM4shsxiH2U"
    b"wvX2agL3PRl7nky1z2Zep9mZVzmFVzmDVzmLVzmMQ5TNc/mM4LmKEBjHUwYxvMyMFMn2AmIpRZFMpsCmPeLWX+Xcow0UzuMmbPMqZk"
    b"GXN2GXNpOXN5OdO4nLm3nAmLYSJimEUxzLIYZmUMsyqGSYxhuq5k5sQyf8Qy0bHMilhmzRpm7Romcw2zcw3z9zrGdj0jr2fc1jMeic"
    b"zQRMY7kZmTxPyRxAQnMSFJTGgSE5bErE5m1iQza5OZpGQmNZn5dwNTupm5spmp38z0zmAmZjCTMhivDMYng/HNYBZmMIEZzOfdzJfd"
    b"zNfdzLfdDM1hhuQwbC5Dc5nDRUxrERN4kMk4yGw5zGw/zDw7yuSXMO9LmH2nGbuLzMK/mZC/mdC/maSbzIabzMabjMstpv9t5tJDZl"
    b"gbM6aNmdnGLGxjAtuY4Damso0Z+ZbJUpnkWJkUuJjUuZo0uprcczV54GqyfYBJ9hCTD+4mKg+TS0NNqgJMagJMvgSYfA0waVhj0hhv"
    b"ci/e5H68yYN4k3npJl4FJg8bTIbdMVl4xyTwjsnWByaijWmlk+kOZ9MzPUx39zHVLTINXmbatNz0VbbptGOmg8pMv1ebmhPC+ROVP9"
    b"H4Eyt/kuNPcv1JgT+p8ifV/qTGn1z3J/X+pMGf3PEn3Dyimkf4eWTgPDJoHnGfRybOI97ziP88Mn8eWTCPJM8jlwLJ5UBSFkjKA0lF"
    b"IKkMJFWB5GogqQ4kNYFkYhCZFUT8gsicIBIYRBKDyNYgkhtEDgaRE0HkZBApDSJXgkh9EHkcRNqCyJMg8jSIPAsi74KIOpgIwcQimE"
    b"jBxDaYyMFECSaOwcQ5mPQIJr2CSe9g4hZMBgSTQcFkSDDxCCajg8nEYDIpmMwIJj7BxDeYzAkm84NJQDBZGEwCg0lQMFkTTBKCyYZg"
    b"khNC+oaSQaFkYhi5GUbqw0hDGGkMI1HhZGU4WRNB1kaQuAgSH0ESIsj6CJIYQZIiSHIESYkgtovIkUXk/CLivph4LCYjFpMHi0nsEp"
    b"KwhHBRRBNFNkWRLVFkexTZEUV6LiWe0WR4NBkRTUZGk1HRZEw0GRtNnkaT59HkTTQJXkbCl5GoZWTbcqKsIMUryPgY8iCGzFxJ2lcS"
    b"uJqg1cRoNem0mnReTYxXE2Y1MVlNTFcTsppsWk02ryZbVpOtq8m21WT7apK5mvy5muxYTXauJraxRI4l9rHEIZYoscQxljjFkm6xpH"
    b"ss0ceS0lhyKZZUxJJrsWTCGjJxDZm1hjxaQyLWkqi1BKwjcB3pvI50WUfS15Ft64gqjqjjiBBHxDhyKZ5cjidl8aQ8nlTEk8p4UhVP"
    b"rsaT6nhSE08mJpBJCcQrgUxJIFMTyLQE4p1ApieQGQlkZgJ5lEAeJ5C2BPIkgTxNIM8SyPME8iKBvEwgrxJI7HqyZj1JWE82rCeqRJ"
    b"KTSHITyV+JxCWJ9EwifZPIoCRyKYlUJJGbyaQ+mTQkk8ZkEpVCVqaQNalkbSqJSyXxqSQhlaxPJYmpJCmVJKeSlFSi2kC6biDqDcR8"
    b"A9FsIMIGot1ALDYQcQORNpDcDWTPBpK3geRvIAUbyL4NpHAD2b+BFG0gBzYQ943EYyMZsZGM30j+3kgaNhK/NDInjcxPIyFppD2NvE"
    b"sj/6WRNenkz01k5ybispl4ZJChGcQzgwzPICMyyMgMMiqDjM4gYzLI2Azydwa5mUFuZ5D6DNKQQe5kkMYM0pRB7maQexlkzhbyxxbi"
    b"v4XM20LmbyELtpCALWThFhK4hQRtIWArgVtJ562ky1aSvpVs2kq2bSXZW4ntNqJsI0e2EfftxGM7Gb+dPNhOpmeSmZmk8w5ivIMwO4"
    b"jpDkJ2kG07yPYdJHMH+XMH2bGD7NxBlJ3EcSdx2km67STddxL9TlK6k1zaSSp2kms7yYQsMjWLzMoiLVnkaRZ5k0XCs0lUNlmZTcAu"
    b"0nkX6bKLZO8iNruJsptcyiGXc0hZDinPIRU5pDKHVOWQqzmkOofU5JCJuWRSLvHKJVNyydRcMi2XeOeS6blkRi6ZmUse5ZLHuaQtlz"
    b"zJJU9zybNc8jyXvMglL3PJq1wSu4es2UMS9pANewi3l6j2Es1eYrWX5OwluXtJwV7y117ikkd65pG+eWRQHinNI5fySEUeuZZHJuST"
    b"iflkaj55lE8iCkhUAVlZQBL2kfX7SOI+kryPpOwjmkIiFBJtIbEoJGIhkQpJQSHZV0gKC8n+QlJUSA4UEvf9xGM/GbGfjN9P6vaThv"
    b"3kwX7iV0TmF5GQItJeRD4Wkf+KSOwBknCAbDhACg6Svw4Sl7/IiENk5CEy6hAZc4iMPUQaDpE7h0jjIXL3ELl3iMw/TBYcJgGHSeBh"
    b"EnSYgGLSuZh0KSbpxWRTMdlWTLKLic0RYnuEKEeI8xFSfIQcOUJOHiHnjxD3o8TjKBlxlIw/SuqOkoaj5MFR4nWMTDlGph4j044R72"
    b"NkxjEy8xhpP0Y+HiP/HSOxx0nCcbLhOGk4Qe6cIB0nyJcThDtJVCcJf5K4lpDAEhJUQlJLyNXTxPYMiTpHos+RZefI8nNkxTly9Rxp"
    b"P0fenyO686TbeeJynnieJyPPE5/zZNZ5Mvs88T1P5pwn88+ThedJ4HlidYW4lpF+ZeR1GXlSTp6Wk3kV5O8K8qCCGCrJvEqSXUk+VB"
    b"HVVWJ1lYRUk+XV5F01+beadFSTD9XkYzX5VE061ZIF18n56+TrdeJxg5y4Qf6+QR7cIAtvksCbJOEWuVJPIhrJokYS2UiWNJKoRrK0"
    b"kdjfJY53ydr7ZGozmd5MZjSTp81EeUw+PiGfnpC8ZyT/GSl4RvY9I/PfkIVvSOAbkvAPSfqHJP9DCt6SM+3kQjvp1kG6d5DAj6TvV9"
    b"LvK3n6jTz7RrL/I0WQfYHZl5j1NmaTjdlcY/azCaszZT8S9kQX9mQXtr4LqzJjB5uxnmbsSDN2tBk7y4ydbcYGmLFBZuwSMzbKjL1A"
    b"2Y0cu4Njj3PsKY7tq2I3dmXvd2UDedagZp3VbA81+4uana9mF6nZq2q2Ws2+k9h/JbZDYj9I7EeJ/fQ/sGc/2rNbHNiS7uzZ7my9np"
    b"1mYPu6sP1c2Mhe7JJebFQvdmkv1rwfq+3HSv3YPm5spwHsxyHspyFsyXD27HA2ZRS7ZBwbPY5dMY7dOp7NHM/uHM/yv7HDf2cHTGaZ"
    b"qSyZyjZMY7292TWz2Y2z2ZOz2dOz2dLZ7KXZ7OXZ7JXZ7I3Z7N+z2frZbMNstnE22zSbvTubvTeb/SeI/RbEHgtlq0PZ60tZz2h2Uj"
    b"QbGM0Gr2SNVrNdV7Ouq9kecWxeHPswnl2UwrKpbFYqOyGNnZzGzkpjZ6exAWnswjQ2MI0NSmPfpLH/pLGf09hvaWx4Ors4nV2Zzq5K"
    b"ZxPT2aR0NjmdTUlnD21mL2xmyzezNZvZ2Rns/Rw2Yy9btJety2dv5bMv8tmX+eyqfey6fWzSPnbjPrb8MNt0mL17mH1wmPU4ySaVs/"
    b"EV7NVKNqmFLQdddLBLAOwSBLuEwC5Prbo06LqctOlSMKSL3+9dbk3sEjCpS9CkLiGTujyc1CUmvktoTpeze7o07elyd0+XB3u6ZBd1"
    b"+d7aRfemS0hHlzGmZp27mnV2NHMcZLZgopkw2WxTgNnmALPjoWanQs0OppmFbDPbf9BszlGz+AazYS5U3Zua96b9etP+vemw3rSgN2"
    b"3uTcv70oq+tLIvrepLr/al1X1pTV+6tR/N7UdP9KMn+9GSfvRKP1rej97sR+3dqOJGHd2oixvt5UZ7u9GRbnSMG53oRie5US83OsuN"
    b"znajvm50jhtd6EYD3egxN7p3II0fRBMG0fWDaOIgmjSIJg+iKYPo5MH0mAcdNpQO96QjPOlITzrKk472pGM86VhPunc4vTKCZoymnc"
    b"bSzmOp8VjKjKUmY6npWErG0ltj6dxx9P04yv9G9/5GyyfSiom0ciKtmkivTqTVE2nNRJoxidpNpscm02Fe9P0UuncajfemCd50vTdN"
    b"9KZJ3jTZm6Z408nTaet0ungGxTPpMR96axYd7ktH+NKRvnSULx3tS8f40rG+lPeje/1o7zl08h+09Q/aaT41nk+Z+dRkPjWdT8l8em"
    b"s+nbuAvl9A1wVQfiHdu5D2DqStQbQ8mFYE06vBtDqY1gTTjBBqF0qPhdJhYfRWGJ0bTt+H03URNGExXb+YJi6mSYtp8mKasphOjqSt"
    b"kXTxEoqjaEYUtVtKjy2lt6Lp6OV0zHI6djnlV9C9K2jvGHolhk5eSVtX0sWrKF5NM1ZTu1h6LJbarqHyGmpYQ/vF0f5xNDCOBsXRkk"
    b"R6M5HaJlE5iY5OomOS6Ngk6ptE/ZLonCS6MIkGJtGgJBqcRI8lUVUytUij9mn0chrtk077plO3dNo/nfqkU/OtdNVWemYrrd9KG7bS"
    b"pq307la6axu9u41+2UZ7bKdFf9JB2XRwNnXPpkOz6dxs2pRN72bT+9n0fTbtnUOn7KVT99Lpe+mMvRTl0SV5NCqPLsujy/OoUkTPF9"
    b"ELRbS0iC4+QDMO0vpieqeYNhbTpmJ6t5iuPUI/HKGfjtDPR+iXI/TrEbr8FB1UQt1L6NASOreE7iih3U9T/gwdc4b2PksDz9L/LtAf"
    b"F+itUvr+Et17hV4oo1/LqEU5FcvppXJ6uZw+/B9X0P4V9NcK6lNBQytoUQXdWEmrK+mhKvqyis6upjuq6ZkauqaWrq2ld2tp4DU6+T"
    b"pNvk4X36BFN6jd33TG3/RWPW2op6SJ2jXRGU3Uv4nubKLZTXRXE81ponub6KEmeqqJljTR0030TBMta6LlTbSiiVY20aYmereJ3mui"
    b"D5rokyb6tIk+b6LwLh1wl569S2/dpXPv0UGPaP1T2vCUNj2ld5/S5c/o2Dd07ht67w19/4Z2+4d++4fyb2nKW7r3LT3QTlvf0d0dFH"
    b"ygAz7QPz/QHR9o1gea/YFe/EDDPtGar7T1K9V8o8I3qv1GLb5R8Rud+Y0u/kYLvtF932jhN7riO834Tsl/VP+DDvtBH0Hu8f8VIjlr"
    b"xJ1F3P+PbHNWmLuBubEMN5fh7jHce4ZbYcJ9M+F4Uy7FlNtryh0g3BXC1bBcK8vZUe4Y5W5x3O8qbq6KC+vKrevK6dXcDIGbJXBUy/"
    b"1iwe215HpbcZN1XKuOwzYcteXsbLn9ttwBW+5Kd668O3ezO3erO/ewOzdVz/npuSA9F6Lndum5Qj3Xpufe6bkveu6rnps1gDs1hDsz"
    b"hHs2hLszjHs2nFswnuvkwxn7cA6zOMdZXP1sLn4hlx/IDQ/n5kVw5ou5mhXczRXcrRXcwxVc8wquYwX3YQU3K4abHcOFxHCFMVxRDP"
    b"cqhvsew3Vfxf22ijuxlmtfy41bz51J5AKTOZLO6TdxEzdxkzZxZzdx7Zu41M3cvc1cSjZ3YBd3exc3YDc3M4e7VsD9to9bXsTtOMB1"
    b"P8idPchdPMiN+Yu79xcXeIj7dohLO8z9dpyLPcmlnuQ2nOSGnOG6nOV8z3Krz3HjznM/S7khV7gbV7i3ZZzfNe7aNa7TdY65zn1/zJ"
    b"m/4Ja1c8vbuaSPHPuVKwWqHCtVhZWq1UNlMlRlOlRlF6o6FqoqCVU9DFU1h6pCwlT3wlTfw1SPIlWdlqgilqiWLFFFLVHBKJVDlGpJ"
    b"lGruWtX7tSo+TnUlXpWRoNqfoCpKUNkmqYYnqY4kqeqTVB7JqnnJqtY01eJ0VcYmld1mVe42Vfk2Vc/tqinbVZe2q55sV9XvVG3NVb"
    b"XmqmzzVHZ5quF5qiN5qmN5qvo8lUe+al6+6la+am6Bat0+Vc/9qin7VZ0OqLYeUDkcVGkOq5wPq8qPqKYcVT05qqo/qfr1osq2VPWy"
    b"VNX/mqrlmmr0dVV5g6rTU1WTqmu2RdddFl3n9+j6bkDXLqO7mo3u2nNM14SArkpO1xG5XWeVdk1/2vXqm659v3dd9qPr8h9dj/7oev"
    b"xH1ws/ujoBfirgyxBfgfhKxFch/iriqxFfg/hEzB/E/EnMl2C+FPNXMF+O+ZuY1xjxohEvGfGDjfghRrynET/SiB9txE814mcb8X5G"
    b"fIARH2TE7zfirxnxj43410b82/+5nfltDB9nwq834ZNM+GQTPsWEn0/4vma8J8eP4PiRHD+K40dz/BiOH8vxnVX8CJ5PMOeNBL6zwB"
    b"sLPCPwJgJvKvBE4CsEfqqWf6rlO4v8NpE/KfFlVnylFX/Viq+24mus+AQdr7HmC6z5vjb8U1s+zp5PsOfX2/OJ9nySPZ9sz6fY8yMc"
    b"+AYHfr7Cf1T4AifeU8+P1POj9fwYPT9Wz3c28NsMvOLMj+jBN/TgE1z4zr14414804s36cWb9uJJL76iFz+1N/+0Nx/lynfuw2/rwy"
    b"t9+RH9+DI3vtKNv+rG17jxCf15za98wa983wF8xQB+6kD+6UB+22A+bgifNIRPHsKnDOFHuPMN7vx8D/6jB58wlNcM4wuG8X09+dEj"
    b"+LEj+M4j+W0jeWUUf3IUP2I03zCanz+G/ziGTxjLa8bxBeN42/G8YTzfYzz/x0TefyK/y4sv9+JvevGGKbzLFH7wFH7IFH7qFH7aFH"
    b"72FN5vCh8whQ+awodM4ZOn8FVT+JopfNsU/t0U/usUXj2TF2by2pm8OJOfPZMvnMk3zuEfzOHb5vD+f/AL/uAD/uAX/sGv+YPXzeVb"
    b"FvAFAfzDAD54Id+4kL+3kH+wkH+4kDcN5McE815h/LQwfnoY3xbGPwvjn4fxL8L4XeH87Cj+XBR/MYq/FMW/juK9l/Izl/KzlvJF0X"
    b"xDDH8nhm+M4Zti+Lsx/PyV/IKVfMBKfuFKPnAlr1vF34vjH8TxD+P47gn8mPV8Zgq/M4XPTuFfpvKmG3ldGm+xiZ+9iS/cxO/fxF/6"
    b"H2/mrf7ks7L4XVn8r9n8hRz+Wy5/Mp8vyedv5vO38vmH+fyLfB4V8KML+DEFvF8BP6eADyjgAwv4oAI+soBfWsAvK+DzCvh9BXzwAd"
    b"7/GL/gGB9wjF94jP9yjIcneb9Sfm4pP7+Uz7zE77zE51XyBZV8YSVfVMm7VvH9q/iWa3zrNf7pNT72Oh/RwOc28Jvu8Jfu8DaPeeUx"
    b"b9vGezzhH73k4Wt+20e+5CN/+iN/5iN/9iN/+SNf9pEv/8hXfOQbP/J3P/L3PvL3P/IPPvJZn/hrndVRXdXRXdVHu6rXmqt72ahjHd"
    b"U5TmrQR436qG36quW+avd+6tIB6paBajBYfWakes3vaq8J6hkT1IsmqH+ZpN43Td0+S/1ulnrjbHUPf7V3kHp6kLpHiLowQn0gQj11"
    b"jTp0jVqTqI7IVB/KVD/MVDdnqoP/VIf8qQ7NUvfcre61Wx25W730f5qjjt6jztqjzs1XT9ynPnhCffiE+uFJdfZ5da8r6r7Vaqsa9d"
    b"Qa9aEadedr6vt/q0Nuqh/dVkfUqzc1qG3vqD0a1R+b1Cdb1CMeqRseqW++UN96oX74Qt38Qu3zUu37Uh38Uh3yUr3/pfrbW7X0Tr38"
    b"P3XCf2rTH2rND/WOH+qCH+oBRuYzO5m/6mSuZ8xXmZgnmpinmJh/NTXvTMyTifk2Yi6y5gprruHMz6rM73U1D+LNU9TmpVbm16zMB1"
    b"ibz7Qxf2VjTmRzvZ25h958p9687FfzwQPMe883955vPnO+uVeq+e/nzSecNw+7YO790HzmQ/Mjbebgufk1qPFXaxaoNUnmmke9NZ6u"
    b"mk19NL8O0DwaoBk4UGMYp3mTqrlUovl6UdOnSrOsWrO8WnOkWnO8WnO+WuNUq5lSqym7rqm8rqm6rrl6XVNzXZN4Q3PwhubEDU3JDU"
    b"3pDc2VG5ryG5qbNzTmdRqxTiPVaQbXaYbUaTzrNCPrNKPrNFPrNLPqNH51moA6TVCdZn+d5lqd5lGd5nWd5m2dZspNzdbbmrh6TXy9"
    b"Zn29JrFek1SvSa7XpNRr5t3R9Lmr8byvGX5fM/K+ZtR9zej7mjH3NWPvazo90Axv1sQ/0hi1aoxbNUyrxqRVQ1o15a2aKW2aJ22aTk"
    b"81W59qTjzTlL3QlL/QVL7QVL3QXH2hqX6hqXmhiX+pMX+lyX+l6fNa8+SNJq5ds75dk9iuSWrXpLRrhr/T1L/TzPtX8+FfTX6HxvOT"
    b"ZvgnzchPmlGfNKM/acZ80oz9pOn0WbP1s8bhi2b4V039V038d43xDw3zQ0N+aMp/aKb81Dz5qVkChE5Q2AoFByQMx0KZkVBpJFQZCV"
    b"eNhBojIb6TYN5ZyO8s9DEWyo2FKYzwhBG2mgpxRIgnQiIRkoiQTIQUIgxnhXpWmNdF+NBFiDcTzKmQT4U+nDCqqzC2q9CJF7bygoNa"
    b"OKEWhpsL9ebCPI3wQSPEC4K5VsjXCrYWgsFC6GEhzLES/K2EbBuh3Ea4aSO42ApDbIWptsI0W2GWreBnKwTYCkG2QoitUGUr1NgKbb"
    b"bCO1vhi62gdhQER0HrKIiOwixHodBRaHQW2pwF/x7Cgh5CQA9hYQ9hTQ9B94vQ0lsocBUeuAqNfYR7fYQHfYTRboLXAGHKAGHaAMF7"
    b"gDB9gDBjgNA2QHg2QHg+QHgxQNg1UJg1VDg3VLg4VLg0VPAeJswcJswaJuz3FO6MEhpHCXdHCQtGCwGjBd0Y4d4EwcdLyJwm7JwmZE"
    b"8TtLMEcZYwa5ZQOEu4NEvwmS3Mni1YzhOyAoTsAOF8sPA5RPgWIpyIEEoihJsRwq0I4WGE8CJCQIuE0YuEMYsEv0XCnEVCwCJh4SIh"
    b"aJEQuUhYukhYtkjIWiTkLRL2LRKClwr+q4UFq4WA1cLC1cKX1UJJguCXKsxNFfxThfmpQnyqkLlB2LlByN8gTEkT8jKE/AyhMEMoyh"
    b"Bctwh9tgj9twgtfwqtfwpP/xRidwgOO4UTO4X4fUKf/cKUImHJAcHmkKAcEj4cFsyPCCdOCvWnhA8lwrbLQsll4fRl4cxl4exl4dJl"
    b"oeyyUH5ZqLgsNF4Wmi4L9y4L9y8LDy4LWVeEadVCSJ1w7aawtUGIfigceSiseST0fC3EvhdyOgQAtRBqbZDWFmmBqfYMr10jab0stT"
    b"MstYsstb/otPvstO3dtO+6aTd21/Zw0XbvqfXup+3RX1s4SHtgkLbHWO3U8drQ8VqNlzbCX3vIX1vir33or2321wbP04bM04YGaHsG"
    b"aXsFaSODtEv/p8Ha6FBtVqj24Brt4TXah2u12UnaXmnaPtu0U7ZrD23XdvpTez9bG7JL+yFfe+Kgdvhf2vq/tLdOaB+e0Daf0Pqc1P"
    b"qe1Aaf1Iac1O4/qV1Zr02s16bUa0tfaK+90Hp80r75oS3rbDHY2KJ3LwvvXhYze1l4eVv8nmQxIckiLNnCu8hiZpHFkWILcNzi2jUL"
    b"/xaLBS0WSY/+b7H1V2PxkbE4kBENWvFSnPg1RXTfIqq3i+bbRdftYv/tovt2sWC7eH+7WLZDLN8hVuwQq3aIV3eI1TvEmh3i1p1i7k"
    b"7xxE7x5E6xZKdYulMs3yne3CnaZ4lKluiYJbpkib2yxN5ZomeWOCZLnJglTsoSvbJEnyxxVpY4O0uckyUuzBIDs8TiLDEnR4zPFRNy"
    b"xaRcMTlXTMkVJ+wRi/NF9wLRs1AcXiiOKBRHFYqjC8UxheLYQjFnv1haJKb/JRodFjsdFjsfFpnDoslh0fSwSA6LdYdFv2KxvVjkjo"
    b"o5R8XyE2LFCfHqCbH6hFhzQkw/KdqcEotPie4lYvtpMeesGHdOjD8nJpwTE8+JSefE5HNiyjlxwnmx5bwYfkEEF8XiUrHukjj8ijji"
    b"ijj6ijjmijj2isiViTlloku5OKFCbKkQjarFTtUiUy2aVIum1SKpFuuqRb8asb1GjK0VuWtizjXR5brYckMsrxMr6sSrdWJ1nVhTJ6"
    b"b/LdrcFItviu63xLpbot9tsf22GFsvJtwRk++IKXfECY1iS6MY3iSCu2L6XdHmnlh8T6y7L455KI59KHLNYk6z6NIilraIEx6JLY/E"
    b"8MciaBXTW0WbNrG4TbR9IspPRMMT0fW52P+5GPhcDHoulrwWb74Wbd+I8htx9BtxzBtx7BvR543o90ac80YMeCMufCMGvhGD34jFb0"
    b"TVP6LFe9H+vXj5vdinQ+zbIbp1iP07RJ8O0fyLWP9FbPgiNn0R734Rv3wVB0FpMJTcoTQUSn5QaoLSXSjdh1I7lFyMpCnG0lRjabqx"
    b"NMNYQoy0hJGiGGkZIy1nJMVMOm8mXTCTSs2kcCqlc9JttVSvlhrVUpNauquW1ppLHebSB3Pps7n0xVz6ai4NspTcLaWhlpKfpcTpJB"
    b"dr6T9Z+iFLwE6qs5faHaQcR0nsJl3uJv3aXYp1kda6SBN6SeG9JZs+Ul1/qaG/NGOQlD1I2jVI2jtIOjRIOj5IKhkknR4knRkklQ2S"
    b"ygdJFYOkykFS4yCpaZB0d5D0YJD0ZJD0dJD0fJAEB0tug6X6MVLDGKlpjHR3jGQ/Seo2SQLTJbfp0p/TpR3TpezpUvBMSeMrib5Sga"
    b"9U6Cs9mic9nic9mSeVzJcsFkjiAslqgVS7QIoOkWaskF6skgrjpf3xUulGqXyjdHOjdGuj9HCjNDVN8kuTAtKkkDRpe5q0K00qTJPa"
    b"0qR3adKXNOlrmvRypzRrt3Rmr9S2V7q9T2rbL/kfkYxKpU6lkv0lyeGSFH9Nyr8umd+RbjZLt5qlh81Sc7PU0Sx9aJZmtUizW6SQFq"
    b"mwRSpqkb63SN0fS789lk48ldqfSuNeSRM/SJM+SO0fpNSPUuZ36TayvGZq+RuxPMdZpvKWv2kt67SWsaJlqmi5QbQcqLP0sbaMsbEc"
    b"Z2v53d5yoKNlraPlaydLv56W13paduplyfSy/D7C0ny85TIvy+Veluxsy1J/y5w1lhVrLFvzLU0KLE0LLB/etGy+aRlyy/LeLcvvty"
    b"yXNFlGNVkuuWuZ/tJy/0vLopeWWztZaXgrZ97qtmRla2/Vv6dVS0+r0b2syn+16jTGqmmJVfZKq10rreZvtnq326rLX1Zmf1n1PGSV"
    b"UGulGOlGdNKlj9Fdnaib6qdbOUe3eo4ud44uyl/3cZ7u6nxdzXxd8wLdiwU6GKAbHKAbEqCbGqCbEaALCdA9DNC9C9CdDNYlheiSQ3"
    b"QpIboDobozobrLobqCcN3oSN2YSN3YSN2IKF1CtM5khY6s0HWL0eljdFfX6KrX6GrW6F6s1b1cq3u1VlexTvc0TndyvS4pUZeSqNuf"
    b"pDuQpBudphuTphubpluYrgtM1wWl60Zs0iVk6Mg2nX677mqWriZL9yJb9ypbl7RXl7xXl7JXtz9PV5SnO5CnS8jXFRToKvbpxhbpgg"
    b"7oFhzVrTyqW31UF3VCt7pEt7NE11yie1eiG3xaN+S0bthp3dTTuhmndSGndRWndddO6z6e1jFndVMv6v64qDt1UXfpos63VLfpsm7f"
    b"FZ1Hma6pXHe3XHevXPesXKeq1PWs0v19Tffgmq75mu7ddd2GG7q0G7rpt3Qzbulm3tLtvq1T7uoc7+p87+kKHuo8mnX3WnTWj3V/P9"
    b"c1P9e9e6FLe6lTvdIpr3W73+p+f6d79q9O+qBz/KCb+FHn+1EX8UlHP+s2fdb990Xn8VVn/Z/uxg/dAmA908T6tIn1GRPrsybWy0yt"
    b"T5laN2ms72qs72msn2is91hbX7axttBbi3pr2dl6aA/rJz2t9/xqfXmA9eOB1tO9rHO9rL9NtY6aZr1ohvXNGdbNM6wtZlr/NtN6/k"
    b"zrkJnWKQHWlwKsbRdazwmydg2xzg+1PhpqfWOxNYm2TltuPSTe+meK9cXN1qv/tP49y3pIjjXda11+wPrhAevmA9ZnDltXH7P+9bj1"
    b"mNPW3c5YT7tkfeaS9d3L1kduW3/ssH71n3WQkc2LTjabOtscM7Uxt7Chtjanx9ucHW9z+TcbeYrN4Xk2ocE2j8JtynfZSLtt5ubbDD"
    b"pok3DK5tpVmwdvbR6+telsZ9vkZnvPzbanr+29zbaHn9g+f24b8Ma2t0EeYpBfOsuvnOUOZ/mTs1zZQ572i1zVS67pJa/rLSf2lpt7"
    b"y4qr7OgqD3OVx7jKM11lP1c5y1Xu3Ufe7SYn95dT+stjf5Wbf5VnD5DTBsq9B8uj3OUx7vJYd/mbhywMlW8Nk8M8ZWakbDpSJiPlKy"
    b"Nl31FyySj5zCj57Ch58Wj5l7Fy1Xi5erxcM15e95ts/bsc/bu8/Hd5xe/yjQny5Ilyopec4iUPmyI3T5HdpsoDpspp02TeWx4zUx47"
    b"8//GKXb7yF995G8+8rFZcpivzPwhkz/kK3/IJXPls3Plxf5yxjy5JkBeESgnh8kpYXJzuPxrhDwgQk5bJB9eLI+Nkr8tlV+tkjtWyZ"
    b"9WyZWr5Wmx8uI4uTlOto6X7eNlJV52jJfHxMsz4+UF8XJsvLwuXn4YLz9eL4cnymKKLKXIjily7xR5TIocmiLXpsifNshZG+V1m+WU"
    b"DHl7hjxwi3xnq8xulwsy5X2Zsvuf8rA/5XF/yt93yFE75W1Zcm22PHO3jHNkkiv/nSu/2yNfKZAb9smfCuWs/fLdg/K9g/K6v+SJh+"
    b"WIYtn9uDzsuLz0pLz9lIzPyppzsnBOPndO7nte7ndevn9ennpBli7JjpfkK5fk2ktyzWX5zmU55or86YqcVSbPKZfHVcjrquRT1fKd"
    b"GvnlDfnVDbmyTp72t7yqXk6sl5vr5ef1skuDPKxBXtAgFzXIvzXKtxrlYffl8Q/k3x7I2Q9kq2bZ55EsPZEjX8n3XslbXsvz2+UF7f"
    b"Kqdhm8k3v8K9e9l0M75NgPcsdnWf1Vfvaf7ALsrgO7ydDuXme7953teMZONLVbRex6dLE71sXuNzO7W2Z2GeZ2wwS7yZZ2WGdXpthV"
    b"KHaVit2QOXZlS+0qltpVLrUbEm13bJmdvNru6Fo7/412CzbaHcu2K6mym3bV7spVu7gbdnfq7E48tTv51G7BB7sSC/tbFvYPLeybLe"
    b"xTbOw//WF/LND+bKD9zUD7+4H2zYH2n47Z32cdHrIO00Y6PJvicOKsQ3mpw+jPDo8+O7R+dvjy2eHJN4er3x2qfjhc/eFQ88Nh+k+H"
    b"mT8dZv108P/pMO+nQ85Ph70/HY78dDj90+H8T4eynw4Pfjo0/3QYDZWkTkpKJ2W0qTKKVUazylhW6W+mvKAKwysmvEJ4JZNX/uSVnb"
    b"zyRa0kmStXBeWqhVJjoUwXlZmikmijJNkoKTaK1laxsFUkW2WZrHSzV0Y7KmMdlSZH5Z6jwvRQTHoopIeS2UP5s4eys4fy5RclyUXZ"
    b"31O56qrUuCrT+ygz+ygpAxRpoDJ2qHJvqOI3Udk/UXk3USmepDyYrByYpth5K/29lQHeSpC38mSWEjBbWThbCZqtrJmtfJutPA9SXg"
    b"Qpr4KUZcHKimDFJFTpFqZcWqQELFMWLlOClilflinflilJK5T9McqBDcqAjcrVNOVFuvLnZqVmh/Joh9K6Q3mSrSzIVRbnKom5Sm6u"
    b"cjBXqc9VmnMVjz2K1x4lZI9yZY/SJ0+Zkq+8z1cMhYpfoZJSqHwqVJbtV2yKlIDDysLDStBhpVOxEn9eyT6v7D6vmF9QHlxUmi8qB6"
    b"4osdXKumrFukapv6aEX1em3FSW3FKsbytbbyur6pUHd5Xmu8r7e4pvs1LfrOx+pBQ/VnyfK4tfKPWvlC+vlKB/lCf/KFv/VUr+Ver/"
    b"VZr/Vca/V0LeK8e/KF9/KmOAYw/o+BA5MkaOexnHw6aOHV0coZljmMrxrbljmJ3jYQfHX7o7vnVxPNzP8W1/x1Oejn1GOJ4e4Zgx1v"
    b"GXiY7t0x3fTXf0DXMs3+LYvMUxeKtj5jbHd9sc1+Q4Xtrj2Gev47EjjqpjjiEnHT88cCx/4jjkqeO0147X3zt6dnLKNnUq6ev0rp/T"
    b"+35OqYOdan93Spvq5DDHaW6i09W3Tve7dXvQrVt+ULemRd3eL+o2dHm3x6u7/YzrNsOq+yur7lfsuvvad18Q0n13aPeIyO4ZS7ovuN"
    b"AdX+w+qLb79dru/5jp35rpV1M94vSDOf0uTr+b0x9T6beb66dp9HM1+lMaPbXQ7xP1cy3166z0vE5/x07faqf/qujvdNMv6K7/1F0/"
    b"RK8f0lPv20tPXfUX3fStvvrFfnppjn7IHH3zXP17f/3B+frD8/X2C/R+C/Q3Fuh9AvS+Afo7AfppIfpnIXrjML1dpP5YpL41Uj9siV"
    b"6K0Q+J0Tut0s9dq09L0lsn631T9a3F+sVH9Pio/uRR/eCT+sOn9GNL9GEl+hslet/T+mkX9Mal+juX9Xbl+mPl+mEV+lPX9NPq9GNv"
    b"6cNu6dPu6q3v6fvd0/s+0L+FhtXI4IgNvbFhNzZsZwyOJoZTJoYAU8N/XQxzqYFXGbC54ZVguCIZ7lgaFlgZPlkZhtgbfB0MQQ4G6m"
    b"jYpzcc0xuMJxuaJxscvQzTvAzvvQw/vAy9ZxgmzzTs9jPMmmO4OMdQGWmYtsTwbIkhbbXh216DdZ6hOc8Qmm84kG+4kW+oLDLcKjJk"
    b"HTAsPWhYd9Dw84gh7aihpsTwtsTw6rSBnjGsOGPYfcbgWGroXWo4VWq4Umq4c8nQeslw9oOh8oOh+YPh0wfD+o+Gs98MY78bzv1nyE"
    b"DOdtj5DXbuLTqvsHImOuedOueSEc5zRzq/H+m8Yryz/Jvzzt+cR3o53/Fy9p7ivGiK8+RZzkFznd8HOZNFzrsA2A1AfwgGQFAPQQME"
    b"fsZgjjEINgYhxiDaGCwzBmuNwTpjsMEYpBmDP43BDmOQbwwKjEGxMThnDKqMwTtjEMuADBNgZwqOmgJbM1BsBo6YgfNmYDwFVyh4xI"
    b"HFKtCiBivN/+/1DWpAFw1YowFdBTDBCky0ArOsQIsVeGQFwnVgpQ6sswZ7bIDKHljZgxx7kGsP/rIHpQ7gmgPwUMBcR1DXHTzoDtr1"
    b"4J0e/KcHsQawxgA2OwO7HsCmF3DuBY70Aud7AffewKM3GN8bXOkNJrqC9F/Bpl9B9q/AeQA4MgD0GghmeYAWD/DIA7zxAOFDwfuhQD"
    b"UK5IwCLqNBz9Fg0GhwZDQAE0H0JLBiEng3Cfw7CXyZBJomg9ppYII3CPIGwd4gzBtEeYNl3mC5N4jzBuu9Qbo3yPAGmd4gyxtke4Nd"
    b"3mC3N9jvDYq8wVFvcN4bXPQGJdNB8CwQOxt8mAPc54H0YPBbKJgfChJDQUsoeBQKHoeC1lDwOhS8DQVfQsHXULAiDMSEgdVhICEMJI"
    b"WB5DBQGAZ+hIGfYYCEA004cAsHNhHANgLIEcAuApQuAi2LQXgkmLMUcMvBvRXg/grQvAI8XQFerAAvVwAmBmTGAKeVgFsFVKtA11WA"
    b"XwXcY8HzWOC3BrSvATABpK8H7knALxmkp4CMFLA/BRSlAMtUoEsF1qnAJhXYpgI5FdilAn0qMKSCX1JB31TQPxX8mgq8U8HhVHAkFR"
    b"xNBedSwcVUUJEKnqcCjw1g6AYwYSMA6cBmE0jcDMAWgLeA2C0gZytw2QYmbAfhmcB5Bxi3E9TtBPd3gthskLMLlO4GE3LA6xwQngvA"
    b"HvBgD3i4B7TtBc/2gs55oLQQ2BYBuQhUFYGaIvCwCGQeBt2KgaEY/FIMcorB4WJwpBgcLQb1xaChGLwuBm+LQUcx+FIMvhYDegRYHA"
    b"FxR4D2OHA/CcB5kH4eFF8ALWVAVQG6VgDLCmBVAXQVwLoCOFUAfQXYXwFOVIC2CvBLJehfCQZUguGVILISXKwElyrB5UpQXwkaK8G9"
    b"SmBUBV5XgTdV4J8q8LYKxFYDrgYcrAEutcDvJrh9C1jfBra3gXwb9LkN3G6DAbeB/20QVw++N4D/GsCPBvCzAYBGkN4IipuA+13gdw"
    b"/suA9amkH6I1D8GPzeCqa3glmtYHYrCGgFQa3gUSt43Apet4K3rSCsDUS0gUVtILoNLGsDK9pAfBtIbAMpbeB4G+jyBJg9ATlPwYTn"
    b"IPwF8HoJ2l6C2lfgxivg/Rr4vQHRbwD3Fri0g8Z2MOEdaHkHwv8F4D248h68ew98O8CODqD+BoRvwPYbkL8B52+gxzfg9g0M+AZu/g"
    b"D1P0DDD7CpE9zSCW7vBP2N4Qdj+MUYfjWGgIEJDExkYAoDsxjYzkAbE+hgAhUTaDCBLiawtwmcZAIXmsCNJvC4CexmCieawkgWAjOY"
    b"bgZtKCxVwwnmsMUcxkqQs4Q5ltBdhnUy9LODxd2hux7W6aGfAbYbYLozzHCG+51hkTPU9YB9ekD3HvBQD3i6ByzvASt6wLoe8H4P6P"
    b"0LnPkLLP0FTnCBLS7wkyt0cYOlbnBCf9jSH4b/Cl0GwIEDYO0A2DQQ3h0I/QfB9sFQPQTGDoGcO8xxhy4eMHIoDB8GS8fA8HHQ/3cY"
    b"OxFyk6DHJHhiMnT3huOmw9+nw6nTod90+HkWZH2h1hdm+cI2X2jwg25+0NMPVvlB9znQ4g/Y/gcsnQcnzIct82H4AhgbDLkQmBMCXU"
    b"JhWyj0Xgz9F8OOxdA+EkZHwqxI+D0SMkugegn0XALZ5TBrOSxcDg0roOcK6B4DvWPglhjYEQOjV8KslfD4Sti+EqpXwZzVsDEWfl4D"
    b"jdbCmLUwcS0E6yC7Dmatg4Xr4PF10BAHi+PguThYFQdvx0H3eFiaAPPWQ6dE6JoIByZBryRYmgRrk2BjEmxLgupk6JMMM5NhXjJ8nQ"
    b"w/J0OjFOiaAsNTYEwKLEuB6akwfCN8vhHGpcHvaTA2Haamw8x0aLkJum6CBzfBkk3QZTMcuBl6bYalm2HtZjghA0ZmwJYM+DoDGm2B"
    b"MVtg4ha4ZQss3QlbsqAuG37MhrF7oEse9CyE7vth3X5YXgQriuCTIlj7FwTFML0Y2hyBxUdg7UnYeBL6nIIBp2DkKfj5FHQqgTElcO"
    b"ppmH4a2pyBqedh3nloeQG6X4BlF+DzC3DgRTjqIvS6CKMvQvcyWFcG/cphezl0rYT2NdBQCz1rYVUtvF0Lva/BxGtwyzVYdw3evwaf"
    b"X4Md16D2OvS7DqOvw8Lr8Pt1yNyA6hvQ7Qbk6mDt39DnJoy8CWNuwcRbkL0Ntbeh/W2YfhsW3oY29dBQD93qoWc9rKqHJQ3Q7w7MbI"
    b"ROTdC1CR5sgiVNsO0unHAP+tyDmfdgyz1odB/G3Ic592HJ/f+7RI1phh3NMLgFMo9g5iOY9/9TTZaPodNjmPMYljyGZY/hwFY4qhWW"
    b"tsLGVtjWCie0wcg22NIGP7fBmCcw8Qnc8gSWvoYtb+DzdzD2PYzsgEs74IYOuLEDbu+ALh+g8BF6foHuX2HdV7jpG3zyDQKI0iGyQa"
    b"gYoVpj1GiMfBgUwKBIBn1mkKsJijFBXwiabIZSzVCeGbKkaBxFZRQN5NAoDnlxaIIKtaiQuzmqM0d+GtSuQa5atE9E9pbIYIU8rVCV"
    b"Fbpthbx1aIsO1enQfR16rkMdOuRnjaKt0XdrxNggtQ3ibBEro1oZ+dihSDsUY48S7RHrgLQOyN4BDXRA6Q6o0AHZKMigIDcFeSrIR0"
    b"FVCvJzQpndkFN35NodHeyOSrqjNj36rkcTDMjHgFINqMWAjJyRpTOKcUY5zuigMwI9UKIL6nBBwT0R0wtl9kJ5vRDXG1n2Rk69UU5v"
    b"VNIblfVGA13RKFdU6ooaXVGbK5rQB0X2QS190Oc+KKYvSuyLtvRFpYOQ5xA0cgiaNQTNHoIWDEHhQ9A9d+Q/FMV6Im44yhqN3Mcis3"
    b"Fo6jjkNw6xk5B2EsqahBonIcNk5DYZeU5GVZPRySnogDcq9UYTpqOW6Sh8Bor1RZwfyvFDLnNQ2xx0zx95z0f+81HHfBS9AKUvQN8X"
    b"ICYAqQNQbAByCURsCMoKQYUhyBCKPEORexjyDkPhYagjDIFwFB2O0sNRVjhqD0fqCGQTgXIWocbF6HMkMlqCYpagxCUIRCE2CmVFoc"
    b"IodDwKlUYhw1JUvBSdW4qqlqLbS1HLUuQejfKWI6cVyHUFGhiDvGJQaQyqjUGNMagtBvmsRJkr0euV6PNKZLQKha9CMatQ8GqUvhpt"
    b"WYOer0Fxa9H3tSh2HUpdhzLXIcs45BqHDsahkjjkEo8GxiOveFQaj2rj0YQEFJmAWhLQ6wRktB7FrEeJ69GW9QgkotqNaEIa8klDr9"
    b"OQUToKT0db0tHxTYjdgh5sQbO3otitiNuGXLYj/yxUl4XuZ6HgbBSXjdqzkXoXct2DXPYir71oQh6KzEMteeh1Hvqch4zykXs+8s9H"
    b"dfmoIx/5FaC4AlS7HzFFyKcIZRah10XI6QCKOYDSD6Liv9Dtv1BqMbI8gg4eQQOPouijqPQoajmGwo+jLceR50nkfwqFn0Ixp1DHKc"
    b"SWoLgSlF6CskqQ+jSyOY24M8jlLPI6i/wuoNILqO0Cir2IXl9Eny8i/1IUXopiSlFiKdpSiu6XIvYS0l5CwZdQ+iWUdQkVXkLHLyHD"
    b"ZeR2GcVeRqmXUd5lZHkFuV5BB6+gsivoeBlqL0PqcsRVINcKlFOBDlagkgpUVoHsK9HASjSqEmVVotJKVFuJGitRWyUyVCGfKhRQhV"
    b"qq0Osq9LkKGV1F7leR/1VUdxX5VaO4anSuBlXVIPdaNK4Wedci/1p0vxY9r0Vt11D7NaS+jnyuo9fXEXcDud5A3jcQqENsHUqvQ1l1"
    b"yOZvlHMTgVvI/hYqvYUMt5HbbZR3GxXfRuduo6rb6PZtZFmPxtUj73p0sB7V1aP79eh5PeqoR8ENKLoBlTag2gbU1oC+NyDmDrK5gy"
    b"LvoNd3kGUjcmpE4Y1oSyPKaUQHG1FJIyprRKAJ1TYjpgVNaEE+LailBX1uQTGPUOIjVNWKwtvQljZ0/wnKfIpuP0XcM2T5DOU8QyXP"
    b"0MDnaNRz9PoFmvcK+bxGAa+R+xtU9wb5/YPYDjSqA2V1IMMHFPABnfuAPn9A7h/RuI+o7iN6/hGlf0LHP6GSL6jxK1J/QwHfUN439P"
    b"kbSvyOyr4j8B9i/0Pp/6HC/9DrH+jzDzTuJzoHcRXEdQjfR/g5wh0IB2McjXEtxo0Ytxjhz0Y4vBNO7IQNDA5n8BYGAxPMmmCtCbY3"
    b"wTam2NMUWxLsRHAOwQcJdmHxQBbXm+GBFI+ieAKHfTgcwOFIDr/m8GcOg66Y7Yq1XbF9VxzdFX/vim14bOCxG489eRzLY06NndQ4R4"
    b"1L1NigwakanKnBnIBdBXxfwAO1eJQWl2pxmxa7WWAfCxxggc9Z4BYLbCTicSL2FnGdiO+L+LmIgyUcLeFIS1xsiW9bYncrPM4Ke1th"
    b"fyvsp8NxOtyuw991mLHGamv82RpzNtjSBjvZYFcbHGODgS1mbXG6Lc6yxTYyPmiHWXustcfp9vi4PfZxwOcccJUDdlewv4JLFHxfwc"
    b"8VPNAR+zniOEfc6Ii/O2LGCU9wwj5OOMAJxzrhVCec6YTznPA5J/zaCXPdsGs3HN4Nx3TDid1wTjd8sBsu6YbLumHQHZe64JaeOLwX"
    b"zuyHndywqxvOccMlbtilP/bqj9v6Y/+BuHQgthqM/Qfj54Nxx2DsNwRHD8HtQ7DaHTPDsHY49hqOC4fjtuHYbQSOHIGrRmD3kdhvFI"
    b"4bhb+Pxcw4nDoOZ47DOePxwfG4ZDwuG4/Bb9j+N5z+Gz7+Gy7+Hd/+HedNwsWT8LlJ2HUydp+Mx03GZZNx3WTs5YWDvXCpF26Zgo2m"
    b"Yu/p+Pl0HD0DMzOx50zM+eAcH1zmg11m4bZZ2MUPe/nhUj/c5ocnzME+c3DAHBw5B3v/gTv+wOxcrJ2LGX9s8Mdu/niCP471x9w87D"
    b"QP58zDJfPw9/mYWYBTF+DMBTgnAB8MwCUBuCwAaxdil4V44EI8aiH2WoiPL8SlC3HbQjwhEPsE4oBAHBmIqwJxSyA2CsLuQdg/CNcF"
    b"Yb9gHBeMP4fgxFB8PxQ/D8V+YTguDDeG4fYwrA7HkeE4NhynhuPMcJwXjrkI7BqBEyNwTgQ+GIFLInBZBNYuwvaLcOEifHwRtlmM3R"
    b"Zjz8XYNRKXROJRS3DWEly4BNtEYc8onBmFi6Pw7SjsuhS7L8XjlmLvpdh/Ka5bijuW4lHR2C8aB0fj6GgcF40bo3F7NFYvw5HLcMsy"
    b"/HkZNlqOueXYdTn2Xo7Dl+Mty3HOcnxwOS5ZjsuWY7AC167BzFrssxYHrMWRa/HrtdhoHXZah2PW4cR1uDAO28Tj2/E4MxHfTsROSd"
    b"g1Cfsn4YNJuCQJlyXhgcl4VDKuTcZGqTg8Ffun4fA0HJOGn6fhjjTMpuPgdByXjtPT8fd0zGzC6k04dhPmNmOXbdhrGy7dhtu24Qnb"
    b"ceR23LIdG2XicZnYOxP7Z+LwTPw8E3dk4uA/cfSf2HMHjt2By3bi71mYycap2TgzG1vuwk678MFduGQXZndj+904azcu3I2P78a1u3"
    b"FADj6Xg6tysH8u9tuDz+3FVXvxuDzsnYfv5+HneTg4H0fn49p83JiPUwvw6wL8ueD/cXDuYTH0//+fmffUzDazzWyztdvutrtN2261"
    b"RdGtHKKIihA6OSXnUpSQUBRFUYqK0K2kE0JIio1UOiNKOirkHOrmTtwOv8/3d12P63m9ns+/X3+9ruv5AmgBMCsA8QUgrQCkFAL7cy"
    b"D0PEg7D6ALQHEBpFwAJReAvAg4F4HiIiC5CMwugqKLoOYimHIJuF4CnpdA7CXQfAl4XAb+V8DQFYBfBfQ1ILkGIq+B+Gsg+xoougbK"
    b"rgGoBChKwJQSkFICSkpAZQloLgEdJcDyOrC/DpZdB4nXQe510H8dSEqBbSlwLwW+paCoFNSUgpZS8LUUWJYBTRmoLwOO5cC9HEy5CV"
    b"xvgoiboPImGLgJhm4Cj1tg6y2QcQsM3gKjtwCtAe4a4KsBoRqQpgE9GvBWA6ZUgOAKEFEBMitAYQUYvQ2gSiCsBJmVoLAS/KwE+F1g"
    b"eRdE3wW5d0HxXaC5C+rvAroK2FYB9ypQVAXKqkBLFeipAm+rgLAaKKrBlGrgWg0Kq0FJNaisBgPVwL4GONeAjBpQcw+41gLPWlBZCw"
    b"ZqwbI6sLUOaOpAfR0YrAOjdQCtB471YE09CK0HkfUgrR601IOv9YBsAMIGoGgAwQ0gogGkNIDMBlDSADoawFAD+NkA8EbAbwT2jcC5"
    b"EWxtBNGNILERZDSC3EZQ3AjqG0FbIxhsBHQTkDQBsyZg2wQcm8CaJhDaBCKbQHwTSGsCLU2gpwm8bQLZzeBMM8hvBpPvA8/7wOc+eH"
    b"QftN8Hw/fBP/fB8lYQ3ApCW8GOVhDVCva1grhWsL8VpLSC1FZwshVktoKsVnCuFZxvBVdbwZ1W8LMV2LaBE23AsgtUdoGGLmDTDdy7"
    b"gUc3WNwNervBqx7wugd87weRz0H0c5DwHJAvAP0CNLwE/u/A4Dvw/R2IfA+i34OE98D5A5AMAfkQMB8CxUOgeRi0DIPOYeD8D3D5B3"
    b"z/B/SMgP4R8G4E5H4D0ChIHAUnRoHlb2D9G0z8DTS/QeVv0PAbePwBvX9AtjZ6Thu1xFBrDJ2IoRoMXcZF/bloIBcd5KJDXDRBFy3R"
    b"RWMoVMJHlXy0nI9O0Ucd9VE3fTRCiu6SosNS9B8p2ilDgxRosAINUaDhCnSHAo1VoAcUaLoC/VuBnlagRQr0iQK1NUWLTNEyU5RWoo"
    b"wShcaieWNRzVjUYwK6dBK6bBK6YhK6bhIaOAl9Pgl9OQn9PAn9PgndPBlNmIz+noz+mYwSU1CDKajcATV2QFkH1MQB1ZqJ/ueK/nRF"
    b"/7ii2m4oxw2lZ6O82ajebJSZjcIL0cM+aLIPmuKDHvFBU33QUz5opg+a5YPm+6DnfFCpL6r2RS/7old80Tu+aK0v6rQYnb4YhfxR4I"
    b"+ar0XfbEL3hqCxIeiBEFS8GRWEodu3ofHb0B/bUH44KghHx4Wj9uHo5HDUIRydF44uCEcXhqPLwtHDEejJCHRCJNoaiQ5Gop8j0a+R"
    b"6PdI9EckSkWhnlGoVxQaG4Xm7ka/7UUP7EN1YlFBLFpzBBUdRc8fRQeOorNSUZdU1C0VnZ2KtqeiaBo6koZ+T0N/pKGCY2hBFnouCz"
    b"2fha7JRmPPoO/OoO/PoNhZlHMW1TmLkmdR27No2mX0+WX0xWVUUYzuLEZVpah5KWpRimaVoltvoD030Jrb6IM7qOwuanwXZe+iAVWo"
    b"qA41rkPZOnRGHepch7rUocvrUL86tOYBWvcAjWhD09vQY21oZhua3YaebUPPt6FFbejlNrSqDbV8gh5+ggY/RQ/1oTGv0ZTvaOp3VP"
    b"Mddf+B6mJaRZjWZUxrGa71CNcqorTchFr+Qq0AoVaQUKvHV6vPVyt4sVbIYq1ti7Xu+WvNDtRaFqi1IlBrZaDWukCtwECtDYFa98K1"
    b"asO15h3Q6jyl1XVKazBT63OmVkaO1qkcLf/zWqvPa3ne1Aq8qbXhppagSqv6h5Y3ob2e0A4gtIMIbVpPm9HTHp2q/d9UbXqmNjNTO2"
    b"2m9vGZ2l1ztHvmaPfN0Z7krd1/WDsqWft3pnZvrvbGi9qvb2jva9R+2a495Y22w0/tWT+1nTnYKIVNNcJ6jbBnRthUR4zrgmkdwtIP"
    b"YVkZ2KMM7HEGNuUE5nACczyB3TuBPTmBDZzA3pzA1mVhEVlYVBYWl4Xtz8KSs7CULCw1C8vMwrKysHNZ2Pks7E4W1pCFDWdhf2VjYd"
    b"lYTDa2PxvLyMayz2AlOdiNHMw4H/PNx67kY6X52M18rP5/tgB7XoS9LsJGi7D4ixh8CdO+hPkWY97XsefXsdfXsdHr2OZSLLwUiy/F"
    b"7MuwvDIsvwzjaTAzDZavwQIqsLsVWG0F1lGBParC2quwt1XYSDUWU4Ptr8EyajDrWqy+ATNuxJSNmH0jdqURq2/EZjVhyAPsyGPs2G"
    b"Os8DFm34pdacXutWIBnVh8J/a8E3vdiW3uwsK7sPgujNePnenH8vuxsn5swnPM9TnGeY9x32O677Gg99i799jxD9iBQSx5CMsYwjKH"
    b"sKwh7MwQdm4IOz+EFQ1h14ewO0NY5RBWPYRpDWPGwxg7jFkNY2OGsbnDWNowdmwYKx3GyoYx138wo29Y3Tfs0Q+s9wf27Rd24Df26z"
    b"cm+IONauFztfF4bbxXG4/D8EIM18dxAY4LcVyM439xcHsOPpmD++jgN7h4EoXjfHw7H4/g47v4uJk+rjLAzQxwtQE+xgB3/R8CfI4A"
    b"95HgSSZ4oQleb4KrFfg9BV6nwOsVeJMC9zPFBy3wzxa4UI0XqnGXcXjZRLx3Ev5sEj4wGX8zGXebgic44Uec8KNOeI4TXuiEX3DCf8"
    b"/E/Wfh5q64pSvu64pfdsWvuOJXXXGlG+7vhse64Rtn45tm4x6L8AVLcT0/XOKHS/1wMz88yw8/44fn+OHX/fAyP3ziCnzmCrx5Bd6x"
    b"Ah/0xz/645/88c/++LSNuNNGfPpG3Gsj7rsR/7kJ/7UJ/70J/7MJ99uFB+zC+3bhz3fhL3bh73bhH3bhg7vwj7vwT7vwf3fho7vwXZ"
    b"F4XCTOjcJ1o/DmffjDffiCRFyWhMuTcJMk/MdhnJ+KC1JxRSrunIq7pOJLU/HlqbhfKp6ehh9Lw3uycCgb18rGtbNxOhtnsnHTbNw8"
    b"G7fIxt2ycfkZ3DwHb8nB08/j46/ixfdw41qcrcXLa/GZdXhlK+7Qhk9twz3a8Oxu3G0A9x/AAwbwoAH8yyt823s8/T3uPozPH8bLf+"
    b"LXDTilBpznAs4LAeeilHNJylms4CxRcIJNOSGmnJu2nEe2nE5bTpctp3E9p3M9p2s952YU524cpyqOUxPH6YzjdMVxjidy1pZzAss5"
    b"G8o5MXc4e+9wtCo52pWcubWcebUc76ecgKecoKec7g7OfB2d2UodD6XOGrVOs73OwDSdN9N0ohx1NMt0HFbpbNyhYxilE5Si05SpM+"
    b"WaTtc1nfd3dSbX6GQQhIgh9rsR+bOJ02uIq2uImjVE3RrCdi0xcS2xci2xai3RsZboXEv0riXWBREbg4jQIGJvEBEXROwPIlKCiNQg"
    b"IjOIyAoi8oOIc0HE+SDiahDREEQMBREjQcSvIMIomDAPJqKDCXojkb6ROLaRuLuJkIcRyjDCKowoDiNKw4i5W4iaLUTdFmLjVmJ4K9"
    b"EfQUTtIKCdhPZOgruTEOwk5sUQ3jFEfwzxOob4GENs2kuE7iWi9hJXYgk6njCIJ4ziifx44lw8UZlANCQQ9xOIBQeJB4eJlsNE72Hi"
    b"UzIxkkxEpxD7U4ikFMLoCDHmKCE/RpgfI6yOEcXHiNJjRMUxYtZxwu040XmcGMogUk4Tx04TVllEcRZRmkVUZBHV2cS8PGJ5HtGfR7"
    b"zOIz7mEaH5xI58gi4iDIoIoyIiu4iYcJFwuEhwSgmylKBKiTWlhNsNYs4NYu4NIrCMCNQQezVEnIbYryFSNESqhsjUEFka4oyGyNcQ"
    b"VzXEdQ1RqiEqNUS1hvioIUQVhH0FMbmCmFpBOFUQ3reJc7cJi2riYjVxs5qYXUPU1BDP7xEHa4nUWqK3gdBpIjY3E1HNRG4z0dxMrH"
    b"tM9D4m3j0mPj4mPj0mNrYSCa3EwVbiXBtxvo3QPCEqnhC3nxCiTsK5m0jqJvJ6iPs9xLs+4n0fof2cSHpOHH5ONL4kLN4QN98Qg28J"
    b"rXfE8nfEo/fEuc/E+c+E0RBRPkQ0DBHrRoid34iob8Tub4TeKDHpN9GoTe7FyDiM3I+R73HyO4e00iXH6JJLdMn7uuRzXfKFLjmoS3"
    b"7WJdMp8ipNzuSTs/jkXD7pwScX8cnFfDKQT27gkwl88oQB+ZeU/GRKjipJ2oJkLMjrFmSHmuxWkx6W5AJLcpElGW9FHrIiz48n59mS"
    b"Fn+R9vbkZHuy2J68Zk96TSSjJpMeLuQiFzLO9f8+R7vOJ+fMJ4d9yJO+ZKwfecCPPOhHHvEjj/qRaX7k337kaT+y0I+84EeW+JH3/c"
    b"gnq8j2VWRaIHk8kPw3iPwRRELB5P5g8lAwmRlMbt9IHt5Imm8iueGkMJzcuJeM2EsePkKmHiFPHCFPHyHzjpD5R8jzR8gLR8gxR8nJ"
    b"R8nyo2TtUdI3lVyaSnZmk13ZZMll8sZlsvwyef8y+eAy+fgy2XGZ7L5M2hWTi2+RsytI7wryfiV5rpZ83U02vCBnviRnvSQDXpJBL8"
    b"mod2T0O3LfOxK8J1XvyTKIOwxzv8PcHzA3DuVuxbjbMW4Sxj2McW10uV663B96XG0Zd6aKe3QyN30y99hkbosTt9WJ2+vEfebEDZ/O"
    b"HVjI/b6Q+2Mhd6kvN8mXe9iX67WCa+zPpRK54kRuWSL3ViK35Si39Sh3USq3JId7I4dbm8PtyOF253C9i7ljrnBntnNntXOTeriHe7"
    b"jCj9y337jNqO6olu4GQteQq+szQ3f5DN2oaN1zybqZ2brN+bqjBbox13RzSnRVfbouEuqbEXXGmjprTeVbU+3WlIMNNc2GcrSh1thQ"
    b"nTZUtw3Va0P9a0PF21GpdtQpOyrLjiqyo17ZUa/tKIE9ZWhPiewpE3tqsj3lYE9NtaeS7anyidTqSdTkqdTLqdSWaRQzkxozixo/i1"
    b"rkQu2bS42fT1XPp+54UD4LqVZParUXJVhMpS6lTJZR6/yp6pXUltXUh9VU6hqqegO1KIhiwqizYdSMCGr1DmpqDMXbSwXGUjviqZ3x"
    b"VFw8tT+eio+nrsdTpfHUvXjqSzxlkkCNS6AWJFALEyjPBMo7gTqXQNUlUE0J1P0E6kMCZXCQEhykZiRR+5KoriQq6TDllEzNSaaCkq"
    b"lnyZRDCrU4hVqSQm1Koe6nUH5p1PR0au8xSnKc2nCcKsigAk9TG05TTBZlmE2JsilpLvUgj/qUT+0oonYWUZyLlM5F6tpF6vQValMJ"
    b"ZXqdeqmhRBVU1B2KW0lZ3aXmVlFR1dTuamrOY+pgK5X8hKruoFZ3Ums7qQOd1MFO6lAnldZJHeukjndSOZ3UhU7qYid1rZO620lVdV"
    b"L3O6kHnVRLJ/Wok3rcSTn1U5v7qe/91I9+as9z6t8X1NgBavUAlfWKEr+hjr+hbr2hJr+liA9U9RA1f4Sy+UaN+0a5faNmf6PU3ymT"
    b"X9T/P8/Q5wB9HtCfUfqcNh3EpZMZ+ixDm/NpCxH9QUQrTOlOU7rblH5jTqdb0Nct6FILusyCxtS0SE1bq+mpanqamnZT08vVtJ+aLl"
    b"DTzWq6S00/taKf2tCf7ej/7GiZPW06kVZOpN0m0rMn0qoptGoq7TKNfjqNxpxowXRaNZ2um0HXudPb59EH5tEF82mXJfS3pbRgOV3n"
    b"Rz/1o72C6bJd9L1dtCKSto6kvSNpn0jaP5IOiqTPRdKtkfS3SPrRbnpONL1yL71vL524j94dT89PoIsT6KsJdFcC3ZdA2xyiD6TRp3"
    b"LoP5foQ5dpUTEtLqb7NDRVQZc307ea6bvNdFUzXdtM1zXT3c10TzPd20w/a6bP3ac/36eH79PbW+mBVtqojZa20Q5tdF4XfaWLVnXT"
    b"7t20+Vv6+2f617900ghdC/HOGPHKjXg3jXh3jXhVRrwaI163Ea/HiNdrxHtmxMOkPH8p77OUZ6fgeSp4TxW8DgWvS8EzMeVp1DwvS5"
    b"63Jc9lHE/wF89lMu/lFN78abx3PjxxII/YxHu8ide6iecSwnML4fmH8IJCeCUhvNYQ3tMQXvA2XtQ2Xvo2Xkw470g4z3g7L2YnjxPJ"
    b"s4rkDe7hnY3lxSTwHh3krTzEi0nknUniNSXzdh3hzUjlPc/gwSd52FnemULe2ULe3XM8/WJe2R1ezR1e7x1e3x2eupI3oZJ3+x7vWS"
    b"0vo4734Tnv1Ete7QDv1lfec1zvBa73jNbro/WMhXpqpZ7NWL1d7np9K/WCV+m1r9fbF6A3EqC3JFSvYouezUG9ybl62T/1cn7q5f/U"
    b"a/ypN+WX3tRfeo6/9Hx/6XX80uv6pdf7S+/dL739gEkHzBnAnAfMAGDeAEYHZViUUaDMGJSxRpl8lClFmSqUmaXDtOsw33SY6QTzlm"
    b"DyucwxHmOsxyj1mNL/qZAJN2SUYqZWzngbMwtZ5pgJIzBl9qsYAzOm1pyZbcGss2RKrZh1Y5nSCUy7HRPuwGhPZWqdGe+ZjM9chp7H"
    b"yBYwmzyZTE8my5M548lUejLVnozIixF7MVIvhvViFF7MGC/G2Ytx8WLcvJglXkyhF9PoxTR7MV1ezFwfJt+XSV7M7FvC+Cxl7i5lxM"
    b"sYv2WM3ipGuoqJXMUIVzPi1YzdesYiiCGDGSqYEQYz4mDGbyOj2coERzAhEUxEBLMrgmncwfTsZPzimaZ4RpLM3ExmnqUzNqeZhCzm"
    b"+xmmK5eJyWOK8pjKPKY6j7mXx/zOY6T5jGk+o8xnVPnMmHzGJp8Zn8945jPe+cyyfGZFPnMwnzmTz5wvYDafY2YVMf1FzMsiZtdFZv"
    b"dFJvUiE3qJERQzK4sZ5AozcJVZUMJMKGXuljObbzFHNExZFXOrinGtZuZUM051DK+RKXzIXHjI+D5ilj5iDvYw53uZxmfMzn5GOcy4"
    b"DTNzhpmEEeboCJM2wmSPMDkjzNkR5tIIUzLC3BhhmkeYhyNMywjzaIR5PMIU/GTsfjFhvxkM4t9E+dZa/PFa/Cla/GlafD8OfzuPf1"
    b"yPP53hu/D5q/j89fr8b1J+gZxfJee/MOZXmvPtxvPf2PKxCXyVHX+6Hf+gC7/EhX/DhV/uwq9x4de58Ltc+D0u/F4X/jMXvp8rf9iV"
    b"T8/nM/P5JvP52+bzj83nc7z4Vl78cd786d7810v5+9fyX2/me4Xx83by72XwH2fwHU7wZ5/gLzzB9zzB9znB33CCX/W/JIu/KYu/LZ"
    b"t/IZt/I5v/5Sx/cx7fMp8/Jp9vk8+fkM+vzee7lPFN7vG7mvjhzfyVnfzVnfwvnfz9XfzxA/yyd/xx7/mz3/PnvOfPe89f+Z6/7j1/"
    b"w3v+/ff89+/5OoP8mx/5h4f4G4b5F4b5l4b5R77w877xr3zj6/7k+/3mW/zhz4b0N8D6IqBPYPqNXP33uvoujP4Fff2bJvpdCv1uhf"
    b"5uC/2jk/TTJukfm6R/c5L+rUn6tZP0uybp90zS752k/2ySvmiyvv9k/eHJ+vR0fWa6/rHp+qyrfrCbfoib/phF+qmr9aWb9DmH9E8c"
    b"0n92SL/vkP7CRP3Qk/phJ/Vv/60vuqR/s1I/575+f5v+yzb98h79nh79vh79hi/6raP6O4UGw5YGMVYGfVYGG8cYGPxl8NTHYFKoQX"
    b"a9wZl6g/x6g8Z6gykNBg4NBo4NBr4NBh0NBp0NBr0NBu8aDOIeGqQ/NDjz0ODcQ4OBhwZvHhpwWgyMWwwULQZWLQbWLQZ5LQalLQZV"
    b"LQYz2w2etBt8azdwemrQ+9Qgr9MgvdfA+JmB6TOD688Mtr0yMH1j4PXeYOC9wb1BA6+PBgs+GaR/Noj7YqD/1eDevwZuIwZPvhlc/2"
    b"6w9j+D64jgCRBs4wi0dAT3aIEXT0CLBDIjQaZckCUXnJELyuSCSrmgWi4QGQvExgKpscDYWKAwFjgbC1yMBW7GgiXGgjxjQaGxoMFY"
    b"0Gws6DIWzDUR5CkEPirBXZVAbCbwMxPMtRLwxgiMxgg2jhFEjhHsGSMQjhWIxwrM7QSkvYCyFwjtBWJ7wfKJAo2jINhZEOIsiHAW7H"
    b"IWNMwU9MwSWHkIjDwFyz0F9Z6CJk+BZKmgd6VgeYAgIUjwfaOgaLOgcrOgerPg3maBaZhAGSZQhQmswgQ2YYLxYQLPMIF3mGBZmGBF"
    b"mGBmhKA/QvAyQrBrhyBqhyB1hyB0p0AQKXDaLRjYLVgQLfjrsKDssODWYYFrsmBOsqDwlODCKcGTTIHv34Klfws8LggWXRD8dVWgrB"
    b"C4VQjmVAgSqgRHqgRpVYLsKkFOleBsleBSlaCkSnCjStBcJXhYJWipEjyqEmxuFGxuEVg/Eox/JJjySDDtkWD5E4FTn2Blv+DuoOD5"
    b"R0HlvwInIDzICEsY4Q1GWM4IaxhhHSPsZIQ9jLCXET5jhMv5wmG+kBYLGbHQRCzcJhZyjIVWxsLprDDORvjKQeg1VZg3S8hdLhQtF9"
    b"5bI3y8RuiwVjh7rXDBWqHnWqHPWmHgWmHVWmHSBqFRkHB2kHBTkHBbsPBCsPBGsNAyTDgmTGgTJvwrTHgvTFiwRTj5sHBbhlArSxiX"
    b"Lyy7LhxXKpxdKpxTKpxXKlxZKlxXKgwsFd4vFSZphBsqhBcqhBcrhEfuCP+qFuZVC69UC3XrhaLHwqgRYZq24TFtw5vahre0DWu1DT"
    b"u1DXu0DXu1DZ9pG4owQ3/McBgzpHUNGV3DdF1Dlm/oxDcM1jcM0TeUTjLk+Bie8DF85mPY52MYus4wbJ1heaJhzgnD/mzD8kLDnkLD"
    b"vkLDhjuGOwYMY74b9n033PjD0AAWpcOiTlw0cYooO010Jk2UnyZqTxNNSRc5pIsc00Vr0kUd6aLOdFFvuujfdFH8KVHKKdGpU6LMU6"
    b"KiU6JXp0SvT4n4mSLDTJEoUyTPFNlnihwyRVMzRTGZouy/Rf6nRfY5ov4cUehZEX1ONOa8yPq8yOOCKP2ySFEsir4isr4mqrwmulIi"
    b"aikT+ZeLcitEKXdE8kpR5T1RaJ3obZ0opV5U+UDk8VBEt4uy20WOPSL/XhHvtSjwrWjHoChuULR/UBQ/KLo+KCodFN0bFMk/isZ9FC"
    b"34KFr4UeT5UeT9UXTuo6juo6j+o+j+R9GHjyKDTyLBJ5HjsGjOF1HAF9Hir6IlX0XTv4v2/hBJ/hNt+E8UiIg3IGIaiA1RsQgV76DF"
    b"O2kxhyfW4YmLeWJTQ3G/XHzQTpw8UbzWQRzrID7oID7kIE5zEB9zEB93EOc4iC86iK85iO86iKscxPcdxA8cxC0O4kcO4scOYidn8W"
    b"Zn8Xdn8Q9ncehMceRM8b+zxGNdxUtmi9/PFqfNEZfNEbsvEdssFY9bKnZbKp69VGy2XHxkvfjoevG59eLz68WDAeJzG8QBm8XmEWKL"
    b"nWLz3WKL3eLzu8Vvd4s3xIkVCeLOBHF3gjj9sPj6YXHpYbEoWWydLJ6aLJ6WLHZLFi9PFvsli3OTxc3J4q5kcVu6ePCU2PRvsfJvsd"
    b"vf4tl/ixXZYjRPrMgXx14V514Tt1WJvVrE3A6xqEPc9Uxc1ie+1yf+0SdW9Iut+8Xe/WKffrF/vzigX3yuX9zaL/7WL370QrzytTj6"
    b"tTjxjdj9o7j4o/jqR3HXR3HPR7HNZ7HdZ/EBRPJTT0KLJKSxpNxacstactdaUmUtqbWW1FlLOqwlPdaSXmvJM2vJORvJsI1kq51kwE"
    b"5iZC+R2kvypkquTJW4T5N8XySpXSM5EyMpj5HcjJHcjZFUxUhqYiQdMZKeGElvjORZjMR/r2Rwr8QzXtIRL+mKl5gkSDTJkpZkiVeK"
    b"xDtF8u6W5PFjSetjiXOrxK1V4t8qCWiVlLRKWlslba2S4E5JVKckvVMS0yXh9Eus+iXu/ZLBl5LetxIUMyozMaoxMeo1MeozMXpmYZ"
    b"ShNlo23qjM1+h5sNGzrUZ9W42MI41sUo0iio367hkF1xq1NxmNNBstaTOyx6W//aWOK6WHV0pPrpRarJK+WCNNXy89s14qCpCKA6TS"
    b"AKlbgLQ2QNoVIN0fKM3fII3fKNXbJPXZJF29STqySYqHSMeFSPeHSNtDpSObpaXbpGXbpLe2ScPjpNr7pW8Tpe1HpOuOSqfkSLtzpO"
    b"HnpLpXpJZXpL+vSA9flZ68Ko0qk6aXSU+WSc+USY3LpWy51LZc6lYuXV4uXV8u7S6X7r8pzb8lzdFIVXek0+5IF1RKT1dLne9Jt9dK"
    b"Y2qlPbXSvlqprE4KN0m7mqUL70s33JfyWqR+rdL57dIlXdLHXdLNPVKqV9rYJ735UvrwpXT9Kyn8WqoalC4ZlN4dlL7+RxrzRVrwXX"
    b"oSkukiMiUim4rIjuKyB7jsNS77jcvWcmS1HFkdR9bLkT3jyC7pyNbRMhOebBNP9oQn+82XndSXTTCQuRjI1hnI8hWyS6YypVLmbSk7"
    b"ZiNTjpONGS+buki221N22FN20lNm4SX74S276Sur9pXNXiqbs1QWt1S2aZls/zLZuJWy9tWyf9bLygJktwJk6YGyY4Gy44Ey/yDZqi"
    b"AZGywbDZb5hMpGQmV/QmW1W2T622V3tst27pQ9iZLt2S17EC3T3Sdjk2TjDsseHpZtT5Ulp8v25MnERbLAItmGItnKqzLvclnwTVnI"
    b"TdlpjWx9l+xAt0zQI7vUI/v0TKbdJ0P7ZVi/TNgvW/VStndAlvNKtn9QVvdZ5jMkY7/IxnyRuXyV9f6U9f2Unfslu/9LNvxLtgGVb9"
    b"aSa6zld6zl613kCXPlh+bK2+fKe+fK++bKq+fJX/vJP/nJL66VT9ogf75R/uy0vO+03DBL7p0lX5knZ4vkYx7L49/JNw/KfT7JNw3L"
    b"/f6VE9/kp7/JuT/kqh/yib/kWYjxeS3jExzjpaRxjL6xSGx819x4gYVxgb3xPUfjMBfj13OMVy03rjxuHHrCeMsJ41lXjAO6jWWvjM"
    b"l3xokfjQeN2C+W7CkrtteKZcaw6jHsHhu2aDwrs2XVtuw4W3a8Letpy3rbsmdt2VxbtsCWrbNlD/zFFkxgZ0xiQ/7HZHbzZDZsMvt0"
    b"CvvNgXVzZFsdWeDErnZis5xYk+ns2Ons2uksNZt1nc2mzmYrZ7PjPdjPC9gv3uxlX3a+H9vqx15bx85Yz4oC2JVb2Ydb2RXbWOModk"
    b"4U+yWKfbubZfaw6j3snD1sQQwbGsvui2WLYllJHOsZx/rEsblxbEEcWx/HNsWxg3HsSBxrvZ8dv589sJ/t2M8WHGCnJbDVh1iXRPZi"
    b"Inspkf2cxLqnsG+OsF+OsIlH2YfpbHUG632S3XKSFZ5it59iJZnshVx2Rj67uoB9WsBGFrIjhWxfEXv5MvuwmH1azB67wTaXseM1rM"
    b"9tNvEO++guG1PNCu6xPg/YUw/ZkYcs08KqW9juFraulfVuZ33a2ap2tq2dfdrOCjrYpg52Uyc7tYd17GH7etjNvWxYLxvVy+7uZdN7"
    b"2eu9LP8Zm/iMTX7GPn3G/ulnf79g/3vDPv3IyoZZz3/Y4n/Yh/+w876wrV/YQz/YyT/ZGT/ZrN/s2D/spT/seMjEAzap5phsokz20S"
    b"aUzEQsM5kjM/GRmWSZmtxSmvQoTZ4pTUzGmIhtTW7YmpjYmyydaPJtokn3JBO76SZUmMnx7SZPt5v0bDfp227iH2FyYa/JnzITUG3y"
    b"rN6kr95E3GDS1WBy/KHJQ5FiVKT4T6Q4LlcYGSukxgoBq7jGKv6YK47bK07bK7LsFXvmKnw8FR2eCsFSRckGxY0NiqcbFNVBil3Biu"
    b"5gRXmY4maYYt8uxYd9iqF9ii/7FB8PKbhJir+TFMdPK7JzFT55ij8XFKaY6XnM1AM3dSBMZxOmmJ7pIj3TVqGp2tB0vdhUZGuqsDXd"
    b"VmB6/5Zpb6Wp1UvT/FHT4VHTX6OmSd9NeT9MDX+bNv42jfljmvDH9NAf07Q/psf/mJ74Y3rxj+nlP6Ytf0wf/TF9/Mf0+R/TzZCyHF"
    b"LGwco8RLkDUz7Blf9ylIZcpRFXKeUqzxkoJwqUHBPlCRMlpFY2jFOenaicMklp6KY0dVPauCnPzVeWeyhveShrPJR1HsoeD2Wvh9J8"
    b"gfLMAuWVhcoznkoHL+U2b+UJb2Wet/KKt9LUR3nXR7nSVzlruXLtcmXgWuXztcp/1ym/BylXblHq71QanlQOn1T+OqlMOqVsPaMEOU"
    b"oqR2mYo3TIUa7MUcblKPVzle/ylM6FSpdCpW+hcmuh8nih8n6h8t9C5ZPzyhMXlTMvKb9cUv51WTnhslJWrJSVK5M0yjyN8q8K5V93"
    b"lFG1yqxapX6d8lqdktuovN6oTG9SrrivjHqoHP9E6dWtHOpW6r9QXnuhfPVCefKd0uaDsv+DcviD8tcHJe+jMuCTMumz8vhnZes/yq"
    b"//KP2/KI98UcZ9VVb8p3zyn9IIUkkh1VZIZY2obBDVeETVg6h6EVUzUC3WUoXgqmFclaSjMqVUYynVNUq1lqe6LFHZGKliZKr/1KoQ"
    b"S5XRONXY8arc8aq+GaqNzqoSZ1Wns0p/pmrbHFXMHNWRcNXRcNXLJJVDuupGuirjlOrUKdWrHJXXWZX3WRU3T2XaoOLcV5k/UHU+VP"
    b"1uUR1+pLr0WFXRqvJ/oop6otr9RJXUrsprV83rUG3qVE3tUc3tVS3uVaW/UvW9Ujm8Vnm+VgW/Vmm+qF7KzJrGmvVNMNtoZ3bDzuyh"
    b"ndkrBzPTqWZabmakmxl/rtm7eWZJ3mb/7je7d8BsZbxZXrxZfrxZbLaZ8RmzmVVmz6vMFneaGfaauX02Cx0y0zMxbzA19zEzbzU377"
    b"Uw3znG/MAY84px5kYTzLOmmEsdzTfPNn80z/xqmPneLebzdpp/2mM+f5850Wfe9Mr80KD5nC/mX8QWTyUWfRKLESOLeNaiiLUIUlh8"
    b"sLPYZW8RNNPiv5kWjcEWn4It+jZa3NhkcWeLxfGtFte3WZyKsRAnW0xOsXhRYdF322LaHYu0GovV9ywSmiyONVlsu28Rft9C3Woxvd"
    b"ViaafFmk6LnD6Lqn4Lz9cWA68tBLjaBFePxdW7KbWYVvvQ6lW0+qy+eoqBOkSifiVRzzRS60nVSxTqlyr1Hgv1cWu1yka9aJy6Yopa"
    b"sFhtslg9drH66Qq17kq1z0p1xHp183p1yEb18Eb1k01qNEQ9f5s6bZe6O1r9e796dbx6X4IaO6gWnFdXX1V3X1X/c1X9+6o6okw9fF"
    b"s9v1a9+oH6bIv691M11q02+U+9CliuBpYZOpYaHctXlOUcQ0uxxHKPkeUiU8uKsZZj3S0nu1u6uFuucLd87WM51dfy+GLLy4stby22"
    b"bFlseXyT5f/27E6k5fwoy8l/W7r8beldaOlYbLnriuWBK5ZjP1lO/mTp8sly0SfLl18tP3+1xP61lP5rWQxZ/YKsmjhWS3WsVgus9g"
    b"mt/ptp9dcsq3uzrFQuVhdcrB66WBGuVvVzrOrcrf51t5oz10p/ntX2eVb75lktnW+1d4GViafVHU+rC95Wk32synytHvtabV9idXyp"
    b"lXiFld1Kq7qVVt1rrYhgqw9brLohCIeh7TAUDUPPYegTDEkQyA+DVmBQIAYFYdA2DArHoGgMSsSgDAzKxaATHKhMB2qgoPc0dNAAEg"
    b"qgDCtoiS00uAj6vAj64gkZekEiLyjaF4rxhRJ9oSRf6KQvlOsL5flCbb6Q9RIoYCk0uhSiV0DZKyBrfwhaDbWshfzXQUPrII8NEBkM"
    b"ZQZDlhshzUbIcRPkHwIFh0CHQ6H8UEiyGfLdDHlsgVK2QfJwqDgc2hgBJe6AJDuhop3QlF1Q5S6oPxIid0MBe6CWaCh6L0Tvg6xjIf"
    b"IAlHkAsoyHNPFQTwL08yAUfQiiE6FpSZB3EtScBC07DA0ehiKTocwUSHMEcjwKtRyF7NMgOh2qPAb1H4egE1DKCUh+EgrOhH5mQpLT"
    b"0JQsqDkLWpYNLciFFuZCq/Og+DzI4xzUfw6SnodCz0P+lyD3Ysi3GFpSDK0thlqKocfFkOIKlHgVsr0G1VyDWkoh/xvQ0A3I4xYkvw"
    b"053oH8K6GhSujkXaijGgqogUZroPh7UEotVFwH1ddBb+shRQO0owGKa4Cym6DKZsjjPtR/H/J9BL19BEU8hvBWiG6DrJ9A/HZotB2S"
    b"d0ItXdBQNxTdA9G9UHYv1PEMCuiDRvug+H5I+ByyfwG1vIT8B6A/AxDnFeT8Csp4BZm9hspeQ65voI430OhbKOU9JP8AvR2E8E9Qxi"
    b"eo7DMUMAyNDkOV36FTPyC7/6BoCObisAKHj+JwIQ5v5cC5HLiYA2s4sK0O7KgDu+vAxRT8lYb9efAQDw41gOVCuFgIWxvBlUawhxQe"
    b"MoGjFTBtCivM4RJz2NkCbrOA16jhr2o41hLmW8FTx8JeY+HgsXCoDQyNg1PGwfLxcPF4uMUWzp0A29rBNXawpz08YA9vnQijk+C0SX"
    b"D/FPirAxw7Fc6dBts6wjWOsKcTXOkEDzjB/dNhdAYMOcMec+D+ObB8Hrx5IZy9ELZeBId6wS2+8NBiOHoJTC+FC1fAGn/YfSXsuxLu"
    b"WQm/XQl/XQn/XAXjq+Ho1TAUAKcEwPJAuDgQ9g+CKzfBHiFwfwgcGgqnbIbfboFjt8LR2+DEbXDuNlgSDpuFw7bhcFE4XBYO14TD1t"
    b"vhKdth1+2wRwSs2QW7R8I9kXBwFPwzCo7eDSfuhuk9sGQPbLsHjt8DF+2Ba/bAATGwcB9sHwu7x8EtcfDXONh/Pxy8H47YD8fuh4sP"
    b"wI7xcE083BIP+yfAQwnw1oMwfQhOOwRDiTCZCCsS4eBEuCQRlifBlkmwcxIMJcMpybA8BS5OgR2PwC1HYP+jcMdReOgoHJAKR6fCdB"
    b"ocmgZD6bBHJrzkbzj0b1ieBdNn4eyzcGg+7H8eHjoPR1+A6SLY8SrcchX2vwYPXYOjS+DBG3B8GUyWw8JyWFEOZ5bDheWw5U3Y/ibs"
    b"r4Ftb8NFt+HmO3DHHXjgDuxRCQdUwlsr4f5KeLASHq2EI+/C8XfhtLtwShUcXQvTdXB2HWxdD3s0wFOa4JImuLkJXtYMDzbDa+7D5A"
    b"M49gFs+RCOfghnPIRzH8K2LXB2C1zWAte0wOQjePAxnNkGa57Aju2wezvs2w6vaYdb2uGv7XDEU9i1C+7oggO64dFuOL4HFvbCil44"
    b"pRcu7IVLeuGhXlj+DLZ/BpP9cGY/bPkc1jyH3V/APS/g4Jfwz5fwsgE4cQAeHIAlr+DQVzD0Gvb4CId+gumvcPZXOPQb7P8fPPQfHP"
    b"0TdgRIC0CGUCRaCyF1EKEOotBBUnSQTB1ETiCWBOJMIP5cpJlGOmhkGQ/ZykMGeQiqh0TqIfF6SJoeksIg0QKEFiLZQsTaEPEQIdFy"
    b"JEOOZBsjZcZIjTGCmyAZJoiZAilTIB2myKgScVQh7irEV4WsUSFlKqRchbSokK8qJMIMGbVEhGMQxRgkZQxSOAYpGYMMjUHkYxH7cU"
    b"j9OMR3PPJ2PBJhi+B/IWYTkNAJCGSHeExF+qcicickeyZiPQtpmYMMuSP0PMTRE/H1RHo8kbeeyFdPZMgLwb0RvjcS7Y1AS5GUpYh8"
    b"GeLvh1SuRDxWIf2rkNDVSMoaJCMAyQ1AJIGIWSBSFIiUBSI1gYjrBsRzA+IRhPwMRaI3I3QYIglDbMOQ+DCkKAypCUP4W5HcrYjtNq"
    b"RmG+IZjmzdjrhHIC0RyNcIZNwOxH8HErwDidiBxO5AKncg0B6E3IMo9iDyaMQyGnHeh7TtQ9bEIl9jkdg4hL8fsT2AhB5A5AlIZApS"
    b"loIIjyApRxDLo0hQOpJ9DIFOIpGZyNdMBPobyT2N0FlIWRZinY1UnkVC85DIPCQ+D+nJQ6B8hMxHhPmIIh8Jzkcy85HCfERegFgWIP"
    b"YFSHQBklGA0IXIxXNI2QWELEIURYhrEZJZhHQUIZYXkYCLiOYisuYS8vYSEnwZab6KDFxF8GvIsmtIxjVk8BpiVoJEliBlJQh5HUm5"
    b"jshLEagMsSxHcsuR4nJEchOxvYk43kSKbiI1N5GWm0jPTcT/FhJ8C2m+hWzVIKMaZOg2Qlci2ZVI5V2kuAqpr0LaqhC0GumpRt5WI9"
    b"Y1SPQ9xLoO8ahH3BuQyAYkvgH52oAENyIpjUhmI1LYiJQ0IsH3kZ/3kcQHiOQhUvQQUbQgU1qQkhakuQXpaEEsHyHLHiHWrYhHG9Lf"
    b"hkDtyFA7Ev0UKX6KOHYgxV1IRj8y2I+YPUfKniPQC0T+Eil+iQhfIWZvkDVvkK9vkNi3iMc7pP8dEvoeGfiADH1CPP5BOr4iPSOI8B"
    b"sS/A2J+IYUfkN+fkPsR5HoUUTyHcn+jtj+RIS/EM9fiP1vZOtvRPMbqf+NoH8Qxz/I2z+IPwTcEfATgGgUZKAgFwVmWiBSC2RrgSIt"
    b"UKYFarQApA1StEHJ/5QDNDqgXge06QBHApQRoIUAPQR4S4CvBIglgQcXbOWCfi5opkAkD2TqgQwGaBgg4QNHPnDngzV8UMQHLXzQww"
    b"dv+eArH2gMgLsABAvBTyFINAQSEYgXAUgMSDHwFIMSMRgSgxYjEC0D2XIgNAbWxmCKMXA1Bp7GoNAYVBqDZmPQYQwsWeDBgikK0KwA"
    b"g6YgUglIFchUAUsz4G4OUiyAhw3wnwBcJ4LYiaByIlg2CcRPBqFTQew0kDkNRDsCWyeQ7QSmTAeoC/B1AWku4K0L+OoCFK4gwhXgbs"
    b"DZDWS4AclsUDMbSOYC4TxgPQ9MmQdc5wHPeaByHmieBwbmAY/5YNl8sHU+qJ8P+ucD1AO0eAD/BSB4AehZBPw9QYcnGPAEPz3BVi+Q"
    b"6AVobyDxBvHeIM0bZHuDIm9A+oASH2DvCzKWgralwGwZsF0G1iwDZcvA12XAdTmIXQ4qlwMPPzDqB/pXgtBVAFoNUlYD+RqQsQYUrw"
    b"G2a4HjWrBmLahZC1rWAkkAaA4EgxuAbxAIDQKRQSA+CKQFga9BICIYpASDkmAgDAGFIaA+FLzdDKzDgGcYWLYFBGwBW7eA3C2geAvo"
    b"2AYCwkH8dlAYAex3gMQdoH4HkOwEmbuAfSRoiwQZe0HZPuAaC0piQUcssIwDznGgPg4EHwBfE0DsQTBwEPAPgdxDYPAQiE8EaYlAmA"
    b"SgFJCZAuRHgOURkHgE5B4BZkeB7VHQchQEp4KtaSAyA8RngLQMAJ0AihMg5QQoOQHkJ4HlSWB/EmScBLkngeMpUHYK9JwCb0+BKVnA"
    b"NQtUZoGOLDCQBTyywbJssDUbDGaD0WzgfgaEngFpZwCZA4JzQGwO+JkHovNBRj7IzQd0AZAUANsCUFQAygrAlEJQWAhKCoHzOeBxDm"
    b"w9BzRFoL4ItBUBx4ug5SL4ehH4XwLBl0DEJTBwCfy8BPDLYNllsPUyoItB9FVQcw1YlwDPEjBQAjyug63XQcZ1UHwdaK6D+uug7ToY"
    b"vQ4cS8GaUhBaCuJLQU8peFsKoBvA9QboKQfBN0HsTfDzJuDfAom3QO4tINEAWw2I1IB4DSjTgK8aAFUAsgIIK4CiAlhXANcKkFIBSi"
    b"pAZQXg3wbxd4D9XeB8F7TdBb5VYE0V+FoFrKuBZzWIqAbN1aCjGgxVA7wGWNYAjxqwrAYE1ICtNSC6Bmj+FzYC9yaQ3QSKmkBZE6hp"
    b"AqebQVYz8G8FK1vBulYQ1ArCW8GVVlDRChpagXsbKGoDZW2gpQ2kPQHHn4DMJ2DgCbjeDkrbgaYdxHSCCV1gQQ/w6gHePcCpH9gMAN"
    b"sBYDcAcgdBwSBQDoFZw2DtF5D/C9T+Bmdo1IaHLtBDNzOovhTdLkU/SdEvcjRQgW5ToEkK9KQCvaJAKxQobYp+VKHGanSBFVpsi16z"
    b"RW3+Qg9PQZOnoPlTUHMn1GY66jYd/T4D/TEDbZiPTluMei9G5SFocQiqHYre3Yo2b0WXb0OfbEMNw1FpOOoUjhZuR8Mi0Nxd6JNItD"
    b"0SdYtCQ6LQw7vR+D3oQDTqtBf1PYW2ZaFfs9HRHDSzGPUsRTtvoF030PTbqLwSXVGJFlei7++iy2vRJ7WoVR06pg6dW4fW1aHII9S3"
    b"FY1rQ4+2odeeoLbt6M+naMsP9OsPtBnXeohrcWVaf8u0Rs21wqy1yq21vlpreflqvfofflrbVmiV+2stD9BaEqjVEq7VGq5VlqO1pk"
    b"Ir6Y5WSJ/Wsn4thx9azoS2C6H9gdBOW6FtE6hNb9K23aQdtUm7eIv2v1u1vx/Wlp/VLj6rbXRem7yiHXVN+12TdsdjbYs27bVPteM6"
    b"tMtfaz/7pb0ZxRwI7CIXy5uGPY/EUvZhmfswj4PYsoPYxBPY5BNY1WlsYxYWmoX9zMK0srEl2diebCw9G3uWjSFnMPQMhp3BIvMxpA"
    b"DzL8BiC7DCAuxeAVZbgHUU/F+7YKAQe1OIjRZi04uwnMtY3mUs/zL273VM/wYWewObeRubdRvbVo2l12BHH2BXH2LTW7BVj7CUd1jx"
    b"e+z7e2zgM7ZhCIsYwlKGsNQhLH0I4w1jS4ax3cPY2WFsZBiz+Qez/IIJ/8X2jmAZI1jzKNb8A5v+CwvQxge18XgMJ3E8g4+X6eOkAW"
    b"5lgAcb4SFG+FsF7muKLzXFQy3wYxPx7kl4/mT8+WR8tQN+2wlvdMKRGfgEV9zdFV/ril9yxR+74npz8JwF+NyF+LyF+I6V+K6VeNxK"
    b"/E8kzonCUw7h1Yfw4kR8bhJ+6ij+4yhun4pPTsXnpeLrUvGVx/GRLJybjeeewefn4HQe7lSHT6/Dp7Tirq345vf4zfe40zA+fRi3ln"
    b"Ju23Ke/cVpnsmZt4gTv4jj5slZEsB5H8AJj+RoR3FqozhJiZzDiZzUJI7zC84QojMf1Zmuo9Oj0llipvPgL53Z9jraS3UswnXm7dAJ"
    b"jdSp3KcjPaKjk6lj8bfOP7k6uXk6j/J1xl3TCXiiM/upzs8unYM9OpnvdP7RIep5hK8eIZ9OLPMmArwJyXLCbDnxZg0RtJZ4spZoX0"
    b"tUbyAigoioIOJUEPEpiPgeRHCCCbtgYt9mQhpGmIcRzyIIxQ5ixw6icAexYieRuocwiSbexRCL9hMv9xO68cS+RIJJIs4mEQkpROoR"
    b"Iv0IcewIMSOVaE0lVqcRl44RizIIzwzCJ4NYdIZ4eYZwvUFs1xDJGuKUhjinIc5riM8agl9BCCoIowrCooJYWkGsryAC7xBza4jFNc"
    b"TLewS3jTBsIzRDBHeU0B0lunDSWJdkdckZuuR6XTJalzyuS9bpktdoUs0np/PJGXxyGZ9cwSfX8slaAWmtJl3VJORGAjfyjQ8Z5Eva"
    b"LSZP+ZEFfuSHIJIbTCqCyZBg8mgwWRhMXt1I3tlIzthEzt1EpsaSiw6RU1NJr1Sy4DJ57TLZcpl8eplUXSGfXiU3l5LHy0n3CnJ+Bf"
    b"mgglz/kqweIi+PkktgbhfMPYRxj2PcDxj3L13uBF2ugy53vi13qy93uy/3kC/3w/+GJVxsKXd+HNctkdt9lFuQw72Ww72fw32Qw83p"
    b"4Va/5B74zJ3xlfuU0J1B6q4ndacZ6s4x1N0u0v2s1O111v0wU9dnlu5bV91Ud91Tc3Uz5+v67NE9lKm75Y/uASklkFEFMspOTlE2VM"
    b"0Eap0dtd2O2mVHRdlRcXbUfjvqnB113o6qtKOG7ah/7KgvdtQvO+q3HfXHjoLsKY49pWNPOdtTy+ypOnvqgz0V60A5TaXWTqU2T6Uu"
    b"TqXmT6Ocnan/nCmdWRQ6h6pZQKk9qTleVKwv5byCurCSalpFoeuommDKZx+1MZ7aFE8lx1On4qlz8dT5eKoonqqOp6wSqDEJ1NgEyi"
    b"aBWpZABSRQBQmUUTIVdYzafYwyPE6JjlPhx6mFJ6jvp6kfp6mNWVRCFnUwi3LIptJzqHcXqPcXqL+LqBMXqZMXqXO3qPO3qAoNdVtD"
    b"NWioRg2VUE0drKa4DdTnNmplJ7Wqk0ropI50Ukc7qYJOqqSTethJPe2kOjqphn6qsZ960k+191Pv+qmuN9TrN1TaR0rxieKNUHojlP"
    b"kIZTFCdX6jur5R7/5QDSjdiNLPMXoBQy9kaC+G7jClNyhpgQVdaUFL1bSxmmbVtJWaHqOmXdR0gJo+rqbr1HTT/6wVzR1Hbx9PM/b0"
    b"A3vaZyqNOdLfHOmnc+hcd9p2Ln1gLn18Pu2zmMaW0p+X03Ur6QNraZdI2i2S3reb3raXjtpLOyXQ0xPo0wm0RxF9s5nubKa7munWLt"
    b"qrm/bupn9LeJ1GvC4j3rCUt13BMzLlSU153iG85SE8vxDerRCe0zbevm08p0je9EjemChe5x1e1x1ezx2e9j3e0vs8GNZDYL0gnt5G"
    b"nt4Hnt4Jgd5JgZ7YQm/XBL1nK/UCV+kFrdLbHKBnvEHvfYje31v1bGL0QvbqGR/W6y7Rc7+lp9uk1/xIr/ux3qVOvZ4+Pd1fevcQZh"
    b"1gNgBmE2BCARMBmF2AiQJMCmBSAZMJmCzAXAfMT8D8AYwUZSxQZgnKLEeZaJTZizL7UOYkyjxHmTgOw+owdTrMLoJJJZiZNHOQx/zi"
    b"MVoC5ochIxIz94yYnSrmpBkzU83cs2fipjEL5zMRnswuTybFk0n1ZNI9mXxPptSTWe7F5HoxBV7Mdy9Gs5S5s5T5sJRRLWN8lzFLlz"
    b"E2qxivVczgBubzBmZ0A/PfBiY+iDkUxHiFMK9CmIwdzKkdjDySyYxhNPHMnXgmMpnZk8zEJDPxycyhZMYnm7mex/zIY9h8Zlw+szCf"
    b"Ccxn6vOZpnzmfj5jX8RMLmI2FDGDRcznIqb/KvPyKrOthCm5zphVMeoqJqKaaaxmOqqZ7momuJbpeMjYtzCTW5j6FqaphbnZyQT0MU"
    b"F9DP2amT3MjP7DxIwwsSPMgRHm9AhTOMJcGGFujzB3R5gHI0znCNP0k/H5zez6zTig/GMon+Dxb+nxVQz/kJT/RMr/V8afLOfXGfNv"
    b"WfHX/7+Kzjwaqsb/43OX2THDjLmzuXfmzswdd5NKT9o3RaVd5SFFZcnSooWKVh6UokURlbTRKikUkTaF6CFblPZ6opQWFfl9f+e8zv"
    b"u/z1/vc97n/fnr7SivHCTf6CRPcpY3ucqfuMp93eTj58pD58lXzJNPT5MvSJMvSpP7pcl3H5UDp+RjT8knnJKHNcrR/+Sz/5N7/Cdf"
    b"0yWP6JLHfZaP/SGf8EOu75HnD7ctGG5bNNy2abjtk+G2C0fYeiXaBiXaBifahibainbbeqfZHj5iu+OE7YGTtofybHtv2PbfsG1qtX"
    b"3SatvWanvope2+V7bHf9tOECmesooQB4X9EEXtMIXXCAW6VYHEKV4eUDikKjqOKNCTCvezCsv7ioAaRXCNIqxGsbJGkVyj2FejyKhR"
    b"HK1RXK1R9NYo+msUeK1iYa1iS61ia61ie60itVaRVqtIr1UcrlW8qFX881hxr0ExqVVh2aZIaFP0tSl+vlao3iruvldoOxTruxVpXx"
    b"WTfiiKfylmaZBIHbJRhyTrkH06JEWHnNIhV3QIrkcW6pETeuS0HvmlR4rNSKkZ8bRHvO2RNhbZNQDp+Av59BfS8xfy+y8kfiiycyiS"
    b"OhFJn4jo3JAGNyRgMpIxDSn2QEo9kChvZLM3Eu+N7PRGDvshV1chaDiiD0fwcMQhHBkUjswKR4LDkXvhSEU4UhmOVIcjzpHIiEhkWS"
    b"TSEYl8ikTaNyEvNyH5WxH73Qi9G2lKQp4kIaF7EecMZEQGUpGBVGYgQWeRkLOINA+ZUoL03EC2liMx5UhcOZJejhwuR7LLkbPlSHk5"
    b"Ul2OtJQjP+4j+x4gZx8gBQ+Q15XIqFokpRah3yLfPyBJsLJJpnwiU/rKleP0ylBcuQJXTvdXLvBXLvJX+vkrg/2Vu0KUu0OUo0KVG0"
    b"OVQLjyr3Dl2HDlhHDlrKtKj6vKNcXKiGLl7mLlwFvKsbeUE24p9beVZx8r83mqAp6qiKdq4qme8FQ+fFWQp2qZpyrUU+XtrzocrNqx"
    b"UpWyStW7Q9W/Q9WUrXqSrWrLVqVdVE1oUD39qQr5pfr5S2UPqGu5anSa2mGpuiNYja5Su0eoLVLU9w6pA9LVEenqyHR1dLo6Nl39T7"
    b"o6J119Jl19K13dla7+nK7+kq7uTVf3pav/pKs5GWokQ+2aoV6UoU7LUB/KUJ/PUrtmq3uy1Xtz1KIzav5F9fNLavtCtVuROq5YvbVM"
    b"nX1HXXFXHdahXt6hzulQn+lQn+tQl3WomU4126l26FQP7FQv6lSHdKpPdKpPd6orO9XjutXRv9SbfqlVv9Xq3+rZfeqfoOYXqEmAND"
    b"sgTQpP816i+U+iSbPWHLLW5GCaM5imRKe5r9M80GkSzJpxpKbDWeM3SrN4lCZulCZhlGbPKM3eUZqCUZqqUZonozT3XTQPXDSPXTQN"
    b"Lpr3LpoNUzXUNI21l8bGS0N6aSgvTbO3psVbc3qR5v0Szf0gzYMgzfMQDbVKMytCMztC05SgCd6hSd+tubVbgyZp9EkaPEnDJmkckj"
    b"QuSZqQJE1FkqYuSfMhSfMjSZO/R/MjRSPN0DzM0Ay9pIm7pvl0U+PSrnFt10xu14S0a3a0a+61a7a/0Kx9o4l+oxnXqRnfqZnRqTnS"
    b"qbnmqG121LY4amtHa+eO0c4bo23eqm3Zqv28TbsmXmuXoEUTtK512nl1Wp867cI67ZZm7bh27fh2bUu71uG5tslg12ywazHYtRrseK"
    b"Qd4G8H+tsFrbULW2uXttHu0Ea7jYfsnt6xW3bXLrXK7r86u8NNdgNf24W+sXPHUKsBaNUQ9MIotHUCesoXjfdD2/zQigA0LxC9EohS"
    b"QahPEOobhB4JQrOC0FdBqGk5WrYcdVuDVmxF321DnRLR3l3omt2oWxIalIxWZKDvDqPxx9HsE2hfNroyD0WvoHmF6JVCtLAQ/VqIqo"
    b"tQTRFKFaEORahjEepehCYXoTlFaG8R2n0N5Rej04vR3SVo/A30aDnqdgdV30Xf3UWZCnRABWp+hEY/QosfofceoQ8foTWPUM861OEZ"
    b"WtyBlnag6m50wXc0AMKmwthSIbZDiO0UYheE2A0h1iDEvERYhghbLMa2WWCMNbbVGlPYYE8VmIMSe6HEQDW20IxNd8I8PbAUL6zQC7"
    b"PwxpTeGOGNmb2xWd7YbG8s1BvrCsQGBWF7g7D9QdjBIKw2CHsdhCUuw54vw7yCsbcRWEQklrUZm7EVmx6Lzc7AZp7ABp3CZp3DZp/D"
    b"6IvYvSJs4TUs8hr2sBxzqMFSmrADTdjpVuxeGxbXiRX2YkW92PVe7E4vdrcXa+jFWnoxxz7Mqw/z7cMseLoMpW6iVtdr1NmTuh2uOp"
    b"WbLitUpzyq8ziqqz+qe/I/PaWbd04XeV4nz9dtKtC1Fuv239TV39QZO3W3P+maP+laPulqv+lm9uki/+g2/tFlgPp9Qv0poX7LMH3h"
    b"WP3TsfpnY/UxrvrIafrCPfpne/Rhe/W5afp76fpDh/UjL+l9i/Xxr/WC//StffrQP/reP/qRAL5AjHeI8SgLPFGNn9Pg7no8FMdPMf"
    b"hYFn/P4t9Y3OSA3x+Elw7Gbw3GQSfc5ITnOOEdTnjCMNw4HLcZgaeMwO3G40JXvMgNvzwVb5+Kt7rj96fh62fgK2fjR+fgTXPwBA98"
    b"2Dx8sjf+cwEuXIwXLcETVuDDVuHvN+HTNuOlMfitGPxODG4ZizvG4oNi8cGxeFgsHhuLH4/Fc2Lx6lj84T/4oji8KBHX78Ktd+Npu/"
    b"FDu/GEffi+dLz7ND78LD7+LD7hLN58Dve+iG/MxW/exAfewb/V4P/V4uce43ce40ADHtaAX2nAbzbgDxvwmga8pwEXNeFuTfioVnxz"
    b"K27Thq9owz+34cef4fJ2XPUa/9SNIz/xob/wGRxDNWCoBwyNgOGp0MDRG6z0Bn/CcIAwpBOGY4ThMmEoIwy3CEMjYQDMhg9mQxNr+M"
    b"Ea+liDtYPBxsEQPcRQM9Tw29mQNtzwfpxh4koDEW64FmG4E2HwiTR8jjTErTd82Gp4ss2QFmsoiTVMPGgw3jLcqTD43jfU3zc03zds"
    b"rzSYqw2Njwy2DQZ9gyH2ucHHxpglM95RGSerjWFqY73a2Kg2irTGR1ojpDeSeuNJs/GS2ShjjBcGGLcOM+4aZvw4wbjaxbhvorHb3Q"
    b"jMNurnGB95GGO9jT1LjHeCjZXBxkfBxqZgY1uw0SfEuDDEqF9t/LbaKIw0spHG/o3GlG3GvjjjiN3Gkt1G7yRj72Hjyixj8nFj7gnj"
    b"3nPGrfnGO9eNT68bn103jikzDrtvbLIwPbEwxVmZSLnpJGO642N65mMKXWjqDzL5l5hsS00+d0x9daaEx6bqZyafdlNnuyn6uWlap6"
    b"mt0xT20dT30WTz0zT2p6ntpymg37Sr33Sy33St33S333S/3wRwiAwOsYNLrOERWj4xxYIQyYhDMmKHjlDriUiaKGYIkQNxyIHYNJh4"
    b"4ER4DSEqJhNPphKXZhIlM4nHM4mnMwnjLMJxFlE9i1g/m2ieTaTNIcrnE2/nEws9iSRPYv1CQr+ISPAlcvwIfRDxeTXx8RCReJh4kE"
    b"mkHCP+PUY8PUaAWcToLKIgi/DIJvyziZBsIiqbUOUQ2hxiUg4x4gxBnyWYc8Sw88SUC8TfF4krF4k9ucTeXIK6SgSWEaFlxIoyoruM"
    b"GH2TaK4mnj4i1K2E9QvC5gXR8IGI/0L8+4V4+oXQdBNHuomr3cSub8Tkn8SWn4Qlx2zNMdtwzOM45nkc8zqOuZljfgyY7UHzDtC8U2"
    b"AeITJ/tjW32Zk/oeYSk/nOBHOLi/mzi/mLi7nbxfx0knn5FPOqKeaYKWbTVDM91fzU0xy7wPzQ35wVbJ5wxDw9y+xz3Lz+uNnusrni"
    b"mvn+NXN0qfnPPfPDOvPHevO8N+Ylb8x5b83zOsznO82vu83rv5p395o7AftRXPswif0gqb3U0X7gQHvVTPtncfaL4+3D4u1b4u1Ddt"
    b"gf22kflWmPnrV/1mQ/r9n+S7N9b7P9IDOpGEjaDyTpgeSDoeR6Z3KDM3lkJLl0CvnvBhJNIi8kkaOTySMZpMNh8sZhcuE5ctN5Er1M"
    b"js4nAyvJ65XkvUry1r+koY7EWki6nbzeTnq/ITe+Jc92kiM+kk+6yd9fSUxBHbej4lDqjYFaYKSCjdRuI5VkpHKNVLGRsiAoP5I6TV"
    b"GXKSo+jDqynMpfTpUtp24tp1qWU3+WUyvWUo3rqLkbKPFGasBG6mUBtbmQAkspTSk1r5RaXkoZ71Dz71Axd6iMO5SqirpaRe2upsiH"
    b"lKmGulpDPaujjrZQi55T2DuKL6RXS+hnEloipdVSeomUXi6lW6T0Eymdbk0PVtBjFLSvgo5R0DUK2hWh5yB0KkJ/UNLdWrpfSyfZ0d"
    b"5G+oOZXk3REppGGPoyQ89g6Xss/YylXQfQgwfSTwbSroNoyImOc6KPOtF/htCbJtAHvejNvvQzX/qHLy3xo0f70fP86Dg/ep8f/cSP"
    b"/uJHd/vR15fQYwJpj0A6I5AuCKRzg+jKILo/jI5YTictp0vX0EPX0vPX0d3r6O0RdFIEjUXScevpgxvpl1toJIGOSKBlO+hbO+manb"
    b"RrIl2yi47eT/8+Qz+7REvy6Hl59Pw8Oi6PLs+ju/NoNJ++nk+7FdIZhXRlEW24RkeU0kml9ONSurOUnn+PfnuPjqigsfv0rWp6ew09"
    b"tZae8IQ++IS++IQuaKWP99LPQIaAmPkQsxxinkBMOsyIucwYIRMjZOaImEQR4y5mPoiZbgnTL2EmShkfKSNRMiFq5qyGMWDMZYyZoW"
    b"PqdEySiVlNMJsJZp+ZcXZnZrozO+cw2+cx9HxmjBcz1Ysp8GKeeDH9XoyrNxPizSR5M+4LGO8FTOACJtSHGeDHPF/MWAYw0aHMzuXM"
    b"iJXMh1WMJJyZupY5GMGcjWTE6xnNSUZ0mpl/ltGfZ7ovMeI8BsljBuQxEXlMeh5zOo+5nPf/Rg69zEy4zMy4zJzNZ27lMyOuMK5XGH"
    b"4Rc7CIoYuZGcWMpoS5V8rML2MCy5nV5cyTW0zcXQa5x7hWM43VzKSPzMKPzOpvzMFvzPFvjOQ7Y/7O7PvOFHxnbn1nxD8Yww8G7WFG"
    b"/2Te9jIT+pkP/cxliN3BZTt5bKCIRSzY0xbsZQt2tC17GmWvY+xbHfsBZ3dOYg9OYi9OYq9PYjWu7FRX9okr+9qVHeHGLnJj509j90"
    b"1jn0xj305ju6exhunsyens5enswRns8RnsHA+20oOdMJedMZd9O4/tnsf2z2ND5rPb57NJ89md3qx5AXt2Advow770Yb0XsoEL2To/"
    b"9u1iVraUPbiUPb6U1fizZn9WvIwdGsxOCGavB7P3gtmpIeyIUHZRKDtnBftjJQutYjeuYuNWsZfDWfMadvAa9pUXh/HmdHhzMpZwqp"
    b"ZxOGs5jps4Hps4mds57gmc0B0ci2QOs4fz7jxHkMeRXubEX+b0XOfUlnJWPuRoGzn2jZzs55yKF5ygd5z495yZvzjtvzgrf3OkAJAJ"
    b"AI4gMFYK1EoBDgIkI0A7CqzEgEwT4EgAW1gg0wGIHACMdQJ8h/z/DoduJACPAnKnA6GLgcjFgP1SIHMpoAwCjEFARhDALAMqlgEdK4"
    b"D4lUDqWqAsAlgZBSRHA6mbAPvNgON2YGYM4BkLvIsFtuwAMncCykQgOxFoPwl45gGtecDXPCD0MiDIB4qvARXXgLHXgQVlgO4WcO4e"
    b"4FYBRFUDGQ8BbS1wrhaoqgc6HgOtDUBoI5D4BDjXCmS0AcxTIPkNkPwJ8ITArxAYCYOpAtBeCDqLwWIxWCEGdXLwfy3bWQdq9eA5Pe"
    b"hmAoMIkBkA6pzBskngq9ngmjlg6Fwwci7YOxc0eoMZ3mDxArAsGExdBb5aB8KRoDwadNoEKjeD2ZvBlWlgfBpocRjMOAwyR0Cno2Bv"
    b"Jph8Chx5Diw7B746B/acB3vzwC2XQWk+eC4fVF4B86+AxUWg+zVw6TXQ8SY4sxxceR/kPAAda0GPWrCsFnxVCzIvwfj/wC2fwBOfQG"
    b"kX6NQFxn8HOT9A4w8wtQd0+gmO7APd+sBXfeDXfjCUA+mcIMYJ4oyBksdAurHQibGQ1AWKcoXiXSGOG5TvBnXMgLo8IMFcaMtcqNgb"
    b"GrsAql0AhfpAaxZCHQshd3/I0x9q9Yfe+UMWoVBGKOS8EvJcBSVvhHRRUG4UlBwDVcVAubFQeywE/wOV7YC6dkDtOyFtImSfCGWmQ1"
    b"/TobHHoPhjkC4HWpADlV2Aui5AHVcgiwLIsQCKLIDOFUNVJVBXCRR6C0q8DeXehuA7UHIV5FINramGKqqhhXXQ1jpoVx1UXwc9/wit"
    b"+gT5dUN+vdDnXijDDi5B4ZNG2N0E15pgPxf40gp41lq4Yy0ctQ4O3QC/j4JV0fDiaHjBJjhxE3x7M+yyFX60DV6UBfOOw8m5cHYu/C"
    b"oXNl2FGwrg9Ltwcz0seAy7N8AjG+GYRrinCb79DH73Czb+hnP43EoBd5ecO0rB9dNyx6FcE8YtMXBNntwrntySv7k313EtDnN3XeXa"
    b"FXBHFXJDb3DDbnDPl3FH3eRG3+KW3OG+vseNruKqvnJNNryyibwwX97hAN6VAF5zKK9kNQ9O4vXt49ml8KoP8JLzeeev8u7f5llW8V"
    b"Y95AE1vPpaXu+/vL4mnq6ZN6SFN2oavy2Kf3g7Pz+V35TK16Xxi9P4247y64/y0Ux+QiZ/72V+Xj5/WwHf5iZ/UDn/VBc/r4t//jNf"
    b"+YXv+IUf1M1f+pVv/4Of9YPv1sNX/uYv/sM3KQRnFYK7RsFckyCKEuynBLcpwYMRAi83QZSbIHuyYNvfgqH7BIMyBbnHBIVZgndZgq"
    b"rjgqWXBOhdwZh7Ao86QUydYMpnQahReG2QcMpg4W4nYYOTUDRcCI4R/hUkvBsknLJM2BArLCwVUvXCa/XCKY+FwQ3C4c1CUatQ+Vyo"
    b"fi6c90q4470wQCR6t140e6Poe5RIvV30cYfo1w7R+D2iKUdEkUdEs4+KUo+KphwTtRwTwcdFG4pEe9+LlgPi3aD4NiSeohKj48XB88"
    b"RHl4qzl4rzl4oZf/EIf7GLvzgpRMwNFfNCxbJQsWm5eM1aseN6cdN68ZoN4tgN4uQr4rdXxKXFYusS8dAS8al6sfax2LNLvPGHWNgj"
    b"1vEtQvgW6ZYWqJXFZrlFLGsxw9Xij5vFq+kWvkssOMsscsMs3Jdb3DtvUXnRgr5sMeemReBDi9IXFmO6LE73WUACywkiy9PTLQ96Wv"
    b"7wtIz723LOEsuCDZYR+yzvZVo2Zll637ac/8Uy4rul9w9L137LZxZWHyysciytDtpYzVdZYXor8RCr+futDuZbzb5qNf+11XyOBOFL"
    b"sjUSKSlJGirJGCopHSqRO0ucnSWBzpLjzpK20ZL3oyWqMZK9EyVXJ0qGT5Lku0vkf0ucvCT9SyV+2ySLt0mWxEhK4yVd8ZLjCZKKBM"
    b"mQHZK/dkgm7ZRs2CVZlSSJTpKkJEnOJ0luJ0vwg5JJByUnUiVT0iS7MiXV+ZKUcklfneRPncSjWeLbLNneLIlplrxqlvQ2S9a0SPzb"
    b"Jarnkqjnkvo3kqVvJQ/fSr6+lTi8k5z5T0L+lFA/JRdl0tOUdCgtPUFLK2hpHS39QEt/0NJHA6Vxg6QdQ6U9Q6VaZ+leZ+lVZ6nrMK"
    b"n/CGnACOnb0dKIMdKDY6XmcdKCcVLX8dJAd+kPdykyXXp6unToDOm9GVK+p9S8QOrqI/2xUBoUJY2Olm6Klm7ZJk3ZJnVPkL5JkFZc"
    b"lLYWS5/ell6ukn6olq6qk07ukDbZWXuh1hf+f5nTugO1rjda19LWLiusg1ZY/1hhvWWt9eNI64ZI6zdR1nCOdX6pdUeZ9SnApt7a5o"
    b"e1jVRpsyXIJiXIRnvA5vC/NjVNNr2vbbZBslOQLAeS5UEyPSxjYVkgLKsTySRi2QqxzNJaprKWTbSRrcVkNqTMn5F9Y2SCGTLxDFmY"
    b"hyzPQ/bZQ6afK6Pmyu7Pldl6y056y555y4YskD32k41aLPNfLNMvkQH+sgVhskVhspok2e0jsntHZN3HZMEnZX0nZewp2fRTMq9Tso"
    b"BTspTTMsl52YrzsuQLsn0XZCkXZZa5MjZfNixfdv6KbMhV2YY7suFVsjPtst3fZXu+yw5/l3n3yT70yfb9kZ39Iyv4I/sJyS1huQqW"
    b"r4LlRbB8BFfezpO/5MnTreW0jXyqTP5EJg+Ry3/L5WatXIPJz2LySp3cWy//oJdvxOXiIXL6L/nUoXIvN7lmhjzcVz4rTR6QJl+WJs"
    b"8/Ji84Jh9ySj73lLy5Uk42y2f9J1/2nzyjQ360Q76rS17wWT73h9zaaLtnuG3zcNtV42z3jbdNGW87zs12VqJtQKLtzVZbnzbbgle2"
    b"dkP+l8uKvAOK7WcVsWWKbTWKUzWKMzWKvBoFVatwqFVIGhUrGhWqNsXEpwqBBhFrkG06JE+HUHrkgR6xdEDmOiALhiGLhiGHJyE13s"
    b"jtYOReMOIVjgSEIwdWI5L1yIr1SPIGZN8GZNgW5K9tyN5yxLIWUdUi12qR9n+Rl/8iqFYZzigP+yiHL1TO9lcG+CurQ5X5YcqCMOXc"
    b"cGXLQeWR48obJ5TBV5UZhcqjhcqCEuX1UuXcW8pDt5V7eaoWnmqVpeqAlWq8XBXgqSrPVhXkqg4A6qPp6tJ09YgM9fEMtX+Wui1L/T"
    b"5LrTquvpqjHn5G7fdGvfiNurRDfbxTPeSj+q+P6lXd6pRu9b2v6km/1ad71X1DNX+GavxdNG0uGtVEzeaJmr1TNW+makgfDeWjCQ7W"
    b"XIzQnE7SYBmavRmaqxka/6OagKOaw02a4c2a6OeaTc81Z55rtr/RpLzRvOnUpEu11621z3Ta9kHayTO1T7ZqvbZpP23TNsZr65K0IX"
    b"XaH3Xax63ahlbtm3at3Qvtj7V2sii7lCq7I77oQj800g9t8EMDAtGwQHR5IJoeiF4NRHsD0f5AVB+EskGoQxDqGIROCEKDgtDDQWh2"
    b"EFoVhP4MQvevRQ+uRT3WofPXoS82o9kJ6ImdqFMeGpmH5hSi9YWotAh9eA0Nvo7uKEbfFaO3StCRpeiXMrTpDpp5F719F+25i+54iF"
    b"Y/QrPa0G9PUeQratGD/gGxuTCWIMR2C7ErQuy2EPMVYeUibLoUeyrFvkux3TZYgw3mpMQ8lFioEluhxCKV2EYlNlOFzVFhDwnsqRMW"
    b"PQpb5o25LMYmBWCTgzCP/7EMy1uGRQVjX4OxLyEYHo7d2oAlZWDKc1joOSwuF7twE3txC5teiw15g13rxW72YuW9WHMv1tqL+fRhgX"
    b"1YRx/W2o+tEeneiXQfRDoLSlc4TXdzmq58mq55mq5lms5xus5nus53uu6dt+6Dt67wiG72Ud2yo7rgo7rQ/3Fet+K8buN5nbJOl/5e"
    b"p/xP59upa+rUOX/UjfqoK/iqa/uqs/+m8/2u6/qu2/JDV9mjk//SlYH6FwL9eFu9o50+0Kif6aj3HacPG6cXTNenTtfbz9D7ztGvi9"
    b"I/3aP/q15f+EHv3Kk/yuAjWPw3i/Md8IDBeORgfONgvGwwznHCBzrhQU74Mic8zQk/5IRXOOHVTvhTJ/y7E94/BI8egR8egV8ZgUdN"
    b"xjlT8H8D8VFr8M+b8G+b8OQYfF8MXhaD18fgplh89T94/z94ahzeHIfz4/GERPxKIv55Dz72LD6lCH9Vg7+vwcse4zkNeG4DXtyAlz"
    b"bg3xvw/a3441a8oRW3bsPLn+K1z/C1L/EGwFCCGPYThnzCUEAYigjDDcLQRBieEAa12dBhNnwyGz6bDXH2BksHg52DAXUwkA6GFAfD"
    b"AQfDh78McUMN+RGGgghDU4ThSYShLcLQEWm4tN5QtNkQdt/Qc99gV2tAaw1krYGqNaTUGqrVxs9q4xW98afBCAw16p2N/WOMW12Mxy"
    b"Yai4KN30OM2WHG3C3G2q1Gx93GmUnG0oPGz8XGgi6jNd9E8U3DxKYj1qaBiAmwM52xM3FiTEMzTQllpmNlpps9prYe07Cfpsc/TX79"
    b"psX9pgP9pqx+04V+U3O/yYVHBPGIEB6xk0fk8ojLPKKMR/zgERif8OEThXzC2pKwsSTCrIjlVkQzRrSYiQqS2DWF+DyV2DqTuDaTuD"
    b"uTsJ5FDJxNxM4mHs0nXs8ntJ5EoidBLSLmLiLmLSLCFhHrFxEbFhFXFhFXFxGrAohja4k/e4i8Q0TbIcIqi7h5nHDPJjqyCWMOcecs"
    b"sfEckXGOWHue4F4kpl0kgi8Svy4Sr28QYWVEWxVR9ZBA6wmkjdjbTfh/J1J/EuUc8yuOOQwwTwPNkZDZjmv+LTL7SM1PJ5h9XczbJ5"
    b"kPTjFLp5plU832U83h7maraea/Z5m9Zpkdlpmf7jebj5r7Lpmb882Hy8zuNeanr82L35hTO8zpHea5X83zvpo3fDX7EvYPh9q3DLX/"
    b"MtReOtpeNtrefrQ9Pdr+bxd7Lxf70Hh73j77SSn2V4rtw5rtqf/s18rJbpwcZCTvEuRyMzncnpxiTy6hyalO5FIn8vsQMsKNXDiDRO"
    b"aTf3zILyHktijy1GZyaSXZWkk+rSStqsh5VeTeKjKjimypImP+JXPryOgW8vhzMuQl2f6HfP6HjO4nR/KoPxZUqiV1yJKq11KUHTXP"
    b"jmqxoxxRKlNHjdRTiUYq1UhlENQHgtpKUZ0UVb6c+rKcmr6S2r6S8l9DxayhjGup3LVU4jqqN5JKXU+93kD5bKSO3aDUpdTiUiryDr"
    b"Wmmnr3kIqpoXS1lOcjalMjxRXSuQg92J7+x56ewNKNg2jdSDrFi+ZH0i5b6NQ4evBO+nseHXyZzi2ih5XSK+7RvY20uZW+8ZRugZgr"
    b"IqZWzDyXMqUY89LE9NkzxQOY3XOZmQuZw0sYrwDm9zomNZ65cJrpvcAMLmHe3mJu/GJa/zCWXFbPZ+fr2HuT2Pmu7FtX9vFU9vR0du"
    b"0stmABO8KHdfVhI5aw25ew/KXs/BD2SQj7NoRFwllDOHs6nC3eyJb5cqp8OYkrOedWcTI2cZjNnKoYzshdnN59nNxDnOyzHM8KTuR9"
    b"jnMtp+kxJ6iBI3jNqfjA8e3ncLiAxwCgfiTAmQaUzQFmegBl84BMb8BxAXDbD5AuBcYGA7XBwIIVAGcVoAsH2iMB6XrAcQvQ9Q+Quw"
    b"to3wVwjgDJRwCLY8DMk0DmOcDxPCC9AmReAeTXgNrrAKccGFkOpN4FyiqA9vuA4yMg9BHQ1QjkPgU4n4DELkD5BZj5HcjsA3phUMoD"
    b"M3lgrQXIkYFuMrBMBbarQUcc7LIHnUkwdwDIGQvOdAVb3cBXk0HHGaB0Pui8ABzrA9b6gJyloM4fbA8BnUJBx9Vg13rQZQOYuwVMjg"
    b"dzE0CLPWDGHrDsIFh1EGxPBeE0cH8amHgaPJcNzjwPjr0Aul8APS+AzFWwoggsuw42XQdfXQdbS8CuB6CgEsx9BBY/AisegcnNoK4F"
    b"LH4J9rwHz/0EPftBJQ9i+FCTBdRhCTnaQh62UC4O1eOQjoZyaSh5MJQ9GHJxgnKdoHonqGkYFDQcYiZDmVOgc1OgwimQ50wochZ0Yi"
    b"6k84QYT8jFE9L+DTX5QI4B0MgAyC0A6gqFekOhjBhoQSwUFAsVx0I9sVDTDqhnJ+SUCGUmQrcTodw9UPEeqH4PNHYv5L4X8twLtaZA"
    b"uYeg4kNQxSGo/hB0Lh2qTYc8j0FRx6DkLCgjC8rOgvKzoLJsqCobasqGmByo6QK05SKUeBE6cREaWQB5FEC9JZDgBlRxG6q/DbHV0K"
    b"o2yPolJEDhrSPhmzPhSwGwdB2sj4R9o+E1m+Atm2DOFvjbNtgpFh74DzwzDjbtha/shcv2whP3we374Hf7Yb8UODIFjkmBLdLhk0fh"
    b"sZmw7zH45jF4Vha8Jgu+VABn3oD192G/SvjmQ3hWDcx5BGfXw6mP4ROPYfsG2K0RntwIC5pgZRvs/BT2ewOHvoFT/4MLP8D5HXBPN9"
    b"zE57JqrkrL3UVwoymuyoHr4cAdNoA7xJEbNpSbNoJbNJLr48Ld4sK9P4Ub6c59/DfXLoDrF8aN3sg1Hub2XufuesR938QNa+ZWv+b6"
    b"vOHuUvFeTeRNm8ez+5s3yovXuohXEsh7HMyLDeUtC+OdX847v4o3Kpzns5qn2sgr2cxr28ILy+B1HubtyuG55/K2XuHt+h/XecfKea"
    b"sqeZmVvLAq3tpm3tZm3slmHsvhn+fzXwn4zkL+RCG/14oPS/mPFHxLO76HM//EGH7JfP7rv/nRC/nTovjRUfzaKP6ZVD6exd92gW/8"
    b"wh/5he/7jR/+i5/FEQTwBFE8wXeeIIMvUAgE2wSCRIHghEDQKxOskwu0toK9CsEgk0AwQrDYT7B3vyA8QwAeFhgzBdoswYUsgdNJgc"
    b"dFwZpcQX2x4GuJgHouCHgl2PFdEGMU7hgtfDNGSLkID7kL580SxswSrpstPOMlrPISNiwUfl8knLdMCEcIb5cKmWfCQx+F6CfhmV7h"
    b"8D7hbErkTosCaJGSEe0YKHrlLJIOF22aJLq2TjQlQjRog2j0BlHqRtE/0aLhm0TOMSIqXnQoWaTcK9qQIhIdEB06ILp6RNRyRPTgqO"
    b"hXlujMCdGG8yLqnkhUI8quF3k1iwJeiJZrxR9J8fKx4gfjxPbjxTlLxVeXiquWimUx4rodYlmJeOQDsccDsXuXeIbcokpj8UpjUTbd"
    b"Qvu3BXLFor/MIv2eBVZhsf+lRaOFpUxmKR9vCf1tOX+BZcYCy0Yfy7MRlgMiLeX7LCuzLN+dsjx72hLJttzfYFnzzfLtN8uNPZb3+i"
    b"wb+y0FXCtab2UYYOU6wOrtKKvGcVYfxlsh6VZO2VZxL6yQl1YH/7NawpGs4EisHCUWAyUfB0oih0qSh0o+DZV0DZX0DpXwnCXkaElr"
    b"iOTjNsnSGElGvKQsXiJPkLQlSd4nSXakS7KbJVXNEq92CfJLkk5JXWjpW0YqdZYOcpbOd5FO9pf6rZG6REn5m6WTr0rzq6RVVdLGKm"
    b"lTldSyXlrbIj1lZX3ZzjrfzrrBzrrRztpksr4eY/0hztp7n3VTqfWW+9bpb6z/E9sEWduYlDZDDTbuZptjA2w6htg4LbHJXGIzLsSG"
    b"OGBzO9+muNjmdomNZZ/N8z6bMEgWC8k+QrLPkOw3JEuBZWmwbOUo2RUPGTtXNmSu7PlR2bdjsm0nZadOynJOyvSnZLNOyaILZdXfZT"
    b"/6ZOL+/53Im2E5gshfkPIbrvJqV3mzq5w7Qz5urpy7Ue6TJqez5NXDbRuG2zYOt/0wwtY03pZKst2z3za2ynZao21Dq21zq636u+1P"
    b"B4XBS7F+qwKIU1jdVzy/r1heo/hYo/hSo/hdo0ipVRyqVeS3Ka7qEAc9ckyP3NEjJQOQ5yHItlXImVXI7HDkdzHysBw5UIs01yIvvi"
    b"E3ZMqHMmWLTLlKreRplOP1Sq6r8ke0MjxVOfuq8mGB8iFP1cBTNfJUH/gqk5Uq2FMVm6pqyFa9uaz69UslSVF/TFFvTFd/Sld3p6v7"
    b"09UHMtRkllqZo/74Rh34Tn20Q32rQ93WrT47SlMzSrN8ombDRA0/QeOapJFlaAZlaCbf1+z8o5ms1hY4amsctU8ctV4DtZbO2rrR2l"
    b"Ph2stbtQVbtQ1btY1btaYE7fZm7RODnWq9nSnKLuSuHfHLTuSH+vmh6/3Q2ED0n0A0KRDNCUTPBKKlgejHQPRzIPolEP0aiB4IQlOD"
    b"0PQgNCMIbVmGPlqOdixHvy1HJ61G4yPQxJ1oZiJamIi2XEJn56Fb89B/CtH4QjSjED1XiIZeQwuuoVUV6KEHqNcj9N9HKPMYdW9Adz"
    b"SiU56ibs/Qcy/QDZ3oeBhzg7F4IbZHiN0UYuVCrFqINQsxqTWGyrBUGZYuwwoR7DqCbbLHRrpgqVOxhR7YCw/M0Rvz8cYeLsB2L8GO"
    b"LcWkQRgWhDkGYfHB2KgQzGoDNnsrhsZji5Ow3RcwPB97XYQtf4ThTZjndyxRq2ucpmudpluZqnt9Tuf0XpffqYvq0cX36GJA/d9C/R"
    b"OJvkSrdxqu9xyuXzZOHzxOXzhDn7BD775TH7JX37pfX5imv31D79Sqd2/Ve7bqV7bq97fqg17plW/0tz/o13TqbzO4mMWTB+P7BuMZ"
    b"g/Gjg/FTg/GcwfiZwXjeYPzTYPzbYLxvMP5nMA444bZOuMIJt3fCtzjhqX/hfw/Hlw7HVSPw2lH4rWj89yY8IwY/GoMPjMXV/+Bb4v"
    b"ATcXh3Iu69H6/MwCccxgefwUPO4huL8EU1OL8Wv9+AVzfgNY24z1P83TP86zO88RUu+YYXfMMR0IBBhgHWhhjCEEcYEghDCmHIJgwN"
    b"hIE1G56zhhesweRgaP/bkBpkaA43FEUYGiIMN5MNn+8bTLWGMpXxsd6oxI3vaWMvbbQON965YgwqNv4uNg68Yyx6YNxVZVQTpmO0qW"
    b"iwqWqw6Zq/yXuNaeNa05OtJm626U626VG2aWuu6Uqe6XaP6W6PqbXHFN5v2tRv2t5v2t1vOtRvyug3He035fSbzvSbSvtNaRziEIfw"
    b"h4gBPKKdR7z8n1oRuSTRShFfKaJvMtEylTgwk7gwk7g5k5gyh3g+h1gzn5B6EjJPwt6TsFtIPFpGtG8nRu4kqg8RonRibTqRc4wgso"
    b"hBWcTbHKL4DBFdRphuEu+rCbaNuPmB6OwgRncTs74RC78Ra34S1zjmJo65HTBfA83jxOaBSnMfavYzmxtGmjtdzBe8zcKD5rYj5nlZ"
    b"5rTr5o9PzfO6zU//sj84yv7n/96iC/Z5OJlFkA40OYkm944kX44jlVPIPzPIvNXkjdVkw2ry42ry3+1k6W1yxh3y3h2y7g4ZX0keqC"
    b"QzK8kLlaS6iiyvIj3+JRPrSGEzyTaTw5rJk83kpWbyeTO55DPp/ZPssaVsFFSPksrUUnlaqlRLVRqpRhN1YAgVPZMKXkbFraAkaynV"
    b"WmruLurPBcpURA2rop5XUbOrqWXVVICUXialryD0KTX93I7+7kd3LaVTAulhy+nAPDokj15ymQ6EmENCplLM/FjA1PUwlWPYl2PYwL"
    b"Hs5rHsh7Hsj7EsNI6VjGMr3dhPbuyPySx/BiubwWpmsvnxYHEC2HURzL0KriwBex+A9Y/A7GaQaQEdf4FdHGikLVSBQy40VEFDjlOh"
    b"XE9o5SLIIwAShEFjo6HaaMh3E9S1CXLMgLqyoNwcaGUu9JyFx02AXVbAxStg31Vw1yrYORK+FAkXR8K6rbB1LKyNhT3+gRN3wcd2w+"
    b"P2w1/3w0wGDB+HR56BBZfg+gKYKYMryuCxN+GMCri9CXZ6Bh97Bp97Bke+gfd0wE1fYI/fcC/ArRBwH9lwn5NcO0fuwIHckQO5URO5"
    b"o9y545ZwHy3hfl7KtQzmVu3mhh7mwme5PuXc5tfcMIqndebpJvE63HnWf/Os/XkZoTxgI+/nKd76Ep7LL94dPr9MwF8g5AcJ+YlCvk"
    b"DCd5Ly2xR8DsJPHsRfMIw/bTL/80x+ymx+5my+ag5/5By+fj7fx4v/2Ivf6cWXevMtg/jJQXx2BX/mCr52Hf9YFP98FL8oip//nu/b"
    b"we/q4I/9yjcqBB4mQfZOQdMhQdlxgeclQflE4RcPoWCusMJb6HhWmG0QraRF52hR4SQRb7Uoa53oe7zoY5XoP1txOCpW6MS4ThykE/"
    b"eaxKmE+Ncg8WIncdAI8dgScbzcYkm+Rd1cS2iB5aJOy4t9lk9GWUk+WIktJRVDJe7OEo+Jkvp4ydgEyYKdEuNziZuz1MNZuhS31ljY"
    b"JFbauMOyWlj2ylpW7yGrPynLvCh7BctftSnqVyHGB4hHjrq+Q12/W1OwDD2wCn21C3XLQ1PLUf9HKNiESnt00pH6yDZ9zyu90we9vF"
    b"tfMRXPn4NHHsFdvuPRG41/SU3+ClNYjqkvx7T1jIl71rQ21zQRJN7yiWnXiMOV5JVKsqySvFVJNleSLZWkTxW5sIp8UUWu+ZeM+Jfs"
    b"+Ze0riO1daR9HUnXkZbN5N5mMteWGqKgEkdSNwKo00L6+Dk67jI99Q/dKGa6UuDcDNixHe56A6/8Cnds4A7cxv0cz111gNvK5eXb8h"
    b"gFr3ggTxXAuxTIKw7k7e/hfevhcX7ylD95+T95zC+eL8IHpvDTpvJHTuN7Jgi/JgijcFGyQRS+U/SXUpxWbP1/6TXloQ=="
)



def inflate(x):
    return zlib.decompress(base64.b64decode(x))


def family():
    return HEAD + tuple(struct.iter_unpack("<HBBBBb", inflate(FAM)))


def matrix_at(pol, fam, t, X, Y, Z):
    r = evaluated(pol, t)
    for j, k, a, b, c, v in fam:
        coord = PA[j % 144]
        row = r[j // 144]
        row[coord] = row.get(coord, 0) + v * t ** k * X ** a * Y ** b * Z ** c
    return list(map(clean, r))


def graded_proof(pol, fam):
    norm = [sum(map(abs, m.values())) for m in pol]
    for j, k, a, b, c, n in fam:
        i, h = PA[j // 144]
        l, m = PA[j % 144]
        check(D[l] + D[m] - D[i] - D[h] == 2 * (a + b + c) > 0, "graded lift")
        check(0 <= k <= 4, "t-degree")
        norm[j // 144] += abs(n)
    for idx, col in enumerate(pol):
        i, h = PA[idx]
        for a, b, k in col:
            check(D[i] + D[h] == D[a] + D[b] and 0 <= k <= 4, "graded base")
    check(max(norm) == 127, "coefficient bound")
    base = 1 << 23
    check(2 * max(norm) ** 3 < base, "carry bound")
    # On each matrix entry the total X,Y,Z degree is specified by the degree shift.
    # Each triple product has t-degree <= 12 and Y,Z degree <= 6 each.
    ybe(matrix_at(pol, fam, base, 1, base ** 13, base ** 91))


def weight(j):
    i, h = PA[j // 144]
    a, b = PA[j % 144]
    return D[a] + D[b] - D[i] - D[h]


def pivmod(piv, c):
    c = {k: x % 101 for k, x in c.items() if x % 101}
    while c:
        h = min(c)
        v = c[h]
        if h not in piv:
            inv = pow(v, -1, 101)
            piv[h] = {k: x * inv % 101 for k, x in c.items()}
            return True
        for k, x in piv[h].items():
            z = (c.get(k, 0) - x * v) % 101
            if z:
                c[k] = z
            else:
                c.pop(k, None)
    return False


def tangent_tables(r):
    back = [{} for j in PA]
    for j, col in enumerate(r):
        for (a, b), v in col.items():
            back[12 * a + b][PA[j]] = v

    def build(op):
        tab = []
        for x in TR:
            sides = []
            for e in (0, 1):
                arr = []
                for k in range(3):
                    seq = tuple((h + e) % 2 for h in range(k))
                    vec = braid(op, seq, x)
                    tmp = defaultdict(list)
                    for (a, b, c), w in vec.items():
                        if (k + e) % 2:
                            tmp[a].append((12 * b + c, w))
                        else:
                            tmp[c].append((12 * a + b, w))
                    arr.append(tmp)
                sides.append(arr)
            tab.append(sides)
        return tab

    return build(r), build(back)


def equation(pre, post):
    d = defaultdict(int)
    for e in (0, 1):
        sign = 1 - 2 * e
        for k in range(3):
            a, b = pre[e][k], post[e][2-k]
            for z in a.keys() & b.keys():
                for x, v in a[z]:
                    for y, w in b[z]:
                        d[144*x + y] += sign*v*w
    return clean(d)


def lower_rank(r):
    pr, po = tangent_tables(r)
    raw = inflate(MINOR)
    check(len(raw) == 3 * 20588, "minor length")
    piv = {}
    for i in range(0, len(raw), 3):
        t, h = divmod(int.from_bytes(raw[i:i+3], "little"), 1728)
        check(pivmod(piv, equation(pr[t], po[h])), "linearized minor")
    p = Counter(weight(j) for j in piv)
    d = Counter(weight(j) for j in range(20736))
    d.subtract(p)
    check(clean(d) == {-4: 1, -3: 6, -2: 17, -1: 30, 0: 37, 1: 30, 2: 20, 3: 6, 4: 1}, "weight bounds")
    for h in (13, 26, 39):
        check(not equation(pr[0], po[h]), "zero test row")


def gauge(r, p, q):
    vec = Counter()
    for j, col in enumerate(r):
        i, k = PA[j]
        for (a, b), v in col.items():
            if a == q:
                vec[144*j + 12*p + b] += v
            if b == q:
                vec[144*j + 12*a + p] += v
        changed = ([r[12*p + k]] if i == q else []) + ([r[12*i + p]] if k == q else [])
        for col2 in changed:
            for (a, b), v in col2.items():
                vec[144*j + 12*a + b] -= v
    return clean(vec)


def flatten(r):
    return {144*i + 12*a + b: v for i, col in enumerate(r) for (a, b), v in col.items()}


def tangent_lower(pol, fam):
    r = evaluated(pol, 2)
    d = {}
    for p, q in PA:
        pivmod(d, gauge(r, p, q))
    check(len(d) == 142, "gauge dimension")
    check(pivmod(d, flatten(r)), "scalar")
    check(pivmod(d, flatten(evaluated(pol, 2, True))), "reparametrization")
    z = {j: (D[j % 12] - D[j // 144 % 12]) * v for j, v in flatten(r).items()}
    check(pivmod(d, z), "staggered")
    for k in range(3):
        m = Counter()
        for j, h, a, b, c, n in fam:
            if a + b + c == 1 and (a, b, c)[k]:
                m[j] += n * 2 ** h
        check(pivmod(d, m), "positive class")
    check(len(d) == 148, "dimension")


def enhanced(pol, fam):
    # Six factors, t-degree <= 36; Y and Z have degree <= 4 on a pair.
    B = 1 << 55
    check(2 * 12 * 3 * 130 ** 6 < B, "enhancement carry bound")
    r = matrix_at(pol, fam, B, 1, B ** 37, B ** 185)
    f = [1]
    for factor in ((-1, 1), (B, 1), (B ** 3, 1), (-B ** 4, 1), (B ** 4, -B ** 2, 1)):
        v = [0] * (len(f) + len(factor) - 1)
        for i, a in enumerate(f):
            for j, b in enumerate(factor):
                v[i+j] += a*b
        f = v
    check(f[0] == B ** 12, "constant")
    kink_p, kink_m = Counter(), Counter()
    for h, (i, j) in enumerate(PA):
        powers = {(i, j): 1}
        quotient = Counter()
        for c in f[1:]:
            for a, n in powers.items():
                quotient[a] += c*n
            nxt = defaultdict(int)
            for (a, b), v in powers.items():
                for k, n in r[12*a+b].items():
                    nxt[k] += v*n
            powers = clean(nxt)
        prod = Counter({(i, j): f[0]})
        for (a, b), v in clean(quotient).items():
            for k, n in r[12*a+b].items():
                prod[k] += v*n
        check(not clean(prod), "annihilator")
        for (a, b), n in r[h].items():
            if j == b:
                kink_p[a, i] += n * (-1) ** D[j]
        for (a, b), n in clean(quotient).items():
            if j == b:
                kink_m[a, i] -= n * (-1) ** D[j]
    check(clean(kink_p) == {(i, i): 1 for i in IX}, "positive kink")
    check(clean(kink_m) == {(i, i): B ** 8 for i in IX}, "negative kink")


def quick(pol, fam):
    # A wrong interpolation term must fail the equation itself, not a checksum.
    ybe(matrix_at(pol, fam, 2, 2, 3, 5))


def spectra(pol):
    trace = Counter()
    for (i, j), col in zip(PA, pol):
        for (a, b, k), n in col.items():
            if (a, b) == (j, i):
                trace[k] += (D[b] - D[j]) * n
    check(clean(trace) == {0: 24, 4: -24}, "flip trace")


def obstruction(pol, fam):
    # At t=2 the specialized base has maximal generic ranks. In the three
    # indicated zero rows the mixed quadratic term is diagonal and invertible.
    t = 2
    r = evaluated(pol, t)
    z = [{(a, b): (D[b] - D[i % 12]) * v for (a, b), v in c.items()} for i, c in enumerate(r)]
    for ell in range(3):
        m = [Counter() for pair in PA]
        for j, h, a, b, c, n in fam:
            if a + b + c == 1 and (a, b, c)[ell]:
                m[j // 144][PA[j % 144]] += n * t ** h
        mix = Counter()
        for perm in itertools.permutations((r, m, z)):
            for e in (0, 1):
                cur = {(0, 0, 0): 1}
                for k, op in enumerate(perm):
                    nxt = Counter()
                    for x, v in cur.items():
                        for y, u in braid(op, ((e+k) % 2,), x).items():
                            nxt[y] += v*u
                    cur = clean(nxt)
                for y, u in cur.items():
                    mix[y] += (1-2*e)*u
        check([mix[0, h, h] for h in (1, 2, 3)] == [6*int(j == ell) for j in range(3)], "mixed")


def symmetry(pol, fam):
    def permword(w):
        a = [0, 1, 2]
        for c in w:
            i, j = {"a": (0, 1), "b": (0, 2), "c": (1, 2)}[c]
            a[i], a[j] = a[j], a[i]
        return tuple(a)
    deg = [permword(W[i] + W[j]) for i, j in PA]
    for h, k, a, b, c, n in fam:
        check(deg[h // 144] == deg[h % 144], "group homogeneity")
    for i, col in enumerate(pol):
        for a, b, k in col:
            check(deg[i] == deg[12*a + b], "base group homogeneity")
    # On the diagonal of the parameter space, t and the common parameter have degree <= 4.
    B = 1 << 24
    r = matrix_at(pol, fam, B, B ** 5, B ** 5, B ** 5)
    for g in ("bac", "acb"):
        table = [normal(w.translate(str.maketrans("abc", g))) for w in W]
        for i, j in PA:
            lhs, rhs = Counter(), Counter()
            for (a, b), v in r[12*i+j].items():
                for p, m in table[a].items():
                    for q, n in table[b].items():
                        lhs[p, q] += v*m*n
            for p, m in table[i].items():
                for q, n in table[j].items():
                    for a, v in r[12*p+q].items():
                        rhs[a] += v*m*n
            check(clean(lhs) == clean(rhs), "diagonal equivariance")
    # An extra sign (-1)^degree per odd permutation cancels by even degree shifts.


def mutations():
    src = Path(__file__).read_text(encoding="ascii")
    with tempfile.TemporaryDirectory() as name:
        path = Path(name, "mutant.py")
        for entry in HEAD:
            old = "    " + str(entry) + ",\n"
            new = "    " + str(entry[:-1] + (entry[-1] + 1,)) + ",\n"
            check(src.count(old) == 1, "mutation location")
            path.write_bytes(src.replace(old, new).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + flags + [str(path), "--trial"], capture_output=True)
            check((p.returncode, p.stdout, p.stderr) == (1, b"REJECT braid\n", b""), "physical mutant")
    print("36/36 changed polynomial coefficients rejected by the nonlinear braid equation")


def main():
    pol, fam = matrix(), family()
    if sys.argv[1:] == ["--mutations"]:
        mutations()
        return
    if sys.argv[1:] == ["--trial"]:
        quick(pol, fam)
        return
    check(not sys.argv[1:], "arguments")
    algebra()
    quick(pol, fam)
    check(sum(len({(a, b) for a, b, k in c}) for c in pol) == 477, "sparsity")
    graded_proof(pol, fam)
    enhanced(pol, fam)
    spectra(pol)
    symmetry(pol, fam)
    tangent_lower(pol, fam)
    lower_rank(evaluated(pol, 2))
    obstruction(pol, fam)
    print("FK3: 12 basis elements; 477 entries; full exact polynomial braid equation")
    print("graded polynomial branch: 3 parameters; 2126 correction terms; degree in t <= 4")
    print("parity enhancement: both kinks; annulling polynomial of degree 6")
    print("linearized rank 20588/20736; degree-zero rank 3711/3748; gauge rank 142")
    print("H: dimension 4, weights 0:1 and 2:3; quadratic mixed obstruction rank 3")


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print("REJECT", err)
        sys.exit(1)
