"""Independent finite referee checks. No network, packages or cached author data."""
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Discrepancy(Exception):
    pass


def need(test, label):
    if not test:
        raise Discrepancy(label)


def dim(n):
    return (n * (n + 1)) // 2 - 1


def ch(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


def zero(cap):
    return [0] * (cap + 1)


def unit(cap):
    return [1] + [0] * cap


def poly(a, k):
    return a[k] if 0 <= k < len(a) else 0


def product(a, b, cap):
    c = zero(cap)
    for i, y in enumerate(a[:cap + 1]):
        if y:
            for j, z in enumerate(b[:cap - i + 1]):
                c[i + j] += y * z
    return c


def factors(a, lo, hi, invert=False):
    b = list(a)
    cap = len(a) - 1
    for h in range(lo, min(hi, cap) + 1):
        if invert:
            for j in range(h, cap + 1):
                b[j] += b[j - h]
        else:
            for j in range(cap, h - 1, -1):
                b[j] -= b[j - h]
    return b


def reflect(n, p, cap):
    # Never substitute zero for a missing, potentially nonzero, high coefficient.
    if n > 1:
        need(len(p) > (dim(n) - 1) // 2 or dim(n) // 2 >= cap, "reflection coverage")
    return [poly(p, dim(n) - j) for j in range(cap + 1)]


def cut(n, a):
    return [v if 2 * j < dim(n) else 0 for j, v in enumerate(a)]


def binary_rhs(n, P, cap):
    acc = zero(cap)
    for s in range(1, n):
        if s > 1 and dim(s) // 2 >= cap:
            continue
        a = reflect(s, P[s], cap)
        term = product(a, P[n - s], cap)
        term = factors(term, 2, s, True)
        term = factors(term, n - s + 1, n)
        acc = [x + y for x, y in zip(acc, term)]
    return acc


def binary(end, cap):
    P = [unit(cap), unit(cap)]
    for n in range(2, end + 1):
        p = cut(n, binary_rhs(n, P, cap))
        if n <= 13:
            appendix_check(n, p)
        P.append(p)
    return P


def composition(end, cap):
    # D[u,m] enumerates ordered sequences of u nonunit parts with total size m.
    # Adding v identical copies of a NEW part gives comb(u+v,v) interlacings.
    # Insert all remaining ones at the very end. Never call binary_rhs here.
    D = {(0, 0): unit(cap)}
    Q = [unit(cap), unit(cap)]
    for n in range(2, end + 1):
        series = zero(cap)
        for (u, m), a in D.items():
            if m <= n:
                weight = ch(n - m + u, u)
                series = [x + weight * y for x, y in zip(series, a)]
        v = cut(n, factors(series, 2, n))
        if n <= 13:
            appendix_check(n, v)
        Q.append(v)
        if dim(n) // 2 >= cap:
            continue
        h = factors(reflect(n, v, cap), 2, n, True)
        ordh = next((j for j, x in enumerate(h) if x), cap + 1)
        need(ordh >= n, "nonunit valuation")
        updated = {k: list(a) for k, a in D.items()}
        for (u, m), a in D.items():
            b = a
            for rep in range(1, min((end - m) // n, cap // ordh) + 1):
                b = product(b, h, cap)
                if not any(b):
                    break
                key = (u + rep, m + rep * n)
                row = updated.setdefault(key, zero(cap))
                weight = ch(u + rep, rep)
                for j, x in enumerate(b):
                    row[j] += weight * x
        D = updated
    return Q


# Plain coefficient vectors from the public arXiv v2 Appendix. First index is t^0.
APP = [
    (
        "1 "
    ),
    (
        "1 "
    ),
    (
        "1 0 1 "
    ),
    (
        "1 0 2 1 "
    ),
    (
        "1 0 3 2 2 1 2 "
    ),
    (
        "1 0 4 3 5 5 6 5 4 1 "
    ),
    (
        "1 0 5 4 9 11 15 15 20 13 12 9 9 1 "
    ),
    (
        "1 0 6 5 14 19 29 35 50 51 55 55 58 43 38 30 16 5 "
    ),
    (
        "1 0 7 6 20 29 49 67 103 123 160 178 213 212 229 215 202 162 137 109 83 35 "
    ),
    (
        "1 0 8 7 27 41 76 114 186 248 354 445 569 666 797 867 944 968 972 938 888 767 624 539 420 277 "
        "138 "
    ),
    (
        "1 0 9 8 35 55 111 179 308 446 683 931 1284 1639 2131 2554 3068 3516 3978 4299 4620 4722 4738 "
        "4655 4443 4047 3552 2937 2514 2029 1484 873 265 "
    ),
    (
        "1 0 10 9 44 71 155 265 479 742 1202 1749 2561 3511 4828 6255 8049 9969 12172 14362 16721 18888 "
        "20965 22755 24178 25133 25498 25195 24670 23456 21772 19414 16711 14123 12023 9482 6833 4006 "
        "1317 "
    ),
    (
        "1 0 11 10 54 89 209 375 710 1165 1980 3043 4692 6807 9838 13505 18404 24159 31296 39361 48823 "
        "58981 70278 81886 93869 105612 116901 126688 135618 142267 147027 148755 147909 144539 139430 "
        "131305 120931 108095 93604 80199 68481 55663 42067 27881 13597 "
    ),
]


def appendix_check(n, a):
    v = list(map(int, APP[n - 1].split()))
    need(len(a) >= len(v), "appendix coverage")
    need(a == v + [0] * (len(a) - len(v)), "appendix row " + str(n))


def digest(obj):
    b = json.dumps(obj, separators=(",", ":")).encode("ascii")
    return hashlib.sha256(b).hexdigest()


def replay():
    cap, last, imax = 45, 57, 36
    P = binary(last, cap)
    Q = composition(last, cap)
    need(P == Q, "independent polynomial engines")
    appendix_check(1, P[1])
    for n in range(2, 14):
        d = dim(n)
        rhs = binary_rhs(n, P, d)
        need(all(poly(P[n], j) - poly(P[n], d - j) == rhs[j] for j in range(d + 1)), "full equation")
    h = {s: factors(reflect(s, P[s], imax), 2, s, True) for s in range(2, imax + 1)}
    for s, a in h.items():
        need(not any(a[:s]) and min(a) >= 0, "h sign and valuation")
    rows = []
    lemma, newton, boundary, evals = 0, 0, 0, 0
    for i in range(imax + 1):
        degree = i // 2
        diff = [P[n][i] for n in range(i, i + degree + 1)]
        row = []
        while diff:
            row.append(diff[0])
            diff = [y - x for x, y in zip(diff, diff[1:])]
        rows.append(row)
        for n in range(i, last + 1):
            value = sum(v * ch(n - i, k) for k, v in enumerate(row))
            need(value == P[n][i], "Newton extrapolation")
            evals += 1
        for n in range(i + 1, last + 1) if i else ():
            total = sum(h[s][j] * P[n - s][i - j] for s in range(2, i + 1) for j in range(s, i + 1))
            need(P[n][i] - P[n - 1][i] == total, "lemma 1")
            lemma += 1
        for k in range(1, degree + 1):
            a = 0
            for s in range(2, i + 1):
                for j in range(s, i + 1):
                    if h[s][j]:
                        inner = sum(x * ch(j + 1 - s, l - k + 1) for l, x in enumerate(rows[i - j]))
                        a += h[s][j] * inner
            need(a == row[k], "Newton recurrence")
            need(a >= ch(degree - 1, k - 1), "Pascal lower bound")
            if i >= 4:
                prev = rows[i - 2]
                need(a >= poly(prev, k - 1) + poly(prev, k), "one-step lower bound")
            newton += 1
        if i >= 2:
            side = P[i - 1][i] - 1 + poly(P[i], dim(i) - i)
            side += sum(h[s][j] * P[i - s][i - j] for s in range(2, i) for j in range(s, i + 1))
            need(side == row[0], "boundary equation")
            need(row[-1] == (degree if i % 2 else 1), "old leading coefficient")
            boundary += 1
        if i >= 4:
            need(row[0] >= rows[i - 2][0], "diagonal step")
    zeros = [(i, k) for i, row in enumerate(rows) for k, v in enumerate(row) if v == 0]
    need(zeros == [(1, 0), (2, 0), (3, 0), (4, 0)], "exact zeros")
    need(all(min(row) >= 0 for row in rows), "positivity")
    need([a[0] for a in rows[:7]] == [1, 0, 0, 0, 0, 1, 6], "diagonal seeds")
    print("APPENDIX=13; FULL_EQUATION=12; INDEPENDENT_PREFIXES=57 through degree 45")
    print("LEMMA=%s; NEWTON=%s; BOUNDARY=%s; EVALUATIONS=%s" % (lemma, newton, boundary, evals))
    print("ROW_COUNT=%s; COEFFICIENTS=%s; ZEROS=%s" % (len(rows), sum(map(len, rows)), zeros))
    print("APPENDIX_VECTORS_SHA256=" + digest([list(map(int, a.split())) for a in APP]))
    print("PREFIXES_SHA256=" + digest(P[1:]))
    print("ROWS_SHA256=" + digest(rows))
    for i, row in enumerate(rows):
        print("i=%d: %s" % (i, " ".join(map(str, row))))


# Every pair changes one expression on a different executable source line.
CHANGES = [
    ("(n * (n + 1)) // 2 - 1", "(n * (n + 1)) // 2"),
    ("if 0 <= k <= n else", "if 0 < k <= n else"),
    ("return [1] + [0] * cap", "return [2] + [0] * cap"),
    ("if 0 <= k < len(a) else", "if 0 < k < len(a) else"),
    ("c[i + j] += y * z", "c[i + j] -= y * z"),
    ("range(lo, min(hi, cap) + 1)", "range(lo + 1, min(hi, cap) + 1)"),
    ("b[j] += b[j - h]", "b[j] -= b[j - h]"),
    ("b[j] -= b[j - h]", "b[j] += 2 * b[j - h]"),
    ("poly(p, dim(n) - j)", "poly(p, dim(n) - j - 1)"),
    ("if 2 * j < dim(n) else", "if 2 * j + 1 < dim(n) else"),
    ("for s in range(1, n):", "for s in range(2, n):"),
    ("product(a, P[n - s], cap)", "product(a, P[s], cap)"),
    ("term = factors(term, 2, s, True)", "term = factors(term, 2, s - 1, True)"),
    ("term = factors(term, n - s + 1, n)", "term = factors(term, n - s + 2, n)"),
    ("acc = [x + y for x, y", "acc = [x - y for x, y"),
    ("if m <= n:", "if m < n:"),
    ("weight = ch(n - m + u, u)", "weight = ch(n - m, u)"),
    ("x + weight * y for x, y", "x + (weight + 1) * y for x, y"),
    ("v = cut(n, factors(series, 2, n))", "v = cut(n, factors(series, 3, n))"),
    ("h = factors(reflect(n, v, cap), 2, n, True)", "h = factors(reflect(n, v, cap), 3, n, True)"),
    ("(end - m) // n, cap // ordh", "(end - m) // n, cap // (ordh + 30)"),
    ("b = product(b, h, cap)", "b = product(a, h, cap)"),
    ("key = (u + rep, m + rep * n)", "key = (u + 1, m + rep * n)"),
    ("weight = ch(u + rep, rep)", "weight = ch(u + rep, 0)"),
    ("row[j] += weight * x", "row[j] += (weight + 1) * x"),
    ("poly(P[n], d - j) == rhs[j]", "poly(P[n], d - j - 1) == rhs[j]"),
    ("reflect(s, P[s], imax), 2, s, True", "reflect(s, P[s], imax), 2, s - 1, True"),
    ("diff = [P[n][i] for n", "diff = [P[n][max(0, i - 1)] for n"),
    ("row.append(diff[0])", "row.append(diff[-1])"),
    ("diff = [y - x for x, y", "diff = [x - y for x, y"),
    ("value = sum(v * ch(n - i, k)", "value = sum(v * ch(n - i + 1, k)"),
    ("h[s][j] * P[n - s][i - j]", "h[s][j] * P[n - s + 1][i - j]"),
    ("P[n][i] - P[n - 1][i] == total", "P[n][i] + P[n - 1][i] == total"),
    ("ch(j + 1 - s, l - k + 1)", "ch(j - s, l - k + 1)"),
    ("a += h[s][j] * inner", "a += (h[s][j] + 1) * inner"),
    ("P[i - 1][i] - 1 + poly", "P[i - 1][i] + poly"),
    ("side += sum(h[s][j] * P[i - s]", "side -= sum(h[s][j] * P[i - s]"),
]


def flags():
    return (sys.flags.optimize, sys.flags.no_site, sys.flags.dont_write_bytecode)


def mutate():
    text = Path(__file__).read_bytes().decode("ascii")
    section = text.index("# Every pair changes")
    code, tail = text[:section], text[section:]
    modes = (["-B"] if sys.flags.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    modes.extend(["-O"] * sys.flags.optimize)
    env = dict(os.environ, REFEREE_FLAGS=repr(flags()))
    kinds = []
    sites = set()
    with tempfile.TemporaryDirectory() as directory:
        def run(copy):
            return subprocess.run([sys.executable] + modes + [str(copy), "--child"], env=env, capture_output=True)
        control = Path(directory).joinpath("control.py")
        control.write_bytes(text.encode("ascii"))
        control_result = run(control)
        need(control_result.returncode == 0 and not control_result.stderr, "clean subprocess")
        for index, (old, new) in enumerate(CHANGES):
            need(code.count(old) == 1 and old != new, "ambiguous edit " + str(index + 1))
            line = code[:code.index(old)].count("\n") + 1
            need(line not in sites, "duplicate source site")
            sites.add(line)
            candidate = code.replace(old, new, 1) + tail
            changed = sum(x != y for x, y in zip(text.splitlines(), candidate.splitlines()))
            need(changed == 1 and len(text.splitlines()) == len(candidate.splitlines()), "physical edit")
            child = Path(directory).joinpath("m%02d.py" % (index + 1))
            child.write_bytes(candidate.encode("ascii"))
            r = run(child)
            reason = r.stdout.decode("utf-8").strip()
            if r.returncode != 73 or r.stderr or not reason.startswith("COUNTERCHECK:"):
                info = (index + 1, r.returncode, reason[:96], r.stderr)
                raise Discrepancy("bad kill %d: exit %d; %s; %s" % info)
            kinds.append(reason)
            print("M%02d line=%d %s" % (index + 1, line, reason))
    print("MUTATIONS_KILLED=%d/%d; CLEAN_SUBPROCESS=PASS; CHILD_MODE_VERIFIED=YES" % (len(kinds), len(CHANGES)))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif sys.argv[1:] in ([], ["--child"]):
            if sys.argv[1:]:
                if os.environ.get("REFEREE_FLAGS") != repr(flags()):
                    sys.exit(89)
            replay()
        else:
            sys.exit("usage: verify_blind_audit.py [--mutate]")
    except Discrepancy as err:
        print("COUNTERCHECK:" + str(err))
        sys.exit(73)
