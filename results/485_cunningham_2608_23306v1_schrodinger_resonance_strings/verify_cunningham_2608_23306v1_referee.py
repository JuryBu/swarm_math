"""Blind finite algebra checks, not a scattering-theory or priority oracle."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from collections import defaultdict
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(ok, name):
    if not ok:
        raise ValueError("CHECK:" + name)


def bit(s, j):
    return (s >> j) & 1 if j >= 0 else 0


def polys(n):
    # Polynomial over Z in independent site variables a_j, Laurent phase variable u.
    # x_j=4**j separates all {-1,0,1} endpoint exponent vectors, even after comparison.
    aa = {}
    bb = {(0, 0): 1}
    for j in range(n + 1):
        p = 4 ** j
        hi = 1 << j
        na, nb = defaultdict(int, aa), defaultdict(int, bb)
        for (m, e), v in aa.items():
            na[m + hi, e] += v
            nb[m + hi, e + p] -= v
        for (m, e), v in bb.items():
            na[m + hi, e - p] += v
            nb[m + hi, e] -= v
        aa, bb = na, nb
    return {key: v for key, v in bb.items() if v}


def enum_poly(n):
    out = defaultdict(int)
    for s in range(1 << n):
        changes, bdiag, exponent, runs = 0, 0, 0, 0
        for j in range(n + 1):
            pre, post = bit(s, j - 1), bit(s, j)
            if pre != post:
                changes |= 1 << j
                exponent += (pre - post) * 4 ** j
                runs += post
            elif not pre:
                bdiag |= 1 << j
        nonswitch = ((1 << (n + 1)) - 1) ^ changes
        m = nonswitch
        while True:
            flips = bin(m & bdiag).count("1")
            out[m | changes, exponent] += (-1) ** (runs + flips)
            if not m:
                break
            m = (m - 1) & nonswitch
    return {key: val for key, val in out.items() if val}


def plus(a, b):
    return (a[0] + b[0], a[1] + b[1])


def neg(a):
    return (-a[0], -a[1])


def mult(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def times(c, a):
    return (c * a[0], c * a[1])


def amplitudes():
    # Numeric-but-exact independent check of the interface laws, including nonreal C.
    one = (Q(1), Q(0))
    for c in ((Q(-4), Q(0)), (Q(2), Q(-3)), (Q(0), Q(5))):
        h, z, b, ph = Q(2, 7), Q(5, 3), 3, Q(3, 2)
        a = mult(c, (0, -Q(h ** b, 2 * z)))
        for v, w in ((one, (0, 0)), ((0, 0), one)):
            # ph stands for exp(izx/h), arbitrary nonzero specialization.
            left, right = times(ph, v), times(Q(1, ph), w)
            val = plus(left, right)
            dv = times(Q(1, ph), mult(a, val))
            dw = times(-ph, mult(a, val))
            next_l, next_r = times(ph, plus(v, dv)), times(Q(1, ph), plus(w, dw))
            jump = plus(plus(next_l, neg(next_r)), neg(plus(left, neg(right))))
            need(plus(next_l, next_r) == val, "continuity")
            need(mult((0, Q(z, h)), jump) == times(h ** (b - 1), mult(c, val)), "derivative")


def transfer():
    amplitudes()
    sizes = []
    for n in range(1, 6):
        poly = polys(n)
        need(poly == enum_poly(n), "formal transfer product")
        sizes.append(len(poly))
    need(len(sizes) == 5, "matrix coverage")
    return sizes


def lengths(x, b, s):
    n = len(x) - 1
    l = 2 * sum((x[k + 1] - x[k]) * bit(s, k) for k in range(n))
    c = sum(b[j] * abs(bit(s, j) - bit(s, j - 1)) for j in range(n + 1))
    return (l, c)


def chordlines(x, b):
    out = {0: (0, 0)}
    for i, j in itertools.combinations(range(len(x)), 2):
        key = (1 << j) - (1 << i)
        out[key] = (2 * (x[j] - x[i]), b[i] + b[j])
    return out


def best(rows, t):
    scores = {k: t * l - c for k, (l, c) in rows.items()}
    v = max(scores.values())
    return v, {k for k in scores if scores[k] == v}


def arrangement(rows):
    cuts = {Q(0)}
    for (a, b), (c, d) in itertools.combinations(rows.values(), 2):
        if a != c:
            q = Q(b - d, a - c)
            if q > 0:
                cuts.add(q)
    cs = sorted(cuts)
    return sorted(cuts | {Q(a + b, 2) for a, b in zip(cs, cs[1:])} | {cs[-1] + 1})


def geom(x, b):
    n = len(x) - 1
    full = {s: lengths(x, b, s) for s in range(1 << n)}
    chords = chordlines(x, b)
    for s, pair in full.items():
        if s in chords:
            need(chords[s] == pair, "chord coordinates")
        else:
            extent = (1 << s.bit_length()) - (s & -s)
            l, c = chords[extent]
            need(l > pair[0] and c < pair[1], "strict hull")
    for a, (l, c) in full.items():
        for d, (m, k) in full.items():
            lu, cu = full[a | d]
            li, ci = full[a & d]
            need(lu + li == l + m, "modular length")
            need(c + k >= ci + cu, "cut submodular")
            sigma, tau = Q(2, 3), Q(7, 5)
            gain = sigma * (li - l) + tau * (lu - m) + c + k - ci - cu
            need(gain >= (tau - sigma) * full[a & ~d][0], "cross-level inequality")
    prev = {0}
    pieces = []
    corners = []
    for t in arrangement(chords):
        val, allwin = best(full, t)
        need(best(chords, t) == (val, allwin), "all paths vs chords")
        u = [2 * t * v - k for v, k in zip(x, b)]
        d = [-2 * t * v - k for v, k in zip(x, b)]
        need(val == max(0, max(u) + max(d)), "separable support")
        if val > 0:
            seps = {(1 << j) - (1 << i) for i in range(n + 1) for j in range(n + 1)
                    if u[j] == max(u) and d[i] == max(d)}
            need(seps == allwin, "all endpoint ties")
        need(all((p & w) == p for p in prev for w in allwin), "nested faces")
        prev = allwin
        if len({full[k][0] for k in allwin}) > 1:
            corners.append(t)
        else:
            need(len(allwin) == 1, "hidden coincident path")
            winner = next(iter(allwin))
            if winner and (not pieces or pieces[-1] != winner):
                pieces.append(winner)
    spans = [bin(s).count("1") for s in pieces]
    need(len(corners) == len(spans) <= n, "corner budget")
    need(all(a < b for a, b in zip(spans, spans[1:])), "strict span")
    need(pieces[-1] == (1 << n) - 1, "terminal path")
    return corners


def geometry():
    x = (0, 1, 2, 3)
    b = (5, 1, 1, 5)
    need(geom(x, b) == [1, 2], "simultaneous jumps")
    need(best(chordlines(x, b), 2)[1] == {2, 3, 6, 7}, "four tied chords")
    # The two equal-length, equal-cost, single-switch-pair terms cancel at leading order.
    c = (1, 1, 1, -1)
    need(c[0] * c[2] + c[1] * c[3] == 0, "interior cancellation")
    cases = [(x, b), (x, (2, 2, 2, 2)), ((-3, 0, 1, 4, 10), (2, 5, 3, 1, 8)),
             ((Q(-1, 3), Q(1, 5), Q(5, 2)), (Q(4, 5), Q(7, 9), Q(1, 2))),
             ((0, 1, 3, 4, 7, 10), (3, 1, 4, 2, 5, 2))]
    for b in itertools.product((1, 3, 6), repeat=4):
        cases.append((x, b))
    for xx, bb in cases:
        geom(xx, bb)
    return len(cases)


def sharp():
    visits = [0, 0, 0, 0]
    for n in range(1, 21):
        x = tuple(range(n + 1))
        b = tuple(2 + 6 * j * j for j in x)
        corners = [5] + [3 * (2 * j - 1) for j in range(2, n + 1)]
        cs = chordlines(x, b)
        full = {s: lengths(x, b, s) for s in range(1 << n)} if n <= 10 else None
        paths = [cs] if full is None else [cs, full]
        classes = {(j - i, i * i + j * j) for i, j in itertools.combinations(x, 2)}
        need(len(classes) == n * (n + 1) // 2, "coincidence-free")
        for k, rows in enumerate(paths):
            visits[k] += len(rows)
            prev = 0
            for j, t in enumerate(corners, 1):
                lo, hi = (1 << (j - 1)) - 1, (1 << j) - 1
                need(best(rows, t)[1] == {lo, hi}, "two exposed ties")
                need(best(rows, Q(prev + t, 2))[1] == {lo}, "open chamber")
                prev = t
                visits[2 + k] += 1
            tail = (1 << n) - 1
            need(best(rows, prev + 1)[1] == {tail}, "tail winner")
            need(all(l < rows[tail][0] for s, (l, c) in rows.items() if s != tail), "tail slope")
            need(best(rows, 0)[1] == {0}, "initial winner")
            # Affine differences keep sign between verified ends; no untested interior crossing.
    need(visits == [1560, 2046, 210, 55], "sharp coverage")
    return visits


def run_group(name):
    return {"T": transfer, "G": geometry, "S": sharp}[name]()


MUTATIONS = [
    ("T", "bb = {(0, 0): 1}", "bb = {(0, 0): -1}"),
    ("T", "p = 4 ** j", "p = 3 ** j"),
    ("T", "hi = 1 << j", "hi = 2 << j"),
    ("T", "na[m + hi, e] += v", "na[m + hi, e] -= v"),
    ("T", "nb[m + hi, e + p] -= v", "nb[m + hi, e + p] += v"),
    ("T", "na[m + hi, e - p] += v", "na[m + hi, e + p] += v"),
    ("T", "nb[m + hi, e] -= v", "nb[m + hi, e] += v"),
    ("T", "aa, bb = na, nb", "aa, bb = nb, na"),
    ("T", "if pre != post:", "if pre == post:"),
    ("T", "changes |= 1 << j", "changes |= 2 << j"),
    ("T", "(pre - post) * 4 ** j", "(post - pre) * 4 ** j"),
    ("T", "runs += post", "runs += 0"),
    ("T", "elif not pre:", "elif pre:"),
    ("T", "bdiag |= 1 << j", "bdiag |= 2 << j"),
    ("T", "bin(m & bdiag)", "bin(m | bdiag)"),
    ("T", "m | changes, exponent", "m & changes, exponent"),
    ("T", "m = nonswitch", "m = 0"),
    ("T", "a[0] * b[0] - a[1] * b[1]", "a[0] * b[0] + a[1] * b[1]"),
    ("T", "a[0] * b[1] + a[1] * b[0]", "a[0] * b[1] - a[1] * b[0]"),
    ("T", "-Q(h ** b, 2 * z)", "Q(h ** b, 2 * z)"),
    ("T", "dv = times(Q(1, ph),", "dv = times(ph,"),
    ("T", "dw = times(-ph,", "dw = times(ph,"),
    ("T", "h ** (b - 1), mult(c, val)", "h ** (b + 1), mult(c, val)"),
    ("G", "l = 2 * sum(", "l = 3 * sum("),
    ("G", "abs(bit(s, j) - bit(s, j - 1))", "abs(bit(s, j) + bit(s, j - 1))"),
    ("G", "(2 * (x[j] - x[i]), b[i] + b[j])", "(2 * (x[j] - x[i]), b[i] - b[j])"),
    ("G", "2 * (x[j] - x[i]), b[i]", "2 * (x[j] + x[i]), b[i]"),
    ("G", "t * l - c for k,", "t * l + c for k,"),
    ("G", "v = max(scores.values())", "v = min(scores.values())"),
    ("G", "q = Q(b - d, a - c)", "q = Q(d - b, a - c)"),
    ("G", "if q > 0:", "if q < 0:"),
    ("G", "lu, cu = full[a | d]", "lu, cu = full[a & d]"),
    ("G", "li, ci = full[a & d]", "li, ci = full[a | d]"),
    ("G", "c + k >= ci + cu", "c + k <= ci + cu"),
    ("G", "gain = sigma * (li - l)", "gain = tau * (li - l)"),
    ("G", "full[a & ~d][0]", "full[d & ~a][0]"),
    ("G", "[2 * t * v - k for", "[2 * t * v + k for"),
    ("G", "[-2 * t * v - k for", "[-2 * t * v + k for"),
    ("G", "(p & w) == p", "(p & w) == w"),
    ("G", "bin(s).count(\"1\") for s in pieces", "s.bit_length() for s in pieces"),
    ("S", "2 + 6 * j * j", "2 + 5 * j * j"),
    ("S", "corners = [5] +", "corners = [3] +"),
    ("S", "3 * (2 * j - 1)", "3 * (2 * j + 1)"),
    ("S", "(j - i, i * i + j * j)", "(j - i, j * j - i * j - j * (j - i))"),
    ("S", "{lo, hi}, \"two exposed ties\"", "{hi}, \"two exposed ties\""),
    ("S", "Q(prev + t, 2)", "Q(prev + t, 1)"),
    ("S", "if n <= 10 else None", "if n < 10 else None"),
    ("S", "prev = t", "prev = t + 20"),
    ("S", "best(rows, prev + 1)", "best(rows, prev - 1)"),
    ("S", "best(rows, 0)[1]", "best(rows, 6)[1]"),
]

def physical():
    raw = Path(__file__).read_bytes()
    source = raw.decode("ascii")
    need(b"\r" not in raw and raw.endswith(b"\n"), "LF")
    need(max(map(len, source.splitlines())) <= 115, "width")
    need(not source.startswith("#!"), "shebang")
    tree = ast.parse(source)
    need(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "forbidden AST")
    for n in ast.walk(tree):
        if isinstance(n, ast.Constant):
            need(not isinstance(n.value, (float, complex)), "inexact literal")
        if isinstance(n, ast.Call):
            need(getattr(n.func, "attr", "") != "write_text", "write_text")
    body, suffix = source.split("\nMUTATIONS = ", 1)
    targets = set()
    for group, old, new in MUTATIONS:
        need((old, new) not in targets and old != new and body.count(old) == 1, "mutation unique")
        targets.add((old, new))
    need(len(targets) >= 40, "mutation coverage")
    with tempfile.TemporaryDirectory() as tmp:
        for i, (group, old, new) in enumerate(MUTATIONS, 1):
            child = Path(tmp, "mutant_%02d.py" % i)
            data = body.replace(old, new) + "\nMUTATIONS = " + suffix
            child.write_bytes(data.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + ["-O"] * sys.flags.optimize
            r = subprocess.run(args + [str(child), "--only", group], capture_output=True, timeout=120)
            if r.returncode != 1 or b"ValueError: CHECK:" not in r.stderr or b"SyntaxError" in r.stderr:
                raise RuntimeError("mutant %02d %s rc=%s %r" % (i, old, r.returncode, r.stderr[-200:]))
    return len(targets)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--only":
        run_group(sys.argv[2])
        return
    need(len(sys.argv) == 1, "arguments")
    print("CPython %s" % sys.version.split()[0])
    print("formal polynomial monomial counts N=1..5:", transfer())
    print("degenerate and exact configurations:", geometry())
    print("sharpness [chord rows, path rows, chord faces, path faces]:", sharp())
    killed = physical()
    print("physical semantic mutants rejected: %d/%d" % (killed, len(MUTATIONS)))
    print("PASS")


if __name__ == "__main__":
    main()
