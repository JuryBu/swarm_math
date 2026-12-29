import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class TestFailure(Exception):
    pass


def need(value, name):
    if not value:
        raise TestFailure(name)


def span(v):
    return max((abs(a) for a in v), default=0)


def cap(v, r):
    return sum(sorted((abs(a) for a in v), reverse=True)[:r])


def norm(v, n, r):
    return max(span(v), abs(sum(v[:n])), cap(v[n:], r))


def dot_distance(v, a, n, r):
    live = [v[i] for i in range(n) if i not in a]
    tail = [v[i] for i in range(n, len(v)) if i not in a]
    h = n - len(live)
    forced = abs(sum(live))
    return max(span(live), cap(tail, r), F(forced, h + 1))


def exact_residual(v, a, n):
    hot = [i for i in a if i < n]
    total = sum(v[i] for i in range(n) if i not in a)
    fill = -F(total, len(hot) + 1)
    return tuple((fill if i < n else 0) if i in a else x for i, x in enumerate(v))


def greedy(v, a):
    return min((abs(v[i]) for i in a), default=0) >= span(v[i] for i in range(len(v)) if i not in a)


def cut(a, b, n):
    k = len(b)
    tally = 0
    for i in range(n):
        tally += int(i in a) + int(i in b)
        if tally > k:
            return i, i + 1
        if tally == k:
            return i + 1, i + 1
    raise TestFailure("cut missing")


def side(v, a, left, right):
    u = tuple(0 if i in left and i in a else x for i, x in enumerate(v))
    y = tuple(-x if i in left and i in a else 0 for i, x in enumerate(v))
    d = a.intersection(right)
    return u, y, d


def branch(r, h, radius, d):
    if r <= 2 * radius + d:
        return 1
    if h >= radius:
        return 2
    return 3


def repair(f, z, a, b, start, radius):
    n = radius * radius
    hot = set(range(start, start + n))
    h = len(hot & a)
    r = len(a - b)
    w = [x if i not in b - a else f[i] for i, x in enumerate(z)]
    case = branch(r, h, radius, start + 1)
    if case != 1:
        signed = sum(f[i] for i in hot - a)
        fill = -F(signed, h) if case == 2 else 0
        for i in hot & a:
            w[i] = fill
    return case, tuple(w)


def one_scale(r):
    n = r * r
    v = (1,) * (n // 2) + (-1,) * (n // 2) + (0,) * n
    g = tuple(max(0, x) for x in v)
    lam = (1,) * n + (0,) * n
    f = v[:n] + (F(7, 8),) * n
    return norm(v, n, r), norm(g, n, r), norm(lam, n, r), dot_distance(f, set(range(n)), n, r)


def checks():
    need(span([1, -8, 3]) == 8 and span([]) == 0, "coordinate norm")
    need(cap([-8, 1, 5, -3], 2) == 13, "cap")
    need(norm((2, 2, -1, 4, -4), 3, 2) == 8, "tail norm")
    for r in (2, 4, 6, 8):
        need(one_scale(r) == (1, r * r // 2, r * r, F(7 * r, 8)), "calibration")
    # A nonconstant numerator exposes a wrong averaging denominator.
    v = (8, -2, 8, 4, -2, 3)
    for a in (set(), {1, 3}, {0, 3, 4, 5}, set(range(6))):
        w = exact_residual(v, a, 4)
        untouched = set(range(6)) - a
        need(all(w[i] == v[i] for i in untouched), "affine fibre")
        s = sum(v[i] for i in untouched if i < 4)
        need(all(w[i] == -F(s, 1 + len(a & {0, 1, 2, 3})) for i in a if i < 4), "barycentric lift")
        lo = max([0] + [abs(v[i]) for i in untouched if i < 4])
        tails = [abs(v[i]) for i in untouched if i >= 4]
        lo = max(lo, sum(tails), F(abs(s), 1 + len(a & {0, 1, 2, 3})))
        need(norm(w, 4, 2) == dot_distance(v, a, 4, 2) == lo, "dual lower bound")
        need(all(w[i] == 0 for i in a if i >= 4), "tail minimizer")
    need(greedy((2, -2, 1), {0}) and not greedy((2, -2, 1), {2}), "ties")
    need(branch(10, 7, 4, 2) == 1 and branch(11, 4, 4, 2) == 2, "branch boundary")
    need(branch(11, 3, 4, 2) == 3, "tail-count branch")
    tested = 0
    for r, h, expected in ((3, 2, 1), (12, 5, 2), (13, 2, 3)):
        radius, start, m = 4, 1, 16
        hot = list(range(start, start + radius * radius))
        a = set(hot[:h]) | set(range(17, 17 + m - h))
        common = sorted(a)[:m - r]
        b = set(common) | set(range(35, 35 + r))
        z = tuple(F((-1) ** i * (2 if i in a else 1), 4) for i in range(55))
        f = tuple((7 if i in a else F(1, 4)) if i in b else z[i] for i in range(55))
        need(greedy(f, a), "constructive test greediness")
        case, w = repair(f, z, a, b, start, radius)
        need(case == expected, "realized branch")
        need(all(f[i] == w[i] for i in range(55) if i not in a), "repair support")
        if case == 1:
            need(all(w[i] == z[i] for i in a), "small exchange")
        if case == 2:
            need(sum(w[i] for i in hot) == 0, "block cancellation")
        if case == 3:
            need(all(w[i] == 0 for i in set(hot) & a), "thin repair")
        tested += 1
    cut_count = 0
    for k in range(1, 7):
        sets = [set(a) for a in itertools.combinations(range(6), k)]
        for a, b in itertools.product(sets, repeat=2):
            l, j = cut(a, b, 6)
            left, right = set(range(l)), set(range(j, 6))
            need(len(a & left) == len(b & right) and len(a & right) == len(b & left), "cross counts")
            need(set(range(l, j)).issubset(a & b), "pivot")
            cut_count += 1
    u0 = (5, -2, 1, 7, -4, 3)
    a = {0, 3, 4, 5}
    for left, right in (({0, 1, 2, 3}, {4, 5}), ({4, 5}, {0, 1, 2, 3})):
        u, y, sel = side(u0, a, left, right)
        need(sel == right & a and len(sel) == 2 and greedy(u, sel), "opposite test")
        need(tuple(x - w for x, w in zip(u, y)) == u0, "competitor recovers input")
        need(all(u[i] == (0 if i in a else u0[i]) for i in left), "raw tail")
    pairs = 0
    for f in itertools.product((-1, 0, 1), repeat=6):
        for m in (4, 5):
            supports = [set(a) for a in itertools.combinations(range(6), m)]
            ds = [dot_distance(f, a, 4, 2) for a in supports]
            opt = min(ds)
            for a, dist in zip(supports, ds):
                if greedy(f, a):
                    w = exact_residual(f, a, 4)
                    need(norm(w, 4, 2) == dist and dist <= 14 * opt, "exact Chebyshev grid")
                    pairs += 1
    return (tested, cut_count, pairs)


# Each (old fragment, new fragment) replaces a single production line, not a check or expected output.
MUTATIONS = (
    ('max((abs(a) for a in v)', 'min((abs(a) for a in v)'),
    ('reverse=True)[:r]', 'reverse=False)[:r]'),
    ('reverse=True)[:r]', 'reverse=True)[:r+1]'),
    ('abs(sum(v[:n]))', 'abs(sum(v[:n-1]))'),
    ('cap(v[n:], r)', 'cap(v[n+1:], r)'),
    ('range(n) if i not in a]', 'range(n) if i in a]'),
    ('range(n, len(v)) if i not in a]', 'range(n, len(v)) if i in a]'),
    ('h = n - len(live)', 'h = n + len(live)'),
    ('forced = abs(sum(live))', 'forced = sum(abs(x) for x in live)'),
    ('F(forced, h + 1)', 'F(forced, h + 2)'),
    ('in a if i < n]', 'in a if i <= n]'),
    ('total = sum(v[i] for i in range(n) if i not in a)', 'total = sum(v[i] for i in range(n))'),
    ('fill = -F(total, len(hot) + 1)', 'fill = F(total, len(hot) + 1)'),
    ('(fill if i < n else 0)', '(fill if i < n else 1)'),
    (') >= span(v[i]', ') > span(v[i]'),
    ('k = len(b)', 'k = len(b) + 1'),
    ('tally += int(i in a) + int(i in b)', 'tally += int(i in a) + int(i not in b)'),
    ('return i, i + 1', 'return i, i'),
    ('return i + 1, i + 1', 'return i, i + 1'),
    ('u = tuple(0 if i in left and i in a', 'u = tuple(0 if i in right and i in a'),
    ('y = tuple(-x if i in left', 'y = tuple(x if i in left'),
    ('d = a.intersection(right)', 'd = a.intersection(left)'),
    ('if r <= 2 * radius + d:', 'if r < 2 * radius + d:'),
    ('if h >= radius:', 'if h > radius:'),
    ('hot = set(range(start, start + n))', 'hot = set(range(start + 1, start + n))'),
    ('r = len(a - b)', 'r = len(a & b)'),
    ('i not in b - a else f[i]', 'i not in b & a else f[i]'),
    ('signed = sum(f[i] for i in hot - a)', 'signed = sum(f[i] for i in hot)'),
    ('-F(signed, h) if case == 2', 'F(signed, h) if case == 2'),
    ('if case == 2 else 0', 'if case == 2 else 1'),
)


def flags():
    res = []
    if sys.flags.dont_write_bytecode:
        res.append("-B")
    if sys.flags.no_site:
        res.append("-S")
    res.extend(["-O"] * sys.flags.optimize)
    return res


def mutations():
    raw = Path(__file__).read_bytes()
    source, rest = raw.decode("ascii").split("# Each (old fragment,", 1)
    original = source.splitlines(True)
    with tempfile.TemporaryDirectory() as tmp:
        for k, (a, b) in enumerate(MUTATIONS):
            matches = [i for i, x in enumerate(original) if a in x]
            need(len(matches) == 1, "ambiguous mutation " + str(k))
            i = matches[0]
            lines = list(original)
            lines[i] = lines[i].replace(a, b)
            need(sum(x != y for x, y in zip(lines, original)) == 1, "physical diff")
            p = Path(tmp, "mutant_%02d.py" % k)
            p.write_bytes(("".join(lines) + "# Each (old fragment," + rest).encode("ascii"))
            env = dict(os.environ, CHECK_EXPECTED_FLAGS=",".join(flags()))
            run = subprocess.run([sys.executable] + flags() + [str(p)], capture_output=True, env=env)
            need(run.returncode == 1 and not run.stderr and run.stdout.startswith(b"FAIL check: "),
                 "not a clean mathematical kill " + str(k) + " " + str(run.stdout[:120]))
    return len(MUTATIONS)


def main():
    try:
        if "CHECK_EXPECTED_FLAGS" in os.environ and os.environ["CHECK_EXPECTED_FLAGS"] != ",".join(flags()):
            print("mode mismatch")
            return 2
        if sys.argv[1:] == ["--mutate"]:
            print("PASS physical single-line mathematical mutations: %d" % mutations())
        elif sys.argv[1:]:
            return 2
        else:
            print("PASS repair branches=%d balanced pairs=%d exact greedy fibres=%d" % checks())
        return 0
    except TestFailure as e:
        print("FAIL check: " + str(e))
        return 1


if __name__ == "__main__":
    sys.exit(main())
