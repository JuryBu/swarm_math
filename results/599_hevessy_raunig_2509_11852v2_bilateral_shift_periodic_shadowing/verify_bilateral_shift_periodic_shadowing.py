import subprocess
import sys
import tempfile
from fractions import Fraction as F
from itertools import product
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disagrees(Exception):
    pass


def check(ok, label):
    if not ok:
        raise Disagrees(label)


def profile(kind, j):
    if kind == "contract":
        return F(2) ** (-j)
    if kind == "expand":
        return F(2) ** j
    if kind == "out":
        return F(2) ** (-abs(j))
    if kind == "in":
        return F(2) ** abs(j)
    if kind == "slow":
        return F(1, (1 + abs(j)) ** 2)
    if kind == "grow":
        return F(1 + abs(j))
    if kind == "flat":
        return F(1)
    if kind == "neutral":
        return F(2) ** (-max(0, j + 1))
    if kind == "blocks":
        return F(2) ** (-abs(j)) * (1 + ((abs(j) // 3 + j) % 3))
    raise ValueError(kind)


def prod(xs):
    val = F(1)
    for v in xs:
        val *= v  # product
    return val


def mass(q, a, b):
    return sum((q[j] for j in range(a, b + 1)), F())


def weight(q, j):
    return F(q[j], q[j - 1])  # adjacent


def cap(q, k, l, m):
    a = mass(q, l, m)  # right mass
    b = mass(q, k - 1, l - 1)  # left mass
    return F(min(a, b), q[l])  # peak


def loop(q, k, l, m):
    a, b = mass(q, l, m), mass(q, k - 1, l - 1)
    top = min(a, b)
    v = F()
    hit = None
    for j in range(m, k - 2, -1):
        err = F(top, a) if j >= l else -F(top, b)  # split errors
        v = weight(q, j + 1) * v + err  # transport
        if j == l:
            hit = v
    return hit, v


def repaired(q, k, l, m, eps, delta):
    def w(i):
        return weight(q, i)
    ahead = prod(w(j) for j in range(l + 1, m + 1))  # lead product
    debt = sum(F(1, prod(w(j) for j in range(s + 1, m + 1))) for s in range(l, m))  # left to mark
    beyond = prod(w(j) for j in range(k, l + 1))  # terminal product
    fees = sum(prod(w(j) for j in range(k, s + 1)) for s in range(k, l))  # mark to left
    return F(eps, ahead) - delta * debt - delta, beyond * eps - delta * fees - delta  # separate slacks


def printed(q, k, l, eps, delta):
    lead = prod(weight(q, j) for j in range(k, l + 1))
    rows = range(k - l + 2)  # printed upper endpoint included
    charge = sum(prod(weight(q, k - t) for t in range(i + 1)) for i in rows)
    return abs(lead * eps - delta * charge) >= delta


def normpower(vec, p):
    if not p:
        return max((abs(x) for x in vec), default=0)  # max norm
    return sum(abs(x) ** p for x in vec)  # powered norm


def term(q, j, h, val):
    return F(q[j + h], q[j]) * val  # transfer


def wave(t, j):
    return F((t * t + 3 * j + j * j + t * j) % 11 - 5, 3)


def force(q, t, j):
    return wave(t, j) - weight(q, j + 1) * wave(t - 1, j + 1)  # arriving defect


def projected(q, t, j, h):
    src = term(q, j, h, wave(t - h, j + h))
    past = sum(term(q, j, i, force(q, t - i, j + i)) for i in range(h))  # past lag
    dst = term(q, j, -h, wave(t + h, j - h))
    future = sum(term(q, j, -i, force(q, t + i, j - i)) for i in range(1, h + 1))  # future lag
    return src + past, dst - future  # two boundaries


def split_input(q, t, j, h):
    def sig(s, a):
        return F((s % 5 + 3 * a) % 7 - 3)
    past = sum(term(q, j, i, sig(t - i, j + i)) for i in range(h) if j + i <= 0)  # input minus
    future = sum(term(q, j, -i, sig(t + i, j - i)) for i in range(1, h + 1) if j - i > 0)  # input plus
    return past - future  # Green sign


def diagonal(q, rows, h, vec, out):
    support = {j + h for j in rows} if out else set(rows)  # domain
    src = dict(zip(sorted(support), vec))
    dest = sorted(rows) if out else sorted(j - h for j in rows)  # range
    return [term(q, j, h, src[j + h]) for j in dest]


def operator_tests(q):
    n = 0
    for rows, h, out in product(((-4, -2, 0), (1, 2, 4)), (-3, -1, 0, 2), (False, True)):
        idx = rows if out else [i - h for i in rows]
        size = max(F(q[i + h], q[i]) for i in idx)
        vecs = [v for v in product((-1, 0, 2), repeat=3) if any(v)]
        imgs = [diagonal(q, rows, h, v, out) for v in vecs]
        for p in (0, 1, 2, 3, 5):
            ratios = [F(normpower(img, p), normpower(v, p)) for v, img in zip(vecs, imgs)]
            check(max(ratios) == size ** max(1, p), "attained operator norm")
            n += 1
    return n


def signs_and_reflect(q):
    # General phases are powers of the unit imaginary, stored as exponents modulo four.
    phase = {j: (j * j + 3 * j + 1) % 4 for j in range(-11, 12)}
    d = {0: 0}
    for i in range(1, 10):
        d[i] = (d[i - 1] - phase[i]) % 4  # phase up
    for i in range(0, -10, -1):
        d[i - 1] = (d[i] + phase[i]) % 4  # phase down
    for j in range(-8, 8):
        check((phase[j + 1] + d[j + 1] - d[j]) % 4 == 0, "phase conjugacy")
        for h in (1, 2, 3):
            factors = [weight(q, -s) for s in range(j, j + h)]  # reflection
            check(prod(factors) == F(q[-j], q[-j - h]), "forward reflection")


def families():
    for kind in ("contract", "expand", "out", "in", "flat", "neutral", "slow", "grow", "blocks"):
        yield kind, {j: profile(kind, j) for j in range(-26, 27)}


def finite_medians():
    count = 0
    for raw in product((1, 2, 5), repeat=6):
        q = dict(enumerate(raw))
        left = [mass(q, 0, j - 1) for j in range(6)]
        right = [mass(q, j, 5) for j in range(6)]
        cut = [a <= b for a, b in zip(left, right)]
        check(cut == sorted(cut, reverse=True), "one switch only")
        bound = max(F(min(left[j], right[j]), q[j]) for j in range(6))
        c = bound + 2
        rho = 1 - F(1, c)  # tail step
        for j in range(6):
            for i in (range(j + 1) if cut[j] else range(j, 6)):
                check(F(q[i], q[j]) <= c * rho ** abs(i - j), "median geometric envelope")
        count += 1
    return count


def crossings():
    count = 0
    for _, q in families():
        for l in range(-2, 3):
            for budget in (F(1, 3), F(7, 3), F(13, 7), F(4)):
                mark = q[l] * budget
                ms = [m for m in range(l, 6) if mass(q, l, m) > mark]
                ks = [k for k in range(l, -6, -1) if mass(q, k - 1, l - 1) > mark]
                if not ms or not ks:
                    continue
                a, b = repaired(q, ks[0], l, ms[0], budget, 1)
                check(0 <= a + 1 < 1 and 0 <= b + 1 < 1, "both first crossing moduli")
                count += 1
    return count


def packet_test():
    q = {j: F(2) ** (-abs(j)) for j in range(-12, 13)}

    def path(t, j):
        return F(((j * j + (t % 3) * (2 * j + 1)) % 9) - 4) if abs(j) <= 5 else F()

    # At the peak profile use the left for j<0, the right for j>=0: products are exactly 2^-h.
    for t, p in product(range(3), (0, 1, 2, 3, 5)):
        actual = normpower([path(t, j) for j in range(-6, 7)], p)
        ds = []
        for s in range(3):
            e = [path(s, j) - weight(q, j + 1) * path(s - 1, j + 1) for j in range(-6, 7)]
            ds.append(normpower(e, p))
        check(actual <= 3 ** max(1, p) * max(ds), "whole packet periodic trace")
    return 15


def run():
    total = ops = tensors = 0
    check(normpower([1, -2, 3], 2) == 14 and normpower([1, -2, 3], 0) == 3, "norm oracles")
    for kind, q in families():
        signs_and_reflect(q)
        for k in range(-4, 3):
            for l in range(k, 4):
                for m in range(l, 5):
                    total += 1
                    peak = cap(q, k, l, m)
                    hit, end = loop(q, k, l, m)
                    check(hit == peak and end == 0, "two-sided extremizer")
                    eps, delta = peak, F(1)
                    s, z = repaired(q, k, l, m, eps, delta)
                    e1 = eps * q[l] - mass(q, l, m)
                    e2 = eps * q[l] - mass(q, k - 1, l - 1)
                    check((s * q[m], z * q[k - 1]) == (e1, e2), "multiplying out the two slacks")
                    check(max(s, z) == 0, "threshold equality")
                    for offset in (-1, 1):
                        p = peak + F(offset, 10)
                        check((max(repaired(q, k, l, m, p, 1)) >= 0) == (p >= peak), "threshold sides")
        for t, j, h in product(range(-1, 2), range(-4, 5), range(1, 5)):
            check(projected(q, t, j, h) == (wave(t, j),) * 2, "two exact telescopes")
            # Both truncated Green series lose one term at their far boundary.
            sig = lambda s, a: F((s % 5 + 3 * a) % 7 - 3)
            diff = split_input(q, t, j, h) - weight(q, j + 1) * split_input(q, t - 1, j + 1, h)
            edge1 = term(q, j, h, sig(t - h, j + h)) if j + h <= 0 else 0
            edge2 = term(q, j, -h, sig(t + h, j - h)) if j - h > 0 else 0
            check(diff == sig(t, j) - edge1 - edge2, "input Green defect")
            check(split_input(q, t + 5, j, h) == split_input(q, t, j, h), "period inherited")
            tensors += 1
        ops += operator_tests(q)
        if kind in ("out", "in", "contract", "expand"):
            for h in range(9):
                geom = F(1, 2) ** h
                for j in range(-8, 9):
                    direction = 1 if j >= 0 else -1
                    if kind == "out":
                        check(F(q[j + direction * h], q[j]) == geom, "outward bounds")
                    if kind == "in":
                        check(F(q[j], q[j + direction * h]) == geom, "inward bounds")
                    if kind == "contract":
                        check(F(q[j + h], q[j]) == geom, "contract bound")
                    if kind == "expand":
                        check(F(q[j - h], q[j]) == geom, "expand bound")
        if kind == "blocks":
            for j, h in product(range(-8, 9), range(8)):
                d = 1 if j >= 0 else -1
                check(F(q[j + d * h], q[j]) <= 3 * F(1, 2) ** h, "oscillating envelope")
        if kind in ("flat", "neutral"):
            for n in range(2, 10):
                k, l, m = -2 * n, -n - 1, -2
                check(printed(q, k, l, 3, 1) and cap(q, k, l, m) == n, "literal false positive")
            check(printed(q, -2, -2, 3, 1) and not printed(q, -2, -2, 2, 1), "printed boundary")
        if kind == "slow":
            for j in range(2, 8):
                check(F(mass(q, j, 2 * j), q[j]) >= F((1 + j) ** 3, (1 + 2 * j) ** 2), "polynomial tails")
    print("first_crossing_pairs=%d" % crossings())
    print("median_profiles=%d coupled_packets=%d" % (finite_medians(), packet_test()))
    print("windows=%d transfer_norms=%d two_sided_checks=%d" % (total, ops, tensors))


# Each entry rewrites exactly one tagged mathematical source line in a fresh file.
CHANGES = [
    ("product", "*=", "+="),
    ("adjacent", "q[j - 1]", "q[j + 1]"),
    ("right mass", "l, m", "l + 1, m"),
    ("left mass", "k - 1", "k"),
    ("peak", "min(", "max("),
    ("split errors", "j >= l", "j > l"),
    ("transport", "j + 1", "j"),
    ("lead product", "l + 1", "l"),
    ("left to mark", "range(l, m)", "range(l + 1, m)"),
    ("terminal product", "l + 1", "l"),
    ("mark to left", "range(k, l)", "range(k, l + 1)"),
    ("separate slacks", "- delta,", "+ delta,"),
    ("printed upper endpoint included", "l + 2", "l + 1"),
    ("max norm", "max(", "min("),
    ("powered norm", "** p", "** (p + 1)"),
    ("transfer", "q[j + h]", "q[j - h]"),
    ("arriving defect", " - weight", " + weight"),
    ("past lag", "range(h)", "range(1, h)"),
    ("future lag", "h + 1", "h"),
    ("two boundaries", "dst - future", "dst + future"),
    ("input minus", "j + i <= 0", "j + i < 0"),
    ("input plus", "j - i > 0", "j - i >= 0"),
    ("Green sign", "past - future", "past + future"),
    ("phase up", " - phase", " + phase"),
    ("phase down", " + phase", " - phase"),
    ("reflection", "q, -s", "q, -s + 1"),
]


def mutate():
    original = Path(__file__).read_bytes().decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as tmp:
        mf = Path(tmp).joinpath("probe.py")
        for label, before, after in CHANGES:
            rows = list(original)
            matches = [i for i, s in enumerate(rows) if s.endswith("  # " + label)]
            if len(matches) != 1 or rows[matches[0]].count(before) != 1:
                raise RuntimeError("ambiguous site: " + label)
            rows[matches[0]] = rows[matches[0]].replace(before, after)
            mf.write_bytes(("\n".join(rows) + "\n").encode("ascii"))
            flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
            args = [sys.executable] + flags + [str(mf), "--child", str(sys.flags.optimize)]
            with subprocess.Popen(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE) as child:
                stdout, stderr = child.communicate()
                if child.returncode != 19 or stderr or not stdout.startswith(b"MATHEMATICAL FAILURE: "):
                    raise RuntimeError("not a clean mathematical kill: " + label + " " + repr((stdout, stderr)))
    print("physical_mutants=%d mathematical_kills=%d" % (len(CHANGES), len(CHANGES)))


if __name__ == "__main__":
    child = sys.argv[1:2] == ["--child"]
    if child:
        if not sys.flags.dont_write_bytecode or not sys.flags.no_site or sys.flags.optimize != int(sys.argv[2]):
            raise RuntimeError("child flags do not match")
    try:
        run()
    except Disagrees as exc:
        if child:
            print("MATHEMATICAL FAILURE: " + str(exc))
            sys.exit(19)
        raise
    if sys.argv[1:] == ["--mutate"]:
        mutate()
