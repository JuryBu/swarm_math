from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
from tempfile import TemporaryDirectory
import subprocess
import sys


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def check(test, label):
    if not test:
        raise Bad(label)


def quo(x, y):
    return Q(x) * Q(Q(y).denominator, Q(y).numerator)


def width(iv):
    return iv[1] - iv[0]


def cut(iv, a, b):
    left = iv[0] + a * width(iv)
    right = iv[1] - b * width(iv)
    return (iv[0], left), (left, right), (right, iv[1])


def shape(t):
    return quo(t, 2 * t + 1)


def pattern(depth, a, b, hull=(Q(0), Q(1))):
    cur = [hull]
    gaps = []
    for unused in range(depth):
        children = []
        for iv in cur:
            left, gap, right = cut(iv, a, b)
            gaps.append(gap)
            children.extend((left, right))
        cur = children
    return cur, gaps


def sep_classical(hull, gaps):
    vals = []
    for i, j in gaps:
        vals.append(quo(i - hull[0], j - i))
        vals.append(quo(hull[1] - j, j - i))
    for g, h in combinations(sorted(gaps), 2):
        vals.append(quo(h[0] - g[1], min(width(g), width(h))))
    return min(vals)


def sep_permissive(hull, gaps):
    vals = []
    for i, j in gaps:
        vals.append(quo(i - hull[0], j - i))
        vals.append(quo(hull[1] - j, j - i))
    for g, h in combinations(sorted(gaps), 2):
        wg, wh = width(g), width(h)
        if wg != wh:
            vals.append(quo(h[0] - g[1], min(wg, wh)))
    return min(vals)


def presented(hull, gaps):
    boxes = [hull]
    bound = None
    for i, j in gaps:
        k = next(s for s, (a, b) in enumerate(boxes) if a <= i < j <= b)
        a, b = boxes.pop(k)
        w = min(i - a, b - j)
        ratio = quo(w, j - i)
        bound = ratio if bound is None else min(bound, ratio)
        boxes.extend([(a, i), (j, b)])
    return bound


def image(iv, fn):
    return fn(iv[0]), fn(iv[1])


def edges(t, lo, hi, left, gap, right):
    theta = quo(t * lo, hi)
    reach = lo * left - gap
    clear = theta * right - gap
    prod = theta * t
    return theta, reach, clear, prod


def inverse(lo, hi):
    return quo(1, hi), quo(1, lo)


def branch(t, lo, hi):
    return lo * t > 1


def shift_bound(hi, gap, reach, clear):
    return quo(min(gap, reach, clear), 2 * (1 + hi))


def geom_witness(r, j):
    step = r ** j
    center = r
    other = 1 - r
    gain = quo(other - center, step)
    return center, step, other, gain


def law(x, gain, step):
    return gain * x + x * (x - step)


def step_slope(x, y, gain, step):
    return gain + x + y - step


def overlaps(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def power_cert(t, s_lo, t_lo, u_hi, s_hi):
    return quo(t * t * (s_lo + t_lo), u_hi + s_hi)


def transformed_pair(x, y, z):
    return -z, -y, -x


def pressure_quarter_cert(m_gaps, e_exp):
    e_val = Q(1, 2 ** e_exp)
    d_tot = Q(m_gaps + 4) + (m_gaps - 1) * e_val
    r_val = quo(2, d_tot)
    u_val = quo(e_val, d_tot)
    r_cap = Q(1, 4)
    u_cap = Q(1, 8192)
    check(r_val < r_cap ** 4, "outer contraction quarter bound")
    check(u_val < u_cap ** 4, "inner contraction quarter bound")
    p_upper = 2 * r_cap + (m_gaps - 1) * u_cap
    return d_tot, r_val, u_val, p_upper


def check_core():
    t = Q(6, 5)
    lo, hi = Q(1), Q(6, 5)
    check(quo(5, Q(3, 2)) == Q(10, 3), "fraction quotient")
    check(width((Q(3), Q(8))) == 5, "interval length")
    check(cut((2, 7), Q(1, 5), Q(2, 5)) == ((2, 3), (3, 5), (5, 7)), "split rule")
    check(shape(t) == Q(6, 17), "gap normalization")
    ivs, gaps = pattern(2, Q(2, 5), Q(2, 5))
    check(ivs == [(0, Q(4, 25)), (Q(6, 25), Q(2, 5)), (Q(3, 5), Q(19, 25)), (Q(21, 25), 1)], "children")
    check(len(gaps) == 3 and sum(map(width, ivs + gaps)) == 1, "partition")
    check(presented((0, 1), gaps) == 2 and sep_classical((0, 1), gaps) == 2, "two presentations")
    for h, gs, ans in [((0, 42), [(3, 6), (21, 24)], 1), ((0, 42), [(9, 12), (38, 41)], Q(1, 3)),
                       ((0, 42), [(10, 12), (15, 18)], Q(3, 2))]:
        check(sep_classical(h, gs) == ans, "edge and pair separation")
        check(presented(h, sorted(gs, key=width, reverse=True)) == ans, "sorted presentation")
    th, r, c, p = edges(t, lo, hi, t, 1, t)
    check((th, r, c, p) == (1, Q(1, 5), Q(1, 5), Q(6, 5)), "reach clearance product")
    check(inverse(2, 5) == (Q(1, 5), Q(1, 2)), "reciprocals")
    check(branch(t, 1, 7) and not branch(t, Q(1, 2), 1), "orientation")
    check(not branch(t, Q(5, 6), 1), "equality switches side")
    check(shift_bound(2, 5, 4, 3) == Q(1, 2), "center tolerance")
    x, step, z, gain = geom_witness(Q(2, 5), 3)
    check((x, step, z, gain) == (Q(2, 5), Q(8, 125), Q(3, 5), Q(25, 8)), "exact witness")
    check(law(step, gain, step) == z - x and law(1, 2, Q(1, 5)) == Q(14, 5), "nonlinear germ")
    check(step_slope(2, 4, 3, 1) == 8, "secant")
    check(overlaps((1, 3), (3, 5)) and not overlaps((1, 3), (4, 5)), "closed hulls")
    check(image((2, 5), lambda u: u + u * u) == (6, 30), "monotone image")
    check(transformed_pair(-4, 1, 3) == (-3, -1, 4), "reflection")
    check(Q(7, 5) ** 2 < t + 1 < Q(3, 2) ** 2 and 1 < t and 2 * t + 1 < Q(19, 10) ** 2, "root brackets")
    check(power_cert(t, Q(7, 5), 1, Q(19, 10), Q(3, 2)) == Q(432, 425) > 1, "quadratic bound")


def tree_checks():
    count = 0
    for t in (Q(101, 100), Q(6, 5), Q(2)):
        a = shape(t)
        leaves, gaps = pattern(5, a, a)
        check(len(leaves) == 32 and len(gaps) == 31, "binary recursion")
        check(sum(map(width, leaves + gaps)) == 1, "mass")
        check(min(width(i) for i in leaves) == a ** 5, "descendant diameter")
        check(sep_classical((0, 1), gaps) == t, "uniform exact thickness")
        for big in (1, 10, 100):
            lo = Q(big)
            hi = lo * (1 + quo(t - 1, 4))
            check(quo(hi, lo) < t * t, "strict distortion")
            fn = lambda z: lo * z + quo(hi - lo, 2) * z * z
            ng = [image(iv, fn) for iv in gaps]
            actual = sep_classical(image((0, 1), fn), ng)
            pick = sorted(ng, key=width, reverse=True)
            check(actual == presented(image((0, 1), fn), pick), "resorted gaps")
            check(actual >= presented(image((0, 1), fn), ng) >= quo(t * lo, hi), "distortion")
            for g in ng:
                check(actual * width(g) <= g[0] - fn(0), "endpoint clearance")
            count += len(ng)
    return count


def signal_checks():
    total = 0
    for t in (Q(101, 100), Q(6, 5), Q(5, 2)):
        rr = shape(t)
        (a, b), (c, d), (e, z) = cut((Q(0), Q(1)), rr, rr)
        L, g, R = b - a, d - c, z - e
        check((L, R) == (t * g, t * g), "bridge lengths")
        for scale in (Q(1, 1000), Q(1, 2), Q(1), Q(3), Q(100)):
            lo = scale
            hi = scale * (1 + quo(t - 1, 3))
            if not branch(t, lo, hi):
                lo, hi = inverse(lo, hi)
            theta, reach, clear, product = edges(t, lo, hi, L, g, R)
            check(min(reach, clear) > 0 and product > 1, "orientation automatic")
            tol = min(L * Q(1, 4), shift_bound(hi, g, reach, clear))
            fn = lambda x: (lo + quo(hi - lo, 2)) * x + quo(hi - lo, 4) * x * x
            for shift in (0, tol, -tol):
                f = lambda u: shift + fn(shift + u)
                ep, zp = image((0, L), f)
                check(ep < g < zp and theta * R > g - ep, "open anchors")
                lx, unused = pattern(4, rr, rr, (0, L))
                ry, unused = pattern(4, rr, rr, (g, g + R))
                hits = [(a, b) for a in lx for b in ry if overlaps(image(a, f), b)]
                check(bool(hits), "finite approximants")
                total += 1
    return total


def exact_examples():
    rr = Q(2, 5)
    for j in range(2, 10):
        center, t, z, gain = geom_witness(rr, j)
        x = center - t
        left_extremes = {Q(0), Q(1)}
        for unused in range(j):
            left_extremes = {f for h in left_extremes for f in (rr * h, 1 - rr + rr * h)}
        check({x, center, z} <= left_extremes, "true Cantor endpoints")
        check(center + law(t, gain, t) == z and t > 0, "nonlinear triple")
        check(step_slope(0, 0, gain, t) == gain - t > 0, "germ derivative")
        for u, v in [(0, t), (t, z), (x, z)]:
            check(law(v, gain, t) - law(u, gain, t) == (v - u) * step_slope(u, v, gain, t), "secant identity")
        u, v, w = transformed_pair(x, center, z)
        check(w - v == t and law(w - v, gain, t) == v - u, "inverse-germ reflected witness")
        if j == 7:
            check(gain - t > 100, "large-slope example")
    h = Q(1, 10)
    lo, hi = Q(2), Q(3)
    kink = lambda s: lo * min(s, h) + hi * max(0, s - h)
    check(kink(2 * h) == (lo + hi) * h, "nonsmooth secants")
    check(quo(kink(2 * h) - kink(h), h) == hi and quo(kink(h), h) == lo, "two slopes")


def tie_permissive_counterexamples():
    a_pieces = [(Q(0), Q(20)), (Q(30), Q(31)), (Q(41), Q(61))]
    b_pieces = [(Q(25), Q(29)), (Q(32), Q(36))]
    a_gaps = [(Q(20), Q(30)), (Q(31), Q(41))]
    b_gaps = [(Q(29), Q(32))]
    for piece in a_pieces:
        unused, sub = pattern(3, Q(2, 5), Q(2, 5), piece)
        a_gaps.extend(sub)
    for piece in b_pieces:
        unused, sub = pattern(3, Q(2, 5), Q(2, 5), piece)
        b_gaps.extend(sub)
    tc_a = sep_classical((Q(0), Q(61)), a_gaps)
    tp_a = sep_permissive((Q(0), Q(61)), a_gaps)
    tc_b = sep_classical((Q(25), Q(36)), b_gaps)
    tp_b = sep_permissive((Q(25), Q(36)), b_gaps)
    check(tc_a == Q(1, 10) and tp_a == 2, "A0 classical vs permissive thickness")
    check(tc_b == Q(4, 3) and tp_b == Q(4, 3), "B0 thickness")
    check(tp_a * tp_b == Q(8, 3) > 1 and tc_a * tc_b == Q(2, 15) < 1, "product dichotomy")
    for pa in a_pieces:
        for pb in b_pieces:
            check(not overlaps(pa, pb), "A0 and B0 disjoint")
    check(a_pieces[0][0] < b_pieces[0][0] and b_pieces[-1][1] < a_pieces[-1][1], "A0 straddles B0")
    check(b_pieces[0][1] < a_pieces[1][0] and a_pieces[1][1] < b_pieces[1][0], "B0 straddles inner piece")
    d_tot, r_val, u_val, p_upper = pressure_quarter_cert(1024, 42)
    check(p_upper == Q(5119, 8192) < Q(5, 8) < 1, "1024-gap pressure bound")
    check(2 * r_val + 1023 * u_val + quo(1024, d_tot) == 1, "1024-gap exact partition")
    check(quo(r_val, quo(1, d_tot)) == 2, "1024-gap permissive thickness 2")
    return tc_a, tp_a, tc_b, p_upper


MUT = [
    ("return Q(x) * Q(Q(y).denominator, Q(y).numerator)", "return Q(x) * Q(y)"),
    ("return iv[1] - iv[0]", "return iv[1] + iv[0]"),
    ("left = iv[0] + a * width(iv)", "left = iv[0] + b * width(iv)"),
    ("right = iv[1] - b * width(iv)", "right = iv[1] - a * width(iv)"),
    ("return quo(t, 2 * t + 1)", "return quo(t, t + 2)"),
    ("for unused in range(depth):", "for unused in range(depth + 1):"),
    ("vals.append(quo(h[0] - g[1], min(width(g), width(h))))",
     "vals.append(quo(h[0] - g[1], max(width(g), width(h))))"),
    ("if wg != wh:", "if wg == wh:"),
    ("vals.append(quo(h[0] - g[1], min(wg, wh)))", "vals.append(quo(h[0] - g[1], max(wg, wh)))"),
    ("w = min(i - a, b - j)", "w = max(i - a, b - j)"),
    ("ratio = quo(w, j - i)", "ratio = quo(w + 1, j - i)"),
    ("bound = ratio if bound is None else min(bound, ratio)",
     "bound = ratio if bound is None else max(bound, ratio)"),
    ("return fn(iv[0]), fn(iv[1])", "return fn(iv[1]), fn(iv[0])"),
    ("theta = quo(t * lo, hi)", "theta = quo(t * hi, lo)"),
    ("reach = lo * left - gap", "reach = lo * left + gap"),
    ("clear = theta * right - gap", "clear = theta * right + gap"),
    ("prod = theta * t", "prod = theta + t"),
    ("return quo(1, hi), quo(1, lo)", "return quo(1, lo), quo(1, hi)"),
    ("return lo * t > 1", "return lo * t >= 1"),
    ("return quo(min(gap, reach, clear), 2 * (1 + hi))", "return quo(max(gap, reach, clear), 2 * (1 + hi))"),
    ("step = r ** j", "step = r ** (j + 1)"),
    ("center = r", "center = 1 - r"),
    ("other = 1 - r", "other = 1 + r"),
    ("gain = quo(other - center, step)", "gain = quo(other + center, step)"),
    ("return gain * x + x * (x - step)", "return gain * x - x * (x - step)"),
    ("return gain + x + y - step", "return gain - x + y - step"),
    ("return max(a[0], b[0]) <= min(a[1], b[1])", "return max(a[0], b[0]) < min(a[1], b[1])"),
    ("return quo(t * t * (s_lo + t_lo), u_hi + s_hi)", "return quo(t * (s_lo + t_lo), u_hi + s_hi)"),
    ("return -z, -y, -x", "return -x, -y, -z"),
    ("d_tot = Q(m_gaps + 4) + (m_gaps - 1) * e_val", "d_tot = Q(m_gaps + 2) + (m_gaps - 1) * e_val"),
    ("p_upper = 2 * r_cap + (m_gaps - 1) * u_cap", "p_upper = 4 * r_cap + (m_gaps - 1) * u_cap"),
    ("check(r_val < r_cap ** 4, \"outer contraction quarter bound\")",
     "check(r_val > r_cap ** 4, \"outer contraction quarter bound\")"),
    ("check(u_val < u_cap ** 4, \"inner contraction quarter bound\")",
     "check(u_val > u_cap ** 4, \"inner contraction quarter bound\")"),
    ("check(tc_a == Q(1, 10) and tp_a == 2, \"A0 classical vs permissive thickness\")",
     "check(tc_a == Q(1, 10) and tp_a == 1, \"A0 classical vs permissive thickness\")"),
]


def mutations():
    src = Path(__file__).read_bytes().decode("ascii").splitlines()
    with TemporaryDirectory() as tmp:
        for nr, (before, after) in enumerate(MUT):
            idx = [i for i, v in enumerate(src) if v.lstrip() == before]
            check(len(idx) == 1, "mutation site " + str(nr))
            i = idx[0]
            lines = list(src)
            lines[i] = src[i][:len(src[i]) - len(src[i].lstrip())] + after
            check(sum(x != y for x, y in zip(src, lines)) == 1, "one physical line")
            name = Path(tmp, "case_" + str(nr) + ".py")
            name.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            opts = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + opts + [str(name), "--single"], capture_output=True)
            check(p.returncode == 7 and p.stderr.startswith(b"certificate: "), "mutation survived " + str(nr))


def main():
    check_core()
    if sys.argv[1:] == ["--single"]:
        tie_permissive_counterexamples()
        return
    check(sys.argv[1:] in ([], ["--mutate"]), "usage")
    num = tree_checks()
    anchors = signal_checks()
    exact_examples()
    tc_a, tp_a, tc_b, p_upper = tie_permissive_counterexamples()
    if sys.argv[1:] == ["--mutate"]:
        mutations()
    print("Endpoint gap checks: %d; finite deformed anchor checks: %d." % (num, anchors))
    print(
        "Tie-permissive pair: tc(A0)=%s, tp(A0)=%s, tc(B0)=%s; 1024-gap P(1/4)<%s."
        % (tc_a, tp_a, tc_b, p_upper)
    )
    print("Quadratic criterion at thickness 6/5: lower bound 432/425.")
    print("Physical one-line mathematical mutations verified: %d." % len(MUT))


if __name__ == "__main__":
    try:
        main()
    except Bad as error:
        sys.stderr.write("certificate: " + str(error) + "\n")
        sys.exit(7)
