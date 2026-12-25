"""Independent exact verifier for Nathanson 2608.07416v5 separated sumset window & transfer bounds."""
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def check_set(a_set, n, delta, m_fn):
    a_list = sorted(a_set)
    k = len(a_list)
    sums = {}
    for x in a_list:
        for y in a_list:
            s = x + y
            sums[s] = sums.get(s, 0) + 1
    s_keys = sorted(sums)
    for u, v in zip(s_keys, s_keys[1:]):
        ck(v - u >= delta, "Distinct sums separated by delta")
    max_unord = max((cnt + int(s % 2 == 0 and (s >> 1) in a_set)) >> 1 for s, cnt in sums.items())
    g = max_unord
    j_max, _ = divmod(n - 1, delta)
    m = m_fn(j_max)
    dj = [0] * (j_max + 1)
    for i in range(k):
        for j in range(i + 1, k):
            diff = a_list[j] - a_list[i]
            idx, _ = divmod(diff, delta)
            ck(1 <= idx <= j_max, "Difference bucket in range")
            dj[idx] += 1
    energy = sum(c * c for c in sums.values())
    ck(energy == k * k + 2 * sum(d * d for d in dj), "Exact energy identity")
    ck(energy <= 2 * g * k * k - k, "Ordered sum multiplicity bound")
    w = [max(m - j, 0) for j in range(1, j_max + 1)]
    sw = sum(w)
    v_val = sum(x * x for x in w) - F(sw * sw, j_max)
    c_val = F(m * m * (j_max - m - 1), 4 * j_max * (j_max + m + 1))
    ck(v_val > 0 and c_val > 0, "Positive variance and covariance coeff")
    if 2 * c_val * k > m:
        lhs = (1 + 4 * j_max * c_val * c_val * F(v_val.denominator, v_val.numerator)) * k * k
        lhs -= (2 + 4 * j_max * c_val * m * F(v_val.denominator, v_val.numerator)) * k
        ck(lhs < 2 * (2 * g - 1) * j_max, "Finite-window quadratic inequality")
    return g, energy


def verify_core():
    # Asymptotic constants for alpha = 1_over_3 vs 3_over_10
    def asymp(alpha):
        c_lim = alpha * alpha * (1 - alpha) * F(1, 4) * F(1, 1 + alpha)
        v_lim = pow(alpha, 3) * F(1, 3) - pow(alpha, 4) * F(1, 4)
        quad = 1 + 4 * c_lim * c_lim * F(v_lim.denominator, v_lim.numerator)
        return quad, 2 * F(quad.denominator, quad.numerator)

    q13, l13 = asymp(F(1, 3))
    q310, l310 = asymp(F(3, 10))
    ck(q13 == F(13, 12) and l13 == F(24, 13), "Exact 1_over_3 constants")
    ck(q310 == F(5680, 5239) and l310 == F(5239, 2840), "Exact 3_over_10 constants")
    ck(l310 < l13, "Strict elementary improvement 5239_over_2840 < 24_over_13")
    kappa0 = F(574636066, 1000000000)
    ck(F(kappa0.denominator, kappa0.numerator) < l310 < l13, "White transfer strictly sharper")

    tested = 0
    for delta in (2, 3, 4):
        for n in (31, 61, 91):
            a_set = set(range(1, n + 1, delta))
            check_set(a_set, n, delta, lambda j: divmod(j, 3)[0])
            check_set(a_set, n, delta, lambda j: divmod(3 * j, 10)[0])
            tested += 2
    sidon = {1, 4, 13, 28, 49, 76}
    check_set(sidon, 76, 3, lambda j: divmod(3 * j, 10)[0])
    tested += 1
    return str(l310), tested


def mutations():
    return [
        ("F(5680, 5239)", "F(5681, 5239)"),
        ("F(5239, 2840)", "F(5239, 2841)"),
        ("k * k + 2 * sum(d * d for d in dj)", "k * k + sum(d * d for d in dj)"),
        ("2 * g * k * k - k", "g * k * k - k"),
        ("pow(alpha, 3) * F(1, 3) - pow(alpha, 4) * F(1, 4)", "pow(alpha, 3) * F(1, 3) + pow(alpha, 4) * F(1, 4)"),
        ("divmod(diff, delta)", "divmod(diff, delta + 1)"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Nathanson separated sumsets const_tested:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
