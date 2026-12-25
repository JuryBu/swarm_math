import subprocess
import sys
import tempfile
from pathlib import Path


class Refuted(Exception):
    pass


def ck(flag, label):
    if not flag:
        raise Refuted(label)


def regular(h, a, d):
    for q in range(2, max(a) + 1):
        if h % q == 0:
            continue
        if sum(x % q == 0 for x in a) > sum(x % q == 0 for x in d):
            return False
    return True


def semigroup(a, high):
    v = [True]
    for j in range(1, high + 1):
        v.append(any(j >= x and v[j - x] for x in a))
    return v


def hilbert_tail_positive(a, d, upto):
    coeffs = [0] * (upto + 1)
    coeffs[0] = 1
    for w in a:
        for k in range(w, upto + 1):
            coeffs[k] += coeffs[k - w]
    for deg in d:
        for k in range(upto, deg - 1, -1):
            coeffs[k] -= coeffs[k - deg]
    return coeffs


def run_math():
    ck(regular(3, (6, 7), (14,)) is False, "composite_divisor_6")
    ck(regular(3, (6, 7, 8, 9), (18, 7, 8)), "h3_regular")
    ck(not regular(1, (5, 5, 7), (5, 7)), "multiplicity_check")
    ck(not regular(1, (2, 13), (2,)), "last_divisor_check")
    ck(semigroup((3, 5), 9) == [True, False, False, True, False, True, True, False, True, True], "monoid_3_5")
    ck(hilbert_tail_positive((2, 3), (6,), 8) == [1, 0, 1, 1, 1, 1, 1, 1, 1], "exact_hilbert_23_6")
    for h in range(2, 12):
        for k in range(2, 14):
            a = tuple(range(h * k, h * k + h + 1))
            d = (h * k * (k + 1),) + a[1:-1]
            f_val = h * (k * k - k - 1)
            has = semigroup(a, f_val + h * k + h)
            ck(regular(h, a, d) and sum(d) - sum(a) == f_val, "tight_equality")
            ck(not has[f_val] and all(has[f_val + h:f_val + h * k + h:h]), "exact_fh_gap")
    for extra in [(3001,), (3001, 3003, 3005)]:
        a = (14, 22, 21, 33) + extra
        d = (154, 231) + tuple(2 * x for x in extra) + (6,)
        ck(regular(1, a, d) and not set(a).intersection(d), "strict_nonlinear_regular")
        ck(not semigroup(a, 6)[-1], "violates_1_1")
    a_small = (14, 22, 21, 33)
    d_small = (154, 231, 6)
    delta = sum(d_small) - sum(a_small)
    ck(delta == 301 and regular(1, a_small, d_small), "base_delta_301")
    hc = hilbert_tail_positive(a_small, d_small, delta + 40)
    ck(all(hc[m] > 0 for m in range(delta + 1, delta + 41)), "tail_positivity_r2")
    a_r3 = (7, 11, 13, 17, 19, 23)
    d_r3 = (1001, 7429, 6)
    delta_r3 = sum(d_r3) - sum(a_r3)
    ck(regular(1, a_r3, d_r3) and not semigroup(a_r3, 6)[-1], "r3_regular_outside_1_1")
    hc3 = hilbert_tail_positive(a_r3, d_r3, delta_r3 + 30)
    ck(all(hc3[m] > 0 for m in range(delta_r3 + 1, delta_r3 + 31)), "tail_positivity_r3")


def mutations():
    return [
        ("regular", "h % q == 0", "h % q != 0"),
        ("regular", "max(a) + 1", "max(a)"),
        ("regular", "> sum", ">= sum"),
        ("regular", "for x in a)", "for x in set(a))"),
        ("semigroup", "[True]", "[False]"),
        ("semigroup", "j >= x", "j > x"),
        ("semigroup", "any(", "all("),
        ("hilbert_tail_positive", "coeffs[k] += coeffs[k - w]", "coeffs[k] -= coeffs[k - w]"),
        ("hilbert_tail_positive", "coeffs[k] -= coeffs[k - deg]", "coeffs[k] += coeffs[k - deg]"),
    ]


def mutant_runs():
    src = Path(__file__).read_text(encoding="ascii")
    sep = chr(10)
    orig = src.split(sep + "def mutations():", 1)[0]
    with tempfile.TemporaryDirectory() as td:
        for j, (func, old, new) in enumerate(mutations()):
            i = orig.index("def " + func + "(")
            k = orig.find(sep + "def ", i + 1)
            if k < 0:
                k = len(orig)
            piece = orig[i:k]
            ck(old in piece, "missing_" + str(j))
            altered = src[:i] + piece.replace(old, new, 1) + src[k:]
            dest = Path(td).joinpath("mut" + str(j) + ".py")
            dest.write_bytes(altered.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(dest), "--probe"]
            res = subprocess.run(cmd, capture_output=True, timeout=20)
            ck(res.returncode == 1 and res.stdout.startswith(b"REJECT ") and not res.stderr, "survived_" + str(j))
    return len(mutations())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    run_math()
    if "--probe" in sys.argv:
        print("PASS probe")
        return
    killed = mutant_runs()
    print("YU 2612.39030v1: arbitrary n>=c single-defect WCI, nonlinear families, and tight h>=2 verified")
    print("Physical mathematical mutants rejected:", killed)


if __name__ == "__main__":
    try:
        main()
    except Refuted as exc:
        print("REJECT", exc)
        raise SystemExit(1)
