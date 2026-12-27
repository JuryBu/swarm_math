"""Independent exact certificates for the scale arithmetic, not a proof by sampling."""
import ast
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as F

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(test, name):
    if not test:
        raise Failure(name)


def rat(x, y):
    return F(x) * F(F(y).denominator, F(y).numerator)


def scale():
    a = F(1, 2)
    h = F(1, 5)
    eps = F(1, 100)
    base = 4
    low = 1 - eps
    high = 1 + eps
    # u_j/t lies in [1/base,1] when u_j <= t <= u_(j+1).
    far_left = rat(high, base)
    far_right = low
    gain = a * eps
    # Affine exponents attain their minima at endpoints (r<1).
    near_edges = (low, high)
    old_sl = rat(1 - a, base * base)
    prev_period = rat(1, base)
    prev_amp = rat(a, base)
    old_var = prev_period - old_sl
    tail_gap = min(x * a - h for x in near_edges)
    drift_gap = min(x * old_var - h for x in near_edges)
    many_gap = min(x * prev_period - h for x in near_edges)
    band = min(h - x * prev_amp for x in near_edges)
    sqrt_band = rat(band, 2)
    mesh = min(1 - x * prev_period for x in near_edges)
    near_gain = min(mesh, sqrt_band)
    far_p = min((1 - x) * (1 - a) for x in (far_left, far_right))
    far_t = min((base * x - 1) * a for x in (far_left, far_right))
    far_gain = min(far_p, far_t)
    best_common = min(near_gain, far_gain)
    inv_ratio = 1 - h
    col_cost = 1 - a - best_common
    exponent = 1 + rat(col_cost, inv_ratio)
    plateau = rat(2 - a - h, inv_ratio)
    threshold = rat(2 - a, base)
    need((a, h, base) == (F(1, 2), F(1, 5), 4), "parameters")
    need((low, high) == (F(99, 100), F(101, 100)), "bracket")
    need((far_left, far_right) == (F(101, 400), F(99, 100)), "far endpoints")
    need(F(1, base) < far_left < far_right < 1, "ordered partition")
    need((old_sl, prev_period, prev_amp, old_var) == (F(1, 32), F(1, 4), F(1, 8), F(7, 32)), "prefix")
    need((tail_gap, drift_gap, many_gap) == (F(59, 200), F(53, 3200), F(19, 400)), "power gaps")
    need((band, sqrt_band, mesh) == (F(59, 800), F(59, 1600), F(299, 400)), "sine cover")
    need((far_p, far_t, gain) == (F(1, 200),) * 3, "two far terms")
    need(near_gain == F(59, 1600) and best_common == F(1, 200), "uniform gain")
    need(inv_ratio == F(4, 5) and col_cost == F(99, 200), "cost")
    need((exponent, plateau, threshold) == (F(259, 160), F(13, 8), F(3, 8)), "spectrum")
    need(0 < h < threshold < a and plateau - exponent == F(1, 160), "separation")


def gap_envelopes():
    # Exact geometric majorants: previous sum normalized at last, tail at first omitted.
    for q in (2, 3, 5, 17):
        acc = F(1)
        envelope = F(q, q - 1)
        for k in range(2, 21):
            acc = 1 + rat(acc, q)
            need(acc == F(q ** k - 1, (q - 1) * q ** (k - 1)), "geometric recursion")
            need(acc < envelope <= 2, "geometric cap")
        # One last arbitrary jump J multiplies the normalized bound by its reciprocal.
        for jump in (2, 9, 103):
            prefix = rat(acc, jump)
            tail = rat(1, jump) * envelope
            need(prefix < F(2, jump) and tail <= F(2, jump), "arbitrary jump")


def ceil(x):
    return -((-x.numerator) // x.denominator)


def grid():
    # Count whole cells and contacts in closed grids with fractional or integral endpoints.
    for phase in (F(0), F(1, 7), F(2, 3), F(1)):
        for i in range(33):
            start = F(i, 13)
            u = start - phase
            for width in (F(1), F(37, 3), F(8), F(97, 9)):
                v = u + width
                first = ceil(u)
                last = v.numerator // v.denominator - 1
                full = max(0, last - first + 1)
                direct = sum(start <= k + phase and k + phase + 1 <= start + width for k in range(-3, 21))
                contacts = sum(k + phase <= start + 1 and k + phase + 1 >= start for k in range(-3, 21))
                need(full == direct and full >= width - 2, "phase grid")
                if width >= 8:
                    need(2 * full >= width, "half survive")
                need(contacts <= 3 and (u.denominator != 1 or contacts == 3), "closed cell contacts")


def windows():
    # Identities in dimensionless variables: w/r=c/(b^(a-1)+L/b^(1-a)).
    for B in (4, 9, 25, 121):
        for old in (0, 2, 17):
            c = F(1, 16)
            bn = B * B
            ampl = F(1, B)
            r = F(1, bn)
            w = rat(c * ampl, 1 + old)
            need(rat(w, r) == rat(c, ampl + rat(old, B)), "width normalization")
            for tail in (F(0), F(1, 97) * ampl, F(1, 8) * ampl):
                H = F(3, 5)
                ell = F(2, 9)
                R = H * r
                v = rat(R + 2 * tail, ell * B)
                rhs = rat(ampl + rat(2 * tail, H * ampl), ell)
                need(rat(v, R) == rhs, "inverse slope normalization")


def plateau_count():
    # Exact affine coefficient identities in (1,alpha,theta) for all parameter values.
    one, alpha, theta = (1, 0, 0), (0, 1, 0), (0, 0, 1)
    columns = tuple(i - k for i, k in zip(one, theta))
    per_col = tuple(i - j for i, j in zip(one, alpha))
    cover = tuple(i + j for i, j in zip(columns, per_col))
    need(cover == (2, -1, -1) and columns == (1, 0, -1), "plateau affine certificate")
    # Telescoping branching factors, with alignment loss at every stage.
    for h in (F(1, 3), F(3, 5)):
        for bs in ((13, 572, 28600, 1716000), (61, 6601, 509311, 26110943)):
            product = F(1)
            for n in range(1, len(bs)):
                step = rat(h * bs[n], 2 * bs[n - 1])
                product *= step
                need(product == F(bs[n], bs[0]) * rat(h, 2) ** n, "branch product")


SITES = (
    ("a = F(1, 2)", "a = F(2, 3)"),
    ("h = F(1, 5)", "h = F(1, 4)"),
    ("eps = F(1, 100)", "eps = F(1, 80)"),
    ("base = 4", "base = 5"),
    ("low = 1 - eps", "low = 1 + eps"),
    ("high = 1 + eps", "high = 1 - eps"),
    ("far_left = rat(high, base)", "far_left = rat(low, base)"),
    ("far_right = low", "far_right = high"),
    ("gain = a * eps", "gain = a + eps"),
    ("old_sl = rat(1 - a, base * base)", "old_sl = rat(1 - a, base)"),
    ("prev_period = rat(1, base)", "prev_period = rat(2, base)"),
    ("prev_amp = rat(a, base)", "prev_amp = rat(a, base * base)"),
    ("old_var = prev_period - old_sl", "old_var = prev_period + old_sl"),
    ("tail_gap = min(", "tail_gap = max("),
    ("drift_gap = min(", "drift_gap = max("),
    ("many_gap = min(", "many_gap = max("),
    ("band = min(", "band = max("),
    ("sqrt_band = rat(band, 2)", "sqrt_band = band * 2"),
    ("mesh = min(", "mesh = max("),
    ("near_gain = min(", "near_gain = max("),
    ("far_p = min(", "far_p = max("),
    ("far_t = min(", "far_t = max("),
    ("best_common = min(", "best_common = max("),
    ("inv_ratio = 1 - h", "inv_ratio = 1 + h"),
    ("col_cost = 1 - a - best_common", "col_cost = 1 - a + best_common"),
    ("exponent = 1 + rat(", "exponent = 2 + rat("),
    ("plateau = rat(2 - a - h", "plateau = rat(2 - a + h"),
    ("threshold = rat(2 - a, base)", "threshold = rat(2 + a, base)"),
    ("acc = 1 + rat(acc, q)", "acc = 1 + rat(acc, q + 1)"),
    ("envelope = F(q, q - 1)", "envelope = F(q + 1, q - 1)"),
    ("prefix = rat(acc, jump)", "prefix = rat(acc, 1)"),
    ("tail = rat(1, jump) * envelope", "tail = envelope * jump"),
    ("first = ceil(u)", "first = ceil(u) - 1"),
    ("last = v.numerator // v.denominator - 1", "last = v.numerator // v.denominator"),
    ("w = rat(c * ampl, 1 + old)", "w = rat(c * ampl, 2 + old)"),
    ("v = rat(R + 2 * tail, ell * B)", "v = rat(R + tail, ell * B)"),
    ("cover = tuple(i + j", "cover = tuple(i - j"),
    ("step = rat(h * bs[n], 2 * bs[n - 1])", "step = rat(h * bs[n], 3 * bs[n - 1])"),
)


def run_checks():
    scale()
    gap_envelopes()
    grid()
    windows()
    plateau_count()


def mutants():
    data = pathlib.Path(__file__).read_bytes()
    need(data.isascii() and b"\r" not in data and data.endswith(b"\n"), "encoding")
    need(max(map(len, data.splitlines())) <= 115, "width")
    txt = data.decode("ascii")
    nodes = list(ast.walk(ast.parse(txt)))
    need(not any(type(n).__name__ in {"Div", "Assert"} for n in nodes), "syntax contract")
    need(not any(isinstance(n, ast.Constant) and type(n.value).__name__ == "flo" + "at" for n in nodes), "number")
    pre, rest = txt.split("\nSITES = ", 1)
    modes = (["-B", "-S"], ["-B", "-S", "-O"])
    with tempfile.TemporaryDirectory() as tmp:
        for count, (old, new) in enumerate(SITES):
            needle = "    " + old
            need(pre.count(needle) == 1, "unique mutation site " + old)
            altered = pre.replace(needle, "    " + new, 1) + "\nSITES = " + rest
            path = pathlib.Path(tmp).joinpath("m%02d.py" % count)
            path.write_bytes(altered.encode("ascii"))
            outputs = []
            for flags in modes:
                sub = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=30)
                need(sub.returncode == 2 and sub.stdout.startswith(b"REJECT: "), "mutant survived " + old)
                need(sub.stderr == b"", "mutant exception " + old)
                outputs.append(sub.stdout)
            need(outputs[0] == outputs[1] and b"\r" not in outputs[0], "unequal mutant transcripts")
    print("physical mutants: %d killed per mode | -B -S and -B -S -O" % len(SITES))


def main():
    try:
        need(sys.argv[1:] in ([], ["--mutations"]), "arguments")
        run_checks()
        if sys.argv[1:]:
            mutants()
        print("PASS | thin/thick windows | plateau 13/8 | ordinary sine spectrum <= 259/160")
    except Failure as error:
        print("REJECT: " + str(error))
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
