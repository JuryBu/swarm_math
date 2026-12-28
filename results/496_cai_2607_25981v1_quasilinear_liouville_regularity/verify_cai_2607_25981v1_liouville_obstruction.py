"""Exact algebra checks; the geometric comparisons and analytic Harnack theorem are not machine proofs."""
import ast
import hashlib
import json
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


def prod(xs):
    z = F(1)
    for x in xs:
        z *= x
    return z


def radial(n, p, a, r):
    slope = -2 * a * r  # edit:01
    vector = -((-slope) ** (p - 1))  # edit:02
    vector_exp = p - 1  # edit:03
    div_radial = vector * vector_exp * F(1, r)  # edit:04
    div_tangent = (n - 1) * vector * F(1, r)  # edit:05
    source = -div_radial - div_tangent  # edit:06
    return slope, vector, vector_exp, div_radial, div_tangent, source


def dimensions(n, p):
    inv_metric = -2  # edit:07
    norm_grad = -1  # edit:08
    vol = n  # edit:09
    flux = inv_metric + (p - 2) * norm_grad  # edit:10
    weak_integral = vol + flux  # edit:11
    scaled_div = weak_integral - vol  # edit:12
    density = p  # edit:13
    mass = density - n  # edit:14
    return inv_metric, norm_grad, vol, flux, weak_integral, scaled_div, density, mass


def ball(n, m, theta, unit, q):
    outer = F(1, m)  # edit:15
    t = outer * F(1, 2)  # edit:16
    bound = (2 * m) ** n  # edit:17
    parameter = t ** n * bound  # edit:18
    geo = theta * unit * t ** n  # edit:19
    density_low = q * bound  # edit:20
    mass_low = density_low * geo  # edit:21
    return outer, t, bound, parameter, geo, density_low, mass_low


def chain(k, m):
    lengths = [F(1, m * (2 ** j)) for j in range(k)]  # edit:22
    shift = sum(lengths, F(0))  # edit:23
    remainder = F(2, m * 2 ** k)  # edit:24
    upper = F(2, m)  # edit:25
    final_t = F(1, m * (2 ** (k + 1)))  # edit:26
    reach = shift + final_t  # edit:27
    return lengths, shift, remainder, upper, final_t, reach


def bubble(n, s):
    # r=s^(n-1) makes all displayed powers rational.
    beta = F(n, n - 1)  # edit:28
    r = s ** (n - 1)  # edit:29
    h = s ** n  # edit:30
    b = n * beta  # edit:31
    a = n * (b ** (n - 1))  # edit:32
    slope = -b * s * F(1, 1 + h)  # edit:33
    flux = (-slope) ** (n - 1) * r ** (n - 1)  # edit:34
    # flux=b^(n-1)*r^n*(1+r^beta)^(1-n); differentiate in r then divide by r^(n-1).
    term1 = n * b ** (n - 1) * F(1, (1 + h) ** (n - 1))  # edit:35
    term2 = (1 - n) * b ** (n - 1) * beta * h * F(1, (1 + h) ** n)  # edit:36
    eu = a * F(1, (1 + h) ** n)  # edit:37
    second_diff_order = beta - 2  # edit:38
    return beta, r, h, b, a, slope, flux, term1, term2, eu, second_diff_order


def auxiliary(n, p, r):
    crit_order = p - 2  # edit:39
    positive_ray = r ** crit_order  # edit:40
    pi_holder = p - 1  # edit:41
    pi_segment = 1  # edit:42
    pi_final = pi_segment + pi_holder  # edit:43
    cap_gradient = -1  # edit:44
    cap_area = n - 1  # edit:45
    cap_shell = p * cap_gradient + cap_area  # edit:46
    wolff_mass_power = F(1, p - 1)  # edit:47
    wolff_small_power = F(p, p - 1) - 1  # edit:48
    return (crit_order, positive_ray, pi_holder, pi_segment, pi_final,
            cap_shell, wolff_mass_power, wolff_small_power
)

def check(actual, expected, name):
    if actual != expected:
        raise ValueError(name)


def run():
    counts = {}
    def add(key):
        counts[key] = counts.get(key, 0) + 1
    # Independent product, radial divergence and direct difference-quotient oracles.
    for n in (2, 3, 4, 5, 7, 12):
        for p in (2, 3, 4, n, n + 1):
            for r in (F(1, 5), F(3, 2)):
                a = F(5, 3)
                k = prod([2 * a] * (p - 1)) * prod([r] * (p - 2))
                want = (-2 * a * r, -k * r, p - 1, -(p - 1) * k, -(n - 1) * k, (n + p - 2) * k)
                check(radial(n, p, a, r), want, "radial")
                add("radial")
                metric = (-2, -1, n, -p, n - p, -p, p, p - n)
                check(dimensions(n, p), metric, "metric")
                add("metric")
                w = F(1, p - 1)
                want = (p - 2, F(prod([r] * (p - 1)), r), p - 1, 1, p, n - p - 1, w, p * w - 1)
                check(auxiliary(n, p, r), want, "critical-pi-capacity-wolff")
                add("homogeneity")
                # Young step in a Caccioppoli estimate, and its independent positive factorization.
                x, y = r, a
                gap = (p - 1) * x ** p + y ** p - p * x ** (p - 1) * y
                remainder = sum((j + 1) * x ** j * y ** (p - 2 - j) for j in range(p - 1))
                check(gap, (y - x) ** 2 * remainder, "young")
                if gap < 0:
                    raise ValueError("negative-energy-gap")
                add("young")
                # Moser's geometric reciprocal-exponent sum for a general Sobolev gain chi.
                gain = F(n + 1, n) if n > 1 else F(2)
                inv = sum(F(1, p * gain ** j) for j in range(5))
                check(inv * (1 - F(1, gain)), F(1, p) * (1 - F(1, gain ** 5)), "iteration")
                add("iteration")
        for m in (F(1, 7), F(5, 3), F(9)):
            unit, theta, q = F(11, 7), F(3, 4), F(1, 17)
            b = 2 * m
            B = prod([b] * n)
            V = F(theta * unit, B)
            want = (F(1, m), F(1, b), B, 1, V, q * B, theta * unit * q)
            check(ball(n, m, theta, unit, q), want, "harnack-mass")
            add("harnack_mass")
            for k in (0, 1, 2, 6, 13):
                d = F(1, m)
                L = []
                for j in range(k):
                    L.append(d)
                    d *= F(1, 2)
                S = F(2, m) - 2 * d
                check(chain(k, m), (L, S, 2 * d, F(2, m), d * F(1, 2), S + d * F(1, 2)), "chain")
                if S + d * F(1, 2) >= F(2, m):
                    raise ValueError("chain-escape")
                add("chain")
        for s in (F(1, 5), F(2), F(3, 2)):
            (beta, r, h, b, a, slope, flux, t1, t2, eu, order) = bubble(n, s)
            B = F(n * n, n - 1)
            R = prod([s] * (n - 1))
            H = R * s
            A = n * prod([B] * (n - 1))
            ref_slope = F(-B * H, R * (1 + H))
            ref_flux = prod([-ref_slope * R] * (n - 1))
            E = F(A, prod([1 + H] * n))
            want = (1 + F(1, n - 1), R, H, B, A, ref_slope, ref_flux, E * (1 + H), -H * E, E)
            check((beta, r, h, b, a, slope, flux, t1, t2, eu), want, "bubble")
            check(t1 + t2, E, "bubble-pde")
            check(order, F(2 - n, n - 1), "bubble-center")
            add("bubble")
    return counts


def mutations():
    # A literal edit to a single identified physical line; no modification of an expected value.
    swaps = [
        ("-2 * a", "2 * a"), ("-((-slope)", "((-slope)"), ("p - 1", "p + 1"),
        ("vector_exp *", "(vector_exp + 1) *"), ("n - 1", "n + 1"), ("- div_tangent", "+ div_tangent"),
        ("-2", "-1"), ("-1", "1"), ("= n ", "= n + 1 "), ("p - 2", "p - 1"),
        ("vol + flux", "vol - flux"), ("- vol", "+ vol"), ("= p ", "= p - 1 "), ("- n", "+ n"),
        ("F(1, m)", "F(2, m)"), ("F(1, 2)", "F(1, 3)"), ("** n", "** (n + 1)"),
        ("t ** n", "t ** (n - 1)"), ("t ** n", "t ** (n + 1)"), ("q * bound", "q + bound"),
        ("* geo", "+ geo"), ("2 ** j", "3 ** j"), ("F(0)", "F(1)"), ("F(2,", "F(3,"),
        ("F(2,", "F(1,"), ("k + 1", "k + 2"), ("+ final_t", "- final_t"), ("n - 1", "n + 1"),
        ("n - 1", "n + 1"), ("** n", "** (n + 1)"), ("n * beta", "(n + 1) * beta"),
        ("n - 1", "n - 2"), ("-b * s", "b * s"), ("r ** (n - 1)", "r ** n"),
        ("n * b", "(n + 1) * b"), ("1 - n", "n - 1"), ("** n", "** (n - 1)"),
        ("- 2", "- 1"), ("p - 2", "p - 1"), ("** crit_order", "** (crit_order + 1)"),
        ("p - 1", "p + 1"), ("= 1", "= 2"), ("+ pi_holder", "- pi_holder"), ("-1", "1"),
        ("n - 1", "n + 1"), ("+ cap_area", "- cap_area"), ("p - 1", "p + 1"), ("- 1  #", "+ 1  #"),
    ]
    script = Path(__file__).read_bytes()
    lines = script.decode("ascii").splitlines(True)
    results = []
    with tempfile.TemporaryDirectory() as td:
        for i, (old, new) in enumerate(swaps, 1):
            tag = "# edit:%02d" % i
            ids = [j for j,l in enumerate(lines) if l.rstrip().endswith(tag)]
            check(len(ids), 1, "missing mutation marker")
            j = ids[0]
            check(lines[j].count(old), 1, "missing mutation operand")
            edit = lines[:]
            edit[j] = lines[j].replace(old, new, 1)
            check(sum(a != b for a,b in zip(lines, edit)), 1, "nonlocal mutation")
            path = Path(td).joinpath("mutant_%02d.py" % i)
            path.write_bytes("".join(edit).encode("ascii"))
            results_i = []
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                x = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, check=False)
                check(x.returncode, 1, "surviving or crashed %02d" % i)
                check(x.stderr, b"", "stderr on mutant")
                check(x.stdout.startswith(b"REJECT "), True, "no rejection")
                check(x.stdout not in (b"REJECT width\n", b"REJECT format\n"), True, "non-mathematical rejection")
                results_i.append(x.stdout)
            check(results_i[0], results_i[1], "optimized mismatch")
            results.append(("%02d:" % i).encode("ascii") + results_i[0])
    return len(results), hashlib.sha256(b"".join(results)).hexdigest()


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    contents = Path(__file__).read_bytes()
    check(contents.isascii() and b"\r" not in contents and contents.endswith(b"\n"), True, "format")
    check(max(len(s) for s in contents.splitlines()) <= 115, True, "width")
    tree = ast.parse(contents)
    bad = any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(tree))
    bad = bad or any(isinstance(x, ast.Constant) and isinstance(x.value, float) for x in ast.walk(tree))
    check(bad, False, "forbidden syntax")
    counts = run()
    if sys.argv[1:] == ["--mutations"]:
        n, digest = mutations()
        print("MUTANTS %d/%d rejected in both modes; sha256 %s" % (n, n, digest))
    else:
        check(sys.argv[1:], [], "usage")
    print("PASS " + json.dumps(counts, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    try:
        main()
    except ValueError as exc:
        print("REJECT " + str(exc))
        sys.exit(1)
