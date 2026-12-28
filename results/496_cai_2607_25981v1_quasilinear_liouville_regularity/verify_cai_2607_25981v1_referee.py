"""Exact local algebra and finite model checks; not a proof of the analytic estimates."""
import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path


class Mismatch(Exception):
    pass


def need(test, name):
    if not test:
        raise Mismatch(name)


def distances(n, r, d):
    minus = r - d  # ALT: r + d
    plus = r + d  # ALT: r - d
    low = Q(minus, r) ** n  # ALT: Q(minus, r) ** (n - 1)
    high = Q(plus, r) ** n  # ALT: Q(plus, r) ** (n + 1)
    vd = 2 ** n  # ALT: 2 ** (n - 1)
    cap = 2 ** (n - 1)  # ALT: 2 ** n
    return low, high, vd, cap


def selection(points, values, start):
    path = [start]
    while True:
        i = path[-1]
        radius = Q(1, values[i])  # ALT: Q(2, values[i])
        for j, z in enumerate(points):
            close = abs(z - points[i]) < radius  # ALT: abs(z - points[i]) <= radius
            large = values[j] > 2 * values[i]  # ALT: values[j] >= 2 * values[i]
            if close and large:
                path.append(j)
                break
        else:
            return path


def scale(n, m, m0, c):
    side = 2 * m  # ALT: 3 * m
    radius = Q(1, side)  # ALT: Q(2, side)
    outer = 2 * radius  # ALT: 3 * radius
    lam = side ** n  # ALT: side ** (n - 1)
    cap = side ** n  # ALT: side ** (n + 1)
    low = lam * radius ** n  # ALT: lam * radius ** (n - 1)
    high = cap * radius ** n  # ALT: cap * radius ** (n + 1)
    vol = radius ** n  # ALT: radius ** (n + 1)
    mass = cap * vol  # ALT: cap + vol
    displacement = Q(2, m0)  # ALT: Q(1, m0)
    tail = Q(5, 2 * m0)  # ALT: Q(4, 2 * m0)
    # exp lower bound is (2m)^n exp(e0) 2^e2; independently recombine below.
    e0 = 1 - c  # ALT: 1 + c
    e2 = -c * n  # ALT: c * n
    return (outer, radius, low, high, mass, displacement, tail, e0, e2)


def bubble(n, s, b):
    # Use r=s^(n-1) to keep all powers rational. u_r is negative at r>0.
    h = n - 1  # ALT: n + 1
    q = Q(n, h)  # ALT: Q(h, n)
    r = s ** h  # ALT: s ** n
    z = b * s ** n  # ALT: b * s ** (n - 1)
    den = 1 + z  # ALT: 2 + z
    amplitude = n * b * q  # ALT: (n - 1) * b * q
    ur = Q(-amplitude * s, den)  # ALT: Q(amplitude * s, den)
    drds = h * s ** (h - 1)  # ALT: h * s ** h
    dends = n * b * s ** (n - 1)  # ALT: (n - 1) * b * s ** (n - 1)
    urs = Q(-amplitude * (den - s * dends), den ** 2)  # ALT: Q(-amplitude * (den + s * dends), den ** 2)
    urr = Q(urs, drds)  # ALT: urs * drds
    flux = abs(ur) ** (n - 2) * ur  # ALT: abs(ur) ** (n - 1) * ur
    tangent = (n - 1) * abs(ur) ** (n - 2)  # ALT: n * abs(ur) ** (n - 2)
    div = tangent * urr + Q(h * flux, r)  # ALT: tangent * urr - Q(h * flux, r)
    rho0 = n * amplitude ** h  # ALT: h * amplitude ** h
    rho = Q(rho0, den ** n)  # ALT: Q(rho0, den ** h)
    integrated = -r ** h * flux  # ALT: r ** h * flux
    return (r, z, ur, -div, rho, rho0, integrated)


def thresholds(n):
    q = Q(n, n - 1)
    grad = q - 1  # ALT: q + 1
    second = q - 2  # ALT: q - 3
    flux_order = (q - 1) * (n - 1)  # ALT: (q - 1) * (n - 2)
    tail = n * q  # ALT: n * (q - 1)
    density_order = n - 1 - tail  # ALT: n - tail
    da_order = n - 2  # ALT: n - 1
    pole_flux_order = n - 1 + flux_order  # ALT: n + flux_order
    return grad, second, flux_order, tail, density_order, da_order, pole_flux_order


def check_geometry():
    for n, r, d in itertools.product(range(2, 10), (12, 21, 100), (1, 5, 9)):
        lo, hi, vd, cs = distances(n, r, d)
        need(lo * r ** n == (r - d) ** n and hi * r ** n == (r + d) ** n, "BG squeeze")
        need(0 < lo < 1 < hi and vd * r ** n == (2 * r) ** n, "ball doubling")
        need(cs * r ** (n - 1) == (2 * r) ** (n - 1), "segment area comparison")
    # Compare terminating discrete selections against independent all-steps/maximality oracle.
    seqs = 0
    steps = 0
    for vals in itertools.product((1, 2, 3, 6), repeat=4):
        pts = (Q(0), Q(1, 4), Q(1, 2), Q(1))
        for start in range(4):
            path = selection(pts, vals, start)
            seqs += 1
            steps += len(path) - 1
            need(len(path) == len(set(path)), "loop")
            length = Q(0)
            for a, b in zip(path, path[1:]):
                delta = abs(pts[b] - pts[a])
                need(vals[b] > vals[a] + vals[a] and vals[a] * delta < 1, "improper step")
                length += delta
            y = path[-1]
            need(vals[y] >= vals[start] and length * vals[start] < 2, "chain size")
            for z in range(4):
                if abs(pts[z] - pts[y]) * vals[y] < 1:
                    need(vals[z] <= vals[y] + vals[y], "open ball stopping test")
    for k in range(2, 17):
        # Force k genuine jumps; lexicographic selection visits the nearest eligible successor.
        vals = [3 ** j for j in range(k + 1)]
        pts = [Q(0)]
        for v in vals[:-1]:
            pts.append(pts[-1] + Q(2, 3 * v))
        chain = selection(pts, vals, 0)
        need(chain == list(range(k + 1)), "multistep witness")
        need(pts[-1] == 1 - Q(1, 3 ** k) and pts[-1] < 2, "long-chain displacement")
        seqs += 1
        steps += len(chain) - 1
    for k in range(1, 42):
        bound = sum((Q(1, 2 ** i) for i in range(k)), Q(0))
        need(bound + Q(1, 2 ** (k - 1)) == 2 and bound < 2, "partial geometric sum")
    return seqs, steps


def check_scale():
    count = 0
    for n, m0, gain, c in itertools.product(range(2, 13), (Q(1, 19), Q(4, 3), 7), (1, 3, 7), (1, 4)):
        m = m0 * gain
        outer, t, lo, hi, mass, disp, reach, a, b = scale(n, m, m0, c)
        need(outer * m == 1 and t + t == outer, "nested radii")
        need(lo == hi == mass == 1, "dimensionless cancellation")
        need(disp * m0 == 2 and reach * m0 == Q(5, 2) and disp + t <= reach, "tail enclosure")
        need(a + c == 1 and b + c * n == 0, "Harnack lower bound exponents")
        for p in (n - 1, n, n + 1):
            wrong = (2 * m) ** p * t ** n
            need((wrong == 1) == (p == n), "power sensitivity")
        count += 1
    return count


def check_bubbles():
    count = 0
    for n in range(2, 13):
        h = n - 1
        grad, second, fo, tail, far, dao, pole = thresholds(n)
        need(grad * h == 1 and second * h == 2 - n, "gradient and second difference powers")
        need((second < 0) == (n > 2) and fo == 1 and pole == n, "origin flux and regularity")
        need(tail * h == n ** 2 and (far + 1) * h == -n, "infinite-end mass exponent")
        need(dao == h - 1 and ((dao == 0) == (n == 2)), "critical flux derivative order")
        for s, b in itertools.product((Q(1, 3), Q(1), Q(11, 7)), (Q(1, 7), Q(1), Q(5, 3))):
            r, z, ur, lhs, rhs, peak, enclosed = bubble(n, s, b)
            need(r == s ** h and z == b * s * r, "radial reparametrization")
            need(ur < 0 and (1 + z) * h * ur == -(n ** 2) * b * s, "radial derivative")
            need(peak * h ** h == n * (n ** 2 * b) ** h, "peak normalization")
            need(lhs == rhs and rhs * (1 + z) ** n == peak, "radial PDE")
            # Closed primitive of rho(r) r^(n-1), normalized per unit sphere area.
            primitive = Q((n * n * z) ** h, (h * (1 + z)) ** h)
            need(primitive == enclosed and 0 < enclosed < Q(n * n, h) ** h, "surface flux")
            count += 1
        for a in (-7, -1, 0, 2, 5):
            pos = abs(a) ** (n - 2) * a
            neg = abs(-a) ** (n - 2) * (-a)
            need(neg == -pos, "flux sign")
    return count


def all_cases():
    paths, steps = check_geometry()
    scales = check_scale()
    samples = check_bubbles()
    return "paths=%d steps=%d scales=%d bubbles=%d" % (paths, steps, scales, samples)


def mutations():
    blob = Path(__file__).read_bytes()
    need(not blob.startswith(b"#!") and b"\r" not in blob and blob.endswith(b"\n"), "LF")
    src = blob.decode("ascii").splitlines(True)
    need(max(len(s.rstrip("\n")) for s in src) <= 115, "width")
    tree = ast.parse(blob)
    for node in ast.walk(tree):
        need(type(node).__name__ not in ("As" + "sert", "D" + "iv"), "forbidden syntax")
        if isinstance(node, ast.Constant):
            need(type(node.value).__name__ != "fl" + "oat", "inexact number")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    mark = "  # " + "ALT: "
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i, line in enumerate(src):
            if mark not in line:
                continue
            lhs, alternative = line.rstrip("\n").split(mark)
            old = lhs.split(" = ", 1)
            need(len(old) == 2 and old[1] != alternative, "mutation form")
            changed = list(src)
            changed[i] = old[0] + " = " + alternative + "\n"
            f = Path(tmp, "case_%03d.py" % i)
            f.write_bytes("".join(changed).encode("ascii"))
            need(sum(a != b for a, b in zip(src, f.read_text(encoding="ascii").splitlines(True))) == 1, "diff")
            run = subprocess.run([sys.executable] + flags + [str(f), "leaf"], capture_output=True)
            need(run.returncode == 7 and not run.stderr and run.stdout.startswith(b"FAIL "), "survivor %d" % i)
            killed += 1
    need(killed >= 40, "too few mutants")
    return killed


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    try:
        summary = all_cases()
        if sys.argv[1:] == ["leaf"]:
            print("PASS " + summary)
        else:
            need(not sys.argv[1:], "arguments")
            print("PASS %s physical_mutants_killed=%d" % (summary, mutations()))
    except Mismatch as exc:
        print("FAIL " + str(exc))
        return 7
    return 0


if __name__ == "__main__":
    sys.exit(main())
