import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(p, tag):
    if not p:
        raise SystemExit("CHECK FAILED: " + tag)


def seeds(g):
    result = []
    for j in range(1 << g):
        base = j << j  # M01
        d = g + j  # M02
        for u in range(1 << j):
            result.append((d, base + u))  # M03
    return result


def block(ss, i, v):
    return [(d + i, (w << i) + v) for d, w in ss]  # M04


def step(d, w, depth, x):
    pos = x >> (depth - d - 1)  # M05
    if (pos >> 1) != w:
        return 0  # M06
    return 1 - 2 * (pos % 2)  # M07


def weight(d, i):
    return Q(1 << i, 1 << d)  # M08


def windows(a, g, n):
    length = 1 << g
    out = []
    for i in range(n + 1):
        start = g + i  # M09
        out.append(Q(sum(a[start:start + length]), length))  # M10
    return out


def gap(a, g, i):
    length = 1 << g
    return Q(a[g + i + length] - a[g + i], length)  # M11


def abel(b, coeff):
    z = Q(0)
    for i in range(len(b) - 1):
        z += (b[i] - b[i + 1]) * sum(coeff[:i + 1])  # M12
    return z


def budget(gamma, tol, n):
    length = 1
    while length * tol < 2 * gamma * n:  # M13
        length *= 2
    g = length.bit_length() - 1  # M14
    m = g + length - 1 + n  # M15
    return g, m


def jitter(d, w, denom):
    return Q((3 * d + 5 * w) % 7, 7 * denom)


def spectral(ds, bs, i, a, perturb, denom):
    osum = Q(0)
    for d, w in ds:
        if (d, w) in bs:
            value = a[d]  # M16
            if perturb:
                value += jitter(d, w, denom)  # M17
            osum += weight(d, i) * value  # M18
    return osum


def local_value(x, depth, g, i, v):
    j = x >> (depth - g)
    ignored = g + j
    code = (x >> (depth - ignored - i - 1)) % (1 << (i + 1))  # M19
    if code // 2 != v:
        return 0
    return 1 if code % 2 == 0 else -1  # M20


def model(g, n):
    length = 1 << g
    m = n + length - 1 + g
    depth = m + 1
    ss = seeds(g)
    keys = [(i, v) for i in range(n + 1) for v in range(1 << i)]
    shapes = {k: block(ss, *k) for k in keys}
    indices = {k: set(v) for k, v in shapes.items()}
    need(len(ss) == (1 << length) - 1, "every seed")
    leaves = 1 << depth
    need(set().union(*indices.values()) == {h for hs in shapes.values() for h in hs}, "supports")
    need(sum(map(len, indices.values())) == len(set().union(*indices.values())), "index collisions")
    a = [((k * k + 3 * k + 2) % 17) - 8 for k in range(m + 1)]
    b = windows(a, g, n)
    denom = 8 ** m
    mass = []
    for i, v in keys:
        bs = shapes[i, v]
        expected_mass = Q(1, length)
        for j in range(length):
            mass_j = sum(weight(d, i) for d, w in bs if w >> (d - g) == j)
            need(mass_j == expected_mass, "equal cell mass")
        for p in keys:
            for pert in (False, True):
                has = spectral(shapes[p], indices[i, v], i, a, pert, denom)
                if p != (i, v):
                    need(has == 0, "off diagonal")
                elif not pert:
                    need(has == b[i], "moving average")
                else:
                    err = has - b[i]
                    independent = sum(jitter(d, w, denom) * Q(1, 2 ** (d - i)) for d, w in bs)
                    need(err == independent and 0 <= err < Q(1, denom), "perturbation")
        nz = 0
        for x in range(leaves):
            h = sum(step(d, w, depth, x) for d, w in bs)
            need(h == local_value(x, depth, g, i, v), "bit-coordinate realization")
            nz += abs(h)
            if i and h:
                parent = local_value(x, depth, g, i - 1, v >> 1)
                need(parent == 1 - 2 * (v % 2), "faithful sign child")
        need(nz == leaves >> i, "norm of compressed Haar")
        mass.append(nz)
    need(all(b[i + 1] - b[i] == gap(a, g, i) for i in range(n)), "telescoping")
    return len(keys), sum(mass)


def exhaustive():
    cases = 0
    for g, n in ((0, 3), (1, 3), (2, 2)):
        length = 1 << g
        for tail in itertools.product((-3, 2), repeat=length + n):
            a = [0] * g + list(tail)
            b = windows(a, g, n)
            need(min(tail) <= b[-1] <= max(tail), "convex scalar")
            tv = sum(abs(b[i] - b[i + 1]) for i in range(n))
            need(tv * length <= n * (max(tail) - min(tail)), "total variation")
            for coeff in itertools.product((-2, 1), repeat=n + 1):
                direct = sum((x - b[-1]) * y for x, y in zip(b, coeff))
                need(direct == abel(b, coeff), "Abel identity")
            cases += 1
    for gamma, tol, n in itertools.product((1, 3, 5), (1, 2, 5, 17), range(1, 9)):
        g, m = budget(gamma, tol, n)
        lval = 2 ** g
        need(tol * lval >= 2 * gamma * n, "enough shifts")
        need(lval == 1 or tol * lval < 4 * gamma * n, "minimal shifts")
        need(m == n + (lval - 1) + g, "ambient depth")
    return cases


def run():
    results = [model(g, n) for g, n in ((0, 0), (0, 3), (1, 2), (2, 2), (2, 3))]
    print("faithful block models:", results)
    print("exhaustive two-symbol sequences:", exhaustive())
    print("PASS")


def mutations():
    changes = (
        ("j << j", "j"),
        ("g + j", "g"),
        ("base + u", "base"),
        ("(w << i) + v", "(w << i)"),
        ("depth - d - 1", "depth - d"),
        ("return 0", "return 1"),
        ("pos % 2", "(pos + 1) % 2"),
        ("Q(1 << i, 1 << d)", "Q(1, 1 << d)"),
        ("g + i", "g"),
        ("start + length", "start + length - 1"),
        (" - a[g + i]", " + a[g + i]"),
        ("coeff[:i + 1]", "coeff[:i]"),
        (" < 2 * gamma", " <= 2 * gamma"),
        ("bit_length() - 1", "bit_length()"),
        ("length - 1 + n", "length + n"),
        ("a[d]", "a[0]"),
        ("value +=", "value -="),
        ("weight(d, i)", "weight(d, 0)"),
        ("depth - ignored - i - 1", "depth - ignored - i"),
        ("== 0 else -1", "!= 0 else -1"),
    )
    with open(__file__, encoding="ascii", newline="") as stream:
        original = stream.read()
    need("\r" not in original and max(map(len, original.splitlines())) <= 115, "source format")
    with tempfile.TemporaryDirectory() as temp:
        for pos, (old, new) in enumerate(changes, 1):
            lines = original.splitlines(keepends=True)
            mark = "  # M%02d\n" % pos
            found = [j for j, s in enumerate(lines) if s.endswith(mark)]
            need(len(found) == 1, "mutation marker")
            j = found[0]
            need(lines[j].count(old) == 1, "single replacement")
            lines[j] = lines[j].replace(old, new, 1)
            path = os.path.join(temp, "physical_%02d.py" % pos)
            with open(path, "w", encoding="ascii", newline="\n") as stream:
                stream.writelines(lines)
            result = subprocess.run([sys.executable, "-B", "-S", path], capture_output=True, check=False)
            need(result.returncode != 0 and b"CHECK FAILED:" in result.stderr, "surviving mutation %d" % pos)
    print("physical numerical mutations killed: %d of %d" % (len(changes), len(changes)))


if __name__ == "__main__":
    if sys.argv[1:] == ["--mutate"]:
        run()
        mutations()
    elif len(sys.argv) == 1:
        run()
    else:
        raise SystemExit("expected no arguments or --mutate")
