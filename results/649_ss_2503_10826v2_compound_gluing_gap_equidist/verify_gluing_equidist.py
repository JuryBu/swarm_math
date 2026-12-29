"""Exact tests for the gap-equidistribution criterion. Normal run or --mutate."""
import itertools
import os
import subprocess
import sys
import tempfile
from functools import lru_cache
from math import gcd, prod

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Disagreement(Exception):
    pass


def require(actual, expected, label):
    if actual != expected:
        raise Disagreement((label, actual, expected))


def generators(a, b):
    return tuple(prod(b[:i]) * prod(a[i:]) for i in range(len(a) + 1))


def factors(a, b):
    cumulative = 1
    active = []
    for left, step in zip(a, b):
        cumulative *= step
        if left > 1 and cumulative > 1:
            active.append((left, cumulative))
    scale = 1
    upper, lower = [], []
    for left, right in reversed(active):
        upper.extend((scale, scale * left * right))
        lower.extend((scale * left, scale * right))
        scale *= left
    return tuple(upper), tuple(lower)


def signature(values, modulus):
    folded, flip, phase = [], 0, 0
    for v in values:
        r = v % modulus
        if 2 * r > modulus:
            r = modulus - r
            flip += 1
            phase += r
        folded.append(r)
    return sorted(folded), flip % 2, phase % modulus


def criterion(upper, lower, modulus):
    if modulus == 1:
        return True
    if any(gcd(v, modulus) != 1 for v in lower):
        return False
    return signature(upper, modulus) == signature(lower, modulus)


@lru_cache(maxsize=4096)
def gaps(gs):
    # Coin membership; stop at one full block of min(gs) consecutive members.
    least = min(gs)
    reach = bytearray([1])
    missing = []
    block = 1
    while block < least:
        n = len(reach)
        yes = any(g <= n and reach[n - g] for g in gs)
        reach.append(int(yes))
        if yes:
            block += 1
        else:
            missing.append(n)
            block = 0
    return tuple(missing)


def gap_equality(missing, m):
    if len(missing) % m:
        return False
    freq = [0] * m
    for n in missing:
        freq[n % m] += 1
    return min(freq) == max(freq)


def circular(values, m):
    # Product of binomials in Z[X] modulo X**m - 1; no folding.
    v = [1] + [0] * (m - 1)
    for n in values:
        v = [x - v[(j - n) % m] for j, x in enumerate(v)]
    return v


def admissible(a, b):
    return all(gcd(a[i], b[j]) == 1 for i in range(len(a)) for j in range(i + 1))


def small_checks():
    require(gaps((6, 9, 20)), (1, 2, 3, 4, 5, 7, 8, 10, 11, 13, 14, 16, 17, 19, 22, 23, 25, 28, 31, 34, 37, 43),
            "coin oracle")
    require(factors((2, 3, 1, 5), (1, 2, 7, 3)), ((1, 210, 5, 30), (5, 42, 15, 10)), "active factors")
    require(factors((4, 1), (1, 7)), ((), ()), "identity factors")
    require(signature([1, 2, 6, 6, 6], 7), ([1, 1, 1, 1, 2], 1, 3), "phase and odd parity")
    require(signature([13, 12, 12, 12], 7), ([1, 2, 2, 2], 0, 0), "folded multiplicity")
    require(signature([3], 2), ([1], 0, 0), "self-opposite")
    require(criterion((1, 9), (3, 3), 3), False, "nonunit")
    require(criterion((), (), 17), True, "empty")
    require(criterion((1, 5), (3, 3), 1), True, "one")
    require(criterion((1, 15), (3, 5), 2), True, "odd pair")
    require(criterion((1, 6), (2, 3), 3), False, "forbidden prime")
    for m in range(2, 16):
        reps = tuple(i for i in range(1, m) if gcd(i, m) == 1)
        lists = list(itertools.combinations_with_replacement(reps, 2))
        vals = {t: (signature(t, m), circular(t, m)) for t in lists}
        for i, s in enumerate(lists):
            a, ca = vals[s]
            for t in lists[:i + 1]:
                b, cb = vals[t]
                require(a == b, ca == cb, ("canonical", m, s, t))
    for a, b in [((2, 3), (5, 7)), ((2, 1), (1, 3)), ((2, 3), (1, 5)), ((3, 3), (2, 5))]:
        u, v = factors(a, b)
        missing = gaps(generators(a, b))
        for m in range(1, 35):
            require(criterion(u, v, m), gap_equality(missing, m), ("case", a, b, m))


def apery_box(a, gs):
    values = [0]
    for width, step in zip(a, gs[1:]):
        values = [w + j * step for w in values for j in range(width)]
    return values


def derivative_uniform(box, base, m):
    weight = [0] * m
    for w in box:
        weight[w % m] += w
    coeff = [weight[r] - weight[r - 1] for r in range(m)]
    coeff[0] += base
    return min(coeff) == max(coeff)


def binary_gluings():
    families = ((2, 3), (2, 5), (3, 4), (3, 5), (4, 5))
    pairs = trials = 0
    for (r, s), (w, z) in itertools.product(families, repeat=2):
        for a in sorted({2 * w, 2 * z, w + z}):
            for b in sorted({2 * r, 2 * s, r + s}):
                if gcd(a, b) != 1:
                    continue
                pairs += 1
                upper = (1, a * b, a, a * r * s, b, b * w * z)
                lower = (a, b, a * r, a * s, b * w, b * z)
                miss = gaps((a * r, a * s, b * w, b * z))
                for m in range(1, 33):
                    require(criterion(upper, lower, m), gap_equality(miss, m), ("binary", r, s, w, z, a, b, m))
                    trials += 1
    print("binary_gluings=%d binary_modulus_tests=%d" % (pairs, trials))


def exhaustive():
    counts, total, hits, poles, goodpoles, badpoles = [], 0, 0, 0, 0, 0
    for k, cap in enumerate((20, 8, 5, 4), 1):
        domain = list(itertools.product(range(1, cap + 1), repeat=k))
        nseq = 0
        for a in domain:
            for b in domain:
                if not admissible(a, b):
                    continue
                nseq += 1
                gs = generators(a, b)
                miss = gaps(gs)
                genus2 = sum((c - 1) * g for c, g in zip(a, gs[1:])) - gs[0] + 1
                require(2 * len(miss), genus2, ("genus", a, b))
                box = apery_box(a, gs)
                excluded = set(miss)
                require(sorted(w % gs[0] for w in box), list(range(gs[0])), ("box residues", a, b))
                require(all(w not in excluded and (w < gs[0] or w - gs[0] in excluded) for w in box),
                        True, ("minimal representatives", a, b))
                up, down = factors(a, b)
                for m in range(1, 33):
                    yes = criterion(up, down, m)
                    require(yes, gap_equality(miss, m), ("distribution", a, b, m))
                    total += 1
                    hits += int(yes)
                    if m > 1 and gs[0] % m == 0:
                        require(derivative_uniform(box, gs[0], m), yes, ("pole derivative", a, b, m))
                        poles += 1
                        goodpoles += int(yes)
                        badpoles += int(not yes)
        counts.append(nseq)
    print("tuples_by_length=" + ",".join(map(str, counts)))
    print("modulus_tests=%d positive=%d base_poles=%d pole_positive=%d pole_negative=%d"
          % (total, hits, poles, goodpoles, badpoles))


def mutants():
    return [
        ("cumulative *= step", "cumulative += step"),
        ("left > 1 and cumulative > 1", "left >= 1 and cumulative > 1"),
        ("left > 1 and cumulative > 1", "left > 1 and cumulative >= 1"),
        ("active.append((left, cumulative))", "active.append((left, step))"),
        ("reversed(active)", "iter(active)"),
        ("scale * left * right", "scale * right"),
        ("upper.extend((scale,", "upper.extend((1,"),
        ("scale * left, scale * right", "scale * left, right"),
        ("scale *= left", "scale *= right"),
        ("r = v % modulus", "r = v"),
        ("2 * r > modulus", "2 * r >= modulus"),
        ("r = modulus - r", "r = modulus - r + 1"),
        ("flip += 1", "flip += 2"),
        ("phase += r", "phase += 1"),
        ("return sorted(folded),", "return sorted(set(folded)),"),
        ("flip % 2, phase % modulus", "flip, phase % modulus"),
        ("flip % 2, phase % modulus", "flip % 2, phase"),
        ("if modulus == 1:", "if modulus <= 3:"),
        ("gcd(v, modulus) != 1", "gcd(v, modulus) == 1"),
        ("signature(lower, modulus)", "signature(upper, modulus)"),
    ]


def mutation_suite():
    with open(__file__, "r", encoding="ascii", newline="") as f:
        source = f.read()
    lead, sep, tail = source.partition("def mutants():")
    if not sep:
        raise ValueError("missing mutation boundary")
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for index, (src, dst) in enumerate(mutants(), 1):
            if lead.count(src) != 1:
                raise ValueError(("nonunique site", index))
            body = lead.replace(src, dst) + sep + tail
            path = os.path.join(tmp, "candidate_%02d.py" % index)
            with open(path, "w", encoding="ascii", newline="\n") as f:
                f.write(body)
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            proc = subprocess.run(cmd + [path, "--witness"], capture_output=True, timeout=60)
            if proc.returncode != 7 or not proc.stdout.startswith(b"DISAGREEMENT") or proc.stderr:
                raise ValueError(("survivor or invalid kill", index, proc.returncode, proc.stdout, proc.stderr))
            killed += 1
    print("physical_mutants=%d killed=%d survivors=0" % (len(mutants()), killed))


def main():
    args = sys.argv[1:]
    if args == ["--mutate"]:
        mutation_suite()
    elif not args or args == ["--witness"]:
        small_checks()
        if not args:
            exhaustive()
            binary_gluings()
    else:
        raise ValueError("expected no arguments or --mutate")


if __name__ == "__main__":
    try:
        main()
    except Disagreement as exc:
        print("DISAGREEMENT", exc)
        sys.exit(7)
