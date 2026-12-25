from fractions import Fraction as Fr
from itertools import permutations, product
from math import gcd
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


class Mismatch(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Mismatch(tag)


def lcm2(a, b):
    return divmod(a * b, gcd(a, b))[0]


def perm_type(p):
    inv = sum(a > b for i, a in enumerate(p) for b in p[i + 1:])
    seen = set()
    order = 1
    for i in range(len(p)):
        cyc = 0
        while i not in seen:
            seen.add(i)
            cyc += 1
            i = p[i]
        if cyc:
            order = lcm2(order, cyc)
    return inv % 2, order


def order_dist(n, even):
    dist = {}
    for p in permutations(range(n)):
        sign, e = perm_type(p)
        if even and sign:
            continue
        dist[e] = dist.get(e, 0) + 1
    return dist


def harmonic_mean(dist, central):
    tot = sum(dist.values())
    mass = sum(Fr(k, e) for e, k in dist.items())
    if central:
        tot *= 2
        mass += sum(Fr(k, lcm2(e, 2)) for e, k in dist.items())
    return tot * Fr(mass.denominator, mass.numerator)


def odd_fibre(p, signs):
    count = 0
    for vec in product(range(p), repeat=len(signs)):
        if all((a + s * a) % p == 0 for a, s in zip(vec, signs)):
            count += 1
    return count


def permvec(v, q):
    return sum(((v >> i) & 1) << a for i, a in enumerate(q))


def roots2(vecs, q, shift):
    return sum((v ^ permvec(v, q) ^ shift) == 0 for v in vecs)


def run_suite():
    a5 = order_dist(5, True)
    s5 = order_dist(5, False)
    need(a5 == {1: 1, 2: 15, 3: 20, 5: 24}, "A5 classes")
    need(s5 == {1: 1, 2: 25, 3: 20, 4: 30, 5: 24, 6: 20}, "S5 classes")
    need(harmonic_mean(a5, True) == Fr(1200, 337), "A5 sharp")
    need(harmonic_mean(s5, True) == Fr(7200, 1961), "S5 sharp")
    need(harmonic_mean(order_dist(6, True), False) == Fr(2700, 761), "A6")
    need(Fr(1200, 337) > Fr(2700, 761) > Fr(1764, 499) > Fr(3600, 1063), "ordering")
    need(Fr(7200, 1961) > Fr(1200, 337), "S5 > A5")
    need(odd_fibre(3, [-1, 1]) == 3, "odd norm")
    need(odd_fibre(5, [1, 1]) == 1, "central norm")
    vecs = [x for x in range(32) if bin(x).count("1") % 2 == 0]
    t_inv = (1, 0, 3, 2, 4)
    u_inv = (4, 3, 2, 1, 0)
    need(len(vecs) == 16, "augmentation")
    need(roots2(vecs, t_inv, 0) == 4, "rank two")
    need(roots2(vecs, t_inv, 17) == 0, "inconsistent affine")
    need(roots2(vecs, t_inv, 3) == 4, "translated kernel")
    need(sum(permvec(permvec(v, t_inv), u_inv) == v for v in vecs) == 1, "order five")
    odd_def = Fr(4, 9) + 15 * Fr(2, 9)
    bin_def = Fr(15, 32) + 15 * Fr(3, 16)
    need(odd_def == Fr(34, 9) and odd_def > Fr(187, 60), "odd deficit")
    need(bin_def == Fr(105, 32) and bin_def > Fr(187, 60), "binary deficit")


MUTANTS = (
    ("sum(a > b", "sum(a == b"),
    ("order = lcm2(order, cyc)", "order = max(order, cyc)"),
    ("if even and sign:", "if even and not sign:"),
    ("tot *= 2", "tot += 2"),
    ("lcm2(e, 2)", "lcm2(e, 3)"),
    ("a + s * a", "a - s * a"),
    ("== 0 for a, s", "!= 0 for a, s"),
    ("& 1) << a", "& 1) << i"),
    ("v ^ permvec(v, q) ^ shift", "v ^ permvec(v, q)"),
    ("Fr(4, 9) + 15", "Fr(4, 9) + 14"),
    ("Fr(15, 32) + 15", "Fr(15, 32) + 14"),
)


def audit_source(raw):
    need(all(x < 128 for x in raw) and 13 not in raw, "ascii-lf")
    need(all(len(line) <= 115 for line in raw.splitlines()), "width")
    need(bytes([47]) not in raw and bytes([92]) not in raw, "slash")
    need(bytes([42, 42]) not in raw, "power")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--worker" in sys.argv[1:]:
        try:
            run_suite()
        except Mismatch as exc:
            print("REJECT", exc)
            raise SystemExit(7)
        raise SystemExit(0)
    raw = Path(__file__).read_bytes()
    audit_source(raw)
    run_suite()
    text = raw.decode("ascii")
    head, sep, tail = text.partition("MUTANTS =")
    with TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS, 1):
            need(head.count(old) == 1, "anchor-" + str(idx))
            mut_path = Path(tmp).joinpath("mut_" + str(idx) + ".py")
            mut_path.write_bytes((head.replace(old, new, 1) + sep + tail).encode("ascii"))
            res = []
            for flags in ([], ["-O"]):
                proc = run(
                    [sys.executable, "-B", "-S"] + flags + [str(mut_path), "--worker"],
                    capture_output=True,
                    timeout=60,
                )
                need(proc.returncode == 7 and proc.stderr == b"", "kill-" + str(idx))
                res.append(proc.stdout)
            need(res[0] == res[1] and res[0].startswith(b"REJECT "), "dual-" + str(idx))
    print("MEHMOOD_36923_VERIFIED mutants=" + str(len(MUTANTS)))


if __name__ == "__main__":
    main()
