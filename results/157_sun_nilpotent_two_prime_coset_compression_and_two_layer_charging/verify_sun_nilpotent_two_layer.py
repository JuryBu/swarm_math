from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(ok, label):
    if not ok:
        raise ValueError("REJECT " + label)


def sign(i):
    return -1 if i % 2 else 1


def split(p, cs, want):
    i = max(i for i in range(want + 1) if cs[i])
    cs[i] -= 1
    for j in range(i + 1, want + 1):
        cs[j] += p - 1


def mass(p, cs):
    return sum(c * pow(p, len(cs) - 1 - i) for i, c in enumerate(cs))


def dihedral(a, b):
    i, f = divmod(a, 2)
    j, g = divmod(b, 2)
    rot = (i + sign(f) * j) % 4
    flip = f ^ g
    return 2 * rot + flip


def run_math():
    for p in (2, 3, 5):
        for a, b, c in product(range(1, 5), repeat=3):
            cs = [1, 0, 0, 0, 0]
            for x in (a, b, c):
                old = mass(p, cs)
                cost = pow(p, 4 - x)
                if cost <= old:
                    split(p, cs, x)
                    ck(all(0 <= d < p for d in cs), "digits")
                    ck(mass(p, cs) + cost == old, "account")
    for q in (2, 3, 5):
        for i, j in combinations(range(5), 2):
            units = pow(q, i)
            size = pow(q, j)
            occupied = max(u for u in range(units + 1) if F(u, units) + F(1, size) <= 1)
            ck(occupied + 1 == units, "integral_grid_charge")
    h = {0, 1}
    left = {dihedral(2, x) for x in h}
    right = {dihedral(x, 2) for x in h}
    ck(left == {2, 3} and right == {2, 7}, "non_normal_d8")
    ck(dihedral(3, 3) == 0 and dihedral(2, 2) == 4, "d8_orders")
    dom = set(product(range(8), range(9)))
    cc = [(h, 0, 1), ({4, 5}, 0, 3), ({2, 3, 6, 7}, 0, 9), (left, 3, 9), (left, 1, 3)]
    for a_set, _, _ in cc:
        g = min(a_set)
        inv = next(x for x in range(8) if dihedral(x, g) == 0)
        sub = {dihedral(inv, x) for x in a_set}
        ck(all(dihedral(x, y) in sub for x in sub for y in sub), "coset_verify")
    rect = [{(x, y) for x, y in dom if x in a_set and (y - z) % q == 0} for a_set, z, q in cc]
    ck(sum(map(len, rect)) == len(set.union(*rect)), "product_disjoint")
    want = [4, 12, 18, 36, 12]
    ck(all(len(r) * idx == 72 for idx, r in zip(want, rect)), "product_indices")
    cyc = [(1, 4), (3, 12), (0, 18), (30, 36), (7, 12)]
    im = [{i for i in range(36) if (i - a0) % m == 0} for a0, m in cyc]
    ck(all(len(r) * idx == 36 for idx, r in zip(want, im)), "crt_indices")
    ck(sum(map(len, im)) == len(set.union(*im)), "crt_disjoint")

# MUTATIONS
MUT = [
    ("cs[i] -= 1", "cs[i] += 1"),
    ("cs[j] += p - 1", "cs[j] += p"),
    ("range(i + 1, want + 1)", "range(i + 1, want)"),
    ("max(i for i in range(want + 1)", "min(i for i in range(want + 1)"),
    ("len(cs) - 1 - i", "len(cs) - 1 + i"),
    ("F(u, units) + F(1, size)", "F(u, units) - F(1, size)"),
    ("pow(p, 4 - x)", "pow(p, x - 1)"),
    ("(i + sign(f) * j) % 4", "(i + j) % 4"),
    ("flip = f ^ g", "flip = f | g"),
    ("return 2 * rot + flip", "return rot + 2 * flip"),
    ("(30, 36)", "(0, 36)"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    run_math()
    if "--probe" in sys.argv:
        return
    body, trailer = Path(__file__).read_text(encoding="ascii").split("# MUTATIONS", 1)
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUT):
            ck(body.count(old) == 1, "unique_" + str(i))
            payload = body.replace(old, new) + "# MUTATIONS" + trailer
            path = Path(folder, "m" + str(i) + ".py")
            path.write_bytes(payload.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(path), "--probe"]
            r = subprocess.run(cmd, capture_output=True, timeout=20)
            ck(r.returncode != 0 and b"ValueError: REJECT " in r.stderr, "escape_" + str(i))
    print("SUN NILPOTENT COSETS: base-p cyclic compression, D8xC9 non-normal packing, and two-layer charging verified")
    print("Physical mathematical mutants rejected:", len(MUT))


if __name__ == "__main__":
    main()
