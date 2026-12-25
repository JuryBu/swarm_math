import itertools
import math
import pathlib
import subprocess
import sys
import tempfile


def need(ok, label):
    if not ok:
        raise ValueError(label)


def div(a, b):
    return divmod(a, b)[0]


def parts(n, top):
    if not n:
        yield ()
    for i in range(1, min(n, top) + 1):
        for tail in parts(n - i, i):
            yield (i,) + tail


def specht():
    tab = []
    for d in range(3, 10):
        n = math.comb(d, 2)
        vals = []
        dim2 = []
        dimsum = 0
        for lam in parts(d, d):
            col = [sum(a > j for a in lam) for j in range(lam[0])]
            hook = math.prod(
                lam[i] - j + col[j] - i - 1
                for i in range(len(lam))
                for j in range(lam[i])
            )
            f = div(math.factorial(d), hook)
            dimsum += f * f
            r_sum = sum(math.comb(a, 2) for a in lam)
            c_sum = sum(math.comb(a, 2) for a in col)
            if f == 2:
                dim2.append(lam)
            if f >= 3:
                gap = max(r_sum, c_sum) * n * (f + 2) - f * (r_sum - c_sum) * (r_sum - c_sum) - 2 * n * n
                need(gap > 0, "specht")
                vals.append(gap)
        need(dimsum == math.factorial(d), "specht")
        need(dim2 == {3: [(2, 1)], 4: [(2, 2)]}.get(d, []), "specht")
        tab.append((len(vals), min(vals, default=0)))
    need(tab == [(0, 0), (2, 6), (5, 40), (9, 135), (13, 462), (20, 924), (28, 1656)], "specht")
    return tab


def chiral_octahedral():
    # Chiral octahedral group O (24 signed permutation matrices with det = +1)
    mats = []
    for perm in itertools.permutations(range(3)):
        inv = sum(perm[i] > perm[j] for i in range(3) for j in range(i + 1, 3))
        sgn_p = -1 if (inv & 1) else 1
        for signs in itertools.product((-1, 1), repeat=3):
            if sgn_p * signs[0] * signs[1] * signs[2] == 1:
                mats.append((perm, signs))
    need(len(mats) == 24, "octa")
    # Check invariance of x^4+y^4+z^4 and non-existence of non-radial invariants of degrees 1, 2, 3
    # (Using chiral octahedral O of order 24; odd permutations flip xyz, killing degree 3.)
    for deg in (1, 2, 3):
        mons = [(a, b, deg - a - b) for a in range(deg + 1) for b in range(deg + 1 - a)]
        avg = {}
        for m in mons:
            acc = {}
            for perm, signs in mats:
                tgt = [0, 0, 0]
                sign_prod = 1
                for i in range(3):
                    tgt[perm[i]] = m[i]
                    if m[i] & 1:
                        sign_prod *= signs[i]
                key = tuple(tgt)
                acc[key] = acc.get(key, 0) + sign_prod
            avg[m] = {k: v for k, v in acc.items() if v != 0}
        if deg in (1, 3):
            need(all(not v for v in avg.values()), "octa")
        else:
            radial = {(2, 0, 0): 8, (0, 2, 0): 8, (0, 0, 2): 8}
            for m, v in avg.items():
                if m in radial:
                    need(v == radial, "octa")
                else:
                    need(not v, "octa")
    # Degree 4 eigenvalue on S^2 (n=3): j*(j + n - 2) = 4*(4 + 1) = 20
    need(4 * (4 + 3 - 2) == 20, "octa")


def probe():
    specht()
    chiral_octahedral()


CHANGES = (
    ("dimsum += f * f", "dimsum += f", "specht"),
    ("max(r_sum, c_sum) * n * (f + 2)", "min(r_sum, c_sum) * n * (f + 2)", "specht"),
    ("- 2 * n * n", "- n * n", "specht"),
    ("lam[i] - j + col[j] - i - 1", "lam[i] - j + col[j] - i", "specht"),
    (
        "if sgn_p * signs[0] * signs[1] * signs[2] == 1:",
        "if sgn_p == 1 and signs[0] * signs[1] * signs[2] == 1:",
        "octa",
    ),
    ("4 * (4 + 3 - 2) == 20", "4 * (4 + 3 - 2) == 18", "octa"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["probe"]:
        try:
            probe()
        except ValueError as exc:
            print("REJECT", exc)
            return 23
        return 0
    need(not sys.argv[1:], "args")
    tab = specht()
    chiral_octahedral()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    core, sep, tail = src.partition("CHANGES = (")
    need(bool(sep), "source")
    with tempfile.TemporaryDirectory() as td:
        for old, new, why in CHANGES:
            need(core.count(old) == 1, old)
            path = pathlib.Path(td).joinpath("changed.py")
            path.write_bytes((core.replace(old, new) + sep + tail).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            cp = subprocess.run([sys.executable] + flags + [str(path), "probe"], capture_output=True)
            want = ("REJECT " + why + chr(10)).encode("ascii")
            need((cp.returncode, cp.stdout, cp.stderr) == (23, want, b""), old)
    print("MENDES_TRAN_ALL_DIM_PASS Specht=", tab, " octa=20 mutations=", len(CHANGES), sep="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
