"""Independent exact verifier for Ichihara-Kishimoto 2610.10019v1 four-braid cosmetic constraints."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def exact_half(a):
    q, r = divmod(a, 2)
    require(r == 0, "odd_half")
    return q


def poly_mul(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, v in enumerate(a):
        for j, w in enumerate(b):
            c[i + j] += v * w
    return c


def check_core():
    q_poly = [1]
    factors = [[1, 1], [1, 1, 1], [1, 0, 1], [1, 1, 1, 1, 1], [1, -1, 1]]
    for fac in factors + [[-1, 1]] * 5:
        q_poly = poly_mul(q_poly, fac)
    require(len(q_poly) == 17 and q_poly[9] == -1 and q_poly[-1] == 1, "q_shape")
    require(q_poly == [-v for v in reversed(q_poly)], "q_antipalindromic")

    spans = {}
    for e in (1, 3, 5, 7):
        d_map = {}
        for a, b in itertools.product((-3, -1, 1, 3), (-e, e)):
            idx = exact_half(a + b)
            d_map[idx] = d_map.get(idx, 0) + 1
        for idx in [-2, -1, 0, 0, 1, 2, -e, e]:
            d_map[idx] = d_map.get(idx, 0) - 1
        nz = [k for k, v in d_map.items() if v != 0]
        if e in (1, 3):
            require(len(nz) == 0, "de_zero")
            spans[e] = 0
        else:
            sp = max(nz) - min(nz)
            require(sp == 2 * e and sp < 16, "de_span")
            spans[e] = sp

    # Check nontrivial palindromic f(t)=1 yields V(t) = 1 + t^(e-8) Q(t) with a_e = 0, a_0 + a_{2e} = 1
    for e in (1, 3):
        v_map = {0: 1}
        for deg, coeff in enumerate(q_poly):
            k = deg + e - 8
            v_map[k] = v_map.get(k, 0) + coeff
        require(v_map.get(e, 0) == 0 and v_map.get(0, 0) + v_map.get(2 * e, 0) == 1, "v_coeffs")
    return spans[5], spans[7], len(q_poly) - 1


MUTANTS = [
    ("[1, -1, 1]", "[1, 1, 1]"),
    ("[-2, -1, 0, 0, 1, 2, -e, e]", "[-2, -1, 0, 1, 1, 2, -e, e]"),
    ("sp == 2 * e and sp < 16", "sp == 2 * e and sp < 12"),
    ("q_poly == [-v for v in reversed(q_poly)]", "q_poly == [v for v in reversed(q_poly)]"),
    ("[[-1, 1]] * 5", "[[-1, 1]] * 4"),
    ("v_map.get(0, 0) + v_map.get(2 * e, 0) == 1", "v_map.get(0, 0) + v_map.get(2 * e, 0) == 2"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Ichihara-Kishimoto 4-braid cosmetic OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
