"""Independent exact verifier for Romano Q6.5 diagonal quotient conic fibration exact Cartier index."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def check_core():
    # Exact modular verification of cyclic stabilizer actions of order q on T_s B (+) T_{z0} P^1
    checked = 0
    for q in (2, 3, 4, 5, 6, 8, 12):
        for p1 in range(q):
            for p2 in range(q):
                for s in range(q):
                    # Free in codimension 1 iff every nontrivial group element moves >= 2 coordinates
                    codim1_free = all(
                        sum((w * k) % q != 0 for w in (p1, p2, s)) >= 2
                        for k in range(1, q)
                    )
                    # Minimal m >= 1 such that u^m is K-invariant (chi^m = 1)
                    inv_order = next(m for m in range(1, q + 1) if all((s * k * m) % q == 0 for k in range(q)))
                    expected_e = divmod(q, math.gcd(q, s))[0]
                    require(inv_order == expected_e, "exact_char_order")
                    # When codim1_free holds, pullback of D has multiplicity 1, so Cartier index == inv_order
                    if codim1_free and s != 0:
                        require(inv_order > 1, "non_cartier_obstruction")
                    if p1 == 1 and p2 == 1 and s == 1:
                        require(codim1_free and inv_order == q, "full_index_q")
                    if p1 == 0 and p2 == 0 and s == 1:
                        # Pure fiber pseudo-reflection: fails codim1_free (ramifies along section)
                        require(not codim1_free and inv_order == q, "pseudoreflection_neg")
                    if p1 == 1 and p2 == 1 and s == 0:
                        # Trivial fiber action: codim1_free and Cartier index 1 (etale trivial)
                        require(codim1_free and inv_order == 1, "trivial_fiber_flat")
                    checked += 1

    # Also test non-cyclic abelian stabilizer Z_2 x Z_2 acting with weights ((1,0), (0,1); (1,1))
    # Every nontrivial (a,b) in Z_2^2 moves exactly 2 of 3 coordinates => codim1_free, fiber order e = 2
    z2_elems = ((1, 0), (0, 1), (1, 1))
    for a, b in z2_elems:
        moved = int(a != 0) + int(b != 0) + int((a + b) % 2 != 0)
        require(moved >= 2, "klein4_free")
    e_k4 = next(m for m in range(1, 5) if all(((a + b) * m) % 2 == 0 for a, b in z2_elems))
    require(e_k4 == 2, "klein4_index2")
    return checked, e_k4


MUTANTS = [
    ("sum((w * k) % q != 0 for w in (p1, p2, s)) >= 2",
     "sum((w * k) % q != 0 for w in (p1, p2, s)) >= 1"),
    ("all((s * k * m) % q == 0 for k in range(q))",
     "all((p1 * k * m) % q == 0 for k in range(q))"),
    ("divmod(q, math.gcd(q, s))[0]", "divmod(q, math.gcd(q, p1))[0]"),
    ("require(not codim1_free and inv_order == q", "require(codim1_free and inv_order == q"),
    ("require(codim1_free and inv_order == 1", "require(codim1_free and inv_order == q"),
    ("e_k4 == 2", "e_k4 == 1"),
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
    print("Romano Q6.5 diagonal quotient Cartier index OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
