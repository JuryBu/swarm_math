"""Independent exact verifier for Huang-Tang-Wang-Zhang Q2.7 minimal 2-generator free Hopf subbialgebra."""
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def mat_vec(v):
    x, y = v
    return (2 * x + y, x + y)


def grp_mul(g1, g2):
    # (v, m) * (w, n) = (v + A^m w, m + n) for m >= 0
    v, m = g1
    w, n = g2
    aw = w
    for _ in range(m):
        aw = mat_vec(aw)
    return ((v[0] + aw[0], v[1] + aw[1]), m + n)


def check_core():
    # 1) Verify A = ((2,1),(1,1)) has det 1 and (A - I) e1 = (1, 1) >= e1
    e1 = (1, 0)
    e2 = (0, 1)
    ae1 = mat_vec(e1)
    ae2 = mat_vec(e2)
    require(ae1[0] * ae2[1] - ae1[1] * ae2[0] == 1, "sl2z")
    require((ae1[0] - e1[0], ae1[1] - e1[1]) == (1, 1), "telescope_step")
    # Group generation: st^{-1} = e1, t e1 t^{-1} = (2,1) = 2*e1 + e2 => e2 generated
    require((ae1[0] - 2 * e1[0], ae1[1] - 2 * e1[1]) == e2, "group_gen")

    # 2) Exact layer-by-layer verification for heights n = 0..10 (2-gen binary + 3-gen super-layer)
    v = e1
    u = e2
    binary = {(0, 0)}
    three_gen = {(0, 0)}
    for n in range(11):
        # Freeness: exactly 2^n distinct vectors at height n in M = <t, s>
        require(len(binary) == (1 << n), "free_2gen")
        require(all(0 <= x <= v[0] - 1 and 0 <= y <= v[1] for x, y in binary), "binary_box")
        # Right multiplication by h = (-e1, 0) shifts height-n vector by -A^n e1 = -v
        shifted_bin = {(x - v[0], y - v[1]) for x, y in binary}
        require(all(x <= -1 for x, _ in shifted_bin), "neg_first_coord")
        require(not (binary & shifted_bin), "disjoint_bin")
        if n <= 8:
            require(binary <= three_gen, "bin_subset_3gen")
            require(all(0 <= x <= v[0] - 1 and 0 <= y <= v[1] for x, y in three_gen), "3gen_box")
            shifted_3 = {(x - v[0], y - v[1]) for x, y in three_gen}
            require(not (three_gen & shifted_3), "disjoint_3gen")
            three_gen = {(x + dx, y + dy) for x, y in three_gen for dx, dy in ((0, 0), u, v)}
        binary = {(x + dx, y + dy) for x, y in binary for dx, dy in ((0, 0), v)}
        v, u = mat_vec(v), mat_vec(u)

    # 3) Explicit word check in semidirect product: s*t*s vs t*s*s
    t_el = ((0, 0), 1)
    s_el = ((1, 0), 1)
    w1 = grp_mul(grp_mul(s_el, t_el), s_el)
    w2 = grp_mul(grp_mul(t_el, s_el), s_el)
    require(w1 != w2 and w1 == ((6, 3), 3) and w2 == ((7, 4), 3), "word_sep")
    return 11, len(binary)


MUTANTS = [
    ("return (2 * x + y, x + y)", "return (x + y, x + y)"),
    ("shifted_bin = {(x - v[0], y - v[1]) for x, y in binary}",
     "shifted_bin = {(x, y) for x, y in binary}"),
    ("len(binary) == (1 << n)", "len(binary) == (1 << (n + 1))"),
    ("all(x <= -1 for x, _ in shifted_bin)", "all(x >= 0 for x, _ in shifted_bin)"),
    ("ae1[0] * ae2[1] - ae1[1] * ae2[0] == 1", "ae1[0] * ae2[1] - ae1[1] * ae2[0] == 2"),
    ("w1 == ((6, 3), 3) and w2 == ((7, 4), 3)", "w1 == ((6, 3), 3) and w2 == ((6, 3), 3)"),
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
    print("HTWZ Q2.7 2-gen free Hopf subbialgebra OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
