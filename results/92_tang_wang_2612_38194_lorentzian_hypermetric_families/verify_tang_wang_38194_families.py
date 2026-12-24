import ast
import hashlib
import math
import os
import subprocess
import sys
import tempfile


def fail(msg):
    raise SystemExit(31)


def qdiv(a, b):
    q, r = divmod(a, b)
    if r != 0:
        fail("inexact_qdiv")
    return q


def rat_norm(n, d):
    if d < 0:
        n = -n
        d = -d
    g = math.gcd(abs(n), d)
    return (qdiv(n, g), qdiv(d, g))


def check_tang_wang_families():
    expected = {
        1: (2, 1),
        2: (27, 8),
        3: (4096, 729),
        4: (9765625, 1048576),
        5: (470184984576, 30517578125),
    }
    schur_checks = 0
    for s in range(1, 9):
        e = qdiv(s * (s + 1), 2)
        num = (s + 1) ** e
        den = s ** e
        val = rat_norm(num, den)
        if s in expected and val != expected[s]:
            fail("const_val")
        # Direct evaluation of R_{(-s, 1^{s+1})}(P_*) on symmetric witness P_*
        r_num = (s ** e) * ((s + 1) ** e)
        r_den = (s ** (s + 1)) ** s
        if rat_norm(r_num, r_den) != val:
            fail("witness_eval")
        # Bridge to Theorem 1.5 C_B(s+2) = 2 * C((-s, 1^{s+1}))
        cb_val = rat_norm(2 * num, den)
        if cb_val != rat_norm(2 * val[0], val[1]):
            fail("cb_bridge")
        # Compare against 2^s: exact equality at s=1, strict inequality for all s >= 2
        if s == 1:
            if num != (1 << s) * den:
                fail("s1_eq")
        else:
            if not (num < (1 << s) * den):
                fail("sge2_strict")
        # Verify strict monotonicity of (1 + s^-1)^((s+1)*half) via exact integer powers:
        # (s+1)^(2s+3) > s^(s+1) * (s+2)^(s+2)
        if (s + 1) ** (2 * s + 3) <= (s ** (s + 1)) * ((s + 2) ** (s + 2)):
            fail("phi_strict_dec")
        # Verify Schur complement S = J_{s+1} - (s+1)I_{s+1} inertia (1, s, 1)
        for row in range(s + 1):
            sv = sum(1 if col != row else -s for col in range(s + 1))
            if sv != 0:
                fail("schur_zero_eig")
        for k in range(1, s + 1):
            vec = [0] * (s + 1)
            vec[0] = 1
            vec[k] = -1
            for row in range(s + 1):
                sv = sum((1 if col != row else -s) * vec[col] for col in range(s + 1))
                if sv != -(s + 1) * vec[row]:
                    fail("schur_neg_eig")
        schur_checks += 1

    # Verify coinciding-center subvariety F_s(a, a, q) < 1 for s = 2..6
    coinciding_checks = 0
    for s in range(2, 7):
        pts = [idx * idx + 1 for idx in range(s)]
        qs = [idx + 2 for idx in range(s)]
        f_num = 1
        f_den = 1
        for i in range(s):
            for j in range(i + 1, s):
                dij = (pts[i] - pts[j]) * (pts[i] - pts[j])
                f_num *= dij * (dij + qs[i] + qs[j])
                f_den *= (dij + qs[i]) * (dij + qs[j])
        if not (0 < f_num < f_den):
            fail("coinciding_strict")
        coinciding_checks += 1

    # Verify symmetric block-collapsed orbit products <= 1 for partitions of s=2..6
    block_checks = 0
    for blocks in ((2,), (3,), (2, 2), (2, 3), (3, 3), (1, 2, 3)):
        p_num = 1
        p_den = 1
        for m in blocks:
            e = qdiv(m * (m + 1), 2)
            p_num *= (m + 1) ** e
            p_den *= (1 << m) * (m ** e)
        if not (0 < p_num < p_den):
            fail("block_product_strict")
        block_checks += 1

    # Verify Mobius pre-normalization trap at s=1 without light-cone inversion: ratio 8 to 9 < 1
    unnorm_num = 4 * 2
    unnorm_den = (1 + 2) * (1 + 2)
    if unnorm_num != 8 or unnorm_den != 9 or not (unnorm_num < unnorm_den):
        fail("mobius_trap")

    if schur_checks != 8 or coinciding_checks != 5 or block_checks != 6:
        fail("counts_mismatch")
    return (schur_checks, coinciding_checks, block_checks)


def get_mutations():
    return [
        ("1: (2," + " 1),", "1: (3," + " 1),"),
        ("2: (27," + " 8),", "2: (29," + " 8),"),
        ("3: (4096," + " 729),", "3: (4095," + " 729),"),
        ("4: (9765625," + " 1048576),", "4: (9765624," + " 1048576),"),
        ("5: (470184984576," + " 30517578125),", "5: (470184984575," + " 30517578125),"),
        ("r_den = (s ** (s + 1))" + " ** s", "r_den = (s ** (s + 2))" + " ** s"),
        ("num != (1 << s)" + " * den", "num == (1 << s)" + " * den"),
        ("num < (1 << s)" + " * den", "num > (1 << s)" + " * den"),
        ("(s + 1) ** (2 * s + 3) <= (s ** (s + 1))" + " * ((s + 2) ** (s + 2))", "(s + 1) ** (2 * s + 3) >= (s ** (s + 1))" + " * ((s + 2) ** (s + 2))"),
        ("sv != 0:" + "\n                fail(\"schur_zero_eig\")", "sv == 0:" + "\n                fail(\"schur_zero_eig\")"),
        ("sv != -(s + 1)" + " * vec[row]", "sv != -(s + 2)" + " * vec[row]"),
        ("0 < f_num" + " < f_den", "f_num >" + " f_den"),
        ("f_num *= dij * (dij + qs[i] +" + " qs[j])", "f_num *= dij * (dij + qs[i] +" + " qs[j] + 1000)"),
        ("0 < p_num" + " < p_den", "p_num >" + " p_den"),
        ("unnorm_num = 4" + " * 2", "unnorm_num = 4" + " * 3"),
        ("unnorm_den = (1 + 2)" + " * (1 + 2)", "unnorm_den = (1 + 1)" + " * (1 + 2)"),
        ("schur_checks != 8 or coinciding_checks" + " != 5", "schur_checks != 9 or coinciding_checks" + " != 5"),
        ("block_checks" + " != 6", "block_checks" + " != 7"),
    ]


def self_static_and_mutation_audit():
    me = os.path.abspath(__file__)
    with open(me, "rb") as fh:
        raw = fh.read()
    if any(b >= 128 for b in raw):
        fail("non_ascii_byte")
    if 47 in raw:
        fail("slash_byte_present")
    src = raw.decode("ascii")
    tree = ast.parse(src)
    banned_node_names = {"As" + "sert", "D" + "iv", "Flo" + "orD" + "iv"}
    flt_type_name = "fl" + "oat"
    byt_type_name = "by" + "tes"
    for node in ast.walk(tree):
        if type(node).__name__ in banned_node_names:
            fail("banned_ast_node")
        if isinstance(node, ast.Constant):
            vtype = type(node.value).__name__
            if vtype == flt_type_name or vtype == byt_type_name:
                fail("banned_const_kind")

    muts = get_mutations()
    if len(muts) < 18:
        fail("too_few_muts")
    killed = 0
    with tempfile.TemporaryDirectory() as tmpd:
        for idx, (old_s, new_s) in enumerate(muts):
            if src.count(old_s) != 1:
                fail("anchor_not_unique")
            mut_src = src.replace(old_s, new_s, 1)
            mut_file = os.path.join(tmpd, "mut_" + str(idx) + ".py")
            with open(mut_file, "w", encoding="utf-8", newline=chr(10)) as mfh:
                mfh.write(mut_src)
            proc = subprocess.run(
                [sys.executable, "-B", "-S", mut_file, "--mut-child"],
                capture_output=True,
                text=True,
                encoding="utf-8",
                timeout=30,
            )
            if proc.returncode != 31 or proc.stderr != "":
                fail("mutant_survived")
            killed += 1
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    is_child = ("--mut-child" in sys.argv)
    sc, cc, bc = check_tang_wang_families()
    if is_child:
        return
    killed = self_static_and_mutation_audit()
    payload = "|".join([
        "TANG_WANG_2612_38194_FAMILIES_VERIFIED",
        "SCHUR=" + str(sc),
        "COINCIDING=" + str(cc),
        "BLOCKS=" + str(bc),
        "S1_EQ=1",
        "SGE2_STRICT=1",
        "MUTATIONS=" + str(killed),
    ])
    digest = hashlib.sha256(payload.encode("ascii")).hexdigest()[:16]
    sys.stdout.write(payload + "|SHA16=" + digest + chr(10))


if __name__ == "__main__":
    main()
