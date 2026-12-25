"""Independent exact integer verification for JB spin-factor CAR-Fock non-extension."""
import math
import sys


class VerificationError(Exception):
    pass


def require(cond, label):
    if not cond:
        raise VerificationError(label)


def fock_op(n_modes, mode, create, vec):
    out = [0] * (1 << n_modes)
    bit = 1 << mode
    lower_mask = bit - 1
    for state, val in enumerate(vec):
        if val == 0:
            continue
        if bool(state & bit) != create:
            below = state & lower_mask
            parity = 0
            while below:
                parity ^= 1
                below &= below - 1
            sign = -1 if parity else 1
            out[state ^ bit] += sign * val
    return out


def vec_lincomb(a, v, b, w):
    return [a * x + b * y for x, y in zip(v, w)]


def check_car_and_inner_derivations():
    # Verify CAR anticommutation on 2-mode (4-dim) complex Fock space represented over Z[i].
    # Represent c(e_j) = a_j + l_j and c(i e_j) = i (l_j - a_j) on real-imag pairs.
    def c_real(mode, vec):
        return vec_lincomb(1, fock_op(2, mode, True, vec), 1, fock_op(2, mode, False, vec))

    def c_imag(mode, vec):
        # Multiply (l - a) by i; for real-basis anticommutator check i^2 = -1 separately.
        return vec_lincomb(1, fock_op(2, mode, True, vec), -1, fock_op(2, mode, False, vec))

    require(fock_op(2, 0, True, [1, 0, 0, 0]) == [0, 1, 0, 0], "fock create mode 0")
    require(fock_op(2, 1, True, [0, 1, 0, 0]) == [0, 0, 0, -1], "fock wedge sign")
    basis = [[int(r == col) for r in range(4)] for col in range(4)]
    for j in (0, 1):
        for k in (0, 1):
            for v in basis:
                ac_rr = vec_lincomb(1, c_real(j, c_real(k, v)), 1, c_real(k, c_real(j, v)))
                target = [2 * x if j == k else 0 for x in v]
                require(ac_rr == target, "car real-real")
                ac_ii = vec_lincomb(-1, c_imag(j, c_imag(k, v)), -1, c_imag(k, c_imag(j, v)))
                require(ac_ii == target, "car imag-imag")
                ac_ri = vec_lincomb(1, c_real(j, c_imag(k, v)), 1, c_imag(k, c_real(j, v)))
                require(ac_ri == [0] * 4, "car real-imag")

    # Verify spin-factor inner derivation [T_u, T_v](lam, z) = (0, u<v,z> - v<u,z>).
    def jprod(x, y):
        lx, vx = x
        ly, vy = y
        dot = sum(a * b for a, b in zip(vx, vy))
        return lx * ly + dot, [lx * b + ly * a for a, b in zip(vx, vy)]

    u = (0, [1, 0, 2, -1])
    v = (0, [0, 3, -1, 2])
    for sample in [(5, [2, -1, 4, 3]), (1, [0, 0, 0, 0]), (-3, [1, 2, 3, 4])]:
        tu_tv = jprod(u, jprod(v, sample))
        tv_tu = jprod(v, jprod(u, sample))
        comm_l = tu_tv[0] - tv_tu[0]
        comm_v = [a - b for a, b in zip(tu_tv[1], tv_tu[1])]
        vz = sum(a * b for a, b in zip(v[1], sample[1]))
        uz = sum(a * b for a, b in zip(u[1], sample[1]))
        exp_v = [a * vz - b * uz for a, b in zip(u[1], v[1])]
        require(comm_l == 0 and comm_v == exp_v, "spin inner derivation")


def transformed_annihilators(c, s, anti, vec):
    x = vec_lincomb(c, fock_op(2, 0, anti, vec), s, fock_op(2, 1, not anti, vec))
    y = vec_lincomb(c, fock_op(2, 1, anti, vec), -s, fock_op(2, 0, not anti, vec))
    return x + y


def check_local_vacua_and_commuting_even_projections():
    for c, s in [(4, 3), (3, 4), (12, 5), (15, 8)]:
        for anti in (False, True):
            vac = [s, 0, 0, c] if anti else [c, 0, 0, -s]
            require(transformed_annihilators(c, s, anti, vac) == [0] * 8, "local vacuum kernel")
            cols = [
                transformed_annihilators(c, s, anti, [int(i == j) for i in range(4)])
                for j in (0, 1, 2)
            ]
            gram = [[sum(x * y for x, y in zip(a, b)) for a in cols] for b in cols]
            a, b, d = gram[0]
            e, f, g = gram[1]
            h, i, j = gram[2]
            det3 = a * (f * j - g * i) - b * (e * j - g * h) + d * (e * i - f * h)
            norm_sq = c * c + s * s
            lead = c * c if anti else s * s
            require(det3 == 2 * lead * norm_sq * norm_sq, "local kernel rank")

    # Verify two-block (4-mode, 16-dim) local vacuum projections commute and preserve parity.
    c1, s1 = 4, 3
    c2, s2 = 12, 5
    norm1 = c1 * c1 + s1 * s1
    norm2 = c2 * c2 + s2 * s2

    def proj_block(block, c, s, vec):
        # Project onto span{c|00> - s|11>} in the chosen 2-mode block, scaled by c^2 + s^2.
        out = [0] * 16
        shift = 2 * block
        mask = 3 << shift
        for base in range(16):
            if base & mask:
                continue
            i00 = base
            i11 = base | mask
            dot = c * vec[i00] - s * vec[i11]
            out[i00] = c * dot
            out[i11] = -s * dot
        return out

    for idx in range(16):
        e = [int(k == idx) for k in range(16)]
        p12 = proj_block(0, c1, s1, proj_block(1, c2, s2, e))
        p21 = proj_block(1, c2, s2, proj_block(0, c1, s1, e))
        require(p12 == p21, "block projections commute")
        p1_sq = proj_block(0, c1, s1, proj_block(0, c1, s1, e))
        p1_sc = [norm1 * x for x in proj_block(0, c1, s1, e)]
        require(p1_sq == p1_sc, "block projection idempotent")

    # On vacuum |0000>, squared norm of scaled P_1 P_2 |0000> equals c1^2 c2^2 norm1 norm2.
    vac4 = [int(k == 0) for k in range(16)]
    pv = proj_block(0, c1, s1, proj_block(1, c2, s2, vac4))
    sq_norm = sum(x * x for x in pv)
    require(sq_norm == c1 * c1 * c2 * c2 * norm1 * norm2, "vacuum projection norm")


def check_wallis_and_singular_value_divergence():
    num, den = 1, 1
    for k in range(1, 65):
        x = 2 * k - 1
        y = 2 * k
        require(y * y - x * (y + 1) == 1, "wallis telescoping identity")
        num *= x
        den *= y
        require(num * pow(4, k) == den * math.comb(2 * k, k), "wallis central binomial")
        require(num * num * (2 * k + 1) <= den * den, "wallis upper bound")

    # Dyadic harmonic divergence lower bound for sum_{k=1}^{2^m} (2k)^(-1) > m times quarter.
    for m in range(1, 9):
        n_end = 1 << m
        lcm_val = 1
        for k in range(1, n_end + 1):
            lcm_val = divmod(lcm_val * (2 * k), math.gcd(lcm_val, 2 * k))[0]
        harm_num = sum(divmod(lcm_val, 2 * k)[0] for k in range(1, n_end + 1))
        require(4 * harm_num > m * lcm_val, "harmonic divergence bound")


def core_checks():
    check_car_and_inner_derivations()
    check_local_vacua_and_commuting_even_projections()
    check_wallis_and_singular_value_divergence()


def mutation_cases():
    return [
        ("sign = -1 if " + "parity else 1", "sign = 1 if parity else 1"),
        ("out[state ^ bit] " + "+= sign * val", "out[state ^ bit] -= sign * val"),
        (
            "ac_ii = vec_lincomb(-1, " + "c_imag(j, c_imag(k, v))",
            "ac_ii = vec_lincomb(1, c_imag(j, c_imag(k, v))",
        ),
        ("exp_v = [a * vz - " + "b * uz", "exp_v = [a * vz + b * uz"),
        (
            "y = vec_lincomb(c, fock_op(2, 1, " + "anti, vec), -s",
            "y = vec_lincomb(c, fock_op(2, 1, anti, vec), s",
        ),
        ("vac = [s, 0, 0, c] " + "if anti", "vac = [s, 0, 0, -c] if anti"),
        ("else [c, 0, 0, " + "-s]", "else [c, 0, 0, s]"),
        (
            "det3 = a * (f * j - g * i) " + "- b * (e * j - g * h)",
            "det3 = a * (f * j - g * i) + 1 - b * (e * j - g * h)",
        ),
        ("dot = c * vec[i00] " + "- s * vec[i11]", "dot = c * vec[i00] + s * vec[i11]"),
        ("out[i11] = " + "-s * dot", "out[i11] = s * dot"),
        ("x = 2 * k " + "- 1", "x = 2 * k + 1"),
        (
            "num *= x" + chr(10) + "        den *= y",
            "num *= y" + chr(10) + "        den *= x",
        ),
        (
            "num * num * " + "(2 * k + 1) <= den * den",
            "num * num * (4 * k + 1) <= den * den",
        ),
        ("4 * harm_num > " + "m * lcm_val", "harm_num > m * lcm_val"),
    ]


def run_sub(script_path, opt):
    import subprocess
    cmd = [sys.executable, "-B", "-S"] + (["-O"] if opt else []) + [str(script_path), "--core"]
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=15)


def run_suite(script_path):
    import hashlib
    import tempfile
    from pathlib import Path
    raw = script_path.read_bytes()
    require(raw.isascii() and chr(13).encode() not in raw and raw.endswith(bytes([10])), "ascii lf")
    src = raw.decode("ascii")
    require(max(map(len, src.splitlines())) <= 115, "line width")
    for bad in (chr(47), chr(92), chr(42) * 2, ".bit" + "_count(", "as" + "sert "):
        require(bad not in src, "forbidden token")
    for opt in (False, True):
        base = run_sub(script_path, opt)
        require((base.returncode, base.stdout, base.stderr) == (0, b"CORE_OK" + bytes([10]), b""), "baseline")
    cases = mutation_cases()
    require(len({a for a, _ in cases}) == len(cases), "unique anchors")
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (anchor, repl) in enumerate(cases):
            require(src.count(anchor) == 1, "anchor count " + str(idx))
            mut_path = Path(tmp).joinpath("mut_" + str(idx) + ".py")
            mut_bytes = src.replace(anchor, repl).encode("ascii")
            mut_path.write_bytes(mut_bytes)
            require(mut_path.read_bytes() == mut_bytes and mut_bytes != raw, "mutant write")
            for opt in (False, True):
                res = run_sub(mut_path, opt)
                ok = res.returncode == 17 and res.stdout.startswith(b"REJECT:") and not res.stderr
                require(ok, "mutant survived " + str(idx))
    print("source_sha256=" + hashlib.sha256(raw).hexdigest())
    print("car_2mode=OK spin_derivation=OK vacua=8 commuting_blocks=OK wallis=64 harmonic_m=8")
    print("physical_mutants=" + str(len(cases)) + " modes=normal,optimized")
    print("DIR184_JB_SPIN_FACTOR_VERIFIED")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        if sys.argv[1:] == ["--core"]:
            core_checks()
            print("CORE_OK")
        else:
            from pathlib import Path
            run_suite(Path(__file__).resolve())
    except VerificationError as exc:
        print("REJECT:" + str(exc))
        return 17
    return 0


if __name__ == "__main__":
    sys.exit(main())
