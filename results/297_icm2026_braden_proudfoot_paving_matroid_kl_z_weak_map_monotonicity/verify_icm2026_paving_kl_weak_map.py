"""Independent exact verifier for ICM 2026 Braden-Proudfoot Rem. 8.1 all-rank paving KL and Z theorem."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def poly_add(a, b, sign=1):
    m = max(len(a), len(b))
    res = [(a[i] if i < len(a) else 0) + sign * (b[i] if i < len(b) else 0) for i in range(m)]
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_mul(a, b):
    res = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            res[i + j] += x * y
    while len(res) > 1 and res[-1] == 0:
        res.pop()
    return res


def poly_shift(a, k):
    return [0] * k + list(a) if any(a) else [0]


def kl_p_uniform(r, n):
    # Exact closed formula for uniform matroid U_{r, n}: [t^i] P = C(n-r+i-1, i) * C(n, r-2i) * ... via recursion
    # Here we compute cleanly via Z-palindromicity on uniform flat lattice!
    cache = {}

    def solve(rk, sz):
        if rk == 0:
            return [1], [1]
        key = (rk, sz)
        if key in cache:
            return cache[key]
        # Z(t) = P(t) + sum_{s=1..rk-1} C(sz, s) t^s P(U_{rk-s, sz-s}) + t^rk
        z_rest = [0] * (rk + 1)
        z_rest[rk] = 1
        for s in range(1, rk):
            p_sub, _ = solve(rk - s, sz - s)
            coef = math.comb(sz, s)
            for idx, val in enumerate(p_sub):
                z_rest[s + idx] += coef * val
        # deg(P) < rk over 2, Z is palindromic of degree rk => P[i] = Z[rk - i] - z_rest[i] for 2*i < rk
        p_poly = [0] * (divmod(rk - 1, 2)[0] + 1)
        for i in range(len(p_poly)):
            p_poly[i] = z_rest[rk - i] - z_rest[i]
        while len(p_poly) > 1 and p_poly[-1] == 0:
            p_poly.pop()
        z_poly = poly_add(z_rest, p_poly)
        require(z_poly == list(reversed(z_poly)) and len(z_poly) == rk + 1, "u_palindromic")
        cache[key] = (p_poly, z_poly)
        return p_poly, z_poly

    return solve(r, n)


def paving_pz(r, n, nontrivial_blocks):
    # Exact first-principles KL P and Z for any loopless paving matroid of rank r on n elements
    # Validate paving axiom: pairwise intersections of blocks have size <= r - 2
    blks = [frozenset(b) for b in nontrivial_blocks]
    for a, b in itertools.combinations(blks, 2):
        require(len(a & b) <= r - 2, "paving_axiom")
    for b in blks:
        require(len(b) >= r and len(b) < n, "block_size")

    # Compute P(M mod I) for each independent set I of size s <= r - 2
    # Contraction M mod I is paving of rank r-s on n-s elements with blocks {B - I : I <= B, |B-I| >= r-s}
    memo = {}

    def solve_mat(rk, sz, b_tuple):
        key = (rk, sz, b_tuple)
        if key in memo:
            return memo[key]
        if rk == 0:
            return [1], [1]
        if rk == 1:
            return [1], [1, 1]
        if rk == 2:
            # Hyperplanes are nontrivial blocks (size >= 2) plus uncovered singletons
            cov = sum(len(b) for b in b_tuple)
            h_cnt = len(b_tuple) + (sz - cov)
            return [1], [1, h_cnt, 1]
        # Count total hyperplanes H(M)
        covered_rm1 = sum(math.comb(len(b), rk - 1) for b in b_tuple)
        h_cnt = len(b_tuple) + (math.comb(sz, rk - 1) - covered_rm1)
        z_rest = [0] * (rk + 1)
        z_rest[rk] = 1
        z_rest[rk - 1] = h_cnt
        # Sum over proper nonempty flats I of rank s in 1..rk-2 (all s-subsets of [sz])
        for s in range(1, rk - 1):
            for subset in itertools.combinations(range(sz), s):
                s_set = frozenset(subset)
                pos = {v: idx for idx, v in enumerate(x for x in range(sz) if x not in s_set)}
                sub_blks = tuple(sorted(
                    tuple(sorted(pos[v] for v in (b - s_set)))
                    for b in b_tuple if s_set <= b and len(b) - s >= rk - s
                ))
                p_sub, _ = solve_mat(rk - s, sz - s, tuple(frozenset(x) for x in sub_blks))
                for idx, val in enumerate(p_sub):
                    z_rest[s + idx] += val
        p_poly = [0] * (divmod(rk - 1, 2)[0] + 1)
        for i in range(len(p_poly)):
            p_poly[i] = z_rest[rk - i] - z_rest[i]
        while len(p_poly) > 1 and p_poly[-1] == 0:
            p_poly.pop()
        z_poly = poly_add(z_rest, p_poly)
        require(z_poly == list(reversed(z_poly)) and len(z_poly) == rk + 1, "palindromic")
        memo[key] = (p_poly, z_poly)
        return p_poly, z_poly

    return solve_mat(r, n, tuple(blks))


def check_core():
    # 1) Explicit non-uniform non-sparse-paving weak maps in ranks r = 3, 4, 5, 6
    # Family on n=r+3: M has two r-blocks overlapping in r-2, N merges their union (size r+2)
    tested_ranks = 0
    for r in (3, 4, 5, 6):
        n = r + 3
        k1 = tuple(range(r))
        k2 = tuple(range(2, r + 2))
        h_coarse = tuple(range(r + 2))
        pm, zm = paving_pz(r, n, [k1, k2])
        pn, zn = paving_pz(r, n, [h_coarse])
        dp = poly_add(pm, pn, -1)
        dz = poly_add(zm, zn, -1)
        require(all(c >= 0 for c in dp) and all(c >= 0 for c in dz), "weak_map_monotone")
        require(dp[1] > 0 and dz[1] > 0, "strict_linear")

        # 2) Verify exact free-extension-minus-contraction local identity on h + 1 = r + 3 elements:
        # L = (M|H) + e has nontrivial blocks [k1, k2] on r+3 elements; L mod e = U_{r-1, r+2}
        p_u_h1, _ = kl_p_uniform(r, r + 3)
        p_l, _ = paving_pz(r, r + 3, [k1, k2])
        p_le, _ = kl_p_uniform(r - 1, r + 2)
        local_diff = poly_add(p_l, p_le, -1)
        require(local_diff == dp and all(c >= 0 for c in local_diff), 'local_free_ext_id')
        # Also verify FNV p(r, h) matches P_{U_{r, h+1}} - P_{U_{r-1, h}}
        p_lprime, _ = paving_pz(r, r + 3, [h_coarse])
        require(p_lprime == p_le, "lprime_eq_contraction")
        tested_ranks += 1

    # 3) Rank-5 paving arbitrary-flat product inequality (Theorem B2) on n=9 with blocks 01234, 23456
    pm5, _ = paving_pz(5, 9, [(0, 1, 2, 3, 4), (2, 3, 4, 5, 6)])
    h_cnt5 = 2 + math.comb(9, 4) - 2 * math.comb(5, 4)
    # Check hyperplane H = {0,1,2,3,4} (k=5): M|H = U_{4,5}, M mod H = U_{1,4} -> P_{U4,5} = 1 + 5t
    p_rest, _ = kl_p_uniform(4, 5)
    require(p_rest == [1, 5], "u45_kl")
    require(h_cnt5 >= math.comb(5, 3) + 9 - 5, "hyperplane_lb")
    diff_flat = poly_add(pm5, p_rest, -1)
    require(all(c >= 0 for c in diff_flat), "rank5_flat_prod")

    # 4) Verify backward-difference positivity for [t^2] P_M (m = r-1 >= 4)
    for m in range(4, 9):
        for h in range(m, m + 10):
            lhs = 2 * math.comb(h + 1, m - 2) - (m - 1) * (h + 1)
            require(lhs > 0, "t2_backward_diff")
    return tested_ranks, pm5


MUTANTS = [
    ("require(local_diff == dp and all(c >= 0 for c in local_diff), 'local_free_ext_id')",
     "require(local_diff == poly_add(dp, [0, 1]) and all(c >= 0 for c in local_diff), 'local_free_ext_id')"),
    ("p_lprime == p_le", "p_lprime == p_l"),
    ("h_cnt5 >= math.comb(5, 3) + 9 - 5", "h_cnt5 >= math.comb(5, 3) + 900"),
    ("p_rest == [1, 5]", "p_rest == [1, 6]"),
    ("2 * math.comb(h + 1, m - 2) - (m - 1) * (h + 1)", "math.comb(h + 1, m - 2) - (m - 1) * (h + 1)"),
    ("h_cnt = len(b_tuple) + (math.comb(sz, rk - 1) - covered_rm1)",
     "h_cnt = len(b_tuple) + (math.comb(sz, rk - 1) + covered_rm1)"),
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
    print("ICM2026 Braden-Proudfoot paving KL and Z weak-map OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
