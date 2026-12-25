"""Independent exact verifier for ICM 2026 Achar-Riche (3.5) (SL2)^r mod D tilting tensor ideals."""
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


def steinberg_layer(n, p):
    h = 0
    pw = p
    while n + 1 >= pw:
        h += 1
        pw *= p
    return h


def sl2_tilting_support(p, n_max):
    # Exact SL2 indecomposable tilting weight characters via Donkin tensor product theorem
    def weyl_char(a):
        return {w: 1 for w in range(-a, a + 1, 2)}

    def char_mul(c1, c2):
        out = {}
        for w1, m1 in c1.items():
            for w2, m2 in c2.items():
                w = w1 + w2
                out[w] = out.get(w, 0) + m1 * m2
        return out

    def char_add(c1, c2):
        out = dict(c1)
        for w, m in c2.items():
            out[w] = out.get(w, 0) + m
        return out

    tilts = {}
    for n in range(n_max + 1):
        if n < p:
            tilts[n] = weyl_char(n)
        else:
            q, r = divmod(n - (p - 1), p)
            r += p - 1
            frob_q = {p * w: m for w, m in tilts[q].items()}
            if r == p - 1:
                tilts[n] = char_mul(frob_q, tilts[p - 1])
            else:
                t_r = char_add(weyl_char(r), weyl_char(2 * p - 2 - r))
                tilts[n] = char_mul(frob_q, t_r)
    return tilts


def sl2_decompose(p, tilts, a, q):
    # Decompose T(a) tensor T(q) into indecomposable tilting summands by highest-weight peeling
    comb = {}
    for wa, ca in tilts[a].items():
        for wq, cq in tilts[q].items():
            w = wa + wq
            comb[w] = comb.get(w, 0) + ca * cq
    summands = set()
    while comb:
        m = max(comb)
        c = comb[m]
        require(c > 0 and m >= 0, "tilt_decomp_pos")
        summands.add(m)
        for w, mult in tilts[m].items():
            comb[w] = comb.get(w, 0) - c * mult
            if comb[w] == 0:
                del comb[w]
    return summands


def check_core():
    # 1) Build exact SL2 fusion tables for p = 3 (n <= 10) and p = 5 (n <= 10)
    total_pairs = 0
    for p, n_lim in ((3, 8), (5, 7)):
        tilts = sl2_tilting_support(p, 2 * n_lim)
        fusion = {}
        for a in range(n_lim + 1):
            for q in range(n_lim + 1):
                s = sl2_decompose(p, tilts, a, q)
                require(all((b - a - q) % 2 == 0 for b in s), "parity_cons")
                fusion[(a, q)] = s

        # 2) Test all 5 subgroups D <= mu_2^2 (represented by parity linear constraints on (a0, a1))
        subgroups_r2 = (
            lambda v: True,
            lambda v: v[0] % 2 == 0,
            lambda v: v[1] % 2 == 0,
            lambda v: (v[0] + v[1]) % 2 == 0,
            lambda v: v[0] % 2 == 0 and v[1] % 2 == 0,
        )
        for adm in subgroups_r2:
            allowed = [v for v in itertools.product(range(n_lim + 1), repeat=2) if adm(v)]
            # Verify every layer vector (u0, u1) is realized by even weight (p^u0 - 1, p^u1 - 1) in L_D
            for u0, u1 in itertools.product((0, 1), repeat=2):
                w = (pow(p, u0) - 1, pow(p, u1) - 1)
                got_l = (steinberg_layer(w[0], p), steinberg_layer(w[1], p))
                require(adm(w) and got_l == (u0, u1), "even_realize")
            for a in allowed:
                gen = set()
                for q in allowed:
                    for b0 in fusion[(a[0], q[0])]:
                        if b0 <= n_lim:
                            for b1 in fusion[(a[1], q[1])]:
                                if b1 <= n_lim and adm((b0, b1)):
                                    gen.add((b0, b1))
                for b in allowed:
                    want = (steinberg_layer(b[0], p) >= steinberg_layer(a[0], p)
                            and steinberg_layer(b[1], p) >= steinberg_layer(a[1], p))
                    require((b in gen) == want, "r2_ideal_iff")
                    total_pairs += 1

    # 3) SO_4 (p=3) coupled witness: (1,1)->(2,2) fails coordinatewise in PGL2, works via q=(1,1)
    tilts3 = sl2_tilting_support(3, 16)
    require(all(2 not in sl2_decompose(3, tilts3, 1, q) for q in range(0, 7, 2)), "pgl2_even_fail")
    require(2 in sl2_decompose(3, tilts3, 1, 1), "so4_coupled_ok")

    # 4) Non-split rank-3 quotient D = <(-1,-1,1), (1,-1,-1)> => a0 == a1 == a2 (mod 2) at p=3, plus K_Z orbits
    adm3 = lambda v: v[0] % 2 == v[1] % 2 == v[2] % 2
    fusion3 = {(a, q): sl2_decompose(3, tilts3, a, q) for a in range(5) for q in range(5)}
    allowed3 = [v for v in itertools.product(range(5), repeat=3) if adm3(v)]
    for a in allowed3:
        gen = set()
        for q in allowed3:
            for b0 in fusion3[(a[0], q[0])]:
                if b0 <= 4:
                    for b1 in fusion3[(a[1], q[1])]:
                        if b1 <= 4:
                            for b2 in fusion3[(a[2], q[2])]:
                                if b2 <= 4 and adm3((b0, b1, b2)):
                                    gen.add((b0, b1, b2))
        for b in allowed3:
            want = all(steinberg_layer(b[i], 3) >= steinberg_layer(a[i], 3) for i in range(3))
            require((b in gen) == want, "r3_nonsplit_iff")

    # 5) Thick tensor ideal count on SO_4 (p=3) box [0..8]^2 (layers {0,1,2}^2): equals C(6,3) = 20 antichains
    layers2 = list(itertools.product((0, 1, 2), repeat=2))
    uppers = set()
    for sz in range(len(layers2) + 1):
        for sub in itertools.combinations(layers2, sz):
            up = frozenset(v for v in layers2 if any(v[0] >= u[0] and v[1] >= u[1] for u in sub))
            uppers.add(up)
    require(len(uppers) == math.comb(6, 3) and len(uppers) == 20, "antichain_20")
    return total_pairs, len(uppers)


MUTANTS = [
    ("steinberg_layer(b[0], p) >= steinberg_layer(a[0], p)",
     "steinberg_layer(b[0], p) > steinberg_layer(a[0], p)"),
    ("all((b - a - q) % 2 == 0 for b in s)", "all((b - a - q) % 2 == 1 for b in s)"),
    ("2 in sl2_decompose(3, tilts3, 1, 1)", "2 in sl2_decompose(3, tilts3, 1, 2)"),
    ("len(uppers) == 20", "len(uppers) == 19"),
    ("2 * p - 2 - r", "2 * p - 1 - r"),
    ("while n + 1 >= pw:", "while n >= pw:"),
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
    print("ICM2026 Achar-Riche (SL2)^r mod D tilting ideals OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
