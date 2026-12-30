"""Independent zero-shared-code verifier for the confining-subsets meet-failure theorem.
Models the full sparse iterated wreath product G = (D_inf wr Z) wr Z^n using reduced
free-product words for D_inf = <u, v | u^2 = v^2 = 1>, exact sparse group multiplication
and right conjugation, exact math.isqrt floors for dense character m + n*sqrt(2) with a
nontrivial rank-3 kernel coordinate, strict-chain witnesses, balanced binary-tree
diagonalization, and physical single-line mutation testing. Python 3.9+ stdlib only.
"""
import argparse
from math import isqrt
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def ensure(cond, msg):
    if not cond:
        raise ValueError(msg)


def reduce_word(w):
    stack = []
    for ch in w:
        if stack and stack[-1] == ch:
            stack.pop()
        else:
            stack.append(ch)
    return "".join(stack)


def d_mul(w1, w2):
    return reduce_word(w1 + w2)


def d_inv(w):
    return w[::-1]


def inner_mul(elem1, elem2):
    """Multiply two elements (lamps_dict, shift) of Gamma = D_inf wr Z.
    Right-conjugation convention: (f, s)(g, t) = (f * R_{-s}(g), s + t), where
    (R_c(g))[j] = g[j - c], so shifting by +c transports site j to j + c.
    """
    f, s = elem1
    g, t = elem2
    out = dict(f)
    for j, w in g.items():
        dst = j - s
        prev = out.get(dst, "")
        nxt = d_mul(prev, w)
        if nxt:
            out[dst] = nxt
        elif dst in out:
            del out[dst]
    return (out, s + t)


def inner_inv(elem):
    f, s = elem
    out = {}
    for j, w in f.items():
        out[j + s] = d_inv(w)
    return (out, -s)


def outer_mul(h1, h2):
    """Multiply two elements of base H = direct sum_{x in Z^3} Gamma_x."""
    out = dict(h1)
    for x, gam in h2.items():
        if x in out:
            prod = inner_mul(out[x], gam)
            if prod[0] or prod[1] != 0:
                out[x] = prod
            else:
                del out[x]
        else:
            if gam[0] or gam[1] != 0:
                out[x] = (dict(gam[0]), gam[1])
    return out


def outer_inv(h):
    out = {}
    for x, gam in h.items():
        inv_g = inner_inv(gam)
        if inv_g[0] or inv_g[1] != 0:
            out[x] = inv_g
    return out


def outer_shift(h, z):
    """Apply right conjugation sigma_z transporting outer site x to x + z."""
    zx, zy, zk = z
    out = {}
    for (x, y, k_ker), gam in h.items():
        out[(x + zx, y + zy, k_ker + zk)] = (dict(gam[0]), gam[1])
    return out


def floor_m_plus_n_sqrt2(m, n):
    """Exact floor(m + n * sqrt(2)) using integer square roots only."""
    if n == 0:
        return m
    if n > 0:
        return m + isqrt(2 * n * n)
    # n < 0: n*sqrt(2) = -sqrt(2*n^2) is irrational, so floor(-sqrt(A)) = -(isqrt(A) + 1)
    return m - (isqrt(2 * n * n) + 1)


def is_nonneg_height(x_site):
    """Height h(x, y, k_ker) = x + y*sqrt(2) >= 0 (k_ker is in ker(rho))."""
    x, y, _ = x_site
    return floor_m_plus_n_sqrt2(x, y) >= 0


def in_set(spec, h_elem):
    """Exact membership test in Q_u ('u'), Q_v ('v'), or S_k (int k >= 1) on Z^3."""
    for site, (lamps, inner_s) in h_elem.items():
        if is_nonneg_height(site):
            continue
        if inner_s != 0:
            return False
        x, y, _ = site
        for j, word in lamps.items():
            if not word:
                continue
            fl_exc = floor_m_plus_n_sqrt2(x + j, y)
            if fl_exc < 0:
                return False
            if spec == "u":
                if word != "u":
                    return False
            elif spec == "v":
                if word != "v":
                    return False
            else:
                # floor((j + h(x)) / k) == floor(floor(j + h(x)) / k) for integer k >= 1
                exp = fl_exc // spec
                cap = 1 << exp
                if len(word) > cap:
                    return False
    return True


def make_single_lamp(site, j, word, inner_s=0):
    lamps = {j: word} if word else {}
    if not lamps and inner_s == 0:
        return {}
    return {site: (lamps, inner_s)}


def alt_word(length_val, start="u"):
    other = "v" if start == "u" else "u"
    return "".join(start if i % 2 == 0 else other for i in range(length_val))


def check_group_laws_and_dihedral():
    # Verify D_inf reduced word group laws and sphere sizes
    words = [""]
    for r in range(1, 17):
        words.append(alt_word(r, "u"))
        words.append(alt_word(r, "v"))
    ensure(len(set(words)) == 33, "dihedral word count")
    for w1 in words[:15]:
        ensure(d_mul(w1, d_inv(w1)) == "", "dihedral right inverse")
        ensure(d_mul(d_inv(w1), w1) == "", "dihedral left inverse")
        for w2 in words[:15]:
            ensure(len(d_mul(w1, w2)) <= len(w1) + len(w2), "subadditivity")
            ensure(d_inv(d_mul(w1, w2)) == d_mul(d_inv(w2), d_inv(w1)), "anti-hom")

    # Verify outer semidirect group axioms on sparse multi-site elements
    g1 = {
        (-2, 1, 5): ({3: "uv", 4: "u"}, 2),
        (1, 0, -3): ({0: "v"}, -1),
    }
    g2 = {
        (-2, 1, 5): ({1: "v", 2: "vu"}, -2),
        (0, -1, 2): ({5: "uvu"}, 0),
    }
    g3 = {
        (-2, 1, 5): ({3: "u"}, 1),
        (1, 0, -3): ({-1: "uv"}, 3),
    }
    ensure(outer_mul(g1, outer_inv(g1)) == {}, "outer right inverse")
    ensure(outer_mul(outer_inv(g1), g1) == {}, "outer left inverse")
    lhs = outer_mul(outer_mul(g1, g2), g3)
    rhs = outer_mul(g1, outer_mul(g2, g3))
    ensure(lhs == rhs, "outer associativity")
    z = (3, -2, 7)
    ensure(
        outer_shift(outer_mul(g1, g2), z) == outer_mul(outer_shift(g1, z), outer_shift(g2, z)),
        "sigma_z homomorphism",
    )
    return 1


def check_dense_height_and_confining_axioms():
    # Verify exact tiny positive shifts and nontrivial kernel shifts in Z^3
    tiny_shifts = [
        (1, 0, 0),
        (0, 0, 5),
        (0, 0, -9),
        (-239, 169, 4),   # 169*sqrt(2) - 239 > 0 (about 0.00209)
        (577, -408, -7),  # 577 - 408*sqrt(2) > 0 (about 0.00087)
        (-1, 1, 2),       # sqrt(2) - 1 > 0
        (3, -2, -1),      # 3 - 2*sqrt(2) > 0
    ]
    for z in tiny_shifts:
        ensure(is_nonneg_height(z), "shift height not nonneg")
    # Strictness witnesses: inner shift at outer site (0, 0, 0) cannot come from (-1, 0, 0)
    w_inner = {(0, 0, 0): ({0: "u"}, 1)}
    ensure(in_set("u", w_inner) and in_set("v", w_inner), "nonneg site allows inner shift")
    w_neg = outer_shift(w_inner, (-1, 0, 0))
    ensure(not in_set("u", w_neg) and not in_set("v", w_neg), "neg site forbids inner shift")

    rng = random.Random(20261230)
    checks = 0
    # Sample multi-site elements in Q_u, Q_v, S_1, S_2, S_3 and verify all 3 confining axioms
    for spec in ("u", "v", 1, 2, 3):
        delay = 0 if isinstance(spec, str) else spec
        samples = []
        for _ in range(36):
            elem = {}
            for _s in range(rng.randint(1, 3)):
                x = rng.randint(-6, 2)
                y = rng.randint(-3, 3)
                k_ker = rng.randint(-4, 4)
                site = (x, y, k_ker)
                if is_nonneg_height(site):
                    lamps = {rng.randint(-2, 3): alt_word(rng.randint(1, 5), "u")}
                    elem[site] = (lamps, rng.randint(-2, 2))
                else:
                    lamps = {}
                    for _j in range(rng.randint(1, 2)):
                        j = rng.randint(0, 8)
                        fl_exc = floor_m_plus_n_sqrt2(x + j, y)
                        if fl_exc < 0:
                            continue
                        if spec == "u":
                            lamps[j] = "u"
                        elif spec == "v":
                            lamps[j] = "v"
                        else:
                            cap = 1 << min(fl_exc // spec, 5)
                            wlen = rng.randint(1, cap)
                            lamps[j] = alt_word(wlen, rng.choice(("u", "v")))
                    if lamps:
                        elem[site] = (lamps, 0)
            ensure(in_set(spec, elem), "constructed sample outside set")
            ensure(in_set(spec, outer_inv(elem)), "symmetry failed")
            for z in tiny_shifts:
                ensure(in_set(spec, outer_shift(elem, z)), "nonneg shift failed")
                checks += 1
            samples.append(elem)
        # Check product absorption with shift (delay, 0, 0) on pairs including site crossings
        for i in range(len(samples)):
            for j_idx in range(min(len(samples), i + 8)):
                prod = outer_mul(samples[i], samples[j_idx])
                shifted = outer_shift(prod, (delay, 0, 0))
                ensure(in_set(spec, shifted), "product delay absorption failed")
                checks += 1
    # Check exact boundary crossing: length 2^exp allowed, length 2^exp + 1 rejected
    for k in (1, 2, 3, 4):
        for exc_int in range(0, 3 * k + 1):
            exp = exc_int // k
            cap = 1 << exp
            site = (-10, 0, 0)
            j_idx = 10 + exc_int
            good = make_single_lamp(site, j_idx, alt_word(cap, "u"))
            bad = make_single_lamp(site, j_idx, alt_word(cap + 1, "u"))
            ensure(in_set(k, good), "exact cap rejected")
            ensure(not in_set(k, bad), "over-cap accepted")
            checks += 2
    return checks


def check_strict_chain_and_diagonalization():
    chain_checks = 0
    # Strict chain [S_k] < [S_{k+1}]: element in S_k whose shift by l escapes S_{k+1}
    for k in range(1, 6):
        for l_shift in range(0, 6):
            r = l_shift + 1
            j = k * r + l_shift + 1
            site = (-j + k * r, 0, 0)
            elem = make_single_lamp(site, j, alt_word(1 << r, "u"))
            ensure(in_set(k, elem), "chain witness outside S_k")
            moved = outer_shift(elem, (l_shift, 0, 0))
            ensure(not in_set(k + 1, moved), "chain witness trapped in S_{k+1}")
            chain_checks += 1

    # Balanced binary-tree diagonalization against arbitrary M with (s, d) and arbitrary l
    diag_checks = 0
    for s in range(0, 4):
        for d in range(0, 4):
            k = d + 1
            for l_shift in range(0, 4):
                t = s + l_shift + 1
                j = s + d * t + l_shift + 1
                start_site = (-j, 0, 0)
                gu = make_single_lamp(start_site, j, "u")
                gv = make_single_lamp(start_site, j, "v")
                ensure(in_set("u", gu) and in_set("v", gv), "start generators outside Q_u/Q_v")
                ensure(in_set(k, gu) and in_set(k, gv), "Q_u U Q_v not in S_k")
                # Shift by s into M
                mu = outer_shift(gu, (s, 0, 0))
                mv = outer_shift(gv, (s, 0, 0))
                # Build exact balanced binary multiplication tree inside M
                cur_u = mu
                cur_v = mv
                for step in range(t):
                    if step == 0:
                        nxt_u = outer_shift(outer_mul(cur_u, cur_v), (d, 0, 0))
                        nxt_v = outer_shift(outer_mul(cur_v, cur_u), (d, 0, 0))
                    else:
                        nxt_u = outer_shift(outer_mul(cur_u, cur_u), (d, 0, 0))
                        nxt_v = outer_shift(outer_mul(cur_v, cur_v), (d, 0, 0))
                    cur_u, cur_v = nxt_u, nxt_v
                    exp_site = (-j + s + (step + 1) * d, 0, 0)
                    ensure(list(cur_u.keys()) == [exp_site], "site drift in tree")
                    w_u = cur_u[exp_site][0][j]
                    w_v = cur_v[exp_site][0][j]
                    ensure(len(w_u) == (1 << (step + 1)) and len(w_v) == len(w_u), "word length")
                final_el = outer_shift(cur_u, (l_shift, 0, 0))
                ensure(list(final_el.keys()) == [(-1, 0, 0)], "final height != -1")
                ensure(not in_set(k, final_el), "diagonal witness failed to escape S_k")
                diag_checks += 1
    return chain_checks, diag_checks


def run_all():
    g_ok = check_group_laws_and_dihedral()
    c_cnt = check_dense_height_and_confining_axioms()
    ch_cnt, dg_cnt = check_strict_chain_and_diagonalization()
    return g_ok, c_cnt, ch_cnt, dg_cnt


MUTANTS = [
    ("if stack and stack[-1] == ch:", "if stack and stack[-1] != ch:"),
    ("return w[::-1]", "return w"),
    ("dst = j - s", "dst = j + s"),
    ("return (out, s + t)", "return (out, s - t)"),
    ("out[j + s] = d_inv(w)", "out[j - s] = d_inv(w)"),
    ("return (out, -s)", "return (out, s)"),
    ("out[(x + zx, y + zy, k_ker + zk)]", "out[(x - zx, y + zy, k_ker + zk)]"),
    ("return m + isqrt(2 * n * n)", "return m + isqrt(2 * n * n) + 1"),
    ("return m - (isqrt(2 * n * n) + 1)", "return m - isqrt(2 * n * n)"),
    ("return floor_m_plus_n_sqrt2(x, y) >= 0", "return floor_m_plus_n_sqrt2(x, y) > 0"),
    ("if inner_s != 0:", "if inner_s == 0:"),
    (
        "if fl_exc < 0:\n                return False",
        "if fl_exc <= 0:\n                return False",
    ),
    ("if word != \"u\":", "if word != \"v\":"),
    ("if word != \"v\":", "if word != \"u\":"),
    ("exp = fl_exc // spec", "exp = (fl_exc + 1) // spec"),
    (
        "exp = fl_exc // spec\n                cap = 1 << exp",
        "exp = fl_exc // spec\n                cap = 1 << (exp + 1)",
    ),
    ("if len(word) > cap:", "if len(word) >= cap:"),
    ("(-239, 169, 4),", "(-240, 169, 4),"),
    ("(577, -408, -7),", "(576, -408, -7),"),
    ("delay = 0 if isinstance(spec, str) else spec", "delay = 0 if isinstance(spec, str) else spec - 1"),
    ("r = l_shift + 1", "r = l_shift"),
    ("k = d + 1", "k = max(1, d)"),
    ("t = s + l_shift + 1", "t = s + l_shift"),
    ("j = s + d * t + l_shift + 1", "j = s + d * t + l_shift"),
]


def run_mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split("\nMUTANTS = ", 1)
    flags = ["-B", "-S"] + ([] if __debug__ else ["-O"])
    base = subprocess.run([sys.executable] + flags + [__file__], capture_output=True)
    ensure(base.returncode == 0, "baseline failed")
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS, 1):
            ensure(head.count(old) == 1, "non-unique anchor " + str(idx))
            m_src = head.replace(old, new) + "\nMUTANTS = " + tail
            m_path = Path(tmp, "mut_%02d.py" % idx)
            m_path.write_bytes(m_src.encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(m_path)], capture_output=True)
            ensure(res.returncode == 3, "mutant survived or wrong rc: " + str(idx))
            killed += 1
    print("INDEPENDENT_MUTANTS_KILLED %d/%d" % (killed, len(MUTANTS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    if args.mutate:
        run_mutate()
        return
    try:
        g_ok, c_cnt, ch_cnt, dg_cnt = run_all()
    except ValueError as exc:
        sys.stderr.write("VERIFY_FAIL: " + str(exc) + "\n")
        sys.exit(3)
    print(
        "INDEPENDENT_PASS group_ok=%d axiom_checks=%d chain=%d diagonal=%d"
        % (g_ok, c_cnt, ch_cnt, dg_cnt)
    )


if __name__ == "__main__":
    main()
