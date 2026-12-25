import ast
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def ck(ok, label):
    if not ok:
        raise ValueError("CERT:" + label)


def weight_num(j, modulus):
    r = j % modulus
    d = r if r <= modulus - r else modulus - r
    return d * d


def verify_voa_criteria():
    mod = 18
    den = 36
    step = 6
    ck(weight_num(step, mod) == den, "ideal-weight-one")
    ck((mod - step) % mod != step, "non-self-dual")

    residues = {}
    witness_pairs = []
    for j in range(mod):
        k = (j + step) % mod
        diff = (weight_num(j, mod) - weight_num(k, mod)) % den
        residues[diff] = residues.get(diff, 0) + 1
        witness_pairs.append((j, k, diff))
        dj = (mod - j) % mod
        dk = (mod - k) % mod
        ck((dk + step) % mod == dj, "dual-fusion")
        rev_diff = (weight_num(dk, mod) - weight_num(dj, mod)) % den
        ck((diff + rev_diff) % den == 0, "contragredient-neg")

    ck(sorted(residues.keys()) == [0, 12, 24], "spectrum")
    ck(all(v == 6 for v in residues.values()), "multiplicities")
    ck(any(j == 2 and d == 12 for j, _, d in witness_pairs), "wit-r1")
    ck(any(j == 1 and d == 24 for j, _, d in witness_pairs), "wit-r2")

    non_reg_orders = []
    for order in range(2, 25):
        hit = False
        for r in range(1, order):
            if math.gcd(r, order) != 1:
                continue
            lhs_hit = any((r * den == d * order) for d in residues)
            rhs_hit = any(((order - r) * den == d * order) for d in residues)
            ck(lhs_hit == rhs_hit, "inverse-symmetry")
            if lhs_hit:
                hit = True
        if hit:
            non_reg_orders.append(order)
    ck(non_reg_orders == [3], "only-order-3")

    for cyc_len in range(2, 13):
        ck(1 % cyc_len != 0, "non-integer-shift")
        ck((-1) * cyc_len != 1, "minus-one-excluded")
    return tuple(sorted(residues.keys())), tuple(non_reg_orders)


def anchors():
    return [
        ("weight_num(step, mod)", " == den,", "weight_num(step, mod) == 2 * den,"),
        ("k = (j + step)", " % mod", "k = (j + step + 1) % mod"),
        ("(diff + rev_diff) %", " den == 0,", "(diff - rev_diff) % den == 0,"),
        ("sorted(residues.keys()) ==", " [0, 12, 24],", "sorted(residues.keys()) == [0, 12, 18],"),
        ("all(v == 6 for v in", " residues.values()),", "all(v == 5 for v in residues.values()),"),
        ("any(j == 2 and d == 12", " for j, _, d in witness_pairs),",
         "any(j == 2 and d == 24 for j, _, d in witness_pairs),"),
        ("non_reg_orders ==", ' [3], "only-order-3")', 'non_reg_orders == [3, 6], "only-order-3")'),
        ("(mod - step) %", " mod != step,", "(mod - step) % mod == step,"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["probe"]:
        spec, nonreg = verify_voa_criteria()
        print("VOA_TWISTED_REG spectrum=" + str(spec) + " nonreg_orders=" + str(nonreg))
        return
    ck(not sys.argv[1:], "args")
    src = Path(__file__).read_bytes()
    ck(src.isascii() and not any(c in src for c in (13, 47, 92)) and bytes([42, 42]) not in src, "ascii")
    code = src.decode("ascii")
    ck(max(map(len, code.splitlines())) <= 115 and src.endswith(bytes([10])), "lines")
    ck(not any(isinstance(n, ast.Assert) for n in ast.walk(ast.parse(code))), "ast")
    cand = anchors()
    seen = set()
    base = []
    with tempfile.TemporaryDirectory() as wd:
        child = Path(wd).joinpath("spec.py")
        child.write_bytes(src)
        for opt in ([], ["-O"]):
            p = subprocess.run([sys.executable] + opt + [os.fspath(child), "probe"], capture_output=True)
            ck(p.returncode == 0 and not p.stderr, "baseline")
            base.append(p.stdout)
        ck(base[0] == base[1], "modes")
        for a, b, rep in cand:
            old = a + b
            ck(code.count(old) == 1 and old not in seen, "anchor")
            seen.add(old)
            changed = code.replace(old, rep, 1)
            ast.parse(changed)
            child.write_bytes(changed.encode("ascii"))
            for opt in ([], ["-O"]):
                p = subprocess.run([sys.executable] + opt + [os.fspath(child), "probe"], capture_output=True)
                ck(p.returncode != 0 and b"ValueError: CERT:" in p.stderr and not p.stdout, "survived")
    print(base[0].decode("ascii").strip())
    print("VOA_MUTANTS=" + str(len(seen)) + " BOTH_MODES=PASS")


if __name__ == "__main__":
    main()
