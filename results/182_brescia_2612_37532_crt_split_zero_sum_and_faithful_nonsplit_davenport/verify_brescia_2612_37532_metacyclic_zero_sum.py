"""Exact integer verification for Brescia arXiv:2612.37532v1 zero-sum extensions."""
import itertools as it
import pathlib
import subprocess
import sys
import tempfile


class Fail(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise Fail(tag)


def half(x):
    return divmod(x, 2)[0]


def order_mod(a, n):
    for j in range(1, n + 1):
        if pow(a, j, n) == 1:
            return j
    return 0


def wordlen(p, q, m):
    return p * q + 2 * m - 1


def rawleft(q, m):
    return q + 2 * m - 1


def tokenloss(e):
    return half(e + 1)


def signbudget(p, q, m):
    return q + m + half(p - 1) * q


def zfree(seq, p):
    reach = {0}
    for a in seq:
        step = {(x + a) % p for x in reach}
        if 0 in step:
            return False
        reach.update(step)
    return True


def mul(g, h, m, n, a, t):
    i, s = g
    j, u = h
    carry, v = divmod(i + j, m)
    w = s * pow(a, j, n) + u + carry * t
    return (v, w % n)


def norm(a, m, n):
    return sum(pow(a, j, n) for j in range(m)) % n


def dk(m, n, k):
    return k * n + m - 2


def verify_core():
    check(order_mod(2, 21) == 6 and order_mod(2, 3) == 2 and order_mod(2, 7) == 3, "crt21")
    check(order_mod(23, 57) == 18 and order_mod(23, 3) == 2 and order_mod(23, 19) == 9, "crt57")
    for p, q, m in ((3, 7, 3), (3, 19, 9), (5, 7, 3), (7, 31, 15)):
        n = p * q
        check(wordlen(p, q, m) == n + (m - 1) + m, "wordlen")
        for e in range(wordlen(p, q, m) + 1):
            rots = wordlen(p, q, m) - e
            check((rots >= n - 1) == (rots + half(e) >= n + m - 1), "alternative")
            if e <= 2 * m:
                check(rots - (p - 2) * q >= q + m - 1, "greedy")
                left = wordlen(p, q, m) - (p - 1) * q
                check(rawleft(q, m) == left, "rawleft")
                check(tokenloss(e) == e - half(e), "tokenloss")
                check(left - tokenloss(e) >= q + m - 1, "compressed")
        for w in range(1, p):
            signed = {s * j * w % p for j in range(half(p - 1) + 1) for s in (-1, 1)}
            check(len(signed) == p, "signed")
        check(signbudget(p, q, m) == q + m + q * half(p) <= n, "budget")
    for p in (3, 5, 7):
        for seq in it.combinations_with_replacement(range(p), p - 1):
            check(zfree(seq, p) == (len(set(seq)) == 1 and seq[0] != 0), "rigidity")
    # Non-split faithful witness 1: (n, m, a, t) = (28, 6, 11, 14), m does not divide n, dropped order 3.
    m, n, a, t = 6, 28, 11, 14
    check(order_mod(a, n) == m and order_mod(a, t) == 3 and (a - 1) * t % n == 0, "dropped")
    check(norm(a, m, n) == 0 and norm(2, 3, 7) == 0 and norm(1, 2, 11) == 2, "norm")
    for u in range(n):
        g = (0, 0)
        for _ in range(m):
            g = mul(g, (1, u), m, n, a, t)
        check(g == (0, 14), "nosplit1")
    for i, s, j, u in it.product(range(m), (0, 1, 13, 15), range(m), (0, 1, 14, 27)):
        k, w = mul((i, s), (j, u), m, n, a, t)
        check(k == (i + j) % 6 and w == (s * pow(11, j) + u + 14 * int(i + j >= 6)) % 28, "model")
        check((k, w % 14) == mul((i, s % 14), (j, u % 14), 6, 14, 11, 0), "quotient")
    # Non-split faithful witness 2: (n, m, a, t) = (6, 2, 5, 3), x^2 = y^3 not in N^2.
    check(order_mod(5, 6) == 2 and (5 - 1) * 3 % 6 == 0 and norm(5, 2, 6) == 0, "witness2")
    check(3 not in {(2 * r) % 6 for r in range(6)}, "not_in_nm")
    for k in range(1, 11):
        check(dk(6, 28, k) == dk(6, 14, 2 * k) == 28 * k + 4, "dk_lift")


def mutation_specs():
    return [
        ("divmod(x, ", "2)[0]", "2)[1]"),
        ("if pow(a, j, n) ", "== 1:", "== 0:"),
        ("return p * q + 2 * m ", "- 1", "+ 0"),
        ("return q + 2 * m ", "- 1", "- 2"),
        ("return half(e ", "+ 1)", "+ 0)"),
        ("return q + m + half(p ", "- 1) * q", "+ 1) * q"),
        ("step = {(x ", "+ a) % p", "- a + 1) % p"),
        ("if ", "0 in step:", "1 in step:"),
        ("reach.", "update(step)", "intersection_update(step)"),
        ("carry, v = ", "divmod(i + j, m)", "divmod(i + j, m)[::-1]"),
        ("w = s * pow(a, ", "j, n)", "i, n)"),
        ("pow(a, j, n) + u ", "+ carry * t", "+ 0"),
        ("return (v, ", "w % n)", "w)"),
        ("for j in ", "range(m)) % n", "range(1, m)) % n"),
        ("return k * n + m ", "- 2", "- 1"),
        ("for s in (", "-1, 1)", "1, 1)"),
    ]


def run_mutants():
    src = pathlib.Path(__file__).read_text(encoding="ascii")
    flags = ["-B", "-S", "-O"] if sys.flags.optimize else ["-B", "-S"]
    with tempfile.TemporaryDirectory() as tmp:
        child = pathlib.Path(tmp).joinpath("mut.py")
        for pre, old, new in mutation_specs():
            anchor = pre + old
            check(src.count(anchor) == 1, "anchor_" + old)
            child.write_bytes(src.replace(anchor, pre + new, 1).encode("ascii"))
            run = subprocess.run([sys.executable] + flags + [str(child), "child"], capture_output=True)
            check(run.returncode == 7 and run.stdout.startswith(b"REJECT ") and not run.stderr, "esc_" + old)
    return len(mutation_specs())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        verify_core()
        if len(sys.argv) == 1:
            killed = run_mutants()
            print("BRESCIA_2612_37532_VERIFIED | crt_M9 | nonsplit_168_12 | mutants=" + str(killed))
    except Fail as err:
        print("REJECT " + str(err))
        return 7
    return 0


if __name__ == "__main__":
    sys.exit(main())
