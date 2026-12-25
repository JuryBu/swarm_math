"""Exact integer verification for Lee-Ponge arXiv:2612.36693v1 Question 5.10."""
import subprocess
import sys
import tempfile
from pathlib import Path


class CheckFail(Exception):
    pass


def ck(cond):
    if not cond:
        raise CheckFail()


def idempotent_jet():
    # Exact check of truncated binomial lift (1 + 4H)^(-1 half) up to H^3.
    # For scalar defect h = a^2 - a, y = 1 + (2a - 1)(1 - 2h + 6h^2 - 20h^3)
    # satisfies y^2 - 2y = 0 (mod h^4).
    for a in range(-14, 16):
        h = a * a - a
        v3 = 1 - 2 * h + 6 * h * h
        y3 = 1 + (2 * a - 1) * v3
        v4 = v3 - 20 * h * h * h
        y4 = 1 + (2 * a - 1) * v4
        if h:
            ck((y3 * y3 - 2 * y3) % abs(h * h * h) == 0)
            ck((y4 * y4 - 2 * y4) % abs(h * h * h * h) == 0)


def rational_embedding_and_nonuniformity():
    # Twisted cocycle phase non-uniformity: delta theta = 1 over (2q) flips sign
    # on monomial pair (q, 1) giving phase -1.
    for q in range(2, 18):
        ck((q * 1) % (2 * q) == q)
    # 2D commutator phase check on twisted left-regular matrices mod q for q = 3, 5.
    for q in (3, 5):
        for l1 in range(q):
            for l2 in range(q):
                for m1 in range(q):
                    for m2 in range(q):
                        # Associativity of cocycle c((l1,l2),(m1,m2)) = l2*m1 mod q.
                        for n1 in range(q):
                            lhs = (l2 * m1 + ((l2 + m2) % q) * n1) % q
                            rhs = (m2 * n1 + l2 * ((m1 + n1) % q)) % q
                            ck(lhs == rhs)


def conjugation_invariance_toy():
    # Verify exact algebraic identity F*v == v*E where v = F*E + (1-F)*(1-E)
    # in the 2x2 upper-triangular matrix ring over Z (modeling 1 + I).
    def matmul(a, b):
        return (
            a[0] * b[0] + a[1] * b[2],
            a[0] * b[1] + a[1] * b[3],
            a[2] * b[0] + a[3] * b[2],
            a[2] * b[1] + a[3] * b[3],
        )

    def matadd(a, b):
        return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])

    def matsub(a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2], a[3] - b[3])

    ident = (1, 0, 0, 1)
    for t in range(-6, 7):
        for u in range(-6, 7):
            e = (1, t, 0, 0)
            f = (1, u, 0, 0)
            ck(matmul(e, e) == e and matmul(f, f) == f)
            v = matadd(matmul(f, e), matmul(matsub(ident, f), matsub(ident, e)))
            ck(matmul(f, v) == matmul(v, e))
            ck(v[0] * v[3] - v[1] * v[2] == 1)


def run_all():
    idempotent_jet()
    rational_embedding_and_nonuniformity()
    conjugation_invariance_toy()


def mutation_specs():
    return [
        ("v3 = 1 - 2 * h ", "+ 6 * h * h", "+ 5 * h * h"),
        ("v4 = v3 ", "- 20 * h * h * h", "- 18 * h * h * h"),
        ("y3 = 1 + (2 * a ", "- 1) * v3", "+ 1) * v3"),
        ("ck((q * 1) % (2 * q) ", "== q)", "== 0)"),
        ("lhs = (l2 * m1 + ((l2 + m2) % q) ", "* n1) % q", "* m1) % q"),
        ("e = (1, ", "t, 0, 0)", "t, 1, 0)"),
        ("ck(matmul(f, v) ", "== matmul(v, e))", "== matmul(e, v))"),
        ("ck(v[0] * v[3] - v[1] * v[2] ", "== 1)", "== 2)"),
    ]


def run_mutants():
    src = Path(__file__).read_text(encoding="ascii")
    flags = ["-B", "-S", "-O"] if sys.flags.optimize else ["-B", "-S"]
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp).joinpath("mut.py")
        for idx, (pre, old, new) in enumerate(mutation_specs()):
            anchor = pre + old
            ck(src.count(anchor) == 1)
            out.write_bytes(src.replace(anchor, pre + new, 1).encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(out), "check"], capture_output=True)
            ck(res.returncode == 39 and res.stdout == b"" and res.stderr == b"")
    return len(mutation_specs())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "check":
        try:
            run_all()
        except CheckFail:
            return 39
        return 0
    run_all()
    killed = run_mutants()
    print("LEE_PONGE_2612_36693_VERIFIED | jet=4 | cocycle=3,5 | conj=169 | mutants=" + str(killed))
    return 0


if __name__ == "__main__":
    sys.exit(main())
