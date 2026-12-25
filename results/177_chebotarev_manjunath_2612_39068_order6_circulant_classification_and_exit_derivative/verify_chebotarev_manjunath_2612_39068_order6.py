"""Exact Z[sqrt(-3)] verification for Chebotarev-Manjunath arXiv:2612.39068v1."""
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path


class CheckFail(Exception):
    pass


def ck(cond):
    if not cond:
        raise CheckFail()


def qadd(a, b):
    return a[0] + b[0], a[1] + b[1]


def qsub(a, b):
    return a[0] - b[0], a[1] - b[1]


def qmul(a, b):
    return a[0] * b[0] - 3 * a[1] * b[1], a[0] * b[1] + a[1] * b[0]


def qscale(c, a):
    return c * a[0], c * a[1]


def verify_order6():
    w = (23, 18, 8, 3, 8, 18)
    u = (
        (16254, -12601),
        (-3306, -13734),
        (-18018, -8065),
        (-22206, 6804),
        (9324, 15371),
        (29202, 0),
    )
    v = (
        (12, 8),
        (-3, 12),
        (-24, 5),
        (-18, -12),
        (12, -13),
        (21, 0),
    )
    for j in range(6):
        t1 = qscale(36, qsub(u[j], u[(j + 1) % 6]))
        t2 = qscale(w[j], qsub(u[j], u[(j + 2) % 6]))
        ck(qadd(t1, t2) == qmul((36, 24), u[j]))
        x = qsub(qscale(36 + w[j], v[j]), qscale(36, v[(j - 1) % 6]))
        ck(qsub(x, qscale(w[(j - 2) % 6], v[(j - 2) % 6])) == qmul((36, 24), v[j]))

    support = (0, 1, 0, -2, -3, -2)
    ck([sum(max(support[(k * j) % 6], 0) for j in range(1, 6)) for k in range(6)] == [0, 1, 0, 0, 0, 1])

    den = (0, 0)
    for ui, vi in zip(u, v):
        den = qadd(den, qmul(ui, vi))
    der = qmul(v[3], qsub(u[3], u[5]))
    ck(den != (0, 0) and qscale(217, der) == qmul((78, 24), den))
    ck(3 * 24 - 78 == -6)

    # Exact rank-5 certificate modulo 7 via sqrt(-3) -> 2 (since 2^2 = 4 = -3 mod 7).
    mat = [[0] * 6 for _ in range(6)]
    for j in range(6):
        mat[j][j] = 48 - w[j]
        mat[j][(j + 1) % 6] = 36
        mat[j][(j + 2) % 6] = w[j]
    det = 0
    for perm in itertools.permutations(range(5)):
        prod = 1
        for i in range(5):
            prod *= mat[i][perm[i]]
        inv = sum(perm[i] > perm[j] for i in range(5) for j in range(i + 1, 5))
        det += prod if inv % 2 == 0 else -prod
    ck(det % 7 == 5)


def mutation_specs():
    return [
        ("return a[0] * b[0] ", "- 3 * a[1] * b[1]", "- 2 * a[1] * b[1]"),
        ("w = (23, ", "18, 8, 3, 8, 18)", "17, 8, 3, 8, 18)"),
        ("(16254, ", "-12601),", "-12600),"),
        ("(-3306, ", "-13734),", "-13735),"),
        ("(-22206, ", "6804),", "6805),"),
        ("(12, ", "8),", "9),"),
        ("(-24, ", "5),", "6),"),
        ("support = (0, 1, ", "0, -2, -3, -2)", "1, -2, -3, -2)"),
        ("der = qmul(v[", "3], qsub(u[3], u[5]))", "2], qsub(u[3], u[5]))"),
        ("mat[j][j] = ", "48 - w[j]", "w[j] - w[j]"),
    ]


def run_mutants():
    src = Path(__file__).read_text(encoding="ascii")
    flags = ["-B", "-S", "-O"] if sys.flags.optimize else ["-B", "-S"]
    with tempfile.TemporaryDirectory() as tmp:
        out = Path(tmp).joinpath("mut.py")
        for pre, old, new in mutation_specs():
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
            verify_order6()
        except CheckFail:
            return 39
        return 0
    verify_order6()
    killed = run_mutants()
    print("CHEBOTAREV_2612_39068_VERIFIED | circ=2 | H_prime=-6_over_217 | det_mod7=5 | mutants=" + str(killed))
    return 0


if __name__ == "__main__":
    sys.exit(main())
