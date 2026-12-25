from fractions import Fraction as F
from operator import truediv
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(ok, label):
    if not ok:
        raise ValueError("REJECT " + label)


def sign(i):
    return -1 if i % 2 else 1


def relations(d):
    return [
        (0, 1, 0, 0, 0, 0),
        (0, 0, 0, 0, 1, 0),
        (0, 0, 1, -1, 0, 0),
        (1, 0, 0, 0, 0, -d),
    ]


def pencil(d, x, y):
    return (d * y, 0, x, x, 0, y)


def pf(v):
    a, b, c, d, e, f = v
    return a * f - b * e + c * d


def rank_q(mat):
    rows = [[F(a) for a in row] for row in mat]
    m = 0
    for j in range(len(rows[0])):
        i = next((i for i in range(m, len(rows)) if rows[i][j]), None)
        if i is None:
            continue
        rows[i], rows[m] = rows[m], rows[i]
        pivot = rows[m][j]
        for i in range(m + 1, len(rows)):
            if not rows[i][j]:
                continue
            r = truediv(rows[i][j], pivot)
            rows[i] = [a - r * b for a, b in zip(rows[i], rows[m])]
        m += 1
    return m


def graded(x, y, odd):
    return x * y - sign(odd) * y * x


def run_math():
    for d in (-3, -1, 1, 2, 5):
        rows = relations(d)
        ck(rank_q(rows) == 4, "rel_rank")
        for x, y in ((0, 1), (1, 0), (2, -3)):
            w = pencil(d, x, y)
            ck(all(sum(a * b for a, b in zip(v, w)) == 0 for v in rows), "annihilator")
            ck(pf(w) == x * x + d * y * y, "pfaffian_form")
        for t in (2, 3):
            trans = [(a * t * t, b * t, c * t, f * t, g * t, h) for a, b, c, f, g, h in rows]
            ck(rank_q(trans + relations(F(d, t * t))) == 4, "square_class_orbit")
    ck(pf((1, 2, 3, 4, 5, 6)) == 8, "pf_polar")
    ck(graded(3, 3, 1) == 18 and graded(3, 3, 0) == 0, "graded_bracket")

# MUTATIONS
MUT = [
    ("(0, 1, 0, 0, 0, 0)", "(0, 0, 0, 0, 1, 0)"),
    ("(0, 0, 1, -1, 0, 0)", "(0, 0, 1, 1, 0, 0)"),
    ("(1, 0, 0, 0, 0, -d)", "(1, 0, 0, 0, 0, d)"),
    ("(d * y, 0, x, x, 0, y)", "(-d * y, 0, x, x, 0, y)"),
    ("return a * f - b * e + c * d", "return a * f + b * e + c * d"),
    ("x * y - sign(odd) * y * x", "x * y + sign(odd) * y * x"),
    ("(a * t * t, b * t, c * t, f * t, g * t, h)", "(a * t, b * t, c * t, f * t, g * t, h)"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    run_math()
    if "--probe" in sys.argv:
        return
    body, trailer = Path(__file__).read_text(encoding="ascii").split("# MUTATIONS", 1)
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUT):
            ck(body.count(old) == 1, "unique_" + str(i))
            payload = body.replace(old, new) + "# MUTATIONS" + trailer
            path = Path(folder, "m" + str(i) + ".py")
            path.write_bytes(payload.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(path), "--probe"]
            r = subprocess.run(cmd, capture_output=True, timeout=20)
            ck(r.returncode != 0 and b"ValueError: REJECT " in r.stderr, "escape_" + str(i))
    print("BAI 2612.36572v2: even-N a=4 annihilator pencil, Pfaffian lambda^2+d*mu^2, and square-class orbits verified")
    print("Physical mathematical mutants rejected:", len(MUT))


if __name__ == "__main__":
    main()
