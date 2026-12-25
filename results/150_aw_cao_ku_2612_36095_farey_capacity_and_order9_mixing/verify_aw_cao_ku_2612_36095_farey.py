import subprocess
import sys
import tempfile
from fractions import Fraction
from pathlib import Path


class Refuted(Exception):
    pass


def ck(flag, label):
    if not flag:
        raise Refuted(label)


def capacity(rows, theta):
    out = []
    for a in range(len(rows[0])):
        val = 0
        for row in rows:
            cap = divmod(theta.numerator * sum(row), theta.denominator)[0]
            val += min(row[a], cap)
        out.append(val)
    return out


def farey_max(rows):
    n = max(map(sum, rows))
    cuts = set(Fraction(i, d) for d in range(1, n + 1) for i in range(d + 1))
    best = 0
    for t in cuts:
        q = capacity(rows, t)
        r = capacity(rows, 1 - t)
        best = max(best, max(u + v for i, u in enumerate(q) for j, v in enumerate(r) if i != j))
    return best


def unit_class_counts_z9(mask):
    pairs = [(1, 8), (2, 7), (4, 5)]
    counts = [0, 0]
    for bit, (u, v) in enumerate(pairs):
        if (mask >> bit) & 1:
            counts[(u % 3) - 1] += 1
            counts[(v % 3) - 1] += 1
    return tuple(counts)


def run_math():
    rows_z9 = [(3, 1, 0), (0, 2, 0), (0, 0, 3)]
    ck(capacity(rows_z9, Fraction(1, 2)) == [2, 2, 1], "cap_half")
    ck(capacity(rows_z9, Fraction(3, 4)) == [3, 2, 2], "cap_3q")
    ck(farey_max(rows_z9) == 4, "z9_single_defect")
    ck(farey_max([(2, 0), (1, 0), (0, 3)]) == 3, "refinement_p3")
    rows_p5 = [(2, 0, 0), (3, 0, 0), (0, 5, 0), (0, 0, 5)]
    ck(farey_max(rows_p5) == 5, "refinement_p5")
    rows_p17 = [(3, 0, 0)] * 5 + [(0, 5, 0)] * 3 + [(2, 2, 0), (0, 0, 17)]
    ck(farey_max(rows_p17) == 17, "misaligned_p17")
    rows_p23 = [(3, 0, 0)] * 7 + [(0, 7, 0)] * 3 + [(2, 2, 0), (0, 0, 23)]
    ck(farey_max(rows_p23) == 23, "misaligned_p23")
    with_3 = []
    without_3 = []
    for mask in range(1, 16):
        c1, c2 = unit_class_counts_z9(mask & 7)
        ck(c1 == c2, "balanced_z9_units")
        if mask & 8:
            with_3.append(c1)
        else:
            without_3.append(c1)
    ck(len(without_3) == 7 and sorted(with_3) == [0, 1, 1, 1, 2, 2, 2, 3], "z9_all_15_circulants")


def mutations():
    return [
        ("capacity", "sum(row)", "max(row)"),
        ("capacity", "theta.numerator *", "(theta.numerator + 1) *"),
        ("capacity", "val += min", "val += max"),
        ("capacity", "row[a]", "row[0]"),
        ("farey_max", "1 - t", "t"),
        ("farey_max", "u + v", "u + v + 1"),
        ("farey_max", "i != j", "i == j"),
        ("unit_class_counts_z9", "(u % 3) - 1", "0"),
        ("unit_class_counts_z9", "(mask >> bit) & 1", "1"),
    ]


def mutant_runs():
    src = Path(__file__).read_text(encoding="ascii")
    sep = chr(10)
    orig = src.split(sep + "def mutations():", 1)[0]
    with tempfile.TemporaryDirectory() as td:
        for j, (func, old, new) in enumerate(mutations()):
            i = orig.index("def " + func + "(")
            k = orig.find(sep + "def ", i + 1)
            if k < 0:
                k = len(orig)
            piece = orig[i:k]
            ck(old in piece, "missing_" + str(j))
            altered = src[:i] + piece.replace(old, new, 1) + src[k:]
            dest = Path(td).joinpath("mut" + str(j) + ".py")
            dest.write_bytes(altered.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(dest), "--probe"]
            res = subprocess.run(cmd, capture_output=True, timeout=20)
            ck(res.returncode == 1 and res.stdout.startswith(b"REJECT ") and not res.stderr, "survived_" + str(j))
    return len(mutations())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    run_math()
    if "--probe" in sys.argv:
        print("PASS probe")
        return
    killed = mutant_runs()
    print("AW-CAO-KU 2612.36095v1: Farey criterion, p=17/23 misaligned families, all 15 Z9 circulants verified")
    print("Physical mathematical mutants rejected:", killed)


if __name__ == "__main__":
    try:
        main()
    except Refuted as exc:
        print("REJECT", exc)
        raise SystemExit(1)
