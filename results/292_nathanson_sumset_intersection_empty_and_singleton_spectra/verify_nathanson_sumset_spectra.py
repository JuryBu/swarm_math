"""Independent exact verifier for Nathanson 2604.04781v3 empty & singleton sumset spectra."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def two_elem_tail(kinds, start, m0=0):
    m_prev = m0
    out = []
    for m, k in enumerate(kinds, 1):
        p_m = m * (m_prev + 1)
        vals = (p_m, -(k - 1) * p_m)
        if m >= start:
            out.extend(vals)
        m_prev = max(m_prev, abs(vals[1]))
    return out


def multi_tail(kinds, start):
    scale = 1
    out = []
    for m, k in enumerate(kinds, 1):
        vals = [scale * pow(m + 1, j) for j in range(k - 1)]
        vals.append(-sum(vals))
        if m >= start:
            out.extend(vals)
        scale = (m + 1) * (max(map(abs, vals)) + 1)
    return out


def check_core():
    # 1) Empty intersection Y = <3, 5> => failure lengths in [1..7] are {3, 5, 6}, success X = {1, 2, 4, 7}
    ar_two = two_elem_tail([3, 5] * 6, 9, m0=0)
    for h in range(1, 8):
        has_zero = any(sum(u) == 0 for u in itertools.combinations_with_replacement(ar_two, h))
        require(has_zero == (h in (3, 5, 6)), "empty_two_elem")

    ar_multi = multi_tail([3, 5] * 5, 8)
    for h in range(1, 8):
        has_zero = any(sum(u) == 0 for u in itertools.combinations_with_replacement(ar_multi, h))
        require(has_zero == (h in (3, 5, 6)), "empty_multi")

    # 2) Singleton intersection A = {1}, failure tail d = 4 => success X = {1, 2, 3}
    ar_sing = [1] + two_elem_tail([4] * 9, 8, m0=1)
    for h in range(1, 7):
        small = {z for z in map(sum, itertools.combinations_with_replacement(ar_sing, h)) if abs(z) < 7}
        require(small == ({h, h - 4} if h >= 4 else {h}), "singleton_tail")

    # 3) Explicit finite-horizon additive closure sanity on Y = <3, 5>
    semigroup = {3 * a + 5 * b for a in range(8) for b in range(8) if a + b > 0}
    require(sorted(x for x in range(1, 15) if x not in semigroup) == [1, 2, 4, 7], "frobenius_3_5")
    return len(ar_two), len(ar_sing)


MUTANTS = [
    ("-(k - 1) * p_m", "-(k - 2) * p_m"),
    ("p_m = m * (m_prev + 1)", "p_m = 1"),
    ("vals.append(-sum(vals))", "vals.append(sum(vals))"),
    ("scale = (m + 1) * (max(map(abs, vals)) + 1)", "scale = 1"),
    ('has_zero == (h in (3, 5, 6)), "empty_two_elem"', 'has_zero == (h in (3, 4, 5, 6)), "empty_two_elem"'),
    ("({h, h - 4} if h >= 4 else {h})", "({h, h - 3} if h >= 4 else {h})"),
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
    print("Nathanson sumset spectra classification OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
