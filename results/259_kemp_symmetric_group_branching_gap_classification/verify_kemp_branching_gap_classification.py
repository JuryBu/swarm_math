"""Independent exact verifier for Kemp 2612.30858v1 Eq. (3.36) branching-number gap classification."""
import os
import pathlib
import subprocess
import sys
import tempfile


class Bad(Exception):
    pass


def ck(ok, msg):
    if not ok:
        raise Bad(msg)


def parts_ge2(n, max_part):
    if n == 0:
        yield ()
        return
    for x in range(min(n, max_part), 1, -1):
        for rest in parts_ge2(n - x, x):
            yield (x,) + rest


def verify_core():
    checked = 0
    gap1_count = 0
    for n in range(3, 21):
        for tau in parts_ge2(n, n):
            t = len(tau)
            b_val = n - t
            for p in range(2, min(n, 19)):
                pref = 0
                l_idx = 0
                for idx, val in enumerate(tau, 1):
                    pref += val
                    if pref >= p:
                        l_idx = idx
                        break
                ck(l_idx >= 1 and pref - tau[l_idx - 1] < p, "Minimal prefix index L")
                excess = pref - p
                tail_sum = sum(x - 1 for x in tau[l_idx:])
                gap = b_val - (p - l_idx)
                ck(gap == excess + tail_sum and gap >= 1, "Exact positive branching gap")
                in_fam = (l_idx == t and n == p + 1) or (l_idx == t - 1 and excess == 0 and tau[-1] == 2)
                ck((gap == 1) == in_fam, "Exact minimal gap=1 classification")
                if gap == 1:
                    gap1_count += 1
                checked += 1
    ck(checked == 9064, "Exact 9064 partition pairs")
    return checked, gap1_count


def mutations():
    return [
        ("if pref >= p:", "if pref > p:"),
        ("excess + tail_sum", "excess - tail_sum"),
        ("sum(x - 1 for x in tau[l_idx:])", "sum(x for x in tau[l_idx:])"),
        ("tau[-1] == 2", "tau[-1] == 3"),
        ("b_val = n - t", "b_val = n - t - 1"),
        ("n == p + 1", "n == p + 2"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv:
        try:
            verify_core()
        except Bad:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = verify_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    front, tail = src.split("def mutations():", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(os.path.join(tmp, "mut.py"))
        for old, new in mutations():
            ck(front.count(old) == 1, "Mutation site " + old)
            path.write_bytes((front.replace(old, new) + "def mutations():" + tail).encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if not __debug__ else []) + [str(path), "--probe"]
            r = subprocess.run(args, capture_output=True, timeout=60)
            ck((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""), "Mutant " + old)
            killed += 1
    print("Kemp Eq3.36 branching gap checked_gap1:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
