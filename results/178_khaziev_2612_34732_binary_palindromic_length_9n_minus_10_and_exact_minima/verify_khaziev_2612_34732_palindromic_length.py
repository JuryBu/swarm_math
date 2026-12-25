"""Exact integer verification for Khaziev arXiv:2612.34732v1."""
import subprocess
import sys
import tempfile
from pathlib import Path


class CheckFail(Exception):
    pass


def ck(cond):
    if not cond:
        raise CheckFail()


def plen(w):
    d = [0]
    for j in range(1, len(w) + 1):
        d.append(1 + min(d[i] for i in range(j) if w[i:j] == w[i:j][::-1]))
    return d


def profile(w):
    return max(plen(w)), max(max(plen(w[i:])) for i in range(len(w)))


def word(n):
    t = "010110" * (n + 1)
    u = t[:3 * n - 8]
    return u[::-1] + "011010110" + t[:6 * n - 11]


def verify_family():
    ck(profile("0") == (1, 1))
    ck(profile("0010011") == (2, 3))
    ck(profile("01101011001011") == (3, 5))
    ck(profile("1001101001011001011001011") == (4, 7))
    ck(profile("101001101001011001011001011001011") == (5, 9))
    for n in range(5, 13):
        w = word(n)
        ck(len(w) == 9 * n - 10 and max(plen(w)) == n)
        ck(plen(w[-(6 * n - 5):])[-1] == 2 * n - 1)
    for s in ("010110", "001101", "100101", "101100"):
        t = s * 7
        ck(all(t[j:j + k] != t[j:j + k][::-1] for j in range(6) for k in (5, 6)))
        d = plen(t)
        ck(all(d[j + 6] == d[j] + 2 for j in range(24, 30)))


def verify_exhaustive_minima():
    minima = {}

    def visit(w, rows, pm, fm):
        if w:
            if pm <= 3 and fm == 2 * pm - 1:
                minima[pm] = min(minima.get(pm, 99), len(w))
            if len(w) == 14 or pm > 3:
                return
        for c in ("01" if w else "0"):
            q = w + c
            pal = [j for j in range(len(q)) if q[j:] == q[j:][::-1]]
            nxt = []
            for i, old in enumerate(rows + [[0]]):
                val = 1 + min(old[j - i] for j in pal if j >= i)
                nxt.append(old + [val])
            visit(q, nxt, max(pm, nxt[0][-1]), max([fm] + [row[-1] for row in nxt]))

    visit("", [], 0, 0)
    ck(minima == {1: 1, 2: 7, 3: 14})


def mutation_specs():
    return [
        ('t = "010', '110" * (n + 1)', '111" * (n + 1)'),
        ('u = t[:3 * n ', '- 8]', '- 7]'),
        ('u[::-1] + "011', '010110"', '010010"'),
        ('t[:6 * n ', '- 11]', '- 12]'),
        ('ck(len(w) == 9 * n ', '- 10 and', '- 9 and'),
        ('ck(plen(w[-(6 * n ', '- 5):])[-1]', '- 4):])[-1]'),
        ('ck(all(d[j + 6] == d[j] ', '+ 2 for j', '+ 3 for j'),
        ('ck(profile("01101011001011") ', '== (3, 5))', '== (3, 6))'),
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
            verify_family()
        except CheckFail:
            return 39
        return 0
    verify_family()
    verify_exhaustive_minima()
    killed = run_mutants()
    print("KHAZIEV_2612_34732_VERIFIED | family=9n-10 | small=25,33 | minima=1,7,14 | mutants=" + str(killed))
    return 0


if __name__ == "__main__":
    sys.exit(main())
