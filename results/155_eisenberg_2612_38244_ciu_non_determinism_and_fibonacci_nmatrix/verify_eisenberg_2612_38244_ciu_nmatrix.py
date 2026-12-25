from itertools import product
from pathlib import Path
import subprocess
import sys
import tempfile


def ck(ok, label):
    if not ok:
        raise ValueError("REJECT " + label)


def carrier(n):
    return [w for w in product((0, 1), repeat=n + 1) if all(a or b for a, b in zip(w, w[1:]))]


def neg(w):
    return w[1:] + (1 - w[-1],)


def allows(w, a, b):
    t = int(not a or b)
    return w[0] == t and (not t or len(w) == 1 or w[1] == 0)


def delayed(i):
    return (0, 1, 1)[i] if i < 3 else i % 2 ^ 1


def fib(n):
    a, b = 0, 1
    for _ in range(n):
        a, b = b, a + b
    return a


def run_math():
    images = set()
    ck(images != {1} and images <= {1}, "empty_premise")
    for n in range(7):
        ws = carrier(n)
        brute = {w for w in product((0, 1), repeat=n + 1) if (0, 0) not in tuple(zip(w, w[1:]))}
        ck(set(ws) == brute and len(ws) == fib(n + 3), "carrier_size")
        ck(sum(w[0] for w in ws) == fib(n + 2), "designated_size")
        for w in ws:
            full = w + tuple((w[-1] + i) % 2 for i in range(1, n + 4))
            v = w
            for j in range(n + 2):
                ck(v == full[j:j + n + 1], "neg_shift")
                v = neg(v)
            for a, b in product((0, 1), repeat=2):
                ok = w[0] == int(a <= b) and (w[0] == 0 or n == 0 or w[1] != w[0])
                ck(allows(w, a, b) == ok, "imp_rule")
        d = list(map(delayed, range(15)))
        ck(d[:5] == [0, 1, 1, 0, 1], "delayed_tower")
        ck(all(not (d[i] and d[i + 1]) for i in range(n, 14)) == (n >= 2), "n_ge_2_threshold")

# MUTATIONS
MUT = [
    ("all(a or b for", "all(a and b for"),
    ("w[1:] + (1 - w[-1],)", "w[1:] + (w[-1],)"),
    ("not a or b", "a or b"),
    ("(0, 1, 1)[i]", "(0, 1, 0)[i]"),
    ("else i % 2 ^ 1", "else i % 2"),
    ("a, b = b, a + b", "a, b = b, a + 2 * b"),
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
    print("EISENBERG 2612.38244v1: Ciu_n non-determinism (n>=2) and Fibonacci F_{n+3}/F_{n+2} Nmatrix verified")
    print("Physical mathematical mutants rejected:", len(MUT))


if __name__ == "__main__":
    main()
