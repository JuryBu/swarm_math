import itertools as it
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory


def need(flag):
    if not flag:
        raise ValueError("mathematical check")


def walk(x, n, steps, p=2):
    trace = []
    for t in range(steps):
        n = x * n + 1
        a = 0
        while n % p == 0:
            n = divmod(n, p)[0]
            a += 1
        trace.append(a)
    return tuple(trace), n


def cylinder(x, word):
    m, residue = 2, 1
    for a in reversed(word):
        m = m << a
        residue = (((residue << a) - 1) * pow(x, -1, m)) % m
    return m, residue


def verify_all():
    for x in (3, 5, 7):
        for size in range(1, 4):
            for word in it.product((1, 2, 3), repeat=size):
                m, z = cylinder(x, word)
                hits = [n for n in range(1, m, 2) if walk(x, n, size)[0] == word]
                need(hits == [z] and m == 2 << sum(word))
                need(walk(x, z + m, size)[0] == word)
    for n in (2, 5, 8, 11):
        tr, end = walk(5, n, 10, 3)
        need(tr == (0,) * 10 and end % 3 == 2 and end > n)
    for d in range(1, 8):
        vals = [(n << (d + 1)) + 1 for n in range(1 << (d - 1), 1 << d)]
        need(len(set(vals)) == 1 << (d - 1))
        need(all(n.bit_length() == 2 * d + 1 and n % (2 << d) == 1 for n in vals))
    for q in range(2, 6):
        for d in range(1, 8):
            words = []
            for i in range(1 << (d - 1), 1 << d):
                s = i % q
                suffix = (q - s - 1) % q
                words.append(i << suffix)
            need(len(set(words)) == 1 << (d - 1))
            need(max(words) < 1 << (d + q - 1))


# mutation catalogue
def mutations():
    return [
        ("n = x * n + 1", "n = x * n - 1"),
        ("a += 1", "a += 2"),
        ("m = m << a", "m = m << (a + 1)"),
        ("reversed(word)", "word"),
        ("(residue << a) - 1", "(residue << a) + 1"),
        ("pow(x, -1, m)", "pow(x, 1, m)"),
        ("(n << (d + 1)) + 1", "(n << d) + 1"),
        ("(q - s - 1) % q", "q + s"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--child":
        try:
            verify_all()
        except ValueError as exc:
            if str(exc) != "mathematical check":
                raise
            print("REJECT")
            return 23
        return 0
    verify_all()
    src = Path(__file__).read_bytes().decode("ascii")
    head, sep, tail = src.partition("# mutation catalogue")
    need(bool(sep))
    jobs = mutations()
    with TemporaryDirectory() as tmp:
        dst = Path(tmp).joinpath("variant.py")
        for old, new in jobs:
            need(head.count(old) == 1)
            code = head.replace(old, new) + sep + tail
            compile(code, "variant", "exec")
            dst.write_bytes(code.encode("ascii"))
            for opt in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + opt + [str(dst), "--child"]
                res = run(args, capture_output=True, timeout=20)
                if res.returncode != 23 or res.stderr or res.stdout != ("REJECT" + chr(10)).encode("ascii"):
                    print("SURVIVED", old, opt, res.returncode)
                    return 1
    print("ALTHOFER_XN1_DFA_PRIME_BASE_VERIFIED MUTANTS_KILLED=" + str(len(jobs)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
