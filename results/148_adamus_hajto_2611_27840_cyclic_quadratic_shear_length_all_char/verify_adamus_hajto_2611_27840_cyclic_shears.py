from itertools import product
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory
import sys


class Mismatch(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Mismatch(tag)


def add_square(vec, src, coef, p):
    out = vec.copy()
    for i, a in src.items():
        for j, b in src.items():
            k = i + j
            out[k] = out.get(k, 0) - coef * a * b
    if p:
        out = {k: a % p for k, a in out.items()}
    return {k: a for k, a in out.items() if a}


def axis_sweep(cs, j, m, p):
    n = len(cs)
    vals = [{} for _ in cs]
    vals[j] = {1: 1}
    for _ in range(m):
        for i in reversed(range(n)):
            vals[i] = add_square(vals[i], vals[(i + 1) % n], cs[i], p)
    return vals


def predicted_lead(cs, j, m, p):
    n = len(cs)
    length = n * (m - int(j != 0))
    coef = 1
    for s in range(length):
        coef *= pow(cs[(j + s) % n], 1 << s)
        if p:
            coef %= p
    return 1 << length, coef


def forward_eval(x, cs, m, p):
    x = list(x)
    for _ in range(m):
        for i, c in enumerate(cs):
            y = x[(i + 1) % len(x)]
            x[i] = (x[i] + c * y * y) % p
    return x


def peeled_eval(x, cs, m, p):
    x = list(x)
    n = len(x)
    cut = next(i for i, c in enumerate(cs) if c % p == 0)
    for step in range(1, n):
        i = (cut + step) % n
        origin = x.copy()
        origin[i] = 0
        x[i] = (x[i] + forward_eval(origin, cs, m, p)[i]) % p
    return x


def run_suite():
    for cs in ((2, -3, 1), (1, -1, 1, -1)):
        for p in (0, 5, 7, 2):
            if p and any(c % p == 0 for c in cs):
                continue
            for j in range(len(cs)):
                poly = axis_sweep(cs, j, 2, p)[j]
                deg = max(poly)
                lead = -poly[deg]
                need((deg, lead % p if p else lead) == predicted_lead(cs, j, 2, p), "self axis")
    for p in (2, 3, 5, 11):
        for j in range(3):
            cs = (-1, 1, -1)
            poly = axis_sweep(cs, j, 3, p)[j]
            deg = max(poly)
            need((deg, -poly[deg] % p) == predicted_lead(cs, j, 3, p), "third iterate")
    need(max(axis_sweep([1, 1, 1], 0, 2, 0)[1]) == 32, "cross axis deg 32")
    need(axis_sweep([1, 1, 1], 1, 2, 2)[1] == {1: 1, 8: 1}, "char 2 frobenius")
    for cut in range(4):
        cs = [1, 2, 1, 2]
        cs[cut] = 3
        for pt in product(range(3), repeat=4):
            need(peeled_eval(pt, cs, 5, 3) == forward_eval(pt, cs, 5, 3), "broken cycle")


MUTANTS = (
    ("k = i + j", "k = max(i, j)"),
    ("0) - coef * a * b", "0) + coef * a * b"),
    ("reversed(range(n))", "range(n)"),
    ("m - int(j != 0)", "m - int(j == 0)"),
    ("(j + s) % n", "(j - s) % n"),
    ("1 << length", "1 << (length - 1)"),
    ("(cut + step) % n", "(cut - step) % n"),
    ("origin[i] = 0", "origin[i] = 1"),
)


def audit_source(raw):
    need(all(x < 128 for x in raw) and 13 not in raw, "ascii-lf")
    need(all(len(line) <= 115 for line in raw.splitlines()), "width")
    need(bytes([47]) not in raw and bytes([92]) not in raw, "slash")
    need(bytes([42, 42]) not in raw, "power")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--worker" in sys.argv[1:]:
        try:
            run_suite()
        except Mismatch as exc:
            print("REJECT", exc)
            raise SystemExit(7)
        raise SystemExit(0)
    raw = Path(__file__).read_bytes()
    audit_source(raw)
    run_suite()
    text = raw.decode("ascii")
    head, sep, tail = text.partition("MUTANTS =")
    with TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS, 1):
            need(head.count(old) == 1, "anchor-" + str(idx))
            mut_path = Path(tmp).joinpath("mut_" + str(idx) + ".py")
            mut_path.write_bytes((head.replace(old, new, 1) + sep + tail).encode("ascii"))
            res = []
            for flags in ([], ["-O"]):
                proc = run(
                    [sys.executable, "-B", "-S"] + flags + [str(mut_path), "--worker"],
                    capture_output=True,
                    timeout=60,
                )
                need(proc.returncode == 7 and proc.stderr == b"", "kill-" + str(idx))
                res.append(proc.stdout)
            need(res[0] == res[1] and res[0].startswith(b"REJECT "), "dual-" + str(idx))
    print("ADAMUS_HAJTO_27840_SHEARS_VERIFIED mutants=" + str(len(MUTANTS)))


if __name__ == "__main__":
    main()
