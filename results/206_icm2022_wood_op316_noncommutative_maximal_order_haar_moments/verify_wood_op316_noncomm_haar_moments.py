import itertools
import math
import pathlib
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as Q
from functools import lru_cache


def need(ok, label):
    if not ok:
        raise ValueError(label)


def div(a, b):
    return divmod(a, b)[0]


def mul(a, b):
    return (
        a[0] * b[0] + a[1] * b[2],
        a[0] * b[1] + a[1] * b[3],
        a[2] * b[0] + a[3] * b[2],
        a[2] * b[1] + a[3] * b[3],
    )


def tr(a):
    return (a[0], a[2], a[1], a[3])


def split():
    for m in (2, 4):
        for s, u, inv in (
            (1, (1, 1, 1, 0), (0, 1, 1, -1)),
            (-1, (0, 1, -1, 0), (0, -1, 1, 0)),
        ):
            def red(h):
                return tuple(i % m for i in h)

            good = set()
            for v in itertools.product(range(m), repeat=4):
                if red(tr(v)) != red(tuple(s * i for i in v)):
                    continue
                if s == -1 and (v[0] or v[3]):
                    continue
                h = red(mul(v, inv))
                need(red(mul(u, mul(tr(h), inv))) == h, "split")
                need(red(mul(h, u)) == v, "split")
                good.add(h)
            need(len(good) == pow(m, 3 if s == 1 else 1), "split")
            fixed = {
                h
                for h in itertools.product(range(m), repeat=4)
                if red(mul(u, mul(tr(h), inv))) == h
            }
            need(len(fixed) == len(good) * (4 if s == -1 else 1), "split")


def gf(a, b):
    carry = (a >> 1) * (b >> 1)
    lo = (a & 1) * (b & 1) ^ carry
    hi = (((a & 1) * (b >> 1)) ^ ((a >> 1) * (b & 1)) ^ carry) << 1
    return lo | hi


@lru_cache(None)
def qm(a, b):
    u, v = a & 3, a >> 2
    x, y = b & 3, b >> 2
    return gf(u, x) | ((gf(u, y) ^ gf(v, gf(x, x))) << 2)


def conj(a):
    return gf(a & 3, a & 3) | (a & 12)


def mom(p, n, ms):
    ex = sum(2 * i * m - div(m + 1, 2) for i, m in enumerate(ms, 1))
    return pow(p, ex) * math.prod(1 - Q(1, pow(p, 2 * (n - i))) for i in range(len(ms)))


def quat():
    need(qm(4, 2) == 12 and qm(2, 4) == 8 and qm(4, 4) == 0, "quat")
    need(sum(conj(a) == a for a in range(16)) == 8, "quat")
    for a, b in itertools.product(range(16), repeat=2):
        need(conj(qm(a, b)) == qm(conj(b), conj(a)), "quat")
    total = Counter()
    shapes = ((1,), (2,), (1, 1), (2, 1), (2, 2))
    for a, b, h in itertools.product(range(2), range(2), range(16)):
        pools = {}
        for m in (1, 2):
            mask = (1 << (2 * m)) - 1
            cnt = Counter()
            for x, y in itertools.product(range(mask + 1), repeat=2):
                if not ((x | y) & 3):
                    continue
                t = (qm(x, a) ^ qm(y, conj(h))) | (qm(x, h) ^ qm(y, b))
                if not (t & mask):
                    cnt[(x & 3, y & 3)] += 1
            pools[m] = cnt
        for ms in shapes:
            if len(ms) == 1:
                total[ms] += sum(pools[ms[0]].values())
            else:
                for (u, v), c in pools[ms[0]].items():
                    total[ms] += c * sum(
                        d for (x, y), d in pools[ms[1]].items() if gf(u, y) != gf(v, x)
                    )
    for ms in shapes:
        need(Q(total[ms], 64) == mom(2, 2, ms), "quat")
    need(mom(2, 1, (2,)) == 6 and mom(3, 1, (2,)) == 24, "quat")
    return tuple(total[m] for m in shapes)


def probe():
    split()
    quat()


CHANGES = (
    ("h, u)) == v", "u, h)) == v", "split"),
    ("3 if s == 1 else 1", "2 if s == 1 else 1", "split"),
    ("4 if s == -1", "2 if s == -1", "split"),
    ("gf(v, gf(x, x))", "gf(v, x)", "quat"),
    ("| (a & 12)", "| (a & 8)", "quat"),
    ("div(m + 1, 2)", "div(m, 2)", "quat"),
    ("2 * (n - i)", "2 * (n + i)", "quat"),
    ("2 * i * m - div", "2 * i * m + div", "quat"),
    ("if gf(u, y) != gf(v, x)", "if gf(u, y) == gf(v, x)", "quat"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["probe"]:
        try:
            probe()
        except ValueError as exc:
            print("REJECT", exc)
            return 23
        return 0
    need(not sys.argv[1:], "args")
    probe()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    core, sep, tail = src.partition("CHANGES = (")
    need(bool(sep), "source")
    with tempfile.TemporaryDirectory() as td:
        for old, new, why in CHANGES:
            need(core.count(old) == 1, old)
            path = pathlib.Path(td).joinpath("changed.py")
            path.write_bytes((core.replace(old, new) + sep + tail).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            cp = subprocess.run([sys.executable] + flags + [str(path), "probe"], capture_output=True)
            want = ("REJECT " + why + chr(10)).encode("ascii")
            need((cp.returncode, cp.stdout, cp.stderr) == (23, want, b""), old)
    print("WOOD_OP316_HAAR_PASS quaternion=", quat(), " mutations=", len(CHANGES), sep="")
    return 0


if __name__ == "__main__":
    sys.exit(main())
