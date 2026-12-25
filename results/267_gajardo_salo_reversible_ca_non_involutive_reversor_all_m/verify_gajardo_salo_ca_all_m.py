"""Independent exact verifier for Gajardo-Salo 2612.11063v1 all-m non-involutive reversing CA."""
import itertools as it
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def rot(c, delta, m=3):
    return 1 + (c - 1 + delta) % m if c else 0


def move(c, rev=False, m=3):
    n = len(c)
    if rev:
        return tuple(
            (rot(c[(i + 1) % n][0], 1 + (c[i][1] > 0), m),
             rot(c[i - 1][1], -1 - (c[(i + 1) % n][0] > 0), m))
            for i in range(n)
        )
    return tuple(
        (rot(c[i - 1][0], -1 - (c[i][1] > 0), m),
         rot(c[(i + 1) % n][1], 1 + (c[(i + 1) % n][0] > 0), m))
        for i in range(n)
    )


def swap(c):
    n = len(c)
    return tuple((b, c[(i + 1) % n][0]) for i, (_, b) in enumerate(c))


def check_core():
    for n in (1, 2, 3):
        cells = tuple(it.product(range(4), repeat=2))
        for c in it.product(cells, repeat=n):
            require(move(move(c), True) == c, "invertibility")
            require(swap(move(c)) == move(swap(c), True), "conjugation")
            require(swap(swap(c)) == c[1:] + c[:1], "shift_square")
    for m in range(3, 8):
        sol = []
        for u0, u1, v0, v1 in it.product(range(m + 1), repeat=4):
            u, v = (u0, u1), (v0, v1)
            if not any(u) or not any(v):
                continue
            good = True
            for j in range(2):
                if u[j] and (v[j] % m != 0 or v[1 - j] % m != 1):
                    good = False
                if v[j] and (u[j] % m != 0 or u[1 - j] % m != 1):
                    good = False
            if good:
                sol.append(u + v)
        require(set(sol) == {(1, 0, 0, 1), (0, 1, 1, 0)}, "parity_solutions")
    ring_n = 67
    u_pkt = {9: 1, 10: 2, 13: 3}
    v_pkt = {26: 2, 29: 3, 30: 1}
    for m in (3, 5):
        for rev in (False, True):
            a_map, b_map = (v_pkt, u_pkt) if rev else (u_pkt, v_pkt)
            ring = tuple((a_map.get(i, 0), b_map.get(i, 0)) for i in range(ring_n))
            for _ in range(21):
                ring = move(ring, rev, m)
            for i, col in u_pkt.items():
                extra = sum((j - i) % 2 == (0 if rev else 1) for j in v_pkt)
                require(ring[i + 21][1 if rev else 0] == rot(col, -21 - extra, m), "u_scatter")
            for j, col in v_pkt.items():
                extra = sum((j - i) % 2 == (1 if rev else 0) for i in u_pkt)
                require(ring[j - 21][0 if rev else 1] == rot(col, 21 + extra, m), "v_scatter")
    return (3, 7, ring_n)


MUTANTS = [
    ("rot(c[i - 1][0], -1 - (c[i][1] > 0), m)", "rot(c[i - 1][0], -1 + (c[i][1] > 0), m)"),
    ("v[1 - j] % m != 1", "v[1 - j] % m != 2"),
    ("swap(swap(c)) == c[1:] + c[:1]", "swap(swap(c)) == c"),
    ("extra = sum((j - i) % 2 == (0 if rev else 1) for j in v_pkt)",
     "extra = sum((j - i) % 2 == (1 if rev else 0) for j in v_pkt)"),
    ("u[j] % m != 0", "u[j] % m != 1"),
    ("tuple((b, c[(i + 1) % n][0])", "tuple((b, c[i][0])"),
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
    print("Gajardo-Salo CA all m>=3 OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
