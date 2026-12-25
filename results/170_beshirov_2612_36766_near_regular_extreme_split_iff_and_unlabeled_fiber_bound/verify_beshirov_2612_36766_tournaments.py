import itertools as it
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory


def need(flag):
    if not flag:
        raise ValueError("mathematical check")


def cyc6():
    return {(u, v) for u in range(6) for v in range(6) if (v - u) % 7 in (1, 2, 3)}


def seed16():
    five = range(5)
    six = range(5, 11)
    low = range(11, 16)
    edges = {(u, v) for block in (five, low) for u in block for v in block if (v - u) % 5 in (1, 2)}
    edges |= {(u + 5, v + 5) for u, v in cyc6()}
    edges |= set(it.product(five, six))
    edges |= set(it.product(low, five))
    edges |= set(it.product(six, low))
    return edges


def degrees(n, edges):
    return [sum(u == j for u, v in edges) for j in range(n)]


def verify_all():
    for k in range(3, 9):
        bad = [(a, b) for a in range(1, k + 1) for b in range(k) if a - b >= 2
               and 2 * b >= a + 1 and b >= 2 * a - k + 1]
        need(bad == ([(5, 3)] if k == 8 else []))
    edges = seed16()
    want = [8] * 8 + [7] * 8
    need(degrees(16, edges) == want)
    need(len(edges) == 120 and all((v, u) not in edges for u, v in edges))
    need({v for u, v in edges if u < 5 and v >= 8} == {8, 9, 10})
    ext = edges | {(16 + u, 16 + v) for u, v in cyc6()}
    for old in range(16):
        for new in range(6):
            if (old < 8) == (new < 3):
                ext.add((old, new + 16))
            else:
                ext.add((new + 16, old))
    need(degrees(22, ext) == [d + 3 for d in want] + [11] * 3 + [10] * 3)
    need(not any((u, v) in ext for u in range(5) for v in range(19, 22)))
    npar = 0
    for leftover in range(3):
        for perm in it.permutations(range(3, 6)):
            matching = {(i, perm[i]) for i in range(3) if i != leftover}
            if not matching <= cyc6():
                continue
            arcs = sorted(cyc6() - matching)
            e = (perm[leftover], leftover)
            npar += int(e in arcs)
            arcs.append(e)
            temp = list(enumerate(arcs))
            stack = [(0, -1)]
            back = []
            while stack:
                v = stack[-1][0]
                for index, (j, (s, t)) in enumerate(temp):
                    if s == v:
                        temp.pop(index)
                        stack.append((t, j))
                        break
                else:
                    back.append(stack.pop())
            ids = [j for v, j in reversed(back) if j >= 0]
            need(len(ids) == 14 and set(ids) == set(range(14)))
            cut = ids.index(13)
            trail = ids[cut + 1:] + ids[:cut]
            need(len(trail) == 13 and arcs[trail[0]][0] == leftover)
            need(all(arcs[i][1] == arcs[j][0] for i, j in zip(trail, trail[1:])))
            need(arcs[trail[-1]][1] == perm[leftover])
    need(npar > 0)


# mutation catalogue
def mutations():
    return [
        ("a - b >= 2", "a - b >= 1"),
        ("2 * b >= a + 1", "2 * b >= a + 2"),
        ("2 * a - k + 1", "2 * a - k + 2"),
        ("% 7 in (1, 2, 3)", "% 7 in (1, 2, 4)"),
        ("product(low, five)", "product(five, low)"),
        ("product(six, low)", "product(low, six)"),
        ("(old < 8) == (new < 3)", "(old < 8) != (new < 3)"),
        ("arcs.append(e)", "arcs.append((e[1], e[0]))"),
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
    print("BESHIROV_2612_36766_VERIFIED MUTANTS_KILLED=" + str(len(jobs)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
