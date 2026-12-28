import hashlib
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path


sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class CheckError(Exception):
    pass


def need(ok):
    if not ok:
        raise CheckError("invariant")


def bits(group):
    return [i for i in range(4) if group & (1 << i)]  # @01


def contains(p, q):
    return (p & q) == q  # @02


def models(x, family):
    return any(contains(x, q) for q in bits(family))  # @03


def free(a, b):
    return all(models(p, b) for p in bits(a))  # @04


def contextual(p, a):
    out = 0
    for q in bits(a):
        out |= 1 << (p | q)  # @05
    return out


def saturate(p, u, v, b):
    if models(p, b):  # @06
        return set()  # @07
    if not models(p, u) or models(p, v):  # @08
        return {p}  # @09
    ans = set()
    for q in bits(v):  # @10
        nxt = p | q  # @11
        need(nxt != p)
        ans.update(saturate(nxt, u, v, b))
    return ans


def truth_tests():
    count = 0
    for a, b in itertools.product(range(16), repeat=2):
        signed = []
        for x in range(4):
            def actual(family):
                return any(family >> t & 1 and (t | x) == x for t in range(4))
            need(models(x, a) == actual(a))
            need(models(x, b) == actual(b))
            signed.append(not actual(a) or actual(b))
            need(models(x, contextual(1, a)) == (bool(x & 1) and actual(a)))
            count += 1
        need(free(a, b) == all(signed))
    need(bits(0) == [] and bits(1) == [0])
    need(all(models(x, 1) and not models(x, 0) for x in range(4)))
    return count


def search_tests():
    count = 0
    for u, v, b, p in itertools.product(range(16), range(16), range(16), range(4)):
        ends = saturate(p, u, v, b)
        pts = {x for x in range(4) if contains(x, p) and not models(x, b)
               and (not models(x, u) or models(x, v))}
        cover = {x for x in pts if any(contains(x, r) for r in ends)}
        need(ends <= pts and pts == cover)
        count += 1
    return count


def state_slot(p, base, neg, f, r, tagged):
    for m in reversed(neg):  # @12
        if r % 2 == 1:  # @13
            s = r // 2  # @14
            if s < len(f) and f[s] == m:  # @15
                return p  # @16
            return None if tagged else base[0]  # @17
        r //= 2  # @18
    return base[r % len(base)] if base else None  # @19


def cut_test():
    hits = 0
    f = (4, 0, 6, 1)
    base = (1, 2, 3)
    for p, history, r, tagged in itertools.product(range(4), range(32), range(64), (False, True)):
        neg = [n for n in range(5) if history >> n & 1]
        actual = [base[k % 3] for k in range(64)]
        for n in neg:
            old = actual
            actual = []
            for k in range(32):
                actual.append(old[k])
                real = k < len(f) and f[k] == n
                actual.append(p if real else (None if tagged else 1))
        need(state_slot(p, base, neg, f, r, tagged) == actual[r])
        hits += 1
    need(state_slot(0, (), (4,), f, 1, True) == 0)
    need(state_slot(0, (), (4,), f, 0, True) is None)
    return hits


def bad_past(hist, f, stage):
    for s in range(min(stage, len(f))):  # @20
        if f[s] < len(hist) and hist[f[s]] < 0:  # @21
            return True  # @22
    return False  # @23


def expand(hist, f):
    n = len(hist)  # @24
    if bad_past(hist, f, n):  # @25
        return []  # @26
    out = [hist + (-1,)]  # @27
    for s, val in enumerate(f):
        if val == n:  # @28
            out.append(hist + (s,))  # @29
    return out


def frontier(f, height):
    states = [()]  # @30
    for n in range(height):  # @31
        states = [child for h in states for child in expand(h, f)]  # @32
    return states


def history_tests():
    checked = 0
    for length in range(1, 5):
        for f in itertools.permutations(range(5), length):
            for n in range(6):
                got = frontier(f, n)
                expected = set()
                for mask in range(1 << n):
                    h = []
                    for k in range(n):
                        if any(0 <= f[j] < k and h[f[j]] == -1 for j in range(min(k, length))):
                            break
                        if mask >> k & 1:
                            if k not in f:
                                break
                            h.append(f.index(k))
                        else:
                            h.append(-1)
                    if len(h) == n:
                        expected.add(tuple(h))
                need(sorted(expected) == sorted(got))
                for h in got:
                    for t in range(6):
                        want = any(i < n and h[i] == -1 for i in f[:t])
                        need(bad_past(h, f, t) == want)
                live = [h for h in got if not bad_past(h, f, length)]
                correct = tuple(f.index(k) if k in f else -1 for k in range(n))
                need(live == [correct])
                checked += len(got)
    return checked


def run():
    counts = (truth_tests(), cut_test(), history_tests(), search_tests())
    print("truth=%d cut_slots=%d histories=%d fair_states=%d" % counts)


REPL = (
    "return [i for i in range(3) if group & (1 << i)]",
    "return (p & q) == p",
    "return all(contains(x, q) for q in bits(family))",
    "return any(models(p, b) for p in bits(a))",
    "out |= 1 << (p & q)",
    "if not models(p, b):",
    "return {p}",
    "if not models(p, u) and models(p, v):",
    "return set()",
    "for q in bits(u):",
    "nxt = p & q",
    "for m in neg:",
    "if r % 2 == 0:",
    "s = r",
    "if s < len(f) and f[s] != m:",
    "return 3",
    "return None if not tagged else base[0]",
    "r //= 3",
    "return base[0] if base else None",
    "for s in range(min(stage + 1, len(f))):",
    "if f[s] < len(hist) and hist[f[s]] >= 0:",
    "return False",
    "return True",
    "n = len(hist) + 1",
    "if not bad_past(hist, f, n):",
    "return [hist]",
    "out = [hist + (0,)]",
    "if val != n:",
    "out.append(hist + (s + 1,))",
    "states = [(0,)]",
    "for n in range(height + 1):",
    "states = [child for h in states for child in expand(h, f)[:1]]",
)


def child(path, opt):
    argv = [sys.executable, "-B", "-S"] + (["-O"] if opt else []) + [str(path)]
    return subprocess.run(argv, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)


def mutations():
    original = Path(__file__).read_bytes()
    rows = original.decode("ascii").splitlines(True)
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("candidate.py")
        path.write_bytes(original)
        good0, good1 = [child(path, opt) for opt in (False, True)]
        need(good0.returncode == good1.returncode == 0 and good0.stdout == good1.stdout)
        need(good0.stderr == good1.stderr == b"")
        verified = 0
        for number, new in enumerate(REPL, 1):
            tag = "  # @%02d\n" % number
            match = [i for i, line in enumerate(rows) if line.endswith(tag)]
            need(len(match) == 1)
            i = match[0]
            changed = list(rows)
            row = rows[i]
            changed[i] = row[:len(row) - len(row.lstrip())] + new + tag
            need(changed[i] != row)
            path.write_bytes("".join(changed).encode("ascii"))
            for opt in (False, True):
                bad = child(path, opt)
                if (bad.returncode, bad.stdout, bad.stderr) != (2, b"REJECT\n", b""):
                    raise RuntimeError("mutation %d did not reject" % number)
            verified += 1
        print("mutants=%d rejected=%d replay_sha256=%s" %
              (verified, 2 * verified, hashlib.sha256(good0.stdout).hexdigest()))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutations"]:
            mutations()
        elif not sys.argv[1:]:
            run()
        else:
            raise CheckError("argument")
    except (CheckError, IndexError, RecursionError):
        print("REJECT")
        sys.exit(2)
