"""Exact finite checks for the reset, fork, and transport relation."""
import itertools
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

INF = None
R = ("reset", 0)
B = ("fork", 0)
P = ("right", 0)
M = ("left", 0)


class Rejected(Exception):
    pass


def need(test):
    if not test:
        raise Rejected


def reset(x):
    return ("reset", x)  # @reset


def shift(x, delta):
    if x is INF:
        return INF  # @fixed
    return x + delta  # @direction


def transition(state, letter):
    kind, param = letter
    if kind == "reset":
        return frozenset((param,))  # @collapse
    if kind == "fork":
        return frozenset((INF, 0))  # @birth
    if kind == "right":
        delta = 1  # @right
    else:
        delta = -1  # @left
    return frozenset(shift(x, delta) for x in state)


def history(x, word):
    result = [frozenset((x,))]  # @initial
    for letter in word:
        result.append(transition(result[-1], letter))  # @advance
    return result


def reference(x, word):
    state = {x}
    for kind, value in word:
        if kind == "fork":
            state = {0, None}
        elif kind == "reset":
            state = {value}
        else:
            step = {"right": 1, "left": -1}[kind]
            state = {None if p is None else p + step for p in state}
    return state


def signature(state):
    return frozenset(int(x == 0) for x in state)  # @center


def hull(t):
    return set(range(2 - t, t - 1))  # @hull


def extreme(t):
    return t - 1  # @speed


def gap_needed(q):
    return q + 1  # @gap


def next_start(s, length, gap):
    return s + length + gap  # @time


def observed_width(length, q):
    return length + q  # @pad


def pad_end(start, length, q):
    return start + observed_width(length, q)  # @end


def before(start):
    return start - 1  # @before


def cylinder(word, j, q):
    return word[j:j + q]  # @window


def glue(blocks, gaps, q):
    starts = [0]
    for (_, _, length), gap in zip(blocks, gaps):
        starts.append(next_start(starts[-1], length, gap))
    size = pad_end(starts[-1], blocks[-1][2], q)
    letters = [P] * size
    for i, (s, (x, word, length)) in enumerate(zip(starts, blocks)):
        if i:
            letters[before(s)] = reset(x)  # @program
        end = pad_end(s, length, q)
        letters[s:end] = word[:observed_width(length, q)]  # @copy
    return starts, letters


def source(K):
    return [B] + [P] * (K - 1) + [M] * (K - 1)  # @target


def drag(state, K):
    for _ in range(K - 1):  # @return
        state = transition(state, M)
    return state


def gap_alphabet():
    return (B, P, M, reset(None), reset(-3), reset(0), reset(5))  # @alphabet


def propagate(states, choices):
    return {transition(state, a) for state in states for a in choices}  # @extend


def indices(states):
    return {x for state in states if len(state) == 2 for x in state if x is not None}  # @pairs


def final_time(K):
    return 2 * K - 1  # @final


def after_drag(K):
    return set(range(3 - 2 * K, 0))  # @last


def anchor(K):
    return frozenset((None, K - 1))  # @anchor


def checked():
    need(reset(5) == ("reset", 5))
    need(shift(None, 1) is None and shift(3, -1) == 2)
    need(gap_alphabet() == (B, P, M, ("reset", None), ("reset", -3), R, ("reset", 5)))
    words = 0
    for x in (None, -2, 0, 7):
        for length in range(5):
            for word in itertools.product(gap_alphabet(), repeat=length):
                trace = history(x, word)
                need(trace[0] == {x} and trace[-1] == reference(x, word))
                words += 1

    glued = 0
    letters = (B, M, reset(-2), P, reset(None), reset(3), R)
    for q in range(1, 5):
        need(gap_needed(q) == q + 1 and pad_end(3, 2, q) == 5 + q)
        for lengths in itertools.product(range(4), repeat=3):
            for extra in ((0, 0), (1, 2), (2, 1)):
                gaps = tuple(q + 1 + v for v in extra)
                expect = [0, lengths[0] + gaps[0], sum(lengths[:2]) + sum(gaps)]
                blocks = []
                for i, (length, x) in enumerate(zip(lengths, (None, 5, -3))):
                    w = [letters[(j + i + length) % len(letters)] for j in range(length + q)]
                    blocks.append((x, w, length))
                starts, word = glue(blocks, gaps, q)
                need(starts == expect and len(word) == expect[-1] + lengths[-1] + q)
                trace = history(None, word)
                for i, (x, w, length) in enumerate(blocks):
                    s = starts[i]
                    if i:
                        need(word[s - 1] == ("reset", x))
                    for j in range(length + 1):
                        need(cylinder(word, s + j, q) == w[j:j + q])
                        need(trace[s + j] == reference(x, w[:j]))
                glued += 1

    need(signature({0}) == {1} and signature({None, 0}) == {0, 1} and signature({-1}) == {0})
    states = {frozenset((x,)) for x in (None, -7, 0, 8)}
    for K in range(2, 33):
        states = propagate(states, gap_alphabet())
        need(indices(states) == hull(K) == set(range(-(K - 2), K - 1)))
        path = source(K)
        target = history(42, path)
        need(len(path) == final_time(K) == 2 * K - 1)
        need(target[K] == anchor(K) == {None, K - 1} and extreme(K) == K - 1)
        need(target[-1] == {None, 0})
        ends = {drag(st, K) for st in states}
        need(indices(ends) == after_drag(K) == set(range(-2 * K + 3, 0)))
        need(all(signature(st) != {0, 1} for st in ends))
    return words, glued


CHANGES = {
    "reset": ('"reset", x', '"reset", 0'),
    "fixed": ("return INF", "return 0"),
    "direction": ("x + delta", "x - delta"),
    "collapse": ("((param,))", "((0,))"),
    "birth": ("(INF, 0)", "(INF, 1)"),
    "right": ("= 1", "= 2"),
    "left": ("= -1", "= 1"),
    "initial": ("((x,))", "((0,))"),
    "advance": ("result[-1]", "result[0]"),
    "center": ("x == 0", "x == 1"),
    "hull": ("2 - t", "1 - t"),
    "speed": ("t - 1", "t"),
    "gap": ("q + 1", "q"),
    "time": ("length + gap", "length + gap + 1"),
    "pad": ("length + q", "length + q - 1"),
    "end": ("start + observed", "start + 1 + observed"),
    "before": ("start - 1", "start"),
    "window": ("j:j + q", "j:j + q - 1"),
    "program": ("reset(x)", "reset(0)"),
    "copy": ("word[:observed_width(length, q)]", "word[:observed_width(length, q)][::-1]"),
    "target": ("[B] + [P]", "[R] + [P]"),
    "return": ("range(K - 1)", "range(K - 2)"),
    "alphabet": ("reset(5)", "reset(4)"),
    "extend": ("for a in choices", "for a in choices[1:]"),
    "pairs": ("== 2", "== 3"),
    "final": ("2 * K - 1", "2 * K"),
    "last": ("3 - 2 * K", "2 - 2 * K"),
    "anchor": ("K - 1", "K"),
}
EXTRA = (
    ("birth", "(INF, 0)", "(0,)"),
    ("hull", "t - 1", "t"),
    ("time", "length + gap", "gap"),
    ("target", "[M] * (K - 1)", "[P] * (K - 1)"),
    ("extend", "for a in choices", "for a in choices[:1]"),
    ("anchor", "None, K - 1", "0, K - 1"),
)


def mutate():
    with open(__file__, "rb") as f:
        original = f.read().decode("ascii")
    changes = [(tag, a, b) for tag, (a, b) in CHANGES.items()] + list(EXTRA)
    seen = set()
    with tempfile.TemporaryDirectory() as directory:
        path = os.path.join(directory, "model.py")
        for tag, a, b in changes:
            lines = original.splitlines(True)
            matched = [i for i, s in enumerate(lines) if s.rstrip().endswith("# @" + tag)]
            need(len(matched) == 1)
            pos = matched[0]
            need(lines[pos].count(a) == 1)
            lines[pos] = lines[pos].replace(a, b)
            changed = "".join(lines).encode("ascii")
            need(changed not in seen)
            seen.add(changed)
            with open(path, "wb") as f:
                f.write(changed)
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [path, "--probe"]
                res = subprocess.run(cmd, capture_output=True, check=False)
                if (res.returncode, res.stdout, res.stderr) != (23, b"REJECT\n", b""):
                    sys.exit("mutation not rejected cleanly: " + tag)
    return len(seen)


def main():
    try:
        words, glued = checked()
    except Rejected:
        print("REJECT")
        return 23
    if sys.argv[1:] == ["--probe"]:
        print("ACCEPT")
    elif sys.argv[1:] == ["--mutate"]:
        print("distinct physical mutants killed in both interpreter modes:", mutate())
    elif not sys.argv[1:]:
        print("fiber words:", words)
        print("three-block schedules:", glued)
        print("obstruction gaps: 2 through 32")
    else:
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
