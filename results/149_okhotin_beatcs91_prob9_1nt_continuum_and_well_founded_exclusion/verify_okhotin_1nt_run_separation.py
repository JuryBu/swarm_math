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


def blocks(n, k):
    return "".join(chr(97 + i) * n for i in range(k))


def b_runs(word):
    lens = []
    cur = 0
    for ch in word + "#":
        if ch == "b":
            cur += 1
        elif cur:
            lens.append(cur)
            cur = 0
    return lens


def atom_match(word, pattern, lang):
    ends = {0}
    for ch in pattern:
        opts = lang if ch == "S" else (ch,)
        ends = {i + len(t) for i in ends for t in opts if word.startswith(t, i)}
    return len(word) in ends


def expand_atom(pattern, lang):
    words = {""}
    for ch in pattern:
        words = {a + b for a in words for b in (lang if ch == "S" else (ch,))}
    return words


def run_suite():
    need(b_runs("bbbabbcbb") == [3, 2, 2], "maximal b runs")
    need(blocks(2, 4) == "aabbccdd", "four blocks")
    need(atom_match("abc", "SS", ("", "abc")) is True, "epsilon")
    need(atom_match("abbc", "aSc", ("", "b", "bb")) is True, "endpoints")
    for k, ep in product((3, 4), (0, 1)):
        full = {blocks(i, k) for i in range(ep, 5)}
        keep = {blocks(i, k) for i in (0, 1, 3) if i >= ep}
        for pat in ("", "b", "S", "SS", "bS", "Sa", "SbS", "aSS", "SSb"):
            old = expand_atom(pat, full)
            new = expand_atom(pat, keep)
            sample = old | new | {"bb", "abbca", "bbba", "bbaabbcc", "aaabbbbccc", "bc"}
            for word in sample:
                has_bad = any(n in (2, 4) for n in b_runs(word))
                need(atom_match(word, pat, keep) == (word in new), "parser eq")
                need((word in new) == (word in old and not has_bad), "run separation")
    need(atom_match("abc", "abc", set()) is True, "short literal survives")
    need(atom_match("abc", "S", set()) is False, "empty S rejects")


MUTANTS = (
    ("chr(97 + i)", "chr(98 + i)"),
    ('word + "#"', 'word'),
    ('ch == "b"', 'ch == "a"'),
    ("i + len(t)", "i + len(t) + 1"),
    ("len(word) in ends", "0 in ends"),
    ("n in (2, 4)", "n in (2,)"),
    ("not has_bad", "has_bad"),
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
    print("OKHOTIN_1NT_VERIFIED mutants=" + str(len(MUTANTS)))


if __name__ == "__main__":
    main()
