"""Standalone finite cross-check. Universal-in-n certificates are the Lean theorems."""
import ast
import functools
import itertools
import os
import subprocess
import tarfile
import pathlib
import sys
import tempfile


class CheckError(Exception):
    pass


# BEGIN SEMANTIC ENGINES
@functools.lru_cache(maxsize=None)
def peak(own, keep, remaining):
    if remaining == 0:
        return 0
    first = own & -own
    allowed = remaining if not first else remaining & (2 * first - 1)
    weight = bin(remaining).count("1")
    best = -weight * weight - 1
    while allowed:
        g = allowed & -allowed
        sign = int(bool(g & keep)) - int(bool(g & own))
        value = weight * sign + peak(own & ~g, keep & ~g, remaining & ~g)
        best = max(best, value)
        allowed ^= g
    return best


@functools.lru_cache(maxsize=None)
def worst(own, target, m):
    cuts = target
    values = []
    while cuts:
        deleted = cuts & -cuts
        values.append(peak(own, target ^ deleted, (1 << m) - 1))
        cuts ^= deleted
    return max(values) if values else 0


def semantic(w, n):
    masks = [0] * n
    for t, a in enumerate(w):
        masks[a] |= 1 << t
    return all(worst(masks[i], masks[j], len(w)) <= 0
               for i in range(n) for j in range(n) if i != j)


def family(w, n):
    if len(set(w[:n])) != n:
        return False
    if len(w) == 2 * n - 1:
        return w[n:] == w[1:n][::-1]
    if len(w) == 2 * n and len(set(w[n:])) == n:
        return all(w.index(a) <= k + 1 for k, a in enumerate(w[n:][::-1]))
    return False


def draft(w, profile):
    remaining = list(range(len(w)))
    picks = []
    for owner in w:
        best = max(remaining, key=profile[owner].__getitem__)
        picks.append(best)
        remaining.remove(best)
    return tuple(picks)


def fair(w, profile, picks):
    for i, scores in enumerate(profile):
        own = sum(scores[g] for a, g in zip(w, picks) if a == i)
        for j in range(len(profile)):
            other = [scores[g] for a, g in zip(w, picks) if a == j]
            if i != j and other and sum(other) - min(other) > own:
                return False
    return True
# END SEMANTIC ENGINES


def check(ok, message):
    if not ok:
        raise CheckError(message)


def probes(e):
    # Enumerate ranking permutations independently, not by the DP recurrence.
    m = 4
    for own in range(1 << m):
        for target in range(1 << m):
            if target & own:
                continue
            opt = None
            drop = None
            for r in itertools.permutations(range(1, m + 1)):
                if any(r[p] < r[q] for p in range(m) if own & (1 << p)
                       for q in range(p + 1, m)):
                    continue
                left = sum(r[p] for p in range(m) if own & (1 << p))
                right = [r[q] for q in range(m) if target & (1 << q)]
                v = sum(right) - left
                d = v - min(right) if right else 0
                opt = v if opt is None else max(opt, v)
                drop = d if drop is None else max(drop, d)
            check(e["peak"](own, target, 15) == opt, "signed optimum")
            check(e["worst"](own, target, 4) == drop, "all deletions")
    # A second implementation removes the first in an explicit preference order;
    # use all 2-agent 3-good profiles and compare to deletion of EACH physical item.
    for w in itertools.product(range(2), repeat=3):
        universal = True
        ranks = list(itertools.permutations(range(1, 4)))
        for profile in itertools.product(ranks, repeat=2):
            inventory = set(range(3))
            picks = []
            for owner in w:
                for v in (3, 2, 1):
                    g = profile[owner].index(v)
                    if g in inventory:
                        picks.append(g)
                        inventory.remove(g)
                        break
            bundles = [[g for k, g in enumerate(picks) if w[k] == i] for i in range(2)]
            ok = all(sum(profile[i][g] for g in bundles[j] if g != removed)
                     <= sum(profile[i][g] for g in bundles[i])
                     for i, j in ((0, 1), (1, 0)) for removed in bundles[j])
            check(e["draft"](w, profile) == tuple(picks), "physical picks")
            check(e["fair"](w, profile, picks) == ok, "physical EFX")
            universal = universal and ok
        check(e["semantic"](w, 2) == universal, "profile quantifier")
    check(not e["semantic"]((0, 0, 1, 1), 3), "empty observer")
    check(e["semantic"]((0, 1, 0, 1), 2), "zero defect accepted")
    check(e["semantic"]((0, 1, 2), 3), "singleton equality")
    check(e["family"]((2, 0, 1, 1, 0), 3), "odd order")
    check(not e["family"]((2, 0, 1, 0, 1), 3), "non-odd order")
    check(e["family"]((1, 0, 2, 2, 1, 0), 3), "tight even bound")
    check(not e["family"]((1, 2, 0, 2, 1, 0), 3), "violated even bound")
    check(not e["family"]((1, 1, 2, 2, 1, 0), 3), "nonpermutation")


MUTANTS = {
    'peak': [
        ('2 * fi' 'rst - 1', '2 * remaining - 1'),
        ('max(best' ', value)', 'min(best, value)'),
    ],
    'worst': [
        ('target ^' ' deleted', 'target'),
        ('return ma' 'x(values)', 'return min(values)'),
    ],
    'semantic': [
        ('masks[j], l' 'en(w)) <= 0', 'masks[j], len(w)) < 0'),
        ('if i ' '!= j)', 'if i != j and masks[i])'),
    ],
    'family': [
        ('w[1:n]' '[::-1]', 'w[1:n]'),
        ('w.index(a' ') <= k + 1', 'w.index(a) <= k'),
    ],
    'draft': [
        ('best = max' '(remaining', 'best = min(remaining'),
        ('picks.app' 'end(best)', 'picks.insert(0, best)'),
    ],
    'fair': [
        ('sum(other) ' '- min(other)', 'sum(other) - max(other)'),
        ('if a ' '== i)', 'if a != i)'),
    ],
}


def mutate():
    source = pathlib.Path(__file__).read_text(encoding="utf-8")
    entire = source
    source = source.split("# BEGIN SEMANTIC ENGINES", 1)[1].split("# END SEMANTIC ENGINES", 1)[0]
    tree = ast.parse(source)
    names = {node.name: node for node in tree.body if isinstance(node, ast.FunctionDef)}
    check(set(names) == set(MUTANTS), "engine coverage")
    killed = 0
    for name, variants in MUTANTS.items():
        check(len(set(variants)) >= 2, "distinct mutants")
        piece = ast.get_source_segment(source, names[name])
        for before, after in variants:
            check(entire.count(before) == 1 and piece.count(before) == 1, "mutation owner " + name)
            with tempfile.TemporaryDirectory() as td:
                candidate = pathlib.Path(td).joinpath("Candidate.py")
                candidate.write_bytes(entire.replace(before, after).encode("utf-8"))
                scope = {"__name__": "semantic_mutant", "__file__": str(candidate)}
                exec(compile(candidate.read_bytes(), str(candidate), "exec"), scope)
            try:
                probes(scope)
            except CheckError:
                killed += 1
            else:
                raise CheckError("survived " + name + ": " + before)
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    probes(globals())
    kills = mutate()
    check(kills == 12, "all engine mutations")
    print("Independent Borda/EFX verifier; kernel theorems cover all n >= 3.")
    for n, m, expected in ((3, 5, 6), (3, 6, 24), (4, 7, 24), (4, 8, 192)):
        actual = set()
        predicted = set()
        for w in itertools.product(range(n), repeat=m):
            if semantic(w, n):
                actual.add(w)
            if family(w, n):
                predicted.add(w)
        check(actual == predicted and len(actual) == expected, "census")
        print("n=%d m=%d words=%d accepted=%d bidirectional_difference=0" %
              (n, m, n ** m, len(actual)))
    print("engines=6/6 CheckError_mutants=12/12")
    if sys.argv[1:] == ["--finite-only"]:
        print("FINITE_SEMANTIC_CHECKS_PASSED")
        return
    check(not sys.argv[1:], "usage: no arguments (all gates), or --finite-only")
    here = pathlib.Path(__file__).resolve().parent
    with tempfile.TemporaryDirectory() as td:
        if here.name == "tools" and (here.joinpath("Gates.py")).is_file():
            root = here.parent
        elif (here.joinpath("EFXMaximalDrafts").joinpath("tools").joinpath("Gates.py")).is_file():
            root = here.joinpath("EFXMaximalDrafts")
        else:
            root = pathlib.Path(td).joinpath("EFXMaximalDrafts")
            archive = here.joinpath("EFXMaximalDrafts_Lean4.tar.gz")
            check(archive.is_file(), "place the package archive beside the external verifier")
            seen = set()
            with tarfile.open(str(archive), "r:gz") as tf:
                for member in tf:
                    parts = member.name.split("/")
                    check(parts[0] == "EFXMaximalDrafts" and len(parts) > 1 and
                          all(part not in ("", ".", "..") and ":" not in part and
                              chr(92) not in part for part in parts), "invalid member")
                    check(member.isfile() and member.name not in seen and member.size <= 1000000
                          and len(seen) < 64, "invalid member data")
                    seen.add(member.name)
                    target = pathlib.Path(td).joinpath(*parts)
                    target.parent.mkdir(parents=True, exist_ok=True)
                    target.write_bytes(tf.extractfile(member).read())
        check((root.joinpath("tools").joinpath("Verify.py")).read_bytes() == pathlib.Path(__file__).read_bytes(),
              "external verifier must match its packaged copy")
        flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
        result = subprocess.run([sys.executable] + flags + [str(root.joinpath("tools").joinpath("Gates.py"))],
                                cwd=str(root), capture_output=True, env=os.environ.copy())
        check(result.returncode == 0 and not result.stderr,
              "kernel gates failed: " + (result.stdout + result.stderr).decode("utf-8", "replace"))
        print(result.stdout.decode("utf-8"), end="")
    print("EFX_MAXIMAL_DRAFTS_VERIFIED")


if __name__ == "__main__":
    main()
