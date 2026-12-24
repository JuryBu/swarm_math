#!/usr/bin/env python3
"""Independent exact Cayley/dipole checks. Python 3.9+, stdlib, ASCII.
python -B -S verify_q61_audit.py [--sources INBOX] [--mutations]
No inputs needed for the mathematical finite tests. No network, no asserts.
"""
import argparse
import hashlib
import itertools
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile

class CheckError(Exception):
    pass

# BEGIN PRODUCTION: transforms only. See independent oracles below.
def matching(n, words):
    row = list(range(n))
    for token in words.split():
        u, v = map(int, token)
        row[u] = v
        row[v] = u
    return tuple(row)

def residues(g, colors):
    todo = set(range(len(g[0])))
    blocks = []
    while todo:
        first = min(todo)
        seen = {first}
        stack = [first]
        while stack:
            u = stack.pop()
            for c in colors:
                v = g[c][u]
                if v not in seen:
                    stack.append(v)
                    seen.add(v)
        todo.difference_update(seen)
        blocks.append(tuple(sorted(seen)))
    return tuple(blocks)

def compose(f, g):
    # Standard permutation composition, g first.
    return tuple(f[g[v]] for v in range(len(f)))

def group(g):
    identity = tuple(range(len(g[0])))
    found = {identity}
    wave = [identity]
    while wave:
        head = wave.pop()
        for gen in g:
            candidate = compose(gen, head)
            if candidate not in found:
                found.add(candidate)
                wave.append(candidate)
    return found

def insert(g, cuts):
    x = len(g[0])
    y = x + 1
    rows = []
    for c, old in enumerate(g):
        new = list(old) + [y, x]
        if c in cuts:
            u, v = cuts[c]
            if old[u] != v or old[v] != u:
                raise CheckError("nonedge cut")
            new[x], new[y] = u, v
            new[u], new[v] = x, y
        rows.append(tuple(new))
    return tuple(rows)

def cancel(g):
    # Both removed vertices have been placed last; all survivor labels stay fixed.
    x = len(g[0]) - 2
    y = x + 1
    rows = []
    for old in g:
        new = list(old[:x])
        u, v = old[x], old[y]
        if u != y:
            if not (0 <= u < x and 0 <= v < x and u != v):
                raise CheckError("non-old stitch")
            new[u] = v
            new[v] = u
        rows.append(tuple(new))
    return tuple(rows)

def quad_counts(g):
    # Tetra t contributes a quadrilateral whose corners are mixed-edge midpoints.
    # Union only the midpoint pairs identified by the original face gluings.
    n = len(g[0])
    parent = {(t, a, b): (t, a, b) for t in range(n)
              for a in (0, 3) for b in (1, 2)}
    sides = set()
    for t in range(n):
        for c, row in enumerate(g):
            w = row[t]
            sides.add((c, min(t, w), max(t, w)))
            for a in (0, 3):
                for b in (1, 2):
                    if c in (a, b):
                        continue
                    i, j = (t, a, b), (w, a, b)
                    while parent[i] != i:
                        i = parent[i]
                    while parent[j] != j:
                        j = parent[j]
                    parent[i] = j
    return sum(x == y for x, y in parent.items()), len(sides), n

def dmul(m, x, y):
    # Elements s^e r^k. This is a group product, not a permutation on Z/m
    # (the latter would lose faithfulness for m=1 or m=2).
    e, k = x
    d, l = y
    return (e ^ d, ((-k if d else k) + l) % m)

def mapped(p, element):
    e, k = element
    return (e, (k - (1 if e == 0 else 0)) % p)

def tex_index(source):
    # Restricted to the theorem declarations/section syntax in the supplied v1.
    # Not a general TeX interpreter. Ignore %-comments and subsection commands.
    kinds = set()
    entries = {}
    sec = num = 0
    for line_no, raw in enumerate(source.splitlines(), 1):
        line = raw.split("%", 1)[0].strip()
        m = re.match(r"\\newtheorem\{(\w+)\}(\[theorem\])?", line)
        if m and (m[1] == "theorem" or m[2]):
            kinds.add(m[1])
        if re.match(r"\\section\{", line):
            sec += 1
            num = 0
        m = re.match(r"\\begin\{(\w+)\}", line)
        if m and m[1] in kinds:
            num += 1
            entries[(sec, num)] = (m[1], line_no)
    return entries
# END PRODUCTION

RAW = (
    ("01", "01", "01", "01"),
    ("01 23", "01 23", "02 13", "02 13"),
    ("01 23 45", "04 15 23", "02 13 45", "04 13 25"),
    ("01 23 45 67", "04 15 23 67", "02 13 46 57", "07 13 25 46"),
)
CUT = ({2:(0,1), 3:(0,1)}, {1:(0,1), 3:(0,2)}, {2:(4,5), 3:(4,0)})
JRES = (((0,2),(1,3)), ((0,4),(1,2,3,5)), ((0,2,5,7),(1,3),(4,6)))
GS = ((1,1,1,1,1,1),(2,1,1,1,1,2),(2,2,1,1,2,2),(3,2,1,1,2,3))
ORD = (2,4,36,32)
STAB = (1,1,6,4)
TEX = "primary_2612_37195v1_full.tex"
MS = "manuscript_cayley_dipole_q61_v2.md"
DIGEST = {TEX:"b489b7fba02c0c8126cc324f75c59bd848a095332f7e7c252c080c2deb8f89af",
          MS:"2cfe65c7729960b4c0b96b75905709e1bcf0b557fca8a2ebff6b5f236096f6f6"}
REFS = ((2,1,"proposition",178),(2,2,"definition",198),(2,3,"proposition",223),
        (2,4,"proposition",248),(2,7,"proposition",279),(2,8,"definition",308),
        (2,9,"proposition",314),(2,10,"corollary",330),(2,15,"corollary",588),
        (3,1,"lemma",612),(3,3,"lemma",667),(3,4,"corollary",705),
        (3,5,"theorem",719),(3,6,"corollary",753),(6,1,"question",1055))

# Test machinery (not production functions). Every interior mutation is physical
# and localized inside the specified def, never touching its oracle or data.
MUT = {
 "matching":[("row[u] = v","row[u] = u"),("row[v] = u","row[v] = v")],
 "residues":[("for c in colors:","for c in tuple(colors)[:1]:"),
             ("blocks.append(tuple(sorted(seen)))","blocks.append((first,))")],
 "compose":[("f[g[v]]","g[f[v]]"),("range(len(f))","reversed(range(len(f)))")],
 "group":[("for gen in g:","for gen in g[:1]:"),("wave.append(candidate)","pass")],
 "insert":[("new[x], new[y] = u, v","new[x], new[y] = v, u"),
           ("new[u], new[v] = x, y","new[u], new[v] = y, x")],
 "cancel":[("new[u] = v","new[u] = u"),("new[v] = u","new[v] = v")],
 "quad_counts":[("c in (a, b)","c == a"),("sides.add((c,","sides.add((0,")],
 "dmul":[("e ^ d","e & d"),("(-k if d else k)","(k if d else k)")],
 "mapped":[("if e == 0","if e == 1"),("k - (1","k + (1")],
 "tex_index":[("sec += 1","sec += 2"),("num += 1","num += 2")],
 "require":[("if not ok:","if ok:"),("raise CheckError(code)","return None")],
 "tests":[("== (5,1,7,3,4,0,6,2)","== (5,1,7,3,4,0,2,6)"),
          ("(n+2,2*n,n)","(n+1,2*n,n)")],
}

def require(ok, code):
    if not ok:
        raise CheckError(code)

def tests(folder):
    # Public mathematical oracles are domain invariants / expected outputs, not
    # source-integrity checks on the verifier. Mutants may not pass by crashing.
    gs = [tuple(matching(2*i,row) for row in record)
          for i,record in enumerate(RAW,1)]
    comp_test = compose((1,0,2),(0,2,1))
    require(comp_test == (1,2,0), "composition noncommuting witness")
    colors = (0,1,2,3)
    for i,g in enumerate(gs):
        n = 2*i+2
        V = set(range(n))
        for row in g:
            require(len(row) == n and set(row) == V and
                    all(row[t] != t and row[row[t]] == t for t in V), "matching")
        for c in colors:
            keep = tuple(k for k in colors if k != c)
            require(residues(g,keep) == (tuple(range(n)),), "color deletion")
        counts = tuple(len(residues(g,ij)) for ij in itertools.combinations(colors,2))
        require(counts == GS[i] and counts == counts[::-1] and
                sum(counts[:3]) == n//2+2, "Gagliardi counts")
        family = group(g)
        require(len(family) == ORD[i] and {x[0] for x in family} == V and
                all(sum(x[t] == t for x in family) == STAB[i] for t in V),
                "enumerated group/orbit/stabilizers")
        require(counts[2:4] == (1,1) and quad_counts(g) == (n+2,2*n,n),
                "normal splitting surface")
        if i:
            a,b = n-2,n-1
            cuts = CUT[i-1]
            j = tuple(sorted(cuts))
            internal = {c for c in colors if g[c][a] == b}
            require(internal == set(colors)-set(j) and len(internal) == 2,
                    "internal colors")
            blocks = residues(g,j)
            require(blocks == JRES[i-1] and
                    all(not (a in z and b in z) for z in blocks), "proper dipole")
            require(all((g[c][a],g[c][b]) == pair for c,pair in cuts.items()),
                    "oriented cut endpoints")
            require(insert(gs[i-1],cuts) == g, "forward labelled insertion")
            require(cancel(g) == gs[i-1], "backward labelled cancellation")
            for c in internal:
                for d,(u,v) in cuts.items():
                    old = set(residues(gs[i-1],(c,d)))
                    hit = next(z for z in old if u in z)
                    require(v in hit, "cut edge lies on old cycle")
                    new = old-{hit} | {tuple(sorted(hit+(a,b)))}
                    require(new == set(residues(g,(c,d))), "marked cycle +2")
        print("Gamma%d: N=%d order=%d stabilizer=%d quad=(%d,%d,%d)" %
              ((i+1,n,ORD[i],STAB[i])+quad_counts(g)))
    require(compose(gs[3][2],gs[3][3]) == (5,1,7,3,4,0,6,2), "tau2 tau3")
    require(compose(gs[2][0],gs[2][3])[0] == 5, "noncommuting graph colors")
    # All survivor vertices and both colors, testing the stitched and ordinary
    # rows. Removed pair is last in the independent integer labelling below.
    for p in range(1,65):
        m = p+1
        labels = [(e,k) for e in (0,1) for k in range(1,m)]+[(0,0),(1,0)]
        lookup = {v:i for i,v in enumerate(labels)}
        rows = tuple(tuple(lookup[dmul(m,v,(1,j))] for v in labels)
                     for j in (0,1))
        require(rows[0][-2] == len(labels)-1 and
                all(not ({2*p,2*p+1} <= set(z)) for z in residues(rows,(1,))),
                "large dihedral properness")
        post = cancel(rows)
        images = [mapped(p,v) for v in labels[:-2]]
        require(set(images) == set(itertools.product((0,1),range(p))) and
                len(images) == len(set(images)), "F bijection")
        for j in (0,1):
            for t,img in enumerate(images):
                require(images[post[j][t]] == dmul(p,img,(1,j)), "F intertwiner")
        if p == 2:
            require(images == [(0,0),(0,1),(1,1),(1,0)], "p=2 F labels")
    print("F: all survivor endpoints and both colors pass for p=1..64")
    toy = "\\newtheorem{theorem}{T}[section]\n\\newtheorem{remark}[theorem]{R}\n"
    toy += "\\section{x}\n\\begin{remark}\n%\\begin{remark}\n\\begin{theorem}\n"
    toy += "\\section{y}\n\\begin{theorem}\n"
    require(tex_index(toy) == {(1,1):("remark",4),(1,2):("theorem",6),
                               (2,1):("theorem",8)}, "TeX counters fixture")
    if folder:
        raw = {}
        for name, sha in DIGEST.items():
            b = (Path(folder)/name).read_bytes()
            require(hashlib.sha256(b).hexdigest() == sha, "input identity: "+name)
            raw[name] = b.decode("utf-8")
        index = tex_index(raw[TEX])
        for a,b,kind,line in REFS:
            require(index.get((a,b)) == (kind,line), "citation %d.%d" % (a,b))
        lines = raw[TEX].splitlines()
        require(lines[71] == r"\title{Crystallizations Through the Lens of Involutions}"
                and lines[74] ==
                r"\author{Anshu Agarwal$^{1}$, Nafaa Chbili$^2$, and Raju Kumar Gupta$^{3,*}$}",
                "bibliography")
        for i,record in enumerate(RAW):
            tables = re.findall(r"\x60([^\x60]+)\x60",raw[MS].splitlines()[44+i])
            require(tuple(x.strip() for x in tables[0].split(";")) == record,
                    "literal matching transcription")
        print("Sources: both pinned digests, title/authors, 15 counters, four tables")
    return "PASS: finite audit"

def physical(folder):
    # Only the exact CheckError exit protocol counts. Syntax errors, timeouts,
    # other exceptions, signal exits and survivors are harness failures.
    source = Path(__file__).read_bytes().decode("ascii")
    kernel = source.split("# BEGIN PRODUCTION:",1)[1].split("# END PRODUCTION",1)[0]
    require(set(re.findall(r"^def (\w+)\(",kernel,re.M)) | {"require","tests"} == set(MUT),
            "kernel and verifier coverage")
    count = 0
    ff = ["--sources",str(Path(folder).resolve())] if folder else []
    flags = ["-B","-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        for fn, edits in sorted(MUT.items()):
            part = re.search(r"^def "+fn+r"\(.*?(?=^def |^# END PRODUCTION)",
                             source,re.M | re.S)
            require(part is not None and len(edits)>=2 and
                    len({a for a,b in edits}) == len(edits), "mutation spec")
            for k,(a,b) in enumerate(edits,1):
                old = part.group(0)
                require(old.count(a)==1 and a != b,"single unique anchor")
                changed = source[:part.start()]+old.replace(a,b,1)+source[part.end():]
                dst = Path(tmp)/("%s_%d.py" % (fn,k))
                dst.write_bytes(changed.encode("ascii"))
                run = subprocess.run([sys.executable]+flags+[str(dst)]+ff,
                                     stdout=subprocess.PIPE,stderr=subprocess.PIPE,
                                     timeout=60,check=False)
                msg = run.stderr.decode("ascii","replace")
                require(run.returncode == 17 and msg.startswith("CheckError: ")
                        and len(msg.splitlines()) == 1, "mutant not killed: "+fn+str(k))
                print("killed %s.%d: %s" % (fn,k,msg.strip()))
                count += 1
    print("PASS: %d physical single-anchor CheckError kills / %d functions (10 kernels + 2 oracle routines)"
          % (count,len(MUT)))

if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--sources",help="directory with both frozen input files")
    ap.add_argument("--mutations",action="store_true",help="execute physical source controls")
    args = ap.parse_args()
    try:
        try:
            require(False,"guard calibration")
        except CheckError as err:
            if str(err) != "guard calibration":
                raise CheckError("guard misidentified failure")
        else:
            raise CheckError("guard accepted false condition")
        print(tests(args.sources))
        if args.mutations:
            physical(args.sources)
    except CheckError as err:
        print("CheckError: "+str(err),file=sys.stderr)
        sys.exit(17)
