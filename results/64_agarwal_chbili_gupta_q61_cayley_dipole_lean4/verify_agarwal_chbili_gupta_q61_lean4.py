"""Independent finite oracle; no Lean-generated data or outputs as input."""
import argparse
import hashlib
import tarfile
from pathlib import PurePosixPath
from collections import deque
import ast
from pathlib import Path
import sys

class CheckError(Exception):
    pass

def check(ok, message):
    if not ok:
        raise CheckError(message)

SPEC = [
    ["01"] * 4,
    ["01 23", "01 23", "02 13", "02 13"],
    ["01 23 45", "04 15 23", "02 13 45", "04 13 25"],
    ["01 23 45 67", "04 15 23 67", "02 13 46 57", "07 13 25 46"]]
CUT = [{2:(0,1),3:(0,1)}, {1:(0,1),3:(0,2)}, {2:(4,5),3:(4,0)}]
PAIRS = [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]

def rows(n, spec):
    out = []
    for s in spec:
        r = [-1] * n
        for edge in s.split():
            a,b = map(int, edge)
            check(a != b and r[a] == r[b] == -1, "matching collision")
            r[a], r[b] = b,a
        check(all(0 <= x < n and x != i and r[x] == i for i,x in enumerate(r)), "matching missing")
        out.append(tuple(r))
    return out

def comps(g, colors):
    n = len(g[0])
    remaining = set(range(n))
    groups = []
    while remaining:
        start = min(remaining)
        found, q = {start}, [start]
        while q:
            x = q.pop()
            for c in colors:
                y = g[c][x]
                if y not in found:
                    found.add(y)
                    q.append(y)
        groups.append(found)
        remaining -= found
    return groups

def perm_group(g):
    e = tuple(range(len(g[0])))
    q, seen = deque([e]), {e}
    while q:
        u = q.popleft()
        for r in g:
            v = tuple(u[i] for i in r)
            if v not in seen:
                seen.add(v)
                q.append(v)
    return seen

def surgery(g, h, cuts):
    n = len(g[0])
    for c,(old,new) in enumerate(zip(g,h)):
        if c not in cuts:
            forward = list(old) + [n+1,n]
        else:
            a,b = cuts[c]
            check(old[a] == b and old[b] == a, "oriented cut")
            forward = list(old) + [a,b]
            forward[a],forward[b] = n,n+1
        check(tuple(forward) == new, "insert")
        reverse = [new[n+1] if y == n else new[n] if y == n+1 else y for y in new[:n]]
        check(tuple(reverse) == old, "cancel")
    check(not any(n in s and n+1 in s for s in comps(h,cuts)), "improper")

def quads(g):
    n = len(g[0])
    corners = [(t,i,j) for t in range(n) for i in (0,3) for j in (1,2)]
    parent = {a:a for a in corners}
    def root(a):
        while a != parent[a]:
            a = parent[a]
        return a
    for x,i,j in corners:
        for c in range(4):
            if c not in (i,j):
                a,b = (x,i,j),(g[c][x],i,j)
                parent[root(a)] = root(b)
    return (len({root(a) for a in corners}), 2*n, n)

def cayley(p):
    def edge(m, c, v):
        sheet,k = v
        return (1-sheet,(c-k) % m)
    for sheet in range(2):
        for k in range(1,p+1):
            v = (sheet,k)
            def F(v):
                return (v[0], (v[1] - (1-v[0])) % p)
            if p == 2:
                anchor = {(0,1):(0,0),(0,2):(0,1),(1,1):(1,1),(1,2):(1,0)}
                check(F(v) == anchor[v], "marked exponent")
            for c in (0,1):
                w = edge(p+1,c,v)
                if w[1] == 0:
                    w = edge(p+1,c,edge(p+1,0,w))
                check(F(w) == edge(p,c,F(v)), "survivor edge")

SOURCES = {
    "primary_2612_37195v1_full.tex":"b489b7fba02c0c8126cc324f75c59bd848a095332f7e7c252c080c2deb8f89af",
    "manuscript_cayley_dipole_q61_v2.md":"2cfe65c7729960b4c0b96b75905709e1bcf0b557fca8a2ebff6b5f236096f6f6",
    "independent-audit-clean-signoff-cayley-dipole-q61-v2.md":"542faddcf31f865008b5807f2f743a22ebc8a3922d67545b7314d2ac7bbe0292"}

def check_archive(path):
    expected="AgarwalChbiliGuptaQ61_Lean4"
    data={}
    with tarfile.open(str(path),"r:gz") as t:
        for member in t:
            p=PurePosixPath(member.name)
            check(member.isfile() and not p.is_absolute() and len(p.parts)>1
                  and p.parts[0]==expected and ".." not in p.parts,"archive path")
            n="/".join(p.parts[1:])
            check(n not in data and 0 <= member.size <= 2000000,"archive member")
            data[n]=t.extractfile(member).read()
    raw=data.pop("SHA256SUMS.txt").decode("utf-8").splitlines()
    cert={line[66:]:line[:64] for line in raw}
    check(len(cert)==len(raw) and set(data)==set(cert),"manifest inventory")
    check(all(hashlib.sha256(v).hexdigest()==cert[k] for k,v in data.items()),"archive hashes")
    check(data["lean-toolchain"]==b"leanprover/lean4:v4.34.1\n","toolchain pin")
    for n,v in data.items():
        if n.endswith(".lean"):
            check(v.startswith(b"module\n") and b"\r" not in v,"Lean header or CR")
    print("ARCHIVE_OK "+str(len(data))+" manifest entries")

def main():
    args=argparse.ArgumentParser(description="Independent finite checks; optional pinned sources and archive integrity (not Lean replay).")
    args.add_argument("--sources",type=Path)
    args.add_argument("--archive",type=Path)
    opts=args.parse_args()
    if opts.sources:
        for n,h in SOURCES.items():
            check(hashlib.sha256((opts.sources/n).read_bytes()).hexdigest()==h,"source "+n)
        print("SOURCES_OK 3")
    if opts.archive:
        check_archive(opts.archive)
    tree = ast.parse(Path(__file__).read_text(encoding='utf-8'))
    check(not any(isinstance(n,ast.Assert) for n in ast.walk(tree)),"assert guard")
    for n in ast.walk(tree):
        if isinstance(n,ast.Raise):
            check(isinstance(n.exc,ast.Call) and isinstance(n.exc.func,ast.Name)
                  and n.exc.func.id == 'CheckError',"exception contract")
    data = [rows(2*i,s) for i,s in enumerate(SPEC,1)]
    for i,g in enumerate(data):
        n = len(g[0])
        check(all(len(comps(g,set(range(4))-{c})) == 1 for c in range(4)), "contracted")
        counts = tuple(len(comps(g,x)) for x in PAIRS)
        check(counts == [(1,1,1,1,1,1),(2,1,1,1,1,2),(2,2,1,1,2,2),(3,2,1,1,2,3)][i],"pairs")
        check(counts == counts[::-1] and sum(counts[:3]) == n//2+2, "manifold identities")
        check(quads(g) == (n+2,2*n,n),"surface")
        group = perm_group(g)
        check(len(group) == (2,4,36,32)[i],"order")
        check(all(sum(t[x]==x for t in group)==(1,1,6,4)[i] for x in range(n)), "stabilizer")
        if i:
            surgery(data[i-1],g,CUT[i-1])
    g = data[-1]
    check(tuple(g[2][j] for j in g[3]) == (5,1,7,3,4,0,6,2),"product")
    check(comps(g,(2,3)) == [{0,2,5,7},{1,3},{4,6}],"last components")
    for p in range(1,65):
        cayley(p)
    print("FINITE_OK four diagrams; three inverse surgeries; both sheets and colors for p=1..64")

if __name__ == '__main__':
    try:
        main()
    except CheckError as failure:
        sys.stderr.write("CheckError: " + str(failure) + "\n")
        sys.exit(17)
