# -*- coding: utf-8 -*-
"""Independent referee checker; Python >=3.9, standard library. No manuscript I/O.
Default runs all audits. --mutate first checks the original, then runs real
temporary *.py source mutants through their respective regression gates.
"""
import argparse
import ast
from collections import Counter, defaultdict
from itertools import combinations, permutations, product
from fractions import Fraction
from math import comb, gcd, lcm
from pathlib import Path
import subprocess
import os
import sys
import tempfile

if hasattr(sys.stdout, 'reconfigure'):
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
if hasattr(sys.stderr, 'reconfigure'):
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')

N = range(5)
PERMS = tuple(permutations(N))
FULL = 31


def check(test, msg):
    if not test:
        raise AssertionError(msg)


def weight(x):
    return bin(x).count("1")


def mask(seq):
    return sum(1 << x for x in seq)


def bits(n):
    while n:
        b = n & -n
        yield b
        n ^= b


def cells(rows):
    return [[(x >> j) & 1 for j in N] for x in rows]


def matrix_rank(a):
    # Gaussian row operations over Q with integer products instead of divisions.
    a = [list(r) for r in a]
    pivot = 0
    for j in range(len(a[0])):
        i = next((i for i in range(pivot, len(a)) if a[i][j]), None)
        if i is None:
            continue
        a[pivot], a[i] = a[i], a[pivot]
        for k in range(pivot+1, len(a)):
            x, y = a[pivot][j], a[k][j]
            if y:
                a[k] = [x*v-y*w for v, w in zip(a[k], a[pivot])]
        pivot += 1
    return pivot


def det(a):
    if len(a) == 1:
        return a[0][0]
    return sum((-1)**j * v * det([r[:j]+r[j+1:] for r in a[1:]])
               for j, v in enumerate(a[0]))


def f2rank(rows):
    # Direct kernel cardinality; independent of cycle arguments.
    z = sum(all(weight(r & v) % 2 == 0 for r in rows) for v in range(32))
    return 5 - (z.bit_length()-1)


def graph_parts(m):
    rem = set(N)
    sizes = []
    while rem:
        rows = {min(rem)}
        while True:
            cols = {j for i in rows for j in N if m[i][j]}
            new = rows | {i for j in cols for i in N if m[i][j]}
            if new == rows:
                break
            rows = new
        check(len(cols) == len(rows), "regular components")
        rem -= rows
        sizes.append(len(rows))
    return tuple(sorted(sizes))


def parity():
    counts, diag = Counter(), Counter()
    for code in range(1 << 16):
        rows = []
        for i in range(4):
            x = (code >> (4*i)) & 15
            rows.append(x | ((weight(x) % 2) << 4))
        rows.append(rows[0]^rows[1]^rows[2]^rows[3])
        m = cells(rows)
        cols = list(zip(*m))
        deg = [weight(r) for r in rows] + [sum(c) for c in cols]
        if len({d % 4 for d in deg}) != 1:
            continue
        bf, qr = f2rank(rows), matrix_rank(m)
        if max(deg) == 0:
            kind = 'null'
        elif min(deg) == 2:
            kind = graph_parts(m)
        elif min(deg) == 4:
            kind = 'four'
        else:
            kind = 'rect'
            check(sorted(deg) == [0,0]+[4]*8, "rectangle degrees")
        counts[kind,bf,qr] += 1
        d = deg[0]
        if d != 0 and all(h == d for h in deg):
            if sum(m[i][i] for i in N) == sum(m[i][4-i] for i in N) == d:
                diag[d,bf] += 1
    check(counts == {('null',0,0):1, ('rect',1,1):25, ('four',4,5):120,
                     ((5,),4,5):1440, ((2,3),3,4):600}, "parity partition")
    check(diag == {(2,3):24, (2,4):160, (4,4):20}, "dual-diagonal counts")
    print("parity", sorted(counts.items(),key=str), "dual-diagonal", sorted(diag.items()))


def residue():
    # Actual representatives 0..7, not just square representatives. For a row of
    # type OOOOE the entry in position 4 is distinguished. For the all-even row
    # record ALL residues attainable by its square sum under the zero first moment.
    evenR = set()
    four = defaultdict(set)
    for row in product(range(8),repeat=5):
        if sum(row)%8:
            continue
        R = sum(x*x for x in row)%8
        if all(x%2 == 0 for x in row):
            evenR.add(R)
        if all(x%2 for x in row[:4]) and row[4]%2 == 0:
            four[R].add(row[4])
    check(evenR == {0} and four == {0:{2,6},4:{0,4}}, "full residues")
    counts = Counter()
    for R in evenR:
        rim = four[R]
        check(all((4+e*e)%8==R for e in rim), "rim residue")
        # Zero-sum of deleted column modulo 8 determines its corner.
        corners = {(-sum(z))%8 for z in product(rim,repeat=4)}
        check(corners == {0,4}, "corner residues")
        od = {v*v%8 for v in range(1,8,2)}
        for u in N:
            for v in N:
                for p in PERMS:
                    sq_sets = []
                    for i,j in enumerate(p):
                        if i == u and j == v:
                            vals = corners
                        elif i == u or j == v:
                            vals = rim
                        else:
                            vals = None
                        sq_sets.append(od if vals is None else {x*x%8 for x in vals})
                    poss = {sum(t)%8 for t in product(*sq_sets)}
                    # If corner is missed, the even row entry is constrained too
                    # by its column: four odds plus that even entry, same R.
                    check(R not in poss, "rectangle transversal")
                    counts[p[u] == v, tuple(sorted(poss))] += 1
    check(counts == {(True,(4,)):600,(False,(3,)):2400}, "transversal census")
    for R,evens in four.items():
        check(all((5*e*e)%8 != R for e in evens), "zero-odd diagonal")
    # Removing the transversal really does leave the rectangle alive mod 8.
    H = [[(1-2*(i==j) if i<4 and j<4 else 8 if i==j==4 else -2)
          for j in N] for i in N]
    rr = H+list(zip(*H))
    check(all(sum(x)==0 for x in rr) and {sum(x*x for x in row) for row in rr}=={8,80},
          "rectangle survives without transversal mod 8")
    check({sum(H[i][p[i]]**2 for i in N)%8 for p in PERMS}=={3,4}, "rectangle example")
    # All four R residues allowed by parity occur on genuine row-column test
    # arrays; the transversal j=2i mod 5 sees one of every cyclic row value.
    for word,R in [((1,-1,0,0,0),2),((1,1,-2,0,0),6),
                   ((1,1,1,1,-4),20),((1,1,1,-1,-2),8)]:
        circ = [[word[(j-i)%5] for j in N] for i in N]
        check(all(sum(z)==0 and sum(x*x for x in z)==R for z in circ+list(zip(*circ)))
              and sum(circ[i][(2*i)%5]**2 for i in N)==R, "surviving residues")
    print("residue classes", sorted(evenR), sorted(four.items()), "transversals", counts)


def line_indices():
    return ([[(i,j) for j in N] for i in N] + [[(i,j) for i in N] for j in N]
            + [[(i,i) for i in N],[(i,4-i) for i in N]])


LINES = line_indices()


def moments(a):
    return {(sum(a[i][j] for i,j in l), sum(a[i][j]**2 for i,j in l)) for l in LINES}


def diagonal_ok(p):
    return all(sum(p[i] == f[i] for i in N) == 1 for f in (tuple(N),tuple(reversed(N))))


def perm_mask(p):
    return mask(5*i+j for i,j in enumerate(p))


def board(labels, mats):
    return [[sum(x for x,b in zip(labels,mats) if b & (1 << (5*i+j)))
             for j in N] for i in N]


def shell():
    # All signed row/col norm-two possibilities iff independent + and - permutations.
    good = {perm_mask(p):p for p in PERMS if diagonal_ok(p)}
    check(len(good)==20, "diagonal permutations")
    hist, signed = Counter(), Counter()
    splits = []
    singleton_only = Counter()
    for (pm,p),(qm,q) in combinations(good.items(),2):
        if pm & qm:
            continue
        A = board([1,-1],[pm,qm])
        r = matrix_rank(A)
        check(moments(A) == {(0,2)}, "anchor moments")
        signed[r] += 2
        comps = graph_parts([[int(bool(v)) for v in row] for row in A])
        check(r == 5-len(comps), "signed vs rational rank")
        if r == 3:
            # The two rows supporting the same pair of columns are exactly the
            # four-cycle. Locate them by matching absolute rows, not q^{-1}p.
            s = {i for i in N for j in N if i != j and
                 list(map(abs,A[i])) == list(map(abs,A[j]))}
            check(len(s) == 2, "four-cycle rows")
            for line in LINES[-2:]:
                loc = [i for i,j in line if A[i][j]]
                check(len(loc)==2 and sum(i in s for i in loc)==1, "diagonal bridge")
            splits.append((''.join(map(str,p)),''.join(map(str,q)),''.join(map(str,sorted(s)))))
        free = [m for m in good if (pm|qm)&m == 0]
        T = [t for t in combinations(free,3)
             if not ((t[0]&t[1])|(t[1]&t[2])|(t[0]&t[2]))]
        hist[r,len(free),len(T)] += 1
        extended = {m for t in T for m in t}
        singleton_only[r,len(free),len(T)] += len(set(free)-extended)
        if r==3:
            check(len(T)==1 and set(free)==set(T[0]), "unique Latin cover")
        # Test every combinatorial direction type: one, two (every possible
        # singleton), three residual labels (every unordered completion).
        left = ((1<<25)-1) ^ (pm|qm)
        check(graph_parts(cells([sum(int(A[i][j]==0) << j for j in N) for i in N]))
              == (5,), "residual component")
        candidates = [([6,-4,9],[pm,qm,left])]
        candidates += [([6,-4,9,-2],[pm,qm,m,left^m]) for m in free]
        candidates += [([6,-4,9,-2,1],[pm,qm]+list(t)) for t in T]
        for labels, partition in candidates:
            # Symbolic sufficient conditions for ALL assignments of real labels:
            # each line has the same multiplicity vector (so both power sums
            # agree identically) and A has one positive in class 0, one negative
            # in class 1. Disjoint partition implies no square cross terms.
            check(sum(weight(m) for m in partition)==25 and
                  all(not (x&y) for x,y in combinations(partition,2)),
                  "direction tile")
            inc = {tuple(sum(bool(m & (1 << (5*i+j))) for i,j in ln) for m in partition)
                   for ln in LINES}
            check(len(inc)==1 and next(iter(inc))[:2]==(1,1), "symbolic direction")
            B = board(labels,partition)
            check(len(moments(B))==1, "direction moments")
            mixed = {sum(A[i][j]*B[i][j] for i,j in l) for l in LINES}
            check(len(mixed)==1, "all pencil coefficients")
            # Constant on each fixed matching of unique rank-three Latin completion.
            if r==3:
                for m in [pm,qm]+list(T[0]):
                    check(len({B[i][j] for i in N for j in N if
                               m & (1 << (5*i+j))})==1, "rank-three direction")
    check(signed == {3:32,4:128}, "signed shell census")
    check(hist == {(3,3,1):16,(4,3,1):32,(4,4,1):16,(4,6,2):8,(4,1,0):8},
          "matching census")
    expected = """02413 34201 12;03142 34201 24;03421 10243 23;04312 10243 24;
10243 23104 02;10243 24130 02;10243 31420 23;10243 32014 12;
10243 41302 24;10243 42031 12;12430 34201 12;13024 34201 23;
20314 34201 02;21340 34201 02;34201 40132 24;34201 41023 23"""
    check(set(splits)=={tuple(g.split()) for g in expected.split(';')}, "printed bridge list")
    print("shell",signed, "matching census",sorted(hist.items()),
          "nonextendable singleton aggregate",sorted(singleton_only.items()))


def primitive(A):
    den = 1
    for row in A:
        for x in row:
            den = lcm(den,Fraction(x).denominator)
    Z = [[int(den*x) for x in row] for row in A]
    g = 0
    for row in Z:
        for x in row:
            g = gcd(g,x)
    check(g>0, "nonzero scaling")
    return [[x//g for x in row] for row in Z]


def witnesses():
    p = [tuple(map(int,x)) for x in ('02413','34201','13024','21340','40132')]
    M = list(map(perm_mask,p))
    check(all(diagonal_ok(x) for x in p) and all(not (a&b) for a,b in combinations(M,2)),
          "printed Latin permutations")
    A = board((1,-1,0,0,0),M)
    explicit = [[1,0,0,-1,0],[0,0,1,0,-1],[0,0,-1,0,1],[-1,1,0,0,0],[0,-1,0,1,0]]
    check(A==explicit and matrix_rank(A)==3 and moments(A)=={(0,2)}, "sharp witness")
    for q in (Fraction(24,35),Fraction(40),Fraction(1,8)):
        check(primitive([[q*x for x in row] for row in A])==A, "primitive scaling")
    check(A[0][0]+A[4][4]!=2*A[2][2], "opposite witness")
    B = board((-7,-3,1,4,5),M)
    check(B[0]==[-7,1,4,-3,5], "direction first row")
    # det is degree <=4, so five exact integer evaluations prove identity.
    for t in (-2,-1,0,1,2):
        E = [[A[i][j]+t*B[i][j] for j in N] for i in N]
        check(det([row[:4] for row in E[:4]])==t*(20-120*t+720*t*t-1461*t**3),
              "pencil minor")
        if t==1:
            Y = [[x+7 for x in row] for row in E]
            check(moments(Y)=={(35,339)} and {x for row in Y for x in row}=={1,3,8,11,12}
                  and len({Y[i][j]+Y[4-i][4-j] for i in N for j in N})>1,
                  "positive pencil")
    res = [(20-120*t+720*t*t-1461*t**3)%7 for t in range(7)]
    check(0 not in res and 1461%7!=0, "rational root obstruction")
    D = [[1-5*int(j==p[0][i]) for j in N] for i in N]
    check(matrix_rank(D)==4 and moments(D)=={(0,20)}, "rank-four witness")
    print("witness and polynomial; cubic mod 7",res)


def covers(unused, choices):
    # Independent final stage: Algorithm X on symbols, not ordered first-column
    # symbols and not the complement of three trial rows. Counts unordered rows.
    if not unused:
        return 1
    allowed = [z for z in choices if z & unused == z]
    if len(allowed) < weight(unused)//5:
        return 0
    b = unused & -unused
    return sum(covers(unused^z,allowed) for z in allowed if z & b)


def fan_iter(lists, picked=(), used=0):
    if not lists:
        yield picked,used
        return
    for c in lists[0]:
        if not used & c:
            yield from fan_iter(lists[1:],picked+(c,),used|c)


def scan(buck):
    spines = fans = grids = 0
    for a in buck:
        if not a & 1:
            continue
        groups = {b:[] for b in bits(a)}
        for c in buck:
            b = c & a
            if b in groups:
                groups[b].append(c)
        if not all(groups.values()):
            continue
        spines += 1
        for chosen,V in fan_iter(sorted(groups.values(),key=len)):
            fans += 1
            unused = V^a
            choices = [z for z in buck if z & unused == z and
                       all(weight(z&c)==1 for c in chosen)]
            grids += covers(unused,choices)
    return spines,fans,grids


def controls():
    source = list(range(25))
    A = [source[j:j+5] for j in range(0,25,5)]
    R = list(map(mask,A))
    C = list(map(mask,zip(*A)))
    test = scan(R+C)
    check(test==(2,2,2), "positive cover control")
    check(scan((R+C)[:-1])[-1]==0, "negative cover control")
    print("control",test)


def height():
    H = 45
    groups = defaultdict(list)
    powers = [1<<i for i in range(H+1)]
    squares = [i*i for i in range(H+1)]
    n = 0
    for a,b,c,d,e in combinations(range(H+1),5):
        n += 1
        k = (a&1)+(b&1)+(c&1)+(d&1)+(e&1)
        if 5*k > (H+1)//2 or 5*(5-k) > H//2+1:
            continue
        s = a+b+c+d+e
        v = squares[a]+squares[b]+squares[c]+squares[d]+squares[e]
        z = powers[a]|powers[b]|powers[c]|powers[d]|powers[e]
        groups[s,v,k].append(z)
    check(n==comb(46,5), "height universe")
    total = [0,0,0]
    for buck in groups.values():
        if len(buck)<10:
            continue
        for i,c in enumerate(scan(buck)):
            total[i] += c
    check(total == [27815,28244,0], "height census")
    print("height",n,total, "nonempty pre-size-filter buckets",len(groups))


GATES = dict(parity=parity,residue=residue,shell=shell,witness=witnesses,control=controls,height=height)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--gate',choices=GATES)
    ap.add_argument('--mutate',action='store_true')
    opt = ap.parse_args()
    for name,test in GATES.items():
        if not opt.gate or opt.gate==name:
            test()
    if opt.mutate:
        mutations()


def mutations():
    # Only mutate implementation, NOT the expected answer/fixture or test code.
    # Replace inside the prefix to keep the embedded recipe from matching itself.
    # A kill requires a named mathematical assertion, not a parse error, crash,
    # timeout, or any arbitrary nonzero exit status.
    cases = [
        ("border-parity","parity","rows[0]^rows[1]^rows[2]^rows[3]","rows[0]^rows[1]^rows[2]^rows[2]",
         ("rectangle degrees","parity partition","regular components")),
        ("kernel-off-by-one","parity","return 5 - (z.bit_length()-1)","return 5 - z.bit_length()",
         ("parity partition",)),
        ("diagonal-twice","parity","sum(m[i][4-i] for i in N)","sum(m[i][i] for i in N)",
         ("dual-diagonal counts",)),
        ("mod4-for-mod8","residue","R = sum(x*x for x in row)%8","R = sum(x*x for x in row)%4",
         ("full residues",)),
        ("wrong-rim","residue","rim = four[R]","rim = four[(R+4)%8]",("rim residue",)),
        ("wrong-corner","residue","(-sum(z))%8","(2-sum(z))%8",("corner residues",)),
        ("ignore-anti","shell","for f in (tuple(N),tuple(reversed(N)))","for f in (tuple(N),)",
         ("diagonal permutations",)),
        ("thicken-sign","shell","A = board([1,-1],[pm,qm])","A = board([1,1],[pm,qm])",("anchor moments",)),
        ("omit-negative-block","shell","if (pm|qm)&m == 0","if pm&m == 0",
         ("unique Latin cover","direction tile","matching census")),
        ("mix-tiles","shell","[pm,qm,m,left^m]","[pm,qm,m,left]",
         ("direction tile",)),
        ("edge-bridge","shell","loc = [i for i,j in line if A[i][j]]",
         "loc = [i for i,j in line if A[i][j] > 0]",("diagonal bridge",)),
        ("omit-primitive-division","witness","return [[x//g for x in row] for row in Z]",
         "return [[x for x in row] for row in Z]",("primitive scaling",)),
        ("pencil-transcription","witness","B = board((-7,-3,1,4,5),M)",
         "B = board((-7,-3,1,5,4),M)",("direction first row",)),
        ("omit-cover-root","control","return sum(covers(unused^z,allowed) for z in allowed if z & b)",
         "return sum(covers(unused^z,allowed) for z in allowed if not (z & b))",("positive cover control",)),
        ("skip-fan-leaf","control","yield picked,used","if used == 0: yield picked,used",
         ("positive cover control",)),
        ("remove-endpoint","height","H = 45","H = 44",("height universe",)),
        ("raise-size-cut","height","if len(buck)<10:","if len(buck)<50:",("height census",)),
        ("discard-spines","height","if not a & 1:","if not (a & 1 and a & 2):",("height census",)),
    ]
    src = Path(__file__).read_bytes().decode('utf-8')
    before, after = src.split('def mutations():',1)
    with tempfile.TemporaryDirectory(prefix='boyer_ref_') as tmp:
        for tag,gate,old,new,labels in cases:
            check(before.count(old)==1, 'non-unique mutation: '+tag)
            body = before.replace(old,new,1)+'def mutations():'+after
            ast.parse(body,feature_version=(3,9))
            dest = Path(os.path.join(tmp, tag + '.py'))
            dest.write_bytes(body.encode('utf-8'))
            proc = subprocess.run([sys.executable,str(dest),'--gate',gate],
                                  stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True,timeout=300)
            diagnostic = proc.stderr.strip().splitlines()[-1:] or ['']
            check(proc.returncode==1 and diagnostic[0] in ['AssertionError: '+s for s in labels],
                  'survived or wrong failure: '+tag+' '+str(diagnostic))
            print('KILLED',tag,diagnostic[0])
    print('mutation score: %d/%d (%d%%)' % (len(cases),len(cases),100))


if __name__ == '__main__':
    main()
