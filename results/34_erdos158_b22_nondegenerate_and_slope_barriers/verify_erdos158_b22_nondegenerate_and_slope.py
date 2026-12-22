"""Exact finite certificates and arithmetic regressions for the B2[2] window problem."""
import hashlib
import sys
from collections import Counter, defaultdict
from fractions import Fraction
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, isqrt
from pathlib import Path


class CheckError(RuntimeError):
    pass


def need(ok, msg):
    if not ok:
        raise CheckError(msg)


def reps(xs):
    ans = defaultdict(list)
    for a,b in combinations_with_replacement(sorted(xs),2):
        ans[a+b].append((a,b))
    return dict(ans)


def fibers(xs,N):
    out = defaultdict(list)
    for a,b in combinations(sorted(xs),2):
        if (a-1)//N == (b-1)//N:
            out[b-a].append(a)
    return dict(out)


def saturated(R):
    return {edge for pairs in R.values() if len(pairs)==2 for edge in pairs if edge[0]!=edge[1]}


def labels(fs):
    out = set()
    for d,row in fs.items():
        out.update(x+y+d for x,y in combinations(row,2))
    return out


def disjoint(row,d):
    used = set()
    result = []
    for x in sorted(row):
        if x not in used:
            result.append(x)
            used.update((x,x+d))
    return result


def edgekey(a,b):
    return (a,b) if a<b else (b,a)


def transfers(fs,s,t):
    tally = Counter()
    for d,row in fs.items():
        good = disjoint(row,d)
        for old in combinations(good,s+t):
            for left in combinations(old,s):
                right = tuple(a+d for a in old if a not in left)
                key = tuple(sorted(edgekey(a,b) for a in left for b in right))
                tally[key] += 1
    return tally


def all_c4(edges):
    nbr = defaultdict(set)
    for a,b in edges:
        nbr[a].add(b)
        nbr[b].add(a)
    twice = sum(comb(len(nbr[a]&nbr[b]),2) for a,b in combinations(nbr,2))
    return twice//2


def balanced(B,T,k):
    u,v = divmod(B,T)
    return (T-v)*comb(u,k)+v*comb(u+1,k)


def moment(D,k):
    return sum(comb(len(row),k) for row in reps(D).values())


def lanes(t,p):
    ss = [2*p*i+(i*i % p) for i in range(1,t+1)]
    H = 4*(max(ss)+1)
    R = 64*(t+1)
    o = R*(H+max(ss)+1)
    out = []
    for i,b in enumerate(ss,1):
        P = R*(H+b)
        d,s = 6*i+1,3*i
        out.append((o+P,o+P+d,o-P+s-d,o-P+s))
    return o,out


def block_trim(rows,N):
    saved = []
    delta = 0
    for shift in range(N):
        keep = [z for z in rows if all((a+shift-1)//N==(b+shift-1)//N for a,b in (z[:2],z[2:]))]
        if len(keep) > len(saved):
            saved,delta = keep,shift
    return delta, tuple(sorted(v+delta for z in saved for v in z))


def board_extend(m,o,t,j):
    x = m | (1 << j)
    add = x << j
    if add & t:
        return None
    return x,o|add,t|(o&add)


def frontier(L,num,den,strict):
    states = [(0,0,0,0)]
    total = 0
    for j in range(1,L+1):
        nxt = []
        for k,m,o,t in states:
            if j<8 or k*k*den >= num*j+strict:
                nxt.append((k,m,o,t))
            if j<8 or (k+1)*(k+1)*den >= num*j+strict:
                z = board_extend(m,o,t,j)
                if z is not None:
                    nxt.append((k+1,)+z)
        states = nxt
        total += len(states)
        if not states:
            break
    return total,len(states)


def prefix_value(xs,L):
    return min(Fraction(sum(a<=i for a in xs)**2,i) for i in range(8,L+1))


def gram_bounds(N):
    # Exact lower and upper bounds bracketing the all-prefix envelope.
    low = sum((Fraction(1,4*i) for i in range(1,N+1)), Fraction(0))
    high = 1+sum((Fraction(1,4*i) for i in range(1,N)), Fraction(0))
    return low,high




def sumrows(fs):
    return tuple(tuple(sorted(a+b+d for a,b in combinations(row,2))) for d,row in sorted(fs.items()) if len(row)>=2)


def window_slack(rows,L):
    deg = Counter(x for row in rows for x in row)
    need(max(deg.values(),default=0)<=2,"row multiplicity")
    lost = L*sum(2-t for t in deg.values())
    spread = sum((Fraction(2*sum(min(L,v-u) for u,v in combinations(row,2)),len(row))
                  for row in rows), Fraction(0))
    return Fraction(lost)+spread


def window_direct(rows,L):
    D = sorted(set(x for row in rows for x in row))
    if not D:
        return Fraction(0)
    ans = Fraction(2*L*len(D))
    for a in range(D[0]-L+1,D[-1]+1):
        ans -= sum((Fraction(sum(a<=s<a+L for s in row)**2,len(row)) for row in rows),Fraction(0))
    return ans


def slice_paths(Y,bigs,a,b):
    f = {(u*a)%Y:u for u in bigs}
    g = {(u*b)%Y:u for u in bigs}
    adj = {u:set() for u in bigs}
    for i in f.keys()&g.keys():
        u,v = f[i],g[i]
        need(u!=v,"self-slot")
        adj[u].add(v)
        adj[v].add(u)
    seen = set()
    bad = set()
    for u in sorted(adj):
        if u in seen:
            continue
        todo = [u]
        group = set()
        while todo:
            v = todo.pop()
            if v not in group:
                group.add(v)
                todo.extend(w for w in adj[v] if w not in group)
        seen.update(group)
        if len(group)%2 and all(len(adj[w])==2 for w in group):
            bad.add(min(group))
    sign = {}
    for u in sorted(adj):
        if u in bad or u in sign:
            continue
        sign[u] = 0
        todo = [u]
        while todo:
            v = todo.pop()
            for w in adj[v]-bad:
                if w not in sign:
                    sign[w] = 1-sign[v]
                    todo.append(w)
                need(sign[v]!=sign[w],"odd edge left")
    return tuple(sorted(bad)), tuple(sorted(sign.items()))


def stage_slots(Y,bigs,small):
    tab = defaultdict(list)
    for u in bigs:
        for p in small:
            tab[(u*p)%Y].append((u,p))
    return tuple(tuple(sorted(row)) for k,row in sorted(tab.items()) if len(row)>=3)


def ratios(Y,pairs):
    pp = sorted({p for a,b in pairs for p in (a,b)})
    need(all(Y%p==1 for p in pp),"fixture modulus")
    inv = {p:(Y*(p-1)+1)//p for p in pp}
    return [(a*inv[b]%Y,b*inv[a]%Y) for a,b in pairs]


def parity_box(Y,gen,t):
    img = {1:0}
    for g,h in gen:
        row = {1:0}
        u,v = 1,1
        for i in range(1,t+1):
            u,v = u*g%Y,v*h%Y
            for x in (u,v):
                need(x not in row or row[x]==i%2,"odd relation")
                row[x] = i%2
        nxt = {}
        for a,sa in img.items():
            for b,sb in row.items():
                w,z = a*b%Y,sa^sb
                need(w not in nxt or nxt[w]==z,"odd relation")
                nxt[w] = z
        img = nxt
    return img


def anchor(Y,boxes,root,scale):
    results = []
    for box in boxes:
        x = min(box,key=lambda e: (scale*(root*e%Y)+7)%Y)
        results.append((root*x%Y,box[x]))
    good = results[0][0]==results[2][0]
    return good,results[1]


# END PRODUCTION


def graph_regression(xs,N):
    R = reps(xs)
    need(all(len(v)<=2 for v in R.values()),"assumed B2[2]")
    fs = fibers(xs,N)
    D = labels(fs)
    edges = saturated(R)
    need(all(len(R[s])==2 for s in D),"raw label")
    for d,row in fs.items():
        good = disjoint(row,d)
        need(len(good)>=len(row)-1, "AP3 conflicts")
        need(len(set(good)|{a+d for a in good})==2*len(good),"overlap")
    out = []
    for s,t in ((1,2),(2,2),(2,3)):
        used = transfers(fs,s,t)
        need(all(v==1 and set(key)<=edges for key,v in used.items()),"charged edges")
        target = sum(comb(s+t,s)*comb(len(disjoint(row,d)),s+t) for d,row in fs.items())
        need(sum(used.values())==target,"transfer sum")
        out.append((len(used),target))
    need(all_c4(edges)>=out[1][0],"four-cycle census")
    return len(D),len(edges),tuple(out)


def lane_regression(t,p,N):
    off,rows = lanes(t,p)
    allx = [v for z in rows for v in z]
    rr = reps(allx)
    need(len(set(allx))==4*t and max(map(len,rr.values()))==2,"integer lanes")
    peaks = set(k for k,z in rr.items() if len(z)==2)
    need(peaks=={2*off+3*i for i in range(1,t+1)},"exact peaks")
    edges = saturated(rr)
    need(len(edges)==2*t and len({x for e in edges for x in e})==4*t,"matching")
    shift,pts = block_trim(rows,N)
    D = labels(fibers(pts,N))
    n = len(pts)//4
    need(n*N >= sum(N-2*(6*i+1) for i in range(1,t+1)),"shift averaging")
    need(len(D)==n and D<={s+2*shift for s in peaks},"trimmed labels")
    v = moment(D,3)
    need(v >= balanced(n*(n+1)//2,2*t-1,3),"AP ambient moment")
    return n,len(D),v


def multi_receipt(Y,gen,m):
    q2 = parity_box(Y,gen,2*m)
    q4 = parity_box(Y,gen,4*m)
    need(len(q4)<=2**len(gen)*len(q2),"cube doubling")
    row = []
    for t in range(2*m+1,4*m,2):
        boxes = tuple(parity_box(Y,gen,t+i) for i in (-1,0,1))
        row.append((Fraction(len(boxes[0]),len(boxes[2])),t))
    rate,t = max(row)
    need(rate**m*2**len(gen)>=1,"multiplicative averaging")
    bs = tuple(parity_box(Y,gen,t+i) for i in (-1,0,1))
    cnt = 0
    good = 0
    for x in q2:
        eligible,(u,c) = anchor(Y,bs,x,2)
        good += int(eligible)
        if eligible:
            for g,h in gen:
                for step in (g,h):
                    other,(v,d) = anchor(Y,bs,x*step%Y,2)
                    need(u==v and c!=d,"shared-anchor parity")
                    cnt += int(other)
    return len(q2),len(q4),rate,t,good,cnt

ROOT_PLATEAUX_264 = (
    (117, 142, 121, 39, 3123, 1,
     (1, 2, 3, 5, 6, 8, 12, 14, 21, 26, 32, 40, 42, 54, 57, 73, 83, 90, 100, 115, 123)),
    (143, 143, 441, 143, 4454, 2,
     (1, 2, 3, 5, 6, 8, 12, 15, 20, 25, 31, 40, 46, 55, 62, 73, 82, 89, 106, 118, 128)),
    (144, 157, 144, 47, 5000, 1,
     (1, 2, 3, 4, 7, 8, 11, 16, 20, 27, 33, 40, 48, 51, 62, 68, 78, 90, 104, 115, 131, 143)),
    (158, 158, 242, 79, 6652, 1,
     (1, 2, 3, 4, 7, 8, 11, 16, 20, 27, 33, 40, 48, 51, 62, 68, 78, 90, 104, 115, 131, 143)),
    (159, 173, 162, 53, 16886, 1,
     (1, 2, 3, 5, 6, 8, 12, 14, 21, 26, 31, 34, 45, 48, 63, 72, 80, 95, 107, 111, 130, 145, 152)),
    (174, 189, 529, 174, 24790, 1,
     (1, 2, 3, 5, 6, 8, 12, 14, 21, 26, 31, 34, 45, 48, 63, 72, 80, 95, 107, 111, 130, 145, 160, 175)),
    (190, 190, 288, 95, 25354, 1,
     (1, 2, 3, 5, 6, 8, 12, 14, 21, 26, 31, 34, 45, 48, 63, 72, 80, 95, 107, 111, 130, 145, 160, 175)),
    (191, 206, 441, 146, 35231, 2,
     (1, 2, 3, 5, 6, 8, 12, 15, 20, 25, 31, 40, 46, 55, 62, 73, 82, 89, 106, 118, 128, 147, 155, 169, 191)),
    (207, 207, 625, 207, 35511, 2,
     (1, 2, 3, 5, 6, 8, 12, 15, 20, 25, 31, 40, 46, 55, 62, 73, 82, 89, 106, 118, 128, 147, 155, 169, 191)),
    (208, 208, 625, 208, 57752, 3,
     (1, 2, 3, 5, 6, 8, 12, 15, 20, 25, 31, 40, 46, 55, 62, 73, 82, 89, 106, 118, 128, 147, 155, 169, 191)),
    (209, 261, 3, 1, 57755, 1,
     (1, 2, 3, 4, 7, 8, 11, 16, 22, 24, 27, 39, 47, 57, 64, 71, 80, 91, 109, 113, 122, 148, 161, 172, 183, 209, 226, 238)),
    (262, 262, 392, 131, 137710, 1,
     (1, 2, 3, 4, 7, 8, 11, 16, 22, 24, 27, 39, 47, 57, 64, 71, 80, 91, 109, 113, 122, 148, 161, 172, 183, 209, 226, 238)),
    (263, 263, 784, 263, 144159, 1,
     (1, 2, 3, 4, 7, 8, 11, 16, 22, 24, 27, 39, 47, 57, 64, 71, 80, 91, 109, 113, 122, 148, 161, 172, 183, 209, 226, 238)),
    (264, 264, 98, 33, 181903, 1,
     (1, 2, 3, 4, 7, 8, 11, 16, 22, 24, 27, 39, 47, 57, 64, 71, 80, 91, 109, 113, 122, 148, 161, 172, 183, 209, 226, 238)),
)
MUTATIONS = (
    ('representations', 'sorted(reps((1,2,3,4,8,9,15)).items())',
     'cb5cffc1d3fc1bbd347dd6de62cc58be69c609ed23837a67219fa2334feb5471', (
         ('ans[a+b].append((a,b))',
          'ans[b-a].append((a,b))'),
         ('combinations_with_replacement(sorted(xs),2)',
          'combinations(sorted(xs),2)'),
     )),
    ('fibers', 'sorted(fibers((1,2,3,4,8,9,15),4).items())',
     '5452048c780c7cce63137e2d19594104759dcc6c9145405afeb2be7e826523b9', (
         ('(a-1)//N == (b-1)//N',
          'a//N == b//N'),
         ('out[b-a].append(a)',
          'out[b-a].append(b)'),
     )),
    ('graph', 'sorted(saturated(reps((1,2,3,4,8,9,15))))',
     '8271b20f25f2ce67920d0f7fc7b9a2334726e60592478768607436ea540a4694', (
         ('if len(pairs)==2',
          'if len(pairs)>=1'),
         ('if edge[0]!=edge[1]',
          'if edge[0]==edge[1]'),
     )),
    ('doublelabels', 'sorted(labels({1:[4,20,100,500,2500],2:[4,12,25,30],3:[7,14,28]}))',
     '8f586c65640027f8ef08ac9f8e65b1963fbd01098ec0aedccb3352bbaa4506e6', (
         ('x+y+d for x,y in combinations(row,2)',
          'x+y for x,y in combinations(row,2)'),
         ('out.update(x+y+d',
          'out.update(y-x+d'),
     )),
    ('disjoint', 'disjoint((1,3,5,7,11,20),2)',
     'f7e412abc0a8d8cafffec4d0211a1bed9bb3f2157cec629f7a0f3b70959cb74c', (
         ('used.update((x,x+d))',
          'used.update((x,x-d))'),
         ('if x not in used:',
          'if x+d not in used:'),
     )),
    ('edgekey', '(edgekey(3,2),edgekey(2,7))',
     '82c3d1747471f3d1a0700495c45b55c1f54a1b882ecdee503a129da1209d113e', (
         ('return (a,b) if a<b else (b,a)',
          'return (b,a) if a<b else (b,a)'),
         ('if a<b else (b,a)',
          'if a<b else (a,b)'),
     )),
    ('bicliques', 'tuple(sorted(transfers({1:[4,20,100,500,2500],2:[4,12,25,30],3:[7,14,28]},2,t).items()) for t in (1,2,3))',
     'b885d6c1929ea2c36e46bcaf6bbe24f7e4eca6a98d7f9192c7749865346b0093', (
         ('a+d for a in old if a not in left',
          'a+d+1 for a in old if a not in left'),
         ('tally[key] += 1',
          'tally[key] += 2'),
         ('combinations(good,s+t)',
          'combinations(good,s+t-1)'),
     )),
    ('cycles', 'tuple(all_c4(set(combinations(range(k),2))) for k in (2,3,4,5))',
     '73c937f3afa7d1a07de24554343c7e045a1d55ddff4116dd13a589971e90bae5', (
         ('return twice//2',
          'return twice'),
         ('nbr[a]&nbr[b]',
          'nbr[a]|nbr[b]'),
     )),
    ('balance', 'tuple(balanced(b,3,3) for b in range(21))',
     'ab2ef06089e359567cfe755e6b05dcf642ef62a72962975decd27905b14171b3', (
         ('(T-v)*comb(u,k)',
          '(T+v)*comb(u,k)'),
         ('v*comb(u+1,k)',
          'v*comb(u,k)'),
     )),
    ('moments', 'tuple(moment(range(1,10),k) for k in (2,3,4))',
     '65fdd8e732df7abd26a761b41a23aafcd48433d38b03e496aeb206459b08aa07', (
         ('comb(len(row),k) for row in reps(D).values()',
          'comb(len(row)+1,k) for row in reps(D).values()'),
         ('return sum(comb(len(row),k)',
          'return max(comb(len(row),k)'),
     )),
    ('lanes', 'lanes(9,11)',
     'fb4d127d2754bb25a27fd3531674704ba9b8dfd18eae7a1c1b2afaccd1afa1e0', (
         ('6*i+1,3*i',
          '6*i+1,2*i'),
         ('o-P+s-d,o-P+s',
          'o-P+s+d,o-P+s'),
         ('2*p*i+(i*i % p)',
          '2*p*i+(i % p)'),
     )),
    ('trim', 'tuple(block_trim(lanes(12,13)[1],k) for k in (17,32,44))',
     '4721f08fcfe1d0ba60504634fe32c4bcc87b750d3d942ba1e5c6c361262fc8ba', (
         ('for a,b in (z[:2],z[2:])',
          'for a,b in (z[:2],)'),
         ('v+delta for z in saved',
          'v for z in saved'),
     )),
    ('board', '(board_extend(22,380,40,5),board_extend(2,4,16,2))',
     '4f727c2015caf7f21fd97f339e8895b7fdf2b9eae1d3f33eb1e39f3298cc9127', (
         ('add = x << j',
          'add = m << j'),
         ('if add & t:',
          'if add & o:'),
     )),
    ('frontier', 'tuple(frontier(j,3,1,t) for j in (8,20,25) for t in (0,1))',
     'aed7c2e5e2531d8915d650fd2168d70e159adb95f51906e17f6258e15d822296', (
         ('if j<8 or k*k*den',
          'if j<7 or k*k*den'),
         ('total += len(states)',
          'total += len(states)+1'),
         ('(k+1)*(k+1)*den >= num*j+strict',
          '(k+1)*k*den >= num*j+strict'),
     )),
    ('witness', 'tuple(prefix_value((1,2,3,5,6,8,12,14),j) for j in (9,11,25))',
     '3ed821680468f5f347f7590b6373d998ec79507a7dd79048971a1e15e89d8a76', (
         ('sum(a<=i for a in xs)**2',
          'sum(a<i for a in xs)**2'),
         ('for i in range(8,L+1)',
          'for i in range(8,L)'),
     )),
    ('envelope', 'gram_bounds(9)',
     'e868b87e27ee4d5c5a07a177cc52ee74ed1aa28ce09371b8a1e2ada502d91b59', (
         ('Fraction(1,4*i) for i in range(1,N+1)',
          'Fraction(1,3*i) for i in range(1,N+1)'),
         ('Fraction(1,4*i) for i in range(1,N)',
          'Fraction(1,4*i+1) for i in range(1,N)'),
     )),
    ('besselrows', 'sumrows({1:[4,20,100,500,2500],2:[4,12,25,30],3:[7,14,28]})',
     'fc39beeb7666cc71ea2bd4e04710a9df9a69b97abaa3f938d00c304c1002c30e', (
         ('a+b+d for a,b in combinations(row,2)',
          'a+b for a,b in combinations(row,2)'),
         ('if len(row)>=2',
          'if len(row)>=4'),
     )),
    ('besselslack', 'window_slack(((1,3,11),(1,5),(3,7,9)),4)',
     'c6daf85a083656c23ae9ce48b287892c67ce300aa2db9d56d7d9d13a0b5c0088', (
         ('L*sum(2-t for t in deg.values())',
          'L*sum(3-t for t in deg.values())'),
         ('min(L,v-u)',
          'min(L,2*(v-u))'),
     )),
    ('besseldirect', 'window_direct(((1,3,11),(1,5),(3,7,9)),4)',
     'c6daf85a083656c23ae9ce48b287892c67ce300aa2db9d56d7d9d13a0b5c0088', (
         ('D[0]-L+1,D[-1]+1',
          'D[0],D[-1]+1'),
         ('a<=s<a+L',
          'a<s<a+L'),
     )),
    ('slice', 'slice_paths(101,range(1,101),2,3)',
     'ae26497826da034e6834463d3618b83fb218bcd457d6230f8f906c64dc142605', (
         ('bad.add(min(group))',
          'bad.add(max(group))'),
         ('todo.extend(w for w in adj[v] if w not in group)',
          'todo.extend(w for w in adj[v] if w in group)'),
         ('sign[u] = 0',
          'sign[u] = 1'),
     )),
    ('slots', 'stage_slots(31,range(1,13),(2,3,5,7))',
     'd5a1dd044da109e42f99a42d96b331924d9f53f69f78a1f86871b96660a04241', (
         ('tab[(u*p)%Y]',
          'tab[(u+p)%Y]'),
         ('if len(row)>=3',
          'if len(row)>=2'),
     )),
    ('ratios', 'ratios(301,((2,3),(2,5)))',
     '547079f1e396bec83b261d33fd4867e8d367f4e0810d8e3bc9820a749f2d75f6', (
         ('a*inv[b]%Y,b*inv[a]%Y',
          'b*inv[a]%Y,a*inv[b]%Y'),
         ('Y*(p-1)+1',
          'Y*(p-1)-1'),
     )),
    ('paritybox', 'sorted(parity_box(301,ratios(301,((2,3),(2,5))),2).items())',
     'c48c583c885e38aceae0177522411517555092c759251c3c677f7be62c505665', (
         ('u*g%Y,v*h%Y',
          'u*h%Y,v*h%Y'),
         ('a*b%Y,sa^sb',
          'a*b%Y,sa&sb'),
     )),
    ('anchor', 'tuple(anchor(301,tuple(parity_box(301,ratios(301,((2,3),(2,5))),i) for i in (0,1,2)),k,2) for k in (1,11,17,23))',
     '6cfa3341992f04d0910216fb81dd55252960d879b196c503ace8f80ebb84b4a3', (
         ('scale*(root*e%Y)+7',
          'scale*(root*e%Y)+77'),
         ('results[0][0]==results[2][0]',
          'results[0][0]!=results[2][0]'),
     )),
)


def mutation_runner():
    src = Path(__file__).read_bytes().decode("utf-8",errors="replace").split("# END PRODUCTION")[0]
    count = 0
    for name,expr,signature,tests in MUTATIONS:
        baseline = repr(eval(expr,globals())).encode("utf-8")
        need(hashlib.sha256(baseline).hexdigest()==signature,"fixture "+name)
        for old,new in tests:
            need(src.count(old)==1,"unique actual source "+name)
            env = {"__name__":"counterfactual"}
            exec(compile(src.replace(old,new),"<mutant>","exec"),env)
            env["CheckError"] = CheckError
            try:
                raw = repr(eval(expr,env)).encode("utf-8")
                need(hashlib.sha256(raw).hexdigest()==signature,"changed behavior")
            except CheckError:
                count += 1
                continue
            raise CheckError("surviving mutation "+name)
    return count


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    cases,charges,slacks = 0,0,0
    for mask in range(1<<10):
        xs = tuple(i+1 for i in range(10) if mask & (1 << i))
        if any(len(row)>2 for row in reps(xs).values()):
            continue
        for N in (3,5,10):
            n,e,counts = graph_regression(xs,N)
            cases += 1
            charges += sum(x[1] for x in counts)
            rows = sumrows(fibers(xs,N))
            for L in (1,3,8):
                val = window_slack(rows,L)
                need(val==window_direct(rows,L),"window identity")
                slacks += int(val>0)
    bb = tuple(4*5**i+j for i in range(5) for j in (0,1))
    need(graph_regression(bb,4000)[2]==((30,30),(30,30),(10,10)),"positive crown")
    Z = (0,1,4,5,100,107,120,127)
    row = sumrows(fibers(tuple(v+1 for v in Z),200))
    need(window_slack(row,13)==0 and len(set(e for rr in row for e in rr))==2,"zero Bessel slack")
    z = tuple(3*5**i+3*5**j for i,j in combinations(range(7),2))
    need(moment(z,4)==0 and moment(z,3)==comb(7,4),"single-fiber moment barrier")
    need(gram_bounds(1)==(Fraction(1,4),1) and gram_bounds(40)[0]>1,"envelope")
    for qs in ((0,1,7,4),(3,4,5),(1,1,1,4),(10,0,21,9,4),(6,7,12)):
        for k in (2,3,4):
            need(sum(comb(x,k) for x in qs)>=balanced(sum(qs),len(qs),k),"moment convexity")
    need(lane_regression(21,23,4096)==(21,21,1485),"matching AP")
    print("Original graph: frames",cases,"charges",charges,"positive window slacks",slacks)
    bigs = tuple(range(1,101))
    bad,c = slice_paths(101,bigs,2,3)
    cols = dict(c)
    full = stage_slots(101,bigs,(2,3,5))
    need(len(full)==100 and len(bad)==4 and len(cols)==96,"integer slot cut")
    need(all(len(z)==3 and (any(u in bad for u,p in z) or len({cols[u] for u,p in z})>=2) for z in full),"active slot")
    print("101-unit slice: 100 triple slots, 96/100 retained with two colors.")
    Y = 30*5**36+1
    trial = multi_receipt(Y,ratios(Y,((2,3),(2,5))),2)
    need(trial==(81,289,Fraction(169,289),7,81,324),"arithmetic parity-box receipt")
    print("Two synchronized pairs: box 81 to 289; best ratio 169/289; 324 shared-anchor checks.")
    for lo,hi,n,d,strict,weak,seq in ROOT_PLATEAUX_264:
        need(max(map(len,reps(seq).values()))<=2 and prefix_value(seq,hi)==Fraction(n,d),"witness")
        need(frontier(lo,n,d,1)==(strict,0),"strict plateau")
        need(frontier(hi,n,d,0)[1]==weak,"all optimal endpoint states")
    print("14 exact consecutive plateaux from 117 to 264; F261=3, F262=392/131, F264=98/33.")
    m = mutation_runner()
    need(m==52,"mutations")
    print("52 unique production mutations rejected. Original conjecture unresolved.")


if __name__=="__main__":
    main()
