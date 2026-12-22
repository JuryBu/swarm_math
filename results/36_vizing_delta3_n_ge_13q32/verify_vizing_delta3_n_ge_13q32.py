# Standalone finite checks for the five-port reductions and the final one-row lift.
import ast
import hashlib
import itertools
import sys
from functools import lru_cache
from pathlib import Path

class CheckError(Exception):
    pass

def canonical(w):
    seen = []
    ans = []
    for c in w:
        if c not in seen:
            seen.append(c)
        ans.append(seen.index(c))
    return tuple(ans)

def edge_ok(edges, ports, w):
    n = 1 + max(list(ports) + [i for e in edges for i in e])
    used = [0]*n
    for u,c in zip(ports,w):
        if used[u] & (1<<c):
            return False
        used[u] |= 1<<c
    stack = [(edges,tuple(used))]
    while stack:
        es,used = stack.pop()
        if not es:
            return True
        ds = [(7 & ~(used[u] | used[v])) for u,v in es]
        k = min(range(len(es)),key=lambda j: bin(ds[j]).count("1"))
        u,v = es[k]
        for c in (1,2,4):
            if ds[k] & c:
                arr = list(used)
                arr[u] |= c
                arr[v] |= c
                stack.append((es[:k]+es[k+1:],tuple(arr)))
    return False

def partners(w,d,i,a,b):
    out = set()
    cand = [None] + [j for j in range(len(w)) if i!=j and w[j] in (a,b) and ((w[i]!=w[j]) != ((i<d)!=(j<d)))]
    for j in cand:
        v = list(w)
        v[i] = a+b-w[i]
        if j is not None:
            v[j] = a+b-w[j]
        out.add(canonical(v))
    return out

def strip(B,d):
    while B:
        new = set()
        for w in B:
            keep = True
            for a,b in itertools.combinations(range(3),2):
                for i in range(len(w)):
                    if w[i] in (a,b) and not (partners(w,d,i,a,b) & B):
                        keep = False
                        break
                if not keep:
                    break
            if keep:
                new.add(w)
        if new==B:
            break
        B = new
    return B

def five_sleeves(w):
    for col in range(3):
        for sel in itertools.combinations(range(5),2):
            if all(w[j]!=col for j in sel) and sum(w[j]!=col for j in range(5) if j not in sel)<=1:
                return True
    return False

def matchgate(w,special):
    for i,j in itertools.combinations(range(1,5),2):
        if special and (i,j)==(1,2):
            continue
        if any(w[k]==w[0] for k in range(1,5) if k not in (i,j)):
            continue
        if int(w[i]!=w[0])+int(w[j]!=w[0]) <= 1:
            return True
    return False

def square(w):
    for y,p,q in itertools.permutations(range(3)):
        if p==w[3] or q==w[4]:
            continue
        for a,b in itertools.permutations(set(range(3))-{w[0]}):
            for c,d in itertools.permutations(set(range(3))-{y}):
                if a==c or b==d:
                    continue
                if 3-a-c!=w[1] and 3-b-d!=w[2]:
                    return True
    return False

def blocks(active):
    if not active:
        yield ()
        return
    a=active[0]
    for p in blocks(active[1:]):
        yield ((a,),)+p
    for j in range(1,len(active)):
        b=active[j]
        for p in blocks(active[1:j]+active[j+1:]):
            yield ((a,b),)+p

def defense(w,a,b,B):
    active = tuple(i for i,c in enumerate(w) if c in (a,b))
    for parts in blocks(active):
        yes = True
        for signs in itertools.product((0,1),repeat=len(parts)):
            t = list(w)
            for s,g in zip(signs,parts):
                if s:
                    for i in g:
                        t[i] = a+b-w[i]
            if tuple(t) not in B:
                yes = False
                break
        if yes:
            return True
    return False

def interior(B):
    sizes = [len(B)]
    while B:
        nxt={w for w in B if all(defense(w,a,b,B) for a,b in itertools.combinations(range(3),2))}
        if nxt == B:
            break
        B=nxt
        sizes.append(len(B))
    return tuple(sizes)

def hall_rows():
    found=set()
    for n in range(1,5):
        for f in range(min(2,n)+1):
            # f forbidden sleeve leaves; other low neighbours have capacity at most two.
            for low in itertools.product(range(n-f),repeat=n-f):
                if any(low.count(x)>2 for x in low):
                    continue
                l=len(set(low))
                k=n-1-l
                if k<0:
                    continue
                choices=tuple(itertools.combinations(range(k+1),2))
                for edges in itertools.combinations_with_replacement(choices,n):
                    deg=[sum(j in e for e in edges) for j in range(k+1)]
                    if deg[0]>2 or max(deg[1:]+[0])>3:
                        continue
                    found.add((n,f,l,tuple(deg)))
    return tuple(sorted(found))

def count_ports(r,m,h):
    # Inclusion-exclusion for h forbidden disjoint pairs among r+2 sleeve sites.
    from math import comb, factorial
    n=r+2
    count=0
    for j in range(min(m,h)+1):
        t=m-j
        if n-2*j>=2*t:
            count+=(-1)**j*comb(h,j)*comb(n-2*j,2*t)*factorial(2*t)//((2**t)*factorial(t))
    return count
def shapes(n):
    path=tuple((i,i+1) for i in range(n-1))
    if n<=3:
        return (path,)
    if n in (4,5):
        arm=((0,1),(0,2),(0,3))+tuple((i,i+1) for i in range(3,n-1))
        return (path,arm)
    raise CheckError("tree size outside certified small bound")

@lru_cache(8192)
def fill_direct(room,grp,dirs,allowed):
    rule=set(allowed);stack=[(0,0,0,0)];total=0
    masks=[m for m in range(64) if all(dirs[i]!=dirs[j] and (dirs[i]^1)!=dirs[j] for i,j in itertools.combinations([j for j in range(6) if m>>j&1],2))]
    while stack:
        i,used,A,B=stack.pop()
        if i==len(room):
            a=[k for k in range(6) if A>>k&1];b=[k for k in range(6) if B>>k&1]
            if A and (B or 1 not in grp) and all(((1<<j)|(1<<k)) in rule for j in a for k in b) and (B or all((1<<j) in rule for j in a)):
                total+=1
            continue
        for m in masks:
            if m&used or bin(m).count("1")!=room[i]:
                continue
            stack.append((i+1,used|m,A|(m if grp[i]==0 else 0),B|(m if grp[i]==1 else 0)))
    return total

def fixed_all(E,p,grp,dirs,allowed):
    n=len(p);vertices=range(n)
    options=[S for k in range(3) for S in itertools.combinations(vertices,k) if {p[i] for i in S}==set(S)]
    base=tuple(3-sum(i in e for e in E) for i in vertices)
    total=0
    for U in options:
        for V in options:
            room=tuple(base[i]-(i in U)-(i in V) for i in vertices)
            if min(room)<0 or sum(room)>6 or any(room[i] and p[i]!=i for i in vertices):
                continue
            total+=fill_direct(room,grp,dirs,allowed)
    return total

def burnside(ns,dirs,allowed):
    group=tuple(j for j,n in enumerate(ns) for _ in range(n));N=len(group)
    result=0
    for ts in itertools.product(*(shapes(k) for k in ns)):
        if len(ns)==2 and ns[0]==ns[1] and ts[1]<ts[0]:
            continue
        off=0;es=[]
        for n,T in zip(ns,ts):
            es.extend((a+off,b+off) for a,b in T);off+=n
        E=set(es);num=den=0
        for p in itertools.permutations(range(N)):
            if any(tuple(sorted((p[a],p[b]))) not in E for a,b in es):
                continue
            den+=1;num+=fixed_all(es,p,group,dirs,allowed)
        if num%den:
            raise CheckError("nonintegral orbit sum")
        result+=num//den
    return result
# END PRODUCTION
E0=((0,1),(2,3),(4,5),(1,6),(3,6),(5,6),(0,7),(1,8),(2,9),(7,10),(9,11),(12,4),(12,10),(12,11))
P0=(0,2,3,4,5,10,11,8)
def witness(g,which):
    prod=itertools.product
    dirs=(0,2,3,4,4,5)
    allow=(8,9,10,12,16,17,18,20,24,32,33,34,36,40,48)
    if which=="shapes":
        return tuple(g[which](n) for n in range(1,6))
    if which=="fill_direct":
        return tuple(g[which](room,(0,1),dirs,allow) for room in prod(range(4),repeat=2))
    if which=="fixed_all":
        return tuple(g[which](((0,1),),p,(0,0,1),dirs,allow) for p in ((0,1,2),(1,0,2)))
    if which=="burnside":
        return tuple(g[which](ns,dirs,allow) for ns in ((1,),(2,),(2,2),(1,3),(1,4)))
    if which=="canonical":
        return tuple(g[which](w) for w in prod(range(3),repeat=3))
    if which=="edge_ok":
        es=((0,1),(1,2),(2,3),(3,0))
        return tuple(g[which](es,(0,1,2,3),w) for w in prod(range(3),repeat=4))
    if which=="partners":
        w=(0,1,0,1,2)
        return tuple(sorted(g[which](w,d,i,0,1)) for d in range(6) for i in range(4))
    if which=="strip":
        q=(0,1,2)
        words={canonical(w) for w in prod(q,repeat=4)}
        sets=[words-{(0,0,0,0)},words-{(0,0,1,1),(0,1,0,1)}, {(0,1,1,2),(0,0,1,2)}, {(0,0,1,1),(0,1,0,1),(0,1,1,0),(0,0,0,0)}]
        return tuple(sorted(g[which](B,d)) for B in sets for d in range(5))
    if which=="five_sleeves":
        return tuple(g[which](w) for w in prod(range(3),repeat=5))
    if which=="matchgate":
        return tuple(g[which](w,s) for w in prod(range(3),repeat=5) for s in (False,True))
    if which=="square":
        return tuple(g[which](w) for w in prod(range(3),repeat=5))
    if which=="blocks":
        return tuple(sorted(g[which]((0,1,2,3,4))))
    if which=="defense":
        w=(0,0,0,1,2)
        B={v for v in prod(range(3),repeat=5) if v[1]==v[2] or v[3]==v[4]}
        return tuple(g[which](v,a,b,B) for v in sorted(B) for a,b in itertools.combinations(range(3),2))
    if which=="interior":
        W=set(prod(range(3),repeat=5))
        return tuple(g[which]({w for w in W if not matchgate(w,s) and not (sq and square(w))}) for s,sq in ((False,False),(True,False),(True,True)))
    if which=="hall_rows":
        return g[which]()
    if which=="count_ports":
        return tuple(g[which](r,m,h) for r in (6,7) for m in range(5) for h in range(4))
    raise CheckError("unknown probe "+which)
def digest(v):
    return hashlib.sha256(repr(v).encode("ascii")).hexdigest()
def check_inventory():
    cases=(((0,2,3,4,4,5),(8,9,10,12,16,17,18,20,24,32,33,34,36,40,48)),
           ((0,3,3,4,4,5),(8,9,10,12,16,17,18,20,32,33,34,36)),
           ((0,1,2,3,4,5),(3,5,6,9,10,12,17,18,20,24,33,34,36,40,48)),
           ((0,1,2,3,5,5),(3,5,10,12,17,18,20,24,33,34,36,40,48)))
    rows=[]
    for d,allow in cases:
        one=sum(burnside((n,),d,allow) for n in range(1,6)) if any(bin(i).count("1")==1 for i in allow) else 0
        two=sum(burnside((i,j),d,allow) for i,j in itertools.combinations_with_replacement(range(1,6),2) if i+j<=6)
        rows.append((one,two))
    return rows

REF={
    "canonical":"0be95685032445591fa0e9673260610f2dd0538c43685d35a5b5141a4d2c5cab",
    "edge_ok":"4a3e489ab9641d35338a5cc513b9e3052590eac99435379a8e7f209cccd18b96",
    "partners":"d16122cc5bce2e08a6c5735b4146d2a544fbedf1018a1dc06cffe558ac09d230",
    "strip":"d2b30e92112588dfbdde8ff6cbe2fc15662fb4d22c7434d1ddf19116f919ea41",
    "five_sleeves":"3962378e42a29dfc2aaa241d2981f60e29daa47ab527f2139213855f2b8ee16d",
    "matchgate":"47ea4e0f8387dec6c83845f17620cc1eccd917220293da9b814951c332f85f7d",
    "square":"028b4a784ce27c8abf0d6d3688d596f479e0bec9a47a6d050e9961d877eaf176",
    "blocks":"29f9c94124f3cc5cefe7b531266d46f9121ca9320eb99402c54beb3b5c4e5abc",
    "defense":"deb892821fcad83ec4dec6caa7a494ee390234ade706f50bfafe68d8d889bb90",
    "interior":"c9e4b1c82a5880901f1d55a22b06b838cb51f9696780d07980a492b161974afe",
    "hall_rows":"99971d72c9dfce728630f6b9e63e6faccea926f8c3506559e62e5b0f2ec15aae",
    "count_ports":"88b2a7cbe899b4809ffda403386b886cf31db434f577fa9ff7779c1ed1f4c32e",
    "shapes":"7b8eda0060a05cd225935d312d149f374d1211b6df4dde9465f0418d629aaeed",
    "fill_direct":"020fa022312d2ea28c759cb4f22cd8c687bbed1811f8ac4b6e6cf35d30d20c75",
    "fixed_all":"2d163c2264040aae86a63c91257cbd9907e46194cb3aae5a4e993a321838e3f9",
    "burnside":"210de73cf11f12a1f4be17b76efd262d49c6bd9010edfb06a041b4258f16be6a",
}
MUT=[
    ("canonical","ans.append(seen.index(c))","ans.append(c)","if c not in seen:","if c in seen:\n            seen.insert(0,c)\n        if c not in seen:"),
    ("edge_ok","7 & ~(used[u] | used[v])","7 & ~used[u]","arr[v] |= c","arr[v] |= 0"),
    ("partners","if i!=j and w[j]","if i==j and w[j]","((i<d)!=(j<d))","((i<d)==(j<d))"),
    ("strip","and not (partners","and (partners","if keep:\n                new.add(w)","if not keep:\n                new.add(w)"),
    ("matchgate","(i,j)==(1,2)","(i,j)==(1,3)","int(w[j]!=w[0]) <= 1","int(w[j]!=w[0]) <= 0"),
    ("square","p==w[3] or q==w[4]","p==w[3] and q==w[4]","3-a-c!=w[1] and 3-b-d!=w[2]","3-a-c!=w[1] or 3-b-d!=w[2]"),
    ("blocks","for j in range(1,len(active)):","for j in range(2,len(active)):","yield ((a,),)+p","yield p"),
    ("defense","if tuple(t) not in B:","if tuple(t) in B:","if s:\n                    for i in g:","if not s:\n                    for i in g[:1]:"),
    ("interior","if all(defense(w,a,b,B)","if any(defense(w,a,b,B)","sizes.append(len(B))","sizes.append(len(nxt)+1)"),
    ("hall_rows","if deg[0]>2 or max","if deg[0]>1 or max","if any(low.count(x)>2 for x in low):","if any(low.count(x)>1 for x in low):"),
    ("count_ports","for j in range(min(m,h)+1):","for j in range(1):","factorial(2*t)//((2**t)*factorial(t))","factorial(2*t)//(2**t)"),
    ("five_sleeves","sum(w[j]!=col for j in range(5) if j not in sel)<=1","sum(w[j]!=col for j in range(5) if j not in sel)<=0","all(w[j]!=col for j in sel)","all(w[j]==col for j in sel)"),
    ("shapes","if n<=3:","if n<=4:","return (path,arm)","return (arm,)"),
    ("fill_direct","if m&used or bin(m)","if not m&used or bin(m)","dirs[i]!=dirs[j] and (dirs[i]^1)!=dirs[j]","dirs[i]!=dirs[j] or (dirs[i]^1)!=dirs[j]"),
    ("fixed_all","options=[S for k in range(3)","options=[S for k in range(2)","3-sum(i in e for e in E)","2-sum(i in e for e in E)"),
    ("burnside","result+=num//den","result+=num","if any(tuple(sorted((p[a],p[b]))) not in E for a,b in es):","if p!=tuple(range(N)):"),
]
def require(v,tag):
    if not v:raise CheckError(tag)
def check_probe(env,name):
    require(digest(witness(env,name))==REF[name],name)
def mutations():
    raw=Path(__file__).read_bytes()
    require(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and max(map(len,raw.splitlines()))<=240,"source format")
    src=raw.decode("utf-8").split("# END PRODUCTION",1)[0]
    tree=ast.parse(src)
    funcs={x.name:x for x in ast.walk(tree) if isinstance(x,(ast.FunctionDef,ast.AsyncFunctionDef))}
    require(set(funcs)=={row[0] for row in MUT}==set(REF),"AST production coverage")
    alltree=ast.parse(raw.decode("utf-8"))
    for t in ast.walk(alltree):
        require(not isinstance(t,ast.Assert) and not (isinstance(t,ast.Constant) and isinstance(t.value,float)),"noninteger or assert")
        require(not (isinstance(t,ast.Attribute) and t.attr=="bit_count") and type(t).__name__!="Match","post-3.9")
        require(not (isinstance(t,ast.BinOp) and isinstance(t.op,ast.Pow) and isinstance(t.right,ast.UnaryOp)),"negative power")
    killed=0
    for f,old,new,old2,new2 in MUT:
        check_probe(globals(),f)
        owner=ast.get_source_segment(src,funcs[f])
        for a,b in ((old,new),(old2,new2)):
            require(src.count(a)==1 and owner.count(a)==1,"nonunique anchor "+f)
            env={}
            exec(compile(src.replace(a,b),"<production mutation>","exec"),env)
            env["CheckError"] = CheckError
            try:
                check_probe(env,f)
            except CheckError:
                killed+=1
            else:
                raise CheckError("surviving mutation "+f)
    require(killed==2*len(funcs),"mutation coverage count")
    return killed
def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    W=set(itertools.product(range(3),repeat=5))
    req=interior({w for w in W if not five_sleeves(w)})
    require(req==(33,0),"five sleeves")
    require(witness(globals(),"interior")==((75,0),(87,18),(45,0)),"one direct and four sleeves")
    require(hall_rows()==((2,2,0,(2,2)),(4,2,1,(2,3,3))),"Hall shapes")
    worlds={canonical(w) for w in itertools.product(range(3),repeat=8)}
    bad={w for w in worlds if not edge_ok(E0,P0,w)}
    remaining=strip(bad,7)
    supp={sum((c==w[-1])<<j for j,c in enumerate(w[:-1])) for w in remaining}
    require((len(worlds),len(bad),len(remaining),len(supp))==(1094,727,42,21),"last lift cardinalities")
    require({bin(x).count("1") for x in supp}=={3},"last lift support")
    for r,F,T in ((6,(1008,8904,9175,1255),(20342,538557,3819475,7224170,1708190)),(7,(1377,13179,15218,2545),(32319,1112234,11163185,35566675,25495365))):
        require(tuple(sum(z*count_ports(r,m,h) for h,z in enumerate(F)) for m in range(5))==T,"topology")
    require(check_inventory()==[(306,10032),(306,969),(0,60841),(0,18634)],"independent orbit census")
    killed=mutations()
    print("five-port gates: 33->0; 75->0; square 45->0")
    print("Burnside placements: 306/10032, 306/969, 0/60841, 0/18634")
    print("last lift: 1094 orbits / 727 initially bad / 42 surviving / 21 triple roots")
    print("topology denominators: 13310734 + 73369778; mutations:",killed)
if __name__=="__main__":
    main()
