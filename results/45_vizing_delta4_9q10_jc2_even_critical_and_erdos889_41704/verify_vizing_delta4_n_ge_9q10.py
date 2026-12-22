import ast
import sys
from pathlib import Path
from itertools import combinations_with_replacement as cwr, permutations, product
from collections import defaultdict
from functools import lru_cache

class CheckError(RuntimeError):
    pass

def bases(r):
 pop=lambda m:bin(m).count('1')
 maps=[tuple(sum(1<<p[i] for i in range(r) if m>>i&1) for m in range(1<<r)) for p in permutations(range(r))]
 Y=[m for m in range(1<<r) if pop(m) in (2,3)]
 X=[m for m in range(1<<r) if pop(m)<=2]
 branches=list(cwr(X,2)); by=defaultdict(list)
 masks=[tuple(int(bool(a>>i&1))+int(bool(b>>i&1)) for i in range(r)) for a,b in branches]
 for j,m in enumerate(masks):by[m].append(j)
 for yy in cwr(Y,r-1):
  demand=tuple(4-sum(m>>i&1 for m in yy) for i in range(r))
  if sum(demand)>8:continue
  if any(tuple(sorted(p[m] for m in yy))<yy for p in maps):continue
  un=[0]
  for m in yy:un+=[m|v for v in un]
  if any(pop(m)<=pop(i) for i,m in enumerate(un) if i):continue
  st=[p for p in maps if tuple(sorted(p[m] for m in yy))==yy]
  for k,b in enumerate(branches):
   for j in by.get(tuple(a-u for a,u in zip(demand,masks[k])),()):
    if j<k:continue
    bs=(b,branches[j])
    if any(tuple(sorted(tuple(sorted(p[m] for m in br)) for br in bs))<bs for p in st):continue
    yield yy,bs
def inp(r,yy,bs,P):
 X=tuple(m for a in bs for m in a);arr=X+yy
 edges=[(r,r+1),(r+2,r+3)];t=r+len(arr)
 for i,m in enumerate(arr):
  edges.extend((j,r+i) for j in range(r) if m>>j&1)
 for j in range(2):
  edges.extend(((r+2*j,t),(r+2*j+1,t)));t+=1
 dirs=tuple(r+i for i,m in enumerate(arr) for _ in range(3-int(i<4)-bin(m).count('1')))
 for i,j in P:
  edges.extend(((r+4+i,t),(r+4+j,t)));t+=1
 S=[i for i in range(len(yy)) if not any(i in e for e in P)]
 for j,i in enumerate(S):edges.append((r+4+i,t+j))
 return tuple(edges),dirs+tuple(range(t,t+len(S))),len(dirs)

def color(E,P,w):
    verts=1+max([v for edge in E for v in edge]+list(P))
    seen=[0]*verts
    for u,c in zip(P,w):
        if seen[u] & (1<<c):return False
        seen[u]|=1<<c
    stack=[(E,tuple(seen))]
    while stack:
        edges,used=stack.pop()
        if not edges:return True
        opts=[15 & ~(used[a]|used[b]) for a,b in edges]
        j=min(range(len(edges)),key=lambda i:bin(opts[i]).count("1"))
        u,v=edges[j]
        for b in (1,2,4,8):
            if opts[j]&b:
                row=list(used);row[u]|=b;row[v]|=b
                stack.append((edges[:j]+edges[j+1:],tuple(row)))
    return False

def strip4(W,d):

 while W:
  new=set()
  for w in W:
   for i,x in enumerate(w):
    for c in range(4):
     if x==c:continue
     v=list(w);v[i]=c
     if name(tuple(v)) in W:continue
     for j,t in enumerate(w):
      if j==i or t not in (c,x) or ((i<d)==(j<d))!=(t!=x):continue
      v[j]=x+c-t
      if name(tuple(v)) in W:break
      v[j]=t
     else:break
    else:continue
    break
   else:new.add(w)
  if W==new:break
  W=new
 return W
def pars(n,start=0):
 if start==n:
  yield ();return
 for p in pars(n,start+1):
  yield p
  used={i for ab in p for i in ab}
  for j in range(start+1,n):
   if j not in used:
    yield ((start,j),)+p
@lru_cache(None)
def name(w):
 seen={};return tuple(seen.setdefault(c,len(seen)) for c in w)

def layers(budget):
    rows=[]
    for h in range(3,budget//8+1):
        for c in range(budget//6+1):
            for u in range(budget//2+1):
                if 8*h+6*c+2*u == budget:
                    rows.append((h,c,u))
    return tuple(rows)

def accounting(a,b,e,f,y,z,h):
    # I has a,b,e vertices of degrees 2,3,4; T has f,y,z. Return concrete slack.
    q=a+b+e-f-y-z
    if 2*a+3*b+4*e+2*h != 2*f+3*y+4*z:return None
    s=2*z+y-4*a-3*b
    return (q,s,4*h+3*(2*f+y)+b+s)

def treebins(r):
    # All labelled trivalent row trees via Prufer. Canonicalize final decorated trees jointly.
    # Independent small census without demanding a choice of tree representatives.
    if r==1:
        trees={()}
    else:
        trees=set()
        for code in product(range(r),repeat=r-2):
            if any(code.count(k)>2 for k in range(r)):continue
            left=set(range(r));edges=[]
            for j,k in enumerate(code):
                x=min(left-set(code[j:]));left.remove(x);edges.append(tuple(sorted((x,k))))
            edges.append(tuple(sorted(left)));trees.add(tuple(sorted(edges)))
    maps=tuple(permutations(range(r)));out=[]
    while trees:
        t=min(trees)
        stab=[]
        for p in maps:
            img=tuple(sorted(tuple(sorted((p[a],p[b]))) for a,b in t))
            trees.discard(img)
            if img==t:stab.append(p+(-1,))
        labs=tuple([-1]*(6-r)+[i for i in range(r) for _ in range(3-sum(i in e for e in t))])
        pairings=set()
        for P in pars(8):
            if len(P)==4:
                B=tuple(sorted(tuple(sorted((labs[a],labs[b]))) for a,b in P));pairings.add(B)
        for B in sorted(pairings):
            if all(tuple(sorted(tuple(sorted((p[a],p[b]))) for a,b in B))>=B for p in stab):
                out.append((t,B))
    return tuple(out)

def cyclebase():
    rows=tuple((i,j) for i in range(4) for j in range(i+1,4))
    edges=[(i,7+j) for j,p in enumerate(rows) for i in p]
    for i in range(3):
        edges.extend(((4+i,7+i),(4+i,12-i)))
    return tuple(sorted(edges))

def kernel_census(r):
    stats=[0]*9
    for yy,bs in bases(r):
        stats[0]+=1
        for P in pars(r-1):
            e,ps,d=inp(r,yy,bs,P)
            W={name(w) for w in product(range(4),repeat=len(ps))}
            B={w for w in W if not color(e,ps,w)}
            # Count initially bad S4 orbits as well as surviving words / ports.
            stats[1+len(ps)//2]+=1
            stats[4+len(ps)//2]+=len(B)
            stats[7]+=len(strip4(B,d))
            stats[8]+=int(B==W)
    return tuple(stats)
# END MATH
REF=((1,0,0,1,0,0,1,0,0),(3,0,0,3,0,0,5,0,0),(12,0,12,12,0,1,5,0,0),(38,0,114,38,0,0,0,0,0),(88,264,528,88,0,0,0,0,0))
def demand(v,s):
    if not v:raise CheckError(s)

def test_cap():
    W=set(product(range(3),repeat=4));good=set()
    # Around the four terminals, each old edge joins 0,1 or 2,3.
    for w in W:
        for a,b in product(range(3),repeat=2):
            if a in w[:2] or b in w[2:]:continue
            m=tuple(3-y-(a if j<2 else b) for j,y in enumerate(w))
            if m[0]!=m[2] and m[1]!=m[3]:good.add(w)
    cap={w for w in W if w[0]!=w[2] and w[1]!=w[3] and {w[0],w[2]}=={w[1],w[3]}}
    demand(len(cap)==12 and cap<=good,"crossed cap")
    demand({name(w) for w in W-good}=={(0,0,1,2),(0,1,0,1),(0,1,0,2),(0,1,2,1),(0,1,2,2)},"old six-cycle complement")

def test_base():
    edges=cyclebase();N=[{v if x==j else x for x,v in edges if x==j or v==j} for j in range(13)]
    demand([len(a) for a in N]==[3]*4+[2]*3+[3]*6,"base degrees")
    demand(all(x<7<=y for x,y in edges) and max(len(a&b) for i,a in enumerate(N) for b in N[i+1:])==1,"bipartite, no C4")
    for u,v in edges:
        S={u}
        for unused in range(13):
            for x,y in set(edges)-{(u,v)}:
                if x in S or y in S:S.update((x,y))
        demand(len(S)==13,"base bridge")

def test_integer():
    for a,b,e,f,y,z,h in product(range(4),repeat=7):
        if 2*a+3*b+4*e+2*h==2*f+3*y+4*z:
            q,s,t=accounting(a,b,e,f,y,z,h)
            demand(t==a+b+e+f+y+z-9*q and s==2*(f+y+z)-(2*f+y)-4*a-3*b,"weighted identity")
    # Reconstruct tight triples from the two original cubic side equations at q=1,2,3 (symbolic proof in text).
    for q in range(1,4):
        n=13*q+32;T=(n-q)//2;I=n-T;got=set()
        for a,c in product(range(I+1),range(T+1)):
            v=3*T-c-(3*I-a)
            if v%2 or v<6:continue
            u=(T-c)-2*a
            if u>=0:got.add((v//2,c,u))
        demand(got==set(layers(32))=={(3,0,4),(3,1,1),(4,0,0)},"direct cubic side equations")

def test_probes(E,f):
    g=E[f]
    if f=="bases":return tuple(tuple(g(r)) for r in (2,3,4))
    if f=="inp":return tuple(g(3,y,b,P) for y,b in bases(3) for P in ((),((0,1),)))
    if f=="color":
        es=((0,1),(1,2),(2,3),(0,3),(0,2));p=(0,1,1,2,3,3)
        return tuple(g(es,p,w) for w in product(range(3),repeat=len(p)))
    if f=="strip4":
        W={name(w) for w in product(range(4),repeat=4)}
        zz=[{w for w in W if w[i]==w[j] or w[k]==w[l]} for i,j,k,l in permutations(range(4))]
        return tuple(tuple(sorted(g(z,d))) for z in zz for d in range(5))
    if f=="pars":return tuple(sorted(g(5)))
    if f=="name":return tuple(g(w) for w in product(range(3),repeat=3))
    if f=="layers":return tuple(g(k) for k in range(24,45))
    if f=="accounting":return tuple(g(*x) for x in product(range(2),repeat=7))
    if f=="treebins":return tuple(g(r) for r in (2,3,4))
    if f=="cyclebase":return g()
    if f=="kernel_census":return tuple(g(r) for r in (1,2,3))
    raise CheckError("unknown production kernel")

MUT={
"bases":[("pop(m) in (2,3)","pop(m)==2"),("if j<k:continue","if j<=k:continue")],
"inp":[("(r+2*j+1,t)","(r+2*j,t)"),("range(3-int(i<4)-bin(m)","range(2-int(i<4)-bin(m)")],
"color":[("used[a]|used[b]","used[a]"),("if seen[u] & (1<<c):return False","if seen[u] & (1<<c):continue")],
"strip4":[("((i<d)==(j<d))!=(t!=x)","((i<d)==(j<d))==(t!=x)"),("if name(tuple(v)) in W:break","if False:break")],
"pars":[("if j not in used:","if j in used:"),("  yield p\n","  if p:yield p\n")],
"name":[("seen.setdefault(c,len(seen))","seen.setdefault(c,c)"),("len(seen)) for c in w","len(seen)+1) for c in w")],
"layers":[("8*h+6*c+2*u","8*h+4*c+2*u"),("range(3,budget//8+1)","range(4,budget//8+1)")],
"accounting":[("2*a+3*b+4*e+2*h","2*a+3*b+4*e+h"),("s=2*z+y-4*a-3*b","s=2*z+y-4*a-2*b")],
"treebins":[("if len(P)==4:","if len(P)==3:"),("for p in stab):","for p in stab if p==tuple(range(r))+(-1,)):")],
"cyclebase":[("(4+i,12-i)","(4+i,11-i)"),("for i in p]","for i in p[:1]]")],
"kernel_census":[("stats[0]+=1","stats[0]+=2"),("stats[4+len(ps)//2]+=len(B)","stats[4+len(ps)//2]+=int(not B)")],
}

def test_mutations():
    raw=Path(__file__).read_bytes();body=raw.decode("utf-8").split("# END MATH",1)[0]
    core={x.name:x for x in ast.walk(ast.parse(body)) if isinstance(x,ast.FunctionDef)}
    demand(set(core)==set(MUT),"AST coverage")
    count=0
    for f,xx in MUT.items():
        ref=test_probes(globals(),f)
        segment=ast.get_source_segment(body,core[f])
        for a,b in xx:
            demand(body.count(a)==1 and segment.count(a)==1,"anchor: "+f+" "+a)
            env={};exec(compile(body.replace(a,b),"<production mutant>","exec"),env);env["CheckError"]=CheckError
            try:
                demand(test_probes(env,f)==ref,"semantic regression: "+f)
            except CheckError:
                count+=1
            else:raise CheckError("survived: "+f+" "+a)
    return count

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw=Path(__file__).read_bytes()
    demand(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and max(map(len,raw.splitlines()))<=240,"source format")
    for t in ast.walk(ast.parse(raw.decode("utf-8"))):
        demand(not isinstance(t,(ast.Assert,ast.Div)) and type(t).__name__!="Match","integer/3.9 syntax")
        demand(not (isinstance(t,ast.Constant) and isinstance(t.value,float)),"integer constants")
        demand(not (isinstance(t,ast.Attribute) and t.attr=="bit_count"),"bit count portability")
        demand(not (isinstance(t,ast.BinOp) and isinstance(t.op,ast.Pow) and isinstance(t.right,ast.UnaryOp)),"negative exponent")
    test_base();test_cap();test_integer()
    rows=tuple(kernel_census(r) for r in range(1,6))
    demand(rows==REF,"complete four-valent Hall library")
    forest=tuple(treebins(r) for r in range(1,7))
    pairs=tuple((len(row),sum(all(a!=b or a<0 for a,b in B) for t,B in row)) for row in forest)
    demand(pairs==((2,1),(5,3),(7,4),(23,13),(34,18),(63,33)),"matched four-edge trees")
    k=test_mutations()
    print("cubic 32-layer triples: (3,0,4) (3,1,1) (4,0,0); four-edge matching trees:",pairs)
    print("quartic four-port census:",rows)
    print("quartic tight layer closed; crossed cap 12 labelled words; production mutants:",k)
if __name__=="__main__":main()
