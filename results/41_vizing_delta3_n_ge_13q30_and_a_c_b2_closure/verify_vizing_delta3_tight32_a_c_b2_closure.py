"""Independent bounded port-certificate replay. --case takes one JSON incidence record."""
import ast
import json
import sys
from itertools import combinations, combinations_with_replacement, product
from pathlib import Path

def hall_exact(ms):
    for k in range(1,len(ms)+1):
        for group in combinations(ms,k):
            union=0
            for m in group:union|=m
            if bin(union).count("1")<=k:return False
    return True

def quotient_hall(r,ms):
    components=[1<<i for i in range(r)]
    triples=[]
    for m in ms:
        if bin(m).count("1")==3:
            triples.append(m);continue
        hits=[z for z in components if z&m]
        if len(hits)!=2:return False
        components=[z for z in components if z not in hits]+[hits[0]|hits[1]]
    support=[sum(1<<i for i,z in enumerate(components) if z&m) for m in triples]
    return hall_exact(support)

def skeleton(r,x,y,pairs):
    """Named ports: direct first, then single low sleeves. Rows 0..r-1."""
    cols=x+y;t=r+len(cols)
    E=[(r+i,r+i+1) for i in range(0,len(x),2)]
    dirs=[];ordinary=[]
    for j,(typ,mask) in enumerate(cols):
        E.extend((u,r+j) for u in range(r) if mask>>u&1)
        if typ==0:ordinary.append(r+j)
        nd=3-int(typ==1)-int(typ==0)-int(j<len(x))-bin(mask).count("1")
        dirs.extend([r+j]*nd)
    d=len(dirs);shared=set()
    for i,j in pairs:
        E.extend(((ordinary[i],t),(ordinary[j],t)));shared.update((i,j));t+=1
    for i,v in enumerate(ordinary):
        if i not in shared:
            E.append((v,t));dirs.append(t);t+=1
    return tuple(E),tuple(dirs),d

def extend(E,P,w):
    size=1+max([-1]+[u for uv in E for u in uv]+list(P))
    flags=[0]*size
    for u,c in zip(P,w):
        if flags[u]&(1<<c):return False
        flags[u]|=1<<c
    pending=[(E,flags)]
    while pending:
        edges,state=pending.pop()
        if not edges:return True
        options=[7&~(state[u]|state[v]) for u,v in edges]
        key=min(range(len(edges)),key=lambda j:bin(options[j]).count("1"))
        u,v=edges[key];rest=edges[:key]+edges[key+1:]
        for b in (1,2,4):
            if options[key]&b:
                nxt=state[:];nxt[u]|=b;nxt[v]|=b;pending.append((rest,nxt))
    return False

def partitions(active,w,d):
    if not active:
        yield ();return
    i=active[0];others=active[1:]
    for p in partitions(others,w,d):yield ((i,),)+p
    for j in others:
        if ((i<d)==(j<d))!=(w[i]!=w[j]):continue
        for p in partitions(tuple(k for k in others if k!=j),w,d):yield ((i,j),)+p

def survives(w,B,d):
    for a,b in ((0,1),(1,2),(0,2)):
        active=tuple(i for i,c in enumerate(w) if c==a or c==b)
        for p in partitions(active,w,d):
            orbit={w}
            for block in p:
                orbit|={tuple(a+b-c if i in block else c for i,c in enumerate(z)) for z in orbit}
                if not orbit<=B:break
            else:break
        else:return False
    return True

def fixed_table(E,P,d):
    B={w for w in product(range(3),repeat=len(P)) if not extend(E,P,w)}
    raw=len(B)
    while B:
        new={w for w in B if survives(w,B,d)}
        if len(new)==len(B):break
        B=new
    return raw,B

def critical_edges(E,P,F):
    return tuple(j for j in range(len(E)) if not any(extend(E[:j]+E[j+1:],P,w) for w in F))

def boundary_counts(edges,ports,vmax):
    counts={}
    for colors in product(range(3),repeat=len(edges)):
        adj=[[] for _ in range(vmax+1)]
        for (u,v),c in zip(edges,colors):adj[u].append(c);adj[v].append(c)
        if not all(len(set(col))==len(col) for col in adj):continue
        options=[tuple(c for c in (0,1,2) if c not in adj[v]) for v in ports]
        for w in product(*options):counts[w]=counts.get(w,0)+1
    return counts

def charge(delta,t,k):
    return (2*k*(t-k-1),(t-2)*(delta-k))

def transfer(E,I,S):
    R={v for u,v in E if u in S and v in I}|{u for u,v in E if v in S and u in I}
    J=(I-R)|S
    return len(S)-len(R),sum(i not in J and j not in J for i,j in E)-sum(i not in I and j not in I for i,j in E)

# === END PRODUCTION CORE ===
class CheckError(RuntimeError):
    pass

def need(ok,why):
    if not ok:raise CheckError(why)

X1=((0,0),(0,1),(0,0),(0,1),(0,0),(2,1))
X2=((0,0),(0,1),(0,0),(0,1),(0,1),(2,0))
XC=((0,0),(0,1),(0,0),(0,1),(0,0),(0,2),(0,0),(0,2))
AC=(1,X1,(),((0,3),(1,2)))
AC2=(1,X2,(),((0,3),(1,2)))
CC=(2,XC,((0,3),),((0,3),(1,2),(4,7),(5,6)))
SEVEN=((0,1),(2,3),(0,4),(3,4),(1,5),(2,5),(1,6),(3,6))
BPAIR=((2,3),(4,5),(0,2),(0,4),(0,8),(1,3),(1,5),(1,8),(3,9),(4,9),(2,10))
CYCLE=((0,1),(1,2),(2,3),(3,4),(0,4))
MUT={
"hall_exact":[("range(1,len(ms)+1)","range(2,len(ms)+1)"),('count("1")<=k','count("1")<k')],
"quotient_hall":[("if len(hits)!=2:return False","if len(hits)!=2:return True"),("for z in components if z&m","for z in components if z==m")],
"skeleton":[("int(j<len(x))","int(j>len(x))"),("dirs.append(t);t+=1","dirs.append(v);t+=1")],
"extend":[("7&~(state[u]|state[v])","7&~state[u]"),("if flags[u]&(1<<c):return False","if flags[u]&(1<<c):continue")],
"partitions":[("!=(w[i]!=w[j])","==(w[i]!=w[j])"),("yield ((i,),)+p","yield p")],
"survives":[("((0,1),(1,2),(0,2))","((0,1),)"),("if not orbit<=B:break","if not orbit&B:break")],
"fixed_table":[("if not extend(E,P,w)","if extend(E,P,w)"),("if survives(w,B,d)","if not survives(w,B,d)")],
"critical_edges":[("if not any(extend(E[:j]+E[j+1:],P,w)","if any(extend(E[:j]+E[j+1:],P,w)"),("E[:j]+E[j+1:],P,w","E[:j]+E[j:],P,w")],
"boundary_counts":[("if c not in adj[v]","if c in adj[v]"),("counts.get(w,0)+1","counts.get(w,0)+2")],
"charge":[("2*k*(t-k-1)","2*k*(t-k)"),("(t-2)*(delta-k)","(t-1)*(delta-k)")],
"transfer":[("J=(I-R)|S","J=I|S"),("len(S)-len(R)","len(S)+len(R)")],
}

def fixtures(ns,f):
    g=ns[f]
    if f=="hall_exact":return tuple(g(ms) for ms in ((1,),(3,3),(3,5),(7,7,7)))
    if f=="quotient_hall":return tuple(g(4,m) for m in ((3,3,12),(3,5,10),(3,7,7),(7,11,14)))
    if f=="skeleton":return (g(*AC),g(*CC))
    if f=="extend":
        return tuple(g(((0,1),(1,2),(0,2)),p,w) for p in ((0,1,2),(0,0,1,2)) for w in product(range(3),repeat=len(p)))
    if f=="partitions":return tuple(tuple(g(tuple(range(4)),(0,1,0,1),d)) for d in range(5))
    if f=="survives":
        W=set(product(range(3),repeat=3))
        samples=[{w for w in W if w[0]==w[1] or w[2]==a} for a in range(3)]
        return tuple(g(w,B,d) for B in samples for w in sorted(B) for d in range(4))
    if f=="fixed_table":return tuple(g(CYCLE,p,d) for p,d in (((0,1,2),1),((0,1,1),0),((0,2,4),2)))
    if f=="critical_edges":
        e=((0,1),(1,2),(0,2));w={(0,0,1)}
        return g(e,(0,1,2),w)
    if f=="boundary_counts":return g(SEVEN,(0,2,6),6)
    if f=="charge":return tuple(g(5,t,k) for t in range(2,6) for k in range(1,t))
    if f=="transfer":return tuple(g(CYCLE,{0,2},s) for s in ({1},{3},{1,3}))
    raise CheckError("unknown core")
def audit():
    raw=Path(__file__).read_bytes()
    need(not raw.startswith(b"\xef\xbb\xbf") and b"\r" not in raw and max(map(len,raw.splitlines()))<=240,"format")
    src=raw.decode("utf-8");body=src.split("# === END PRODUCTION CORE ===",1)[0]
    for t in ast.walk(ast.parse(src,feature_version=(3,9))):
        need(not isinstance(t,(ast.Div,ast.Assert)) and type(t).__name__!="Match","syntax")
        need(not (isinstance(t,ast.Constant) and isinstance(t.value,float)),"float")
        need(not (isinstance(t,ast.Attribute) and t.attr=="bit_count"),"portability")
        need(not(isinstance(t,ast.BinOp) and isinstance(t.op,ast.Pow) and isinstance(t.right,ast.UnaryOp)),"exponent")
    core={x.name:x for x in ast.walk(ast.parse(body)) if isinstance(x,ast.FunctionDef)}
    need(set(core)==set(MUT),"AST ownership")
    count=0;anchors=set()
    for f,rows in MUT.items():
        ref=fixtures(globals(),f);segment=ast.get_source_segment(body,core[f])
        for a,b in rows:
            need(a!=b and a not in anchors and body.count(a)==segment.count(a)==1,"unique anchor "+f)
            anchors.add(a);env={};exec(compile(body.replace(a,b),"<mutant>","exec"),env)
            try:need(fixtures(env,f)==ref,"semantic discrepancy "+f)
            except CheckError:count+=1
            else:raise CheckError("survived "+f+" "+a)
    return count

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if len(sys.argv)>1:
        if len(sys.argv)!=3 or sys.argv[1]!="--case":raise CheckError("use --case JSON [r,x,y,pairs]")
        r,x,y,P=json.loads(sys.argv[2]);E,Z,d=skeleton(r,x,y,P);raw,F=fixed_table(E,Z,d)
        print(raw,len(F),sorted(F));return
    where=[]
    for r in range(1,6):
        cols=[m for m in range(1<<r) if bin(m).count("1") in (2,3)]
        n=good=0
        for ms in combinations_with_replacement(cols,r-1):
            q=quotient_hall(r,ms);need(q==hall_exact(ms),"quotient Hall");n+=1;good+=int(q)
        where.append((n,good))
    need(where==[(1,1),(1,1),(10,7),(220,128),(8855,4560)],"full independent quotient census")
    rays=boundary_counts(SEVEN,(0,2,6),6)
    bp=boundary_counts(BPAIR,(5,8,10),10)
    need(bp=={w:2 for w in product(range(3),repeat=3) if w[0]!=w[2]},"B free middle")
    for size in (2,3):
        relation=boundary_counts(((0,1),(1,2),(0,2)),tuple(range(size)),2)
        need(set(relation)=={w for w in product(range(3),repeat=size) if len(set(w))==size},"triangle star")
    need([rays.get(w,0) for w in product(range(3),repeat=3) if len(set(w))==3]==[3]*6,"crossed cap")
    print("two/three-column Hall quotient:",where,"; six rainbow lifts: 3 each; free-middle B triples: 18 x 2")
    stats=[]
    for inp in (AC,AC2,CC):
        E,P,d=skeleton(*inp);raw,F=fixed_table(E,P,d);stats.append((raw,len(F)))
    need(stats==[(132,66),(141,30),(60,24)],"true port traces")
    print("independent named port tables (initial, fixed):",stats)
    a2=(2,((0,0),(0,0),(0,1),(0,2),(0,1),(2,2)),((0,3),),((1,5),(3,4)))
    a4=(4,((0,1),(0,2),(0,4),(0,8),(0,4),(0,8)),((0,3),(0,5),(2,10)),((1,7),(2,5),(3,4)))
    for data,want in ((a2,(117,81,(0,9,10,13))),(a4,(9,9,(22,)))):
        E,P,d=skeleton(*data);raw,F=fixed_table(E,P,d)
        need((raw,len(F),critical_edges(E,P,F))==want,"true edge deletion")
    print("independent deletion witnesses: A2 (0,9,10,13); A4 (22,)")
    for D in range(3,7):
        for t in range(2,D+1):
            for k in range(1,t):
                a,b=charge(D,t,k);need(a<=b,"weighted VAL")
    need(charge(7,7,4)==(16,15),"D=7 obstruction")
    vals=[k for k in range(1,5) if charge(5,5,k)[0]==charge(5,5,k)[1]]
    need(vals==[3],"D=5 equality")
    for nt in range(3,6):
        edges=tuple(combinations(range(nt),2))
        for mask in range(1<<len(edges)):
            E=tuple(e for j,e in enumerate(edges) if mask>>j&1)
            deg=[sum(i in e for e in E) for i in range(nt)]
            if not all(v in (2,3) for v in deg):continue
            for z in range(1<<nt):
                I={j for j in range(nt) if z>>j&1}
                if any(a in I and b in I for a,b in E):continue
                T=tuple(sorted(set(range(nt))-I))
                for k in range(1,len(T)+1):
                    for ss in combinations(T,k):
                        S=set(ss)
                        if any(a in S and b in S for a,b in E):continue
                        R={i for i in I if any(tuple(sorted((i,s))) in E for s in S)}
                        excess,diff=transfer(E,I,S)
                        if not excess:need(diff==sum(deg[j]==2 for j in S)-sum(deg[j]==2 for j in R),"equal swap")
    k=audit()
    print("degree-charge window D=3..6; obstruction D=7; semantic mutations %d/%d"%(k,2*len(MUT)))
if __name__=="__main__":main()
