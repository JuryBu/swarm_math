# -*- coding: utf-8 -*-
"""Lovasz 360-vertex non-Cayley. Offline deterministic verifier. No third-party imports."""
import ast
import base64
import hashlib
import itertools
import json
import math
import sys
import zlib
from collections import Counter
from pathlib import Path


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


# KERNEL START
def matching(n, step, hole):
    m = [None] * n
    m[hole] = hole
    for j in range(1, n, 2):
        u = (hole + step*j) % n
        v = (u + step) % n
        m[u], m[v] = v, u
    return m


def alternating(m, w, x, y):
    z, seen = x, {x}
    for j in range(len(m)-1):
        z = (w if j % 2 == 0 else m)[z]
        if z in seen:
            return False
        seen.add(z)
    return z == y


def boxcount(k, y):
    n = k*k + 1
    t = k//2
    width = t*(k-1)
    d = ((y+k-2)*((n+1)//2)) % n
    return sum((d+k*s) % n < width for s in range(width))


def lower(t):
    return (t-1)*(t-1)


def upper(t):
    return t*t


def bad_bound(k, ends):
    n = k*k+1
    periods = 2*k+3
    anchors = (n+periods-1)//periods
    return max(0, (anchors-ends+1)//2)


def squares(n, k, m, w):
    return [z for z in range(n) if m[z] == (z+1)%n and m[(z+k)%n] == (z+k+1)%n
            and w[z] == (z+k)%n and w[(z+1)%n] == (z+1+k)%n]


def gp_graph(n, k):
    out = []
    for z in range(2*n):
        layer, j = divmod(z, n)
        step = k if layer else 1
        out.append(tuple(sorted([layer*n+(j-step)%n, layer*n+(j+step)%n, (1-layer)*n+j])))
    return out


def valid(a, path, closed):
    if len(path) != len(a) or sorted(path) != list(range(len(a))):
        return False
    if any(path[i] not in a[path[i-1]] for i in range(1,len(path))):
        return False
    return not closed or (len(path) >= 3 and path[0] in a[path[-1]])


def nonempty_connected(a):
    seen, todo = {0}, [0]
    while todo:
        for v in a[todo.pop()]:
            if v not in seen:
                seen.add(v)
                todo.append(v)
    return len(seen) == len(a)


def rooted_exhaust(a):
    n = len(a)
    def dfs(x, used):
        if len(used) == n:
            return (1, int(0 in a[x]))
        paths = cycles = 0
        for y in a[x]:
            if y not in used:
                u,v = dfs(y, used | {y})
                paths += u
                cycles += v
        return paths, cycles
    return dfs(0,{0})


def perm(g,h):
    return tuple(g[x] for x in h)


def closed_walks(a):
    w = [1]+[0]*(len(a)-1)
    counts = []
    for _ in range(12):
        w = [sum(w[h] for h in row) for row in a]
        counts.append(w[0])
    return tuple(counts)


def pinbound(a):
    c = (1,)+(0,)*(len(a)-1)
    size = 1
    while True:
        words = [(c[i],tuple(sorted(c[j] for j in row))) for i,row in enumerate(a)]
        palette = {x:i for i,x in enumerate(sorted(set(words)))}
        tags = tuple(palette[w] for w in words)
        hist = Counter(tags)
        if len(hist) == len(a):
            return size
        if len(hist) > len(set(c)):
            c = tags
            continue
        s, key = min((v,k) for k,v in hist.items() if v > 1)
        size *= s
        if size > 2:
            return size
        c = list(tags)
        c[tags.index(key)] = max(tags)+1

# KERNEL END

def set_graph(k, cox=False):
    masks=[]
    for comb in itertools.combinations(range(1,2*k+2),k):
        if cox and comb[0]^comb[1]^comb[2] == 0:
            continue
        masks.append(sum(1<<i for i in comb))
    return [tuple(j for j,t in enumerate(masks) if w&t==0) for w in masks]


def replace(a, op):
    if op == "D":
        n = len(a)
        return [tuple(x+n for x in row) for row in a] + a
    darts = sorted((x,y) for x in range(len(a)) for y in a[x])
    idx = {p:i for i,p in enumerate(darts)}
    return [tuple(sorted([idx[y,x]]+[idx[x,i] for i in a[x] if i!=y])) for x,y in darts]


GEN = ["0139268574","0157693428","0216873549","1027684359"]


def independent_group():
    e=tuple(range(10))
    gens=[tuple(map(int,s)) for s in GEN]
    seen, todo = {e}, [e]
    while todo:
        h=todo.pop()
        for g in gens:
            v=perm(g,h)
            if v not in seen:
                seen.add(v)
                todo.append(v)
    gg=sorted(seen)
    need(len(gg)==720,"MUT10 size")
    inv=[g for g in gg if g!=e and perm(g,g)==e]
    need(len(inv)==45,"MUT10 involutions")
    h=inv[0]
    cosets=sorted(set(min(g,perm(g,h)) for g in gg))
    need(len(cosets)==360,"MUT10 index")
    lookup={z:i for i,g in enumerate(cosets) for z in (g,perm(g,h))}
    action=[tuple(lookup[perm(g,r)] for r in cosets) for g in gg]
    need(len(set(action))==720,"faithful")
    need(all(any(i==v for i,v in enumerate(q)) for g,q in zip(gg,action) if g in set(inv)),"fixed involutions")
    return action


def mgraph(action,seeds):
    rows=[set() for _ in range(360)]
    for p in action:
        for j in seeds:
            u,v = p[0],p[j]
            rows[u].add(v)
            rows[v].add(u)
    return [tuple(sorted(s)) for s in rows]


def build(key,action):
    if key.startswith("M-"):
        return mgraph(action,list(map(int,key.split("-")[1:])))
    if key.startswith("G-"):
        return gp_graph(*map(int,key.split("-")[1:]))
    if key in ["P","TP","C","TC"]:
        a=set_graph(3,True) if "C" in key else set_graph(2)
        return replace(a,"T") if key[0]=="T" else a
    a=set_graph(int(key[1]))
    return replace(a,key[0]) if key[0]!="O" else a


def forced_brute(n, a, b, x, y):
    # Independent exhaustive traversal of strand indices (connectors on alternating rails).
    def go(z, seen, on_b):
        if len(seen)==n:
            return z==y
        h=b if on_b else a
        return any(go(v,seen|{v},not on_b) for v in ((z+h)%n,(z-h)%n) if v not in seen)
    return go(x,{x},True)


def small_probe():
    m = matching(7,1,0)
    need(m==[0,2,1,4,3,6,5],"red matching")
    w=matching(7,2,3)
    need(w==[5,6,4,3,2,0,1],"blue involution")
    for y in range(7):
        w=matching(7,2,y)
        need(alternating(m,w,0,y)==forced_brute(7,1,2,0,y),"connector criterion")
    for k in (2,4,6,8):
        n=k*k+1
        m=matching(n,1,0)
        vals=[]
        for y in range(n):
            w=matching(n,k,y)
            observed=len(squares(n,k,m,w))
            need(observed==boxcount(k,y),"grid count")
            vals.append(observed)
        t=k//2
        need(min(vals)==lower(t)==vals[k-1] and max(vals)==upper(t)==vals[0],"sharp pair")
    for k in range(4,40,2):
        for e in (0,2):
            t=k//2
            need(bad_bound(k,e)==max(0,(t-e+1)//2),"defect lower bound")
    a=gp_graph(5,2)
    need(a[0]==(1,4,5) and a[5]==(0,7,8),"layer indexing")
    need(valid([[1],[0,2],[1]],[0,1,2],False),"valid path")
    need(not valid([[1],[0,2],[1]],[0,1,2],True),"spurious closure")
    need(not valid([[1],[0]],[0,1],True),"spurious digon")
    need(not valid(a,[0]*10,False) and not valid(a,list(range(10)),False),"bad traversal")
    need(nonempty_connected(a) and not nonempty_connected([[1],[0],[3],[2]]),"connectivity")
    need(rooted_exhaust(a)==(24,0) and rooted_exhaust([[1,2],[0,2],[0,1]])==(2,2),"DFS totals")
    need(perm((1,2,0),(0,2,1))==(1,0,2),"composition convention")
    need(closed_walks([[1],[0]])==(0,1)*6,"closed walks")
    need(pinbound([[1,2],[0,2],[0,1]])==2 and pinbound([[1],[0]])==1,"stabilizer bound")


def theory_checks():
    exact=0
    for n in range(3,14,2):
        for a in range(1,(n+1)//2):
            if math.gcd(n,a)!=1:
                continue
            m=matching(n,a,0)
            for b in range(1,(n+1)//2):
                if math.gcd(n,b)!=1:
                    continue
                for y in range(n):
                    w=matching(n,b,y)
                    need(alternating(m,w,0,y)==forced_brute(n,a,b,0,y),"walk vs deletion")
                    exact+=1
    endpoints=0
    for k in range(2,26,2):
        t,n=k//2,k*k+1
        m=matching(n,1,0)
        vals=[]
        for y in range(n):
            w=matching(n,k,y)
            sq=squares(n,k,m,w)
            hull=set()
            for z in sq:
                corners={z,(z+1)%n,(z+k)%n,(z+k+1)%n}
                need(len(corners)==4 and not (hull & corners),"square components")
                hull.update(corners)
            need(len(sq)==boxcount(k,y),"rectangle bijection")
            if k>=4:
                need(sq and not alternating(m,w,0,y),"all-spoke obstruction")
            vals.append(len(sq))
        need(min(vals)==vals[k-1]==lower(t) and max(vals)==vals[0]==upper(t),"sharp bounds")
        endpoints+=n
    return exact,endpoints

def cox_group():
    a=set_graph(3,True)
    n=len(a)
    def isos(c,d):
        while True:
            wc,wd=[[(z[i],tuple(sorted(z[j] for j in row))) for i,row in enumerate(a)] for z in (c,d)]
            if Counter(wc)!=Counter(wd):
                return
            pal={w:i for i,w in enumerate(sorted(set(wc)))}
            c,d=[list(map(pal.get,ws)) for ws in (wc,wd)]
            if len(set(c))==n:
                p=tuple(d.index(k) for k in c)
                if all({p[j] for j in row}==set(a[p[i]]) for i,row in enumerate(a)):
                    yield p
                return
            if len(set(c))==len({w[0] for w in wc}):
                break
        h=Counter(c)
        _,k=min((v,i) for i,v in h.items() if v>1)
        x=c.index(k)
        for y in range(n):
            if d[y]==k:
                e,f=c[:],d[:]
                e[x]=f[y]=max(c)+1
                yield from isos(e,f)
    gg=[]
    for j in range(n):
        u,v=[0]*n,[0]*n
        u[0]=v[j]=1
        gg.extend(isos(u,v))
    need(len(gg)==len(set(gg))==336,"Coxeter full automorphisms")
    seven=set()
    e=tuple(range(n))
    for g in gg:
        v=e
        ps=[]
        for _ in range(7):
            v=perm(v,g)
            ps.append(v)
        if g!=e and v==e:
            seven.add(frozenset(ps))
    need(len(seven)==8 and all(len(s)==7 for s in seven),"Sylow 7 census")
    return len(gg),len(seven)

def exact_cycle(k,missing):
    n=k*k+1
    a=[set() for _ in range(n+n)]
    def edge(u,v):
        a[u].add(v)
        a[v].add(u)
    for i in range(n):
        if i not in missing:
            edge(i,n+i)
    for level,s in enumerate((1,k)):
        order={j*s%n:j for j in range(n)}
        d=sorted(order[j] for j in missing)
        for lo,hi in zip(d,d[1:]+[d[0]+n]):
            if (hi-lo)%2==0:
                return False
            for j in range(lo,hi,2):
                edge(level*n+j*s%n,level*n+(j+1)*s%n)
    need(all(len(r)==2 for r in a),"two-factor degree")
    return nonempty_connected(a)


def spoke_caps():
    for k,witness,pivots in [(4,[0,3,6],[1]),(6,[0,1,2,7,8,17,22],[1,171,4845])]:
        n=k*k+1
        for d,target in zip(range(1,len(witness),2),pivots):
            count=0
            # All odd-gap compositions of n into d gaps with a distinguished hole at zero.
            q=(n-d)//2
            for bars in itertools.combinations(range(q+d-1),d-1):
                cuts=(-1,)+bars+(q+d-1,)
                gaps=[2*(j-i-1)+1 for i,j in zip(cuts,cuts[1:])]
                holes=[0]
                for step in gaps[:-1]:
                    holes.append(holes[-1]+step)
                need(not exact_cycle(k,holes),"smaller cyclic miss set")
                count+=1
            need(count==target,"stars and bars")
        need(exact_cycle(k,witness),"cycle attains exact cap")
    for n,k,num in [(25,7,12),(65,8,0),(65,18,0),(85,13,24),(85,38,0),(125,57,0),(145,12,0),(145,17,32),(169,70,0)]:
        m=matching(n,1,0)
        need(sum(alternating(m,matching(n,k,y),0,y) for y in range(n))==num,"other cyclic lifts")

MUT = [
    ("m[hole] = hole","m[hole] = (hole+1)%n"),
    ("range(1, n, 2)","range(1, n-2, 2)"),
    ("u = (hole + step*j) % n","u = (hole - step*j) % n"),
    ("v = (u + step) % n","v = (u + 2*step) % n"),
    ("w if j % 2 == 0 else m","m if j % 2 == 0 else w"),
    ("return z == y","return z != y"),
    ("width = t*(k-1)","width = t*k"),
    ("y+k-2","y+k-1"),
    ("return sum((d+k*s)","return sum((d+s)"),
    ("return (t-1)*(t-1)","return t*(t-1)"),
    ("return t*t","return t*t+1"),
    ("periods = 2*k+3","periods = k+3"),
    ("(anchors-ends+1)//2","(anchors+ends+1)//2"),
    ("m[(z+k)%n] == (z+k+1)%n","m[(z+k)%n] != (z+k+1)%n"),
    ("w[(z+1)%n] == (z+1+k)%n","w[(z+1)%n] != (z+1+k)%n"),
    ("step = k if layer else 1","step = 1 if layer else k"),
    ("(1-layer)*n+j","layer*n+j"),
    ("not closed or (len(path)","True or (len(path)"),
    ("len(path) >= 3","len(path) >= 2"),
    ("path[i] not in a[path[i-1]]","path[i] in a[path[i-1]]"),
    ("return len(seen) == len(a)","return len(seen) <= len(a)"),
    ("(1, int(0 in a[x]))","(1, int(0 not in a[x]))"),
    ("paths += u","paths += v"),
    ("return tuple(g[x] for x in h)","return tuple(h[x] for x in g)"),
    ("counts.append(w[0])","counts.append(w[-1])"),
    ("size *= s","size += s"),
    ("return size\n        if len(hist)","return size+1\n        if len(hist)"),
]
CERT_SHA = "ab585483065bc88b46e5fff4be82f5119dae090c63dd9da0e9f7b2eb9cb05396"
DATA = (
    "c-obHyN+zjj@-YDT^m^W&Xg+wV+oQWZ!m@o$&#gqCFtLkj0iGwRrj930CRM8&)vJbYOTy*Fc>8N>Hq%2fBcjF%;z8e-9P>B|M`FZ+vlI!C)H>F"
    "lRtTsPs-(!bNiI_$#wrvZS8-?XUtDdb^o*f*Rua)sh{<H=G=dNeR}`&vHw{4^!)>B{j~XM{gZp!|BU@}?4SNg_{;m>mGUXi{*x<x(*6<qH>Qz4"
    "rR-0!e^h$%{vrF<KhORreahT_djCh;f7AX(+y6T6Ki2J!r_ZRLu|Mv!|4rT>Vt@3!KWu9IhuGgp`}5DSfB4$}%+LM-d6mz!KVA2~+5ho;>i(De"
    "5#+i*SJ}T|?cccnety<x?jPMhWq+Ks>i%c{*StUK{!9BKl(c`zvw!ItpZ&k&nLhh#?r&S3`Pm<>JoW+hf3;`2A7b9mCE2$e_M!Gaeg8;%K+XR5"
    "{iFB8&fOl|{%HH>=KbeNw!gn$L>Zr+Klsx7E7(8#ho$|O_U}vkbqssR`{(VKgip7BWZK_lf1td7W!}#qPy4a^FYPaH4`6@Qoa__sue!hS{=<EK"
    "_Q%@)Z{HtoKb*SX<NibTEZY9N_Vf0CCi~jm{@K4{KOlQ-$zJ^ar2CuLQ{RWeejy(0{)6@m_NTPtwck~?ui5Mae5So(d(!(St^IHJgKYMA_b*EO"
    ">kWI=`|sQ7EB2K?`-|_7_Si}M?5~sYJ@!AJ=d<=-+&^nSv%H_h+&|nt`u+*~E0kp4d;j<Sv5S4BVV~-=zv%uM`~U0??B7@ITcpqaj(O}ey}xb$"
    "?9VXlobDg6e`aZRHtd}3*I(@W?|)~H-9G955Bt#j@9ht;zxO^<rP|Zje`o*KVn2F)>~BBz=k_1B+hAYTPOtsRxj)vjo3WqC{x)_(_rJBTyZ;1k"
    "r=8#ZU+v4<+uXl)*e%^(vDibg17`1T|EC?kVgGI)$^Azj`}X@e+6UcVVgJjIy`lYY>~PyJ9`>{CdfFARKW5j#zUF>=cF^oA@9${0W1p)1Da!t0"
    "`+k*b&tyNJW<P%a(8qq=epmYd?XSCk(*6k<A89`j`{n!h*>SQ5uz#=ppFNMyesaammtn&`SNlLLyG!;P>`Cr_yMJ5WZ(=|9ZfD#+uss3$YWv)_"
    "&wj1@1g8C8?49g?QIehP{kQC?B>VOIKkZ0OJ7V^p?ThY@XD@KS6}xTrne1=c1>XnBZioF^`>qB9{h$B&LkvxUp?1dXBj7T29EU#jMIQVp`(?a1"
    "I0W{#?C$N4X$RKOY6F3N=rwR0?CBez`4_<90j%Qi;H%8IG<FXR<qUO`0jm8#zizl(c5iU%@pAY+GA`w`qiQf{cwl#GpOnE9YtP#*B9M9FgxKTF"
    "Krz0mgvW2M%YZ-Op*<fU{=$v1n{GGW-iDn^dygB1?UA-YWVd)=L1q7@eNyd8?>}Sc3(PlEx3>+Du|tCcxeunr411OPKw7A=_>pmg9~=vNadzPM"
    "8#d(M?{ELh{VOX@p9Kcs^M3sMPZ-+aCay=&+z|`x_Sh}OLAAhS$JuV3#Vz{|`2kGr+hDQbSwLDql0DqY3%4(@ol(27x<nTH46PUn0A>3H*A&;^"
    "5Y2AqKBoq?DIusB1ls|z@R&QovB9|AA0V_LYf+S~1m+B2MjWv7Z6U~j&#n~Xw*5lGB>TIMBDEd17O|%wN>sa_K&g(%X<>aWV1e-m#sXk~LG{GN"
    "UnB?!HwXw1gLMU95RDBI49^VL3@+`v0jd*jIdF0zuo=)GmUN2)4EbFUnE}O&76Tw`x4Ij^8z->nh<`fce`EX~U>*Z;0-v=2PwlAMLAOV0L};Ir"
    "eZdXpDnQK8%@D=djRorcQH}Z7rJKYS<2ML>_V4jE88<AvkHVO1Pu0Hr{(}9}5X3E%FbFh6K`;k<x%+I}vsj=WBsK%l(}2Kk+WukSSNj1P(i%Zv"
    "Trg6HIFT7Q#WjrYfqX3hzC~=~40fjx9||Z?v8Zai#t4C3WFugPIU67>^6kH67-^5f4z+=--BzPP2Equn7E<i97%=TmJP^!?q3uuU2Sf2aNjnjP"
    "@K48cv9}KNGzwzB#R#B1iNv6QLuNn$3bzz)2Tw4V6$1#Kul<}Q%vzn--43W-ECUUDN+avMJUG^1Z$@{FiS$LBG@4-S&0a&}wXjEJ55x|>oil?8"
    "!$ZW+r{K&MK&@~a=icvj#rwwXFley%SQFvSLWVu;!nbITzZ-_Gh6A}j?*2*p#q5`2FlEv6A($DK;N27wa(jywa%Sg^89X8xaZWeH&d5Hr`%6ql"
    "jQub7wHP>4_IE!C7as2#90uSG5}kRQ07Hg-#sLkgEZ!Ih;m>w54|}t{>&7NhdeE7Q(`Lul;u9jOMHj$SBP4XjdGfXncrd^)ytUtIG0XAR?w;KX"
    "yTJPoStzwgX~0o%#mVIi$?Ps!AldJI|NjgI!Jdp=6cSg1C7xkKO1s6l5f+v0`56+~sWiwk&VWmr5OY8}>>z&tdKL$8$&9^OEVK)66v-ateszeA"
    "_P7k}fUireBq8t{z1U~Sey|;@LPEAf-aarDtaX361_riYype}y7t_FM0L;1(j{TnZ#n>lee>nTR8_pK835)FuXl3F0u{g26AHd4M0yN+O-LM01"
    "c^ANnP{5oogM8=8aBGalsNZHH`=c6YSTr66(FQlu5YAvW8+)-d$O6LC5W_N}E7@SiKLw!@yv?YU9c807hBk(F7K0Ealjvt=9#k0}6B1Ttkch!X"
    "jSTh;O9zt~;Q1i01!pwK#08udKnr7|Q5yUB76TO^5j%`}*guv$fvk1}-wZ}Jz*>+*88xyeW7Pdw%*E|7*;NB?e3&yDIk9+^m^SQ?PYf;nPt5_M"
    "_&&y(#lY-5gL?0?Gnk_<JmSGn3V6VI0!A5@*m1K1Zg0_GXkX~cmtkkTAa&u(u+MM!Vc#F9nvG@hsQ|Wc$?cNtr)Lk=8RG)iw{NP0Yw+t2qBA=*"
    "f@fzA3@bC%;`cFf`tt@F@6TdCx{@Xv{Mg+Ft~1CdrdoK>IAjPW#(W0!1?K98MRq1EFmy8aTAA=SVzJ$7#Hfe-2Upe5XfU`TJ{F*k-9w9L_FwJ2"
    "778gAQ4pLP2#O)J9liZ_L7yKcXvwaI!KVE_zyo80fu()I>=(*T(>`4$HW0N+BLlK1V(i3n9K*FHjiV9CW=EVvHejFGBE<fV08_B=M0m<TMkGs2"
    ">+MWVGCSOB3veHhK3%Fxu9*-C7DW$)#7Qn-@y9Nqy&1#p{R4(*;6VPoLyqwh!*@$*O@T3uX?-5tJkSKoPefuoBpR|?4B20F|CRnhR*)Hg_VcjN"
    "Vqe<6+Wz&GB)vG9>&!)QTPrVdMhb!S$1c!-q+#I)Ir0GP*jr?dV8I``?E@^dIP4L(G7+%|W?0=QpE*h)D1h5_fCJc7M|?@lpzJSzLp*?dgZ|F^"
    ")Ih}m0}%}Ts*qY(x?s0@3dj&LjeH=?cW{>pEHS7uD6$&|f<&&76wx!dT_YthVx%k+3YZ;hdrgvPkTG`Zdj?q<A$U>(dnoxqF;F7-D8V#XZ{$LT"
    "a2EEA*IBU5l$MMV?*Fw?yaPU4`~$=$5FUoGiWq6HqEUu`qB$iCI;VUrra3|KWWL^1)b3aV13)}5yfBynGA$Cq*~J|u<3hXz@(dSN5EJdN80<Zd"
    "2xrDYUqApmLen2?6Vodq1DD!kN8kRjQ?QiP+Y{Vh!~TznGFetSxelbeZl~W^F)-J-+zK3aA^{fJ4ES|MaR-$2<1GvH3(l5A2}l@&7aA~?#GsNG"
    "*Wjr#sFAovIy*#X9|g}8X&ba2ur^U;J9S2p(}$YLJ`YH45T8s6f+9LkO1`Mf0-hkhWgbZj??{Fk50yQ$eVjTJOr~%Q4iyxtKpjL*S401^Fo&Q3"
    "nQ|z7eN0Rv3|U0muWY}~Nh#Zq(vCXPRfLL@kyFE_2u!B2L~^T0L{eI^5S8}7V(6ZTZU)@;M(jhBsw9VZ5j5E-hars=b8<B1dPta%JW*OkqJ=P-"
    "rFT4x#&)+G;SY4hU=@_NDhaFP5Tv#Z>g*D885TGOqPXQb_QEU>2v_XPk={Vi$`$}E{YUKE4`M)r0H?OMl^8ET=IyVWJd}tk9^{b78eSRsD~gfG"
    "H6GB2eWLc?HXZ?$zAq2b2z82e780kjN_%+F<B<y)KpT@oc0^$b`5&^XsT>jd%v#D8Jx}nA(n)GTFluDq5(iO?XiQ_F;Y!z0`cF+KGX+HgS0dd+"
    "R`5K^8jQ>h>45fwO-zF7Bj9JE`Y;wC{c}nx<;7m0YBLs{A=4`qA}KX03K^m^EvxfF(Qy*`POKzO7M4o*bon%aG=5H<msdr@A$rW%gmY-$M`sgf"
    "xTK?Y+h^Oa3?EZx4>(_4aTeMh=@>65<3$-CU7)1J&Ywx5kD+B(!kAGJp<D*YsD>KMNt%$clM)XB4a0}sR@?$!0h5+K0NLSqfs1RO4@_7|VP$sV"
    "AXum$AoI?8UFVgZkdjDS3!+OU%Gj?NjP1aMu|%B*MUqCD5vR;9CQ|{Fw+s&KYCgKs=|g!3P*_Qm4VadSI7KzPGEV3-?5)(fL%w~=Ijrfx_LLG*"
    "36qi}<FFY(w9vUKl9ERLVppl5aAagO*Vid$tm3IAh%{zJV8n&sFqWj9K^kZ$5)r;BJE!o*RKR1G%S}^~6M>2%Kq3g)D|<dJc@(9}^&P9LYfUvu"
    "J%JXTx}Z}Gz@-2oxpZg9hg>8_VUPhQT|#tv(-SB(q^ur%9Mhnx809hQV*yA?DAZl?0=xCh<_*2F!OISU_TrJ&ccw6lS<D0N;X!7>=!#V53-SyT"
    "vx3T^Hpw!9K@r7!kQ~ObSBNE-S(0W8c#Xp%(hfl7kZRY+XR`=WS6LOAQ3@m{85qo~s2G(K^`U4qu>lWCUt|rEJ%f}JH>wtjo)7?v_?12SbfM@x"
    "T=e^z>1Qw{AQ!`zRQNG?W97^q3t=s(l6bQOe5Zms6~WGVl%c9vmTBX~9=->FL3FkEWW{ll0dF>QF&P~q)1C(MLlF;>kV8yB7wt+Gh|G0R`6+>}"
    "<p1N`SEsgiZR92}m@zF0?7>n2XGl=smQwx9!cv5i6TSr14f?m73b<Z=)ewuBMnD4avUyzB5;Wi(90Lgh3ze%NKjy<1;af1(wkSqSl8-Akena8m"
    "N`8F~$~hZ%uqDv?<u}}{&_V=|#7Nu%l2`>B#0K%bCW*>G#jchInH2%1h0y{!ZdXOap)Ujdgn2BHA?qR<<CdVlFr{t20gT`!(SILmtC0-FH-;bz"
    "Qo3VFr3tS<d(G()DHK5jv$b<0jCT$I__fdqDJM(D9|0;sw(~_9DKQVpxEIP8ez*3MD-NmTcGV0R*NI#t6@VaCOo>a5r-eaPrE~-kBzj9(|6za#"
    "qsp8hr{5?OoUBFuN^aI)Im=S4Qw^tz9asc2Zh2D#g(No-v0THtF-1#y5<HppvKCeOE-ZC|FQ*RJ%8-{LOZn|&SIu)Y=H|+hz!~kbkAtGK28!09"
    "7b;*87lDDMD2Us2^Xq~Sa9urzwM6;Xu3}>v8jKZT_@tY>k&{LquVqR}U_8Xn9C1camUX^HGtEQ9Hl%YM!QgU1DenRMMb%+kro?Mj{gna@a1X2e"
    "JcOsOqlYV#so_TYDF#r6ax=r&bi#J3uY3@1)Uc#>XSYXdFeeDISG;Rc7C5dT7ZV;~Ny*Pi+KjTPAl4WGJeMt1as{yxK{5q%@U)!q3E|4~4o^?-"
    "IEwhpWJ$R`>n<wNjdpUSO9QH)4$Z5RC5Uv;#)k=s734Zo?((Q&^+wMV%%0F}5agT}_7Yj6gIdYsxW$ws0MzFra(2M9JA4_EdA8fjD_wEU_!403"
    "tEL$k?iu$hU36A;aaKCrz9fZQ0&qh@k@y4ehO;zFQ6fJuUUCa(H*==CkisptR4wcv0P83_&dr!xpRAEt84!LzxsY^l)x@Ql0Ocx?j?f3ria_Wh"
    "*=UhOfJfW^EI_=ufWxy}13bkotYA*m&prKQ+KGJSQR#Y?NJ=TAgwz44As-J5l%wVeJSj9iRp~Z0DH=!V-1u!fD7vl^z2r4NRDPoD2{OHn#KK@?"
    "kgv!d+T&-(=eJWxK*FK1!vhal7TY~Cjw8Pv*3Kg=2Mw#FJv?I28i5ovI?x5V;8#<y!%3Zh#g`^!#RtVWiU;-tnZ+2dY=pE7MlI^4`=&_n1plHq"
    "sZ^(@JHA478-Rnx`i6rF!)+&@x+GX(2+|x~AY7)}k34osUsTreH-VBWmqpv_n-IeQL3t{KPXN<?5JX@&on)I3N}}jpkJ#<xWa?I<JR^N$UBRMP"
    ")$GR!kxx0=wkrovK}wL@NVP6jT|e*?P7vzwF%5Yihin^H{(wj#3g8TTbw-9J+bD(d4uEhDGhl*7keO4rAKwdZ3mjjjlOfi%EclV1EO@mpJ;1Nf"
    "lZe8hRCd&AQ*cDUPdKzM9%<CiuDYZz5HEZ8sYX_PC#9ro;0Y7_1G4Ur9yTQ$o=jURAPB_@FbujU7)9hVQZTcOaUW$22Gmy6cw~U=E)d^H=4=}T"
    "E76D8*TvPwA)~JNdTJxGZ%oB$8*05`wjPA*l3GMQZAiOb88dv%&NSO|C2Gp_J6O#AC?qjdKbS=zn43o=GbUS1^FqZ&*@L1RI!;OtXVMdTmzx4T"
    "Q|Bj?XpLjgdbqIfOAQqlW^uh;W2WG0s9-R|oxxZW?+T5-w9T7<A#KsCP9W(;BG+?e<(9|`;fh=BQ2X^X-2vJwD?xi*GP)91JE0W6BUxL5e{l$k"
    "d$dt^7Ks%yz}QWZazb%uaa0Guc*T<G@4oZYeS4UVdeWC9fwRChWo^%)uY!S8aKuT`EOKE<RZ33nlt1ePTPil4@yzly&)w`(Ey}GOu~<aJqmf}-"
    "R7w0qLXW8PXU^r<U*=wrJ*HHz+aq#LSHsC#JuPANi+;Ctc$r0~;nyU+N(5nt_cD^_PM%5FsrLE-HS#Q1Xo`A*t9V}c@*<gx^c@%qBxob_Jj$}_"
    "nHaR)-la$<A_~0kT*_-<OWbaR;zN{2h-*=L+t+@sAL%9?82v4MH9AaaHBy*%PKeTl$``J;I!O^DVN8J^o$8XS9r*blG-^oazQhxkLJ&V)sw(TG"
    "IQ5X)8$oZDZHTK>ZGUSrXOf<UkjR=GsKzBluto<1s%Ir%rC-GTE9fy<oTnkj)h>AY=BF!nAsYs%YyE=JH13?<P-(q|Ge5RPl>xlvs|Fh-y#2wc"
    "Y%-}?G*--0lFZNRm^xARKB!gCYt&J2C5y(t6w+hvA*B#R>E!Rv4>c>OT7IYCHzmq4$=g-(Ql2r%eC0sSAmKY{$|vlRw|sbp0c}(g4U?dtLM5y-"
    "ct)I*rv*|Znd&{zF0x-T$1By8s{qc973r6kU?L63^(8<OVVGeuniiG7vMeO?sFHT*(mZyD?;zvW@=2*$6hBfSop~_Z#dB={t7b1}rBN1}*=43z"
    "{VOWgevxrGkc4_jiS%BC$rITdl=ll6`67D;1`=tU_U0ABwd;fi*rE=Rt5+HLri}FJK0}%XC0@kB1#G(<NV7)BPc$l|w?#m?JdGC!tj!VsF48{m"
    "N?F`fC85a}4tfYnx@5jWZiYmEJ<)Ik6Bkjz`wdYoa5IRCagHjiq$5B{H*X_K4R+GRe7~_8NSIDi;IS_1tkPbLR<N{SO-3v#KT!`MP4RLn!i=PB"
    "SH)?9u*~A(mQ=V-xhgCNY7T(r9b$w_W=doB1!Q3K?ir6@NtHI{#p$r4dBbQ<SAnU#&cU6DdCC&jk>*WEjvul!bXh-?JS@7f3~IfMqc?ZVC5z7w"
    "X~7+D8m)EVLU0M`4zWfRZZFN~GVp-z06%4y@**kV$Bhu>IR$xF#_!tZLU+SaNbQWzeq``8j*SToHRZ*gJuV|gJA2AR&5@4DNClZ05)e(aq)&HE"
    "`lbtp6=?mD=$cLq)oyv1aqRb-g>iW`tV%77I<nY0&S*P+sxWx{V&tO1<S>RfzO{<ImH_0aTYD3kyW3iSCpXTc$_(R6bRHE?JFcMOO0B9bB~XrF"
    "16+`~iiI^d?8R01#i8I=+U*9<j9k$EW|#$r?6kDBP>N?BqkLtl4R;33^32VHHKfcX^8XoE+0)CJ?kF1NRFY<WWozDmdl>h-T<awhM=<AGh+OM3"
    "xWESMHSU^ERLNf7N{-qLvL5r;ok3wQOiCWy?led8`B9*1Xw3EU=6LcBdVcv6qHqmf)($(k0)04VaP3*Dyi~LB_q-i?fJh}Io`!|IbzAW2I=Rw("
    "ZWz6^Q4g;}c>JrQj;_1gR}xOp5T;dV4n&bvA;_e%?LbvnPshvOafd<ANywG!yMpTCHOhL@(n>pctg3o&LY+pp#l9*{cM^yytO1E6SGzDyOx#q$"
    ";4AK(A`kTZ6UeFTbw3JwqYqU`Pt7jDOAKR4`Ls*4W*7mTiXzOpBXWHiMN~O;+1>)jouyrJ7=ntW_zUIi+m|Er$GI0g&r!C|A(UT5rP~9+6HLLt"
    "J9zJEUF5fTkykY+DQmh311$9(PkNC`(qGbb3?XpVA)!_}_j9V7XtZ=gmv@=Mi+7?Y{S)xrPbD-%CPd>Do#O|7t7HTIrK)7QTtP<ZL!hkK#iCTn"
    "lSn{C@AkBK?YX1LDMG~MkckTHU2=AXG$=CNj~?dHu2634F;E;d`y|xJOH{^kkcPtR{<66u?2!rBA9!+PL68@Eq;cqlac2e^HY<Q@E=6^<>#QSr"
    "n<6+bR!+B$o3~B=cb*E4XE6;b`!RKg6=O2zKW?JCa%V`pKUK{VMlp?{)}uR$VMOdcw)OJdY;?`bG<sF%tyU3!4sVPWxrxhoQ;zwzOWrb+Jp%eG"
    "NE1wdd}SeV1M8B9_f;Le-E&UGq^rSub`{0rrJxE*_#f@%ueDZNFhN>kaBzD4W)eK21n%S0@_Y??J%DvT)S%B0;;(>KTuE~A(>sMP;^YE!2&|5W"
    "?sM{zhSUd$x|ir=Au1%}HbS|uzp}^@k>H3Jxzwq)hvS4#40JN^LQPpYd`M2dGP(w%C*hM{VqoY3ZN1#(w|B2p@BW;j0;0I_o!TpAqd#GNB{LYs"
    "(7h%IuJ$t0D%iP-<m}cX{bkPeXo0e&<}zS>LhBK6YmSluvy&L)K+y6|3JnSHvRafpVE`fFzM2Opr&zlsAcH}^*0)?*<zcl@jnO$1EuxA2dXxY)"
    "*F^G@+XTYC<Nzigp=g;nnTV3}#Yo89AMuN^$oaUpW!%~`LR2otuJO(OqfBtPsTWc#C^E!Q2#(}S^|lxSbk*uXJ6cd*SGgnqURA98N0*04S~L&b"
    "?F&eX@~eO2F5e{8B2qmtx<TQ<=y<}799i<0kr=S$rC57a@`Tyx$Bkca!_+a)&zE~Eyg{kYz)6^1;Cn&b#_@hR1@3xX^cdOe`OPTm4hKZ@M$tQi"
    "po}x<#Eo2c6HpYl<O1iNI1*&4_0>i~^*yOS>dFyAq;|pp9F$`Ls?Ia7bF<P*S$AKGfp8tl{6gEkoQUpqg13|9Va?eZSAR>r4g&(FW>Q6YvuGyA"
    "m3oNuvroOAn#tu>RE=+X4av(*cj4x?K^x3FsNB73?rLY$dfhX7(U*fbzyq%d7b+T)<c_-vXkltuGi<m}*J+=KK9HP_Yrpkl>oqoZB}N|YJRf&|"
    "Skv4VDsj~OfOISoUjAw3cO9c&97Z9RiCY__L?Z~sl8w(9>=7mNhgk;{RfNy0lH{cXZ#f`%2Ouw>J#v-g5n>*P=}Y%UhF`)J5dx4;oNAA!d6xvp"
    "%6AFD<`hA|z?28D$QQP?b{Rj=cf{sodE!95lFBm=Z8cy(hU#AmHs?Sf*P<K|EMA2`cd>*q%rNE4DSgW~5mu05lX7pEHyHiLKe_!m^`$hVPuMxx"
    "H_blvz_gmi5fhc=3G_>6OlOgz2j>rf!>)S8l}v1zph|5o4kH8r>y-K{yp@p5D<>%N9@}%$r|W-Oe7Z;CJ1Xe-HG?zh@R!JPD}GXwQLW+=<IwN#"
    "fnhd~+w4Qxmnc5GC40}jeN3ZCkG?&o)!@4!CC`;Ze%OS`&sa8{FIOY2{Xm|p^9VU&&62P3!ITczwDbrQZwa33z60zpVaJc?M20+3Ar#{oH#{Z!"
    "Ado^Ek{N?WV?5^oF>7n=ZI3rlGeu*2DjjJI8zJmlSC6j$_@_PBu~6&Dqu(|$f-u7zFxa8r_3-ca-R1Xnz2}jFzd!pzg&7^k98Cygk9{O6x7PU#"
    "9Acnds9Tb)6^vi;elY}G_=78k8ZOMp1J%(Zum&`YCN!Qi5L${w(GItHLk-m!AZjuT5AnRVhRl*;kp<tZu_ACk;Jw(BYdQ#R{<&(k@(56PtZ2TQ"
    "Sx?Qz3(>p4-%G)%qNrkgVKV3DL?=uvLUF0u<D2TP!UM%O)A$>VU&A}@^eHZCTWWE~3@MH|@gtXzvMn~fb<I^tAC4Z2htS!o$DR>d(J|`|oMt}^"
    "bJ;ZTT0_<S5gJF*C1iU%4py@6phF$=3Kw00gKrNCgeeagC6Qny8dSL!MlJExTjri%Keh<k`Otg&GhYX_pNlnNFzPp!O$ufy>5iG^@*sZn>``Ta"
    "r}JZw?Iz?Oc9aI*c*ld=uX8<mQ422^Ie%j8Y`Dw_`-yTG->>DYlyw)NmEYcu_&6XlF`Q-~5Yq}_x_Ne2t6WofFyNSp@sy7yng_45MJbvxE2n2z"
    "6zQ;kOmGT&^LDugla)kGsbLrc+nOw>PgUJ8CJ0j@B}qRp6vkl_>-F;+?<&nZ*d*n3_owI2Z5&O8D*_CJESGWS7QZkDkLnY3MwMc3TSp+<6E*#p"
    "ubu<=c>Va&lcu=|N(zVnOo|%M(91%`n=w}CJUD-ymEcN-Uzzqk<povnTHjC7j>AI5g6C_p>$&4@kjWrd9Ys+cUQZ(E#1XUy&btVN8Gc*=zGHAM"
    "p8z$0aA9WFeFFvn!A{D3%4X)v8ud@PN~S64E72F8J{oj4`$7E4_7a`&1iPBy(cpJPqG{yOuA1ti51V#J0gOn19eN}7=q+zjBya3@7VUeU6Xb$;"
    "L_l3ED+XdU&FbMGjt(TXTx`)fI$2HDjRJivANs=};XFx4nWK6kP!AQ|(0-}Vh{<7Wj}V$ueXtjdDTeGUW(2cCG{_PLIsD>SMjkawURM%MM|ee<"
    "5mpXMY`Zu2qidG9x<4rS|LZapKrLqf#=XhFV!ItI@%-bTng6Ww&QZ+$%Oif+A;1$xbeWDHiPdO=59Ock*i@)~sr5^$X`%4MILyg*u+|iHLnjtA"
    "R@GTsMIe>Vqi3iC`WhAu>JNZ&X#V*A17#CS6FSo#Xs(5MW96u2%R^?zz%Gq<w4|F}Xzyr(IK%ec1L;|ogs1YHoe;97LPK|WOdP1os1Lw_RKbyo"
    "<542nIrtLCrli+tZkh~GS+vu6Y;3Y2mUM*j#^$R54@2?sI30I0J7ZXE&X`Hpa57(HzY!V{a7PyJ9ofSYs?T=w-{v;f#@RNgeL6h@bfQ~<b90RR"
    "ebA_2Qo&>s!crl`pnz6#^eu1}(NY(wy$Q^2(@@*EfT?Q;tq_xMS(u@TdK0uPX+8w+b)r&pLO#w{lj)RWpalqxJqoMKx0b^f-NDJJa)2C=bS!x}"
    "nnck|BC~#`NSr8Tq_)^Qu$M8J4bmuuaZl8i3{KK>ZYK?VNe5{-$fAPdk!0u&Bc{Q7Lo|zHf)iMfK?O`4)@SIS%kM-SC;A~`Dbwz*ufS_k)J-%F"
    "wZ~1bnTInD)71$sJb~>AbZ)XLs(Ml8!7VIZXwV<N3PHQ`*J2W791gxmU9Of@qY-1kEv-BrhFN~q1YY%F2ut6jod}@tkyS(Ixr`VLlBPFVsdgle"
    "*F6W8@i249C6JD({<*;xd8?wTVOb@t58S7?J{(fjJ~E|<EEJFh5?^7H9eECk$IIwc5)_}3CgEp!cyRLBI4FyGdg9zmaed_0OY=S$oxL|0oyJMO"
    "lM{v&iAoHpw~NEeuUn3r*^+{sUoQ+2##MbN0WFSbhK!z-knI!jCm(1M232X&%2uE|5(Ds^lMK9xZSrwe8>`bg&O>vnlR9W+Y!z%l=2CYlV>bdP"
    "Y*w1u0EI6X&yP`ZV9AlS0@dH`saVd8mmk=Q!&B5*Wvx7L3$e3aHvdO9Ud(auz+43cZ`8rHK=H3D^uX(;Y5Vt4<ICd$fJejcst0PdZbjh16}7{;"
    "zo~E-0wY0y_bt1FFFRXkngNtFjmM#IYHZ&lC~wv2LeuQEs#J^vD;N8e*n>7XRfDh#H|NC~0Lh*6N-gq$FHDtJd-X)FxA1nELc72*vgV!JH4)2f"
    "R4-5H9J~>luGVNV6qZBom94TqLQ_OYyHBS3KZ+L&W>Ee(yEE=XjD;11?o;<CUCg~#c~4$R0fSVqtS;_TWF#y~7roOe%jr~P)_%ljFt?rhrPX!2"
    "`U=_1Lwxrp@GKH=u9V6H!iiQju#6TD(Zfk=$xSQZ!YVZL;HY~)G#%8P#Y~@=+r;cH(St!)6Z#Vi#1v6AJEr~AF3BG>-a&Da-W0pr?7J=szAd_2"
    "<K{Ka?fs(D?5mPnMIA<V^5^=#(rk?z=Nicni8}Wx4$#ZZtd-T>r$p%y8M%*#^#q^Xn(eEa(fw#7{8%!Hs$5+-Ks>+16kfc<;#s1LU{W^64Rr2I"
    "BLFBHdqQ!p*Tpc6y)HK8N05(jMuXcD_;&e{G<O(wl+si~sdQF?QOnhhV*0{8J#lofI(ZWv79WzQUs@2M*g4p}*OP=IyHyjeV83<kPrH=##->g?"
    "<M)}jv!MkHUoU1MLtGprggVoF3AtPl)4!fe(d<!5MjXD1iS^GFM%l~7^(aI{*lsH~AK(C@S!;x!9UTFaldb6LA`7LygND;Y(TkP|IBFiX>aF7R"
    "YKa<Of*bovlorlgR+$`=YO&{)<%~0G)ypFSZaLmD<->mQ_^BazxkTp{h@?auM-cUw<v|l8-na&bn86dy;*Hv1@dk%Ft=8)vaox|9p^M_*!?QTE"
    "FqIMs(9vp;S@R|+6?JyQ@z!It36?L6R~SSDt?bl`yTkk6Rj)5H5ZyJIyVh_C3Yw;d7892A4LK?GQ9y)QGD~QDyyZ@#WxA&WC}bCMB$(S|X}Kc^"
    "SWp!!C?Q4_7S`^7hUh0d$>6L!4>?)RcqWx-zRZjs2<p0x<@r;`ds)fj6NuQ>Gd&PC_9Y~r`gVmj<OW#YLMC+$^<ntW91a)aXk`i44$Y%O2YzWP"
    "P?viRGc}0}{@Up|x<QYVX6ZcSwA$n^QKRO$&}gYERrYB+h`qivO$L2j*_vg4n+oKT(Y#nL7e;c+YZl};k<+eqBm2w0*vBezRPa=>Ym-zL2YiZj"
    "B|2{d4{=snmtk%26lRsSN59nTp(<#iPJu(T$Qwg57yE1M{4?zNRRd}2bS#|E6+sqg4acEh?i%qEXAT>&`~umFUR5Xk+<w2`Vd$zNc!uXiCm#)&"
    ">NF{|^clFRF`}zuuw?b2Xk@_>8aJXgn__vl;M#aJS4Dk$be{bvz&ex1rL$OfWw;<zh4X0Eqkw{7!Hh{leAo6K4;8RQ_9K!3S38H`8`eh9Rxb!F"
    "`(P=U>-}8$+P<}S41J%eCm*1r-Hj0h@1RdH*~;xSv`T3YPhL7&qIj4Erh8TO0#I6Y_~MKDIyF9eQD=6oOGiMfZq<wlK9lcTg0W(malsjNQyL17"
    "qaWw?g)gnX^j9E(aHs^w5Y6ltmi-II5{9zMvG!y@fwBrgWN86d7QPZ&8qX<WTikplO+X-p_;X4U{0I@6k}gE1k_B9vLa^s`bStqF=;ix}6ozm|"
    "#|Z8wmJq>-d_e5Ysm!BIWZGt9$fSf~(ujx+T2w#G9G9sAoJ&uVb5j8Y@uuBGQ23qhR2j_M8*s_?Xd-Xlm0n3zoyHKRu37Cb(ztu^J4*CI2p~Lp"
    "fY@J@^ba~iVNp9GE%S5de51aEEW~?z1@jJM$abD~2>ZUly0x`!_Iufxrv@^Sg41!k;%>x=Fb~*p)8lyMTCE;KxQ0NI&yg)=Z5hPUy-O5iQdGaO"
    "X81A=Sz?-&G>&V6NKv;>_wp$x<ininBlLcQk-?$D>=tDuBm8Ck`FZJjkuz+_n8=Me)Rc#Y)t=yuWVmxYIr6RMQ@v%Yf0EFNDbiJyM2JjE2YpsL"
    "hrl|u@es$&G+ncSvJjiO)g>x2MSK%A=5hU0h`9xZYeasY>=@2xf*u2r&s-f`ffpJ9j^A2WH352yXRyVuM$sf}btTgL<UOr!`H~F|GdE=5&Ub=j"
    "U|jM+J?69QOJT}KZK07UL55!h1fzIWrJ=#m>ET!qznjt}n;Nbvm3_oF)aJg;1{$K94!L0h%VlZenM>0+lO&i*SGr>y;&O$8%$}vi<Rohi8BB_^"
    "%S5cDPeUV2)UC3z=Xix<@9&%ycF=ZhsS<$(T{I1QI0t0s_JtM~GcSysd|mz+Nv=-eVf8an;m%&f6W<So`;_KIeVXPdE&?MHc=pORk6W1`SaYru"
    "Q}kEbRp>8{k}HgXSz!PpGu5+<DJS`K6T`Z<PG6&#r@cH<462CT>xi=j;&nB8yw4O5!aV!b>Uz^v7~|Lr&mMNx7vX^I*HqiY#s)*h>s7%)Hea}C"
    "x71W0-X=Gy@K7h$f{?6}K#Sj7kbK;5f=D#i8=idRB!_~{7d*vME!U@~wrx;?>s>pLo|ifZnD`0;2o|LtN;_pOuIgaCARJvHs4k@l1p(djQSEYF"
    "8ONX;O<P41CwPbR+lNIsh>A~Vxh{JOr!@0|+)A#Ctvl7V3?y;?N_4tIF88)6<FB-E(1N{Qu<@Iw5tyo5eId#lA<}%sTkTaF&nw;u{=!VINiAP^"
    ">}b*d<SQd6_2Lz}PFbvR=t1^=g>cR59y%wk4k23_N`<>7DtbaAN@}+&4pA6%?PYsjtULqf(+)NrAMza>5xJ=quB9X2+R+};CU4@ymbOTQ2c=|8"
    "K-AUG-c8k6OaV^o6?C4`rMY#B2*=mk|N4q?>}HFjfvC`h!IME<DqAQ?U8qZiXla$0rbCitDs`8&K)Btr8WTAY-t-P&EI_ldbMf3nW&Py|3>Iu6"
    "Edy+h{)^X174godRW!=~AYvNMFes$mJ~z&C^I{(RKi37Wgl`gIb{UN;D5}q~5O)|JZh4nihfM^6ebyzX6qd09di`?aqAT51!Df1&+VW*1h5FB3"
    "bw?ebCM{!HQGAW@WVnu5U@$~kD}_wuToQ~6vwVsvP|ya!A0)16ze3n>2D4d@3{{)fiA~tb+q5ZIn3xcdso0<a(%@PQuW6iz`U4h);7B{!J`Z#j"
    "YV`GIJQv5%#KE@Sx&~HFXl~y+@>BBp=S41`qNxU@IO{Fkylp4&rt6R;q<S&vb=J(#EAnLRBR)kLOie|;l_YLt7clyIR|bG<m_*9$qD9IaTlcvK"
    "LyMJCJ#`Jx!`WXkA9yYq^3MFSTGKr~_>gh%h{;`H!G|VSx)pC)TK%0F`8=WCbn3Z8m$e#9pLzP>$Xpo1>D}1q>YEmHQaKZ!lHo62-bpc~_$oPE"
    "W!z1lzE17LP*VAHXtsd%`BSMz)La~CB@&L-o8n};YZaR>ye(`kWk|HEgvM+i)s2N3T1Py?ourYpn13g|F!|JpON2(u7@W}U!|uWUrX~q$ksK$Y"
    "uv1C3yO^%3GO&6D$(I0b%SW(OE*o3*mAT=*bxrcs9JW|O6H}7ZBKkB<7wl}uPpZLbczFroX)^v@;V4V?4kJzWfgXjut3Fx?3OBlN>I>}{tg~yB"
    "hIuOz&&8Q&#umPGJxqCa(QcMYHJzL{`6};73BzbW5gM-Ea;agoBZY=6Hn|tHK)=f@h&L_8MLk~>;n8SV4YxoP?(@_VhGueOjEAG$cwP-ClSz@?"
    "5N1-3M1UTUARTLQ*(~mn2@mCrZ$huIn!WvHa{!;(+O)Hh+eIIb3t7~uk<DLrmq8MH>x#Zk_!SqsX4tOhl#G06s0;5pSlsrYqPtij*Xa#5=FRl="
    "?uuaQ7kZ2_7LB7YW70kmrATv20<a<#mT%Gr_C5id*wL6YO?~z+*sY2+zsDOymATG7fppK5EkU4@FtX(Ny6Wg_*9|~=ri+WDBXmja+m2h#oawo*"
    "o^sTp#kL?O<tuh^cMPL6#Yo>3>~%tFT^h}mID^xo8|06n9l^YBv#61sxj?WnnhC})mO~Y{o<}{u+=xlQ&Fbo3M3AN2%_RyX!ek9cJyb9HN$?AK"
    "VEF$)rc;h+ndCj-{$~~LDsyZVm7w?a7yaf~3@zj-%VEnmNhek1C*}FDU11vR(ryODmZ37>^7bi|G~inPT}+~A#7vFU-p8mTwkgW7G=xTa%#mgE"
    "K<gkJ*HdCqR#wQ;L60qA5R2xq@hYYpYZAdLl$h`GH51=?pqXlJIf^FzF8QF|RpDj&ggN^8Mck6u1}EuzQHPVylg1kG@Skg*S(7g*1{)GYNg;TW"
    "9k@6f19WBmC`R5Y0Jvc#GU4cdp17sx;f4qEq@hG74e9%OnqmQ1dz^VQ?P<~W;6-T;;^K|6%Yb)wpYMJZx2Z);Z#XaFF5bGY&AyLL?fO|%1F#Mj"
    "CaBt>crvQy*fI#+&1i+)#aPT*zfC`0(sW+U<-8;@BAtUp6&5p~&W*1Mj~xe<gp+6ycxK}v2G<nSysr58sx%E@{$e(VSWz_7#^~TBgG?>U2$Xn3"
    "s@dq<aV2`qzNp^hkr$Lu%a=h5VHqll>o+9W^>rFcSSczzk-#TJ)bK1A=zWI~pG(gHZYteXhM_|Ve3QfT62&|`A!}JhD|*)_R+A}AWY+4C434Qq"
    "ZOm;kXjL_2WN9=1TDOE)6>xb9$ucBh_>F@0cW^!k%!q_}c}vK(s9G8+iiSBLO&9x_+SNEuT@@0Bu}`n;azJ*|{6m(MnOUKV(m9>Zqul}Lafrhg"
    "qsFoch#?e+9QEd()~=ZsRh8nKX;C)B>?UUbzNKeyom18VXyx{pr|?{-##bx?6mWfWd;z=zcfoNEekX;*ImoBAhegEYE@PbOqFLC|=ho2r?y8v<"
    "^xR?l$Et6|W@)E)p32>F=4=8YB!%<iRAxoDYr@$%OBl`LZa;14zz7Ghq^!L=&&yPmy|i$@yya~1{ql-Lbte@Zxf)4QVjV(exW$qIAsKn^!>J^Y"
    "_2<xr>G~CzRAjVp_U=#!<C_Ylg%&t)pq75gP@sXNbaW2rfy0#*6(@kAmAym2-X~u{?h&uMZXYi4(_NH%NK`FOiRMd`FJ5@^@zu&54J=f5p3;`r"
    "^P|%A!>Tno4&@cMyab)QYD9o|i;txp+KeHz$p<bZ>gB~Py0ye$**DwOf=xrlnO`*+LLY~v-OVCk)h1dNDqa>qjxP+m8AQhF)B<s4Dj+sP1<%Q`"
    "WRb0@j0^{d<Lg~(UmBZLDEgO5cfkox2C&1IwsMqCyVRM)g<Y88p^yRn37h7)_3oh@l%7y7i;96h`IGy~vSv2@R<z)7$93YK3a@t^C8*jZY9vhG"
    "c$jYFCkQ$^)c*5^%m4mg|HuEr1c_-ytPl34bGC*3iGP3p2?)p9w~Z!ZyQu8cLh@t{Oa_euT$$!pn{h&#ja52!GVJI6m)Ea0>GdiaIg)_5x<Hi+"
    "RU!Ln7A*Ve*2znB67Yr}e|_%Uj^uX?)rkt35ZO#1_LqrigB5!v0X|oPg|vQtTg^JS;%!AfHH0X=l4HwvaAfsrK8FF>H}8jgs?9Ko_i1T!xzNkK"
    "dsO;H3qK1Vk3E3@RIb?|g|%Uh)X|6z6e=6L<Lr|aEK+CdQspzw%7{NC>GmNp>1yIPX)r&2+1X|?tHx+FkUzDYRt&f(=&CPVK{Al1j_iA{8)viP"
    "UUJfhq1&L!jfD|f8G;6IPR>k2BPzPaF5_mC;j$ZBT><RorcW0sCTc<u@C%!KI>x6opx|O$#*P%Ko}4^^GYUnL5;><zVyMHYY@)M^ajeZ0(MDoh"
    "YqHCccxUjC7u250ffu|eiIY%p4vK~*Je(?r&hJ^YMF>rN=uyr%0U1*!8ivnfWTCy6|8O4y4jif6>S`RvzAdsz8b5JRQSB*-Xl$=7vv7xLiJHuT"
    "aV!`x$fZ`+*1iA?HkQ*qn|*qWVNaL|laSkD09*$5E8Gr@AtH&Bx)W#7f?;CritZGK(PWO4+ouQL>YO$yo|AQy!O_EPvf=3d#>{uA?}L%7QbMRr"
    "y$0YgovThUVxFJ^Vvg`z39U=J*x~D0xK#@qa*?0Yt4De=C=CpD!*y*=O^@1sWdvX!Tc+Pags^HNbW#?ONg|sTxh2VC$%BM<5ol_A*Ele;Nv4TR"
    "h8z7k8e%rtay#j0)s&^h3jX9W_bFcEyTLN2ILg1&>8<Rv-*ib<zGV8*fWF7)aB*46q%VjaD6Fena4c;3tJF1;X37rFij7rs$p|YMoQ*eV%v`F2"
    "V4SXoh1JToAWn+GlrDy2rs-7#b<!tUK*qJCK}MxVYNZT<oC2183aD0PVQ3$)7j5zMQ%$ODgOv@mhohs-c$y}MCypxPh=fIdB?{S?9ge)@A+cJd"
    "&`b49E)FkpaB4`U+R9Yip={XbGqcPw(fVkh$}B+pEQ-(5SA#=h38#q6r{>+@mLnOLvjI#<B|4{Vl3pR!mRo9?jM*g3de89Jc=7ql$xuwzjy(?8"
    "^%4I*s`K%YRGu<BhisT6NkL3i4*2fmkppTS8%7h7)>AcN&7D>GR6>Nta2O;?<Er4Ws&kJH(DriF%A{Ga4DU00^3=Xlic_4VO%6?xtllcfcjO!$"
    "vsa8UV7POuNA|JPl{7IuojJ<wEs`_5e=sm4t}XkC?q)J^SIv-cNlj++|M&U7m>@Zyn?Tg(tX9@OrP$fm%Godzqg%Nc!pA{kbkfwI(X(rk<Gdx>"
    "^?p_!YErUq=7GeReajdPnLd3oX?=ormD_K*`aGEX0?$aU;&}~fdR;&PtC;2&`y5ehEOIqRiV)wX0S6~BX5ZS~xi17O;*e`;@Oz6XtPq2=!j8<{"
    "jH^Brk`v95Jx-#MM(?xXSQTT<QZy7I*95Kst~4>$_mud6-bJVwIkpS>1Wcr7T6t2%416Cj2k|Xhw1+gol48iXZ=m7U5pq>dP}E*U%|wh5tC|e1"
    "ier9MWTjAr`7W3mvCb6XL={oiS-3eV0X!53*mzWqSb_X{#>{@Q2VdBoRHtW3bhgi-2&Li}fddP%7fU*tj|wsD>1QF3hVpZW<B-#aY)lnuGy$wG"
    "-wmV#BCAGUJLW)cS)30!InrO#b7Oj}42w_f4(Dta4lefDqTDLNTs-#j_&5tKN691!zWjk2uv815zuu{Nu?dpo;9)5zkF&c%b6|Zhu6CI^<a8On"
    "HS{~9?#4|%tjjS&CdwgjqlaMhv#Jrh!?@`o`!sGJT5IIOlY98Bv~`0s9-nB??lcR*3g!N_Oe<IHZPEB<Uk%A&mMMnt64Oi92ypIlZ85W#+Hnja"
    "O<dB~V$tJF7ltOhQhsS2d*4|x&umyu_S6d8K4Npnc^Z|bwXV?-$dNVu86^dwqN8kVRo7r+DRjQ`IE7KX<g);=m9t=?Vs0SwZarwNCG+vbzOY8v"
    "I7W=_=e|bmpN2I+Q{{cVh{1$L<;TF`#tsHehxVcQDQe!7=``>Hb@~+(PiIUN@hv#H#0&DlxIPQo=e)<HTAV(GAoVg~#k#yd=i=xtYDt7oz*iTP"
    "CRWEHFt@q*AbVfW!PVA&03Sg?jf9^X&{}8IxrX28KrD@WZCU)nuHbAQ8niGb7D@O9^VyF%Mg<D@50Q(xwyfQwar+gG=R6y+wMW8l1Qce3eD}r?"
    "_c>PoIm_vd_i5&QKP7$I71xMxmOM#{t*pcM^Gd@jCC29Z2zhSI)MilM>Y~xKVE!7p3jx}PzG{&*pcYg_+ni>NP!xRj$+1|=XYW?gkWwS$^m)cs"
    "Cncb+&#S2#jF`jvWBHO6>iE_Pgg3>Z`Wfm#6%BhRF>AtsbZQM!cOT;<{gNHEE2fKJlS6Yg$H$j*lQfqT6oiJ{i^`P^4Egjb&9fP`N_bRsgCJSC"
    ">oE4fj(#>eX}biXl<X_0nAS-QZGTF?humtgU6p5BP}i1*r*bIqJO=i{qr2FKz?b}J8hh4k{H|pf+GYSjE-8?!G(7Ykn*7VlAr9cnvpX?qRKs~5"
    "x*XU^MkrO+&?DJaA_5EddX=*4*`;h)h|7_xS(zUQlmP|)@hwD2XSHd9x0Z!X)vB?}_tBFcGUU{7Ca_~F%a!VVBx(xLo>C5Acjr2X@?j-Q%}QRH"
    "TtAi2^~5AZD%curkf7<=L=KGbTpHC;)SxrEP8z6q!N4(7P%TuhB+l2g^{8syhs*=AqtJx{<&tAa-B4IX0I|uudO1{cnYxyEjHa-gIhC$zlax@R"
    "XeCDWJuySDCQ4PajK99~#P^;I&WIZt->8k$m_F1MpBeNACOsQV-~i)A&q9)qCW(M(<7#D1k=qDlpX#zV`GBadeG(&`sW08PC_W4_)nzHooy72}"
    "7DN0nQ4<9s&Y$kopocaA9B&vxq)57j)Q%jpYY;es2b37gdNTKpGqPsw1Dq^CKE7qND_x@36hmgDV<*>VeP~`$VLv+!ROVLQS*?j;$v10tsuF0l"
    "^z9H2=hk6t|I)}`A7Z(*NC5l^gVEWz)3j55CasKsas?As(^6DLK5Pac;kSr9Fm}08AZ?GPz(I%Q()7#r<uOpBvzEthY$BeVS4bAfv{PO;ZG$NN"
    "Pt6yIR?aZgT_ubGz`L&#qk*d^bwI_e7S&co(hUci^2o_GSIFG>-jlblH+B`Gx517I9*R~!cAk`^ox4p04azp}3HQP<w`YX}JO=B|MAo&7$j)Nt"
    "fZ?gWfI>!vTA>z#=#BwjN0b}cL<9u}COO@ESQWKIVDbttaqy(vYjXP$QpH8#-%x6CNDVGjBiEj&wKO5u$m0Ach74j;m-36TJene|1Az=2Wdx<C"
    "4mFuWwJMXXN;in2j^K5&MI0c!d?6TJ-i()!<~_<h!kRG@1Sz04Hi%a4ja{6%pL|(fRc)LzfWQ=dZ=vB+=i~;MBnB67(4bT_qJ+I^lbeyV#(m)s"
    "bF&$20}Gda^3F5CTkIl1Vd(kzO8KQtzeNf<RoJeg5GWp(NB}e+_Sc}J2ze_9!WSmp=<(wq4fF?VO)fEbXuJ1#0#jkRXk4F&rjJZh4i|8k#tj(h"
    "AZchvBJBo*!lL?6bsF3O=dsNrHh5HHgCE4}M)^#&=)o4NsXb~*IWFyPN;1(aQMd+jp)t$AvQgm$JIOUL&mm=TCgucFRev?sBhu6ecbHK|BO(vS"
    "#u?XIjL2iU_}q$z6QJ_q3{f}^#WkFUSwsNUg|?w~3L4#p)}NufipBWK6-h|pr<0+iIyna_Hmc*C^><iYt4;?zc4qG4hWE~b$yurMqM}+J>n35Y"
    "-}z{E6mU<Y#$A^16xCCw*m>*fv#-GM&C2)kZ&D|&(76^SNtU>m`6;>cO|#$olVb6!mYbB<zD$Z{zHJp6YVN*wU7S<&rEqI|?3I&3>C#v%-M-cg"
    ";ZE22TAC6YWPA~queL5n3!x<GX)L=LdRIo{qerx;Q_`*PYw-p1z8d;oN)3t3^)78M_Dz-dYWI7e+}S%f1L~dBm3mfyUF%o5134CwNWs0=C1!Pg"
    "#3ID6_3mJOiJe_qm!uTaQ+i)p8TzQ3u6$!XFYknlW%x4k*^V4K-s?d_Ug}5a|7}58j3`*+WUgPUquIG}Z6ZTTQp6R{q98e>r7d#zQ0&Wzo%PM-"
    "KF>;fI_vIYhjPnj51H?CvuMb59kKmR3$0&E|2$n)nIp8Z(qr9{2c=kyXyOw07)F=_)m~=<ol9cceEuo-+8$ql<9m-tdY0RxU1x%u?1|<R(57o="
    "`MseKd|+y!By6|7jptujcBa%Tx6pcGgZ<ZXW#9aDuR~*E^1aGg%VaMU9d}{LrbOg<)XH>yTju(dN$#!5zrkGBy80-}#mV#&>>I=Hoon()2~=5v"
    "u|c+W$B2i%3$ewbcAxV{?-8Sk+l8?#X6ht=?aU3FzcIeFV@9h*B=r}RRO!Y{G=f1;R8E9s>BKfn!sxFamVR_GSD#!+^8(bP7d%Sn&4Jlzz2TzK"
    "GoU(Ozf{l=oRf~o5HtQevilZ4=FQ(1?}?qZ?2~(6G}8U`T1dxe5PLCeK5M>0WY5Z+d;_TaXH^iqcf<RpV9H0GgQtibmlRLnFUs=jYo$3tW-Y?Y"
    "tUPM`*at{C=H5s*mGD+az<zcZ`lfQ<Ecv~NQ(Lm2c%9N0HU96FX|dfG^yMAZB5JJ_6};EhY;4QOG{<=ljk-mPq^ge_QInX`HxG&!r6q057w2nV"
    "Y#>-aH5rq|o_`h6z9ZsKtb8vT^ktRNNC{T{##;|&u`YYEf+cRyd^fX8w=S$7fV}phKP9%=Iaxu%uMsA`2b`m7cC<kByHIrA8NJ?y*8+*74yljx"
    "RL6AuI1iIv1>la^n)Q}PRwC?Yz4@k5U)Z<&{Imd#7n}MwMUI;kou!>pr@tR(9shE4F7KU@x(c)za2u~P=5@x3|D8%{nW#49I&F_&0gaLOD^?qq"
    "Si0+LC%^CKz1bBKMY}eC*KrCaf92h}N$!;KY(ow1^%I?%>1+-TycE@{v7`KN<m^prz6juW{<2rKMnOCL2&#*_tD$G%GjaQlYH%<=-8*x*R^1E!"
    "*V_BParLad+tjq&l2XqiMc>V&@sa=5w8Tf9Lm2vnQ7h5vWSWOxQzw0Iy7!VK)7^{0UF`JaE<YCszfuVFF4HFFTgBn;Ra)x9s%7AIzBfp2#B+)h"
    "Qt$}hsmlac4hpbWC>m(b6EjI#>FDH>De%d(NOyXqwOBmPPK-ubi7+3miA(N1u?t(sFSr>=-ttAzSI&!UoSCfh+I&!S)(b@m4Fyea@Ap(xRG{&y"
    ")u5fR5ch$f&`+lM(0&}LN}Kf~87A0S<;I{jxV?bRS6^1^RsRBm>O9+f#b|S*ZGxw>wTpOj*od!F7982nRJFQrDc$!b>dY!^e<EI#a)>JiX(qp#"
    "F*QA@Qwx0xldZ{3#t#*r^C7&o(oy?nrJN$Cgb8UrYm9z8?$nYlz#(eWPk!JQK5SfpM|^!95g&}N+|*rVaMMTe*Ih9lZE8PehX)|lOKciOZ&mrR"
    "l^Rxs-;(}f0Bv=7IWtNMzGGK^Jg0IWj+2^Vr+kx<vHXg$<1e}V1J%UsXX>_d5*bLN-Rgdc4x!L$V5+Q+X<*VvPYJKr6`KdEj+ceU0~_cK3QFH$"
    "=C@E}CbJe0<jcXcqMVivxSv7szmG6y`SPO`JAL6*0=f3B_v_fZX26HjOz#C=DO@1mlt0rtd+m0{%v!m-dql{wf|~jCeHT)=rq?2eOa|f`J->u4"
    "&f)AmQl>kS(9!KotfkB0z-XV+PyVH*W(aO{+D){mXj#QL0#94+UpXkc`iqMeZax+ka&g!DRQl<_6{W!pk!$3?CRDd%Gp0@gUx>&4x}49Mq?5Ab"
    "6bO*#dY$Y`5l^gxd4^9kla*i{_WVt@ZVmEYr5z@t^r5wejxSAucOuEn%DCKi%cm-bjlE<9R>0I78xe|b2I=`Wmc%|mT=QFYauVTFe0;L2blOM-"
    "*F2$Q9Zhexi|V>1@@p}B0FB)$7rCaBgzi{=B>~PNL+E3&a`NAMgY~iOkXrUoCy{<|fRb-__n@hinWEwRXwTx*0L7sePIgvsxO;i!g}ffmE3NT>"
    "8rDoiB000^nT!o<7~l6q+BZgMvU1p@5h{jE(9V?m1!qq>f`*dcx?&@@D+i%8h#hb?+a(^S87thQ?BHhTdRA-SE8RI-Os(-^!Y4PZh(-0R{U)94"
    "(!RK#?oNrG9=V#&&lD{IAeIz?_N9yEzw2S4ipo;QpglCpI2~^GMZ4Mbd1YK0o(F_QDbu5BiiPs9%+;fR38Sa4R)_ZARr*!pb@VL;J(6u~Uuxu="
    "2SxWIy~|7Xtx)o=$5?&ki|P4m&XQIn-maaEAQE?a9SrO%^-bxo=^GVZ-l(h*e@?wHV)3tnOW40|snBOTNlNT5+Af2F>v!dSC1`s8A<M^`SBUY&"
    "^LL0$?eA&zt&FYqPB$EM-ShYh;d2@JeJCzE&{Tm_5eE&(KMM#iIq>8@<r{NF+nk6=L5@hz{;Z2R6bio1Zxh$QzY<7HIzwsQ+cYM9ixI=v7b&>7"
    ">EbJaRT@Zhf=ho09LEeUk7ZbtxqRnDLRg1ctDNPyoI}%`-j6XgQbl?$jr`^iMo@3w)et42s!ho!v9V>y-br-VokB;(0^)Y^Bv&uLi)U^kfPJ?F"
    "_`l>=FTC}1jIOt);=1lFr@067F8neFo18EqGUSZGJ<dVvz69sL=}n9z!TdX&cwhDC_Ctt?%&q*W8Dd0a4Z>B?k9;bm&&S6vhQI*3IYNbmj85yP"
    "w4+;VQvLdZ(RA0BLgDvU%}krK(|v1`^M*8E8of-QY5ox7G7G_Dgj9SZ8C_8K1MfxR0tnUzvj8q+EZ$30FhJfTIiS}SGh%G7=j5k|dTqq<q8|-C"
    "-q8`J!Xq7=eAG>rH%Ir&K+vvZDFdKXd}p{LNBt%<TdOO|B*drmsV`~E+X_|IZ2gqsFx&%-U1-qq8IfGnS&in<SD~nIXu>5dX}HDmQq80tndPmY"
    "Nn848wsC(ItV7mb^P?HY<?&eGo|m{-;9b9w35p^#Ymr^IFnGfQj9bz2;HA#c$=L_r1Si;*%@H~?SnaD6Rt{ZT>O)JMPeHR_J*f<?on(zmpH+i?"
    "a|LMqtcZAcEA!1B3im!|<wPkTaLX@Y5^_aTQ<*}zyIl&mm3$ZdFuNC*yQjm+Pl^t%p+dq{svaq#ZRX6@diovgE?p_cUAU-JT5e^{;#FtUgxA{V"
    "#gx6b=|r!AS!^8eraBLsUe(5MOC?%~3KO8K-nj;~GzNqr$Vb#JuWSKiO1u<p=;@Uzc38sHQZiLKQ-QbAOBsD}o$QMB^9x3E`kUD)PVaY>6wl*}"
    "+4b=*6pIB$nXNs+3@AOWA9NIntvfV|>`pNislDtnucEq7QR(YsJ{N;zx<+x0`3kuLnn^Ev!S!Ho%TZlAGi(mcZhaKadEt=fNfyD*LH3?EpoDZ6"
    "TUnPmx_dpv0}N#7!p5)SC!H}iiK2_V_>@Mity30{p?HphFXPv5Ca-sT#36SN$H=O7)!!x`FQLmWpyZF+`jF|d(OdH+J$3s|&z!J-o5B8-Dh=5*"
    "6B_ClG&~LTvlLB`3}4OLpJ%Ybfyv&0ei`q6nDpH8mPPHH`jK0lD!KH$RZlMYi{ZxoAYCbd2wOUo)tPq<``2B#R>|B|?w50Cl(4PP4=q-38US7Y"
    "2n|xaG!{#&eymH~osQx0@H)j`EM2e4qK_<o*uz2kXYSY!Q`4x<x<>nqmrUhblsUeR!vr2q`|F%D)TIW6k1F(E2_vsev8A_VNj9;FdlwU+r-U8F"
    "QF(Gc^)n5;Vf5u0%@|lQLF6*00)$TLfiZJ%LaA>nN?P1v%N}vg2g$yPJ-<ynU%40yds$bw)0t7UYFpL=H>z^54x&K-a93`Ng3*)#_(+WP@s*K&"
    "A8Smej2p>P(VTHC@M<t8;N=Kd@jM$g1q3UkYh~m(63#^qF;dBZ)~u+m1nDVZ5*aPH=i3D57uN<ns6CGgTIFrd^(FCmrurMZL~r)t4hWibUga-A"
    "u5kOP1ny30dM?3eL91)Hb7p$gg(J=?Uqf8ZG}Vn*w}lo6j?end%}_9O;@eVJSpdE%$EYuDMP>Udi-Z7tqB$zm<3~DF(^Y*wmH>NyU-qfoe{dT#"
    "k)Py={ZK8x;zJ5|^Oer^;$o!d(l_77MiWt?8tJR^T&s_)AL^rpB@|t6qY#HxMO-h>+rN_fO9sg4fceF<UG}c!O(;2B?6%VoU)#wVPsYZy8IG&q"
    "&7Jea(s&!0991i3oV{etrN#5oCVGFTdWG5FTyHaMdHVoxeLOm12xKRF5Ei?7<$?;cp9@CUZFh2!Zm}h@rI$k%)XozU-&Y{F76_2y(<ouM_JT;s"
    "r(C<Aet$oi<C0_T39YnRJ|Sn!SjT<-aPy?Q7w0b~mn)gjOl*HCva;rNR7;;7U+SBgXyA%t66Qg^ZA?@b`q5?W(Kj%j!Tow=MPUaM6u!-M!tJbC"
    "y10{_gROi?71YZQNEszn4dkxna6~upP9_hN#75K}tF$zxR~|h)M&;X9qQiJD#|SMN9WC^>$c$QOKAu9cH4JStw-2q6$<^njHqFZ<aY=U;Md4W$"
    "pQCld3sjM%vM^0bbCYW&+(j(JyFfZuz(kAn4^_0cP+%<Dj~=#!%E9UR49vl@ERF!9VGl1Xhob1Hb%UjSRM!(G1c(U69T|S1f#~JYh5AS}a)uF$"
    "W4`FsWICUUZ)7?O0s=O6JW+U3Nv4gkAh;#@auBwBe4~}a%shcrzTR_C-LQF2AUA-Sk!L1lgB)G_uv5FJ$SXoYg$?hAGMQ@?-%K%cd-@$WXQcY8"
    "vDGl7#i6;Q%j*J@Ioe<co8nOCn7<x%`Fir?ak#K?Z|BwzSPZpluVWxdRpdJ`x-aS1R7iC9Uy3TjzPr5hnTh3T8Qr`mq4AP|Y9oY$dKePsNc#DR"
    "y};30(tp~ZNBLoDc6`p|6?^Yf+}}oePFA?D64aXDfNn-q>1rVLR-)x|Nb(OL&7A4+@|JmsQ!S*v4X|;sdh8YmwcllLjm@Fg+g~78n#fD?xWDe*"
    "00zR)qV!^}JsepDS9%O&4}t4P_63FE+Xf|R*Xd*$zvkH5HGnk~S0BVx5|MuB8y;xxkmln|yge@kQa(Sgos8#)v4bltvKBEXhQZ5PoT{6_sAvII"
    "Uk+gjS8v^&P3Or6w0T%5YzWLzfYYc80_tLA-O<?jw3qX4xvQzdbai6H!bC-yJ6CpX!gFfPMLjk1<GlwGh-1SkAX1{547zGL+0-{-N)6`Jbjo6K"
    "iHlmkWFSo>xoVPZ@O!m-xGhgqnF<<aHHNaJ;Ro{xz6kfJOH1?7jBPR#9~MLfZ*pcZdMr{T7}N+1t?qj7h0D&C%q=;7*odc(I6)e$ri0(wDx55y"
    "p0*96|L>pwKg5gn9{"
)

def negative_controls(src):
    root=src.split("# KERNEL START\n",1)[1].split("\n# KERNEL END",1)[0]
    for j,(old,new) in enumerate(MUT):
        need(root.count(old)==1,"ambiguous mutation %s"%j)
        ns=globals().copy()
        exec(compile(root.replace(old,new),"<kernel-mutant>","exec"),ns)
        import types
        f=types.FunctionType(small_probe.__code__,ns)
        try:
            f()
        except (ValueError,IndexError,TypeError):
            continue
        raise ValueError("survived source mutant %s"%j)
    return len(MUT)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw=Path(__file__).read_bytes()
    need(b"\r" not in raw and not raw.startswith(bytes([239,187,191])) and max(map(len,raw.splitlines()))<=240,"source hygiene")
    src=raw.decode("utf-8")
    tree=ast.parse(src)
    for x in ast.walk(tree):
        need(not isinstance(x,ast.Assert) and not isinstance(getattr(x,"value",None),float),"source gate")
        need(getattr(x,"attr","")!="bit_count" and type(x).__name__!="Match","source syntax gate")
        if isinstance(x,ast.BinOp) and isinstance(x.op,ast.Pow):
            need(not isinstance(x.right,ast.UnaryOp),"power")
    small_probe()
    muts=negative_controls(src)
    exact,ends=theory_checks()
    spoke_caps()
    cox,syl=cox_group()
    action=independent_group()
    data=zlib.decompress(base64.b85decode("".join(DATA)))
    need(hashlib.sha256(data).hexdigest()==CERT_SHA,"embedded corpus")
    r,sat=json.loads(data)
    noniso=set()
    degrees=Counter()
    neg={"C","TC","P","TP"}
    need(set(sat)=={k for k in r if k.startswith("M-")},"m10 keys")
    for k,(hc,p) in r.items():
        a=build(k,action)
        need(nonempty_connected(a) and all(len(row)==len(a[0]) for row in a),"regular connected")
        need(all(i not in row and all(i in a[j] for j in row) for i,row in enumerate(a)),"simple symmetric")
        need(hc==(k not in neg) and valid(a,p,hc),"original certificate "+k)
        if k in sat:
            cyc,q=sat[k]
            need(cyc and valid(a,q,True),"Cadical second certificate")
            need(pinbound(a)==2,"root stabilizer")
            noniso.add(closed_walks(a))
            degrees[len(a[0])]+=1
    need(len(noniso)==len(sat)==15 and degrees=={4:2,5:13},"distinct graphs")
    need(len(r)==47 and rooted_exhaust(set_graph(2))==(24,0) and rooted_exhaust(set_graph(3,True))==(600,0),"critical cases")
    print("47 connected labelled graphs; HP=47 HC=43 noHC=4; rooted P=24/0 C=600/0")
    print("MUT10: order=720 index=360 root=2 involutions=45 fixed-point-free=0; 15 nonisomorphic (2x4,13x5), 30 HC witnesses")
    print("Coxeter: fullAut=%d Sylow7=%d normalizer=42"% (cox,syl))
    print("strand brute=%d rectangle endpoints=%d exact extrema checked source-mutants=%d"% (exact,ends,muts))
    print("max HC spokes: GP(17,4)=14/17; GP(37,6)=30/37; nine further endpoint spectra")
    print("certificate-sha256="+CERT_SHA)


if __name__=="__main__":
    main()
