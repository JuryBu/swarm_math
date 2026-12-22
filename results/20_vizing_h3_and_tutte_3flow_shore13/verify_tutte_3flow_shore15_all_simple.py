"""Wave 5: simple order-15 five-coronas; exact reductions and finite census."""
import argparse
import hashlib
import sys
from collections import Counter, defaultdict
from itertools import combinations, product, combinations_with_replacement
from pathlib import Path

class Failed(Exception):
    pass

def need(condition, message):
    if not condition:
        raise Failed(message)

def roots(mode):
 L=defaultdict(set)
 if mode=='shore':
  for p in ('11111','2111','221'):
   L[15].add(tuple(sorted([5-int(x)for x in p]+[5]*(15-len(p)))))
 elif mode=='quotient':
  for n in range(2,12):
   for q in combinations_with_replacement(range(3,n),n):
    if sum(max(0,5-x)for x in q)>5:continue
    if sum(x>5 for x in q)>(15-n)//4:continue
    if sum(q)%2:continue
    L[n].add(q)
 else:raise ValueError('mode')
 return L

def seqs(mode):
 layers=roots(mode)
 rules=defaultdict(lambda:defaultdict(set))
 for n in range(max(layers),1,-1):
  for s in layers[n]:
   d=s[0]; tail=s[1:]
   for inds in set(tuple(tail[i]for i in I)for I in combinations(range(n-1),d)):
    if inds and inds[0]==0:continue
    a=list(tail)
    for x in inds:a.remove(x)
    p=tuple(sorted(a+[x-1 for x in inds]))
    if any(sum(p[-k:])>k*(k-1)+sum(min(x,k)for x in p[:-k]) for k in range(1,n)):continue
    layers[n-1].add(p);rules[n-1][p].add((d,tuple(x-1 for x in inds)))
 return layers,rules
PC=[bin(x).count('1') for x in range(1<<16)]
def indices(x):
 while x:
  a=x&-x;yield a.bit_length()-1;x-=a
def canon(A):
 n=len(A)
 def f(c):
  while True:
   key=[(c[u],tuple(sorted(c[v]for v in indices(A[u]))))for u in range(n)]
   ids={k:i for i,k in enumerate(sorted(set(key)))}
   a=tuple(ids[k]for k in key)
   if len(ids)==len(set(c)):break
   c=a
  groups={}
  for i,j in enumerate(a):groups.setdefault(j,[]).append(i)
  cls=min((g for g in groups.values() if len(g)>1 and any((A[g[0]]^A[v])&~((1<<g[0])|(1<<v))for v in g[1:])),key=lambda g:(len(g),a[g[0]]),default=None)
  if cls is None:
   order=sorted(range(n),key=a.__getitem__)
   return sum(int((A[u]>>v)&1)<<(i*(i-1)//2+j) for i,u in enumerate(order)for j,v in enumerate(order[:i]))
  return min(f(a[:v]+(len(groups),)+a[v+1:]) for v in cls)
 return f(tuple(PC[v]for v in A))
def vedges(A):
 return [(v,u)for u,B in enumerate(A)for v in indices(B&((1<<u)-1))]
def prep(A):
 n=len(A)
 if n<4:return []
 e=[0]*(1<<n);D=[];whole=(1<<n)-1
 for I in range(1,1<<n):
  h=I&-I;r=I^h;i=h.bit_length()-1
  e[I]=e[r]+PC[A[i]&r];j=PC[I];t=2*j-e[I]
  if j<4 or t>10:continue
  two=0;bad=False
  for i in indices(I):
   x=PC[A[i]&I]
   if x<2:bad=True;break
   if x==2:two|=1<<i
  if bad or PC[two]>10:continue
  J=tuple(indices(I));v=tuple(J.index(i)if i in J else -1 for i in range(n))
  F=[(v[i],v[k])for k in J for i in indices(A[k]&I&((1<<k)-1))]
  D.append((I,max(3,t),two,v,j,F))
 return sorted(D,key=lambda e:e[-2])
def ok2(B,D):
 if PC[B]<3:return True
 for I,t,two,v,j,F in D:
  if two&~B:continue
  c=B&I
  if PC[c]<t:continue
  if strong(j+1,F+[(v[i],j)for i in indices(c)]):return False
 return True
def census(mode,cutoff=15):
 target=roots(mode);L,R=seqs(mode);G={(0,):[(0,)]};rows=[];last=[]
 for n in range(1,min(max(L),cutoff)):
  O=defaultdict(dict);cand=chk=0
  for seq,graphs in G.items():
   for A in graphs:
    D=prep(A)
    pools=defaultdict(list)
    for v,m in enumerate(A):pools[PC[m]].append(v)
    for d,iset in R[n][seq]:
     req=Counter(iset)
     groups=[list(combinations(pools[p],x))for p,x in req.items()]
     new=list(seq)
     for p in iset:new.remove(p)
     sn=tuple(sorted(new+[p+1 for p in iset]+[d]))
     if any(p not in req and p<d and pools[p]for p in pools):continue
     for prod in product(*groups):
      I=tuple(x for g in prod for x in g);B=sum(1<<i for i in I)
      V=tuple((m|((B>>v&1)<<n))for v,m in enumerate(A))+(B,)
      if min(PC[x]for x in V)<d:continue
      cand+=1
      good=ok2(B,D)
      if n==14:last.append((V,good))
      if not good:continue
      chk+=1
      O[sn][canon(V)]=V
  extra=sum(len(o)for s,o in O.items()if s in target[n+1])
  G={s:list(o.values())for s,o in O.items()}
  rows.append((n+1,cand,chk,sum(map(len,G.values())),extra))
 return rows,last
def shp(n):
 m=3**(n-1); full=(1<<m)-1
 T=[]
 for i in range(n-1):
  d=3**i
  a=(1<<d)-1;span=3*d
  while span<m:
   a|=(a<<span)|(a<<(2*span));span*=3
  T.append((d,a,full^a,a<<(2*d),full^(a<<(2*d))))
 return full,T
S={}
def strong(n,E):
 if n==1:return True
 if 2**len(E)<3**(n-1):return False
 if n not in S:S[n]=shp(n)
 full,T=S[n];P=1
 for u,v in E:
  d,a,an,c,cn=T[u]
  q=((P&cn)<<d)|((P&c)>>(2*d))
  if v<n-1:
   d,a,an,c,cn=T[v]
   q=((q&an)>>d)|((q&a)<<(2*d))
  P|=q
  if P==full:return True
 return False

def trshift(x,d,k,sgn):
 if d==k:return x
 w=3**d;t=x//w%3
 return x+(((t+sgn)%3)-t)*w

def induced(A,I):
 return [(i,j)for j,v in enumerate(I)for i,w in enumerate(I[:j]) if A[v]>>w&1]

def matrix(n,E):
 a=[0]*n
 for u,v in E:a[u]|=1<<v;a[v]|=1<<u
 return tuple(a)

def decode(n,code):
 return matrix(n,[(u,v)for v in range(n)for u in range(v)if code>>(v*(v-1)//2+u)&1])

def original(A):
 n=len(A);E=vedges(A);r=n-1
 need(n==15 and len(E)==35 and all(3<=PC[a]<=5 for a in A),'shore format')
 P=[v for v,a in enumerate(A)for j in range(5-PC[a])]
 need(len(P)==5,"five labeled ports")
 if n not in S:S[n]=shp(n)
 F,T=S[n];path=[1];base=[0]*n
 for u,v in E:
  f=path[-1];w,a,an,c,cn=T[u];q=((f&cn)<<w)|((f&c)>>(2*w))
  if v!=r:
   w,a,an,c,cn=T[v];q=((q&an)>>w)|((q&a)<<(2*w))
  path.append(f|q);base[u]+=1;base[v]-=1
 ans=[]
 for t in range(5):
  ext=[P.count(i)-2*(i==P[t])for i in range(n)]
  z=sum((-ext[i]-base[i])%3*3**i for i in range(r))
  if not(path[-1]>>z&1):ans.append(None);continue
  mask=0
  for j in range(len(E)-1,-1,-1):
   if path[j]>>z&1:continue
   u,v=E[j];z=trshift(trshift(z,u,r,-1),v,r,1);mask|=1<<j
   need(path[j]>>z&1,'original backtrack')
  checkstar(n,E,P,t,mask);ans.append(mask)
 return E,P,ans

def checkstar(n,E,P,t,mask):
 d=[0]*n
 for j,(u,v) in enumerate(E):
  q=1-2*(mask>>j&1);d[u]+=q;d[v]-=q
 for j,u in enumerate(P):d[u]+=1-2*(j==t)
 need(not any(x%3 for x in d),'original witness and named port')


def cut(A,P):
 n=len(A);degs=[PC[a]+P.count(i)for i,a in enumerate(A)]
 cuts=[0]*(1<<n)
 for X in range(1,1<<n):
  h=X&-X;v=h.bit_length()-1;Y=X^h
  cuts[X]=cuts[Y]+degs[v]-2*PC[A[v]&Y]
 return min(cuts[1:])

def ball(r):
 W=[()]
 for k in range(r):
  W.extend([w+(i,)for w in W if len(w)==k for i in range(5)if not w or i!=w[-1]])
 ix={w:j for j,w in enumerate(W)}
 M=[]
 for i in range(5):
  T=[]
  for j,w in enumerate(W):
   y=w[:-1]if w and w[-1]==i else w+(i,)
   T.append(ix.get(y,j))
  M.append(T)
 return W,M

def ballcheck(r):
 W,M=ball(r)
 need(len(W)==1+5*(4**r-1)//3,'word-ball size')
 for t in M:
  need(all(t[t[j]]==j for j in range(len(t))),'involution')
 for j,w in enumerate(W):
  h=0
  for i in w:h=M[i][h]
  need(h==j,'faithful word at empty word')
 return len(W)

def matchings(n):
 E=[];P=[];C=[];T=[]
 for i in range(n):
  for c in range(5):
   j=n+(i+c)%n
   if j==2*n-1:P.append(i);T.append(c)
   else:E.append((i,j));C.append(c)
 W=[sum((k==t)<<j for j,k in enumerate(C))for t in T]
 return E,P,W

def glue(n,E,P,W,J):
 m=len(E);U=[]
 for k,mask in ((0,W[0]),(n,W[J[0]])):
  for i,(u,v) in enumerate(E):
   if bool(mask>>i&1)!=(k!=0):u,v=v,u
   U.append((k+u,k+v))
 for i,v in enumerate(P):
  b=P[J[i]]+n
  U.append((b,v)if i==0 else (v,b))
 d=[0]*(2*n)
 for u,v in U:d[u]+=1;d[v]-=1
 need(all(x%3==0 for x in d),'glued labeled directions')
 return U

def intflow(n,E):
 # Cycle rounding, scaled by three. Parallel edges have separate indices.
 y=[1]*len(E)
 while True:
  A=[[]for _ in range(n)]
  for j,(u,v) in enumerate(E):
   if 0<y[j]<3:A[u].append((v,j,1));A[v].append((u,j,-1))
  root=next((i for i,a in enumerate(A)if a),None)
  if root is None:break
  pos={};path=[];u=root;last=-1
  while u not in pos:
   pos[u]=len(path);opts=[(v,j,s)for v,j,s in A[u]if j!=last]
   need(bool(opts),'fractional forest leaf')
   u,last,h=opts[0];path.append((last,h))
  circ=path[pos[u]:]
  z=min(3-y[j]if s==1 else y[j]for j,s in circ)
  for j,s in circ:y[j]+=s*z
 q=[1-v for v in y];d=[0]*n
 for (u,v),x in zip(E,q):d[u]+=x;d[v]-=x
 need(all(abs(t)in (1,2)for t in q)and not any(d),'nowhere-zero integer witness')
 return q

SAMPLES=('119fc00c0fa06800008f867301','215fc0140fa00055010f8a7021','40dfc0240c01ec16020f920321')
def samples():
 from itertools import permutations
 R=[]
 for code in SAMPLES:
  A=decode(15,int(code,16));E,P,W=original(A)
  need(cut(A,P)==5 and strong(15,E) and None not in W,'sample proof')
  R.append(W)
 E,P,W=matchings(8)
 need(sorted(P)==[3,4,5,6,7]and len(W)==5,'bipartite five ports')
 for j,w in enumerate(W):checkstar(15,E,P,j,w)
 for J in permutations(range(5)):
  whole=glue(15,E,P,W,J);intflow(30,whole)
 return R

def exceptional():
 pairs=list(combinations(range(5),2));E=[]
 for i,(u,v)in enumerate(pairs):
  E.extend(((u,5+i),(v,5+i)))
  for j in range(i):
   if set(pairs[j]).isdisjoint((u,v)):E.append((5+j,5+i))
 A=matrix(15,E);P=list(range(5));f=Counter()
 for J in combinations(range(15),4):
  I=sum(1<<j for j in J)
  f[sum(v<5 for v in J)+sum(PC[A[v]&I]for v in J)//2]+=1
 need(dict(f)=={0:5,1:100,2:225,3:350,4:475,5:210},'unique exceptional four-set histogram')
 code=sum(1<<(v*(v-1)//2+u)for u,v in E)
 need(code==int('13c12d24b06929586111228c00',16)and cut(A,P)==5 and strong(15,vedges(A)),'exceptional graph')
 return hex(code),dict(sorted(f.items())),original(A)[-1]

def tests():
 D=[(0,1),(0,2),(1,2),(0,3),(1,3)];K=D+[(2,3)]
 wheel=[(0,1),(0,2),(0,3),(0,4),(1,2),(2,3),(3,4),(1,4)]
 A=matrix(5,wheel);B=matrix(4,K)
 need(vedges(B)==K,'edge extraction')
 need(canon(B)==63 and canon(matrix(4,D))!=63,'canonical code')
 need(canon(matrix(4,[(3-j,3-i)for i,j in D]))==canon(matrix(4,D)),'relabel decision')
 need(PC[29]==4 and list(indices(13))==[0,2,3],'binary mask')
 need(strong(5,vedges(A)) and not strong(4,K),'wheel versus clique')
 need(all(not strong(5,wheel[:j]+wheel[j+1:])for j in range(8)),'wheel minimal')
 T=tuple(x&15 for x in A[:4]);D0=prep(T);b=A[4]
 need(not ok2(b,D0) and ok2(b&-b,D0),'required new wheel')
 need(len(D0)==1 and D0[0][0:3]==(15,3,10),'degree two coverage')
 need(cut(matrix(4,K),[0,1,2,3])==4 and cut((2,1),[0,0])==1,'cut recurrence')
 need(cut(matrix(3,D[:3]),[0])==1,'internal edges cancel in whole-shore cut')
 need(trshift(2,0,2,1)==0 and trshift(0,1,2,-1)==6 and trshift(4,2,2,1)==4,'ternary coordinates')
 need(sum(map(len,roots('shore').values()))==3 and all(sum(t)==70 for t in roots('shore')[15]),'shore profile')
 F,T=shp(5);need(F==(1<<81)-1 and all(a&(a<<d)==0 for d,a,an,c,cn in T),'ternary masks')
 # Each degree profile here bounds every non-singleton quotient deg excess, not arbitrary degree sums.
 Q=roots('quotient')
 need((3,4,4,4,5,5,5,5,5,5,5)in Q[11] and (4,)*7 not in Q[7],'quotient deficit')
 need((4,4,4,5,5,5,5,5,5,6,6)not in Q[11],'block capacity')
 need((4,4,4,4,4,5,5,5,5,5,6)not in Q[11],'degree parity')
 L,R=seqs('shore')
 need([len(L[i])for i in (4,9,14,15)]==[5,131,11,3]and R[1][(0,)]=={(1,(0,))},'parent spectra')
 r0,_=census('shore',5)
 need(r0[-1][:4]==(5,46,39,16),'reference order-five generation')
 W0=ballcheck(2)
 E,P,W=matchings(5);need(P==list(range(5))and W[0]!=W[2],'named factor')
 for j,w in enumerate(W):checkstar(9,E,P,j,w)
 J=(3,0,2,1,4);intflow(18,glue(9,E,P,W,J))
 return W0


def init_worker(mode):
 global RULES
 _,RULES=seqs(mode)
def batch(args):
 n,seq,codes=args;rels=RULES[n][seq];out=defaultdict(set);cand=kept=0
 for code in codes:
  A=decode(n,code);D=prep(A);pools=defaultdict(list)
  for v,m in enumerate(A):pools[PC[m]].append(v)
  for d,iset in rels:
   req=Counter(iset)
   if any(p not in req and p<d and pools[p]for p in pools):continue
   groups=[list(combinations(pools[p],x))for p,x in req.items()]
   new=list(seq)
   for p in iset:new.remove(p)
   sn=tuple(sorted(new+[p+1 for p in iset]+[d]))
   for prod in product(*groups):
    B=sum(1<<i for g in prod for i in g)
    V=tuple(m|((B>>v&1)<<n)for v,m in enumerate(A))+(B,)
    if min(PC[x]for x in V)<d:continue
    cand+=1
    if not ok2(B,D):continue
    kept+=1;out[sn].add(canon(V))
 return cand,kept,out

def parallel(mode,nmax,jobs):
 from multiprocessing import get_context
 from itertools import islice
 def blocks(n,G):
  for seq,S0 in G.items():
   it=iter(S0)
   while True:
    chunk=list(islice(it,64))
    if not chunk:break
    yield n,seq,chunk
 target=roots(mode);G={(0,):{0}};rows=[]
 with get_context('spawn').Pool(jobs,initializer=init_worker,initargs=(mode,))as pool:
  for n in range(1,nmax):
   cand=kept=0;O=defaultdict(set)
   for c,k,part in pool.imap_unordered(batch,blocks(n,G),chunksize=1):
    cand+=c;kept+=k
    for seq,items in part.items():O[seq].update(items)
   G=O;extra=sum(len(o)for s,o in G.items()if s in target[n+1])
   rows.append((n+1,cand,kept,sum(map(len,G.values())),extra))
 return rows

TERMINAL=(
 0x193e03c04c0609831212d9,0x2308c3e07803032186c8aa,0x463e03224442258b321a48,0x463e03c04c060183918f21,0x543e03c02c0e01019830f9,
 0x643e03c04c0609021630f9,0x671f03d04c060902060ce1,0x673d03a0540a0506060ce1,0xc8c0d3e07812020b0c1319,0x16031a1c8700649021630d9,
 0x16038630c30064e0c1212d9,0x1903e03c048040a448c72d9,0x1c6068c1a781c020c0c1319,0x32000b3c07014242619336a,0x3230343c0701606021830f9,
 0x380c26390640c0e030e0f21,0x3860193c070060e031212d9,0x3890d03c070040c048c72d9,0x5831e03e048040b06064ce1,0x6433c0380580c030e064ce1,
 0x67038831031034c890a0dc1,0x6e031823043188942918f01,0x70a3c0380181c028a81f1c1,0x70a3c0380181c028a8a2dc1,0x76038831009068d4a840dc1,
 0x7881e00f049048942940dc1,0x7883880d049048d4a840dc1,0x7903901c038014a8501f1c1,0x7903901c038028a8281f1c1,0x7a03a02a0061c070181f0e1,
 0x7a03a02a0061c0701864ce1,0x7c01a80f049048546840dc1,0x7c022c064709844809c4cc1,0x7c030c244111c4c411a4cc1,0x7c03c00701911414d140dc1,
 0x7c03c01603802814d01f1c1,0x7c03c02300318418e918f01,0x7c03c02301111414f118f01,0x7c03c02500294848e940dc1,0x7c03c02500914814e940dc1,
 0x7c03c02601812814d01f1c1,0x7c03c02601812828a81f1c1,
)
def terminal(codes):
 prof=roots('shore')[15];out=[]
 for code in codes:
  A=decode(14,code);D=prep(A)
  for d in (3,4):
   for J in combinations(range(14),d):
    B=sum(1<<v for v in J)
    V=tuple(m|((B>>v&1)<<14)for v,m in enumerate(A))+(B,)
    deg=tuple(sorted(PC[m]for m in V))
    if deg not in prof or deg[0]!=d:continue
    core=None
    for I,t,two,v,j,F in D:
     c=I&B
     if two&~B or PC[c]<t:continue
     if strong(j+1,F+[(v[i],j)for i in indices(c)]):
      core=I|(1<<14);break
    need(core is not None,'terminal core on labeled candidate')
    C=tuple(indices(core));U=induced(V,C)
    need(strong(len(C),U),'regenerated core induced edges')
    G,P,W=original(V);k=cut(V,P);full=strong(15,G)
    need(k<5 or(full and None not in W),'qualified terminal original stars')
    out.append((code+(B<<91),core,k,full,W))
 return out
def switched(m):
 cross=[(i,m+(i+c)%m)for i in range(m)for c in range(5)]
 e1=(1,m+1);e2=(2,m+2);w0=(1,2);w1=(m+1,m+2)
 rest=[e for e in cross if e not in (e1,e2)];stars=[e for e in cross if e[0]==0]
 counts=[]
 for edge in stars:
  g,h=(e2,e1)if set(e1)&set(edge)else(e1,e2)
  lock=set(g+edge);v=next(i for i in h if i not in lock)
  alt=next(e for e in cross if v in e and e!=h and not(set(e)&lock))
  fixed=(g,edge,alt);L={a for a,b in fixed};R={b for a,b in fixed};assigned={}
  def augment(a,seen):
   for x,b in cross:
    if x!=a or b in R or b in seen:continue
    seen.add(b)
    if b not in assigned or augment(assigned[b],seen):
     assigned[b]=a;return True
   return False
  for a in range(m):
   if a not in L:need(augment(a,set()),'three-edge matching extension')
  M=set(fixed)|{(a,b)for b,a in assigned.items()}
  need(len(M)==m and g in M and h not in M,'opposite switch-edge signs')
  D=[(b,a)if (a,b)in M else (a,b)for a,b in rest]
  D.extend(((h[0],g[0]),(g[1],h[1])))
  net=[0]*(2*m)
  for a,b in D:net[a]+=1;net[b]-=1
  need(not any(v%3 for v in net) and sum(b==0 for a,b in D)==1 and (edge[1],0)in D,'switched root signature')
  intflow(2*m,D);counts.append(len(M))
 return counts

# MUTATION FENCE
def mutants():
 src=Path(__file__).read_text(encoding='utf-8').split('# MUTATION FENCE')[0]
 M=[
 ("good=ok2(B,D)","good=True"),
 ("O[sn][canon(V)]=V","O[sn][0]=V"),
 ("'11111','2111','221'","'2111','221'"),
 ("5-int(x)","4-int(x)"),
 ("(d,tuple(x-1 for x in inds))","(d,tuple(x for x in inds))"),
 ("a=x&-x;yield","a=1<<(x.bit_length()-1);yield"),
 ("(A[u]>>v)&1","(A[u]>>u)&1"),
 ("for v in indices(B&((1<<u)-1))","for v in indices(B&((1<<u)-2))"),
 ("if x==2:two|=1<<i","if x==2:two|=0<<i"),
 ("D.append((I,max(3,t)","D.append((I,max(4,t)"),
 ("if PC[c]<t:continue","if PC[c]<=t:continue"),
 ("if PC[B]<3:return True","if PC[B]<=3:return True"),
 ("P|=q","P=q"),
 ("if P==full:return True","if P!=full:return True"),
 ("if d==k:return x","if d>=k-1:return x"),
 ("w=3**d;t=x//w%3","w=2**d;t=x//w%3"),
 ("((t+sgn)%3)","((t-sgn)%3)"),
 ("-2*PC[A[v]&Y]","-PC[A[v]&Y]"),
 ("+P.count(i)for i,a","+int(i in [])for i,a"),
 ("if not w or i!=w[-1]","if not w or i==w[-1]"),
 ("T.append(ix.get(y,j))","T.append(ix.get(y,0))"),
 ("y=w[:-1]if w and w[-1]==i","y=w[1:]if w and w[-1]==i"),
 ("(k==t)<<j","(k!=t)<<j"),
 ("d[u]+=1-2*(j==t)","d[u]+=1-2*(j!=t)"),
 ("(n,W[J[0]])","(n,W[0])"),
 ("(b,v)if i==0","(b,v)if i!=0"),
 ("q=[1-v for v in y]","q=[1+v for v in y]"),
 ("if sum(max(0,5-x)for x in q)>5","if sum(max(0,5-x)for x in q)>7"),
 ("if sum(x>5 for x in q)>(15-n)//4","if sum(x>5 for x in q)>(15-n)//2"),
 ("if sum(q)%2:continue","if sum(q)%2==0:continue"),
 ]
 for i,(a,b)in enumerate(M):
  need(src.count(a)==1,'source mutation site '+str(i))
  ns={'__name__':'mutated'}
  exec(compile(src.replace(a,b),'<math mutation>','exec'),ns)
  try:ns['tests']()
  except ns['Failed']:continue
  raise Failed('undetected mutation '+str(i))
 return len(M)

SHORE=(
 (2, 1, 1, 1),
 (3, 3, 3, 2),
 (4, 10, 10, 5),
 (5, 46, 39, 16),
 (6, 168, 157, 66),
 (7, 1024, 881, 318),
 (8, 6124, 5240, 2136),
 (9, 49074, 39796, 16012),
 (10, 426554, 312870, 134064),
 (11, 2949013, 1226565, 538554),
 (12, 8777044, 461630, 138136),
 (13, 1598272, 16679, 5902),
 (14, 21749, 98, 42),
 (15, 42, 0, 0),
)
QUOT=((2,1,1,1),(3,3,3,2),(4,8,8,4),(5,36,29,10),(6,97,86,35),
 (7,579,407,133),(8,2259,1104,406),(9,6390,391,113),(10,448,9,5),(11,5,0,0))
def main():
 sys.stdout.reconfigure(encoding='utf-8',newline='\n')
 sys.stderr.reconfigure(encoding='utf-8',newline='\n')
 ap=argparse.ArgumentParser()
 ap.add_argument('--full',action='store_true',help='from order one, replay the full large shore census')
 ap.add_argument('--show-terminal',action='store_true')
 ap.add_argument('--workers',type=int,default=1,help='full census worker cap, default serial')
 ap.add_argument('--shore',help='15-point triangular adjacency hex')
 x=ap.parse_args()
 if x.shore:
  v=int(x.shore,16);need(0<=v<1<<105,'105-bit encoding')
  A=decode(15,v);E,P,W=original(A)
  print('ports',P,'mincut',cut(A,P),'strong',strong(15,E),'star masks',W);return
 tests();print('source mutations rejected',mutants())
 q,_=census('quotient')
 need(tuple(row[:4]for row in q)==QUOT and all(row[-1]==0 for row in q),'entire quotient spectrum')
 print('quotients (n,attached,reduced,representatives,targets)',q)
 print('switched nonbipartite factor sizes',[switched(m)for m in (8,9,10)])
 print('explicit original orientations',samples());print('four-set exception',exceptional())
 term=terminal(TERMINAL);need(len(term)==len({row[0]for row in term})==42,'terminal size')
 need(Counter(PC[c]for g,c,k,f,W in term)=={9:4,11:13,12:1,13:21,14:3},'terminal core histogram')
 need(all(k==5 and f and None not in W for g,c,k,f,W in term),'all explicit terminal graphs')
 if x.show_terminal:
  for g,c,k,f,W in term:print(hex(g),hex(c),k,f,W)
 print('terminal min-core orders',sorted(Counter(PC[c] for g,c,k,f,W in term).items()))
 print('terminal cuts',sorted(Counter(k for g,c,k,f,W in term).items()),'whole strong',sum(f for g,c,k,f,W in term))
 print('glued integer flows',120,'reduced words including empty',ballcheck(5))
 if x.full:
  if not 1<=x.workers<=16:ap.error('workers must be 1..16')
  a=parallel('shore',15,x.workers)if x.workers>1 else census('shore')[0]
  print('original full census',a)
  need(tuple(r[:4]for r in a)==SHORE and a[-1][-1]==0,'all layers and no final residual')
 else:
  a,_=census('shore',8);print('original replay through order 8',a)
 print('PASS')

if __name__=='__main__':main()
