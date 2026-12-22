"""Finite Tutte shore certificate. Python 3.9+, standard library only."""
import argparse
import hashlib
import sys
from collections import Counter, defaultdict
from itertools import combinations, product
from pathlib import Path

class Failed(Exception):
    pass

def need(condition, message):
    if not condition:
        raise Failed(message)

def seqs():
 layers=defaultdict(set)
 for p in ('11111','2111','221'):
  P=[5-int(x)for x in p]+[5]*(13-len(p))
  layers[13].add(tuple(sorted(P)))
 rules=defaultdict(lambda:defaultdict(set))
 for n in range(13,1,-1):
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
PC=[bin(x).count('1') for x in range(1<<14)]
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
def ok(A):
 n=len(A);E=vedges(A)
 if n<5:return True
 if len(E)>=2*n-2 and strong(n,E):return False
 # Any previously untested subgraph contains the inserted last vertex.
 for k in range(n-1,4,-1):
  for I in combinations(range(n-1),k-1):
   J=I+(n-1,);B=(1<<(n-1))+sum(1<<u for u in I)
   if sum(PC[A[v]&B]for v in J)<4*(k-1):continue
   F=[(i,j)for j,v in enumerate(J)for i,w in enumerate(J[:j])if A[v]>>w&1]
   if strong(k,F):return False
 return True
def census():
 L,R=seqs();G={(0,):[(0,)]};rows=[];last=[]
 for n in range(1,13):
  O=defaultdict(dict);cand=chk=0
  for seq,graphs in G.items():
   for A in graphs:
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
      good=ok(V)
      if n==12:last.append((V,good))
      if not good:continue
      chk+=1
      O[sn][canon(V)]=V
  G={s:list(o.values())for s,o in O.items()}
  rows.append((n+1,cand,chk,sum(map(len,G.values()))))
 return rows,last
def shp(n):
 m=3**(n-1); full=(1<<m)-1
 T=[]
 for i in range(n-1):
  d=3**i
  rep=full//((1<<(3*d))-1)
  a=((1<<d)-1)*rep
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
def smallgraphs():
 G=[(0,)]
 yield G
 for n in range(1,8):
  O={}
  for A in G:
   deg=[PC[x]for x in A];m=sum(deg)//2
   for b in range(1<<n):
    d=PC[b]
    if d>5 or (n==7 and m+d<14):continue
    if any(y+(b>>v&1)<d or y+(b>>v&1)>5 for v,y in enumerate(deg)):continue
    J=tuple(a+((b>>i&1)<<n)for i,a in enumerate(A))+(b,)
    O[canon(J)]=J
  G=list(O.values())
  yield G

def trshift(x,d,k,sgn):
 if d==k:return x
 w=3**d;t=x//w%3
 return x+(((t+sgn)%3)-t)*w

def lookup(A,x):
 r=len(A);K=r
 E=vedges(A)+[(i,K)for i in indices(x)]
 if r+1 not in S:S[r+1]=shp(r+1)
 _,T=S[r+1];paths=[1];base=[0]*(r+1)
 for u,v in E:
  base[u]+=1;base[v]-=1
  w,a,an,c,cn=T[u];f=paths[-1]
  q=((f&cn)<<w)|((f&c)>>(2*w))
  if v!=K:
   w,a,an,c,cn=T[v];q=((q&an)>>w)|((q&a)<<(2*w))
  paths.append(f|q)
 p=[5-PC[A[i]]-(x>>i&1)for i in range(r)]
 p.append(5-sum(p))
 ports=[i for i,z in enumerate(p)for j in range(z)]
 need(len(ports)==5,'port count')
 answers=[]
 for t in range(5):
  v=ports[t]
  need(0<=v<=K,'star endpoint')
  internal=[-z+2*(v==i)for i,z in enumerate(p)]
  code=sum((internal[i]-base[i])%3*3**i for i in range(r))
  if not (paths[-1]>>code&1):
   answers.append(None);continue
  bits=0
  for j in range(len(E)-1,-1,-1):
   if paths[j]>>code&1:continue
   a,b=E[j];code=trshift(trshift(code,a,r,-1),b,r,1)
   need(paths[j]>>code&1,'reverse DP')
   bits|=1<<j
  net=[0]*(r+1)
  for j,(a,b) in enumerate(E):
   h=1-2*(bits>>j&1);net[a]+=h;net[b]-=h
  for j,i in enumerate(ports):
   net[i]+=1-2*(j==t)
  need(not any(h%3 for h in net),'extended star conservation')
  answers.append(bits)
 return answers

def templates(A):
 r=len(A)
 for x in range(1<<r):
  p=[5-PC[a]-(x>>i&1)for i,a in enumerate(A)]
  if min(p)<0 or max(p)>2 or sum(p)>5:continue
  if 5-sum(p)+PC[x]<5:continue
  yield x

def mincut(A,x):
 r=len(A);K=r;z=r+1
 p=[5-PC[a]-(x>>i&1)for i,a in enumerate(A)]
 E=vedges(A)+[(i,K)for i in indices(x)]+[(i,z)for i,t in enumerate(p)for j in range(t)]+[(K,z)]*(5-sum(p))
 return min(sum((s>>a^s>>b)&1 for a,b in E)for s in range(1,1<<(r+1)))

def quotients():
 Q=[];h=hashlib.sha256()
 for L in smallgraphs():
  r=len(L[0]);a=b=0
  for A in L:
   for x in templates(A):
    a+=1;ans=lookup(A,x)
    if None in ans:
     need(mincut(A,x)<5,'non-full five-connected quotient')
    else:
     b+=1
     for y in ans:h.update(y.to_bytes(4,'little'))
  Q.append((r,len(L),a,b))
 return Q,h.hexdigest()

DIAMOND=((0,1),(0,2),(1,2),(0,3),(1,3))
def explicit(n,E):
 D={}
 for j in range(1<<len(E)):
  a=[0]*n
  for i,(u,v) in enumerate(E):
   z=1-2*(j>>i&1);a[u]+=z;a[v]-=z
  D[tuple(x%3 for x in a)]=j
 return D

def miss(n,E):
 hit=explicit(n,E)
 return {x for x in product(range(3),repeat=n)if sum(x)%3==0 and x not in hit}

def induced(A,I):
 return [(i,j)for j,v in enumerate(I)for i,w in enumerate(I[:j]) if A[v]>>w&1]

def matrix(n,E):
 a=[0]*n
 for u,v in E:a[u]|=1<<v;a[v]|=1<<u
 return tuple(a)

def contains(A,H):
 n=len(A);k=len(H)
 return any(canon(matrix(k,induced(A,I)))==canon(H)for I in combinations(range(n),k))

def seeds():
 counts=[];minimal=[]
 for k,G in enumerate(smallgraphs(),1):
  if k>6:break
  if k<5:continue
  t=0;basis=[]
  for A in G:
   E=vedges(A)
   if not strong(k,E):continue
   t+=1
   if any(strong(k,E[:i]+E[i+1:]) for i in range(len(E))):continue
   if k==6 and any(strong(5,induced(A,I))for I in combinations(range(6),5)):continue
   basis.append(canon(A))
  counts.append(t);minimal.append(sorted(basis))
 return counts,minimal

def labelfinal(last):
 rows=[];relab=0
 for A,flag in last:
  n=len(A);found=[]
  for k in range(5,n+1):
   for I in combinations(range(n),k):
    E=induced(A,I)
    if len(E)>=2*k-2 and strong(k,E):
     found.append((I,E));break
   if found:break
  need(not flag and found,'final strong core lookup')
  I,E=found[0];code=canon(A)
  for u in range(n):
   J=tuple((v+u)%n for v in range(n))
   need(canon(matrix(n,induced(A,J)))==code,'cyclic relabel')
   relab+=1
  rows.append((code,len(I)))
 return sorted(rows),relab

def decode(n,code):
 return matrix(n,[(u,v)for v in range(n)for u in range(v)if code>>(v*(v-1)//2+u)&1])

def original(A):
 n=len(A);E=vedges(A);r=n-1
 need(n==13 and len(E)==30 and max(PC[a]for a in A)<=5,'shore format')
 P=[v for v,a in enumerate(A)for j in range(5-PC[a])]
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

def terminalwitness(L):
 witnesses=[];count=0
 for code,k in L:
  A=decode(13,code);E,P,W=original(A)
  need(all(v is not None for v in W),'terminal five original stars')
  for shift in range(13):
   J=[(u+shift)%13 for u in range(13)]
   E1=[(J[a],J[b])for a,b in E];P1=[J[v]for v in P]
   for t,x in enumerate(W):checkstar(13,E1,P1,t,x);count+=1
  witnesses.append((format(code,'x'),W))
 return witnesses,count

def anchorlocal():
 counts=[]
 for plus in (0,1):
  E=DIAMOND+(((2,3),)if plus else ())
  row=[]
  for side in (0,1):
   c=0
   for a,b in product(range(16),repeat=2):
    F=E+tuple((i,4)for i in indices(a))+tuple((i,5)for i in indices(b))+(((4,5),)if side else ())
    A=matrix(6,F)
    if max(PC[x]for x in A)>5:continue
    if any(strong(5,induced(A,I))for I in combinations(range(6),5)) or strong(6,vedges(A)):continue
    c+=1
   row.append(c)
  counts.append(row)
 return counts

def probes():
 D=DIAMOND;K=D+((2,3),)
 need(miss(4,D)=={(0,0,1,2),(0,0,2,1),(1,1,2,2),(2,2,1,1)},'diamond')
 need(miss(4,K)=={(0,0,0,0)},'K4')
 need(miss(5,K+((0,4),(1,4)))=={(1,1,0,0,1),(2,2,0,0,2)},'K4 two neighbors')
 W=matrix(5,[(0,i)for i in range(1,5)]+[(1,2),(2,3),(3,4),(1,4)])
 U=matrix(6,[(0,2),(0,3),(1,3),(0,4),(1,4),(2,4),(0,5),(1,5),(2,5),(3,5)])
 need(strong(5,vedges(W)) and strong(6,vedges(U)),'minimal seeds')
 for A in [W,U]:
  E=vedges(A);n=len(A)
  need(not any(strong(n,E[:i]+E[i+1:])for i in range(len(E))),'edge minimal')
 need(not strong(4,D) and not strong(4,K),'local negatives')
 need(canon(matrix(4,D))==canon(matrix(4,[(3-b,3-a)for a,b in D])),'isomorphism')
 need(PC[29]==4 and list(indices(13))==[0,2,3],'mask arithmetic')
 need(trshift(2,0,1,1)==0 and trshift(0,0,1,-1)==2 and trshift(0,1,1,1)==0,'ternary wrap')
 need(vedges(matrix(4,D))==list(D),'edge indices')
 need(induced(matrix(4,D),(2,3,0))==[(0,2),(1,2)],'restriction')
 need(len(list(templates((0,))))==0,'bad template')
 # A four-clique outside a hub; all four outside vertices join the hub.
 # Each has one port, and the hub has the fifth; the completed graph is K6.
 R=matrix(4,K);x=15
 need(list(templates(R))==[x],'port budget')
 need(mincut(R,x)==5,'K6 cut')
 need(lookup(R,x)==[j for j in lookup(R,x)if j is not None] and len(lookup(R,x))==5,'K6 stars')
 for b in explicit(4,K):
  need(any((b[0]+b[j])%3 for j in (1,2,3)),'K4 pair replacement')
 L,RU=seqs()
 need(len(L[13])==3 and all(sum(q)==60 for q in L[13]),'root profiles')
 need(RU[1][(0,)]=={(1,(0,))},'minimum insertion')
 return True
def smokechecks():
 probes()
 F=((1,2),(2,3),(3,4),(0,3),(1,4),(0,4))
 M=matrix(5,F)
 need(ok(M),'sparse reduced')
 W=matrix(5,[(0,i)for i in range(1,5)]+[(1,2),(2,3),(3,4),(1,4)])
 need(not ok(W),'W4 pruning')
 need(canon((0,0))!=canon((2,1)),'isomorphism distinguish edges')
 need(list(templates((0,)))==[],'port singleton')
 need(trshift(5,1,3,1)==8 and trshift(2,1,3,-1)==8,'digit place')
 return True

# MUTATION ENTRIES
def mutants():
 src=Path(__file__).read_text(encoding='utf-8').split('# MUTATION ENTRIES')[0]
 mutations=[
  ("'11111','2111','221'","'11111','2111'"),
  ("(d,tuple(x-1 for x in inds))","(d,tuple(x for x in inds))"),
  ("5-int(x)","4-int(x)"),
  ("a=x&-x;yield","a=1<<(x.bit_length()-1);yield"),
  ("(A[u]>>v)&1","(A[u]>>u)&1"),
  ("if 2**len(E)<3**(n-1)","if 2**len(E)<3**(n+1)"),
  ("P|=q","P=q"),
  ("if P==full:return True","if P!=full:return True"),
  ("if n<5:return True","if n<=5:return True"),
  ("for u,v in E:a[u]|=1<<v;a[v]|=1<<u","for u,v in E:a[u]|=1<<v"),
  ("if A[v]>>w&1]","if A[v]>>v&1]"),
  ("z=1-2*(j>>i&1)","z=1-(j>>i&1)"),
  ("if d==k:return x","if d>=k-1:return x"),
  ("w=3**d;t=x//w%3","w=2**d;t=x//w%3"),
  ("((t+sgn)%3)","((t-sgn)%3)"),
  ("5-PC[a]-(x>>i&1)","4-PC[a]-(x>>i&1)"),
  ("if 5-sum(p)+PC[x]<5:continue","if 5-sum(p)+PC[x]<=5:continue"),
  ("p.append(5-sum(p))","p.append(4-sum(p))"),
  ("internal=[-z+2*(v==i)","internal=[-z+2*(v!=i)"),
  ("bits|=1<<j","bits|=0<<j"),
  ("for s in range(1,1<<(r+1))","for s in range(0,1<<(r+1))"),
 ]
 for i,(u,v) in enumerate(mutations):
  need(u in src,'mutation anchor '+str(i))
  namespace={'__name__':'mutant'}
  exec(compile(src.replace(u,v),'<mutated-math>','exec'),namespace)
  try:namespace['smokechecks']()
  except namespace['Failed']:continue
  raise Failed('surviving source change '+str(i))
 return len(mutations)

def main():
 sys.stdout.reconfigure(encoding='utf-8',newline='\n')
 sys.stderr.reconfigure(encoding='utf-8',newline='\n')
 args=argparse.ArgumentParser()
 args.add_argument('--smoke',action='store_true')
 args.add_argument('--shore',help='nonnegative hexadecimal 78-bit triangular adjacency code')
 args.add_argument('--show-terminal',action='store_true')
 args.add_argument('--no-mutants',action='store_true')
 o=args.parse_args()
 if o.shore:
  c=int(o.shore,16);need(0<=c<1<<78,'78-bit code')
  print('edges, labeled ports, five orientation masks',original(decode(13,c)));return
 smokechecks()
 if not o.no_mutants:print('rejected mathematical source mutations',mutants())
 if o.smoke:return
 counts,bases=seeds();print('strong graphs on 5/6 vertices and minimal codes',counts,bases,flush=True)
 need(counts==[3,20] and all(len(a)==1 for a in bases),'seed count')
 rows,last=census();print('n/deduplicated parent augmentations/surviving augmentations/reduced types',rows,flush=True)
 need([v[3] for v in rows]==[1,2,5,15,58,240,1284,5531,6053,897,14,0],'all reduced layers')
 need(rows[-1][1:]==(14,0,0),'empty reduced shore family')
 L,rel=labelfinal(last);print('terminal canonical graph and least core sizes',L,'cyclic relabels',rel,flush=True)
 W,count=terminalwitness(L);print('direct labeled original directions',len(W)*5,'transport checks',count,'anchor masks',anchorlocal())
 need(count==910 and anchorlocal()==[[167,117],[121,91]],'terminal transport and complete local constraints')
 if o.show_terminal:print('canonical hex and explicit star directions',W)
 Q,h=quotients()
 print('quotients order/graphs/templates/full',Q,'direction stream sha256',h)
 need(h=='2f49096d13786e78b2a16baf0fc11a6073f88fc8bf9b6c762a97206bac8837f5','stable reconstructed directions')
 need([q[1]for q in Q]==[1,2,4,11,34,156,888,2803],'quotient atlas')
 need(sum(q[2]for q in Q)==22227 and sum(q[3]for q in Q)==22226,'quotient coverage')
 print('PASS: every simple five-edge-connected thirteen-vertex shore extends all five labeled stars.')
if __name__=='__main__':
 main()
