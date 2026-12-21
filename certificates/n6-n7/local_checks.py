import sys,time,json
from pathlib import Path
import sympy as s
from sympy.polys.rings import ring
def comm(a,b):return a*b-b*a
parts=tuple(map(int,sys.argv[1].split(','))); n=sum(parts)
out=Path(__file__).resolve().parent/'local';out.mkdir(exist_ok=True);tag='_'.join(map(str,parts))
N=s.zeros(n);start=0
for size in parts:
    for i in range(start,start+size-1):N[i,i+1]=1
    start+=size
z=s.symbols('z:'+str(n*n));Z=s.Matrix(n,n,z)
L=s.linear_eq_to_matrix(list(comm(N,comm(N,Z))),z)[0]
bas=L.nullspace();a=s.symbols('a:'+str(len(bas)))
B=sum((p*s.Matrix(n,n,v) for p,v in zip(a,bas)),s.zeros(n))
# Scalar shifts do not affect ad_B; remove one diagonal parameter exactly.
B=B-B[n-1,n-1]*s.eye(n)
print(parts,'parameters',len(a),flush=True)
V=N;conditions=[]
for k in range(1,6):
    V=comm(B,V).applyfunc(s.expand)
    H=comm(N,V).applyfunc(s.expand)
    if k in (3,5):conditions+=list(H)
polys=list(set(p for p in conditions if p!=0))
print('polys',len(polys),'terms',sum(len(s.Add.make_args(p)) for p in polys),flush=True)
(out/(tag+'_conditions.txt')).write_text(str(B)+'\n'+str(polys))
t=time.time();gb=s.groebner(polys,*a,order='grevlex',domain=s.QQ)
print('GB',len(gb.polys),'seconds',time.time()-t,flush=True)
(out/(tag+'_data.json')).write_text(json.dumps({'parts':parts,'N':list(map(str,N)),
    'B':list(map(str,B)),'parameters':list(map(str,a)),
    'gb':list(map(str,[p.as_expr() for p in gb.polys]))},indent=2))
# Project ad_B onto ker(ad_N). This space has dimension c. If the first c
# iterates stay in it, Cayley-Hamilton of the projected map proves they all do.
# A smaller constant space W invariant under every admissible ad_B.
ws=[N];pivots={}
def insert(M):
    v=s.Matrix(M)
    for pivot,w in sorted(pivots.items()):v-=v[pivot]*w
    if not any(v):return False
    pivot=next(i for i,x in enumerate(v) if x);v=v/v[pivot]
    pivots[pivot]=v;return True
insert(list(N));cursor=0
while cursor<len(ws):
    w=ws[cursor];cursor+=1
    for bv in bas:
        new=comm(s.Matrix(n,n,bv),w)
        if insert(list(new)):ws.append(new)
W=s.Matrix.hstack(*(s.Matrix(list(w)) for w in ws))
NW=s.Matrix.hstack(*(s.Matrix(list(comm(N,w))) for w in ws))
c=len(ws)-NW.rank()
print('invariant W',len(ws),'centralizing dimension',c,flush=True)
(out/(tag+'_space.json')).write_text(json.dumps({'W':[[str(x) for x in w] for w in ws],
    'centralizing_dimension':c},indent=2))
R,*gens=ring(','.join(map(str,a)),s.QQ,order='grevlex')
bs=[R.from_expr(p) for p in B];ns=[R.from_expr(p) for p in N]
gs=[R.from_expr(p.as_expr()) for p in gb.polys]
def reduce(p):return p.div(gs)[1] if gs else p
def bracket(A,V):
    return [reduce(sum((A[i*n+l]*V[l*n+j]-V[i*n+l]*A[l*n+j]
                       for l in range(n)),R.zero)) for i in range(n) for j in range(n)]
V=ns
for k in range(1,c+1):
    V=bracket(bs,V)
    H=bracket(ns,V)
    nonzero=[p for p in H if p!=0]
    print(k,len(nonzero),flush=True)
    if nonzero:
        (out/(tag+'_remainder.txt')).write_text(str(H));break
    if not any(V):break
else:print('ALL CERTIFIED',flush=True)
