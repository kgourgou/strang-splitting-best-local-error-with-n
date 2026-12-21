"""Exact reproducible Strang examples; uv run --with sympy lower_bounds.py."""
import json
from pathlib import Path
import sympy as s

def comm(a,b): return a*b-b*a
out=Path(__file__).resolve().parent
for n in (6,7):
    d=n-1
    R=s.ones(n,1).row_join(s.Matrix(n,d,lambda i,j:int(i==j)-int(i==d)))
    T=s.zeros(d)
    for i in range(d-1): T[i+1,i]=1
    N=s.zeros(d); N[0,d-1]=1
    def embed(U): return R*s.diag(s.zeros(1),U)*R.inv()
    P=s.ones(n)/n
    B=embed(T)+10*(P-s.eye(n))
    C=embed(N-T/2)+10*(P-s.eye(n))
    mins=[]
    for M in (B,C):
        assert M*s.ones(n,1)==s.zeros(n,1)
        mins.append(min(M[i,j] for i in range(n) for j in range(n) if i!=j))
        assert mins[-1]>0
    Q=comm(B,C); u=v=Q
    equal=[]
    for k in range(1,6):
        u=comm(C,u); v=-comm(B,v)/2
        equal.append(u==v)
    assert equal==[True,True,True,True,False]
    def strings(M):return [[str(x) for x in row] for row in M.tolist()]
    data={'n':n,'local_order':7,'B':strings(B),'C':strings(C),
          'minimum_offdiagonal':list(map(str,mins)),
          'equalities_k1_to_k5':equal,'failure_k5':strings(u-v)}
    (out/f'example_{n}.json').write_text(json.dumps(data,indent=2)+'\n')
    print(n,'minimum rates',mins,'equalities',equal,'local order 7')
    print('B =',B);print('C =',C);print('failure =',u-v)
