"""Simple integer reduced pair and exact rational 7-state order-nine example."""
import json
from pathlib import Path
import sympy as s
def comm(a,b):return a*b-b*a
b=s.zeros(6);b[1,2]=-1
for i,j in [(2,4),(4,1),(4,5),(5,4),(5,5)]:b[i,j]=1
N=s.zeros(6);N[0,2]=N[1,3]=1
V=N
for k in range(1,8):
    V=comm(b,V);H=comm(N,V)
    if k<=6:assert H==s.zeros(6)
    else:
        expected=s.zeros(6);expected[0,3]=2;assert H==expected
n=7;R=s.ones(n,1).row_join(s.Matrix(n,6,lambda i,j:int(i==j)-int(i==6)))
def embed(U):return R*s.diag(s.zeros(1),U)*R.inv()
P=s.ones(n)/n
B=embed(b)+14*(P-s.eye(n));C=embed(N-b/2)+14*(P-s.eye(n))
mins=[]
for M in (B,C):
    assert M*s.ones(n,1)==s.zeros(n,1)
    mins.append(min(M[i,j] for i in range(n) for j in range(n) if i!=j))
    assert mins[-1]>0
Q=comm(B,C);u=v=Q;equal=[]
for k in range(1,8):
    u=comm(C,u);v=-comm(B,v)/2;equal.append(u==v)
assert equal==[True]*6+[False]
E=s.zeros(6);E[0,3]=1
assert u-v==embed(E)/32
strings=lambda M:[[str(x) for x in row] for row in M.tolist()]
data={'n':7,'local_order':9,'reduced_B':strings(b),'reduced_D':strings(N),
      'B':strings(B),'C':strings(C),'minimum_offdiagonal':list(map(str,mins)),
      'equalities_k1_to_k7':equal,'failure_k7':strings(u-v)}
out=Path(__file__).resolve().parent
(out/'example_7_order9.json').write_text(json.dumps(data,indent=2)+'\n')
print('Minimum off-diagonal rates:',mins,'Krylov equalities:',equal)
print('B =',B);print('C =',C);print('X^7 Q-Y^7 Q =',u-v)
