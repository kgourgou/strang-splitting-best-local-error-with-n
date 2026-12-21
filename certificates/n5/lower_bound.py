"""Exact rational Markov-generator pair of local order five.
Run with: uv run --with sympy lower_bound.py
"""
import sympy as s
from pathlib import Path

def comm(a,b):return a*b-b*a
n=5
R=s.ones(n,1).row_join(s.Matrix(n,4,lambda i,j: int(i==j)-int(i==4)))
T=s.zeros(4)
for i in range(3):T[i+1,i]=1
N=s.zeros(4);N[0,3]=1

def embed(U):return R*s.diag(s.zeros(1),U)*R.inv()
P=s.ones(n)/n
B=embed(T)+10*(P-s.eye(n))
C=embed(N-T/2)+10*(P-s.eye(n))
assert B*s.ones(n,1)==s.zeros(n,1)
assert C*s.ones(n,1)==s.zeros(n,1)
assert all(M[i,j]>=0 for M in [B,C] for i in range(n) for j in range(n) if i!=j)
Q=comm(B,C);u=v=Q
results=[]
for k in range(1,6):
    u=comm(C,u);v=-comm(B,v)/2
    diff=u-v
    results.append((k,diff==s.zeros(n)))
    if k<=2:assert diff==s.zeros(n)
    if k==3:assert diff!=s.zeros(n);failure=diff
report='B = '+str(B)+'\nC = '+str(C)+'\nQ = '+str(Q)+'\nX^k Q = Y^k Q: '+str(results)+'\nfirst failure at k=3, local order p=5\nD3 = '+str(failure)+'\n'
print(report)
Path(__file__).with_name('lower_bound.txt').write_text(report)
