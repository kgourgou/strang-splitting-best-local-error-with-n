"""Independent exact checker reading matrices, not their construction."""
import json
from pathlib import Path
import sympy as s
def comm(a,b):return a*b-b*a
for name in ['example_6.json','example_7_order9.json']:
    data=json.loads(Path(__file__).with_name(name).read_text())
    B=s.Matrix(data['B']);C=s.Matrix(data['C']);n=B.rows
    for M in [B,C]:
        assert M*s.ones(n,1)==s.zeros(n,1)
        assert all(M[i,j]>=0 for i in range(n) for j in range(n) if i!=j)
    Q=comm(B,C);u=v=Q
    p=data['local_order']
    for k in range(1,p-1):
        u=comm(C,u);v=-comm(B,v)/2
        assert (u==v)==(k<p-2)
    print(name,'Markov constraints verified; first Krylov failure',p-2,'local order',p)
