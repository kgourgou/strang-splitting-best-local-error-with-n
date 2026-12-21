"""Independent verifier: matrices are hardcoded, not reconstructed from the search.
Run: uv run --with sympy verify_lower.py
"""
from pathlib import Path
import json
import sympy as s
from taylor_series import strang_error_series
root=Path(__file__).resolve().parent
B=s.Matrix([[-80,20,20,20,20],[28,-82,18,18,18],[18,28,-82,18,18],
            [18,18,28,-82,18],[16,16,16,26,-74]])/10
C=s.Matrix([[-82,18,18,28,18],[16,-79,21,21,21],[21,16,-79,21,21],
            [21,21,16,-79,21],[24,24,24,9,-81]])/10
F=s.Matrix([[-1,-1,-1,4,-1],[0,0,0,0,0],[0,0,0,0,0],
            [0,0,0,0,0],[1,1,1,-4,1]])/10
Z=s.zeros(5)
def comm(A,B):return A*B-B*A
for name,M in [('B',B),('C',C)]:
    assert M*s.ones(5,1)==s.zeros(5,1)
    off=[M[i,j]for i in range(5)for j in range(5)if i!=j]
    assert min(off)>0
    print(name+': row sums zero, minimum off-diagonal = '+str(min(off)))
Q=comm(B,C);U=V=Q
common=[]
for k in range(1,4):
    U=comm(C,U);V=-comm(B,V)/2
    if k<3:
        assert U==V
        common.append(U)
    else:assert U-V==F and F!=Z
    print('k='+str(k)+': equality = '+str(U==V))
# Independent direct exponential Taylor check through degree five; no BCH.
A=B+C
for m,coef in enumerate(strang_error_series(B,C,5)):
    assert (coef==Z)==(m<5)
print('Independent exponential Taylor coefficients vanish through degree 4, not degree 5.')
print('EXACT LOCAL ORDER = 5.')
def rows(M):return [[str(x)for x in row]for row in M.tolist()]
(root/'lower_certificate.json').write_text(json.dumps({'B':rows(B),'C':rows(C),'Q':rows(Q),
    'common_k1':rows(common[0]),'common_k2':rows(common[1]),'failure_k3':rows(F),
    'taylor_error_coefficient5':rows(coef)},indent=2)+'\n')
