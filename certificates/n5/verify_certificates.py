"""Independent exact-arithmetic verifier for the M5 upper-bound certificates.
The global reduction and case reasoning are stated in RESULT.md.
Run: uv run --with sympy verify_certificates.py
"""
import json
from pathlib import Path
import sympy as s
root=Path(__file__).resolve().parent

def comm(A,B):return A*B-B*A
def zero(M):
    assert all(s.expand(x)==0 for x in M),str(M)
def load(tag):
    d=json.loads((root/(tag+'.json')).read_text())
    syms={p:s.Symbol(p)for p in d['parameters']}
    def parse(x):return s.sympify(x,locals=syms)
    N=s.Matrix([[parse(x)for x in row]for row in d['N']])
    B=s.Matrix([[parse(x)for x in row]for row in d['B']])
    # Check exhaustiveness of each LINEAR parametrization of ker(ad_N^2).
    z=s.symbols('z:16');Z=s.Matrix(4,4,z)
    L=s.linear_eq_to_matrix(list(comm(N,comm(N,Z))),z)[0]
    zero(comm(N,comm(N,B)))
    params=list(syms.values())
    coefficient=s.Matrix.hstack(*(B.diff(p).reshape(16,1)for p in params))
    assert coefficient.rank()==len(params)==16-L.rank()
    zero(B-sum((B.diff(p)*p for p in params),s.zeros(4)))
    print(tag+': exhaustive ker(ad_N^2) dimension '+str(len(params)))
    return d,N,B,syms,parse

d,N,B,p,parse=load('regular_4')
cs=list(map(parse,d['centralizer_coefficients']))
zero(comm(B,N)-sum((cs[j]*N**(j+1)for j in range(3)),s.zeros(4)))
# [B,N] polynomial in N implies ad_B preserves C[N].
print('  [B,N] is polynomial in N: exactness for every parameter value.')

d,N,B,p,parse=load('jordan_3_1')
K=[N]
for k in range(3):K.append(comm(B,K[-1]).applyfunc(s.expand))
zero(comm(N,K[1]));zero(comm(N,K[2]))
zero(comm(N,K[3])-parse(d['condition3_factor'])*N**2)
for branch in d['recurrences']:
    sub={p[k]:parse(v)for k,v in branch['substitution'].items()}
    T=B.subs(sub);V=[N]
    for k in range(3):V.append(comm(T,V[-1]).applyfunc(s.expand))
    cs=[parse(x).subs(sub)for x in branch['coefficients']]
    zero(V[3]-sum((cs[j]*V[j]for j in range(3)),s.zeros(4)))
    for j in range(3):zero(comm(N,V[j]))
    print('  Polynomial Krylov recurrence verified for '+str(branch['substitution']))
# factor=0 over C implies a5=0 OR a7=0 OR a9=a3; these branches are exhaustive.

d,N,B,p,parse=load('square_zero_rank2')
Q=comm(B,N)
zero(Q[:2,:2]);zero(Q[2:,:])
for i,j in d['invariant_basis_indices']:
    F=s.zeros(4);F[i,j]=1
    zero(comm(N,F));V=comm(B,F)
    zero(V[:2,:2]);zero(V[2:,:])
print('  Centralizing upper-right matrix subspace is ad_B-invariant.')

d,N,B,p,parse=load('square_zero_rank1')
u=d['u_index'];v=d['v_index'];m2=(B**2)[v,u];m3=(B**3)[v,u]
K=N
for j in range(3):K=comm(B,K).applyfunc(s.expand)
H3=comm(N,K)
zero(H3-(2*m3*N-3*m2*(N*B+B*N)))
assert s.expand(s.trace(B*H3)+6*m2**2)==0
print('  H3=2*m3*N-3*m2*(N*B+B*N), trace(B*H3)=-6*m2^2.')
print('  H3=0 forces m2=m3=0; Cayley-Hamilton then kills every moment.')
print('ALL EXACT UPPER-BOUND CERTIFICATES PASSED.')
