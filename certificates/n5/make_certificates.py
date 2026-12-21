"""Generate exact, small algebraic certificates. No optimization or BCH.
Run: uv run --with sympy make_certificates.py
"""
import json
from pathlib import Path
import sympy as s
out=Path(__file__).resolve().parent

def matrix_strings(M):return [[str(x) for x in row] for row in M.tolist()]
def save(tag,N,B,params,extra):
    data={'case':tag,'N':matrix_strings(N),'B':matrix_strings(B),'parameters':list(map(str,params)),**extra}
    (out/(tag+'.json')).write_text(json.dumps(data,indent=2)+'\n')
a=s.symbols('a:7')
N=s.zeros(4)
for i in range(3):N[i,i+1]=1
B=s.Matrix([[3*a[4]-2*a[6],2*a[2]-a[5],a[0],a[1]],
            [0,2*a[4]-a[6],a[2],a[3]],[0,0,a[4],a[5]],[0,0,0,a[6]]])
save('regular_4',N,B,a,{'centralizer_coefficients':list(map(str,[a[4]-a[6],a[2]-a[5],a[0]-a[3]]))})
a=s.symbols('a:10');N=s.zeros(4);N[0,1]=N[1,2]=1
B=s.Matrix([[2*a[3]-a[6],a[0],a[1],a[2]],[0,a[3],a[4],a[5]],
            [0,0,a[6],0],[0,a[7],a[8],a[9]]])
d=a[3]-a[6];e=a[9]-a[3];t=a[5]*a[7]
branches=[{'substitution':{'a5':'0'},'coefficients':list(map(str,[2*d*d*(d+e),-5*d*d-3*d*e,4*d+e]))},
          {'substitution':{'a7':'0'},'coefficients':list(map(str,[2*d*d*(d-e),-5*d*d+3*d*e,4*d-e]))},
          {'substitution':{'a9':'a3'},'coefficients':list(map(str,[2*d*(d*d-t),-5*d*d+t,4*d]))}]
save('jordan_3_1',N,B,a,{'condition3_factor':str(2*t*e),'recurrences':branches})
a=s.symbols('a:12');N=s.zeros(4);N[0,2]=N[1,3]=1
B=s.Matrix([[a[0],a[1],a[4],a[5]],[a[2],a[3],a[6],a[7]],
            [0,0,a[8],a[9]],[0,0,a[10],a[11]]])
save('square_zero_rank2',N,B,a,{'invariant_basis_indices':[[0,2],[0,3],[1,2],[1,3]]})
a=s.symbols('a:15');N=s.zeros(4);N[0,1]=1
B=s.zeros(4);indices=[(i,j)for i in range(4)for j in range(4)if(i,j)!=(1,0)]
for p,(i,j)in zip(a,indices):B[i,j]=p
save('square_zero_rank1',N,B,a,{'u_index':0,'v_index':1})
print('Wrote four exact Jordan-case certificates.')
