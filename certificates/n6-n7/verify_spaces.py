"""Independent rational linear-algebra audit of invariant-space certificates."""
import json
from pathlib import Path
import sympy as s
out=Path(__file__).resolve().parent
def comm(a,b):return a*b-b*a
tags=['4_1','3_2','3_1_1','5_1','4_2','4_1_1','3_3','3_1_1_1',
      '3_2_1','branch_b0','branch_b1','branch_b2','branch_b3',
      'square_canonical_5','square_canonical_6']
for tag in tags:
    d=json.loads((out/f'{tag}_space.json').read_text());n=int(len(d['N'])**.5)
    N=s.Matrix(n,n,d['N']);B=s.Matrix(n,n,d['B'])
    variables=[s.Symbol(p) for p in d['parameters']]
    coefficient_B=[B.diff(p) for p in variables]
    constant_B=B.subs({p:0 for p in variables})
    assert comm(N,comm(N,B))==s.zeros(n)
    assert B==constant_B+sum((p*M for p,M in zip(variables,coefficient_B)),s.zeros(n))
    W=s.Matrix.hstack(*(s.Matrix(w) for w in d['W']))
    assert W.rank()==W.cols
    annihilator=s.Matrix.vstack(*(v.T for v in W.T.nullspace())) if W.cols<n*n else s.zeros(0,n*n)
    assert annihilator*s.Matrix(list(N))==s.zeros(annihilator.rows,1)
    ws=[s.Matrix(n,n,W[:,j]) for j in range(W.cols)]
    for M in coefficient_B+[constant_B]:
        for w in ws:
            assert annihilator*s.Matrix(list(comm(M,w)))==s.zeros(annihilator.rows,1)
    NW=s.Matrix.hstack(*(s.Matrix(list(comm(N,w))) for w in ws))
    assert d['c']==W.cols-NW.rank()
    if not tag.startswith(('branch','square')):
        z=s.symbols('z:'+str(n*n));Z=s.Matrix(n,n,z)
        L=s.linear_eq_to_matrix(list(comm(N,comm(N,Z))),z)[0]
        coefficients=s.Matrix.hstack(*(s.Matrix(list(M)) for M in coefficient_B))
        assert coefficients.rank()==n*n-L.rank()-1 # entire kernel modulo scalars
        assert B[n-1,n-1]==0
    if tag.startswith('square'):
        V=N
        for k in range(3):V=comm(B,V)
        assert comm(N,V).applyfunc(s.expand)==s.zeros(n)
    if tag.startswith('branch'):
        full=json.loads((out/'3_2_1_space.json').read_text())
        original=s.Matrix(n,n,full['B'])
        substitutions={'branch_b0':{'a10':0,'a19':0},'branch_b1':{'a10':0,'a22':0},
                       'branch_b2':{'a16':0,'a19':0},'branch_b3':{'a16':0,'a22':0}}[tag]
        assert B==original.subs({s.Symbol(p):v for p,v in substitutions.items()})
    print(tag,'space dimension',W.cols,'centralizing dimension',d['c'],'verified')
