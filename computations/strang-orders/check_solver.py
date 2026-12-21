"""Check that the solver encoding recognizes the exact seven-state order-nine pair."""
import json
from pathlib import Path
import sympy as sp
import z3
import mk

case=mk.prepare((2,2,1,1))
b=sp.zeros(6);b[1,2]=-1
for i,j in [(2,4),(4,1),(4,5),(5,4),(5,5)]:b[i,j]=1
perm=[0,2,1,3,4,5]
b=b.extract(perm,perm)-sp.eye(6) # scalar cut in the parameterization
for order,expected in [(7,z3.unsat),(9,z3.sat),(11,z3.unsat)]:
    solver,B,N=mk.build_query(case,order,10)
    solver.add(*[B[i][j]==mk.rational(b[i,j]) for i in range(6) for j in range(6)])
    result=solver.check();assert result==expected,(order,result)
    print('Fixed exact pair: order',order,'query',result)
    if result==z3.sat:
        model=solver.model()
        reduced=[[z3.simplify(model.eval(x,model_completion=True)) for x in row] for row in B]
        mk.verify_reduced(reduced,N,order)
        witness=mk.markov_witness(reduced,N,order)
        Path(__file__).with_name('solver_checked_witness.json').write_text(json.dumps(witness,indent=2)+'\n')
        # Independent arithmetic engine for the reconstructed rational full matrices.
        Bfull=sp.Matrix(witness['B']);Cfull=sp.Matrix(witness['C'])
        u=v=mk.comm(Bfull,Cfull)
        for k in range(1,8):
            u=mk.comm(Cfull,u);v=-mk.comm(Bfull,v)/2
            assert (u==v)==(k<7)
        print('  Reconstructed Markov matrices independently verified with SymPy.')
