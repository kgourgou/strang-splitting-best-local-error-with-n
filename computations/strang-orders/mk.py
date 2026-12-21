#!/usr/bin/env python3
# /// script
# requires-python = ">=3.11"
# dependencies = ["sympy==1.14.0", "z3-solver==5.1.0"]
# ///
"""Exact finite-order search. Dependencies: uv run --with sympy --with z3-solver mk.py.

Certified lookup by default for n<=7. --fresh performs the general algorithm.
Timeouts return bounds/unknown, never an invented value. No BCH or numerics.
"""
from pathlib import Path
import sympy as sp
import z3

CERTIFIED={2:3,3:3,4:5,5:5,6:7,7:9}

def partitions(n,maximum=None):
    if n==0:
        yield ()
        return
    for first in range(min(n,maximum or n),0,-1):
        for tail in partitions(n-first,first):yield (first,)+tail

def comm(A,B):return A*B-B*A

def prepare(parts):
    """Entire ker(ad_N^2) modulo scalars, and its common cyclic space."""
    d=sum(parts);N=sp.zeros(d);start=0
    for size in parts:
        for i in range(start,start+size-1):N[i,i+1]=1
        start+=size
    variables=sp.symbols('x:'+str(d*d));Z=sp.Matrix(d,d,variables)
    L=sp.linear_eq_to_matrix(list(comm(N,comm(N,Z))),variables)[0]
    scalar_cut=sp.zeros(1,d*d);scalar_cut[0,d*d-1]=1
    bs=[sp.Matrix(d,d,v) for v in L.col_join(scalar_cut).nullspace()]
    ws=[N];pivots={}
    def insert(M):
        v=sp.Matrix(list(M))
        for pivot,w in sorted(pivots.items()):v-=v[pivot]*w
        if not any(v):return False
        pivot=next(i for i,x in enumerate(v) if x);pivots[pivot]=v/v[pivot]
        return True
    insert(N);cursor=0
    while cursor<len(ws):
        w=ws[cursor];cursor+=1
        for b in bs:
            new=comm(b,w)
            if insert(new):ws.append(new)
    W=sp.Matrix.hstack(*(sp.Matrix(list(w)) for w in ws))
    HW=sp.Matrix.hstack(*(sp.Matrix(list(comm(N,w))) for w in ws))
    zs=[sp.Matrix(d,d,W*v) for v in HW.nullspace()]
    # c centralizing iterates force exactness by projected Cayley-Hamilton.
    c=len(zs);upper=c+2
    if upper%2==0:upper-=1
    return {'parts':parts,'N':N,'bs':bs,'zs':zs,'W':W,'upper':upper,'c':c,'Wdim':len(ws)}

def rational(x):
    x=sp.Rational(x)
    return z3.RealVal(f'{x.p}/{x.q}')

def sum_expr(items):
    items=list(items)
    return z3.Sum(items) if items else z3.RealVal(0)

def linear_matrix(basis,variables,d):
    return [[sum_expr(rational(M[i,j])*v for M,v in zip(basis,variables) if M[i,j]!=0)
             for j in range(d)] for i in range(d)]

def bracket(A,B):
    d=len(A)
    return [[z3.simplify(sum_expr(A[i][k]*B[k][j]-B[i][k]*A[k][j] for k in range(d)))
             for j in range(d)] for i in range(d)]

def zero_constraints(A):
    return [z3.simplify(x==0) for row in A for x in row
            if not z3.is_true(z3.simplify(x==0))]

def exact_true(predicate):
    return z3.is_true(z3.simplify(predicate))

def build_query(case,p,timeout):
    """Auxiliary Krylov coordinates keep every constraint at degree <=2."""
    d=sum(case['parts']);v=[z3.Real(f'b{i}') for i in range(len(case['bs']))]
    B=linear_matrix(case['bs'],v,d)
    N=[[rational(case['N'][i,j]) for j in range(d)] for i in range(d)]
    solver=z3.SolverFor('QF_NRA')
    if timeout:solver.set(timeout=round(1000*timeout))
    # First commutator centralizes N by the parameterization itself.
    previous=bracket(B,N)
    m=p-2
    for r in range(2,m):
        coordinates=[z3.Real(f'k{r}_{i}') for i in range(case['c'])]
        current=linear_matrix(case['zs'],coordinates,d)
        actual=bracket(B,previous)
        solver.add(*[z3.simplify(actual[i][j]==current[i][j])
                     for i in range(d) for j in range(d)])
        previous=current
    failure=bracket(N,bracket(B,previous))
    solver.add(z3.Or(*[x!=0 for row in failure for x in row]))
    return solver,B,N

def verify_reduced(B,N,p):
    V=N
    for r in range(1,p-1):
        V=bracket(B,V);H=bracket(N,V)
        allzero=all(exact_true(x==0) for row in H for x in row)
        assert allzero==(r<p-2),f'exact witness failed at r={r}'

def markov_witness(B,N,p):
    """Convert any reduced real witness to actual n-state Markov generators."""
    d=len(B);n=d+1
    R=sp.ones(n,1).row_join(sp.Matrix(n,d,lambda i,j:int(i==j)-int(i==d)))
    Ri=R.inv()
    def embed(U):
        return [[z3.simplify(sum_expr(rational(R[i,a+1]*Ri[b+1,j])*U[a][b]
                     for a in range(d) for b in range(d) if R[i,a+1]*Ri[b+1,j]!=0))
                 for j in range(n)] for i in range(n)]
    b=embed(B);c=embed([[z3.simplify(N[i][j]-B[i][j]/2) for j in range(d)] for i in range(d)])
    reset=n
    while not all(exact_true(M[i][j]+z3.RealVal(f'{reset}/{n}')>0)
                  for M in (b,c) for i in range(n) for j in range(n) if i!=j):reset*=2
    for M in (b,c):
        for i in range(n):
            for j in range(n):
                M[i][j]=z3.simplify(M[i][j]+z3.RealVal(reset)*
                                     (z3.RealVal(f'1/{n}')-int(i==j)))
        assert all(exact_true(sum_expr(row)==0) for row in M)
        assert all(exact_true(M[i][j]>=0) for i in range(n) for j in range(n) if i!=j)
    # Verify the actual X,Y sequences, including the first nonzero difference.
    u=v=bracket(b,c)
    for k in range(1,p-1):
        u=bracket(c,u);v=[[z3.simplify(-x/2) for x in row] for row in bracket(b,v)]
        equal=all(exact_true(u[i][j]==v[i][j]) for i in range(n) for j in range(n))
        assert equal==(k<p-2)
    def dump(M):
        return [[str(x.as_fraction()) if z3.is_rational_value(x) else x.sexpr()
                 for x in row] for row in M]
    return {'n':n,'local_order':p,'reset_rate':reset,
            'reduced_B':dump(B),'reduced_N':dump(N),'B':dump(b),'C':dump(c),
            'number_format':'fractions, or exact SMT-LIB algebraic root expressions'}

def main():
    from parallel_engine import cli
    cli()

if __name__=='__main__':main()
