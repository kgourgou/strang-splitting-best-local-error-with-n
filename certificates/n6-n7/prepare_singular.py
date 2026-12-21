"""Prepare exhaustive Jordan-case checks over Q; uv run --with sympy prepare_singular.py."""
import json,sys
from pathlib import Path
import sympy as s
def comm(A,B):return A*B-B*A
out=Path(__file__).resolve().parent
parts=tuple(map(int,sys.argv[1].split(',')));n=sum(parts);tag='_'.join(map(str,parts))
N=s.zeros(n);start=0
for size in parts:
    for i in range(start,start+size-1):N[i,i+1]=1
    start+=size
z=s.symbols('z:'+str(n*n));Z=s.Matrix(n,n,z)
L=s.linear_eq_to_matrix(list(comm(N,comm(N,Z))),z)[0]
bas=L.nullspace();a=s.symbols('a:'+str(len(bas)))
B=sum((p*s.Matrix(n,n,v) for p,v in zip(a,bas)),s.zeros(n))
B-=B[n-1,n-1]*s.eye(n)
substitutions={}
if len(sys.argv)>2:
    substitutions={s.Symbol(p):s.sympify(value) for p,value in
                   (entry.split('=') for entry in sys.argv[2].split(','))}
    B=B.subs(substitutions)
    tag=sys.argv[3]
ws=[N];pivots={}
def insert(M):
    v=s.Matrix(list(M))
    for pivot,w in sorted(pivots.items()):v-=v[pivot]*w
    if not any(v):return False
    pivot=next(i for i,x in enumerate(v) if x);pivots[pivot]=v/v[pivot];return True
insert(N);cursor=0
while cursor<len(ws):
    w=ws[cursor];cursor+=1
    for bv in [B.diff(p) for p in a]:
        new=comm(bv,w)
        if insert(new):ws.append(new)
W=s.Matrix.hstack(*(s.Matrix(list(w)) for w in ws))
NW=s.Matrix.hstack(*(s.Matrix(list(comm(N,w))) for w in ws))
c=len(ws)-NW.rank()
def syntax(p):return str(p).replace('**','^')
def mat(M):return ','.join(syntax(p) for p in M)
program=f'''// Jordan {parts}; exhaustive ker(ad_N^2); scalar shift removed.
ring R=0,({','.join(map(str,a))}),dp;
matrix B[{n}][{n}]={mat(B)};
matrix N[{n}][{n}]={mat(N)};
matrix V=N; matrix H;
ideal I;
int k;
for(k=1;k<=5;k++) {{
 V=B*V-V*B;
 if(k==3 || k==5) {{ H=N*V-V*N; I=I+ideal(H); }}
}}
I=simplify(I,2);
ideal G=std(I);
"GROEBNER";print(G);
matrix membership=lift(I,G);
matrix Im=matrix(I); matrix Gm=matrix(G);
if(size(simplify(ideal(Im*membership-Gm),2))!=0) {{ "MEMBERSHIP FAILURE";quit; }}
"GB MEMBERSHIP VERIFIED";
V=N;
int bad=0;
for(k=1;k<={c};k++) {{
 V=reduce(B*V-V*B,G);
 H=reduce(N*V-V*N,G);
 if(size(simplify(ideal(H),2))!=0) {{ bad=1; "NONZERO";print(k);print(H);break; }}
 "ZERO";print(k);
}}
if(bad==0) {{ "ALL CERTIFIED"; }}
quit;
'''
(out/f'{tag}.sing').write_text(program)
(out/f'{tag}_space.json').write_text(json.dumps({'parts':parts,'parameters':list(map(str,a)),
 'N':list(map(str,N)),'B':list(map(str,B)),'W':[[str(x) for x in w] for w in ws],
 'c':c},indent=2)+'\n')
print(parts,'B parameters',len(a),'W dimension',len(ws),'centralizing dimension',c)
