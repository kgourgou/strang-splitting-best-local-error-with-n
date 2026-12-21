"""Canonical square-zero rank-two branches, dimensions 5 and 6."""
from pathlib import Path
import sympy as s
out=Path(__file__).resolve().parent
def comm(a,b):return a*b-b*a
for t in (1,2):
    n=4+t;N=s.zeros(n);N[0,2]=N[1,3]=1
    z=s.symbols('z:'+str(n*n));B=s.Matrix(n,n,z)
    for i in (2,3):
        for j in (0,1):B[i,j]=0
    for i in (2,3):
        for j in range(4,n):B[i,j]=int(i==2 and j==4)
    for i in range(4,n):
        for j in (0,1):B[i,j]=int(i==4 and j==1)
    B-=B[n-1,n-1]*s.eye(n)
    V=N
    for k in range(3):V=comm(B,V).applyfunc(s.expand)
    params=sorted(B.free_symbols,key=str)
    B=B.subs(s.solve(list(comm(N,V)),params,dict=True)[0])
    params=sorted(B.free_symbols,key=str)
    mat=lambda M:','.join(str(p).replace('**','^') for p in M)
    bas=[B.diff(p) for p in params]+[B.subs({p:0 for p in params})]
    ws=[N];pivots={}
    def insert(M):
        v=s.Matrix(list(M))
        for pivot,w in sorted(pivots.items()):v-=v[pivot]*w
        if not any(v):return False
        pivot=next(i for i,x in enumerate(v) if x);pivots[pivot]=v/v[pivot];return True
    insert(N);cursor=0
    while cursor<len(ws):
        w=ws[cursor];cursor+=1
        for bv in bas:
            new=comm(bv,w)
            if insert(new):ws.append(new)
    W=s.Matrix.hstack(*(s.Matrix(list(w)) for w in ws))
    NW=s.Matrix.hstack(*(s.Matrix(list(comm(N,w))) for w in ws))
    c=len(ws)-NW.rank()
    import json
    (out/f'square_canonical_{n}_space.json').write_text(json.dumps({'parameters':list(map(str,params)),
        'N':list(map(str,N)),'B':list(map(str,B)),
        'W':[[str(x) for x in w] for w in ws],'c':c},indent=2)+'\n')
    text=f'''ring R=0,({','.join(map(str,params))}),dp;
matrix B[{n}][{n}]={mat(B)};
matrix N[{n}][{n}]={mat(N)};
matrix V=N; matrix H; ideal I; int k;
for(k=1;k<=5;k++) {{
 V=B*V-V*B;
 if(k==3 || k==5) {{ H=N*V-V*N; I=I+ideal(H); }}
}}
I=simplify(I,2); ideal G=std(I);
"GROEBNER";print(G);
matrix membership=lift(I,G);matrix Im=matrix(I); matrix Gm=matrix(G);
if(size(simplify(ideal(Im*membership-Gm),2))!=0) {{ "MEMBERSHIP FAILURE";quit; }}
"GB MEMBERSHIP VERIFIED";
V=N;int bad=0;
for(k=1;k<={c};k++) {{
 V=reduce(B*V-V*B,G);H=reduce(N*V-V*N,G);
 if(size(simplify(ideal(H),2))!=0) {{bad=1;"NONZERO";print(k);print(H);break;}}
 "ZERO";print(k);
}}
if(bad==0) {{"ALL CERTIFIED";}}
quit;
'''
    (out/f'square_canonical_{n}.sing').write_text(text)
    print('Square-zero canonical',n,'parameters',len(params),'c',c)
