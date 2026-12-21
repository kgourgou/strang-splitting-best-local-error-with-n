# Exact Strang local orders in six and seven states

\[
\boxed{M_6=7,\qquad M_7=9.}
\]

The examples and upper bounds use exact rational polynomial arithmetic. No
numerical optimization or BCH coefficients are used. These upper bounds have
not been formalized in Lean. The computer-assisted part consists of exhaustive
Jordan normal forms, rational ideal-membership identities, and finite invariant
spaces whose dimensions are independently checked.

## 1. Exact examples

Write \(E_{ij}\) for matrix units with **one-based** indices. For \(n=d+1\), put
\[
R_n=[\mathbf1,e_1-e_n,\ldots,e_d-e_n],\quad
\iota_n(U)=R_n\operatorname{diag}(0,U)R_n^{-1},\quad
P_n=\mathbf1\mathbf1^T/n.
\]
The matrices \(R_n\) are invertible. Every embedded matrix has zero row and
column sums, and \(P_n-I\) commutes with every embedded matrix. Consequently
adding this reset generator preserves every commutator/Krylov identity.

### Six states: order 7

On the five-dimensional reduced space take
\[
b=E_{21}+E_{32}+E_{43}+E_{54},\qquad N=E_{15},
\]
and set
\[
B_6=\iota_6(b)+10(P_6-I),\qquad
C_6=\iota_6(N-b/2)+10(P_6-I).
\]
Both matrices have zero row sums. Their minimum off-diagonal entries are
\(4/3\) and \(1/2\), respectively, so both are strict Markov generators.
For the question's \(Q,X,Y\), exact arithmetic verifies
\[
X^kQ=Y^kQ\quad(1\le k\le4),\qquad
X^5Q-Y^5Q=-\frac5{16}\iota_6(E_{14}+E_{25})\ne0.
\]
Thus this pair has local order exactly 7.

The reduced calculation is particularly short: \(v^Tb^ju=0\) for
\(j=0,1,2,3\), and equals 1 for \(j=4\), where \(N=uv^T\).

### Seven states: order 9

On the six-dimensional reduced space take the **integer** matrices
\[
b=\begin{pmatrix}
0&0&0&0&0&0\\
0&0&-1&0&0&0\\
0&0&0&0&1&0\\
0&0&0&0&0&0\\
0&1&0&0&0&1\\
0&0&0&0&1&1
\end{pmatrix},\qquad N=E_{13}+E_{24}.
\]
Set
\[
B_7=\iota_7(b)+14(P_7-I),\qquad
C_7=\iota_7(N-b/2)+14(P_7-I).
\]
The minimum off-diagonal entries are \(4/7\) and \(1/2\). Both row sums vanish.
The exact reduced identities are
\[
[N,\operatorname{ad}_b^rN]=0\quad(1\le r\le6),\qquad
[N,\operatorname{ad}_b^7N]=2E_{14}.
\]
Consequently the original seven-state matrices satisfy
\[
X^kQ=Y^kQ\quad(1\le k\le6),\qquad
X^7Q-Y^7Q=\frac1{32}\iota_7(E_{14})\ne0.
\]
Thus the local order is exactly 9. Full rational matrices and the nonzero
failure matrix are in `example_7_order9.json`; `order9.py` verifies the reduced
identities, Markov constraints, and actual \(X,Y\) iterates.

The negative entry in the **reduced** matrix \(b\) causes no Markov issue:
\(b\) is a matrix in a changed basis. The displayed full-state \(B_7,C_7\)
have strictly positive off-diagonal entries.

## 2. Differential-defect reduction

Put
\[
D=C+B/2,\quad T=\operatorname{ad}_B,\quad H=\operatorname{ad}_D.
\]
Then \(Q=TD\), \(Y=-T/2\), and \(X=H+Y\). Induction gives
\[
\bigl(X^kQ=Y^kQ\text{ for }1\le k\le m\bigr)
\iff
\bigl([D,T^rD]=0\text{ for }1\le r\le m\bigr).
\]
If the previous equalities hold, the next difference is
\[
X^mQ-Y^mQ=(-1/2)^{m-1}[D,T^mD].
\]
For completeness, define
\[
F(h)=e^{-h\operatorname{ad}_B/2}D-C-e^{h\operatorname{ad}_C}B/2.
\]
Direct differentiation gives
\[
F(0)=0,\qquad F'(h)=\tfrac12(e^{hX}Q-e^{hY}Q),
\]
and the left differential defect is
\[
S'_hS_h^{-1}-(B+C)=-e^{h\operatorname{ad}_B/2}F(h).
\]
Thus all the Krylov equalities imply exactness by the linear ODE
\(S'_h=(B+C)S_h\), \(S_0=I\). A first failure at index \(m\) gives a
nonzero leading defect of degree \(m+1\), and a local error of degree
\(m+2\), precisely the convention in the question.

## 3. Why only nilpotent blocks of sizes 5 and 6 matter

The first equality is \([D,[B,D]]=0\), equivalently
\(\operatorname{ad}_D^2B=0\). Since \(D\) is a Markov generator,
\(e^{tD}\) is stochastic and bounded for \(t\ge0\). Its zero eigenvalue
is therefore semisimple, and \(D\mathbf1=0\) supplies at least one zero
eigenvector.

On distinct complex generalized eigenspaces of \(D\), the cross-block
operator \(\operatorname{ad}_D\) is a nonzero scalar plus a nilpotent
operator and is invertible. Hence \(B\) preserves every generalized
eigenspace. So does \(C=D-B/2\).

The zero block contributes no commutator. Every nonzero generalized
eigenspace has dimension at most \(n-1\). On such a block
\(D=\lambda I+N\), and the relations become
\[
\operatorname{ad}_N^2b=0,\qquad
[N,\operatorname{ad}_b^rN]=0.
\]
Scalar shifts have disappeared. Smaller blocks can be padded with zeros.
It therefore suffices to classify nilpotent Jordan forms in dimensions 5
and 6 over \(\mathbb C\).

## 4. Exhaustive nilpotent-block certificates

The following stronger implications are proved:

* In dimension 5, \(\operatorname{ad}_N^2b=0\) together with the relations
  at \(r=3,5\) forces the relations at **every** \(r\).
* In dimension 6, \(\operatorname{ad}_N^2b=0\) together with the relations
  at \(r=3,5,7\) forces the relations at **every** \(r\).

These imply that a non-exact six-state pair must fail by \(k=5\), and a
non-exact seven-state pair must fail by \(k=7\). Therefore
\(M_6\le7\), \(M_7\le9\), completing both determinations.

Every nilpotent partition is covered:

| Reduced dimension | Jordan partition | Certificate or argument |
|---|---|---|
| 5 | (5) | Regular nilpotent argument below |
| 5 | (4,1) | `local/4_1.log`, `local_checks.py 4,1` |
| 5 | (3,2) | `3_2.sing`, `3_2_modal.json` |
| 5 | (3,1,1) | `3_1_1.sing`, `3_1_1_modal.json` |
| 5 | (2,2,1) | Rank-two square-zero reduction, canonical certificate |
| 5 | (2,1,1,1) | Rank-one argument below |
| 5 | (1,1,1,1,1) | \(N=0\) |
| 6 | (6) | Regular nilpotent argument |
| 6 | (5,1) | `5_1.sing`, `5_1_modal.json` |
| 6 | (4,2) | `4_2.sing`, `4_2_modal.json` |
| 6 | (4,1,1) | `local/4_1_1.log`, `local_checks.py 4,1,1` |
| 6 | (3,3) | `local/3_3.log`, `local_checks.py 3,3` |
| 6 | (3,2,1) | Four exhaustive `branch_b0` through `branch_b3` certificates |
| 6 | (3,1,1,1) | `upper9_3_1_1_1.sing`, matching Modal certificate |
| 6 | (2,2,2) | Full-rank square-zero argument |
| 6 | (2,2,1,1) | Rank-two square-zero reduction, canonical certificate |
| 6 | (2,1,1,1,1) | Rank-one argument |
| 6 | (1,1,1,1,1,1) | \(N=0\) |

### How the finite checks prove infinitely many identities

The scripts parameterize the **entire** linear kernel of
\(\operatorname{ad}_N^2\), modulo scalar matrices. This exhaustiveness is
independently checked by ranks in `verify_spaces.py`.

Let \(W\) be a constant vector space containing \(N\) and invariant under
every admissible \(\operatorname{ad}_b\). Set
\(Z=W\cap\ker\operatorname{ad}_N\), \(c=\dim Z\), and choose a projection
\(\pi:W\to Z\). If the first \(c\) iterates of \(N\) centralize \(N\),
they agree with the iterates of \(K=\pi\operatorname{ad}_b|_Z\).
Cayley–Hamilton on the \(c\)-dimensional space \(Z\) then proves that
**all** iterates centralize \(N\). This avoids computing up to the full
matrix-space dimension.

For the polynomial ideal \(I\) generated by the required relations, Singular
computes \(G\), verifies the exact identity \(G=I\,M\) using `lift`, and
reduces each of the first \(c\) commutators to zero modulo \(G\). Thus every
complex specialization satisfying \(I=0\) has those zero commutators.
No parameter division or generic-rank assumption is used.

The invariant spaces, ranks, and membership of \(N\) are checked separately
using rational linear algebra by `verify_spaces.py`. The local polynomial
checks use SymPy over \(\mathbb Q\). `verify_results.py` rejects failed,
incomplete, or error-containing Singular outputs.

### Regular nilpotents

The centralizer of a regular nilpotent \(N\) consists of polynomials in
\(N\). The first condition says \([b,N]\) belongs to this algebra. Since
\(\operatorname{ad}_b\) is a derivation, it preserves this algebra.
Every iterate therefore centralizes \(N\).

### Square-zero nilpotents

For \(N^2=0\), the first condition is \(NbN=0\).

If \(N\) has rank equal to half the dimension, write
\(N=\left(\begin{smallmatrix}0&I\\0&0\end{smallmatrix}\right)\).
Then \(b\) is block upper triangular. The space of upper-right blocks
contains \(N\), centralizes it, and is invariant under \(\operatorname{ad}_b\).

For rank one, write \(N=uv^T\), \(m_j=v^Tb^ju\), so \(m_0=m_1=0\).
The third relation is
\[
[N,\operatorname{ad}_b^3N]=2m_3N-3m_2(Nb+bN).
\]
Its product with \(b\) has trace \(-6m_2^2\). Hence \(m_2=m_3=0\).
The fifth relation is then
\[
[N,\operatorname{ad}_b^5N]=2m_5N-5m_4(Nb+bN).
\]
Its product with \(b^3\) has trace \(-10m_4^2\), giving \(m_4=m_5=0\).
Cayley–Hamilton in dimension at most 6 proves all the \(m_j\) vanish.
Since \(Nb^jN=m_jN\), the adjoint binomial formula gives every required
commutator identity. This reasoning works over \(\mathbb C\), too.

For rank two in dimensions 5 or 6, use blocks of sizes \((2,2,t)\),
\(t=1\) or 2:
\[
N=\begin{pmatrix}0&I&0\\0&0&0\\0&0&0\end{pmatrix},\qquad
b=\begin{pmatrix}A&F&E_0\\0&D_0&E\\H&J&K\end{pmatrix}.
\]
The third relation implies
\[
EHE=0,\quad HEH=0,\quad
2(D_0EH+EHA+EKH)-3(EHD_0+AEH)=0.
\]
If \(E=0\) or \(H=0\), exactness follows from block invariance.
For \(t=2\), if \(EH=0\), the third relation also gives \(EKH=0\).
Cayley–Hamilton for \(K\) gives \(EK^jH=0\) for all \(j\). The subspace
formed by the first block and \(\operatorname{span}_{j\ge0}K^j\operatorname{im}H\)
is invariant under \(b\); its second block is zero. Hence \(Nb^jN=0\)
for all \(j\), and all commutator identities follow.

Otherwise \(E,H\) are rank one: an invertible \(E\) or \(H\) would force
the other to vanish. Write \(E=ef^T\), \(H=gh^T\). Since \(EH\ne0\),
\(f^Tg\ne0\), while \(EHE=0\) gives \(h^Te=0\). Changes of basis
preserving \(N\) normalize
\[
E=\begin{pmatrix}1&0\\0&0\end{pmatrix},\qquad
H=\begin{pmatrix}0&1\\0&0\end{pmatrix}
\]
for \(t=2\), with the corresponding truncated matrices for \(t=1\).
The third relation now says
\[
A_{21}=(D_0)_{21}=0,\qquad
3(A_{11}+(D_0)_{22})=2((D_0)_{11}+A_{22}+K_{11}).
\]
`prepare_square.py` parameterizes this entire affine normal form.
The canonical dimension-5 certificate imposes the fifth relation and proves
exactness; the dimension-6 certificate imposes the fifth and seventh
relations and proves exactness. Their centralizing spaces have dimensions
6 and 8, respectively. The original saved dimension-5 run checked 13
iterates, which is more than needed.

### The mixed partition (3,2,1): exhaustive branching

The full parameterization is `3_2_1_space.json`. Set
\(u=a_{10}a_{16}\), \(v=a_{19}a_{22}\). Four entries of the third
commutator, with **zero-based** coordinates, are
\[
H_{03}=-a_{10}(5u-2v)/4,\quad
H_{31}=-a_{16}(5u-2v)/2,\quad
H_{35}=3a_{19}(u-2v)/2,\quad
H_{54}=3a_{22}(u-2v)/2.
\]
Thus \(u(5u-2v)=v(u-2v)=0\). Over a field these force \(u=v=0\):
if \(u\ne0\), then \(v\ne0\), \(5u=2v\), and \(u=2v\), a contradiction;
with \(u=0\), the second equation forces \(v=0\).

The four branches are therefore exhaustive:

| Branch | Substitution | Centralizing dimension | Result |
|---|---|---:|---|
| b0 | \(a_{10}=a_{19}=0\) | 12 | all iterates centralize |
| b1 | \(a_{10}=a_{22}=0\) | 9 | all iterates centralize |
| b2 | \(a_{16}=a_{19}=0\) | 9 | all iterates centralize |
| b3 | \(a_{16}=a_{22}=0\) | 12 | all iterates centralize |

Each branch imposes the third, fifth, and seventh relations and has an
exact Singular certificate. There is no assumption that the remaining
parameters are nonzero.

## 5. Reproduction

From this folder, using Python packages installed with uv:

```sh
uv run --with sympy lower_bounds.py
uv run --with sympy order9.py
uv run --with sympy verify_examples.py
uv run --with sympy verify_spaces.py
python3 verify_results.py

# Recompute the three local polynomial certificates:
uv run --with sympy local_checks.py 4,1
uv run --with sympy local_checks.py 4,1,1
uv run --with sympy local_checks.py 3,3

# Recompute the remaining exact algebra on Modal:
uv run --with modal modal run modal_runs.py --prefix branch
uv run --with modal modal run modal_runs.py --prefix upper9
```

`modal_runs.py` uses a Debian Singular image, 2 CPUs and 16 GiB per
container, at most four containers per app, and a 30-minute per-input
timeout. All Singular computations are over characteristic zero. Some
earlier unsplit polynomial searches were stopped and superseded by the
exhaustive branch checks. The useful outputs are retained; an unfinished
search is never used as an impossibility argument.

The saved output for the (3,1,1,1) order-9 upper bound is large because
the rational Groebner basis has many high-degree generators. These are
polynomial constraint certificates, not BCH coefficients.

## 6. Full-state rational matrices

The matrices below are also stored in the example JSON files. They can be
audited without using the change-of-basis construction.

\[
B_6=\frac1{6}\begin{pmatrix}
-50 & 10 & 10 & 10 & 10 & 10 \\
15 & -51 & 9 & 9 & 9 & 9 \\
9 & 15 & -51 & 9 & 9 & 9 \\
9 & 9 & 15 & -51 & 9 & 9 \\
9 & 9 & 9 & 15 & -51 & 9 \\
8 & 8 & 8 & 8 & 14 & -46
\end{pmatrix}.
\]

\[
C_6=\frac1{4}\begin{pmatrix}
-34 & 6 & 6 & 6 & 10 & 6 \\
5 & -33 & 7 & 7 & 7 & 7 \\
7 & 5 & -33 & 7 & 7 & 7 \\
7 & 7 & 5 & -33 & 7 & 7 \\
7 & 7 & 7 & 5 & -33 & 7 \\
8 & 8 & 8 & 8 & 2 & -34
\end{pmatrix}.
\]

\[
B_7=\frac1{7}\begin{pmatrix}
-84 & 14 & 14 & 14 & 14 & 14 & 14 \\
15 & -83 & 8 & 15 & 15 & 15 & 15 \\
13 & 13 & -85 & 13 & 20 & 13 & 13 \\
14 & 14 & 14 & -84 & 14 & 14 & 14 \\
12 & 19 & 12 & 12 & -86 & 19 & 12 \\
12 & 12 & 12 & 12 & 19 & -79 & 12 \\
18 & 11 & 25 & 18 & 4 & 4 & -80
\end{pmatrix}.
\]

\[
C_7=\frac1{14}\begin{pmatrix}
-170 & 26 & 40 & 26 & 26 & 26 & 26 \\
25 & -171 & 32 & 39 & 25 & 25 & 25 \\
29 & 29 & -167 & 29 & 22 & 29 & 29 \\
28 & 28 & 28 & -168 & 28 & 28 & 28 \\
30 & 23 & 30 & 30 & -166 & 23 & 30 \\
30 & 30 & 30 & 30 & 23 & -173 & 30 \\
28 & 35 & 7 & 14 & 42 & 42 & -168
\end{pmatrix}.
\]
