# Exact determination: M₅ = 5

The maximal finite local order of a non-exact Strang splitting of five-state
continuous-time Markov generators is

\[
\boxed{M_5=5.}
\]

In particular, order 7 is impossible for a non-exact pair, and order 11 is not
realizable. This is an algebraic impossibility argument, not an inference from
failed numerical searches.

The upper bound is proved below by reduction to four nilpotent Jordan cases.
The supporting polynomial identities have been independently verified over
exact rational polynomial rings by `verify_certificates.py`. This is a
self-contained mathematical proof with computer-checked algebraic certificates;
it is **not** a Lean formalization of the global upper bound.

## 1. Explicit exact-order-five example

Use the following two matrices, both divided by 10:

\[
B=\frac1{10}\begin{pmatrix}
-80&20&20&20&20\\
28&-82&18&18&18\\
18&28&-82&18&18\\
18&18&28&-82&18\\
16&16&16&26&-74
\end{pmatrix},\quad
C=\frac1{10}\begin{pmatrix}
-82&18&18&28&18\\
16&-79&21&21&21\\
21&16&-79&21&21\\
21&21&16&-79&21\\
24&24&24&9&-81
\end{pmatrix}.
\]

Every row sum is zero. All off-diagonal entries are strictly positive;
the minimum is 8/5 for B and 9/10 for C.

For Q=[B,C], X=ad_C and Y=−ad_B/2, exact rational arithmetic gives

\[
XQ=YQ,\qquad X^2Q=Y^2Q,
\]

but

\[
X^3Q-Y^3Q=\frac1{10}\begin{pmatrix}
-1&-1&-1&4&-1\\
0&0&0&0&0\\
0&0&0&0&0\\
0&0&0&0&0\\
1&1&1&-4&1
\end{pmatrix}\ne0.
\]

Thus its exact local order is p=3+2=5. The full matrices Q, the common vectors
at k=1,2, and the first failure are stored in `lower_certificate.json`.
`verify_lower.py` hardcodes the pair independently of its construction and
verifies the Markov constraints and these equalities. As an additional independent
check, it verifies direct exponential Taylor coefficients only through degree 5:
S_h−exp(h(B+C)) vanishes through degree 4 and has nonzero coefficient at degree 5.
No BCH expansion is used.

### Construction of the pair

On a four-dimensional complementary space, take

\[
T=E_{21}+E_{32}+E_{43},\qquad N=E_{14}.
\]

Let R have first column the five-vector of ones and remaining columns
(e₁−e₅,e₂−e₅,e₃−e₅,e₄−e₅). For a 4×4 matrix U, set

\[
\iota(U)=R\operatorname{diag}(0,U)R^{-1},\quad P=\frac15\mathbf1\mathbf1^T.
\]

Then the displayed pair is

\[
B=\iota(T)+10(P-I),\quad C=\iota(N-T/2)+10(P-I).
\]

The shift P−I commutes with every embedded matrix, makes the rates positive,
and does not change any adjoint/Krylov comparison. `lower_bound.py` reproduces
this construction. `verify_lower.py` checks the explicit matrices separately.

## 2. Differential-defect characterization and the useful reduction

Put

\[
D=C+B/2,\quad H=\operatorname{ad}_D,\quad T=\operatorname{ad}_B.
\]

Then Q=[B,D]=TD, Y=−T/2, and X=H+Y.
By induction, the equalities X^kQ=Y^kQ for k=1,…,m are equivalent to

\[
HY^{k-1}Q=0\quad(k=1,\ldots,m),
\]

or, equivalently,

\[
[D,T^kD]=0\quad(k=1,\ldots,m).
\]

In particular the first equality is

\[
[D,[B,D]]=0\quad\Longleftrightarrow\quad\operatorname{ad}_D^2B=0.
\]

The third equality, together with the first two, gives

\[
[D,T^3D]=0.
\]

We will prove these two algebraic relations already imply every Krylov equality
in the five-state Markov setting.

For completeness, exactness follows directly from the differential defect.
Define

\[
F(h)=e^{-h\operatorname{ad}_B/2}D-C-e^{h\operatorname{ad}_C}B/2.
\]

Then F(0)=0 and

\[
F'(h)=\frac12(e^{hX}Q-e^{hY}Q),
\qquad S'_hS_h^{-1}-(B+C)=-e^{h\operatorname{ad}_B/2}F(h).
\]

If all Krylov vectors agree, F is identically zero and S'_h=(B+C)S_h with S₀=I,
so S_h=e^{h(B+C)}. If the first unequal vector has index k, integrating F′
and then the defect gives local error of exact degree k+2. This explains the
order convention without BCH.

## 3. Why only four-dimensional nilpotent cases matter

D=C+B/2 is itself a Markov generator. Consequently exp(tD) is stochastic for
t≥0 and has induced infinity norm 1. A nontrivial Jordan block at eigenvalue
zero would produce an unbounded polynomial contribution as t→∞. Therefore
zero is a **semisimple** eigenvalue of D.

Also D1=0, so its zero eigenspace has dimension at least one. Every nonzero
complex generalized eigenspace has dimension at most four.

The relation ad_D²B=0 forces B to preserve each generalized eigenspace of D.
To see this, write D in complex Jordan-block form, grouped by distinct eigenvalues.
On a cross block from eigenvalue μ to eigenvalue λ, ad_D is

\[
(\lambda-\mu)I+L_{N_\lambda}-R_{N_\mu}.
\]

The latter two operators commute and are nilpotent, so their difference is
nilpotent. For λ≠μ this operator is invertible, as is its square; hence the
cross block of B must be zero. C=D−B/2 preserves the same decomposition.

On the zero eigenspace, D=0 and Q=[B,D]=0. On a nonzero generalized eigenspace,
write D=λI+N. Scalar shifts have no effect on commutators. It remains to prove:

> For complex matrices B,N of size at most four, with N nilpotent,
> if [N,[N,B]]=0 and [N,ad_B³N]=0, then [N,ad_BʳN]=0 for every r≥0.

Any smaller case can be padded with a zero block to size four. Up to similarity,
there are five partitions of four: (4), (3,1), (2,2), (2,1,1), and (1,1,1,1).
The last case has N=0 and is trivial. The other four are covered below.
All arguments and polynomial certificates are valid over ℂ, including exceptional
parameter values. There are no divisions by parameter-dependent quantities.

## 4. Exhaustive nilpotent cases

### Case (4): regular nilpotent

Take N=J₄. The general solution of ad_N²B=0 can be written

\[
B=\begin{pmatrix}
\alpha+3d&2r-s&u&w\\
0&\alpha+2d&r&v\\
0&0&\alpha+d&s\\
0&0&0&\alpha
\end{pmatrix}.
\]

It follows exactly that

\[
[B,N]=dN+(r-s)N^2+(u-v)N^3.
\]

Since ad_B is a derivation, it preserves ℂ[N]. Thus every ad_BʳN is a polynomial
in N and commutes with N. The first equality alone forces exactness in this case.
The certificate checks the displayed polynomial identity and exhaustiveness of
the seven-parameter kernel representation.

### Case (2,2): square-zero rank two

In a permuted Jordan basis,

\[
N=\begin{pmatrix}0&I_2\\0&0\end{pmatrix}.
\]

Because N²=0, ad_N²B=−2NBN. Thus its vanishing is exactly the condition

\[
B=\begin{pmatrix}U&V\\0&W\end{pmatrix}.
\]

The four-dimensional space

\[
\mathcal V=\left\{\begin{pmatrix}0&Z\\0&0\end{pmatrix}:Z\in\mathbb C^{2\times2}\right\}
\]

contains N, is preserved by ad_B, and consists of matrices commuting with N.
Every Krylov vector therefore centralizes N. The verifier checks this on a
constant four-matrix basis, together with the exhaustive 12-parameter kernel.

### Case (3,1): three short polynomial recurrences

Take N=J₃⊕0. The general solution of ad_N²B=0 is

\[
B=\begin{pmatrix}
\alpha+d&u&v&w\\
0&\alpha&x&y\\
0&0&\alpha-d&0\\
0&z&t&\beta
\end{pmatrix}.
\]

Set e=β−α and K_r=ad_BʳN. Exact identities give

\[
[N,K_1]=[N,K_2]=0,\qquad [N,K_3]=2yze\,N^2.
\]

Consequently the third condition implies y=0, z=0, or e=0. The following table
lists exact coefficients in

\[
K_3=c_0K_0+c_1K_1+c_2K_2.
\]

| Branch | c₀ | c₁ | c₂ |
|---|---|---|---|
| y=0 | 2d²(d+e) | −5d²−3de | 4d+e |
| z=0 | 2d²(d−e) | −5d²+3de | 4d−e |
| e=0 | 2d(d²−yz) | −5d²+yz | 4d |

Each identity holds polynomially for every parameter value on its branch.
Therefore span(K₀,K₁,K₂) is ad_B-invariant and centralizes N. This proves all
higher conditions. It remains valid when the three vectors are linearly dependent.
The verifier checks all three identities, the factor 2yze, and exhaustiveness
of the ten-parameter kernel representation.

### Case (2,1,1): rank-one moments and Cayley–Hamilton

Write N=uvᵀ≠0 with vᵀu=0. Then ad_N²B=−2NBN=0 implies
m₁=vᵀBu=0. Put m_j=vᵀBʲu, so m₀=m₁=0. Exact expansion of only the third
adjoint gives

\[
E:=[N,\operatorname{ad}_B^3N]
 =2m_3N-3m_2(NB+BN).
\]

Taking the trace after multiplication by B gives the polynomial identity

\[
\operatorname{tr}(BE)=-6m_2^2.
\]

Thus E=0 forces m₂=0 (over ℂ as well as ℝ), and then m₃=0 because N≠0.
Cayley–Hamilton for B of size four propagates m₀=m₁=m₂=m₃=0 to m_j=0 for
all j≥0. Hence NBʲN=m_jN=0 for all j. For every a,b≥0,

\[
[N,B^aNB^b]=m_aNB^b-m_bB^aN=0.
\]

The formula

\[
\operatorname{ad}_B^rN=\sum_{j=0}^r(-1)^j\binom rjB^{r-j}NB^j
\]

therefore shows [N,ad_BʳN]=0 for every r.
The verifier checks both rank-one polynomial identities on the exhaustive
15-parameter kernel (in the basis N=E₁₂, B₂₁=0).

## 5. Conclusion and search sequence

The four nilpotent cases prove the required lemma on each nonzero generalized
eigenspace of D. The zero eigenspace contributes no commutator. Therefore

\[
X^kQ=Y^kQ\quad(k=1,2,3)\quad\Longrightarrow\quad
S_h=e^{h(B+C)}\quad\text{for all }h.
\]

A non-exact five-state pair must first fail at k≤3 and hence has p≤5. The exact
rational pair in section 1 attains p=5, proving M₅=5.

The requested first search stage p≥7 requires equality through k=4, so it is
ruled out by this certificate. There is consequently no need for searches at
p≥9 or p≥11. No numerical optimizer or large-scale computation was needed;
small exact symbolic calculations sufficed. No large BCH coefficients were computed.

## Reproduction and artifact inventory

Use uv to install the only needed package:

```sh
uv run --with sympy make_certificates.py
uv run --with sympy verify_certificates.py
uv run --with sympy lower_bound.py
uv run --with sympy verify_lower.py
```

`make_certificates.py` generates the four upper-bound JSON artifacts. The independent
`verify_certificates.py` checks their polynomial identities and uses exact linear
ranks to ensure each parametrization equals the whole kernel of ad_N².

- `regular_4.json`: regular nilpotent polynomial-centralizer certificate.
- `jordan_3_1.json`: factorized third condition and three polynomial recurrences.
- `square_zero_rank2.json`: invariant matrix-subspace certificate.
- `square_zero_rank1.json`: rank-one moment/trace certificate.
- `lower_certificate.json`: explicit rational B,C,Q, common Krylov vectors, first failure,
  and degree-five Taylor coefficient.
- `upper_verification.txt`, `lower_verification.txt`: successful exact verification logs.

The Jordan decomposition, Markov zero-eigenvalue argument, and the propagation of
Krylov equalities are proved mathematically in this report; the scripts check the
finite polynomial algebra supporting that proof. Exploratory computations are not
needed to reproduce or trust the certificates. There is no open upper-bound gap
in this argument, but the argument is not yet checked by Lean.
