# Strang bounds for arbitrary finite matrices

This Lean 4 + mathlib project formalizes the unrestricted matrix layer of the
proposed proof. It deliberately does not assume that the two matrices are Markov
generators.

Currently compiled without `sorry`:

- matrix commutator linearity and the Jacobi identity;
- an invariant-subspace lemma showing that two linear maps which agree on the
  relevant invariant space have identical iterates;
- the actual finite-matrix exponential Strang product;
- exactness of Strang splitting when the two matrices commute;
- the algebraic cubic defect and its vanishing condition;
- the explicit two-dimensional pair, including its nonzero cubic defect.

Remaining parts of the arbitrary-matrix theorem:

1. formalize the differential-defect identity and convert its first nonzero
   derivative into the vanishing order of the exponential difference;
2. formalize the Krylov-space dimension argument;
3. prove the centralizer dimension bound and hence `p <= m*(m-1)+1`;
4. formalize the shift-corner construction and its exact first failure index.

The Markov-specific dimension reduction and positive-rate embedding are separate
optional layers; they are not needed for the unrestricted theorem.

Build with:

```sh
lake build
lake env lean Audit.lean
```

Pinned versions are Lean 4.22.0 and mathlib commit
`79e94a093aff4a60fb1b1f92d9681e407124c2ca`.
