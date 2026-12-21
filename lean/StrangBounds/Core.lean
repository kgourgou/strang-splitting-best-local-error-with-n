import Mathlib.Analysis.Normed.Algebra.MatrixExponential
import Mathlib.LinearAlgebra.Dimension.Finrank
import Mathlib.Tactic

/-! Machine-checked algebraic lemmas used by the proposed Strang-order proof. -/
namespace StrangBounds

open Matrix
noncomputable section
attribute [local instance] Matrix.linftyOpNormedRing Matrix.linftyOpNormedAlgebra

variable {ι : Type*} [Fintype ι] [DecidableEq ι]
abbrev Mat (ι : Type*) [Fintype ι] := Matrix ι ι ℝ

def bracket (A B : Mat ι) : Mat ι := A * B - B * A

def ad (A : Mat ι) : Mat ι →ₗ[ℝ] Mat ι where
  toFun := bracket A
  map_add' X Y := by simp only [bracket, Matrix.mul_add, Matrix.add_mul]; noncomm_ring
  map_smul' r X := by
    simp only [bracket, Matrix.mul_smul, Matrix.smul_mul]
    exact (smul_sub r (A * X) (X * A)).symm

@[simp] theorem ad_apply (A X : Mat ι) : ad A X = bracket A X := rfl

@[simp] theorem bracket_self (A : Mat ι) : bracket A A = 0 := by simp [bracket]

theorem bracket_eq_zero_iff_commute (A B : Mat ι) : bracket A B = 0 ↔ Commute A B := by
  rw [bracket, sub_eq_zero]
  rfl

theorem bracket_add_left (A B C : Mat ι) :
    bracket (A + B) C = bracket A C + bracket B C := by
  simp only [bracket, Matrix.add_mul, Matrix.mul_add]
  noncomm_ring

theorem bracket_add_right (A B C : Mat ι) :
    bracket A (B + C) = bracket A B + bracket A C := by
  simp only [bracket, Matrix.add_mul, Matrix.mul_add]
  noncomm_ring

theorem bracket_smul_left (r : ℝ) (A B : Mat ι) :
    bracket (r • A) B = r • bracket A B := by
  simp only [bracket, Matrix.smul_mul, Matrix.mul_smul]
  exact (smul_sub r (A * B) (B * A)).symm

theorem bracket_smul_right (r : ℝ) (A B : Mat ι) :
    bracket A (r • B) = r • bracket A B := by
  simp only [bracket, Matrix.smul_mul, Matrix.mul_smul]
  exact (smul_sub r (A * B) (B * A)).symm

/-- Jacobi identity for matrix commutators. -/
theorem jacobi (A B C : Mat ι) :
    bracket A (bracket B C) + bracket B (bracket C A) + bracket C (bracket A B) = 0 := by
  simp only [bracket, Matrix.mul_sub, Matrix.sub_mul]
  noncomm_ring

/-- Once two operators agree on an invariant subspace, their entire orbits agree there. -/
theorem iterates_agree_on_invariant
    (X Y : (Mat ι) →ₗ[ℝ] Mat ι) (W : Submodule ℝ (Mat ι)) (v : Mat ι)
    (hv : v ∈ W) (hX : ∀ w ∈ W, X w ∈ W) (hY : ∀ w ∈ W, Y w ∈ W)
    (hEq : ∀ w ∈ W, X w = Y w) :
    ∀ k : ℕ, (X ^ k) v = (Y ^ k) v := by
  have orbit_mem : ∀ k : ℕ, (Y ^ k) v ∈ W := by
    intro k
    induction k with
    | zero => simpa using hv
    | succ k hk => simpa [pow_succ'] using hY _ hk
  intro k
  induction k with
  | zero => simp
  | succ k ih =>
      simpa [pow_succ', ih] using hEq ((Y ^ k) v) (orbit_mem k)

/-- The Strang product for arbitrary finite real matrices. -/
def strang (B C : Mat ι) (h : ℝ) : Mat ι :=
  NormedSpace.exp ℝ ((h / 2) • B) * NormedSpace.exp ℝ (h • C) *
    NormedSpace.exp ℝ ((h / 2) • B)

def exactFlow (B C : Mat ι) (h : ℝ) : Mat ι :=
  NormedSpace.exp ℝ (h • (B + C))

/-- Commuting summands make Strang splitting exact. -/
theorem strang_exact_of_commute (B C : Mat ι) (h : ℝ) (hBC : Commute B C) :
    strang B C h = exactFlow B C h := by
  have hhalf : Commute ((h / 2) • B) (h • C) := hBC.smul_left (h / 2) |>.smul_right h
  have hexp : Commute (NormedSpace.exp ℝ ((h / 2) • B))
      (NormedSpace.exp ℝ (h • C)) := hhalf.exp ℝ
  rw [strang, exactFlow]
  calc
    _ = NormedSpace.exp ℝ (h • C) *
        (NormedSpace.exp ℝ ((h / 2) • B) * NormedSpace.exp ℝ ((h / 2) • B)) := by
          rw [← Matrix.mul_assoc, hexp.eq]
    _ = NormedSpace.exp ℝ (h • C) * NormedSpace.exp ℝ (h • B) := by
          congr 1
          rw [← NormedSpace.exp_add_of_commute (𝕂 := ℝ) (Commute.refl _)]
          congr 1
          module
    _ = NormedSpace.exp ℝ (h • C + h • B) := by
          rw [Matrix.exp_add_of_commute]
          exact (hBC.smul_left h |>.smul_right h).symm
    _ = _ := by congr 2; module

/-- Algebraic cubic logarithmic defect from the paper. -/
def cubicDefect (B C : Mat ι) : Mat ι :=
  (-1 / 24 : ℝ) • bracket (B + 2 • C) (bracket B C)

@[simp] theorem cubicDefect_eq_zero_iff (B C : Mat ι) :
    cubicDefect B C = 0 ↔ bracket (B + 2 • C) (bracket B C) = 0 := by
  constructor
  · intro h
    have hh := congrArg (fun M : Mat ι => (-24 : ℝ) • M) h
    simpa [cubicDefect, smul_smul] using hh
  · intro h; rw [cubicDefect, h, smul_zero]

end
end StrangBounds
