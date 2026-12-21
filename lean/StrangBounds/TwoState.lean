import StrangBounds.Core

namespace StrangBounds
open Matrix
noncomputable section

abbrev M2 := Matrix (Fin 2) (Fin 2) ℝ

def isGenerator {n : ℕ} (A : Matrix (Fin n) (Fin n) ℝ) : Prop :=
  (∀ i j, i ≠ j → 0 ≤ A i j) ∧ (∀ i, ∑ j, A i j = 0)

def B₂ : M2 := !![-1, 1; 1, -1]
def C₂ : M2 := !![-1, 1; 2, -2]

@[simp] theorem B₂_generator : isGenerator B₂ := by
  constructor
  · intro i j hij; fin_cases i <;> fin_cases j <;> simp_all [B₂]
  · intro i; fin_cases i <;> norm_num [B₂, Fin.sum_univ_two]

@[simp] theorem C₂_generator : isGenerator C₂ := by
  constructor
  · intro i j hij; fin_cases i <;> fin_cases j <;> simp_all [C₂]
  · intro i; fin_cases i <;> norm_num [C₂, Fin.sum_univ_two]

/-- The explicit two-state witness is noncommuting. -/
theorem two_state_bracket : bracket B₂ C₂ = !![1, -1; 1, -1] := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [bracket, B₂, C₂, Matrix.mul_apply, Fin.sum_univ_two]

/-- Its cubic logarithmic defect is the nonzero matrix stated in the proof. -/
theorem two_state_cubic : cubicDefect B₂ C₂ =
    (-1 / 3 : ℝ) • !![1, -1; 1, -1] := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    norm_num [cubicDefect, bracket, B₂, C₂, Matrix.mul_apply, Fin.sum_univ_two]

@[simp] theorem two_state_cubic_ne : cubicDefect B₂ C₂ ≠ 0 := by
  intro h
  have hh := congrArg (fun A : M2 => A 0 0) h
  norm_num [two_state_cubic] at hh

end
end StrangBounds
