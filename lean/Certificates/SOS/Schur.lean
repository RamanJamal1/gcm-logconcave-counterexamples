import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
The quadratic-form identity for one Schur elimination step.
A positive pivot and a positive tail form imply a positive original form.
-/

namespace Certificates.SOS.Schur

open scoped BigOperators

noncomputable section

variable {ι : Type*} [Fintype ι]

def quadratic (A : ι → ι → ℝ) (x : ι → ℝ) : ℝ :=
  ∑ i, ∑ j, x i * A i j * x j

def linear (v x : ι → ℝ) : ℝ :=
  ∑ i, v i * x i

/-- The Schur complement for the first pivot of a symmetric block matrix. -/
def complement (pivot : ℝ) (v : ι → ℝ) (A : ι → ι → ℝ) : ι → ι → ℝ :=
  fun i j => A i j - v i * v j / pivot

private theorem outer_quadratic (pivot : ℝ) (v x : ι → ℝ) :
    (∑ i, ∑ j, x i * (v i * v j / pivot) * x j) =
      linear v x ^ 2 / pivot := by
  unfold linear
  calc
    _ = ∑ i, (v i * x i * (∑ j, v j * x j)) / pivot := by
      apply Finset.sum_congr rfl
      intro i _
      rw [Finset.mul_sum, Finset.sum_div]
      apply Finset.sum_congr rfl
      intro j _
      ring
    _ = _ := by rw [← Finset.sum_div, ← Finset.sum_mul, pow_two]

theorem quadratic_complement (pivot : ℝ) (v x : ι → ℝ) (A : ι → ι → ℝ) :
    quadratic (complement pivot v A) x = quadratic A x - linear v x ^ 2 / pivot := by
  unfold quadratic complement
  simp only [mul_sub, sub_mul, Finset.sum_sub_distrib]
  rw [outer_quadratic]

/-- Completing the square splits off the leading pivot. -/
theorem complete_square (pivot z : ℝ) (v x : ι → ℝ) (A : ι → ι → ℝ)
    (hp : pivot ≠ 0) :
    pivot * z ^ 2 + 2 * z * linear v x + quadratic A x =
      pivot * (z + linear v x / pivot) ^ 2 + quadratic (complement pivot v A) x := by
  rw [quadratic_complement]
  field_simp
  ring

/-- Positivity of one pivot and of the remaining Schur form implies strict
positivity on all nonzero vectors. -/
theorem positive_of_complement (pivot z : ℝ) (v x : ι → ℝ) (A : ι → ι → ℝ)
    (hp : 0 < pivot)
    (hA : ∀ y : ι → ℝ, y ≠ 0 → 0 < quadratic (complement pivot v A) y)
    (hx : z ≠ 0 ∨ x ≠ 0) :
    0 < pivot * z ^ 2 + 2 * z * linear v x + quadratic A x := by
  by_cases hzero : x = 0
  · subst x
    have hz : z ≠ 0 := hx.resolve_right (fun h => h rfl)
    simpa [linear, quadratic] using mul_pos hp (sq_pos_of_ne_zero hz)
  · rw [complete_square pivot z v x A hp.ne']
    exact add_pos_of_nonneg_of_pos
      (mul_nonneg hp.le (sq_nonneg _)) (hA x hzero)

/-- Decompose the full finite matrix form along its first row and column. -/
theorem quadratic_succ {n : ℕ} (A : Fin (n + 1) → Fin (n + 1) → ℝ)
    (x : Fin (n + 1) → ℝ) (symm : ∀ i j, A i j = A j i) :
    quadratic A x = A 0 0 * x 0 ^ 2 +
      2 * x 0 * linear (fun j : Fin n => A 0 j.succ) (fun j => x j.succ) +
      quadratic (fun i j : Fin n => A i.succ j.succ) (fun j => x j.succ) := by
  have leftCross : (∑ j : Fin n, x 0 * A 0 j.succ * x j.succ) =
      x 0 * linear (fun j : Fin n => A 0 j.succ) (fun j => x j.succ) := by
    unfold linear
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro j _
    ring
  have rightCross : (∑ i : Fin n, x i.succ * A i.succ 0 * x 0) =
      x 0 * linear (fun j : Fin n => A 0 j.succ) (fun j => x j.succ) := by
    unfold linear
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    rw [symm i.succ 0]
    ring
  unfold quadratic
  simp only [Fin.sum_univ_succ, Finset.sum_add_distrib]
  rw [leftCross, rightCross]
  ring

/-- Dimension-indexed, materialized rows for exact Schur elimination. -/
private abbrev Dense (n : ℕ) := Vector (Vector ℚ n) n

private def entry {n : ℕ} (A : Dense n) (i j : Fin n) : ℚ :=
  (A.get i).get j

private def asDense {n : ℕ} (A : Fin n → Fin n → ℚ) : Dense n :=
  Vector.ofFn (fun i => Vector.ofFn (A i))

@[simp] private theorem entry_asDense {n : ℕ} (A : Fin n → Fin n → ℚ) (i j : Fin n) :
    entry (asDense A) i j = A i j := by
  simp [entry, asDense, Vector.get]

private def tail {n : ℕ} (A : Dense (n + 1)) : Dense n :=
  let pivot := entry A 0 0
  let pivotRow := Vector.ofFn (fun i : Fin n => entry A 0 i.succ)
  let factors := Vector.ofFn (fun i : Fin n => pivotRow.get i / pivot)
  Vector.ofFn (fun i => Vector.ofFn (fun j =>
    entry A i.succ j.succ - factors.get i * pivotRow.get j))

private theorem entry_tail {n : ℕ} (A : Dense (n + 1)) (i j : Fin n) :
    entry (tail A) i j =
      entry A i.succ j.succ - entry A 0 i.succ * entry A 0 j.succ / entry A 0 0 := by
  simp [entry, tail, Vector.get, div_mul_eq_mul_div]

private def checkDense : (n : ℕ) → Dense n → Bool
  | 0, _ => true
  | n + 1, A => decide (0 < entry A 0 0) && checkDense n (tail A)

/-- An exact rational pivot checker with each step's soundness theorem below.
Symmetry is a hypothesis of the soundness theorem. -/
def checkPivots (n : ℕ) (A : Fin n → Fin n → ℚ) : Bool :=
  checkDense n (asDense A)

private theorem checkDense_sound (n : ℕ) (A : Dense n)
    (symm : ∀ i j, entry A i j = entry A j i) (h : checkDense n A = true)
    (x : Fin n → ℝ) (hx : x ≠ 0) :
    0 < quadratic (fun i j => (entry A i j : ℝ)) x := by
  induction n with
  | zero =>
    exact (hx (funext fun i => Fin.elim0 i)).elim
  | succ n ih =>
    have checks := Bool.and_eq_true_iff.mp h
    have hp : 0 < (entry A 0 0 : ℝ) := Rat.cast_pos.mpr (of_decide_eq_true checks.1)
    have htailSymm (i j : Fin n) : entry (tail A) i j = entry (tail A) j i := by
      simp only [entry_tail]
      rw [symm i.succ j.succ, mul_comm (entry A 0 i.succ)]
    have hcomp (i j : Fin n) :
        complement (entry A 0 0 : ℝ) (fun i : Fin n => (entry A 0 i.succ : ℝ))
          (fun i j : Fin n => (entry A i.succ j.succ : ℝ)) i j =
            (entry (tail A) i j : ℝ) := by
      simp [entry_tail, complement]
    have hnonzero : x 0 ≠ 0 ∨ (fun i : Fin n => x i.succ) ≠ 0 := by
      by_cases hz : x 0 = 0
      · right
        intro heq
        apply hx
        funext k
        exact Fin.cases hz (fun i => congrFun heq i) k
      · exact Or.inl hz
    rw [quadratic_succ _ _ (fun i j => congrArg (fun a : ℚ => (a : ℝ)) (symm i j))]
    apply positive_of_complement _ _ _ _ _ hp _ hnonzero
    intro y hy
    simp only [quadratic, hcomp]
    exact ih (tail A) htailSymm checks.2 y hy

theorem checkPivots_sound (n : ℕ) (A : Fin n → Fin n → ℚ)
    (symm : ∀ i j, A i j = A j i) (h : checkPivots n A = true)
    (x : Fin n → ℝ) (hx : x ≠ 0) :
    0 < quadratic (fun i j => (A i j : ℝ)) x := by
  simpa only [entry_asDense] using
    checkDense_sound n (asDense A) (by simpa only [entry_asDense] using symm) h x hx

end

end Certificates.SOS.Schur
