import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Rat.Cast.Order
import Mathlib.Data.Real.Basic
import Mathlib.Tactic

/-!
Exact Bernstein certificates for the normalized entropy numerators of the
tilted hyperbolic-secant family. The coefficients come from the published
polynomial and Bernstein tables. The proofs in this file concern algebra
over the reals.
-/

namespace Gcm.LogCosh

/-- Evaluate a rational power-basis list, ordered by increasing exponent. -/
noncomputable def evalPower (s : ℝ) : List ℚ → ℝ
  | [] => 0
  | c :: cs => (c : ℝ) + s * evalPower s cs

private def addCoeffs : List ℚ → List ℚ → List ℚ
  | [], ys => ys
  | x :: xs, [] => x :: xs
  | x :: xs, y :: ys => (x + y) :: addCoeffs xs ys

private theorem evalPower_add (s : ℝ) (xs ys : List ℚ) :
    evalPower s (addCoeffs xs ys) = evalPower s xs + evalPower s ys := by
  induction xs generalizing ys with
  | nil => simp [addCoeffs, evalPower]
  | cons x xs ih =>
    cases ys with
    | nil => simp [addCoeffs, evalPower]
    | cons y ys =>
      simp only [addCoeffs, evalPower, Rat.cast_add, ih]
      ring

private theorem evalPower_scale (s : ℝ) (a : ℚ) (xs : List ℚ) :
    evalPower s (xs.map (a * ·)) = (a : ℝ) * evalPower s xs := by
  induction xs with
  | nil => simp [evalPower]
  | cons x xs ih =>
    simp only [List.map_cons, evalPower, Rat.cast_mul, ih]
    ring

private def shift : ℕ → List ℚ → List ℚ
  | 0, p => p
  | n + 1, p => 0 :: shift n p

private theorem evalPower_shift (s : ℝ) (n : ℕ) (p : List ℚ) :
    evalPower s (shift n p) = s ^ n * evalPower s p := by
  induction n with
  | zero => simp [shift]
  | succ n ih =>
    simp only [shift, evalPower, Rat.cast_zero, zero_add, ih, pow_succ]
    ring

private def oneSubPow : ℕ → List ℚ
  | 0 => [1]
  | n + 1 =>
    let p := oneSubPow n
    addCoeffs p (0 :: p.map ((-1 : ℚ) * ·))

private theorem evalPower_oneSubPow (s : ℝ) (n : ℕ) :
    evalPower s (oneSubPow n) = (1 - s) ^ n := by
  induction n with
  | zero => simp [oneSubPow, evalPower]
  | succ n ih =>
    simp only [oneSubPow, evalPower_add, evalPower, evalPower_scale,
      Rat.cast_zero, Rat.cast_neg, Rat.cast_one, zero_add, ih, pow_succ]
    ring

/-- A Bernstein basis term has exponent k and coefficient b.
Its value includes the binomial factor `n.choose k`. -/
noncomputable def evalBasis (s : ℝ) (n : ℕ) (term : ℕ × ℚ) : ℝ :=
  (term.2 : ℝ) * (n.choose term.1 : ℝ) * s ^ term.1 * (1 - s) ^ (n - term.1)

private def expandBernstein (n : ℕ) : List (ℕ × ℚ) → List ℚ
  | [] => []
  | (k, b) :: ts =>
    let p := (oneSubPow (n - k)).map ((b * (n.choose k : ℚ)) * ·)
    addCoeffs (shift k p) (expandBernstein n ts)

private theorem evalPower_expandBernstein (s : ℝ) (n : ℕ) (ts : List (ℕ × ℚ)) :
    evalPower s (expandBernstein n ts) = (ts.map (evalBasis s n)).sum := by
  induction ts with
  | nil => rfl
  | cons t ts ih =>
    obtain ⟨k, b⟩ := t
    simp only [expandBernstein, evalPower_add, evalPower_shift, evalPower_scale,
      evalPower_oneSubPow, Rat.cast_mul, Rat.cast_natCast, List.map_cons,
      List.sum_cons, ih, evalBasis]
    ring

/-- One coefficient of a power of alpha, in two bases in s. -/
structure Row where
  alphaPower : ℕ
  degree : ℕ
  power : List ℚ
  bernstein : List (ℕ × ℚ)

noncomputable def Row.evalPower (r : Row) (a s : ℝ) : ℝ :=
  a ^ r.alphaPower * Gcm.LogCosh.evalPower s r.power

noncomputable def Row.evalBernstein (r : Row) (a s : ℝ) : ℝ :=
  a ^ r.alphaPower * (r.bernstein.map (evalBasis s r.degree)).sum

/-- The recorded power coefficients equal the expansion of the recorded
Bernstein coefficients, and every Bernstein coefficient is nonnegative. -/
def Row.valid (r : Row) : Bool :=
  decide (expandBernstein r.degree r.bernstein = r.power) &&
    r.bernstein.all (fun t => decide (0 ≤ t.2))

/-- A strictly positive coefficient of the basis term `s^degree`. -/
def Row.positiveEndpoint (r : Row) : Bool :=
  r.bernstein.any (fun t => decide (t.1 = r.degree ∧ 0 < t.2))

private theorem Row.eval_eq (r : Row) (a s : ℝ) (h : r.valid = true) :
    r.evalPower a s = r.evalBernstein a s := by
  have heq : expandBernstein r.degree r.bernstein = r.power :=
    of_decide_eq_true (Bool.and_eq_true_iff.mp h).1
  unfold Row.evalPower Row.evalBernstein
  rw [← heq, evalPower_expandBernstein]

private theorem sum_map_nonneg {α : Type} (xs : List α) (f : α → ℝ)
    (h : ∀ x ∈ xs, 0 ≤ f x) : 0 ≤ (xs.map f).sum := by
  induction xs with
  | nil => simp
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons]
    exact add_nonneg (h x (List.mem_cons_self ..))
      (ih (fun y hy => h y (List.mem_cons_of_mem _ hy)))

private theorem sum_map_pos {α : Type} (xs : List α) (f : α → ℝ)
    (h : ∀ x ∈ xs, 0 ≤ f x) (hp : ∃ x ∈ xs, 0 < f x) : 0 < (xs.map f).sum := by
  induction xs with
  | nil => simp at hp
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons]
    have htail y (hy : y ∈ xs) := h y (List.mem_cons_of_mem _ hy)
    obtain ⟨y, hy, hypos⟩ := hp
    rcases List.mem_cons.mp hy with hxy | hytail
    · exact add_pos_of_pos_of_nonneg (hxy ▸ hypos) (sum_map_nonneg xs f htail)
    · exact add_pos_of_nonneg_of_pos (h x (List.mem_cons_self ..))
        (ih htail ⟨y, hytail, hypos⟩)

private theorem Row.term_nonneg (r : Row) (s : ℝ) (hs : 0 ≤ s) (hs1 : s ≤ 1)
    (hv : r.valid = true) (t : ℕ × ℚ) (ht : t ∈ r.bernstein) :
    0 ≤ evalBasis s r.degree t := by
  have hr : 0 ≤ t.2 :=
    of_decide_eq_true (List.all_eq_true.mp (Bool.and_eq_true_iff.mp hv).2 _ ht)
  unfold evalBasis
  exact mul_nonneg
    (mul_nonneg (mul_nonneg (Rat.cast_nonneg.mpr hr) (Nat.cast_nonneg _))
      (pow_nonneg hs _))
    (pow_nonneg (sub_nonneg.mpr hs1) _)

private theorem Row.nonneg_bernstein (r : Row) (a s : ℝ) (ha : 0 ≤ a)
    (hs : 0 ≤ s) (hs1 : s ≤ 1) (h : r.valid = true) :
    0 ≤ r.evalBernstein a s := by
  exact mul_nonneg (pow_nonneg ha _)
    (sum_map_nonneg r.bernstein _ (r.term_nonneg s hs hs1 h))

private theorem Row.pos_bernstein (r : Row) (a s : ℝ) (ha : 0 < a)
    (hs : 0 < s) (hs1 : s ≤ 1) (h : r.valid = true) (hp : r.positiveEndpoint = true) :
    0 < r.evalBernstein a s := by
  have ⟨t, ht, hend⟩ := List.any_eq_true.mp hp
  have ⟨heq, hb⟩ : t.1 = r.degree ∧ 0 < t.2 := of_decide_eq_true hend
  have hpos : 0 < evalBasis s r.degree t := by
    simp only [evalBasis, heq, Nat.choose_self, Nat.cast_one, mul_one, Nat.sub_self, pow_zero]
    exact mul_pos (Rat.cast_pos.mpr hb) (pow_pos hs _)
  exact mul_pos (pow_pos ha _)
    (sum_map_pos r.bernstein _ (r.term_nonneg s hs.le hs1 h) ⟨t, ht, hpos⟩)

/-- Evaluate the published bivariate numerator in the ordinary power basis. -/
noncomputable def numerator (rows : List Row) (a s : ℝ) : ℝ :=
  (rows.map (fun r => r.evalPower a s)).sum

/-- Sum of the Bernstein expansions from the same data. -/
noncomputable def numeratorBernstein (rows : List Row) (a s : ℝ) : ℝ :=
  (rows.map (fun r => r.evalBernstein a s)).sum

/-- The two published representations give the same polynomial. -/
theorem numerator_eq_bernstein (rows : List Row) (a s : ℝ)
    (h : rows.all Row.valid = true) :
    numerator rows a s = numeratorBernstein rows a s := by
  unfold numerator numeratorBernstein
  congr 1
  apply List.map_congr_left
  intro r hr
  exact r.eval_eq a s (List.all_eq_true.mp h _ hr)

/-- Strict positivity throughout the paper's domain `a > 0, 0 < s ≤ 1`. -/
theorem numerator_pos (rows : List Row) (a s : ℝ) (ha : 0 < a) (hs : 0 < s)
    (hs1 : s ≤ 1) (h : rows.all Row.valid = true)
    (hp : rows.any Row.positiveEndpoint = true) :
    0 < numerator rows a s := by
  rw [numerator_eq_bernstein rows a s h]
  have ⟨r, hr, hrpos⟩ := List.any_eq_true.mp hp
  exact sum_map_pos rows _
    (fun t ht => t.nonneg_bernstein a s ha.le hs.le hs1 (List.all_eq_true.mp h _ ht))
    ⟨r, hr, r.pos_bernstein a s ha hs hs1 (List.all_eq_true.mp h _ hr) hrpos⟩

/-- Undo the paper's denominator clearing and parameter substitution.
The argument `rows` should be the data for the same entropy order `m`. -/
noncomputable def normalized (m : ℕ) (rows : List Row) (a b : ℝ) : ℝ :=
  numerator rows a (1 - (b / a) ^ 2) / ∏ j ∈ Finset.range (2 * m), (a + (j : ℝ))

theorem normalized_pos (m : ℕ) (rows : List Row) (a b : ℝ) (ha : 0 < a) (hb : |b| < a)
    (h : rows.all Row.valid = true) (hp : rows.any Row.positiveEndpoint = true) :
    0 < normalized m rows a b := by
  have hquot : |b / a| < 1 := by
    rw [abs_div, abs_of_pos ha]
    exact (div_lt_one ha).mpr hb
  have hsq := (sq_lt_one_iff_abs_lt_one (b / a)).mpr hquot
  refine div_pos (numerator_pos rows a _ ha (sub_pos.mpr hsq)
    (sub_le_self _ (sq_nonneg _)) h hp) (Finset.prod_pos ?_)
  intro j _
  exact add_pos_of_pos_of_nonneg ha (Nat.cast_nonneg j)

end Gcm.LogCosh
