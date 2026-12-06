import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.ZPow
import Mathlib.Topology.Algebra.Order.Field
import Mathlib.Tactic

/-!
# Downward propagation along the heat flow

These theorems isolate the comparison step for signed entropy derivatives.
The input `S n` represents order `n + 1`. Its positive-time derivative and
decay at infinity are hypotheses, supplied by heat-flow regularity in the paper.
-/

namespace GCM.Propagation

open Filter Set
open scoped Topology

/-- A nonpositive derivative and a zero limit at infinity give a nonnegative value. -/
theorem nonneg_of_next_order {f g : ℝ → ℝ}
    (hderiv : ∀ t, 0 < t → HasDerivAt f (-g t) t)
    (hlimit : Tendsto f atTop (𝓝 0))
    (hnext : ∀ t, 0 < t → 0 ≤ g t) {t : ℝ} (ht : 0 < t) : 0 ≤ f t := by
  have hanti : AntitoneOn f (Ioi 0) := by
    refine antitoneOn_of_deriv_nonpos (convex_Ioi 0) ?_ ?_ ?_
    · intro s hs
      exact (hderiv s hs).continuousAt.continuousWithinAt
    · intro s hs
      exact (hderiv s (interior_subset hs)).differentiableAt.differentiableWithinAt
    · intro s hs
      have hs' : 0 < s := interior_subset hs
      rw [(hderiv s hs').deriv]
      exact neg_nonpos.mpr (hnext s hs')
  refine le_of_tendsto hlimit ((eventually_ge_atTop t).mono ?_)
  intro s hs
  exact hanti ht (lt_of_lt_of_le ht hs) hs

/-- The sign of the signed entropy derivative propagates to lower positive orders. -/
theorem nonneg_from_order (S : ℕ → ℝ → ℝ)
    (hderiv : ∀ n t, 0 < t → HasDerivAt (S n) (-S (n + 1) t) t)
    (hlimit : ∀ n, Tendsto (S n) atTop (𝓝 0)) {m M : ℕ} (hm : m ≤ M)
    (hM : ∀ t, 0 < t → 0 ≤ S M t) : ∀ t, 0 < t → 0 ≤ S m t := by
  have step (d : ℕ) (hd : ∀ t, 0 < t → 0 ≤ S (m + d) t) : ∀ t, 0 < t → 0 ≤ S m t := by
    induction d with
    | zero => exact hd
    | succ d ih =>
      apply ih
      intro t ht
      exact nonneg_of_next_order (hderiv (m + d)) (hlimit (m + d)) hd ht
  have hgap : m + (M - m) = M := by omega
  apply step (M - m)
  rwa [hgap]

/-- A comparison bound propagates when both sides obey the same derivative and decay laws. -/
theorem lower_bound_from_order (S B : ℕ → ℝ → ℝ)
    (hderivS : ∀ n t, 0 < t → HasDerivAt (S n) (-S (n + 1) t) t)
    (hlimitS : ∀ n, Tendsto (S n) atTop (𝓝 0))
    (hderivB : ∀ n t, 0 < t → HasDerivAt (B n) (-B (n + 1) t) t)
    (hlimitB : ∀ n, Tendsto (B n) atTop (𝓝 0)) {m M : ℕ} (hm : m ≤ M)
    (hM : ∀ t, 0 < t → B M t ≤ S M t) (t : ℝ) (ht : 0 < t) : B m t ≤ S m t := by
  let D := fun n s => S n s - B n s
  have hd (n : ℕ) (s : ℝ) (hs : 0 < s) : HasDerivAt (D n) (-D (n + 1) s) s := by
    have h := (hderivS n s hs).sub (hderivB n s hs)
    simpa only [D, neg_sub, sub_neg_eq_add, add_comm] using h
  have hl (n : ℕ) : Tendsto (D n) atTop (𝓝 0) := by
    simpa only [D, sub_self] using (hlimitS n).sub (hlimitB n)
  exact sub_nonneg.mp (nonneg_from_order D hd hl hm (fun s hs => sub_nonneg.mpr (hM s hs)) t ht)

/-- The Gaussian comparison term for order `n + 1` and variance `v + t`. -/
noncomputable def gaussianReference (v : ℝ) (n : ℕ) (t : ℝ) : ℝ :=
  ((n.factorial : ℝ) / 2) * (v + t) ^ (-(n : ℤ) - 1)

theorem gaussianReference_eq_div (v : ℝ) (n : ℕ) (t : ℝ) :
    gaussianReference v n t = ((n.factorial : ℝ) / 2) / (v + t) ^ (n + 1) := by
  have he : -(n : ℤ) - 1 = -((n + 1 : ℕ) : ℤ) := by push_cast; ring
  simp only [gaussianReference, he, zpow_neg, zpow_natCast, div_eq_mul_inv]

theorem hasDerivAt_gaussianReference {v t : ℝ} (hv : 0 ≤ v) (ht : 0 < t) (n : ℕ) :
    HasDerivAt (gaussianReference v n) (-gaussianReference v (n + 1) t) t := by
  have h := ((hasDerivAt_zpow (-(n : ℤ) - 1) (v + t)
    (Or.inl (ne_of_gt (add_pos_of_nonneg_of_pos hv ht)))).comp t
      ((hasDerivAt_id t).const_add v)).const_mul ((n.factorial : ℝ) / 2)
  convert h using 1
  unfold gaussianReference
  have he : -((n + 1 : ℕ) : ℤ) - 1 = -(n : ℤ) - 1 - 1 := by push_cast; ring
  rw [he]
  simp [Nat.factorial_succ]
  ring

theorem gaussianReference_tendsto_zero (v : ℝ) (n : ℕ) :
    Tendsto (gaussianReference v n) atTop (𝓝 0) := by
  have hneg : -(n : ℤ) - 1 < 0 := by omega
  have hpow : Tendsto (fun s : ℝ => ((n.factorial : ℝ) / 2) * s ^ (-(n : ℤ) - 1))
      atTop (𝓝 0) := tendsto_const_mul_zpow_atTop_zero hneg
  have hshift : Tendsto (fun t : ℝ => v + t) atTop atTop := by
    refine tendsto_atTop_atTop.mpr fun b => ⟨b - v, ?_⟩
    intro t ht
    linarith only [ht]
  exact hpow.comp hshift

/-- McKean's sharp Gaussian bound propagates to lower positive orders. -/
theorem gaussian_bound_from_order (S : ℕ → ℝ → ℝ) {v : ℝ} (hv : 0 ≤ v)
    (hderiv : ∀ n t, 0 < t → HasDerivAt (S n) (-S (n + 1) t) t)
    (hlimit : ∀ n, Tendsto (S n) atTop (𝓝 0)) {m M : ℕ} (hm : m ≤ M)
    (hM : ∀ t, 0 < t → ((M.factorial : ℝ) / 2) / (v + t) ^ (M + 1) ≤ S M t)
    (t : ℝ) (ht : 0 < t) :
    ((m.factorial : ℝ) / 2) / (v + t) ^ (m + 1) ≤ S m t := by
  simp only [← gaussianReference_eq_div] at hM ⊢
  exact lower_bound_from_order S (gaussianReference v) hderiv hlimit
    (fun n s hs => hasDerivAt_gaussianReference hv hs n) (gaussianReference_tendsto_zero v)
    hm hM t ht

#print axioms nonneg_from_order
#print axioms gaussian_bound_from_order

end GCM.Propagation
