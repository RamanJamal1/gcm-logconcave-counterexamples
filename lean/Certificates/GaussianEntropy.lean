import Certificates.Propagation
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

/-!
# Signed derivatives of Gaussian entropy

For the Gaussian heat-flow entropy profile stated in the paper, the signed
derivative of order `n + 1` is the Gaussian reference bound. The theorem
differentiates the stated profile and uses positive variance.
-/

namespace GCM.Propagation

open Filter
open scoped Topology

/-- The Gaussian entropy profile at heat time `t`, with initial variance `v`. -/
noncomputable def gaussianEntropy (v t : ℝ) : ℝ :=
  -Real.log ((2 * Real.pi * Real.exp 1) * (v + t)) / 2

private theorem deriv_gaussianEntropy {v t : ℝ} (hvt : 0 < v + t) :
    deriv (gaussianEntropy v) t = -(gaussianReference v 0 t) := by
  let C := 2 * Real.pi * Real.exp 1
  have hc : 0 < C := mul_pos (mul_pos (by norm_num) Real.pi_pos) (Real.exp_pos _)
  have hd := ((((hasDerivAt_id t).const_add v).const_mul C).log
    (mul_ne_zero hc.ne' hvt.ne')).neg.div_const 2
  change deriv (fun s : ℝ => -Real.log (C * (v + id s)) / 2) t = _
  rw [hd.deriv, gaussianReference_eq_div]
  simp only [id_eq, mul_one, Nat.factorial_zero, Nat.cast_one, zero_add, pow_one]
  field_simp [hc.ne', hvt.ne']; ring

private theorem gaussianReference_hasDerivAt {v t : ℝ} (hvt : 0 < v + t) (n : ℕ) :
    HasDerivAt (gaussianReference v n) (-gaussianReference v (n + 1) t) t := by
  have h := (hasDerivAt_gaussianReference (v := 0) (by norm_num) (zero_add (v + t) ▸ hvt) n).comp
    t ((hasDerivAt_id t).const_add v)
  simpa only [gaussianReference, Function.comp_def, zero_add, mul_one, id_eq] using h

private theorem iterDeriv_gaussianEntropy (v : ℝ) (n : ℕ) :
    ∀ t, 0 < v + t →
      (deriv^[n + 1] (gaussianEntropy v)) t =
        (-1 : ℝ) ^ (n + 1) * gaussianReference v n t := by
  induction n with
  | zero =>
    intro t ht
    simpa only [zero_add, Function.iterate_one, pow_one, neg_one_mul] using
      deriv_gaussianEntropy ht
  | succ n ih =>
    intro t ht
    have hNear : deriv^[n + 1] (gaussianEntropy v) =ᶠ[𝓝 t]
        (fun s => (-1 : ℝ) ^ (n + 1) * gaussianReference v n s) :=
      (eventually_gt_nhds (show -v < t by linarith)).mono fun s hs => ih s (by linarith)
    rw [Function.iterate_succ_apply', hNear.deriv_eq,
      ((gaussianReference_hasDerivAt ht n).const_mul ((-1 : ℝ) ^ (n + 1))).deriv]
    rw [show n.succ + 1 = (n + 1) + 1 by omega, pow_succ]
    ring

/-- The Gaussian profile attains the sharp bound whenever its variance is positive. -/
theorem signed_iterDeriv_gaussianEntropy {v t : ℝ} (hvt : 0 < v + t) (n : ℕ) :
    (-1 : ℝ) ^ (n + 1) * (deriv^[n + 1] (gaussianEntropy v)) t =
      (n.factorial : ℝ) / 2 / (v + t) ^ (n + 1) := by
  rw [iterDeriv_gaussianEntropy v n t hvt, ← mul_assoc, ← mul_pow]
  norm_num [gaussianReference_eq_div]

#print axioms signed_iterDeriv_gaussianEntropy

end GCM.Propagation
