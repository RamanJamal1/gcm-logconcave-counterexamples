import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic

/-! Positive curvature of the exact Zou–Fan–Gao–Wang family.

For `a = 2^(-m/4)` the second Fourier amplitude is `a^4 = 2^(-m)` and the
Gaussian precision is `8*a`. For every `m ≥ 4`, the negative log density has
second derivative at least `4*a` everywhere. The claim is independent of the
positive normalization constant and of the entropy derivative enclosures.
-/

namespace Certificates.Zou

noncomputable def amplitude (m : ℕ) : ℝ := ((1 : ℝ) / 2) ^ ((m : ℝ) / 4)

theorem amplitude_eq (m : ℕ) : amplitude m = (2 : ℝ) ^ (-(m : ℝ) / 4) := by
  unfold amplitude
  rw [show -(m : ℝ) / 4 = -((m : ℝ) / 4) by ring,
    Real.rpow_neg (by norm_num : (0 : ℝ) ≤ 2), ← Real.inv_rpow (by norm_num : (0 : ℝ) ≤ 2)]
  rw [one_div]

theorem amplitude_fourth (m : ℕ) : amplitude m ^ 4 = 1 / (2 : ℝ) ^ m := by
  unfold amplitude
  rw [← Real.rpow_mul_natCast (by norm_num : (0 : ℝ) ≤ 1 / 2) ((m : ℝ) / 4) 4]
  simp only [Nat.cast_ofNat]
  rw [show (m : ℝ) / 4 * 4 = (m : ℝ) by ring, Real.rpow_natCast, div_pow, one_pow]

theorem amplitude_pos (m : ℕ) : 0 < amplitude m := by
  exact Real.rpow_pos_of_pos (by norm_num) _

theorem amplitude_le_half {m : ℕ} (hm : 4 ≤ m) : amplitude m ≤ 1 / 2 := by
  have hm' : (4 : ℝ) ≤ m := by exact_mod_cast hm
  calc
    amplitude m ≤ (1 / 2 : ℝ) ^ (1 : ℝ) :=
      Real.rpow_le_rpow_of_exponent_ge (by norm_num) (by norm_num) (by linarith)
    _ = 1 / 2 := Real.rpow_one _

noncomputable def periodic (a x : ℝ) : ℝ := 1 + a * Real.cos x + a ^ 4 * Real.cos (2 * x)

private noncomputable def periodicSlope (a x : ℝ) : ℝ :=
  -a * Real.sin x - 2 * a ^ 4 * Real.sin (2 * x)

private noncomputable def periodicSecond (a x : ℝ) : ℝ :=
  -a * Real.cos x - 4 * a ^ 4 * Real.cos (2 * x)

noncomputable def density (m : ℕ) (z x : ℝ) : ℝ :=
  Real.exp (-4 * amplitude m * x ^ 2) * periodic (amplitude m) x / z

private noncomputable def potential (a z x : ℝ) : ℝ :=
  4 * a * x ^ 2 - Real.log (periodic a x) + Real.log z

private noncomputable def potentialSlope (a x : ℝ) : ℝ := 8 * a * x - periodicSlope a x / periodic a x

private noncomputable def curvature (a x : ℝ) : ℝ :=
  8 * a + (periodicSlope a x / periodic a x) ^ 2 - periodicSecond a x / periodic a x

private theorem fourth_le {a : ℝ} (ha : 0 < a) (hhalf : a ≤ 1 / 2) : a ^ 4 ≤ a / 8 := by
  have hcube : a ^ 3 ≤ (1 / 2 : ℝ) ^ 3 := by gcongr
  calc
    a ^ 4 = a * a ^ 3 := by ring
    _ ≤ a * (1 / 2 : ℝ) ^ 3 := mul_le_mul_of_nonneg_left hcube ha.le
    _ = a / 8 := by ring

theorem periodic_ge {a : ℝ} (ha : 0 < a) (hhalf : a ≤ 1 / 2) (x : ℝ) :
    (7 : ℝ) / 16 ≤ periodic a x := by
  have h1 := mul_le_mul_of_nonneg_left (Real.neg_one_le_cos x) ha.le
  have h2 := mul_le_mul_of_nonneg_left (Real.neg_one_le_cos (2 * x)) (pow_nonneg ha.le 4)
  unfold periodic
  linarith only [hhalf, fourth_le ha hhalf, h1, h2]

private theorem hasDerivAt_periodic (a x : ℝ) :
    HasDerivAt (periodic a) (periodicSlope a x) x := by
  have h := (((Real.hasDerivAt_cos x).const_mul a).const_add 1).add
    ((((hasDerivAt_id x).const_mul 2).cos).const_mul (a ^ 4))
  convert h using 1 <;> simp only [periodic, periodicSlope, id_eq] <;> ring

private theorem hasDerivAt_periodicSlope (a x : ℝ) :
    HasDerivAt (periodicSlope a) (periodicSecond a x) x := by
  have h := ((Real.hasDerivAt_sin x).const_mul (-a)).sub
    ((((hasDerivAt_id x).const_mul 2).sin).const_mul (2 * a ^ 4))
  convert h using 1 <;> simp only [periodicSlope, periodicSecond, id_eq] <;> ring

private theorem hasDerivAt_potential {a z : ℝ} (ha : 0 < a) (hhalf : a ≤ 1 / 2) (x : ℝ) :
    HasDerivAt (potential a z) (potentialSlope a x) x := by
  have hp : 0 < periodic a x := lt_of_lt_of_le (by norm_num) (periodic_ge ha hhalf x)
  have h := (((hasDerivAt_id x).pow 2).const_mul (4 * a)).sub
    ((hasDerivAt_periodic a x).log hp.ne')
  convert h.add_const (Real.log z) using 1 <;> simp only [potential, potentialSlope, id_eq] <;> ring

private theorem hasDerivAt_potentialSlope {a : ℝ} (ha : 0 < a) (hhalf : a ≤ 1 / 2) (x : ℝ) :
    HasDerivAt (potentialSlope a) (curvature a x) x := by
  have hp : 0 < periodic a x := lt_of_lt_of_le (by norm_num) (periodic_ge ha hhalf x)
  have h := ((hasDerivAt_id x).const_mul (8 * a)).sub
    ((hasDerivAt_periodicSlope a x).div (hasDerivAt_periodic a x) hp.ne')
  convert h using 1
  simp only [curvature]
  field_simp [hp.ne']
  ring

private theorem curvature_ge {a : ℝ} (ha : 0 < a) (hhalf : a ≤ 1 / 2) (x : ℝ) :
    4 * a ≤ curvature a x := by
  have hg := periodic_ge ha hhalf x
  have hp : 0 < periodic a x := lt_of_lt_of_le (by norm_num) hg
  have h1 := mul_le_mul_of_nonneg_left (Real.neg_one_le_cos x) ha.le
  have h2 := mul_le_mul_of_nonneg_left (Real.neg_one_le_cos (2 * x)) (pow_nonneg ha.le 4)
  have hu : periodicSecond a x ≤ (3 / 2 : ℝ) * a := by
    unfold periodicSecond
    linarith only [h1, h2, fourth_le ha hhalf]
  have hq : periodicSecond a x / periodic a x ≤ 4 * a := by
    apply (div_le_iff₀ hp).2
    have hmul := mul_le_mul_of_nonneg_left hg (show 0 ≤ 4 * a by positivity)
    linarith only [hmul, hu, ha]
  unfold curvature
  linarith only [hq, sq_nonneg (periodicSlope a x / periodic a x)]

private theorem neg_log_density_eq {m : ℕ} (hm : 4 ≤ m) {z : ℝ} (hz : 0 < z) :
    (fun x => -Real.log (density m z x)) = potential (amplitude m) z := by
  funext x
  have hp : 0 < periodic (amplitude m) x :=
    lt_of_lt_of_le (by norm_num) (periodic_ge (amplitude_pos m) (amplitude_le_half hm) x)
  rw [density, potential, Real.log_div (mul_ne_zero (Real.exp_ne_zero _) hp.ne') hz.ne',
    Real.log_mul (Real.exp_ne_zero _) hp.ne', Real.log_exp]
  ring

theorem neg_log_density_second_derivative_ge {m : ℕ} (hm : 4 ≤ m) {z : ℝ} (hz : 0 < z)
    (x : ℝ) : 4 * amplitude m ≤ deriv (deriv (fun t => -Real.log (density m z t))) x := by
  rw [neg_log_density_eq hm hz]
  have h := funext fun t => (hasDerivAt_potential (z := z) (amplitude_pos m) (amplitude_le_half hm) t).deriv
  rw [h, (hasDerivAt_potentialSlope (amplitude_pos m) (amplitude_le_half hm) x).deriv]
  exact curvature_ge (amplitude_pos m) (amplitude_le_half hm) x

theorem density_strict_logConcave {m : ℕ} (hm : 4 ≤ m) {z : ℝ} (hz : 0 < z) :
    StrictConcaveOn ℝ Set.univ (fun x => Real.log (density m z x)) := by
  have h : StrictConvexOn ℝ Set.univ (potential (amplitude m) z) := by
    apply strictConvexOn_univ_of_deriv2_pos
    · exact continuous_iff_continuousAt.mpr fun x =>
        (hasDerivAt_potential (amplitude_pos m) (amplitude_le_half hm) x).continuousAt
    · intro x
      change 0 < deriv (deriv (potential (amplitude m) z)) x
      rw [← neg_log_density_eq hm hz]
      exact lt_of_lt_of_le (mul_pos (by norm_num) (amplitude_pos m))
        (neg_log_density_second_derivative_ge hm hz x)
  have hneg : -potential (amplitude m) z = fun x => Real.log (density m z x) := by
    rw [← neg_log_density_eq hm hz]
    funext x
    simp
  simpa only [hneg] using h.neg

end Certificates.Zou
