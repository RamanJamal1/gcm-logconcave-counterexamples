import Certificates.Curvature
import Mathlib.Analysis.SpecialFunctions.Gaussian.FourierTransform

/-!
# Normalization of the order-16 witness

The stated normalizing constant follows from the Fourier transform of the
Gaussian, taking the real part at frequencies 1, 2, and 3.
-/

namespace GCM.Witness16

open MeasureTheory
open scoped Real

private noncomputable def gaussian (x : ℝ) : ℝ := Real.exp (-(x ^ 2 / 28))

private theorem gaussian_eq (x : ℝ) :
    gaussian x = Real.exp (-(1 / 28 : ℝ) * x ^ 2) := by
  unfold gaussian
  congr 1
  ring

private theorem gaussian_cast (x : ℝ) :
    (gaussian x : ℂ) = Complex.exp (-(1 / 28 : ℂ) * (x : ℂ) ^ 2) := by
  rw [gaussian_eq, Complex.ofReal_exp]
  push_cast
  rfl

private theorem integrable_gaussian : Integrable gaussian := by
  simpa only [← gaussian_eq] using
    integrable_exp_neg_mul_sq (show 0 < (1 / 28 : ℝ) by norm_num)

private theorem gaussian_integral : (∫ x, gaussian x) = √(28 * Real.pi) := by
  simp_rw [gaussian_eq, integral_gaussian]
  congr 1
  ring

private noncomputable def oscillatoryGaussian (t x : ℝ) : ℂ :=
  Complex.exp ((↑(t * x) : ℂ) * Complex.I) * (gaussian x : ℂ)

private theorem oscillatoryGaussian_integrable (t : ℝ) : Integrable (oscillatoryGaussian t) := by
  refine integrable_gaussian.mono' ?_ (Filter.Eventually.of_forall fun x => ?_)
  · unfold oscillatoryGaussian gaussian
    exact Continuous.aestronglyMeasurable (by fun_prop)
  · simp [oscillatoryGaussian, gaussian, norm_mul, Complex.norm_exp, Complex.mul_re,
      abs_of_pos (Real.exp_pos _), ← Complex.ofReal_pow]

private theorem oscillatoryGaussian_integral (t : ℝ) :
    (∫ x, oscillatoryGaussian t x) = (↑(√(28 * Real.pi)) : ℂ) * Complex.ofReal (Real.exp (-7 * t ^ 2)) := by
  have hb : 0 < (1 / 28 : ℂ).re := by norm_num [Complex.div_re, Complex.normSq]
  have hz := fourierIntegral_gaussian hb (0 : ℂ)
  simp only [mul_zero, zero_mul, Complex.exp_zero, one_mul, zero_pow (by decide : 2 ≠ 0),
    neg_zero, zero_div, mul_one] at hz
  have hscale : ((Real.pi : ℂ) / (1 / 28 : ℂ)) ^ (1 / 2 : ℂ) = (√(28 * Real.pi) : ℝ) := by
    rw [← hz]
    simp_rw [← gaussian_cast, integral_complex_ofReal, gaussian_integral]
  have hphase (x : ℝ) : Complex.I * (t : ℂ) * (x : ℂ) = ↑(t * x) * Complex.I := by
    push_cast
    ring
  have hdecay : -(t : ℂ) ^ 2 / (4 * (1 / 28 : ℂ)) = Complex.ofReal (-7 * t ^ 2) := by
    push_cast
    ring
  have hf := fourierIntegral_gaussian hb (t : ℂ)
  simpa only [hphase, hscale, hdecay, ← Complex.ofReal_exp, ← gaussian_cast,
    oscillatoryGaussian] using hf

private noncomputable def cosineTerm (t x : ℝ) : ℝ := gaussian x * Real.cos (t * x)

private theorem oscillatoryGaussian_re (t x : ℝ) :
    (oscillatoryGaussian t x).re = cosineTerm t x := by
  have hp : (Complex.exp (Complex.ofReal (t * x) * Complex.I)).re = Real.cos (t * x) := by
    rw [Complex.exp_mul_I, Complex.add_re, Complex.mul_re]
    simp only [Complex.cos_ofReal_re, Complex.sin_ofReal_im, Complex.I_re, Complex.I_im,
      mul_zero, zero_mul, sub_zero, add_zero]
  rw [oscillatoryGaussian, Complex.mul_re, hp, Complex.ofReal_re, Complex.ofReal_im,
    mul_zero, sub_zero, cosineTerm, mul_comm]

private theorem cosineTerm_integrable (t : ℝ) : Integrable (cosineTerm t) := by
  have h := (oscillatoryGaussian_integrable t).re
  change Integrable (fun x => (oscillatoryGaussian t x).re) at h
  simpa only [oscillatoryGaussian_re] using h

private theorem cosineTerm_integral (t : ℝ) :
    (∫ x, cosineTerm t x) = √(28 * Real.pi) * Real.exp (-7 * t ^ 2) := by
  have h := integral_re (oscillatoryGaussian_integrable t)
  change (∫ x, (oscillatoryGaussian t x).re) = (∫ x, oscillatoryGaussian t x).re at h
  simpa only [oscillatoryGaussian_re, oscillatoryGaussian_integral, Complex.mul_re,
    Complex.ofReal_re, Complex.ofReal_im, mul_zero, sub_zero] using h

private theorem numerator_expansion (x : ℝ) :
    Real.exp (-(x ^ 2 / 28)) * fourierFactor x =
      gaussian x + cosineTerm 1 x / 15 + cosineTerm 2 x / 40000 - cosineTerm 3 x / 18000000 := by
  unfold fourierFactor cosineTerm gaussian
  rw [one_mul]
  ring

private theorem numerator_integral :
    (∫ x, Real.exp (-(x ^ 2 / 28)) * fourierFactor x) = normalization := by
  have h₁ := (cosineTerm_integrable 1).div_const 15
  have h₂ := (cosineTerm_integrable 2).div_const 40000
  have h₃ := (cosineTerm_integrable 3).div_const 18000000
  have h₁₂ : Integrable (fun x => gaussian x + cosineTerm 1 x / 15) :=
    integrable_gaussian.add h₁
  have h₁₂₃ : Integrable (fun x => gaussian x + cosineTerm 1 x / 15 + cosineTerm 2 x / 40000) :=
    h₁₂.add h₂
  simp_rw [numerator_expansion]
  rw [integral_sub h₁₂₃ h₃, integral_add h₁₂ h₂, integral_add integrable_gaussian h₁]
  simp only [integral_div, cosineTerm_integral, gaussian_integral]
  unfold normalization
  norm_num; ring

/-- The published formula for the order-16 witness integrates to one. -/
theorem integral_density_normalization : (∫ x, density normalization x) = 1 := by
  simp only [density, integral_div, numerator_integral, div_self (ne_of_gt normalization_pos)]

/-- The normalized witness is an integrable function. -/
theorem integrable_density_normalization : Integrable (density normalization) := by
  by_contra h
  exact one_ne_zero (integral_density_normalization.symm.trans (integral_undef h))

#print axioms integral_density_normalization
#print axioms integrable_density_normalization

end GCM.Witness16
