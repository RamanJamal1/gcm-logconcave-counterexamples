import Mathlib.Analysis.Convex.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Tactic

/-!
# Curvature of the order-16 witness

The proof differentiates the negative log of the published Gaussian–Fourier
witness, clears the positive denominator, and checks a polynomial certificate
on the full cosine interval. Its exact lower bound is attained at `π`.
-/

namespace GCM.Witness16

noncomputable section

/-- The Fourier factor of the Gaussian–Fourier witness. -/
def fourierFactor (x : ℝ) : ℝ :=
  1 + Real.cos x / 15 + Real.cos (2 * x) / 40000 - Real.cos (3 * x) / 18000000

/-- The witness with a positive normalizing factor `Z`. -/
def density (Z x : ℝ) : ℝ := Real.exp (-(x ^ 2 / 28)) * fourierFactor x / Z

/-- The negative log of the witness. -/
def potential (Z x : ℝ) : ℝ := -Real.log (density Z x)

/-- The normalizing constant specified in the paper. -/
def normalization : ℝ :=
  Real.sqrt (28 * Real.pi) *
    (1 + Real.exp (-7) / 15 + Real.exp (-28) / 40000 - Real.exp (-63) / 18000000)

theorem normalization_pos : 0 < normalization := by
  have h₁ : 0 < Real.exp (-7) := Real.exp_pos _
  have h₂ : 0 < Real.exp (-28) := Real.exp_pos _
  have h₃ : Real.exp (-63) ≤ 1 := Real.exp_le_one_iff.mpr (by norm_num)
  unfold normalization
  refine mul_pos (Real.sqrt_pos.2 (mul_pos (by norm_num) Real.pi_pos)) ?_
  linarith only [h₁, h₂, h₃]

/-- The Fourier factor expressed as a polynomial in `cos x`, scaled by 18,000,000. -/
private def g (c : ℝ) : ℝ := 17999550 + 1200003 * c + 900 * c ^ 2 - 4 * c ^ 3
private def g₁ (c : ℝ) : ℝ := 1200003 + 1800 * c - 12 * c ^ 2
private def g₂ (c : ℝ) : ℝ := 1800 - 24 * c

private theorem g_pos {c : ℝ} (hc₁ : -1 ≤ c) (hc₂ : c ≤ 1) : 0 < g c := by
  have h : 0 ≤ (900 - 4 * c) * c ^ 2 :=
    mul_nonneg (by linarith only [hc₂]) (sq_nonneg c)
  unfold g
  linarith only [hc₁, h]

private theorem fourierFactor_eq (x : ℝ) : fourierFactor x = g (Real.cos x) / 18000000 := by
  rw [fourierFactor, Real.cos_two_mul, Real.cos_three_mul, g]
  ring

theorem density_pos {Z : ℝ} (hZ : 0 < Z) (x : ℝ) : 0 < density Z x := by
  rw [density, fourierFactor_eq]
  exact div_pos (mul_pos (Real.exp_pos _) (div_pos
    (g_pos (Real.neg_one_le_cos x) (Real.cos_le_one x)) (by norm_num))) hZ

/-- The numerator of the second derivative of the log Fourier factor. -/
private def numerator (c : ℝ) : ℝ :=
  ((1 - c ^ 2) * g₂ c - c * g₁ c) * g c - (1 - c ^ 2) * (g₁ c) ^ 2

private def curvature (c : ℝ) : ℝ := 1 / 14 - numerator c / (g c) ^ 2

private theorem hasDerivAt_g (c : ℝ) : HasDerivAt g (g₁ c) c := by
  have h := hasDerivAt_id c
  convert (((h.const_mul 1200003).const_add 17999550).add
    ((h.pow 2).const_mul 900)).sub ((h.pow 3).const_mul 4) using 1;
    simp [g, g₁, id]; ring

private theorem hasDerivAt_g₁ (c : ℝ) : HasDerivAt g₁ (g₂ c) c := by
  have h := hasDerivAt_id c
  convert ((h.const_mul 1800).const_add 1200003).sub ((h.pow 2).const_mul 12)
    using 1; simp [g₁, g₂, id]; ring

private theorem hasDerivAt_gaussianTerm (x : ℝ) :
    HasDerivAt (fun y : ℝ => y ^ 2 / 28) (x / 14) x := by
  convert ((hasDerivAt_id x).pow 2).div_const 28 using 1; simp [id]; ring

private theorem potential_eq {Z : ℝ} (hZ : 0 < Z) :
    potential Z = fun x => x ^ 2 / 28 - Real.log (g (Real.cos x)) +
      (Real.log 18000000 + Real.log Z) := by
  funext x
  have hg : g (Real.cos x) ≠ 0 := ne_of_gt (g_pos (Real.neg_one_le_cos x) (Real.cos_le_one x))
  have hscale : (18000000 : ℝ) ≠ 0 := by norm_num
  have hfactor : g (Real.cos x) / 18000000 ≠ 0 := div_ne_zero hg hscale
  rw [potential, density, fourierFactor_eq, Real.log_div (mul_ne_zero (Real.exp_ne_zero _) hfactor)
    (ne_of_gt hZ), Real.log_mul (Real.exp_ne_zero _) hfactor, Real.log_exp, Real.log_div hg hscale]
  ring

private def potentialSlope (x : ℝ) : ℝ :=
  x / 14 - (g₁ (Real.cos x) * -Real.sin x) / g (Real.cos x)

private theorem hasDerivAt_potential {Z : ℝ} (hZ : 0 < Z) (x : ℝ) :
    HasDerivAt (potential Z) (potentialSlope x) x := by
  rw [potential_eq hZ]
  have hg : g (Real.cos x) ≠ 0 := ne_of_gt (g_pos (Real.neg_one_le_cos x) (Real.cos_le_one x))
  have hlog := ((hasDerivAt_g (Real.cos x)).comp x (Real.hasDerivAt_cos x)).log hg
  exact ((hasDerivAt_gaussianTerm x).sub hlog).add_const _

private theorem hasDerivAt_potentialSlope (x : ℝ) :
    HasDerivAt potentialSlope (curvature (Real.cos x)) x := by
  have hg : g (Real.cos x) ≠ 0 := ne_of_gt (g_pos (Real.neg_one_le_cos x) (Real.cos_le_one x))
  have hcos := Real.hasDerivAt_cos x
  have hgDeriv := (hasDerivAt_g (Real.cos x)).comp x hcos
  have hgFirstDeriv := (hasDerivAt_g₁ (Real.cos x)).comp x hcos
  have h := ((hasDerivAt_id x).div_const 14).sub
    ((hgFirstDeriv.mul (Real.hasDerivAt_sin x).neg).div hgDeriv hg)
  convert h using 1
  · simp only [curvature, numerator, Function.comp_apply, id_eq, neg_mul, mul_neg]
    have hs : Real.sin x ^ 2 = 1 - Real.cos x ^ 2 := by
      linarith only [Real.sin_sq_add_cos_sq x]
    calc
      _ = 1 / 14 -
          (((Real.sin x ^ 2) * g₂ (Real.cos x) - Real.cos x * g₁ (Real.cos x)) *
            g (Real.cos x) - Real.sin x ^ 2 * (g₁ (Real.cos x)) ^ 2) /
              (g (Real.cos x)) ^ 2 := by rw [hs]
      _ = _ := by ring

private theorem deriv_deriv_potential {Z : ℝ} (hZ : 0 < Z) (x : ℝ) :
    deriv (deriv (potential Z)) x = curvature (Real.cos x) := by
  have hderiv : deriv (potential Z) = potentialSlope :=
    funext fun y => (hasDerivAt_potential hZ y).deriv
  rw [hderiv, (hasDerivAt_potentialSlope x).deriv]

/-- After extracting the factor `c + 1`, the remaining polynomial is positive. -/
private def curvatureQuotient (u : ℝ) : ℝ :=
  409010375532523904112 + 2821875093482502555 * u + 11005145951725716 * u ^ 2 -
    332754956286744 * u ^ 3 - 69223625136 * u ^ 4 + 19171056 * u ^ 5

private theorem curvatureQuotient_pos {u : ℝ} (hu₀ : 0 ≤ u) (hu₂ : u ≤ 2) :
    0 < curvatureQuotient u := by
  have h₃ : u ^ 3 ≤ (2 : ℝ) ^ 3 := by gcongr
  have h₄ : u ^ 4 ≤ (2 : ℝ) ^ 4 := by gcongr
  norm_num at h₃ h₄
  unfold curvatureQuotient
  linarith only [hu₀, sq_nonneg u, h₃, h₄, pow_nonneg hu₀ 5]

private theorem curvature_factor (c : ℝ) :
    1198191 * (g c) ^ 2 - 16800451 * numerator c =
      (c + 1) * curvatureQuotient (c + 1) := by
  unfold numerator g g₁ g₂ curvatureQuotient
  ring

private theorem curvature_lower_bound {c : ℝ} (hc₁ : -1 ≤ c) (hc₂ : c ≤ 1) :
    25777 / 235206314 ≤ curvature c := by
  have hc₀ : 0 ≤ c + 1 := by linarith only [hc₁]
  have hc₂' : c + 1 ≤ 2 := by linarith only [hc₂]
  have h := mul_nonneg hc₀ (curvatureQuotient_pos hc₀ hc₂').le
  rw [← curvature_factor] at h
  have hg : 0 < (g c) ^ 2 := pow_pos (g_pos hc₁ hc₂) 2
  have hq : numerator c / (g c) ^ 2 ≤ 1198191 / 16800451 :=
    (div_le_iff₀ hg).2 (by linarith only [h])
  unfold curvature
  linarith only [hq]

/-- The exact lower bound holds for every positive normalization. -/
theorem potential_second_derivative_lower_bound {Z : ℝ} (hZ : 0 < Z) (x : ℝ) :
    25777 / 235206314 ≤ deriv (deriv (potential Z)) x := by
  rw [deriv_deriv_potential hZ]
  exact curvature_lower_bound (Real.neg_one_le_cos x) (Real.cos_le_one x)

/-- The lower bound is attained wherever the cosine equals `-1`. -/
theorem potential_second_derivative_eq_of_cos_eq_neg_one {Z x : ℝ}
    (hZ : 0 < Z) (hx : Real.cos x = -1) :
    deriv (deriv (potential Z)) x = 25777 / 235206314 := by
  rw [deriv_deriv_potential hZ, hx]
  norm_num [curvature, numerator, g, g₁, g₂]

/-- The published density has the stated global minimum curvature. -/
theorem potential_second_derivative_isLeast :
    IsLeast (Set.range (deriv (deriv (potential normalization)))) (25777 / 235206314) := by
  refine ⟨⟨Real.pi, potential_second_derivative_eq_of_cos_eq_neg_one normalization_pos Real.cos_pi⟩, ?_⟩
  rintro _ ⟨x, rfl⟩
  exact potential_second_derivative_lower_bound normalization_pos x

/-- The published density has curvature strictly greater than `1/10000` everywhere. -/
theorem potential_second_derivative_gt (x : ℝ) :
    1 / 10000 < deriv (deriv (potential normalization)) x :=
  lt_of_lt_of_le (by norm_num) (potential_second_derivative_lower_bound normalization_pos x)

/-- The log of the witness is strictly concave on the whole real line. -/
theorem density_strictly_logConcave :
    StrictConcaveOn ℝ Set.univ (fun x => Real.log (density normalization x)) := by
  have h : StrictConvexOn ℝ Set.univ (potential normalization) := by
    apply strictConvexOn_univ_of_deriv2_pos
    · exact continuous_iff_continuousAt.mpr fun x =>
        (hasDerivAt_potential normalization_pos x).continuousAt
    · intro x
      change 0 < deriv (deriv (potential normalization)) x
      exact lt_trans (by norm_num : (0 : ℝ) < 1 / 10000) (potential_second_derivative_gt x)
  have hneg : -potential normalization = fun x => Real.log (density normalization x) := by
    funext x
    simp [potential]
  simpa only [hneg] using h.neg

#print axioms density_strictly_logConcave
#print axioms potential_second_derivative_isLeast
#print axioms potential_second_derivative_gt

end

end GCM.Witness16
