import Certificates.WitnessData
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Tactic

/-! The order-16 quadrature arithmetic over the reals.

The hypotheses are the local integral enclosures, the two-sided tail bound,
and the normalizer enclosure. The two methods give separate inputs. The
analytic identification of each expression with the entropy derivative and
the production of the Arb enclosures are external to these theorems.
-/

namespace Certificates.Witness

noncomputable def scaled (n : Int) : ℝ := (n : ℝ) / (scale : ℝ)

def PiecesEnclosed : List (Int × Int) → List ℝ → Prop
  | [], [] => True
  | (lo, hi) :: boxes, x :: values =>
      scaled lo ≤ x ∧ x ≤ scaled hi ∧ PiecesEnclosed boxes values
  | _, _ => False

theorem sum_le_upper {boxes : List (Int × Int)} {values : List ℝ}
    (h : PiecesEnclosed boxes values) : values.sum ≤ scaled (upperSum boxes) := by
  induction boxes generalizing values with
  | nil =>
    cases values with
    | nil => simp [scaled, upperSum]
    | cons _ _ => exact False.elim h
  | cons box boxes ih =>
    cases values with
    | nil => exact False.elim h
    | cons x values =>
      obtain ⟨_, hx, hvalues⟩ := h
      have hsum := ih hvalues
      simpa [scaled, upperSum, add_div] using add_le_add hx hsum

theorem lt_neg_three_quarters_of_check {data : Data} {values : List ℝ} {tail z : ℝ}
    (hcheck : StrongNegativityCheck data)
    (hpieces : PiecesEnclosed data.pieces values)
    (htail : tail ≤ scaled data.tailUpper)
    (hzlo : scaled data.normalizerLower ≤ z)
    (hzhi : z ≤ scaled data.normalizerUpper) :
    (2 * values.sum + tail) / z < -(3 : ℝ) / 4 := by
  obtain ⟨_, _, hpos, harithmetic⟩ := hcheck
  have hscale : (0 : ℝ) < (scale : ℝ) := by norm_num [scale]
  have hnormalizer : (0 : ℝ) < (data.normalizerLower : ℝ) := by exact_mod_cast hpos
  have hz : 0 < z := lt_of_lt_of_le (div_pos hnormalizer hscale) hzlo
  have hsum := sum_le_upper hpieces
  have hint : (4 : ℝ) * (2 * (upperSum data.pieces : ℝ) + data.tailUpper) +
      3 * data.normalizerUpper < 0 := by exact_mod_cast harithmetic
  have hscaled : 4 * (2 * scaled (upperSum data.pieces) + scaled data.tailUpper) +
      3 * scaled data.normalizerUpper < 0 := by
    simpa [scaled, add_div, mul_div_assoc] using div_neg_of_neg_of_pos hint hscale
  apply (div_lt_iff₀ hz).2
  linarith

private noncomputable def quarterIntegral (f : ℝ → ℝ) (i : ℕ) : ℝ :=
  intervalIntegral f ((i : ℝ) / 4) (((i + 1 : ℕ) : ℝ) / 4) MeasureTheory.volume

/-- The 480 successive quarter-interval integrals from zero through 120. -/
noncomputable def quarterIntegrals (f : ℝ → ℝ) : List ℝ :=
  (List.range 480).map (quarterIntegral f)

theorem sum_quarterIntegrals {f : ℝ → ℝ}
    (hf : IntervalIntegrable f MeasureTheory.volume 0 120) :
    (quarterIntegrals f).sum = intervalIntegral f 0 120 MeasureTheory.volume := by
  have hsum (n : ℕ) : ((List.range n).map (quarterIntegral f)).sum =
      (Finset.range n).sum (quarterIntegral f) := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [List.range_succ, List.map_append, List.sum_append, Finset.sum_range_succ, ih]
      simp
  unfold quarterIntegrals
  rw [hsum]
  have hpieces (i : ℕ) (hi : i < 480) :
      IntervalIntegrable f MeasureTheory.volume ((i : ℝ) / 4) (((i + 1 : ℕ) : ℝ) / 4) := by
    have hstep : (i : ℝ) ≤ (i + 1 : ℕ) := by exact_mod_cast Nat.le_succ i
    have hi' : ((i + 1 : ℕ) : ℝ) ≤ 480 := by exact_mod_cast Nat.succ_le_of_lt hi
    apply hf.mono_set
    rw [Set.uIcc_of_le (div_le_div_of_nonneg_right hstep (by norm_num)),
      Set.uIcc_of_le (by norm_num : (0 : ℝ) ≤ 120)]
    exact Set.Icc_subset_Icc (by positivity) (by linarith)
  have h := intervalIntegral.sum_integral_adjacent_intervals (n := 480)
    (a := fun i : ℕ => (i : ℝ) / 4) hpieces
  simpa [quarterIntegral, show (480 : ℝ) / 4 = 120 by norm_num] using h

theorem spatial_order16_lt_neg_three_quarters {f : ℝ → ℝ} {tail z : ℝ}
    (hf : IntervalIntegrable f MeasureTheory.volume 0 120)
    (hpieces : PiecesEnclosed spatialOrder16.pieces (quarterIntegrals f))
    (htail : tail ≤ scaled spatialOrder16.tailUpper)
    (hzlo : scaled spatialOrder16.normalizerLower ≤ z)
    (hzhi : z ≤ scaled spatialOrder16.normalizerUpper) :
    (2 * intervalIntegral f 0 120 MeasureTheory.volume + tail) / z < -(3 : ℝ) / 4 := by
  rw [← sum_quarterIntegrals hf]
  exact lt_neg_three_quarters_of_check spatialOrder16_valid hpieces htail hzlo hzhi

theorem direct_order16_lt_neg_three_quarters {f : ℝ → ℝ} {tail z : ℝ}
    (hf : IntervalIntegrable f MeasureTheory.volume 0 120)
    (hpieces : PiecesEnclosed directOrder16.pieces (quarterIntegrals f))
    (htail : tail ≤ scaled directOrder16.tailUpper)
    (hzlo : scaled directOrder16.normalizerLower ≤ z)
    (hzhi : z ≤ scaled directOrder16.normalizerUpper) :
    (2 * intervalIntegral f 0 120 MeasureTheory.volume + tail) / z < -(3 : ℝ) / 4 := by
  rw [← sum_quarterIntegrals hf]
  exact lt_neg_three_quarters_of_check directOrder16_valid hpieces htail hzlo hzhi

end Certificates.Witness
