import Certificates.LogCosh.Certificate
import Certificates.Sparse

/-!
Exact finite calculation for the paper's tilted hyperbolic-secant family.
This module computes with rational bivariate polynomials. It uses the
moment recursion written in the paper and works after the substitution
`β² = α²(1 - s)`. The same sparse representation is used for the score
substitution, whose second variable represents `T = tanh x`.
-/

namespace Gcm.LogCosh

abbrev Exponents := Nat × Nat
abbrev CoefficientTable := List (Exponents × Rat)
abbrev Poly := Std.HashMap Exponents Rat

private def addTerm (p : Poly) (e : Exponents) (c : Rat) : Poly :=
  let sum := p.getD e 0 + c
  if sum == 0 then p.erase e else p.insert e sum

private def one : Poly := ({} : Poly).insert (0, 0) 1

private def add (p q : Poly) : Poly :=
  q.fold (fun acc e c => addTerm acc e c) p

private def shiftScale (p : Poly) (i j : Nat) (c : Rat) : Poly :=
  p.fold (fun acc (a, t) v => addTerm acc (a + i, t + j) (c * v)) {}

private def product (p q : Poly) : Poly :=
  p.fold (fun acc (a, t) c =>
    q.fold (fun acc (i, j) d => addTerm acc (a + i, t + j) (c * d)) acc) {}

/-- Multiply by a linear factor `α + k`. -/
private def mulAlphaPlus (p : Poly) (k : Nat) : Poly :=
  add (shiftScale p 1 0 1) (shiftScale p 0 0 (k : Rat))

/-- Differentiate a score polynomial via `(1 - T²) d/dT`. -/
private def nextScore (p : Poly) : Poly :=
  p.fold (fun acc (a, t) c =>
    if t == 0 then acc
    else
      let d := c * (t : Rat)
      addTerm (addTerm acc (a, t - 1) d) (a, t + 1) (-d)) {}

/-- Jets starting at order 2 have the form `α p_j(T)`, starting from
`p_2(T) = -(1-T²)`. Array indices 0 and 1 are unused. -/
private def scoreJets (n : Nat) : Array Poly := Id.run do
  let mut p : Poly := ({} : Poly).insert (0, 1) (-1)
  let mut jets : Array Poly := #[{}, {}]
  for _ in [2:n+1] do
    p := nextScore p
    jets := jets.push (shiftScale p 1 0 1)
  return jets

/-- Substitute `u_j = α p_j(T)` into the signed entropy polynomial.
The monomials are encoded by their lists of jet indices, with repetitions.
Return none if a monomial uses an index outside the score recursion. -/
private def substituteScores (n : Nat) (terms : List (List Nat × Rat)) : Option Poly := do
  let jets := scoreJets n
  let mut result : Poly := {}
  for (indices, c) in terms do
    let mut p := ({} : Poly).insert (0, 0) c
    for j in indices do
      if j < 2 then
        return ← none
      let some q := jets[j]? | return ← none
      p := product p q
    result := add result p
  return result

/-- With `R_k = (α)_k E(T^k)`, the moment recursion becomes
`R_{k+1} = β R_k + k(α+k-1) R_{k-1}`.
Factor one β out of odd moments. Multiplication by β contributes β²
precisely when going from an odd to an even index. -/
private def clearedMoments (n : Nat) : Array Poly := Id.run do
  let mut moments := #[one, one]
  for k in [1:n] do
    let prev := moments[k]!
    let betaTerm := if k % 2 == 0 then prev
      else add (shiftScale prev 2 0 1) (shiftScale prev 2 1 (-1))
    let recurrenceTerm := shiftScale (mulAlphaPlus moments[k - 1]! (k - 1)) 0 0 (k : Rat)
    moments := moments.push (add betaTerm recurrenceTerm)
  return moments

/-- Raise the denominator of each moment from `(α)_k` to `(α)_n`. -/
private def commonDenominatorMoments (n : Nat) : Array Poly := Id.run do
  let mut moments := clearedMoments n
  let mut tail := one
  for j in [:n+1] do
    let k := n - j
    moments := moments.set! k (product moments[k]! tail)
    tail := mulAlphaPlus tail (k - 1)
  return moments

def sortTerms (terms : CoefficientTable) : CoefficientTable :=
  terms.mergeSort (fun ((a, k), _) ((b, j), _) =>
    decide (a < b ∨ (a = b ∧ k ≤ j)))

/-- Recompute the power-basis terms of the cleared signed entropy numerator.
Odd powers of T are rejected, so the stripped β factors of the odd moments
cannot enter the result. -/
def recomputedNumerator (order : Nat) (terms : List (List Nat × Rat)) :
    Option CoefficientTable := do
  let scores ← substituteScores order terms
  let moments := commonDenominatorMoments (2 * order)
  let mut result : Poly := {}
  for ((i, k), c) in scores.toList do
    if k % 2 != 0 then
      return ← none
    let some moment := moments[k]? | return ← none
    result := add result (shiftScale moment i 0 c)
  return sortTerms result.toList

/-- The power-basis terms already checked by the Bernstein certificate. -/
def recordedTerms (rows : List Row) : CoefficientTable :=
  sortTerms (rows.flatMap fun row =>
    row.power.zipIdx.filterMap fun (c, k) =>
      if c == 0 then none else some ((row.alphaPower, k), c))

/-- Extract the signed entropy recurrence from the shared sparse calculation. -/
def fromEntropyRecurrence (order : Nat) : Option CoefficientTable :=
  recomputedNumerator order (Certificates.Sparse.entropyPolynomial order).toList

set_option maxRecDepth 10000
set_option maxHeartbeats 0

theorem order2_moment_identity :
    fromEntropyRecurrence 2 = some (recordedTerms order2) := by
  native_decide

theorem order3_moment_identity :
    fromEntropyRecurrence 3 = some (recordedTerms order3) := by
  native_decide

theorem order4_moment_identity :
    fromEntropyRecurrence 4 = some (recordedTerms order4) := by
  native_decide

theorem order5_moment_identity :
    fromEntropyRecurrence 5 = some (recordedTerms order5) := by
  native_decide

theorem order6_moment_identity :
    fromEntropyRecurrence 6 = some (recordedTerms order6) := by
  native_decide

theorem order7_moment_identity :
    fromEntropyRecurrence 7 = some (recordedTerms order7) := by
  native_decide

theorem order8_moment_identity :
    fromEntropyRecurrence 8 = some (recordedTerms order8) := by
  native_decide

theorem order9_moment_identity :
    fromEntropyRecurrence 9 = some (recordedTerms order9) := by
  native_decide

theorem order10_moment_identity :
    fromEntropyRecurrence 10 = some (recordedTerms order10) := by
  native_decide

theorem order11_moment_identity :
    fromEntropyRecurrence 11 = some (recordedTerms order11) := by
  native_decide

theorem order12_moment_identity :
    fromEntropyRecurrence 12 = some (recordedTerms order12) := by
  native_decide

theorem order13_moment_identity :
    fromEntropyRecurrence 13 = some (recordedTerms order13) := by
  native_decide

theorem order14_moment_identity :
    fromEntropyRecurrence 14 = some (recordedTerms order14) := by
  native_decide

theorem order15_moment_identity :
    fromEntropyRecurrence 15 = some (recordedTerms order15) := by
  native_decide

theorem order16_moment_identity :
    fromEntropyRecurrence 16 = some (recordedTerms order16) := by
  native_decide

theorem order17_moment_identity :
    fromEntropyRecurrence 17 = some (recordedTerms order17) := by
  native_decide

end Gcm.LogCosh
