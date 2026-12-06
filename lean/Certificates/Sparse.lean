import Mathlib.Data.Rat.Defs
import Mathlib.Data.Nat.Choose.Basic
import Std.Data.HashMap

namespace Certificates.Sparse

/-- A jet monomial records a sorted list of indices, with multiplicities. -/
abbrev Monomial := List Nat
abbrev Polynomial := Std.HashMap Monomial ℚ

def addTerm (p : Polynomial) (key : Monomial) (coefficient : ℚ) : Polynomial :=
  let total := p.getD key 0 + coefficient
  if total == 0 then p.erase key else p.insert key total

def appendScaled (p q : Polynomial) (scale : ℚ) : Polynomial :=
  q.fold (fun acc key coefficient => addTerm acc key (scale * coefficient)) p

def equal (p q : Polynomial) : Bool :=
  p.size == q.size && p.fold (fun ok key coefficient => ok && q.getD key 0 == coefficient) true

/-- Each list entry chooses one occurrence of a factor and returns the other factors.
Repeated factors therefore produce the multiplicity in a formal derivative. -/
def pickFactors : Monomial → List (Nat × Monomial)
  | [] => []
  | i :: rest => (i, rest) :: (pickFactors rest).map (fun (j, remainder) => (j, i :: remainder))

def integrationByParts (key : Monomial) : Polynomial := Id.run do
  let mut result : Polynomial := ({} : Polynomial).insert (1 :: key) 1
  for (i, rest) in pickFactors key do
    result := addTerm result (((i + 1) :: rest).mergeSort) 1
  return result

/-- The integrated heat recurrence on jet polynomials. The second-derivative
term chooses two distinct occurrences of jet factors, in both orders. -/
def heatStep (p : Polynomial) : Polynomial :=
  p.fold (fun acc key coefficient => Id.run do
    let mut result := acc
    for (i, rest) in pickFactors key do
      for (j, remainder) in pickFactors rest do
        result := addTerm result (((i + 1) :: (j + 1) :: remainder).mergeSort) (-coefficient / 2)
      for k in [1:i] do
        result := addTerm result (((k + 1) :: (i - k + 1) :: rest).mergeSort)
          (coefficient * (Nat.choose i k : ℚ) / 2)
    return result) {}

/-- Signed entropy jet polynomial from order 2 and the integrated heat recurrence. -/
def entropyPolynomial (order : Nat) : Polynomial :=
  let initial := ({} : Polynomial).insert [2, 2] (1 / 2)
  let unsigned := (List.range (order - 2)).foldl (fun acc _ => heatStep acc) initial
  if order % 2 == 0 then unsigned else appendScaled {} unsigned (-1)

end Certificates.Sparse
