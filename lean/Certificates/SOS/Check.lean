import Certificates.SOS.Schur
import Certificates.Sparse
import Lean.Data.Json

namespace Certificates.SOS

open Certificates.Sparse
open Lean (Json)

private def require (condition : Bool) (message : String) : Except String Unit :=
  if condition then pure () else throw message

private def requireSome (value : Option α) (message : String) : Except String α :=
  match value with
  | some result => pure result
  | none => throw message

private def parseRat (text : String) : Except String ℚ := do
  match text.splitOn "/" with
  | [numerator] =>
    let n ← requireSome numerator.toInt? ("invalid integer: " ++ text)
    return (n : ℚ)
  | [numerator, denominator] =>
    let n ← requireSome numerator.toInt? ("invalid numerator: " ++ text)
    let d ← requireSome denominator.toNat? ("invalid denominator: " ++ text)
    require (d > 0) ("zero denominator: " ++ text)
    return (n : ℚ) / (d : ℚ)
  | _ => throw ("invalid rational: " ++ text)

private def parseFactor (text : String) : Except String Monomial := do
  let (name, power) ← match text.splitOn "^" with
    | [name] => pure (name, 1)
    | [name, power] => pure (name, ← requireSome power.toNat? ("invalid power: " ++ text))
    | _ => throw ("invalid factor: " ++ text)
  require (name.startsWith "u") ("invalid variable: " ++ name)
  let index ← requireSome (name.drop 1).toNat? ("invalid jet index: " ++ name)
  require (index > 0 && index ≤ 32 && power > 0 && power ≤ 32) ("jet factor out of range: " ++ text)
  return List.replicate power index

private def parseTerm (text : String) : Except String (Monomial × ℚ) := do
  let factors := (text.replace "**" "^").splitOn "*"
  let (coefficient, jets) ← match factors with
    | [] => throw "missing term"
    | first :: rest =>
      if first.startsWith "u" then pure (1, first :: rest)
      else pure (← parseRat first, rest)
  let keys ← jets.mapM parseFactor
  return (keys.flatten.mergeSort, coefficient)

private def parsePolynomial (text : String) : Except String Polynomial := do
  let terms ← (text.splitOn " + ").mapM parseTerm
  return terms.foldl (fun acc (key, coefficient) => addTerm acc key coefficient) {}

private def parseMonomial (text : String) : Except String Monomial := do
  let (key, coefficient) ← parseTerm text
  require (coefficient == 1) ("nonmonic basis entry: " ++ text)
  return key

abbrev Matrix := Array (Array ℚ)

private def squareSymmetric (a : Matrix) : Bool :=
  a.size > 0 && a.all (fun row => row.size == a.size) &&
    (List.range a.size).all (fun i => (List.range i).all (fun j => (a[i]!)[j]! == (a[j]!)[i]!))

/-- The square rational matrix presented to the recursive pivot checker. -/
def matrixEntry (matrix : Matrix) (i j : Fin matrix.size) : ℚ :=
  (matrix[i.val]!)[j.val]!

/-- Positive pivots of the exact successive Schur complements. -/
def positivePivots (matrix : Matrix) : Bool :=
  Schur.checkPivots matrix.size (matrixEntry matrix)

/-- If the exact pivot check accepts a symmetric matrix, its real quadratic
form is strictly positive on every nonzero vector. -/
theorem positivePivots_sound (matrix : Matrix) (h : positivePivots matrix = true)
    (symm : ∀ i j, matrixEntry matrix i j = matrixEntry matrix j i)
    (x : Fin matrix.size → ℝ) (hx : x ≠ 0) :
    0 < Schur.quadratic (fun i j => (matrixEntry matrix i j : ℝ)) x :=
  Schur.checkPivots_sound matrix.size (matrixEntry matrix) symm h x hx

private def gramPolynomial (out : Polynomial) (basis : Array Monomial)
    (a : Matrix) (weighted : Bool) : Polynomial := Id.run do
  let mut result := out
  for i in [:basis.size] do
    for j in [i:basis.size] do
      let key := basis[i]! ++ basis[j]!
      let coefficient := (a[i]!)[j]! * (if i == j then 1 else 2)
      result := if weighted then addTerm result ((2 :: key).mergeSort) (-coefficient)
        else addTerm result (key.mergeSort) coefficient
  return result

private def stringArray (certificate : Json) (field : String) : Except String (Array String) := do
  let entries ← (← certificate.getObjVal? field).getArr?
  entries.mapM Json.getStr?

private def checkIBP (polynomial : Polynomial) (weight : Nat) : Except String Monomial := do
  -- u₁ multiplied by the generator is the unique term of maximal ordinary degree.
  let (key, coefficient) := polynomial.fold
    (fun (longest, value) key coefficient =>
      if longest.length < key.length then (key, coefficient) else (longest, value))
    (([] : Monomial), (0 : ℚ))
  let 1 :: generator := key | throw "missing u₁ term in IBP identity"
  require (coefficient == 1 && generator.sum == weight &&
    equal polynomial (integrationByParts generator)) "invalid IBP identity"
  return generator

private def checkSubtraction (certificate : Json) (order : Nat) (sharp : Bool)
    (target : Polynomial) : Except String Polynomial := do
  if sharp then
    let subtraction ← parsePolynomial (← (← certificate.getObjVal? "target_subtraction").getStr?)
    let sign : ℚ := if order % 2 == 0 then 1 else -1
    let expected := ({} : Polynomial).insert (List.replicate order 2)
      (sign * (Nat.factorial (order - 1) : ℚ) / 2)
    require (equal subtraction expected) "incorrect sharp subtraction"
    return appendScaled target expected (-1)
  require (certificate.getObjValD "target_subtraction" == Json.null) "unexpected subtraction"
  return target

/-- Replay the published rational certificate, using no computed output from the Python verifier.
The target is derived from the heat recurrence. Each listed IBP polynomial is
reconstructed from its generator and both Gram blocks are checked independently. -/
def check (text : String) (order : Nat) (sharp : Bool) (pivots := positivePivots) :
    Except String Unit := do
  let certificate ← Json.parse text
  require ((← (← certificate.getObjVal? "order").getNat?) == order) "wrong order"
  let bases ← (← certificate.getObjVal? "bases").getArr?
  let matrices ← (← certificate.getObjVal? "gram_matrices").getArr?
  require (bases.size == 2 && matrices.size == 2) "expected two Gram blocks"
  let mut out : Polynomial := {}
  for index in [:2] do
    let basis ← (← bases[index]!.getArr?).mapM fun entry => do
      parseMonomial (← entry.getStr?)
    let matrix ← (← matrices[index]!.getArr?).mapM fun row => do
      (← row.getArr?).mapM fun entry => do
        parseRat (← entry.getStr?)
    require (basis.size == matrix.size && squareSymmetric matrix) "invalid Gram dimensions or symmetry"
    require (pivots matrix) ("Gram block has unverified positive pivots: " ++ toString index)
    out := gramPolynomial out basis matrix (index == 1)
  let identities ← stringArray certificate "ibp_polynomials"
  let multipliers ← stringArray certificate "ibp_multipliers"
  require (identities.size == multipliers.size) "IBP list lengths differ"
  let listed := certificate.getObjVal? "ibp_generators"
  let provided ← match listed with
    | .ok _ => (stringArray certificate "ibp_generators").map some
    | .error _ => pure none
  if let some generators := provided then
    require (generators.size == identities.size) "IBP generator list length differs"
  let mut seen : Std.HashMap Monomial Unit := {}
  for index in [:identities.size] do
    let polynomial ← parsePolynomial identities[index]!
    let key ← checkIBP polynomial (2 * order - 1)
    require (!seen.contains key) "duplicate IBP generator"
    seen := seen.insert key ()
    if let some generators := provided then
      require (key == (← parseMonomial generators[index]!)) "mismatched IBP generator"
    else
      require (key.all (· < order)) "IBP generator outside the ordinary certificate basis"
    let coefficient ← parseRat multipliers[index]!
    out := appendScaled out polynomial (-coefficient)
  let target ← checkSubtraction certificate order sharp (entropyPolynomial order)
  require (equal out target) "rational polynomial identity failed"

end Certificates.SOS
