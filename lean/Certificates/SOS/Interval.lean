import Certificates.SOS.Check

namespace Certificates.SOS

/-- Closed interval with endpoints in units of `1 / scale`. The scaled
endpoints are rounded outward after every operation in the Schur elimination. -/
private structure Interval where
  lower : Int
  upper : Int
deriving Inhabited

private def scale : Int := 10 ^ 80

private def ceilDiv (n d : Int) : Int := -((-n) / d)

private def enclose (q : ℚ) : Interval :=
  let numerator := q.num * scale
  ⟨numerator / q.den, ceilDiv numerator q.den⟩

private def subtract (x y : Interval) : Interval :=
  ⟨x.lower - y.upper, x.upper - y.lower⟩

private def multiply (x y : Interval) : Interval :=
  let ll := x.lower * y.lower
  let lu := x.lower * y.upper
  let ul := x.upper * y.lower
  let uu := x.upper * y.upper
  ⟨min (min ll lu) (min ul uu) / scale, ceilDiv (max (max ll lu) (max ul uu)) scale⟩

/-- Requires a strictly positive lower endpoint. -/
private def reciprocal (x : Interval) : Interval :=
  ⟨scale ^ 2 / x.upper, ceilDiv (scale ^ 2) x.lower⟩

/-- An outward-rounded fixed-point replay of the Schur pivots. Every accepted
pivot has a strictly positive lower endpoint. -/
def positiveIntervalPivots (matrix : Matrix) : Bool := Id.run do
  let mut a := matrix.map (·.map enclose)
  for k in [:a.size] do
    let pivot := (a[k]!)[k]!
    if pivot.lower ≤ 0 then return false
    let inv := reciprocal pivot
    let pivotRow := a[k]!
    for i in [k + 1:a.size] do
      let factor := multiply pivotRow[i]! inv
      let mut row := a[i]!
      for j in [i:a.size] do
        row := row.set! j (subtract row[j]! (multiply factor pivotRow[j]!))
      a := a.set! i row
  return true

end Certificates.SOS
