import Std

/-! Exact decimal endpoint checks for the updated Zou family Arb data.

The fourth-power comparisons verify that each recorded parameter interval
contains the positive root of `a^4 = 2^(-m)`. The sign comparisons verify
which side of zero each derivative interval lies on. These comparisons do
not reproduce the Arb Fourier sums or their omitted-term bounds.
-/

namespace Certificates.Zou

structure DecimalBall where
  center : Int
  radius : Nat
  digits : Nat

def DecimalBall.lower (ball : DecimalBall) : Int := ball.center - ball.radius

def DecimalBall.upper (ball : DecimalBall) : Int := ball.center + ball.radius

def DecimalBall.denominator (ball : DecimalBall) : Int := 10 ^ ball.digits

structure ThresholdRow where
  order : Nat
  parameter : DecimalBall
  derivative : DecimalBall

def ThresholdRow.amplitudeChecked (row : ThresholdRow) : Bool :=
  decide (0 ≤ row.parameter.lower ∧
    row.parameter.lower ^ 4 * (2 : Int) ^ row.order ≤ row.parameter.denominator ^ 4 ∧
    row.parameter.denominator ^ 4 ≤ row.parameter.upper ^ 4 * (2 : Int) ^ row.order)

def ThresholdRow.signChecked (row : ThresholdRow) : Bool :=
  if row.order < 33 then decide (0 < row.derivative.lower)
  else decide (row.derivative.upper < 0)

def ThresholdRow.checked (row : ThresholdRow) : Bool := row.amplitudeChecked && row.signChecked

end Certificates.Zou
