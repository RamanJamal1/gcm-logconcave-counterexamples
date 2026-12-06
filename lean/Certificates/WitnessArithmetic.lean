import Std

/-! Integer arithmetic for the order-16 interval certificate.

Each integer endpoint is in units of `10⁻²⁴`. The two certificates integrate
over the positive half-line and use the evenness of the integrand to double the
sum. The spatial-tail bound is already two-sided and is added only once.
-/

namespace Certificates.Witness

def scale : Int := 10 ^ 24

structure Data where
  pieces : List (Int × Int)
  tailUpper : Int
  normalizerLower : Int
  normalizerUpper : Int

def upperSum (pieces : List (Int × Int)) : Int := (pieces.map Prod.snd).sum

def StrongNegativityCheck (data : Data) : Prop :=
  data.pieces.length = 480 ∧
    0 ≤ data.tailUpper ∧
    0 < data.normalizerLower ∧
    4 * (2 * upperSum data.pieces + data.tailUpper) + 3 * data.normalizerUpper < 0

instance (data : Data) : Decidable (StrongNegativityCheck data) :=
  inferInstanceAs (Decidable (_ ∧ _ ∧ _ ∧ _))

end Certificates.Witness
