import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived entropy sign certificate at order 11. -/
theorem sign11_verified :
    (check (include_str "../../../certs/exact_quotient_m11.json") 11 false).isOk = true := by
  native_decide

end Certificates.SOS
