import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived entropy sign certificate at order 9. -/
theorem sign9_verified :
    (check (include_str "../../../certs/exact_quotient_m9.json") 9 false).isOk = true := by
  native_decide

end Certificates.SOS
