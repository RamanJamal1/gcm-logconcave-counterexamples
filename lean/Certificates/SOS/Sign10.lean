import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived entropy sign certificate at order 10. -/
theorem sign10_verified :
    (check (include_str "../../../certs/exact_quotient_m10.json") 10 false).isOk = true := by
  native_decide

end Certificates.SOS
