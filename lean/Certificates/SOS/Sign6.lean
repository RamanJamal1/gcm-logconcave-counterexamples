import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived entropy sign certificate at order 6. -/
theorem sign6_verified :
    (check (include_str "../../../certs/exact_sos_m6.json") 6 false).isOk = true := by
  native_decide

end Certificates.SOS
