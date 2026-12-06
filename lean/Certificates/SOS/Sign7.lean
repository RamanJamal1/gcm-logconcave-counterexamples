import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived entropy sign certificate at order 7. -/
theorem sign7_verified :
    (check (include_str "../../../certs/exact_sos_m7.json") 7 false).isOk = true := by
  native_decide

end Certificates.SOS
