import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived entropy sign certificate at order 8. -/
theorem sign8_verified :
    (check (include_str "../../../certs/exact_sos_m8.json") 8 false).isOk = true := by
  native_decide

end Certificates.SOS
