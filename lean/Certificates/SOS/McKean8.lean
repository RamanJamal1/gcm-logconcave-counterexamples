import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived McKean certificate at order 8. -/
theorem mcKean8_verified :
    (check (include_str "../../../certs/exact_mckean_m8.json") 8 true).isOk = true := by
  native_decide

end Certificates.SOS
