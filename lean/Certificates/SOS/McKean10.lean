import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived McKean certificate at order 10. -/
theorem mcKean10_verified :
    (check (include_str "../../../certs/exact_mckean_quotient_m10.json") 10 true).isOk = true := by
  native_decide

end Certificates.SOS
