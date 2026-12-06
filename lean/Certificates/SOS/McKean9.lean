import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived McKean certificate at order 9. -/
theorem mcKean9_verified :
    (check (include_str "../../../certs/exact_mckean_quotient_m9.json") 9 true).isOk = true := by
  native_decide

end Certificates.SOS
