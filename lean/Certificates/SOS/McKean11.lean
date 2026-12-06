import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived McKean certificate at order 11. -/
theorem mcKean11_verified :
    (check (include_str "../../../certs/exact_mckean_quotient_m11.json") 11 true).isOk = true := by
  native_decide

end Certificates.SOS
