import Certificates.SOS.Check

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived McKean certificate at order 7. -/
theorem mcKean7_verified :
    (check (include_str "../../../certs/exact_mckean_m7.json") 7 true).isOk = true := by
  native_decide

end Certificates.SOS
