import Certificates.SOS.Interval

namespace Certificates.SOS

set_option maxHeartbeats 0 in
/-- Verifies the archived entropy sign certificate at order 13. -/
theorem sign13_verified :
    (check (include_str "../../../certs/exact_quotient_m13.json") 13 false
      positiveIntervalPivots).isOk = true := by
  native_decide

end Certificates.SOS
