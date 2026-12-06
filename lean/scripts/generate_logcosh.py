"""Generate Lean data and proofs for the published logcosh Bernstein tables."""

import argparse
from collections import defaultdict
from fractions import Fraction
import json
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
SOURCE = REPO / "certs" / "logcosh_family_coefficients.json"
OUTPUT = REPO / "lean" / "Certificates" / "LogCosh" / "Certificate.lean"


def rat(text):
    value = Fraction(text)
    if value.denominator == 1:
        return str(value.numerator)
    return f"({value.numerator} / {value.denominator})"


def render(rows):
    out = [
        "import Certificates.LogCosh.Bernstein",
        "",
        "/-!",
        "Generated from `certs/logcosh_family_coefficients.json` by",
        "`lean/scripts/generate_logcosh.py`.",
        "-/",
        "",
        "namespace Gcm.LogCosh",
        "",
        "set_option maxRecDepth 10000",
        "set_option maxHeartbeats 0",
        "",
    ]
    if [row["order"] for row in rows] != list(range(2, 18)):
        raise ValueError("expected a record for every order from 2 to 17")
    for row in rows:
        m = row["order"]
        by_alpha = defaultdict(dict)
        for (alpha, s), q in row["polynomial_terms"]:
            if s in by_alpha[alpha]:
                raise ValueError(f"duplicate coefficient at order {m}: {(alpha, s)}")
            by_alpha[alpha][s] = q

        out.append(f"def order{m} : List Row := [")
        entries = []
        for b in row["bernstein_by_alpha_power"]:
            a, d, coeffs = b["alpha_power"], b["degree"], b["coefficients"]
            if len(coeffs) != d + 1:
                raise ValueError(f"incorrect Bernstein degree at order {m}, power {a}")
            power_coeffs = by_alpha.pop(a)
            if not all(0 <= k <= d for k in power_coeffs):
                raise ValueError(f"incorrect power-basis degree at order {m}, power {a}")
            power = ", ".join(rat(power_coeffs.get(k, "0")) for k in range(d + 1))
            bernstein = ", ".join(f"({k}, {rat(q)})" for k, q in enumerate(coeffs))
            entries.append(f"  ⟨{a}, {d},\n    [{power}],\n    [{bernstein}]⟩")
        if by_alpha:
            raise ValueError(f"power-basis coefficient without a Bernstein row at order {m}")

        out.extend([
            ",\n".join(entries),
            "]",
            "",
            f"theorem order{m}_valid : order{m}.all Row.valid = true := by",
            "  decide +kernel",
            "",
            f"theorem order{m}_endpoint : order{m}.any Row.positiveEndpoint = true := by",
            "  decide +kernel",
            "",
            f"theorem order{m}_pos (a b : ℝ) (ha : 0 < a) (hb : |b| < a) :",
            f"    0 < normalized {m} order{m} a b :=",
            f"  normalized_pos {m} order{m} a b ha hb order{m}_valid order{m}_endpoint",
            "",
        ])
    out.extend(["end Gcm.LogCosh", ""])
    return "\n".join(out)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="check the existing Lean data")
    args = parser.parse_args()
    rows = json.loads(SOURCE.read_text(encoding="utf-8"))["records"]
    contents = render(rows)
    if args.check:
        if OUTPUT.read_text(encoding="utf-8") != contents:
            parser.exit(1, f"{OUTPUT} does not match {SOURCE}\n")
    else:
        OUTPUT.write_text(contents, encoding="utf-8", newline="\n")


if __name__ == "__main__":
    main()
