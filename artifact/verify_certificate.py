"""Exact integer verifier for the rational table in manuscript.tex.

Only Python's standard library is needed. Validation remains enabled under -O.
The analytic link to the online algorithm is proved in the manuscript.
"""
import argparse
import hashlib
import json
from fractions import Fraction
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def verify(path):
    encoded = Path(path).read_bytes()
    data = json.loads(encoded)
    D = data["denominator"]
    a = data["numerators"]
    require(type(a) is list and len(a) >= 2, "invalid table")
    n = len(a) - 1
    require(type(D) is int and D > 0 and D % n == 0, "invalid denominator")
    require(all(type(row) is list and len(row) == n + 1 for row in a),
            "invalid dimensions")
    require(all(type(v) is int and 0 <= v <= D for row in a for v in row),
            "invalid entry")
    require(all(row[0] == 0 and row[n] == D for row in a), "endpoint failure")
    row_min = None
    diagonal_min = None
    for i in range(n + 1):
        for j in range(n):
            difference = a[i][j + 1] - a[i][j]
            require(0 < difference and n * difference <= 4 * D,
                    f"row failure at {(i, j)}")
            require(n * (a[j + 1][i] - a[j][i]) <= 4 * D,
                    f"first-coordinate failure at {(j, i)}")
            row_min = difference if row_min is None else min(row_min, difference)
    for i in range(n):
        differences = (a[i][i + 1] + a[i + 1][i] - 2 * a[i][i],
                       2 * a[i + 1][i + 1] - a[i][i + 1] - a[i + 1][i])
        require(min(differences) > 0, f"diagonal failure at {i}")
        diagonal_min = (min(differences) if diagonal_min is None
                        else min(diagonal_min, *differences))

    Q = []
    for i, row in enumerate(a):
        prefix = [0]
        for j in range(n):
            prefix.append(prefix[-1] + row[j] + row[j + 1])
        Q.append([2 * j * row[j] - (prefix[j] - prefix[i])
                  for j in range(n + 1)])

    target = Fraction(30003, 50000)
    denominator = 2 * n * D
    count1 = count2 = 0
    best1 = best2 = None
    for j in range(n + 1):
        for i in range(min(n, j + 1) + 1):
            value = Q[i][j] + 2 * (n - j) * D - 4 * (D // n)
            require(value * target.denominator >= target.numerator * denominator,
                    f"Phi1 failure at {(i, j)}")
            item = (value, (i, j))
            best1 = item if best1 is None else min(best1, item)
            count1 += 1
    for j in range(n + 1):
        for i in range(min(n, j + 1) + 1):
            for ell in range(max(0, n - j - 1), n + 1):
                value = (Q[i][j] + Q[n - j][ell]
                         + 2 * (n - ell) * (D - a[i][j]) - 8 * (D // n))
                require(value * target.denominator >= target.numerator * denominator,
                        f"Psi failure at {(i, j, ell)}")
                item = (value, (i, j, ell))
                best2 = item if best2 is None else min(best2, item)
                count2 += 1
    proven = Fraction(min(best1[0], best2[0]), denominator)
    return {
        "verdict": "PASS", "n": n, "table_denominator": D,
        "target": str(target), "sha256": hashlib.sha256(encoded).hexdigest(),
        "phi1_count": count1, "psi_count": count2,
        "phi1_min_after_error": str(Fraction(best1[0], denominator)),
        "phi1_argmin": best1[1],
        "psi_min_after_error": str(Fraction(best2[0], denominator)),
        "psi_argmin": best2[1],
        "proven_minimum": str(proven),
        "margin_above_target": str(proven - target),
        "row_min_increment": str(Fraction(row_min, D)),
        "diagonal_min_increment": str(Fraction(diagonal_min, D)),
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", nargs="?", type=Path,
                        default=Path(__file__).with_name("pricing_certificate.data.json"))
    parser.add_argument("--report", type=Path)
    args = parser.parse_args()
    output = json.dumps(verify(args.data), indent=2) + "\n"
    print(output, end="")
    if args.report:
        args.report.write_text(output, encoding="utf-8")
