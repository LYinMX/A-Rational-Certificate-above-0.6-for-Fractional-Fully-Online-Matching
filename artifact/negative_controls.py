"""Check that both exact verifiers reject two invalid witnesses, also under -O."""
import argparse
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main(report=None):
    root = Path(__file__).resolve().parent
    source = json.loads((root / "pricing_certificate.data.json").read_bytes())
    wrong_endpoint = copy.deepcopy(source)
    wrong_endpoint["numerators"][0][0] = 1
    n = len(source["numerators"]) - 1
    D = source["denominator"]
    linear = {"denominator": D,
              "numerators": [[D * j // n for j in range(n + 1)]
                             for _ in range(n + 1)]}
    cases = [("wrong_endpoint", wrong_endpoint, "endpoint failure"),
             ("insufficient_linear", linear, "Phi1 failure")]
    results = []
    with tempfile.TemporaryDirectory(prefix="matching-negative-controls-") as temp:
        for name, data, expected in cases:
            path = Path(temp) / (name + ".json")
            path.write_text(json.dumps(data), encoding="utf-8")
            for verifier in ("verify_certificate.py", "independent_audit.py"):
                for optimized in (False, True):
                    command = [sys.executable]
                    if optimized:
                        command.append("-O")
                    command.extend([str(root / verifier), str(path)])
                    run = subprocess.run(command, capture_output=True, text=True,
                                         encoding="utf-8", timeout=120)
                    if run.returncode == 0 or expected not in run.stderr:
                        raise RuntimeError(
                            f"Unexpected negative-control result: {name}, "
                            f"{verifier}, optimized={optimized}\n"
                            f"{run.stdout}\n{run.stderr}")
                    results.append({"case": name, "verifier": verifier,
                                    "optimized": optimized, "verdict": "REJECTED",
                                    "expected_reason": expected})
    output = {"verdict": "PASS", "checks": len(results), "results": results}
    rendered = json.dumps(output, indent=2) + "\n"
    print(rendered, end="")
    if report:
        report.write_text(rendered, encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--report", type=Path)
    main(parser.parse_args().report)
