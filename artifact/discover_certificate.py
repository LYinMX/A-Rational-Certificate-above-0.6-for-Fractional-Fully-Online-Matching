"""Optional floating-point search; output is a candidate, not a proof.

Requires NumPy and SciPy. Verify the resulting JSON with both exact verifiers.
Re-solving a degenerate LP need not reproduce the distributed table's bytes.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def discover(n, output, time_limit):
    if n < 2:
        raise ValueError("n must be at least 2")
    N = n + 1
    block = N * N
    nv = 2 * block + 1
    gamma = nv - 1
    def h(i, j):
        return i * N + j
    def H(i, j):
        return block + i * N + j
    bounds = [(0, 1)] * block + [(None, None)] * block + [(0, 1)]
    for i in range(N):
        bounds[h(i, 0)] = (0, 0)
        bounds[h(i, n)] = (1, 1)
    er, ec, ev, eb = [], [], [], []
    ur, uc, uv, ub = [], [], [], []
    def eq(row, rhs=0):
        index = len(eb)
        eb.append(rhs)
        for col, value in row:
            if value:
                er.append(index); ec.append(col); ev.append(value)
    def le(row, rhs=0):
        index = len(ub)
        ub.append(rhs)
        for col, value in row:
            if value:
                ur.append(index); uc.append(col); uv.append(value)
    eps = 1e-4
    for i in range(N):
        eq([(H(i, i), 1), (h(i, i), -i/n)])
        for j in range(n):
            w = (j + 0.5) / n
            eq([(H(i, j+1), 1), (H(i, j), -1),
                (h(i, j+1), -w), (h(i, j), w)])
            le([(h(i, j+1), 1), (h(i, j), -1)], 4/n)
            le([(h(i, j+1), -1), (h(i, j), 1)], -eps/n)
            le([(h(j+1, i), 1), (h(j, i), -1)], 4/n)
    for i in range(n):
        le([(h(i, i+1), -1), (h(i+1, i), -1), (h(i, i), 2)], -eps/n)
        le([(h(i+1, i+1), -2), (h(i, i+1), 1), (h(i+1, i), 1)], -eps/n)
    for j in range(N):
        for i in range(min(n, j+1) + 1):
            le([(gamma, 1), (H(i, j), -1)], 1-j/n-2/n**2)
    for j in range(N):
        for ell in range(max(0, n-j-1), N):
            w = 1-ell/n
            for i in range(min(n, j+1) + 1):
                le([(gamma, 1), (H(i, j), -1), (h(i, j), w),
                    (H(n-j, ell), -1)], w-4/n**2)
    Ae = coo_matrix((ev, (er, ec)), shape=(len(eb), nv)).tocsr()
    Au = coo_matrix((uv, (ur, uc)), shape=(len(ub), nv)).tocsr()
    c = np.zeros(nv)
    c[gamma] = -1
    print(f"Discovery only: n={n}, variables={nv}, inequalities={len(ub)}",
          flush=True)
    result = linprog(c, A_ub=Au, b_ub=ub, A_eq=Ae, b_eq=eb, bounds=bounds,
                     method="highs-ipm",
                     options={"time_limit": time_limit, "presolve": False,
                              "threads": 1, "dual_feasibility_tolerance": 1e-8,
                              "primal_feasibility_tolerance": 1e-8})
    if result.x is None:
        raise RuntimeError(f"No candidate produced: {result.message}")
    candidate = result.x[:block].reshape(N, N)
    D = n*n*10**8
    mixed = (1-1e-7)*candidate + 1e-7*np.arange(N)[None, :]/n
    a = np.rint(D*mixed).astype(np.int64)
    encoded = json.dumps({"denominator": D, "numerators": a.tolist()},
                         separators=(",", ":"))
    output.write_text(encoded, encoding="utf-8")
    print(json.dumps({"solver_status": result.message,
                      "reported_objective": float(result.x[gamma]),
                      "candidate": str(output),
                      "certified": False}, indent=2))
    print("Run both exact verifiers on the candidate before using any guarantee.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--n", type=int, default=80)
    parser.add_argument("--out", type=Path, default=Path("candidate.json"))
    parser.add_argument("--time-limit", type=float, default=300)
    args = parser.parse_args()
    discover(args.n, args.out, args.time_limit)
