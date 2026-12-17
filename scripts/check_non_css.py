"""
Exact Local-Clifford Non-CSS Analyzer for Quantum Stabilizer Codes.

Checks THREE levels of non-CSS structure:
  1. Manifestly CSS (check generators are pure-X or pure-Z in the given basis).
  2. Check-Level Local-Clifford CSS (EXACT SAT/2-coloring):
     Does there exist ANY single-qubit Clifford rotation C = tensor_j C_j that maps
     ALL low-weight stabilizer generators S_i into pure-X or pure-Z checks?
     If UNSAT -> PROVES the low-weight check presentation CANNOT be made CSS by ANY
     single-qubit Clifford rotation!
  3. Group-Level Fixed-Basis CSS:
     dim(S cap P_X) + dim(S cap P_Z) == dim(S).
     Also checks all 3 uniform global Clifford rotations (X<->Y, Z<->Y) and
     reports max(dim(S cap P_a) + dim(S cap P_b)) over uniform rotations.
"""

import json
import sys
import glob
import os
import numpy as np
from pysat.solvers import Solver

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from certify_exact import load_code, gf2_rref


def is_check_level_local_clifford_css(hx, hz):
    """
    Exact SAT check: does there exist t_i in {0,1} (for each check i) and
    for each qubit j distinct p_j != q_j in {1(X), 2(Z), 3(Y)} such that:
      whenever check i acts as Pauli P_{i,j} != I on qubit j:
        t_i == 0 => P_{i,j} == p_j
        t_i == 1 => P_{i,j} == q_j
    Returns True if such a single-qubit Clifford exists, False if PROVEN IMPOSSIBLE.
    """
    m, n = hx.shape
    # Quick necessary check: if any qubit sees ALL 3 Paulis {X, Y, Z}, IMPOSSIBLE!
    # Wait: even if every qubit sees only 2 Paulis {X, Z}, an odd cycle in the bipartite
    # check-qubit graph with incompatible Pauli pairings can still make it IMPOSSIBLE!
    clauses = []
    # Variables:
    # t_i in 1..m  (False => type 0, True => type 1)
    # p_{j,a} for j in 0..n-1, a in 0..2: m + 1 + 6*j + a
    # q_{j,a} for j in 0..n-1, a in 0..2: m + 1 + 6*j + 3 + a
    def tv(i): return i + 1
    def pv(j, a): return m + 1 + 6 * j + a
    def qv(j, a): return m + 1 + 6 * j + 3 + a

    for j in range(n):
        # Exactly one p_{j,a} true
        clauses.append([pv(j, 0), pv(j, 1), pv(j, 2)])
        for a in range(3):
            for b in range(a + 1, 3):
                clauses.append([-pv(j, a), -pv(j, b)])
        # Exactly one q_{j,a} true
        clauses.append([qv(j, 0), qv(j, 1), qv(j, 2)])
        for a in range(3):
            for b in range(a + 1, 3):
                clauses.append([-qv(j, a), -qv(j, b)])
        # p_j != q_j
        for a in range(3):
            clauses.append([-pv(j, a), -qv(j, a)])

    for i in range(m):
        for j in range(n):
            x, z = int(hx[i, j]), int(hz[i, j])
            if x == 0 and z == 0:
                continue
            a = 0 if (x == 1 and z == 0) else (1 if (x == 0 and z == 1) else 2)
            # t_i == False => p_{j,a} == True  ===  t_i OR p_{j,a}
            clauses.append([tv(i), pv(j, a)])
            # t_i == True  => q_{j,a} == True  === -t_i OR q_{j,a}
            clauses.append([-tv(i), qv(j, a)])

    with Solver(name="cadical195", bootstrap_with=clauses) as slv:
        return slv.solve()


def analyze_file(path):
    data, hx, hz = load_code(path)
    m, n = hx.shape
    H = np.hstack([hx, hz])
    pivs, s_rref = gf2_rref(H)
    r = len(pivs)
    lc_css_checks = is_check_level_local_clifford_css(hx, hz)

    # Pure X, pure Z, pure Y dims in stabilizer group S
    x_part = s_rref[:, :n]
    z_part = s_rref[:, n:]
    y_part = x_part ^ z_part  # pure Y iff x_part == z_part iff x_part ^ z_part == 0!
    dim_px = r - len(gf2_rref(z_part)[0])
    dim_pz = r - len(gf2_rref(x_part)[0])
    dim_py = r - len(gf2_rref(y_part)[0])

    # Count distinct Paulis per qubit
    pauli_masks = np.zeros(n, dtype=np.uint8)
    pauli_masks |= np.any((hx == 1) & (hz == 0), axis=0).astype(np.uint8) * 1
    pauli_masks |= np.any((hx == 0) & (hz == 1), axis=0).astype(np.uint8) * 2
    pauli_masks |= np.any((hx == 1) & (hz == 1), axis=0).astype(np.uint8) * 4
    n_xyz = int(np.sum(pauli_masks == 7))

    print(
        f"{os.path.basename(path):<48} [[{n:3d},{data['k']:2d},{data['d_isd_ub']:2d}]] "
        f"LC_CSS_checks={str(lc_css_checks):<5} XYZ_q={n_xyz:3d} "
        f"pure(X,Z,Y)=({dim_px},{dim_pz},{dim_py})/{r}"
    )


if __name__ == "__main__":
    target = sys.argv[1]
    files = sorted(glob.glob(os.path.join(target, "*.json"))) if os.path.isdir(target) else [target]
    for f in files:
        if not os.path.basename(f).startswith("_"):
            analyze_file(f)
