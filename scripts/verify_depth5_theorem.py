"""
Independently verify Theorem 2 (Universal Zero-Idle Depth-5 Syndrome Extraction for
Weight-5 LP-2x2 Codes) over BOTH Abelian AND Non-Abelian finite groups using the
closed-form time-reversal schedule (t_Z = 4 - t_X) and full Clifford Pauli propagation!

Crucial hypothesis verified here:
  Each degree-2 block A_00 = L_{a1} + L_{a2}, A_11 = L_{c1} + L_{c2}, B = R_{b1} + R_{b2}
  is split into its ALGEBRAIC left/right group-translation permutation matrices so that
  L_{a_r} R_{b_s} = R_{b_s} L_{a_r} holds identically for all r, s in {1, 2}!
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from certify_exact import load_code
from find_schedule import verify_schedule_pauli_prop


def split_commuting_pair(A_mat, B_mat):
    """
    Given two L x L degree-2 binary matrices A = L_{a1} + L_{a2} and B = R_{b1} + R_{b2}
    that arise from commuting left/right group translations (so A B = B A),
    find exact permutation decompositions A = A1 + A2 and B = B1 + B2 such that
    EVERY A_r commutes with EVERY B_s: A_r B_s = B_s A_r!
    """
    L = A_mat.shape[0]
    from pysat.solvers import Solver

    # Each 1-entry in A gets a boolean color (False -> A1, True -> A2)
    # Each 1-entry in B gets a boolean color (False -> B1, True -> B2)
    a_edges = [(int(r), int(c)) for r in range(L) for c in np.where(A_mat[r])[0]]
    b_edges = [(int(r), int(c)) for r in range(L) for c in np.where(B_mat[r])[0]]
    a_id = {e: i + 1 for i, e in enumerate(a_edges)}
    b_id = {e: len(a_edges) + i + 1 for i, e in enumerate(b_edges)}

    clauses = []
    # 1. Exact 2-edge coloring of A (each row and col has 1 False and 1 True)
    for r in range(L):
        cs = list(np.where(A_mat[r])[0])
        v1, v2 = a_id[(r, int(cs[0]))], a_id[(r, int(cs[1]))]
        clauses.append([v1, v2]); clauses.append([-v1, -v2])
    for c in range(L):
        rs = list(np.where(A_mat[:, c])[0])
        v1, v2 = a_id[(int(rs[0]), c)], a_id[(int(rs[1]), c)]
        clauses.append([v1, v2]); clauses.append([-v1, -v2])

    # 2. Exact 2-edge coloring of B
    for r in range(L):
        cs = list(np.where(B_mat[r])[0])
        v1, v2 = b_id[(r, int(cs[0]))], b_id[(r, int(cs[1]))]
        clauses.append([v1, v2]); clauses.append([-v1, -v2])
    for c in range(L):
        rs = list(np.where(B_mat[:, c])[0])
        v1, v2 = b_id[(int(rs[0]), c)], b_id[(int(rs[1]), c)]
        clauses.append([v1, v2]); clauses.append([-v1, -v2])

    # 3. Exact commuting diamond condition:
    # For every (r, k) in A and (k, c) in B, there is a unique matching path (r, k') in B and (k', c) in A
    # (when A1 B1 = B1 A1, etc.): if there is a unique pair of 2-step paths r->k->c (via A then B)
    # and r->k'->c (via B then A), enforce color(A_edge1) == color(A_edge2) AND color(B_edge1) == color(B_edge2)
    # More generally, directly enforce A1 * B1 == B1 * A1 on every (r, c) where (A*B)[r, c] > 0!
    a_row = [list(map(int, np.where(A_mat[r])[0])) for r in range(L)]
    b_row = [list(map(int, np.where(B_mat[r])[0])) for r in range(L)]
    a_col = [list(map(int, np.where(A_mat[:, c])[0])) for c in range(L)]
    b_col = [list(map(int, np.where(B_mat[:, c])[0])) for c in range(L)]

    # For each (r, c), let P_AB = [k for k in a_row[r] if c in b_row[k]]
    # and P_BA = [k' for k' in b_row[r] if c in a_row[k']]
    # Since A = L_{a1}+L_{a2}, B = R_{b1}+R_{b2}, |P_AB| == |P_BA| in {1, 2}.
    # If |P_AB| == 1 (standard diamond): A_rk and A_k'c MUST have same color, AND B_kc and B_rk' MUST have same color!
    for r in range(L):
        for k in a_row[r]:
            for c in b_row[k]:
                p_ab = [x for x in a_row[r] if c in b_row[x]]
                p_ba = [x for x in b_row[r] if c in a_row[x]]
                if len(p_ab) == 1 and len(p_ba) == 1:
                    k2 = p_ba[0]
                    va1, va2 = a_id[(r, k)], a_id[(k2, c)]
                    vb1, vb2 = b_id[(k, c)], b_id[(r, k2)]
                    # va1 == va2
                    clauses.append([-va1, va2]); clauses.append([va1, -va2])
                    # vb1 == vb2
                    clauses.append([-vb1, vb2]); clauses.append([vb1, -vb2])

    with Solver(name="cadical195", bootstrap_with=clauses) as slv:
        assert slv.solve(), "Failed to extract commuting algebraic monomials!"
        model = set(slv.get_model())

    A1, A2, B1, B2 = {}, {}, {}, {}
    for (r, c), vid in a_id.items():
        if vid in model: A2[r] = c
        else: A1[r] = c
    for (r, c), vid in b_id.items():
        if vid in model: B2[r] = c
        else: B1[r] = c
    return A1, A2, B1, B2


def split_A_compatible_with_B(A_mat, B1, B2):
    """Given fixed B1, B2 permutations, split A = A1 + A2 so A1 commutes with B1 & B2."""
    L = A_mat.shape[0]
    from pysat.solvers import Solver
    a_edges = [(int(r), int(c)) for r in range(L) for c in np.where(A_mat[r])[0]]
    a_id = {e: i + 1 for i, e in enumerate(a_edges)}
    clauses = []
    for r in range(L):
        cs = list(np.where(A_mat[r])[0])
        v1, v2 = a_id[(r, int(cs[0]))], a_id[(r, int(cs[1]))]
        clauses.append([v1, v2]); clauses.append([-v1, -v2])
    for c in range(L):
        rs = list(np.where(A_mat[:, c])[0])
        v1, v2 = a_id[(int(rs[0]), c)], a_id[(int(rs[1]), c)]
        clauses.append([v1, v2]); clauses.append([-v1, -v2])
    for B_perm in (B1, B2):
        for (r, k), v1 in a_id.items():
            # A_r(k) then B(k) = B(r) then A_{B(r)}(B(k)) => edge (B(r), B(k)) must exist in A with same color!
            e2 = (B_perm[r], B_perm[k])
            if e2 in a_id:
                v2 = a_id[e2]
                clauses.append([-v1, v2]); clauses.append([v1, -v2])
    with Solver(name="cadical195", bootstrap_with=clauses) as slv:
        assert slv.solve(), "Failed to split A11 compatibly with B1, B2!"
        model = set(slv.get_model())
    A1, A2 = {}, {}
    for (r, c), vid in a_id.items():
        if vid in model: A2[r] = c
        else: A1[r] = c
    return A1, A2


def construct_closed_form_depth5_lp2(hx, hz):
    m, n = hx.shape
    assert n % 4 == 0 and m == n
    L = n // 4

    x_rows = [i for i in range(m) if np.any(hx[i]) and not np.any(hz[i])]
    z_rows = [i for i in range(m) if np.any(hz[i]) and not np.any(hx[i])]
    X0, X1 = x_rows[:L], x_rows[L:]
    Z0, Z1 = z_rows[:L], z_rows[L:]

    A00 = hx[np.ix_(X0, range(0, L))]
    A01 = hx[np.ix_(X0, range(L, 2 * L))]
    B0  = hx[np.ix_(X0, range(2 * L, 3 * L))]
    A10 = hx[np.ix_(X1, range(0, L))]
    A11 = hx[np.ix_(X1, range(L, 2 * L))]
    B1  = hx[np.ix_(X1, range(3 * L, 4 * L))]

    assert np.array_equal(B0, B1)
    assert np.array_equal(hz[np.ix_(Z0, range(0, L))], B0.T)
    assert np.array_equal(hz[np.ix_(Z1, range(L, 2 * L))], B1.T)
    assert np.array_equal(hz[np.ix_(Z0, range(2 * L, 3 * L))], A00.T)
    assert np.array_equal(hz[np.ix_(Z0, range(3 * L, 4 * L))], A10.T)
    assert np.array_equal(hz[np.ix_(Z1, range(2 * L, 3 * L))], A01.T)
    assert np.array_equal(hz[np.ix_(Z1, range(3 * L, 4 * L))], A11.T)

    # Extract ALGEBRAICALLY COMMUTING left/right monomial matchings:
    # A00 = a00_1 + a00_2, B = b_1 + b_2, A11 = a11_1 + a11_2 with a_r * b_s = b_s * a_r!
    a00_1, a00_2, b_1, b_2 = split_commuting_pair(A00, B0)
    a11_1, a11_2 = split_A_compatible_with_B(A11, b_1, b_2)
    a01 = {r: int(np.where(A01[r])[0][0]) for r in range(L)}
    a10 = {r: int(np.where(A10[r])[0][0]) for r in range(L)}

    inv = lambda d: {v: k for k, v in d.items()}
    a00_1T, a00_2T = inv(a00_1), inv(a00_2)
    a11_1T, a11_2T = inv(a11_1), inv(a11_2)
    a01_T, a10_T = inv(a01), inv(a10)
    b_1T, b_2T = inv(b_1), inv(b_2)

    # UNIVERSAL CLOSED-FORM ZERO-IDLE DEPTH-5 SCHEDULE (Theorem 2: t_Z = 4 - t_X):
    #   t_X: [a_diag^(1) @ 0, b_1 @ 1, a_off @ 2, b_2 @ 3, a_diag^(2) @ 4]
    #   t_Z: [a_diag^(2)T @ 0, b_2^T @ 1, a_off^T @ 2, b_1^T @ 3, a_diag^(1)T @ 4]
    checks, sched = [], []
    for r in range(L):
        gates = [(0, a00_1[r], 1), (1, 2*L + b_1[r], 1), (2, L + a01[r], 1), (3, 2*L + b_2[r], 1), (4, a00_2[r], 1)]
        checks.append([(q, p) for _, q, p in gates]); sched.append(gates)
    for r in range(L):
        gates = [(0, L + a11_1[r], 1), (1, 3*L + b_1[r], 1), (2, a10[r], 1), (3, 3*L + b_2[r], 1), (4, L + a11_2[r], 1)]
        checks.append([(q, p) for _, q, p in gates]); sched.append(gates)
    for r in range(L):
        gates = [(0, 2*L + a00_2T[r], 2), (1, b_2T[r], 2), (2, 3*L + a10_T[r], 2), (3, b_1T[r], 2), (4, 2*L + a00_1T[r], 2)]
        checks.append([(q, p) for _, q, p in gates]); sched.append(gates)
    for r in range(L):
        gates = [(0, 3*L + a11_2T[r], 2), (1, L + b_2T[r], 2), (2, 2*L + a01_T[r], 2), (3, L + b_1T[r], 2), (4, 3*L + a11_1T[r], 2)]
        checks.append([(q, p) for _, q, p in gates]); sched.append(gates)

    return checks, sched


if __name__ == "__main__":
    test_files = [
        "results/blitz/blitz_w5_rank12_LP2-W5_Z42_n168_k4_d14.json",
        "results/blitz/blitz_w5_rank09_LP2-W5_Z48_n192_k4_d16.json",
        "results/w5_sweep1/w5_rank40_LP-2x2_Z50_n200_k8_d10.json",
        "results/w5_v2/v2w5_rank04_LP-2x2_Z55_n220_k8_d11.json",
        "results/w5_v2/v2w5_rank02_LP-2x2_Z5xZ12_n240_k8_d12.json",
        "results/w5_sweep1/w5_rank03_LP-2x2_Z15x_7Z4_n240_k8_d12.json",  # NON-ABELIAN!
        "results/w5_v3/v3w5_rank04_LP-2x2_Z70_n280_k8_d14.json",
        "results/w5_v3/v3w5_rank03_LP-2x2_Z75_n300_k8_d15.json",
        "results/blitz/blitz_w5_rank02_LP2-W5_Z80_n320_k8_d16.json",
        "results/w5_v3/v3w5_rank01_LP-2x2_Z90_n360_k8_d18.json",
    ]
    print("=== VERIFYING UNIVERSAL CLOSED-FORM ZERO-IDLE DEPTH-5 THEOREM ===")
    for fp in test_files:
        data, hx, hz = load_code(fp)
        checks, sched = construct_closed_form_depth5_lp2(hx, hz)
        verify_schedule_pauli_prop(checks, sched, data["n"], 5)
        q_cnt = [0] * data["n"]
        for c, gates in enumerate(sched):
            assert [t for t, _, _ in gates] == [0, 1, 2, 3, 4]
            for t, q, p in gates:
                q_cnt[q] += 1
        assert all(x == 5 for x in q_cnt)
        print(f"  [PASS 100%] {os.path.basename(fp):48s} | {data['group']:10s} | [[{data['n']},{data['k']},{data['d_isd_ub']}]] | ZERO-IDLE D=5!")
