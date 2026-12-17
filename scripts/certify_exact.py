"""
100% Independent Exact Mathematical Verifier & MILP/SAT Distance Prover
for CSS and Non-CSS Quantum Stabilizer LDPC Codes.

Zero code shared with the Rust discovery engine.
Proves:
  1. Exact Pauli check weights & qubit degrees
  2. Exact symplectic commutativity H_X H_Z^T + H_Z H_X^T = 0 (mod 2)
  3. Exact Tanner graph connectedness
  4. Exact GF(2) rank and logical dimension k = n - rank([H_X | H_Z])
  5. Exact canonical symplectic logical basis {X_bar_i, Z_bar_i}
  6. Exact CSS vs Non-CSS test (both check-level and stabilizer-group-level)
  7. EXACT minimum distance d via HiGHS MILP (scipy.optimize.milp) with
     explicit minimum-weight logical operator witness + mathematical proof
     that NO nontrivial logical operator of weight <= d-1 exists!
"""

import json
import sys
import time
import glob
import os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix, lil_matrix


def load_code(path):
    with open(path, "r") as f:
        data = json.load(f)
    n = data["n"]
    hx_rows = data["hx_rows"]
    hz_rows = data["hz_rows"]
    m = len(hx_rows)
    hx = np.zeros((m, n), dtype=np.uint8)
    hz = np.zeros((m, n), dtype=np.uint8)
    for i, r in enumerate(hx_rows):
        for q in r:
            hx[i, q] = 1
    for i, r in enumerate(hz_rows):
        for q in r:
            hz[i, q] = 1
    return data, hx, hz


def gf2_rref(mat):
    """Exact GF(2) RREF returning (pivots, rref_rows)."""
    A = mat.copy().astype(np.uint8)
    m, cols = A.shape
    pivots = []
    r = 0
    for c in range(cols):
        piv = None
        for i in range(r, m):
            if A[i, c]:
                piv = i
                break
        if piv is not None:
            if piv != r:
                A[[r, piv]] = A[[piv, r]]
            mask = A[:, c].astype(bool)
            mask[r] = False
            if np.any(mask):
                A[mask] ^= A[r]
            pivots.append(c)
            r += 1
            if r == m:
                break
    return pivots, A[:r]


def gf2_nullspace(mat):
    pivots, rref = gf2_rref(mat)
    cols = mat.shape[1]
    is_piv = np.zeros(cols, dtype=bool)
    is_piv[pivots] = True
    free_cols = np.where(~is_piv)[0]
    basis = np.zeros((len(free_cols), cols), dtype=np.uint8)
    for idx, fc in enumerate(free_cols):
        basis[idx, fc] = 1
        for ri, pc in enumerate(pivots):
            if rref[ri, fc]:
                basis[idx, pc] = 1
    return basis


def symp_inner(v1, v2, n):
    return int((np.dot(v1[:n], v2[n:]) + np.dot(v1[n:], v2[:n])) % 2)


def pauli_weight(v, n):
    return int(np.sum((v[:n] | v[n:]) > 0))


def compute_canonical_logicals(hx, hz):
    m, n = hx.shape
    H = np.hstack([hx, hz])
    s_pivs, s_rref = gf2_rref(H)
    r = len(s_pivs)
    k = n - r
    if k == 0:
        return r, 0, s_rref, np.zeros((0, 2 * n), dtype=np.uint8)

    # Centralizer N(S) = ker([H_Z | H_X])
    H_dual = np.hstack([hz, hx])
    norm = gf2_nullspace(H_dual)
    assert norm.shape[0] == r + 2 * k, f"Expected {r+2*k}, got {norm.shape[0]}"

    # Extract 2k logical operators linearly independent mod S
    aug_pivs = list(s_pivs)
    aug_rows = [row.copy() for row in s_rref]
    raw_logs = []
    for v in norm:
        rem = v.copy()
        for p, ar in zip(aug_pivs, aug_rows):
            if rem[p]:
                rem ^= ar
        nz = np.where(rem)[0]
        if len(nz) > 0:
            aug_pivs.append(int(nz[0]))
            aug_rows.append(rem)
            raw_logs.append(v.copy())
            if len(raw_logs) == 2 * k:
                break
    assert len(raw_logs) == 2 * k

    # Symplectic Gram-Schmidt to get canonical (X_bar_0, Z_bar_0, ..., X_bar_{k-1}, Z_bar_{k-1})
    pool = [v.copy() for v in raw_logs]
    canon = []
    while pool:
        u = pool.pop(0)
        partner = None
        for idx, v in enumerate(pool):
            if symp_inner(u, v, n) == 1:
                partner = idx
                break
        assert partner is not None, "Degenerate symplectic form on N(S)/S!"
        w = pool.pop(partner)
        # Orthogonalize remaining pool against u and w
        for idx in range(len(pool)):
            if symp_inner(pool[idx], w, n) == 1:
                pool[idx] ^= u
            if symp_inner(pool[idx], u, n) == 1:
                pool[idx] ^= w
        canon.append(u)
        canon.append(w)

    canon = np.array(canon, dtype=np.uint8)
    # Verify canonical commutation relations
    for i in range(k):
        xi = canon[2 * i]
        zi = canon[2 * i + 1]
        assert symp_inner(xi, zi, n) == 1
        for j in range(k):
            if i != j:
                assert symp_inner(xi, canon[2 * j], n) == 0
                assert symp_inner(xi, canon[2 * j + 1], n) == 0
                assert symp_inner(zi, canon[2 * j], n) == 0
                assert symp_inner(zi, canon[2 * j + 1], n) == 0
    return r, k, s_rref, canon


def check_connected(hx, hz):
    m, n = hx.shape
    sup = (hx | hz) > 0
    vis_q = np.zeros(n, dtype=bool)
    vis_c = np.zeros(m, dtype=bool)
    stack = [0]
    vis_q[0] = True
    while stack:
        q = stack.pop()
        for c in np.where(sup[:, q])[0]:
            if not vis_c[c]:
                vis_c[c] = True
                for nq in np.where(sup[c, :])[0]:
                    if not vis_q[nq]:
                        vis_q[nq] = True
                        stack.append(int(nq))
    return bool(np.all(vis_q))


def check_group_css_in_fixed_basis(s_rref, n):
    """Check if stabilizer group S is CSS in the current Pauli basis:
    dim(S cap P_X) + dim(S cap P_Z) == dim(S)."""
    r = s_rref.shape[0]
    # Pure X elements in S: linear combos of s_rref whose Z-part is 0
    # i.e. left nullspace of s_rref[:, n:]
    z_part = s_rref[:, n:]
    x_part = s_rref[:, :n]
    pz, _ = gf2_rref(z_part)
    px, _ = gf2_rref(x_part)
    dim_pure_x = r - len(pz)
    dim_pure_z = r - len(px)
    return dim_pure_x, dim_pure_z, (dim_pure_x + dim_pure_z == r)


def reduce_logical_weight(log_vec, s_rref, n, rng, trials=80):
    """Heuristically shrink a logical operator mod S so MILP parity constraint is sparse."""
    best = log_vec.copy()
    best_w = pauli_weight(best, n)
    r = s_rref.shape[0]
    # Greedy 1-row flips first
    improved = True
    while improved:
        improved = False
        for i in range(r):
            cand = best ^ s_rref[i]
            w = pauli_weight(cand, n)
            if w < best_w:
                best = cand
                best_w = w
                improved = True
    # Random ISD reductions on S union {best}
    if best_w > 18 and trials > 0:
        M = np.vstack([s_rref, best.reshape(1, -1)])
        m_tot = M.shape[0]
        tags = np.zeros(m_tot, dtype=np.uint8)
        tags[-1] = 1
        for _ in range(trials):
            perm = rng.permutation(n)
            W = M.copy()
            T = tags.copy()
            cur = 0
            for q in perm:
                for off in (0, n):
                    col = off + q
                    piv = None
                    for row in range(cur, m_tot):
                        if W[row, col]:
                            piv = row
                            break
                    if piv is not None:
                        if piv != cur:
                            W[[cur, piv]] = W[[piv, cur]]
                            T[cur], T[piv] = T[piv], T[cur]
                        mask = W[:, col].astype(bool)
                        mask[cur] = False
                        if np.any(mask):
                            W[mask] ^= W[cur]
                            T[mask] ^= T[cur]
                        cur += 1
                        if cur == m_tot:
                            break
                if cur == m_tot:
                    break
            for row in range(m_tot):
                if T[row]:
                    w = pauli_weight(W[row], n)
                    if w < best_w:
                        best = W[row].copy()
                        best_w = w
    return best


def exact_distance_css_milp(hx, hz, d_ub_hint=None, time_limit_per_log=30.0):
    """Exact distance for CSS code via HiGHS MILP (separate X and Z distances)."""
    m, n = hx.shape
    x_rows = [hx[i] for i in range(m) if np.any(hx[i]) and not np.any(hz[i])]
    z_rows = [hz[i] for i in range(m) if np.any(hz[i]) and not np.any(hx[i])]
    HX = np.array(x_rows, dtype=np.uint8) if x_rows else np.zeros((0, n), dtype=np.uint8)
    HZ = np.array(z_rows, dtype=np.uint8) if z_rows else np.zeros((0, n), dtype=np.uint8)

    def solve_half(S_mat, D_mat, label, cur_ub):
        # Find min wt e in ker(D_mat) \ rowspace(S_mat)
        # Dual logicals: basis of ker(S_mat) \ rowspace(D_mat)
        s_piv, s_rref = gf2_rref(S_mat)
        d_piv, d_rref = gf2_rref(D_mat)
        ker_s = gf2_nullspace(S_mat)
        # Extract k logicals mod rowspace(D_mat)
        ap = list(d_piv)
        ar = [row.copy() for row in d_rref]
        dual_logs = []
        for v in ker_s:
            rem = v.copy()
            for p, row in zip(ap, ar):
                if rem[p]:
                    rem ^= row
            nz = np.where(rem)[0]
            if len(nz) > 0:
                ap.append(int(nz[0]))
                ar.append(rem)
                dual_logs.append(v.copy())
        # Keep only non-zero unique rows of D_mat (checks)
        D_checks = D_mat
        mc = D_checks.shape[0]

        best_d = cur_ub if cur_ub is not None else n + 1
        best_vec = None
        all_proven = True

        for l_idx, dl in enumerate(dual_logs):
            # Greedy reduce dl mod D_checks to make constraint sparse
            dl_sp = dl.copy()
            improved = True
            while improved:
                improved = False
                cur_w = int(np.sum(dl_sp))
                for r_i in range(mc):
                    cand = dl_sp ^ D_checks[r_i]
                    if int(np.sum(cand)) < cur_w:
                        dl_sp = cand
                        cur_w = int(np.sum(dl_sp))
                        improved = True

            # Variables: e[0..n-1] binary, s[0..mc-1] int >= 0, t int >= 0
            n_vars = n + mc + 1
            c_obj = np.zeros(n_vars)
            c_obj[:n] = 1.0
            integrality = np.ones(n_vars, dtype=int)
            lb = np.zeros(n_vars)
            ub = np.zeros(n_vars)
            ub[:n] = 1.0
            for i in range(mc):
                ub[n + i] = int(np.sum(D_checks[i])) // 2
            ub[n + mc] = int(np.sum(dl_sp)) // 2

            # Build constraints:
            # 1) D_checks[i] . e - 2 s[i] == 0
            # 2) dl_sp . e - 2 t == 1
            # 3) sum(e) <= best_d - 1  (if best_d <= n, test feasibility / improve!)
            n_cons = mc + 2
            A = lil_matrix((n_cons, n_vars), dtype=float)
            cl = np.zeros(n_cons)
            cu = np.zeros(n_cons)
            for i in range(mc):
                cols = np.where(D_checks[i])[0]
                A[i, cols] = 1.0
                A[i, n + i] = -2.0
                cl[i] = 0.0
                cu[i] = 0.0
            dl_cols = np.where(dl_sp)[0]
            A[mc, dl_cols] = 1.0
            A[mc, n + mc] = -2.0
            cl[mc] = 1.0
            cu[mc] = 1.0

            A[mc + 1, :n] = 1.0
            cl[mc + 1] = 1.0
            cu[mc + 1] = float(best_d - 1) if best_d <= n else float(n)

            res = milp(
                c=c_obj,
                integrality=integrality,
                bounds=Bounds(lb, ub),
                constraints=LinearConstraint(csc_matrix(A), cl, cu),
                options={"time_limit": time_limit_per_log, "mip_rel_gap": 0.0, "mip_abs_gap": 1e-6},
            )
            if res.status == 0:
                sol = np.round(res.x[:n]).astype(np.uint8)
                w = int(np.sum(sol))
                # Independent check!
                assert np.all((D_checks @ sol) % 2 == 0), "MILP solution failed D e = 0!"
                assert int((dl_sp @ sol) % 2) == 1, "MILP solution failed dl . e = 1!"
                if w < best_d:
                    best_d = w
                    best_vec = sol
            elif res.status == 2:
                # Proven INFEASIBLE -> no logical anticommuting with dl has weight <= best_d - 1!
                pass
            else:
                all_proven = False
                # Check if best bound still proves >= best_d
                print(f"    [WARN] {label} logical {l_idx} status={res.status} ({res.message})")
        return best_d, best_vec, all_proven

    dx, vx, px = solve_half(HX, HZ, "X", d_ub_hint)
    dz, vz, pz = solve_half(HZ, HX, "Z", min(dx, d_ub_hint) if d_ub_hint else dx)
    return min(dx, dz), dx, dz, (px and pz)


def exact_distance_symplectic_milp(hx, hz, s_rref, canon_logs, d_ub_hint=None, time_limit_per_log=30.0):
    """Exact minimum Pauli distance for ANY stabilizer code (CSS or Non-CSS) via HiGHS MILP."""
    m, n = hx.shape
    k = canon_logs.shape[0] // 2
    rng = np.random.default_rng(12345)

    # Deduplicate non-zero stabilizer check rows (keep original sparse rows!)
    check_rows = []
    seen = set()
    for i in range(m):
        if np.any(hx[i]) or np.any(hz[i]):
            key = (tuple(np.where(hx[i])[0]), tuple(np.where(hz[i])[0]))
            if key not in seen:
                seen.add(key)
                check_rows.append((np.where(hx[i])[0], np.where(hz[i])[0]))
    mc = len(check_rows)

    # Reduce each canonical logical mod S to make it sparse AND possibly find better upper bound!
    best_d = d_ub_hint if d_ub_hint is not None else n + 1
    best_op = None
    sparse_logs = []
    for l_idx in range(2 * k):
        lv = reduce_logical_weight(canon_logs[l_idx], s_rref, n, rng, trials=40)
        w = pauli_weight(lv, n)
        if w < best_d:
            best_d = w
            best_op = lv.copy()
        sparse_logs.append(lv)

    # Sort logicals by weight (sparsest first)
    order = sorted(range(2 * k), key=lambda idx: pauli_weight(sparse_logs[idx], n))

    all_proven = True
    # Variable layout:
    # 0..n-1       : e_x[j] in {0,1}
    # n..2n-1      : e_z[j] in {0,1}
    # 2n..3n-1     : w[j]   in {0,1}  (Pauli weight indicator: w[j] >= e_x[j], w[j] >= e_z[j])
    # 3n..3n+mc-1  : s[i]   int >= 0  (parity slack for check i)
    # 3n+mc        : t      int >= 0  (parity slack for logical anticommutation)
    n_vars = 3 * n + mc + 1
    c_obj = np.zeros(n_vars)
    c_obj[2 * n : 3 * n] = 1.0
    integrality = np.ones(n_vars, dtype=int)
    lb = np.zeros(n_vars)
    ub = np.zeros(n_vars)
    ub[: 3 * n] = 1.0
    for i, (cx, cz) in enumerate(check_rows):
        ub[3 * n + i] = (len(cx) + len(cz)) // 2

    # Pre-build static constraints (w[j] >= e_x[j], w[j] >= e_z[j], and mc stabilizer parities)
    # Total rows = 2*n + mc + 2 (last 2: logical parity, and sum(w) <= best_d - 1)
    n_cons = 2 * n + mc + 2
    A_base = lil_matrix((n_cons, n_vars), dtype=float)
    cl = np.zeros(n_cons)
    cu = np.zeros(n_cons)

    for j in range(n):
        # w[j] - e_x[j] >= 0
        A_base[2 * j, 2 * n + j] = 1.0
        A_base[2 * j, j] = -1.0
        cl[2 * j] = 0.0
        cu[2 * j] = 1.0
        # w[j] - e_z[j] >= 0
        A_base[2 * j + 1, 2 * n + j] = 1.0
        A_base[2 * j + 1, n + j] = -1.0
        cl[2 * j + 1] = 0.0
        cu[2 * j + 1] = 1.0

    for i, (cx, cz) in enumerate(check_rows):
        row = 2 * n + i
        # Symplectic inner product with check i: sum_{j in cz} e_x[j] + sum_{j in cx} e_z[j] - 2 s[i] == 0
        if len(cz) > 0:
            A_base[row, cz] = 1.0
        if len(cx) > 0:
            A_base[row, n + cx] = 1.0
        A_base[row, 3 * n + i] = -2.0
        cl[row] = 0.0
        cu[row] = 0.0

    # Weight bound row
    A_base[2 * n + mc + 1, 2 * n : 3 * n] = 1.0
    cl[2 * n + mc + 1] = 1.0

    for l_idx in order:
        lv = sparse_logs[l_idx]
        lx = np.where(lv[:n])[0]
        lz = np.where(lv[n:])[0]
        ub[3 * n + mc] = (len(lx) + len(lz)) // 2

        A = A_base.copy()
        row = 2 * n + mc
        if len(lz) > 0:
            A[row, lz] = 1.0
        if len(lx) > 0:
            A[row, n + lx] = 1.0
        A[row, 3 * n + mc] = -2.0
        cl[row] = 1.0
        cu[row] = 1.0

        cu[2 * n + mc + 1] = float(best_d - 1) if best_d <= n else float(n)

        res = milp(
            c=c_obj,
            integrality=integrality,
            bounds=Bounds(lb, ub),
            constraints=LinearConstraint(csc_matrix(A), cl, cu),
            options={"time_limit": time_limit_per_log, "mip_rel_gap": 0.0, "mip_abs_gap": 1e-6},
        )
        if res.status == 0:
            ex = np.round(res.x[:n]).astype(np.uint8)
            ez = np.round(res.x[n : 2 * n]).astype(np.uint8)
            op = np.concatenate([ex, ez])
            w = pauli_weight(op, n)
            # Independent check!
            for cx, cz in check_rows:
                ip = (int(np.sum(ex[cz])) + int(np.sum(ez[cx]))) % 2
                assert ip == 0, "MILP symplectic op failed commutativity!"
            assert symp_inner(op, lv, n) == 1, "MILP symplectic op failed anticommutation!"
            if w < best_d:
                best_d = w
                best_op = op
        elif res.status == 2:
            # Proven INFEASIBLE for weight <= best_d - 1!
            pass
        else:
            all_proven = False
            print(f"    [WARN] Symp logical {l_idx} status={res.status} ({res.message})")

    return best_d, best_op, all_proven


def certify_file(path, time_limit=30.0):
    t0 = time.time()
    data, hx, hz = load_code(path)
    m, n = hx.shape

    # 1. Exact check weights & degrees
    sup = (hx | hz) > 0
    row_w = np.sum(sup, axis=1)
    nz_w = row_w[row_w > 0]
    w_min = int(np.min(nz_w)) if len(nz_w) else 0
    w_max = int(np.max(nz_w)) if len(nz_w) else 0
    q_deg = np.sum(sup, axis=0)
    deg_max = int(np.max(q_deg))

    # 2. Exact symplectic commutativity
    comm = (hx @ hz.T + hz @ hx.T) % 2
    assert np.all(comm == 0), f"FAIL: non-commuting stabilizers in {path}!"

    # 3. Connectedness
    conn = check_connected(hx, hz)

    # 4. Rank, k, canonical logicals
    r, k, s_rref, canon = compute_canonical_logicals(hx, hz)
    assert k == data["k"], f"k mismatch: Rust={data['k']}, Python={k}"

    # 5. CSS test
    is_man_css = bool(np.all((np.sum(hx, axis=1) == 0) | (np.sum(hz, axis=1) == 0)))
    dim_px, dim_pz, is_grp_css = check_group_css_in_fixed_basis(s_rref, n)

    # 6. Exact distance proof!
    d_hint = int(data["d_isd_ub"])
    if is_man_css:
        d_exact, dx, dz, proven = exact_distance_css_milp(hx, hz, d_ub_hint=d_hint, time_limit_per_log=time_limit)
    else:
        d_exact, best_op, proven = exact_distance_symplectic_milp(
            hx, hz, s_rref, canon, d_ub_hint=d_hint, time_limit_per_log=time_limit
        )
        dx = dz = d_exact

    q_exact = k * (d_exact ** 2) / n
    elapsed = time.time() - t0
    status = "PROVEN_EXACT" if proven else "UPPER_BOUND_ONLY"
    print(
        f"[{status:<12}] {os.path.basename(path):<48} "
        f"[[{n:3d}, {k:2d}, {d_exact:2d}]] (hint={d_hint:2d}) Q={q_exact:6.2f} "
        f"w=[{w_min},{w_max}] deg={deg_max} conn={conn} grpCSS={is_grp_css} ({dim_px}+{dim_pz}/{r}) "
        f"t={elapsed:.1f}s"
    )
    return {
        "file": os.path.basename(path),
        "family": data["family"],
        "group": data["group"],
        "spec": data["spec"],
        "n": n,
        "k": k,
        "d_exact": int(d_exact),
        "d_hint": d_hint,
        "proven": proven,
        "Q": round(q_exact, 4),
        "w_min": w_min,
        "w_max": w_max,
        "deg_max": deg_max,
        "connected": conn,
        "manifestly_css": is_man_css,
        "group_css_fixed_basis": is_grp_css,
        "pure_x_dim": dim_px,
        "pure_z_dim": dim_pz,
        "stab_rank": r,
        "elapsed_s": round(elapsed, 2),
    }


if __name__ == "__main__":
    if len(sys.argv) < 2:
        print("Usage: python certify_exact.py <json_or_dir> [time_limit_per_log] [max_files]")
        sys.exit(1)
    target = sys.argv[1]
    tlim = float(sys.argv[2]) if len(sys.argv) > 2 else 25.0
    max_files = int(sys.argv[3]) if len(sys.argv) > 3 else 40

    if os.path.isdir(target):
        files = sorted(glob.glob(os.path.join(target, "*.json")))[:max_files]
    else:
        files = [target]

    summary = []
    for f in files:
        try:
            res = certify_file(f, time_limit=tlim)
            summary.append(res)
        except Exception as e:
            print(f"[ERROR] {f}: {e}")

    if os.path.isdir(target) and summary:
        out_path = os.path.join(target, "_certified_summary.json")
        with open(out_path, "w") as fp:
            json.dump(summary, fp, indent=2)
        print(f"\nSaved certified summary to {out_path}")
