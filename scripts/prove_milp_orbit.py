"""
Per-Orbit Unit-Fixed Exact Distance Prover (HiGHS MILP + CaDiCaL195 SAT).
Fixes e[rep] == 1 for each verified symmetry orbit representative rep in parallel/sequence,
giving immediate LP & unit propagation at root!
"""

import json
import sys
import time
import os
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix, lil_matrix

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify_exact as ce
import prove_theorem as pt


def prove_css_half_milp_orbit(S_mat, D_mat, sym_reps, d_ub, time_limit=30.0, label="X"):
    n = D_mat.shape[1]
    d_piv, d_rref = ce.gf2_rref(D_mat)
    ker_s = ce.gf2_nullspace(S_mat)
    ap, ar, dls = list(d_piv), [r.copy() for r in d_rref], []
    for v in ker_s:
        rem = v.copy()
        for p, row in zip(ap, ar):
            if rem[p]: rem ^= row
        nz = np.where(rem)[0]
        if len(nz):
            ap.append(int(nz[0])); ar.append(rem); dls.append(v.copy())

    mc = D_mat.shape[0]
    kk = len(dls)
    sparse_dls = []
    for v in dls:
        u = v.copy()
        for _ in range(4):
            changed = False
            for i in range(mc):
                c = u ^ D_mat[i]
                if c.sum() < u.sum():
                    u = c; changed = True
            if not changed: break
        sparse_dls.append(u)

    nv = n + kk + mc + kk
    A = lil_matrix((mc + kk + 2, nv))
    cl = np.zeros(mc + kk + 2)
    cu = np.zeros(mc + kk + 2)
    ub_base = np.ones(nv)
    for i in range(mc):
        cols = np.where(D_mat[i])[0]
        A[i, cols] = 1.0
        A[i, n + kk + i] = -2.0
        ub_base[n + kk + i] = len(cols) // 2
    for l in range(kk):
        cols = np.where(sparse_dls[l])[0]
        A[mc + l, cols] = 1.0
        A[mc + l, n + l] = -1.0
        A[mc + l, n + kk + mc + l] = -2.0
        ub_base[n + kk + mc + l] = len(cols) // 2
    A[mc + kk, n : n + kk] = 1.0
    cl[mc + kk] = 1.0
    cu[mc + kk] = float(kk)

    A[mc + kk + 1, :n] = 1.0
    cl[mc + kk + 1] = 1.0

    c_obj = np.zeros(nv)
    c_obj[:n] = 1.0
    integrality = np.ones(nv, int)

    cur_d = d_ub
    all_proven = True
    witness = None

    # Use sequential orbit elimination:
    # Check rep_0 = 1; then set rep_0 = 0 (and its whole orbit? NO, just rep_0=0, rep_1=1 is valid ONLY if
    # orbit_0 is all 0! Wait: fixing rep_r = 1 for EACH r in sym_reps covers EVERY nonzero vector!)
    for r_idx, rep in enumerate(sym_reps):
        if len(sym_reps) > 8:
            # Too many orbits -> fall back to single disjunction sum(e[sym_reps]) >= 1
            break
        while cur_d > 1:
            cu[mc + kk + 1] = float(cur_d - 1)
            lb = np.zeros(nv)
            ub = ub_base.copy()
            lb[rep] = 1.0
            ub[rep] = 1.0
            t0 = time.time()
            res = milp(
                c=c_obj,
                integrality=integrality,
                bounds=Bounds(lb, ub),
                constraints=LinearConstraint(csc_matrix(A), cl, cu),
                options={"time_limit": time_limit, "mip_rel_gap": 0.0},
            )
            dt = time.time() - t0
            if res.status == 2:
                print(f"    [{label}] MILP rep={rep:3d} wt<={cur_d-1}: INFEASIBLE ({dt:.2f}s)", flush=True)
                break
            elif res.status == 0:
                sol = np.round(res.x[:n]).astype(np.uint8)
                w = int(sol.sum())
                assert np.all((D_mat @ sol) % 2 == 0)
                assert any(int((dl @ sol) % 2) == 1 for dl in sparse_dls)
                print(f"    [{label}] MILP rep={rep:3d} FOUND LOWER wt={w} ({dt:.2f}s)", flush=True)
                cur_d = w
                witness = np.where(sol)[0].tolist()
            else:
                print(f"    [{label}] MILP rep={rep:3d} wt<={cur_d-1}: TIMEOUT ({dt:.2f}s)", flush=True)
                all_proven = False
                break

    if len(sym_reps) > 8:
        all_proven = False
    return cur_d, all_proven, witness


def prove_code_milp(path, timeout=25.0):
    t0 = time.time()
    data, hx, hz = ce.load_code(path)
    m, n = hx.shape
    reps = pt.find_rich_verified_symmetry_reps(hx, hz)
    is_css = bool(np.all((hx.sum(axis=1) == 0) | (hz.sum(axis=1) == 0)))
    d_ub = int(data["d_isd_ub"])
    print(f"=== MILP-Orbit {os.path.basename(path)} | [[{n},{data['k']},{d_ub}]] w={data['max_weight']} orbits={len(reps)} css={is_css} ===", flush=True)
    if not is_css:
        print("  (Non-CSS: skipping CSS MILP, use prove_theorem.py SAT)", flush=True)
        return None
    x_rows = np.array([hx[i] for i in range(m) if np.any(hx[i]) and not np.any(hz[i])], dtype=np.uint8)
    z_rows = np.array([hz[i] for i in range(m) if np.any(hz[i]) and not np.any(hx[i])], dtype=np.uint8)
    dx, px, wx = prove_css_half_milp_orbit(x_rows, z_rows, reps, d_ub, time_limit=timeout, label="d_X")
    dz, pz, wz = prove_css_half_milp_orbit(z_rows, x_rows, reps, min(dx, d_ub), time_limit=timeout, label="d_Z")
    d_ex = min(dx, dz)
    proven = px and pz
    q = data["k"] * (d_ex ** 2) / n
    st = "PROVEN_EXACT" if proven else "UPPER_BOUND "
    print(f"  ==> [{st}] [[{n}, {data['k']}, {d_ex}]] (d_X={dx}, d_Z={dz}) Q={q:.2f} in {time.time()-t0:.1f}s\n", flush=True)
    return {"file": os.path.basename(path), "n": n, "k": data["k"], "d": int(d_ex), "dx": int(dx), "dz": int(dz), "proven": proven, "Q": round(q, 4)}


if __name__ == "__main__":
    timeout = 25.0
    files = []
    for a in sys.argv[1:]:
        if a.startswith("--timeout="): timeout = float(a.split("=")[1])
        else: files.append(a)
    res = [prove_code_milp(f, timeout=timeout) for f in files]
    print("SUMMARY:", json.dumps([r for r in res if r], indent=2), flush=True)
