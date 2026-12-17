"""Prove exact SAT lower bounds (and exact distances where tractable) on headline champions."""
import sys
import os
import json
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import certify_exact as ce
import prove_theorem as pt


def check_lb(path, test_ws, timeout=25.0):
    data, hx, hz = ce.load_code(path)
    m, n = hx.shape
    reps = pt.find_rich_verified_symmetry_reps(hx, hz)
    is_css = bool(np.all((hx.sum(axis=1) == 0) | (hz.sum(axis=1) == 0)))
    k = data["k"]
    dub = data["d_isd_ub"]
    print(f"\n=== SAT LB/Exact: {os.path.basename(path)} [[{n},{k},{dub}]] css={is_css} orbs={len(reps)} ===", flush=True)
    proven_lb = 1
    exact_d = dub
    if is_css:
        HX = np.array([hx[i] for i in range(m) if np.any(hx[i]) and not np.any(hz[i])], dtype=np.uint8)
        HZ = np.array([hz[i] for i in range(m) if np.any(hz[i]) and not np.any(hx[i])], dtype=np.uint8)
        for tw in test_ws:
            if tw >= exact_d:
                break
            dx, px, _ = pt.prove_css_half_cadical(HX, HZ, reps, tw + 1, timeout, label=f"d_X<={tw}")
            if dx <= tw:
                exact_d = min(exact_d, dx)
                print(f"  [!] Found smaller X logical of wt={dx}!", flush=True)
                break
            dz, pz, _ = pt.prove_css_half_cadical(HZ, HX, reps, tw + 1, timeout, label=f"d_Z<={tw}")
            if dz <= tw:
                exact_d = min(exact_d, dz)
                print(f"  [!] Found smaller Z logical of wt={dz}!", flush=True)
                break
            if px and pz:
                proven_lb = tw + 1
                print(f"  ==> PROVEN d >= {proven_lb}!", flush=True)
            else:
                print(f"  ==> Stopped at tw={tw} (timeout)", flush=True)
                break
    else:
        r, kk, s_rref, canon = ce.compute_canonical_logicals(hx, hz)
        for tw in test_ws:
            if tw >= exact_d:
                break
            d, p, _ = pt.prove_symplectic_cadical(hx, hz, s_rref, canon, reps, tw + 1, timeout)
            if d <= tw:
                exact_d = min(exact_d, d)
                print(f"  [!] Found smaller symplectic logical of wt={d}!", flush=True)
                break
            if p:
                proven_lb = tw + 1
                print(f"  ==> PROVEN d >= {proven_lb}!", flush=True)
            else:
                print(f"  ==> Stopped at tw={tw} (timeout)", flush=True)
                break
    return {"file": os.path.basename(path), "n": n, "k": k, "d_lb_proven": proven_lb, "d_ub": exact_d, "exact": proven_lb == exact_d}


if __name__ == "__main__":
    targets = [
        ("results/w5_v2/v2w5_rank04_LP-2x2_Z55_n220_k8_d11.json", [9, 10]),
        ("results/w5_v2/v2w5_rank02_LP-2x2_Z5xZ12_n240_k8_d12.json", [9, 10, 11]),
        ("results/w5_v3/v3w5_rank01_LP-2x2_Z90_n360_k8_d18.json", [8, 9, 10]),
        ("results/w6_sweep1/w6_rank14_2B-MB_Z2xZ2xZ15_n120_k8_d12.json", [9, 10, 11]),
        ("results/w6_v2/v2w6_rank03_LP-2x2_Z7xZ7_n196_k12_d14.json", [9, 10, 11]),
    ]
    out = []
    for p, ws in targets:
        out.append(check_lb(p, ws, timeout=25.0))
    os.makedirs("results/certificates", exist_ok=True)
    with open("results/certificates/proven_bounds.json", "w") as f:
        json.dump(out, f, indent=2)
    print("\nFINAL BOUNDS:", json.dumps(out, indent=2), flush=True)
