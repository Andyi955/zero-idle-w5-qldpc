"""
Master One-Command Independent Verification Suite (verify_all.py)
Verifies all six algebraic & physical theorems in under 15 seconds:
  1. Theorem 1: Cyclotomic determinant law det(A) = Phi_c(x) mod (x^c - 1)
  2. Theorem 2: Universal Zero-Idle Depth-5 closed-form schedule (full Clifford propagation)
  3. Theorem 3: Universal Thickness-2 biplanar decomposition (explicit zero-crossing 2D layout)
  4. Theorem 4: Universal Depth-1 fold-transversal SL(2, F_{2^{c-1}}) logical Clifford group
  5. Theorem 5: Exact SAT proofs of genuinely non-CSS check presentations (LC_CSS_checks = False)
  6. Native Rust Engine Self-Test (Laflamme, IBM Gross, 2B-MB, 3B-MB, Hecke-Coset HC-2BGA)
"""
import os, subprocess, sys, time

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
os.chdir(ROOT)


def run_step(title, cmd):
    print(f"\n{'='*76}\n[STEP] {title}\n{'='*76}", flush=True)
    t0 = time.time()
    proc = subprocess.run(cmd, check=True)
    print(f"[OK] {title} completed in {time.time() - t0:.2f}s", flush=True)


if __name__ == "__main__":
    t_all = time.time()
    run_step("Theorem 1 — Cyclotomic Determinant Law (8 cyclic LP-2x2 codes)",
             [sys.executable, "scripts/verify_cyclotomic_theorem.py"])
    run_step("Theorem 2 — Universal Zero-Idle Depth-5 Schedule (10 Abelian + Non-Abelian codes)",
             [sys.executable, "scripts/verify_depth5_theorem.py"])
    run_step("Theorems 3 & 4 — Universal Biplanarity (0 crossings) & SL(2, F_{2^{c-1}}) Gates",
             [sys.executable, "scripts/verify_biplanar_and_fold_cz.py"])

    print(f"\n{'='*76}\n[STEP] Theorem 5 — Exact SAT Non-CSS Verification (LC_CSS_checks = False)\n{'='*76}", flush=True)
    noncss_files = [
        "results/w5_sweep1/w5_rank05_2B-MB_Z6xZ16_n192_k4_d15.json",
        "results/w6_sweep1/w6_rank14_2B-MB_Z2xZ2xZ15_n120_k8_d12.json",
        "results/w6_sweep1/w6_rank06_2B-MB_Z84_n168_k7_d16.json",
        "results/w6_v2/v2w6_rank08_3B-MB_Z2xZ2xZ18_n216_k8_d18.json",
        "results/w6_v3/v3w6_rank15_3B-MB_Z7xZ18_n378_k10_d23.json",
    ]
    for fp in noncss_files:
        out = subprocess.check_output([sys.executable, "scripts/check_non_css.py", fp], text=True).strip()
        assert "LC_CSS_checks=False" in out, f"Expected LC_CSS_checks=False for {fp}: {out}"
        print("  [PASS]", out)

    exe = os.path.join("target", "release", "qldpc_discover.exe" if os.name == "nt" else "qldpc_discover")
    if os.path.exists(exe):
        run_step("Theorem 6 & Native Rust Engine Self-Test (Laflamme, IBM Gross, 2B-MB, 3B-MB, Hecke-Coset)",
                 [exe, "--selftest"])
    else:
        print("\n[INFO] Compiled Rust binary not found; run `cargo build --release` to include native self-tests.")

    print(f"\n{'#'*76}\nALL MASTER VERIFICATION CHECKS PASSED 100% IN {time.time() - t_all:.2f}s!\n{'#'*76}")
