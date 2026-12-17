import json, os, subprocess

targets = [
    # Weight-5 headline discoveries
    "results/w5_sweep1/w5_rank18_2B-MB_Z5xZ6_n60_k4_d8.json",
    "results/w5_sweep1/w5_rank27_AT-Mirror_Z78_n78_k4_d9.json",
    "results/w5_sweep1/w5_rank23_Mirror_Z6xZ16_n96_k4_d10.json",
    "results/w5_sweep1/w5_rank10_2B-MB_Z66_n132_k4_d12.json",
    "results/w5_sweep1/w5_rank14_2B-MB_Z70_n140_k6_d10.json",
    "results/blitz/blitz_w5_rank12_LP2-W5_Z42_n168_k4_d14.json",
    "results/w5_v3/v3w5_rank08_HC-2BGA_S3xZ30_H2_n180_k4_d15.json",
    "results/blitz/blitz_w5_rank09_LP2-W5_Z48_n192_k4_d16.json",
    "results/w5_sweep1/w5_rank05_2B-MB_Z6xZ16_n192_k4_d15.json",
    "results/w5_sweep1/w5_rank40_LP-2x2_Z50_n200_k8_d10.json",
    "results/w5_v2/v2w5_rank04_LP-2x2_Z55_n220_k8_d11.json",
    "results/w5_v2/v2w5_rank02_LP-2x2_Z5xZ12_n240_k8_d12.json",
    "results/w5_sweep1/w5_rank01_NA-2BGA_S4xZ5_n240_k4_d18.json",
    "results/w5_v3/v3w5_rank04_LP-2x2_Z70_n280_k8_d14.json",
    "results/w5_v3/v3w5_rank03_LP-2x2_Z75_n300_k8_d15.json",
    "results/blitz/blitz_w5_rank02_LP2-W5_Z80_n320_k8_d16.json",
    "results/w5_v3/v3w5_rank01_LP-2x2_Z90_n360_k8_d18.json",
    "results/w5_v3/v3w5_rank02_NA-2BGA_Dic3xZ15_n360_k6_d19.json",
    "results/blitz/blitz_w5_rank05_NA-W5_Dic3xZ15_n360_k4_d23.json",
    # Weight-6 Non-CSS & New Families
    "results/w6_sweep1/w6_rank14_2B-MB_Z2xZ2xZ15_n120_k8_d12.json",
    "results/w6_sweep1/w6_rank01_LP-3x3_Z4xZ6_n144_k12_d12.json",
    "results/w6_sweep1/w6_rank06_2B-MB_Z84_n168_k7_d16.json",
    "results/w6_sweep1/w6_rank05_2B-MB_Z9xZ10_n180_k4_d22.json",
    "results/w6_v2/v2w6_rank03_LP-2x2_Z7xZ7_n196_k12_d14.json",
    "results/w6_v2/v2w6_rank08_3B-MB_Z2xZ2xZ18_n216_k8_d18.json",
    "results/w6_v3/v3w6_rank03_NA-2BGA_Dic3xZ15_n360_k12_d22.json",
    "results/w6_v3/v3w6_rank02_NA-2BGA_Z63x_4Z3_n378_k24_d16.json",
    "results/w6_v3/v3w6_rank15_3B-MB_Z7xZ18_n378_k10_d23.json",
]

for fp in targets:
    if not os.path.exists(fp):
        print("MISSING:", fp)
        continue
    d = json.load(open(fp))
    n, k, du = d["n"], d["k"], d["d_isd_ub"]
    Q = k * du * du / n
    noncss_str = "CSS"
    if not d["is_manifestly_css"]:
        out = subprocess.check_output(["python", "scripts/check_non_css.py", fp], text=True).strip()
        noncss_str = "TRUE-NONCSS" if "LC_CSS_checks=False" in out else "LC-CSS"
    print(f"{os.path.basename(fp):48s} | [[{n:3d},{k:2d},{du:2d}]] Q={Q:5.2f} w={d['min_weight']}-{d['max_weight']} deg={d['max_qubit_deg']} {noncss_str:11s} XYZ={d['qubits_seeing_XYZ']:2d} | {d['family']:8s} | {d['group']:10s} | {d['spec']}")
