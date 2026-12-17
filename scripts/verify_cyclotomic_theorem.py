"""
Independently verify Theorem 1 (Cyclotomic Determinant Law for Weight-5 LP-2x2 Codes):
For each cyclic Weight-5 LP-2x2 code on Z_{cL} with B = 1 + x^b (gcd(b, cL) = c),
compute det(A mod (x^c - 1)) in F_2[x]/(x^c - 1) and verify it equals Phi_c(x) = sum_{j=0}^{c-1} x^j!
"""
import json, math, re

codes = [
    ("results/blitz/blitz_w5_rank12_LP2-W5_Z42_n168_k4_d14.json", 42),
    ("results/blitz/blitz_w5_rank09_LP2-W5_Z48_n192_k4_d16.json", 48),
    ("results/w5_sweep1/w5_rank40_LP-2x2_Z50_n200_k8_d10.json", 50),
    ("results/w5_v2/v2w5_rank04_LP-2x2_Z55_n220_k8_d11.json", 55),
    ("results/w5_v3/v3w5_rank04_LP-2x2_Z70_n280_k8_d14.json", 70),
    ("results/w5_v3/v3w5_rank03_LP-2x2_Z75_n300_k8_d15.json", 75),
    ("results/blitz/blitz_w5_rank02_LP2-W5_Z80_n320_k8_d16.json", 80),
    ("results/w5_v3/v3w5_rank01_LP-2x2_Z90_n360_k8_d18.json", 90),
]

def poly_mul_mod(p1, p2, c):
    res = 0
    for i in range(c):
        if (p1 >> i) & 1:
            for j in range(c):
                if (p2 >> j) & 1:
                    res ^= 1 << ((i + j) % c)
    return res

def to_poly(exps, c):
    mask = 0
    for e in exps:
        mask ^= 1 << (e % c)
    return mask

print("=== VERIFYING THEOREM 1: CYCLOTOMIC DETERMINANT LAW det(A) == Phi_c(x) mod (x^c - 1) ===")
for fp, order in codes:
    d = json.load(open(fp))
    spec = d["spec"]
    # Parse A=[[a00],[a01];[a10],[a11]],B=[b0, b1]
    m = re.match(r"A=\[\[([^\]]*)\],\[([^\]]*)\];\[([^\]]*)\],\[([^\]]*)\]\],B=\[([^\]]*)\]", spec)
    a00 = [int(x) for x in m.group(1).split(",")]
    a01 = [int(x) for x in m.group(2).split(",")]
    a10 = [int(x) for x in m.group(3).split(",")]
    a11 = [int(x) for x in m.group(4).split(",")]
    b   = [int(x) for x in m.group(5).split(",")]
    c = math.gcd(abs(b[1] - b[0]), order)
    L = order // c
    p00, p01, p10, p11 = to_poly(a00, c), to_poly(a01, c), to_poly(a10, c), to_poly(a11, c)
    det = poly_mul_mod(p00, p11, c) ^ poly_mul_mod(p01, p10, c)
    phi_c = (1 << c) - 1
    assert det == phi_c, f"Mismatch on {fp}: det={bin(det)}, phi={bin(phi_c)}"
    assert d["k"] == 2 * (c - 1)
    assert d["n"] == 4 * c * L
    assert d["d_isd_ub"] == L
    terms = " + ".join("1" if i == 0 else (f"x^{i}" if i > 1 else "x") for i in range(c) if (det >> i) & 1)
    print(f"  [PASS] [[{d['n']:3d},{d['k']:2d},{d['d_isd_ub']:2d}]] on Z_{order:2d} (c={c}, L={L:2d}) | k=2(c-1)={2*(c-1)} | det(A) = {terms} = Phi_{c}(x)!")
