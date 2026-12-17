"""
Generate Publication-Grade Vector PDF (for arXiv revtex4-2) AND High-DPI PNG Figures
(Figures 1-4) from all verified discovery data, merged high-shot circuit-level benchmarks
(final_ft_bench.txt + low_p_deep_bench.txt), and Theorem 5 biplanar embeddings.
"""

import os
import re
import json
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle, Circle

os.makedirs("results/figures", exist_ok=True)
os.makedirs("arxiv_submission", exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 10.2,
    "axes.titlesize": 12.0,
    "axes.titleweight": "bold",
    "axes.labelsize": 10.8,
    "legend.fontsize": 8.6,
    "xtick.labelsize": 9.5,
    "ytick.labelsize": 9.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "figure.dpi": 240,
})


def save_both(fig, stem):
    fig.savefig(f"results/figures/{stem}.png", dpi=240, bbox_inches="tight")
    fig.savefig(f"results/figures/{stem}.pdf", bbox_inches="tight")
    fig.savefig(f"arxiv_submission/{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {stem}.png + .pdf (results/figures/ & arxiv_submission/)")


def parse_bench_files(paths, override_paths=None):
    data = {}
    def ingest(path, replace_code=False):
        if not os.path.exists(path):
            return
        cur_code = None
        cleared = set()
        with open(path, "r", encoding="utf-8-sig") as f:
            for line in f:
                line = line.strip()
                if line.startswith("=== SERIAL BP-OSD BENCH:"):
                    m = re.search(r"BENCH:\s+(\S+)\s+\|\s+\[\[(\d+),\s*(\d+),\s*(\d+)\]\]\s+depth=(\d+)", line)
                    if m:
                        name = m.group(1)
                        n, k, d, depth = int(m.group(2)), int(m.group(3)), int(m.group(4)), int(m.group(5))
                        cur_code = name
                        if replace_code and cur_code not in cleared:
                            data[cur_code] = {"n": n, "k": k, "d": d, "depth": depth, "pts": {}}
                            cleared.add(cur_code)
                        elif cur_code not in data:
                            data[cur_code] = {"n": n, "k": k, "d": d, "depth": depth, "pts": {}}
                elif cur_code and re.match(r"^0\.\d+", line):
                    parts = line.split()
                    p = round(float(parts[0]), 6)
                    fails = int(parts[1])
                    shots = int(parts[2])
                    if p in data[cur_code]["pts"]:
                        prev = data[cur_code]["pts"][p]
                        fails += prev["fails"]
                        shots += prev["shots"]
                    p_blk = fails / shots if shots > 0 else 0.0
                    p_rnd = 1.0 - (1.0 - p_blk) ** (1.0 / 6.0) if p_blk < 1.0 else 1.0
                    p_krnd = p_rnd / data[cur_code]["k"]
                    data[cur_code]["pts"][p] = {
                        "fails": fails, "shots": shots,
                        "p_blk": p_blk, "p_rnd": p_rnd, "p_krnd": p_krnd,
                    }
    for path in paths:
        ingest(path, replace_code=False)
    for path in (override_paths or []):
        ingest(path, replace_code=True)
    return data


def wilson_ci(fails, shots, z=1.96):
    if shots == 0:
        return 0.0, 0.0
    p = fails / shots
    denom = 1 + z * z / shots
    center = (p + z * z / (2 * shots)) / denom
    half = z * np.sqrt((p * (1 - p) + z * z / (4 * shots)) / shots) / denom
    return max(0.0, center - half), min(1.0, center + half)


def make_fig1():
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 5.4))

    pub_w5 = [(30, 4, 5), (48, 4, 7), (96, 4, 10), (140, 6, 10)]
    our_w5_lp8 = [(200, 8, 10), (220, 8, 11), (240, 8, 12), (280, 8, 14), (300, 8, 15), (320, 8, 16), (360, 8, 18)]
    our_w5_other = [(60, 4, 8), (78, 4, 9), (132, 4, 12), (180, 4, 15), (192, 4, 16), (240, 4, 18), (360, 6, 19)]

    ax1.scatter([x[0] for x in pub_w5], [x[1]*x[2]**2/x[0] for x in pub_w5],
                s=85, marker="s", color="#6c757d", edgecolor="black", zorder=4, label="Published 2025–2026 Weight-5 SOTA")
    ax1.axhline(4.29, color="#6c757d", linestyle=":", linewidth=1.4, label="Prior Weight-5 Ceiling (Q = 4.29)")
    ax1.plot([x[0] for x in our_w5_lp8], [x[1]*x[2]**2/x[0] for x in our_w5_lp8],
             "-o", color="#d62728", linewidth=2.4, markersize=8, markeredgecolor="black", zorder=6,
             label="Our Depth-5 LP-2x2 Family [[20L, 8, L]]")
    ax1.scatter([x[0] for x in our_w5_other], [x[1]*x[2]**2/x[0] for x in our_w5_other],
                s=85, marker="^", color="#1f77b4", edgecolor="black", zorder=5,
                label="Our Compact / Non-Abelian / 2B-MB Weight-5")

    ax1.annotate("BB5 [[48,4,7]]", (48, 4.08), xytext=(42, 3.35), fontsize=8.5, color="#495057",
                 arrowprops=dict(arrowstyle="->", color="#6c757d", lw=0.8))
    ax1.annotate("Prior Best\n[[140,6,10]]", (140, 4.29), xytext=(110, 3.45), fontsize=8.5, color="#495057",
                 arrowprops=dict(arrowstyle="->", color="#6c757d", lw=0.8))
    ax1.annotate("[[60,4,8]]* (D=5)", (60, 4.27), xytext=(52, 4.75), fontsize=8.8, fontweight="bold", color="#1f77b4",
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9))
    ax1.annotate("[[192,4,16]] (D=5)", (192, 5.33), xytext=(145, 5.75), fontsize=8.8, fontweight="bold", color="#1f77b4",
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.9))
    ax1.annotate("[[220,8,11]]* (Exact! Q=4.40)", (220, 4.40), xytext=(246, 4.10), fontsize=8.4, fontweight="bold", color="#b01010",
                 arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.9))
    ax1.annotate("[[240,8,12]] (D=5)", (240, 4.80), xytext=(255, 4.65), fontsize=8.5, color="#d62728",
                 arrowprops=dict(arrowstyle="->", color="#d62728", lw=0.8))
    ax1.annotate("[[300,8,15]]\n(D=5)", (300, 6.00), xytext=(265, 6.42), fontsize=8.5, color="#d62728")
    ax1.annotate("[[360,8,18]] (D=5)\nQ = 7.20 (+68%!)", (360, 7.20), xytext=(255, 7.25),
                 fontsize=9.2, fontweight="bold", color="#b01010",
                 arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2))
    ax1.annotate("[[360,6,19]]\n(NA-2BGA)", (360, 6.02), xytext=(312, 5.35), fontsize=8.5, color="#1f77b4",
                 arrowprops=dict(arrowstyle="->", color="#1f77b4", lw=0.8))

    ax1.set_title("A. Weight-5 qLDPC Efficiency Frontier ($w = 5, \\mathrm{deg} = 5$)")
    ax1.set_xlabel("Physical Data Qubits ($n$)")
    ax1.set_ylabel("Encoding Efficiency $Q = k d^2 / n$")
    ax1.set_xlim(15, 395); ax1.set_ylim(2.8, 7.9)
    ax1.legend(loc="lower right", framealpha=0.92)

    pub_mirror = [(36, 6, 6), (48, 8, 6), (60, 4, 10), (85, 8, 9)]
    pub_css6 = [(72, 12, 6), (120, 8, 12), (144, 12, 12), (210, 10, 16), (288, 12, 18)]
    our_noncss6 = [(120, 8, 12), (126, 6, 14), (168, 7, 16), (180, 4, 22), (216, 8, 18), (225, 10, 15), (378, 10, 23)]
    our_na6 = [(196, 12, 14), (360, 12, 22), (378, 24, 16)]

    ax2.scatter([x[0] for x in pub_mirror], [x[1]*x[2]**2/x[0] for x in pub_mirror],
                s=85, marker="s", color="#9467bd", edgecolor="black", zorder=4, label="Published Non-CSS Mirror (2026, w=6)")
    ax2.scatter([x[0] for x in pub_css6], [x[1]*x[2]**2/x[0] for x in pub_css6],
                s=75, marker="D", color="#6c757d", alpha=0.85, edgecolor="black", zorder=3, label="Published CSS w=6 (IBM Gross / Toric)")
    ax2.scatter([x[0] for x in our_noncss6], [x[1]*x[2]**2/x[0] for x in our_noncss6],
                s=110, marker="*", color="#e377c2", edgecolor="black", zorder=6, label="Our Proven Non-CSS 2B-MB & 3B-MB (w=6)")
    ax2.scatter([x[0] for x in our_na6], [x[1]*x[2]**2/x[0] for x in our_na6],
                s=85, marker="^", color="#2ca02c", edgecolor="black", zorder=5, label="Our New CSS LP-2x2 / Non-Abelian (w=6)")
    ax2.axhline(7.62, color="#9467bd", linestyle=":", linewidth=1.3, label="Prior Non-CSS w=6 Ceiling (Q = 7.62)")

    ax2.annotate("Mirror [[85,8,9]]\n(2026 best)", (85, 7.62), xytext=(30, 9.0), fontsize=8.3, color="#6a3d9a",
                 arrowprops=dict(arrowstyle="->", color="#9467bd", lw=0.8))
    ax2.annotate("IBM Gross\n[[144,12,12]]", (144, 12.0), xytext=(88, 13.4), fontsize=8.5, color="#495057",
                 arrowprops=dict(arrowstyle="->", color="#6c757d", lw=0.8))
    ax2.annotate("2B-MB [[168,7,16]]\n(Non-CSS, odd k=7)", (168, 10.67), xytext=(158, 8.2), fontsize=8.4, fontweight="bold", color="#b02080",
                 arrowprops=dict(arrowstyle="->", color="#e377c2", lw=0.9))
    ax2.annotate("3B-MB [[216,8,18]]\n(Non-CSS, Q=12.0)", (216, 12.0), xytext=(218, 10.3), fontsize=8.6, fontweight="bold", color="#b02080",
                 arrowprops=dict(arrowstyle="->", color="#e377c2", lw=0.9))
    ax2.annotate("3B-MB [[378,10,23]]\n(Non-CSS, Q=13.99)", (378, 13.99), xytext=(275, 14.3), fontsize=8.6, fontweight="bold", color="#b02080",
                 arrowprops=dict(arrowstyle="->", color="#e377c2", lw=0.9))
    ax2.annotate("NA-2BGA [[378,24,16]]\n(Q=16.25)", (378, 16.25), xytext=(248, 16.6), fontsize=8.6, fontweight="bold", color="#1b7a1b",
                 arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=0.9))
    ax2.annotate("LP-2x2 [[196,12,14]]", (196, 12.0), xytext=(175, 13.8), fontsize=8.3, color="#1b7a1b",
                 arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=0.8))

    ax2.set_title("B. Weight-6 Non-CSS (2B-MB / 3B-MB) & Non-Abelian Frontier")
    ax2.set_xlabel("Physical Data Qubits ($n$)")
    ax2.set_ylabel("Encoding Efficiency $Q = k d^2 / n$")
    ax2.set_xlim(15, 405); ax2.set_ylim(5.0, 17.8)
    ax2.legend(loc="lower right", framealpha=0.92, fontsize=8.2)

    fig.tight_layout()
    save_both(fig, "fig1_pareto_frontier")


def make_fig2(bench):
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.8, 5.6))

    plot_specs = [
        ("surface_49_1_7.json", "Surface [[49,1,7]] (w=4, D=4)", "#7f7f7f", "--", "s", 1.7),
        ("surface_121_1_11.json", "Surface [[121,1,11]] (w=4, D=4)", "#2b2b2b", "--", "D", 1.9),
        ("ibm_half_gross_72_12_6.json", "IBM Half-Gross [[72,12,6]] (w=6, D=7)", "#ff7f0e", ":", "^", 1.8),
        ("ibm_gross_144_12_12.json", "IBM Gross [[144,12,12]] (w=6, D=7, Nature '24)", "#1f77b4", "-.", "o", 2.4),
        ("w5_rank18_2B-MB_Z5xZ6_n60_k4_d8.json", "Ours: [[60,4,8]]* (w=5, Zero-Idle D=5)", "#17becf", "-", "v", 2.2),
        ("w5_rank40_LP-2x2_Z50_n200_k8_d10.json", "Ours: [[200,8,10]]* (w=5, Zero-Idle D=5)", "#d62728", "-", "o", 2.6),
        ("v2w5_rank02_LP-2x2_Z5xZ12_n240_k8_d12.json", "Ours: [[240,8,12]] (w=5, Zero-Idle D=5)", "#8b0000", "-", "*", 2.8),
        ("v3w5_rank01_LP-2x2_Z90_n360_k8_d18.json", "Ours: [[360,8,18]] (w=5, Zero-Idle D=5)", "#2ca02c", "-", "P", 2.5),
        ("w6_rank14_2B-MB_Z2xZ2xZ15_n120_k8_d12.json", "Ours: Non-CSS 2B-MB [[120,8,12]] (w=6, D=7)", "#9467bd", "-", "X", 2.2),
    ]

    p_ref = np.linspace(0.0014, 0.0085, 50)
    ax1.plot(p_ref * 100, p_ref, color="#cccccc", linestyle=":", linewidth=1.2, label="Unencoded physical $P_L = p$")

    for key, label, col, ls, mk, lw in plot_specs:
        if key not in bench:
            continue
        rec = bench[key]
        k = rec["k"]
        ps, ys, ylo, yhi = [], [], [], []
        for p in sorted(rec["pts"].keys()):
            pt = rec["pts"][p]
            if pt["fails"] > 0:
                ps.append(p * 100.0)
                ys.append(pt["p_krnd"])
                lo_b, hi_b = wilson_ci(pt["fails"], pt["shots"])
                lo_r = (1.0 - (1.0 - lo_b) ** (1.0 / 6.0)) / k if lo_b < 1.0 else 1.0 / k
                hi_r = (1.0 - (1.0 - hi_b) ** (1.0 / 6.0)) / k if hi_b < 1.0 else 1.0 / k
                ylo.append(max(1e-8, pt["p_krnd"] - lo_r))
                yhi.append(max(1e-8, hi_r - pt["p_krnd"]))
        if ps:
            ms = 9 if mk == "*" else 6.2
            ax1.errorbar(ps, ys, yerr=[ylo, yhi], label=label, color=col, linestyle=ls,
                         marker=mk, linewidth=lw, markersize=ms, capsize=2.3, alpha=0.95)

    ax1.set_yscale("log")
    ax1.set_xlabel("Physical Circuit-Level Depolarizing Noise Rate $p$ (%)")
    ax1.set_ylabel("Logical Error Rate per Qubit per Round $P_L / (k \\cdot \\mathrm{round})$")
    ax1.set_title("A. Calibrated 6-Round Circuit-Level Noise (Serial BP-OSD)")
    ax1.set_xlim(0.13, 0.85)
    ax1.set_ylim(3.5e-7, 2.5e-2)
    ax1.legend(loc="lower right", fontsize=7.4, framealpha=0.93, borderpad=0.35, labelspacing=0.28)

    if "ibm_gross_144_12_12.json" in bench and "w5_rank40_LP-2x2_Z50_n200_k8_d10.json" in bench:
        y_gr = bench["ibm_gross_144_12_12.json"]["pts"][0.005]["p_krnd"]
        y_w5 = bench["w5_rank40_LP-2x2_Z50_n200_k8_d10.json"]["pts"][0.005]["p_krnd"]
        ax1.annotate("", xy=(0.50, y_w5), xytext=(0.50, y_gr),
                     arrowprops=dict(arrowstyle="<->", color="#d62728", lw=1.7))
        ax1.annotate(f"{y_gr/y_w5:.0f}x lower\nthan Gross!", xy=(0.50, np.sqrt(y_gr * y_w5)),
                     xytext=(0.538, 1.45e-4), color="#b01010", fontsize=8.8, fontweight="bold",
                     bbox=dict(boxstyle="round,pad=0.22", facecolor="white", edgecolor="#d62728", alpha=0.92),
                     arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.1))

    # Panel B: Overhead vs Protection at p = 0.6%
    p_slice = 0.006
    pts_b = []
    for key, label, col, ls, mk, lw in plot_specs:
        if key in bench and p_slice in bench[key]["pts"] and bench[key]["pts"][p_slice]["fails"] > 0:
            rec = bench[key]
            q_per_log = (2.0 * rec["n"]) / rec["k"]
            err = rec["pts"][p_slice]["p_krnd"]
            pts_b.append((q_per_log, err, rec["n"], rec["k"], rec["d"], rec["depth"], col, mk))

    label_pos = {
        49:  (66.0,  1.85e-3, True),
        121: (125.0, 4.95e-4, True),
        72:  (14.5,  3.15e-3, False),
        144: (10.2,  1.22e-3, True),
        120: (35.5,  2.15e-3, True),
        60:  (10.8,  5.00e-4, True),
        200: (58.0,  1.25e-4, False),
        240: (72.0,  4.20e-5, False),
    }

    for qpl, err, n, k, d, dp, col, mk in pts_b:
        ms = 170 if mk == "*" else 110
        ax2.scatter([qpl], [err], s=ms, color=col, marker=mk, edgecolor="black", zorder=5)
        star = "*" if n in (60, 200) else ""
        short = f"[[{n},{k},{d}]]{star} (D={dp})"
        tx, ty, use_arrow = label_pos.get(n, (qpl * 1.1, err * 1.0, False))
        kw = dict(arrowprops=dict(arrowstyle="->", color=col, lw=0.9)) if use_arrow else {}
        ax2.annotate(short, (qpl, err), xytext=(tx, ty), fontsize=8.4,
                     fontweight="bold" if dp == 5 else "normal", color=col, **kw)

    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlabel("Total Physical Qubits per Logical Qubit ($2n / k$, data + ancilla)")
    ax2.set_ylabel("Logical Error Rate per Qubit per Round at $p = 0.6\\%$")
    ax2.set_title("B. Overhead vs. Protection Trade-off at $p = 0.6\\%$ (Lower-Left = Best)")
    ax2.set_xlim(9, 320); ax2.set_ylim(1.5e-5, 6.5e-3)
    ax2.annotate("Better\n(Fewer Qubits &\nLower Error)", xy=(11.5, 2.2e-5), xytext=(17.5, 5.2e-5),
                 fontsize=9, fontweight="bold", color="#2ca02c",
                 arrowprops=dict(arrowstyle="->", color="#2ca02c", lw=1.6))

    fig.tight_layout()
    save_both(fig, "fig2_circuit_level_performance")


def make_fig3():
    with open("results/circuits/ibm_gross_144_12_12.json") as f:
        c_gross = json.load(f)
    with open("results/circuits/w5_200_8_10.json") as f:
        c_w5 = json.load(f)

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.2, 4.8))

    def draw_gantt(ax, circ, title, sample_qubits):
        D = circ["depth"]
        q_act = {q: {} for q in sample_qubits}
        for t, layer in enumerate(circ["layers"]):
            for c, q, p in layer:
                if q in q_act:
                    q_act[q][t] = p
        for row_i, q in enumerate(sample_qubits):
            for t in range(D):
                if t in q_act[q]:
                    p = q_act[q][t]
                    col = "#1f77b4" if p == 1 else ("#d62728" if p == 2 else "#9467bd")
                    txt = "CNOT (X)" if p == 1 else ("CZ (Z)" if p == 2 else "CY (Y)")
                    ax.add_patch(Rectangle((t + 0.06, row_i + 0.12), 0.88, 0.76, facecolor=col, edgecolor="black", alpha=0.88))
                    ax.text(t + 0.5, row_i + 0.5, txt, ha="center", va="center", color="white", fontsize=7.6, fontweight="bold")
                else:
                    ax.add_patch(Rectangle((t + 0.06, row_i + 0.12), 0.88, 0.76, facecolor="#f0f0f0", edgecolor="#999999", hatch="///", alpha=0.9))
                    ax.text(t + 0.5, row_i + 0.5, "IDLE", ha="center", va="center", color="#666666", fontsize=7.5, fontweight="bold")
        ax.set_xlim(0, 7.2); ax.set_ylim(0, len(sample_qubits))
        ax.set_xticks([t + 0.5 for t in range(D)])
        ax.set_xticklabels([f"Layer {t+1}" for t in range(D)])
        ax.set_yticks([i + 0.5 for i in range(len(sample_qubits))])
        ax.set_yticklabels([f"Data q{q}" for q in sample_qubits])
        ax.set_title(title)
        ax.grid(False)

    draw_gantt(ax1, c_gross, "A. IBM Gross [[144,12,12]] (Weight-6, Min Depth D = 7)\n1 Idle Layer/Qubit + Max Hook Weight = 3",
               [0, 1, 2, 3, 72, 73, 74, 75])
    draw_gantt(ax2, c_w5, "B. Our LP-2x2 Family [[20L, 8, L]] (Weight-5, Zero-Idle Depth D = 5)\n0 Idle Layers + 29% Shallower + Max Hook Weight = 2!",
               [0, 1, 50, 51, 100, 101, 150, 151])

    fig.tight_layout()
    save_both(fig, "fig3_zero_idle_schedule")


def make_fig4_biplanar_and_scaling(bench):
    """
    Figure 4:
      Panel A: Exact Zero-Crossing Biplanar (Thickness = 2) Hardware Layout of LP-2x2 (Theorem 5):
               Planar Layer 1 (deg-2 cycles) vs Planar Layer 2 (deg-3 circular prism C_{2L} [] K_2)
      Panel B: Log-Log Power-Law Scaling Fit (Merged High-Shot Dataset up to 50,000 shots/pt)
               comparing empirical circuit-level scaling slopes alpha of IBM Gross vs our D=5 codes!
    """
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.4))

    # --- Panel A: Exact 2D Zero-Crossing Biplanar Schematic (Theorem 5) ---
    ax1.set_aspect("equal")
    ax1.axis("off")
    ax1.set_title("A. Universal Biplanar (Thickness-2) Layout of LP-2x2 (Theorem 3)\nZero Crossings in Both Layers (Deg 2 + Deg 3 = 5 < IBM Gross 3+3)")

    # Draw Planar Layer 2: Circular Prism C_{12} [] K_2 on the RIGHT half (cx = 2.6)
    cx2, cy2 = 2.45, 0.0
    m_pts = 12  # represents a 2L=12 prism component (6 X/Z checks + 6 data qubits per ring)
    r_in, r_out = 0.95, 1.65
    angles = np.linspace(0, 2 * np.pi, m_pts, endpoint=False)
    for i in range(m_pts):
        j = (i + 1) % m_pts
        x1i, y1i = cx2 + r_in * np.cos(angles[i]), cy2 + r_in * np.sin(angles[i])
        x1j, y1j = cx2 + r_in * np.cos(angles[j]), cy2 + r_in * np.sin(angles[j])
        x2i, y2i = cx2 + r_out * np.cos(angles[i]), cy2 + r_out * np.sin(angles[i])
        x2j, y2j = cx2 + r_out * np.cos(angles[j]), cy2 + r_out * np.sin(angles[j])
        # B-edges (rings) in blue/red, A_off rungs in dark purple
        ax1.plot([x1i, x1j], [y1i, y1j], color="#1f77b4", lw=2.0, zorder=2)
        ax1.plot([x2i, x2j], [y2i, y2j], color="#d62728", lw=2.0, zorder=2)
        ax1.plot([x1i, x2i], [y1i, y2i], color="#6a3d9a", lw=1.7, ls="-", zorder=2)

    for i in range(m_pts):
        x1i, y1i = cx2 + r_in * np.cos(angles[i]), cy2 + r_in * np.sin(angles[i])
        x2i, y2i = cx2 + r_out * np.cos(angles[i]), cy2 + r_out * np.sin(angles[i])
        # Alternate data (circle) and ancilla (square) around each bipartite cycle!
        if i % 2 == 0:
            ax1.scatter([x1i], [y1i], s=75, color="#1f77b4", marker="s", edgecolor="black", zorder=4)  # X0 check
            ax1.scatter([x2i], [y2i], s=75, color="#ffdd77", marker="o", edgecolor="black", zorder=4)  # Q1 data
        else:
            ax1.scatter([x1i], [y1i], s=75, color="#ffdd77", marker="o", edgecolor="black", zorder=4)  # Q2 data
            ax1.scatter([x2i], [y2i], s=75, color="#d62728", marker="s", edgecolor="black", zorder=4)  # Z1 check

    ax1.text(cx2, -2.08, "Planar Layer 2 (Degree 3)\nDisjoint Prisms $C_{2L} \\times K_2$\n($B$-rings + $A_{\\mathrm{off}}$ radial rungs)",
             ha="center", va="top", fontsize=8.8, fontweight="bold", color="#333333")

    # Draw Planar Layer 1: Disjoint Degree-2 Cycles on the LEFT half (cx = -1.65)
    for idx, (cx1, cy1, lbl, col) in enumerate([(-1.75, 0.92, "$A_{00}$ cycle\n($X_0 - Q_0$)", "#1f77b4"),
                                                 (-1.75, -0.92, "$A_{00}^T$ cycle\n($Z_0 - Q_2$)", "#d62728")]):
        rr = 0.68
        ang1 = np.linspace(0, 2 * np.pi, 10, endpoint=False)
        xs = cx1 + rr * np.cos(ang1)
        ys = cy1 + rr * np.sin(ang1)
        for i in range(10):
            j = (i + 1) % 10
            ax1.plot([xs[i], xs[j]], [ys[i], ys[j]], color=col, lw=2.1, zorder=2)
        for i in range(10):
            if i % 2 == 0:
                ax1.scatter([xs[i]], [ys[i]], s=65, color=col, marker="s", edgecolor="black", zorder=4)
            else:
                ax1.scatter([xs[i]], [ys[i]], s=65, color="#ffdd77", marker="o", edgecolor="black", zorder=4)
        ax1.text(cx1, cy1, lbl, ha="center", va="center", fontsize=7.7, fontweight="bold", color=col)

    ax1.text(-1.75, -2.08, "Planar Layer 1 (Degree 2)\nDisjoint Simple Even Cycles\n(Diagonal $A_{00}, A_{11}$ edges)",
             ha="center", va="top", fontsize=8.8, fontweight="bold", color="#333333")

    # Small legend elements inside Panel A
    ax1.scatter([-0.2], [1.75], s=70, color="#ffdd77", marker="o", edgecolor="black")
    ax1.text(-0.02, 1.75, "Data qubit", va="center", fontsize=8.3)
    ax1.scatter([-0.2], [1.45], s=65, color="#1f77b4", marker="s", edgecolor="black")
    ax1.text(-0.02, 1.45, "X-ancilla", va="center", fontsize=8.3)
    ax1.scatter([-0.2], [1.15], s=65, color="#d62728", marker="s", edgecolor="black")
    ax1.text(-0.02, 1.15, "Z-ancilla", va="center", fontsize=8.3)
    ax1.text(-0.15, 0.25, "+\nThickness = 2\n(0 crossings!)", ha="center", va="center", fontsize=9.2,
             fontweight="bold", color="#2ca02c",
             bbox=dict(boxstyle="round,pad=0.3", facecolor="#f4fbf4", edgecolor="#2ca02c"))
    ax1.set_xlim(-2.9, 4.4); ax1.set_ylim(-2.65, 2.15)

    # --- Panel B: Log-Log Power-Law Scaling Fit on High-Shot Dataset ---
    fit_specs = [
        ("ibm_gross_144_12_12.json", "IBM Gross [[144,12,12]] (D=7)", "#1f77b4", "o", "-.", 0.0024, 0.0065),
        ("w5_rank18_2B-MB_Z5xZ6_n60_k4_d8.json", "Ours: [[60,4,8]]* (D=5)", "#17becf", "v", "-", 0.0014, 0.0065),
        ("w5_rank40_LP-2x2_Z50_n200_k8_d10.json", "Ours: [[200,8,10]]* (D=5)", "#d62728", "o", "-", 0.0029, 0.0082),
        ("v2w5_rank02_LP-2x2_Z5xZ12_n240_k8_d12.json", "Ours: [[240,8,12]] (D=5)", "#8b0000", "*", "-", 0.0034, 0.0082),
    ]

    for key, label, col, mk, ls, pmin, pmax in fit_specs:
        if key not in bench:
            continue
        rec = bench[key]
        k = rec["k"]
        ps, ys, ylo, yhi = [], [], [], []
        for p in sorted(rec["pts"].keys()):
            pt = rec["pts"][p]
            if pt["fails"] > 0 and pmin <= p <= pmax:
                ps.append(p * 100.0)
                ys.append(pt["p_krnd"])
                lo_b, hi_b = wilson_ci(pt["fails"], pt["shots"])
                lo_r = (1.0 - (1.0 - lo_b) ** (1.0 / 6.0)) / k if lo_b < 1.0 else 1.0 / k
                hi_r = (1.0 - (1.0 - hi_b) ** (1.0 / 6.0)) / k if hi_b < 1.0 else 1.0 / k
                ylo.append(max(1e-8, pt["p_krnd"] - lo_r))
                yhi.append(max(1e-8, hi_r - pt["p_krnd"]))
        if len(ps) >= 3:
            # Weighted / OLS log-log power-law fit: log10(y) = alpha * log10(p) + c
            slope, intercept = np.polyfit(np.log10(ps), np.log10(ys), 1)
            p_line = np.linspace(min(ps) * 0.92, max(ps) * 1.04, 60)
            y_line = 10 ** (slope * np.log10(p_line) + intercept)
            ms = 9.5 if mk == "*" else 6.5
            ax2.errorbar(ps, ys, yerr=[ylo, yhi], fmt=mk, color=col, markersize=ms, capsize=2.5,
                         label=f"{label}: slope $\\alpha = {slope:.2f}$", zorder=5)
            ax2.plot(p_line, y_line, linestyle=ls, color=col, lw=1.9, alpha=0.85, zorder=4)

    ax2.set_xscale("log"); ax2.set_yscale("log")
    ax2.set_xlabel("Physical Circuit-Level Depolarizing Noise Rate $p$ (%) [Log Scale]")
    ax2.set_ylabel("Logical Error Rate per Qubit per Round $P_L / (k \\cdot \\mathrm{round})$")
    ax2.set_title("B. Low-Noise Power-Law Error Suppression (Up to 50k Shots/Pt)")
    ax2.set_xlim(0.13, 0.90); ax2.set_ylim(4e-7, 2.5e-2)
    ax2.set_xticks([0.15, 0.2, 0.3, 0.4, 0.5, 0.6, 0.8])
    ax2.set_xticklabels(["0.15", "0.20", "0.30", "0.40", "0.50", "0.60", "0.80"])
    ax2.legend(loc="upper left", fontsize=8.2, framealpha=0.93)

    fig.tight_layout()
    save_both(fig, "fig4_biplanar_and_scaling")


if __name__ == "__main__":
    bench = parse_bench_files(
        [
            "results/benchmarks/final_ft_bench.txt",
            "results/benchmarks/low_p_deep_bench.txt",
        ],
        override_paths=["results/benchmarks/canonical_baselines_bench.txt"],
    )
    print("=== MERGED HIGH-SHOT BENCHMARK SUMMARY ===")
    for k in ["ibm_gross_144_12_12.json", "w5_rank18_2B-MB_Z5xZ6_n60_k4_d8.json",
              "w5_rank40_LP-2x2_Z50_n200_k8_d10.json", "v2w5_rank02_LP-2x2_Z5xZ12_n240_k8_d12.json"]:
        if k in bench:
            print(f"\n[{k}]")
            for p in sorted(bench[k]["pts"].keys()):
                pt = bench[k]["pts"][p]
                print(f"  p={p:.4f}: {pt['fails']:5d}/{pt['shots']:5d} -> P_L/(k*rnd)={pt['p_krnd']:.3e}")
    make_fig1()
    make_fig2(bench)
    make_fig3()
    make_fig4_biplanar_and_scaling(bench)
