"""Turn simulation stats into a threshold plot, a scaling-law fit and a qubit-footprint table.

Steps:
1. Convert each shot's logical error rate (d rounds) into a per-round rate.
2. Estimate the threshold from where curves of neighbouring distances cross.
3. Fit the standard below-threshold ansatz  p_L(p, d) = A * (p / p_th) ** ((d + 1) / 2).
4. Use the fit to pick the code distance, and so the physical-qubit count, that a
   workload of Q logical qubits running R rounds needs to stay inside an error budget.

Usage:
    python src/analyze.py --stats results/stats.csv --outdir results
"""
import argparse
import math
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import sinter
from scipy.optimize import curve_fit


def per_round(shot_rate, rounds):
    """Probability of a logical error per round, given the probability per d-round shot."""
    return 1 - (1 - shot_rate) ** (1 / rounds)


def load(path):
    rows = defaultdict(dict)  # d -> p -> (per-round rate, shots, errors)
    for s in sinter.read_stats_from_csv_files(path):
        d, p, r = s.json_metadata["d"], s.json_metadata["p"], s.json_metadata["r"]
        if s.errors == 0:
            continue
        rows[d][p] = (per_round(s.errors / s.shots, r), s.shots, s.errors)
    return rows


def crossings(rows):
    """Physical error rate where the curves for d and d+2 cross (log-log interpolation)."""
    out = []
    ds = sorted(rows)
    for d1, d2 in zip(ds, ds[1:]):
        ps = sorted(set(rows[d1]) & set(rows[d2]))
        diff = [math.log(rows[d2][p][0]) - math.log(rows[d1][p][0]) for p in ps]
        for (pa, fa), (pb, fb) in zip(zip(ps, diff), zip(ps[1:], diff[1:])):
            if fa < 0 <= fb:
                t = -fa / (fb - fa)
                out.append((d1, d2, math.exp(math.log(pa) + t * (math.log(pb) - math.log(pa)))))
    return out


def ansatz(X, log_a, p_th):
    p, d = X
    return log_a + (d + 1) / 2 * np.log(p / p_th)


def fit(rows, p_max):
    """Fit the ansatz to points well below threshold, in log space, weighting by counts."""
    P, D, Y, W = [], [], [], []
    for d, by_p in rows.items():
        for p, (rate, shots, errors) in by_p.items():
            if p <= p_max and errors >= 10:
                P.append(p); D.append(d); Y.append(math.log(rate)); W.append(1 / math.sqrt(errors))
    (log_a, p_th), cov = curve_fit(ansatz, (np.array(P), np.array(D)), np.array(Y),
                                   p0=(math.log(0.1), 0.01), sigma=np.array(W))
    return math.exp(log_a), p_th, np.sqrt(np.diag(cov)), len(P)


def footprint(A, p_th, p_phys, logical_qubits, rounds, budget):
    """Smallest odd distance d with Q * R * p_L(d) <= budget, and the qubits it costs."""
    for d in range(3, 101, 2):
        p_l = A * (p_phys / p_th) ** ((d + 1) / 2)
        if logical_qubits * rounds * p_l <= budget:
            per_patch = 2 * d * d - 1  # rotated surface code: d^2 data + d^2 - 1 measure qubits
            return d, p_l, per_patch, per_patch * logical_qubits
    return None


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stats", default="results/stats.csv")
    ap.add_argument("--outdir", default="results")
    ap.add_argument("--fit-p-max", type=float, default=0.004,
                    help="only fit points at or below this physical error rate (well under threshold)")
    args = ap.parse_args()
    rows = load(args.stats)

    # 1. Threshold plot with binomial error bars (per-round rates)
    fig, ax = plt.subplots(figsize=(7, 5))
    sinter.plot_error_rate(
        ax=ax,
        stats=sinter.read_stats_from_csv_files(args.stats),
        x_func=lambda s: s.json_metadata["p"],
        group_func=lambda s: f"d = {s.json_metadata['d']:2d}",  # pad so the legend sorts 3, 5, ... 11
        failure_units_per_shot_func=lambda s: s.json_metadata["r"],
    )
    cross = crossings(rows)
    p_cross = float(np.median([c[2] for c in cross])) if cross else None
    if p_cross:
        ax.axvline(p_cross, color="grey", ls="--", lw=1)
        ax.text(p_cross * 0.97, 0.05, f"curves cross ≈ {p_cross:.1%}", color="grey", ha="right",
                transform=ax.get_xaxis_transform())
    ax.loglog()
    ax.set_xlabel("Physical error rate p (circuit-level depolarizing)")
    ax.set_ylabel("Logical error rate per round")
    ax.set_title("Rotated surface code memory, MWPM decoding (Stim + PyMatching)")
    ax.grid(which="both", alpha=0.3)
    ax.legend(loc="upper left")
    fig.tight_layout()
    fig.savefig(f"{args.outdir}/threshold.png", dpi=150)

    # 2. Scaling-law fit and error-suppression factor Lambda
    A, p_th, err, n = fit(rows, args.fit_p_max)
    lam = {}
    for p in (0.002, 0.003):
        ds = sorted(d for d in rows if p in rows[d])
        lam[p] = [rows[a][p][0] / rows[b][p][0] for a, b in zip(ds, ds[1:])]

    # 3. Footprint for illustrative workloads
    workloads = [
        ("100 logical qubits, 10^6 rounds", 100, 1e6),
        ("100 logical qubits, 10^9 rounds", 100, 1e9),
        ("1,000 logical qubits, 10^10 rounds", 1000, 1e10),
    ]
    budget = 0.01
    lines = []
    for p_phys in (1e-3, 5e-4):
        for name, q, r in workloads:
            res = footprint(A, p_th, p_phys, q, r, budget)
            if res:
                d, p_l, per, total = res
                lines.append(f"| {p_phys:g} | {name} | {d} | {p_l:.1e} | {per:,} | {total:,} |")

    with open(f"{args.outdir}/summary.md", "w") as f:
        f.write("# Results\n\n")
        f.write("## Threshold\n\n")
        f.write("Crossing points of neighbouring distances (per-round logical error rate):\n\n")
        f.write("| Distances | Crossing p |\n|---|---|\n")
        for d1, d2, pc in cross:
            f.write(f"| {d1} vs {d2} | {pc:.3%} |\n")
        f.write(f"\nMedian crossing: **{p_cross:.2%}**. The crossing drifts with distance because of "
                "finite-size effects; larger distances give a better estimate.\n\n")
        f.write("## Scaling-law fit\n\n")
        f.write(f"Fit of p_L = A (p / p_th)^((d+1)/2) to {n} points with p <= {args.fit_p_max}:\n\n")
        f.write(f"- A = {A:.4f} (± {A * err[0]:.4f})\n- p_th = {p_th:.3%} (± {err[1]:.3%})\n\n")
        f.write("The fitted p_th comes from the below-threshold slope, so it need not equal the crossing point.\n\n")
        f.write("Error-suppression factor Lambda = p_L(d) / p_L(d+2):\n\n")
        for p, v in lam.items():
            f.write(f"- p = {p}: " + ", ".join(f"{x:.2f}" for x in v) + "\n")
        f.write("\n## Qubit footprint from the fit\n\n")
        f.write(f"Smallest distance keeping Q x R x p_L below a total failure budget of {budget:.0%}, "
                "and the physical qubits for the data patches alone:\n\n")
        f.write("| Physical p | Workload | Distance | p_L per round | Qubits per logical | Total physical qubits |\n")
        f.write("|---|---|---|---|---|---|\n")
        f.write("\n".join(lines) + "\n\n")
        f.write("Caveats: p = 0.001 and 0.0005 lie below the simulated range, so these rows extrapolate the fit. "
                "The count covers memory patches only. It leaves out routing space, magic-state factories "
                "and decoder latency, which full estimators (Azure Quantum Resource Estimator, Qualtran) add.\n")
    print(open(f"{args.outdir}/summary.md").read())


if __name__ == "__main__":
    main()
