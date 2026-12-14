"""Simulate rotated surface-code memory experiments and record logical error rates.

Noise model: uniform circuit-level depolarizing noise of strength p
(after every Clifford gate, on data qubits before each round, on measurements
and on resets). Decoder: minimum-weight perfect matching (PyMatching).

Usage:
    python src/simulate.py --out results/stats.csv
"""
import argparse

import sinter
import stim


def make_tasks(distances, error_rates, basis="z"):
    for d in distances:
        for p in error_rates:
            circuit = stim.Circuit.generated(
                f"surface_code:rotated_memory_{basis}",
                distance=d,
                rounds=d,  # d rounds of syndrome extraction, the standard choice
                after_clifford_depolarization=p,
                before_round_data_depolarization=p,
                before_measure_flip_probability=p,
                after_reset_flip_probability=p,
            )
            yield sinter.Task(circuit=circuit, json_metadata={"d": d, "p": p, "r": d, "b": basis})


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default="results/stats.csv")
    ap.add_argument("--distances", type=int, nargs="+", default=[3, 5, 7])
    ap.add_argument("--error-rates", type=float, nargs="+",
                    default=[0.002, 0.003, 0.004, 0.005, 0.006, 0.007, 0.008, 0.009, 0.010, 0.012])
    ap.add_argument("--max-shots", type=int, default=200_000)
    ap.add_argument("--max-errors", type=int, default=2_000)
    ap.add_argument("--workers", type=int, default=2)
    args = ap.parse_args()

    stats = sinter.collect(
        num_workers=args.workers,
        tasks=list(make_tasks(args.distances, args.error_rates)),
        decoders=["pymatching"],
        max_shots=args.max_shots,
        max_errors=args.max_errors,
        print_progress=False,
    )
    with open(args.out, "w") as f:
        print(sinter.CSV_HEADER, file=f)
        for s in stats:
            print(s.to_csv_line(), file=f)
    print(f"wrote {len(stats)} rows to {args.out}")


if __name__ == "__main__":
    main()
