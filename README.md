# Surface-code threshold and qubit footprint

Circuit-level simulation of the rotated surface code with Stim, decoded with minimum-weight perfect matching (PyMatching). The results then feed a simple qubit-footprint model.

## What it does

1. **Simulate** memory experiments for code distances 3–11 over physical error rates 0.2%–1.2%. The noise is uniform depolarizing after every gate, plus measurement and reset flips. Each experiment runs d rounds of syndrome extraction (`src/simulate.py`, using `sinter` for parallel sampling).
2. **Estimate the threshold** from where curves for neighbouring distances cross, after converting each shot's error rate into a per-round rate.
3. **Fit the below-threshold scaling law** p_L = A (p / p_th)^((d+1)/2), and report the error-suppression factor Λ = p_L(d) / p_L(d+2).
4. **Estimate footprint.** Use the fit to find the code distance, and the physical qubits, that a workload of Q logical qubits running for R rounds needs to stay inside a 1% failure budget (`src/analyze.py`).

## Results

![threshold](results/threshold.png)

- The per-round curves cross at about **1.1%** (d = 7/9 and 9/11). The scaling-law fit gives p_th ≈ **0.99%**. Both are in line with the roughly 1% usually reported for this noise model and decoder.
- At p = 0.2%, each increase in distance by 2 suppresses logical errors by **Λ ≈ 5–6**.
- Example: at p = 0.1%, 100 logical qubits running 10^9 rounds need distance 23, which is about 1,057 physical qubits per logical qubit and about 106,000 in total.

See `results/summary.md` for all numbers.

## Limitations

- **Memory only.** No logical gates, lattice surgery or magic-state distillation.
- **Simple noise model.** Uniform depolarizing noise, not a model of any specific hardware (e.g. SI1000).
- **Extrapolation.** The footprint rows at p = 0.1% and 0.05% extrapolate the fit below the simulated range.
- **Data patches only.** The qubit counts leave out routing space and magic-state factories. Full estimators such as the Microsoft resource estimator (`qdk.qre`) and Qualtran include them.

## Run it

With [uv](https://docs.astral.sh/uv/) (versions pinned in `uv.lock`):

```bash
uv sync
uv run src/simulate.py --distances 3 5 7 9 11 --max-shots 1000000 --max-errors 5000   # ~3 min on 2 cores
uv run src/analyze.py
```

Or with pip: `pip install -r requirements.txt` (exported from the lockfile with `uv export --format requirements-txt --no-hashes -o requirements.txt`), then run the scripts with `python`.

## References

- C. Gidney, "Stim: a fast stabilizer circuit simulator," *Quantum* 5, 497 (2021).
- O. Higgott & C. Gidney, "Sparse Blossom: correcting a million errors per core second with minimum-weight matching," arXiv:2303.15933 (2023).
- A. Fowler et al., "Surface codes: Towards practical large-scale quantum computation," *Phys. Rev. A* 86, 032324 (2012).
