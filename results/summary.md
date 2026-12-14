# Results

## Threshold

Crossing points of neighbouring distances (per-round logical error rate):

| Distances | Crossing p |
|---|---|
| 7 vs 9 | 1.152% |
| 9 vs 11 | 1.058% |

Median crossing: **1.11%**. The crossing drifts with distance because of finite-size effects; larger distances give a better estimate.

## Scaling-law fit

Fit of p_L = A (p / p_th)^((d+1)/2) to 15 points with p <= 0.004:

- A = 0.0238 (± 0.0005)
- p_th = 0.991% (± 0.006%)

The fitted p_th comes from the below-threshold slope, so it need not equal the crossing point.

Error-suppression factor Lambda = p_L(d) / p_L(d+2):

- p = 0.002: 4.85, 5.21, 5.57, 6.02
- p = 0.003: 3.28, 3.28, 3.42, 2.95

## Qubit footprint from the fit

Smallest distance keeping Q x R x p_L below a total failure budget of 1%, and the physical qubits for the data patches alone:

| Physical p | Workload | Distance | p_L per round | Qubits per logical | Total physical qubits |
|---|---|---|---|---|---|
| 0.001 | 100 logical qubits, 10^6 rounds | 17 | 2.6e-11 | 577 | 57,700 |
| 0.001 | 100 logical qubits, 10^9 rounds | 23 | 2.6e-14 | 1,057 | 105,700 |
| 0.001 | 1,000 logical qubits, 10^10 rounds | 27 | 2.7e-16 | 1,457 | 1,457,000 |
| 0.0005 | 100 logical qubits, 10^6 rounds | 13 | 2.0e-11 | 337 | 33,700 |
| 0.0005 | 100 logical qubits, 10^9 rounds | 17 | 5.0e-14 | 577 | 57,700 |
| 0.0005 | 1,000 logical qubits, 10^10 rounds | 21 | 1.3e-16 | 881 | 881,000 |

Caveats: p = 0.001 and 0.0005 lie below the simulated range, so these rows extrapolate the fit. The count covers memory patches only. It leaves out routing space, magic-state factories and decoder latency, which full estimators (Azure Quantum Resource Estimator, Qualtran) add.
