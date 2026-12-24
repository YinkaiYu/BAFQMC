# Production resources and measured timings

`python3 reproduce.py` runs the **15-point main manuscript** BAFQMC/reference
calculation (Fig. 2: eight $`U`$-scan points and seven $`\Delta`$-scan points)
with the paper's parameters, then generates the processed data and
`figures/benchmark_combined.pdf`.
The default is one MPI rank, one numerical-library thread, and sequential cases.
Plan for **11–20 hours, 16 GiB RAM with at least 8 GiB available, and 8 GiB of
free disk** on a recent desktop (or **12–24 hours** if adding the seven
optional historical arXiv-v1 `U2 < 0` points via `--scope all`). The time is a
planning range assembled from the measurements below; the whole integrated
campaign has not been timed as one uninterrupted run. A slower processor or
filesystem can take longer.

Use `python3 reproduce.py --plan` to display this budget without starting a job.
The same estimate is printed before a production run. `--threads N` changes
the numerical-library thread count; the one-thread timing range should not be
divided by N because the stages scale differently.
Use `--scope main` (default), `--scope historical` (archived arXiv-v1 `U2 < 0`
provenance), or `--scope all` to select benchmark groups, and add `--model` to
restrict the solver.

## Measured evidence

Calibration measurements used an AMD Ryzen 5 9600X, Linux/WSL2, Intel Fortran
2025.2.1/MKL, and one MPI rank/thread. Python ED used QuSpin 1.0.1, NumPy 2.4.4,
SciPy 1.17.1, and Numba 0.65.1.

| Calculation | Measurement | Peak resident memory |
|---|---|---|
| Paired BAFQMC, Delta=0.2, beta=4 and Delta tau=0.01, 500 warmup iterations, 1000 bins | 46.38 s elapsed | 65 MiB |
| Paired ED, Delta=0.2, nmax=3, ncut=4, full 7297-state trace | 40.40 s elapsed | 3.01 GiB |
| Interaction-scan BAFQMC, U=0.25 (U1=0.25, U2=0), beta=4, 500 warmup iterations, 1000 bins | 5.47 s elapsed | 61 MiB |
| Historical number-conserving BAFQMC, U1=1, U2=-0.6, beta=1, 500 warmup iterations, 1000 bins | 2.29 s elapsed | 61 MiB |
| Original seven paired 100000-bin production chains | 12.20 h summed case elapsed time | Not recorded |
| Historical attractive-U2 ED, six completed shells | 243.5–289.3 s per point | Not recorded |

Multiplying the paired 1000-bin calibration by 100 gives a conservative
single-point estimate of 1.29 h because it also multiplies warmup overhead.
Seven such points give about 9 h. Together with the complete runs,
**9–13 h** is a useful budget for the paired BAFQMC stage on comparable hardware.
The seven dense paired ED calculations add approximately **5–10 minutes**.
For the eight main-text `U`-scan points, the calibration gives about **1.0–1.3 h**
of BAFQMC time, and number-conserving ED is dominated by the `U = 0.25`
seven-shell point (completed after about 67.5 minutes). Allow roughly
**2–4 hours for the main-text number-conserving part** (or **3–5 hours** if
including the seven optional historical `U2 < 0` points), including its ED stage.
The recalculated paired ED point reproduced the four stored reference values
to 5.3e-18 absolute accuracy.

## Number-conserving ED memory

The stored interacting references stop after 4–7 particle-number shells.
The largest required momentum block is at `U = 0.25` (input `U1=0.25, U2=0`):
dimension 9075 in shell 7.
Four complex128 matrices of this size occupy about 4.91 GiB; sparse operators,
Python, and numerical-library workspace require additional memory. This is why
the full campaign should have at least 8 GiB available, even though BAFQMC
itself uses far less memory.

The free `U = 0` (`U1=U2=0`) point is freshly evaluated with the analytic Bose
distribution, as in the paper. It does not launch an unnecessary truncated
many-body ED.
The supplied convergence policies and particle cutoffs are used for the
interacting points. Memory checks stop before an oversized dense solve; they do
not silently lower the particle cutoff.

## Storage and continuation

BAFQMC repeatedly appends to many small files. On WSL, run those writes in the
Linux filesystem rather than `/mnt/c`. The production driver automatically
creates Linux temporary scratch space and records its path in `progress.json`.
Use `--work-dir /path/on/fast/linux/storage` to choose an empty scratch directory.
Each completed case/stage is copied into the selected output directory. Raw
outputs stay outside Git. Scratch and the copied outputs can coexist, so the
disk budget includes both.

Every case/stage has a log, elapsed time, and file hashes. To continue an
interrupted campaign:

```bash
python3 reproduce.py --resume --output benchmarks/paper/output/full-YYYYMMDD-HHMMSS
```

Use the same `--scope`, `--model`, `--python-ed`, and `--threads` as the initial command.
Completed stages are checked and skipped. An interrupted chain is moved aside
in scratch and restarted from its supplied input; its partial samples are never
appended to a new chain. `--mode dqmc`, `--mode ed`, and `--mode analyze` can also
run the production stages separately with the same explicit `--output`.

After all results have been copied and checked, the scratch directory named in
`progress.json` may be removed. Keep the final `runs/`, tables, environment record,
and logs needed for your research.
