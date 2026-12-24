# Benchmark reproduction

The default `python3 reproduce.py` reruns the **15 current manuscript
benchmark points** (Main Fig. 2), processes the new measurements, and draws
`figures/benchmark_combined.pdf`. See [RESOURCES.md](RESOURCES.md) for the
11–20 hour production budget, memory, scratch storage, and continuation
commands. The optional `--mode plot` redraws the small stored dataset. Seven
attractive-`U2` points from arXiv v1 are retained solely under the opt-in
`--scope historical` flag for archival provenance and are excluded from the
current manuscript.

## Data and reference conventions

| Figure / row | Varying parameter | Fixed parameters | Reference |
|---|---|---|---|
| Main Fig. 2(a–d) | U = 0, 0.25, 0.5, 0.75, 1, 1.25, 1.5, 2 | Delta = 0, mu = -3.5, beta = 4 | Particle-shell ED; analytic free-boson reference at U = 0 |
| Main Fig. 2(e–h) | Delta = 0, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3 | U = 1, mu = -5, beta = 4 | Dense ED with nmax = 3 and ncut = 4 |
| Historical arXiv-v1 scan (opt-in only) | U2 = -0.6, -0.5, -0.4, -0.3, -0.2, -0.1, 0 | U1 = 1, mu = -7, beta = 1 | Low-density finite-occupation-window reference for U2 < 0 |

In the solver input files (`paramC_sets.txt`) and ED JSON records, the paper's
interaction strength `U` enters as `U1 = U` with `U2 = 0`. By Theorem 1 of the
revised manuscript, positive squared-channel couplings (`g_gamma > 0`, here
`U >= 0` and `U2 = 0`) are necessary and sufficient for finite bosonic traces
across all auxiliary-field configurations. Every current manuscript point
satisfies `mu < -3*t - abs(Delta)` and `U2 = 0`, guaranteeing both a finite
trace (Theorem 1) and strictly positive weights via the shared antiunitary TRS
`Theta = exp(-i*theta)*sigma_x*K` (Theorem 2). By contrast, `U2 < 0` violates
Theorem 1 (its continuous-HS trace diverges at large auxiliary fields), so the
seven `U2 < 0` points from arXiv v1 are excluded from the current manuscript
and preserved only for historical provenance.

`--scope main` is the default and selects the 15 points in Main Fig. 2.
`--scope historical` selects the seven archived arXiv-v1 `U2 < 0` points;
`--scope all` includes both sets. Scope and solver selection are independent:

| Selection | Points | Scan |
|---|---|---|
| `--scope main` (default) | 15 | U and Delta (Main Fig. 2) |
| `--scope main --model number_conserving` | 8 | U (Fig. 2a–d) |
| `--scope main --model pairing` | 7 | Delta (Fig. 2e–h) |
| `--scope historical` | 7 | Historical arXiv-v1 U2 |
| `--scope all` | 22 | Main Fig. 2 + historical U2 |

The pairing implementation writes the real pair term with a positive input
coefficient, whereas the manuscript writes it as `-Delta (b^+ c^+ + b c)`.
The phase convention `c_code = -c_paper` relates these expressions at the same
positive scan value. Density, total physical energy, and the two plotted
structure factors are invariant under this transformation. The solver's
anomalous pair amplitude `pair_equal` changes sign when expressed in manuscript
operators; see [the pairing conventions](../../docs/solvers/pairing/physics.md).

All points have t = 1, a periodic 3 x 3 triangular lattice, Delta tau = 0.01,
100000 measurement bins, and one MPI rank. The error bars are standard errors
from ten consecutive blocks of 10000 bins. Warmup and stabilization settings,
proposal widths, and exact initial seeds are in each `inputs/<case>/` directory.
The paired `seeds.txt` contains a list of rank seeds; the paper uses its first
entry. It is not a multiword state for one random-number stream.

The four measurement files are `density_total`, `energy_density`, `sf_K`, and
`dw_K`. Structure-factor files store real and imaginary components. The plots
use their real parts and show the physical total energy as -E = -9 e, with the
energy standard error multiplied by 9. The chemical-potential term is excluded
from E. No statistical acceptance criterion removes points during reproduction.

The `U = 0` reference in the interaction scan is computed analytically from the
free Bose distribution; all other main-text reference values are read from the
stored ED results. The historical negative-`U2` provenance records retain their
original six-shell low-density occupation window (`low_density_cutoff_accepted`).

## Layout

```text
data/index.json                  archived cases, parameters, plotted values, and metadata
data/observables.csv             compact processed means, SEM, and ED values
data/block_means.csv             ten block means per case and observable
data/<model>/manifest.json       executable paper campaign
data/<model>/inputs/<case>/      exact initial input files and ED parameters
data/<model>/ed/<case>.json      compact ED reference results
data/<model>/raw/<case>.tar.gz   optional local raw chains, ignored by Git
analysis.py                      raw-data statistics, references, tables, plot dispatch
plot_manuscript.py               Main Fig. 2 U/Delta grid and optional historical U2 plot
plot_number.py                   2 x 4 number-conserving layout helper
plot_pairing.py                  1 x 4 paired layout helper
plot_style.py                    shared figure style
```

The tracked data package is approximately 250 kB. Large raw measurement files
are generated by BAFQMC and excluded from Git. The small ED JSON files contain
reference expectation values and cutoff metadata. Stored block means permit
independent reconstruction of the plotted mean and standard error without
shipping the full Monte Carlo chains. `--mode check` checks finite records,
ED parameters, and reconstruction of the plotted means and SEM without making
figures. `--mode raw` reconstructs the statistics from optional local raw
chains when they are present locally.

The default output (`--scope main`) is `figures/benchmark_combined.pdf` (two
rows, panels a–d for `U` and e–h for `Delta`), with a PNG preview alongside it.
An individual row is written as
`figures/benchmark_combined_number_conserving.pdf` or
`figures/benchmark_combined_pairing.pdf`, preserving panel labels (a–d) or
(e–h), respectively. Explicitly selecting `--scope historical` or `--scope all`
additionally draws `figures/benchmark_historical_u2.pdf` (one row).

Generated tables include `benchmark`, `section`, `figure`, `figure_row`,
`panels`, `scan_parameter`, and `solver_parameter` to locate each point and
connect manuscript symbols (`U`, `Delta`) to solver inputs (`U1`, `Delta`).
The JSON records collect these layout fields under `manuscript`. Case IDs
retain their original input identifiers (`U1`/`U2` keys); `row` identifies the
archived benchmark family and `figure_row` identifies the figure arrangement.

## Fresh calculations

`--mode full` (the default) builds each selected solver, executes the paper
campaign (`--scope main`, 15 points by default), runs ED, reblocks the new
measurements, and draws `figures/benchmark_combined.pdf` from the new results.
The tracked processed data stay fixed in `data/`. Output goes to the directory
selected by `--output` and includes the numerical differences from ED.

Fresh Monte Carlo trajectories can differ with compiler and numerical library:
the tracked data remain the exact source for regenerating the paper curves.
PDF metadata and font-library versions can also change PDF byte hashes even
when the plotted data and layout are identical.

For separate stages, `--mode dqmc` and `--mode ed` write into `output/runs/`.
After both stages, `--mode analyze` reblocks their outputs and draws the figures.
Use the same `--scope` and `--model` for each stage and for `--resume`.
Each solver's `run_paper.py --help` also exposes case selection or campaign
configuration and an analysis entry point. Copy the supplied inputs into a
separate configuration directory when creating a new model campaign. All source
files, campaign inputs, processed data, and reference implementations required
for reproduction are included here. Production generates fresh raw measurements
directly from the included inputs.
