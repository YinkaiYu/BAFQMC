# Numerical validation record

The computational package was validated in Linux/WSL using Intel `mpiifx`
2025.2.1/MKL and Python ED with QuSpin 1.0.1, NumPy 2.4.4, SciPy 1.17.1, and
Numba 0.65.1, alongside GNU Fortran/BLAS CI on GitHub Actions.

- All Fortran model, propagation, and measurement sources compile with the
  shared numerical interfaces described in `src/common/README.md`.
- Matrix reconstruction, Hermitian eigensystems, inversion, and the random
  sequence passed independent invariant checks. The modular random recurrence
  also matched 150000 transitions under the integer-wrap convention.
- The number-conserving live regression completed its analytic free case and
  two interacting 100000-bin cases. Its Python, parameter-routing, and ED
  memory checks passed.
- Paired live checks covered finite Delta and Delta=0. Independent small ED
  formulations agreed on 25 observables and energy derivatives.
- Small complete DQMC -> ED -> analysis runs passed for both solvers. Production
  orchestration checks cover per-case copying, hashes, continuation, and
  restarting an interrupted chain from the manifest input.
- A full paper-size paired ED calculation (7297 basis states at Delta=0.2)
  reproduced the four stored reference values within 5.3e-18 absolute.
- All 15 paper Fig. 2 cases were reblocked from their 100000-sample measurement
  sequences before retaining the compact processed tables. The stored means
  and standard errors agree with that independent reconstruction. The compact
  package also passes without any raw chains present.

These checks cover the solvers, reference calculations, stored data, and
production orchestration. The 15-point Fig. 2 campaign is the default
reproduction command; its time and memory budget is based on the stage
measurements in [RESOURCES.md](RESOURCES.md).

## Reproduction checks

The reproduction interface was validated on 2026-12-24 against the 15-point
Fig. 2 layout: eight `U`-scan points (`Delta=0`) and seven `Delta`-scan
points (`U=1`).

- All reproduction tests pass, including model partitioning, table export, block
  reconstruction, and live eight-bin BAFQMC/ED runs with continuation and
  interrupted-chain recovery.
- Model selection preserves the supplied inputs, case ordering, and seeds.
  All 60 observable rows retain every numeric value verbatim; metadata columns
  record each scan parameter (`U` or `Delta`) and its figure panel layout.
- A 172-state paired ED calculation at Delta=+0.2 and -0.2 gave identical
  density, physical energy, structure factors, pairing energy, and free energy.
  The anomalous `pair_equal` amplitude reversed sign, confirming the documented
  phase conversion between the solver and manuscript conventions.
