# Numerical validation record

The computational package was validated in Linux/WSL on
2026-09-15. The Fortran tests used Intel `mpiifx` 2025.2.1 and MKL. Python ED
used QuSpin 1.0.1, NumPy 2.4.4, SciPy 1.17.1, and Numba 0.65.1.

- All Fortran model, propagation, and measurement sources compile with the
  shared numerical interfaces described in `src/common/README.md`.
- Matrix reconstruction, Hermitian eigensystems, inversion, and the random
  sequence passed independent invariant checks. The modular random recurrence
  also matched 150000 transitions under the integer-wrap convention.
- The number-conserving live regression completed its analytic free case and
  four interacting 100000-bin cases. Its Python, parameter-routing, and ED
  memory checks passed.
- Paired live checks covered finite Delta and Delta=0. Independent small ED
  formulations agreed on 25 observables and energy derivatives.
- Small complete DQMC -> ED -> analysis runs passed for both solvers. Production
  orchestration checks cover per-case copying, hashes, continuation, and
  restarting an interrupted chain from the manifest input.
- A full paper-size paired ED calculation (7297 basis states at Delta=0.2)
  reproduced the four stored reference values within 5.3e-18 absolute.
- All 22 archived cases (the 15 current manuscript Fig. 2 points plus 7
  historical arXiv-v1 provenance points) were reblocked from their 100000-sample
  measurement sequences before retaining the compact processed tables. The
  stored means and standard errors agree with that independent reconstruction.
  The compact package also passed without any raw chains present.
These checks cover the solvers, reference calculations, stored data, and
production orchestration. The 15-point main manuscript campaign (`--scope main`)
is the default reproduction command; its time and memory budget is based on the
stage measurements in [RESOURCES.md](RESOURCES.md).

GNU Fortran/BLAS build settings and a GitHub Actions workflow are supplied.
That compiler was not installed on the validation workstation, so local runtime
results above refer to the Intel/MKL build. CI exercises the GNU setup when run.

## Reproduction checks

The reproduction interface was updated and re-checked against the revised
manuscript layout on 2026-12-24 (following the initial solver validation on
2026-09-15). The default production (`--scope main`) comprises the 15 Main
Fig. 2 points: eight `U`-scan points (`U1=U, U2=0`) and seven `Delta`-scan
points (`U1=1, U2=0`). The seven attractive-`U2` points from arXiv v1 are
retained only under `--scope historical` for provenance.

- The reproduction test suite covers scope partitioning (`main`, `historical`,
  `all`), table export, block reconstruction, and opt-in real eight-bin
  BAFQMC/ED runs with continuation and interrupted-chain recovery.
- Scope selection preserves the supplied inputs, case ordering, and seeds.
  All stored observable records retain every numeric value verbatim; metadata
  columns map manuscript symbols (`U`, `Delta`) to solver inputs (`U1`, `Delta`).
- A 172-state paired ED calculation at Delta=+0.2 and -0.2 gave identical
  density, physical energy, structure factors, pairing energy, and free energy.
  The anomalous `pair_equal` amplitude reversed sign, confirming the documented
  phase conversion between the solver and manuscript conventions.
