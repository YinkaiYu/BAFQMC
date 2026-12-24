# Models, lattices, and physical conventions

BAFQMC samples continuous Hubbard–Stratonovich (HS) fields in a
finite-temperature imaginary-time path integral. At each field configuration,
the bosons are traced out through quadratic single-particle propagation.
For a Hamiltonian $`\hat H = \hat H_0 + \sum_\gamma g_\gamma \hat O_\gamma^2`$
whose quadratic part $`\hat H_0`$ has strictly positive excitation energies,
**Theorem 1** establishes that the bosonic trace is finite for every
auxiliary-field configuration if and only if $`g_\gamma > 0`$ for every channel
(which also bounds the determinants away from zero and eliminates determinant
poles). Under this condition, **Theorem 2** proves that any shared antiunitary
time-reversal symmetry (TRS, $`\Theta^2=\pm I`$) across the decoupled slices
guarantees strictly positive configuration weights—including for frustrated
hopping. Both theorems also admit a unified contraction-semigroup formulation
in Nambu space (Theorem S1 in Sec. VI of the Supplemental Material). The
supplied implementations treat number-conserving bosons and onsite pairing.

## Hamiltonian implemented by the solvers

We use the paper's operators and signs: two boson flavors $`\hat b_i`$ and
$`\hat c_i`$, with $`\hat n_{b,i}=\hat b_i^+\hat b_i`$ and
$`\hat n_{c,i}=\hat c_i^+\hat c_i`$. The benchmark Hamiltonian in Eq. (6) of
the paper is

```math
\begin{aligned}
\hat H={}&\hat H_t+\hat H_U+\hat H_\Delta,\\
\hat H_t={}&t\sum_{\langle ij\rangle}
\left(\hat b_i^+\hat b_j+\hat b_j^+\hat b_i
+\hat c_i^+\hat c_j+\hat c_j^+\hat c_i\right),\\
\hat H_U={}&U\sum_i(\hat n_{b,i}-\hat n_{c,i})^2,\\
\hat H_\Delta={}&-\sum_i\left(\Delta\,\hat b_i^+\hat c_i^+
+\Delta^*\,\hat b_i\hat c_i\right),
\end{aligned}
```

with Hubbard interaction strength $`U\geq0`$. The ensemble is grand canonical,
at inverse temperature $`\beta`$:

```math
\hat N=\sum_i(\hat n_{b,i}+\hat n_{c,i}),\qquad
\hat H_\mu=\hat H-\mu\hat N,\qquad
Z=\mathrm{Tr}\,e^{-\beta\hat H_\mu}.
```

The number-conserving solver uses $`\Delta=0`$. The paired solver accepts real
$`\Delta`$ and retains normal and anomalous Green functions. Its internal
operator phase is $`\hat b_{\mathrm{code}}=\hat b_{\mathrm{paper}}`$,
$`\hat c_{\mathrm{code}}=-\hat c_{\mathrm{paper}}`$, so the code's pair term
has a plus sign at the same input $`\Delta`$. This is the same physical model.
The implementation's Nambu order is $`(b,c,b^+,c^+)`$ in that code basis.

In solver input files (`paramC_sets.txt`), $`U`$ enters as `U1 = U` with
`U2 = 0`. For backward compatibility and fixed-field testing, the executables
retain a second input slot `U2` multiplying $`(\hat n_{b,i}+\hat n_{c,i})^2`$,
giving the general code interaction

```math
\hat H_{U,\mathrm{code}}=\sum_i\left[(U_1+U_2)(\hat n_{b,i}^2+\hat n_{c,i}^2)
+2(U_2-U_1)\hat n_{b,i}\hat n_{c,i}\right].
```

By Theorem 1, $`U_2<0`$ has a real HS coupling whose bosonic trace diverges at
large auxiliary fields; all current manuscript benchmarks therefore set
$`U_2=0`$. The squared densities include their linear number terms; when
translating from a model written with $`n(n-1)`$, carry the resulting
chemical-potential shift into both BAFQMC and ED.

## Triangular lattice

The active geometry has one site per primitive cell, with periodic boundaries:

```math
\begin{gathered}
\mathbf a_1=(1,0),\qquad
\mathbf a_2=\left(\frac12,\frac{\sqrt3}{2}\right),\\
\mathbf r_{x,y}=x\mathbf a_1+y\mathbf a_2,\qquad
N_s=L_xL_y,\\
(x,y)\equiv(x+L_x,y)\equiv(x,y+L_y).
\end{gathered}
```

Each cell supplies the three forward bonds

```math
(x,y)\longrightarrow(x+1,y),\quad
(x,y)\longrightarrow(x,y+1),\quad
(x,y)\longrightarrow(x-1,y+1).
```

Their Hermitian conjugates supply the reverse directions. On very small
periodic cells, distinct bonds can connect the same pair of sites or return
to the original site; their contributions are added. The independent ED and
fixed-field tests use this bond multiplicity explicitly.

With the implemented positive hopping $`t=1`$, the triangular loops are
frustrated. The dispersion is

```math
\varepsilon(\mathbf k)=2t\left[
\cos(\mathbf k\cdot\mathbf a_1)
+\cos(\mathbf k\cdot\mathbf a_2)
+\cos\bigl(\mathbf k\cdot(\mathbf a_2-\mathbf a_1)\bigr)\right].
```

The reciprocal basis and one band minimum are

```math
\begin{gathered}
\mathbf b_1=2\pi\left(1,-\frac1{\sqrt3}\right),\qquad
\mathbf b_2=2\pi\left(0,\frac2{\sqrt3}\right),\\
\mathbf b_i\cdot\mathbf a_j=2\pi\delta_{ij},\qquad
\mathbf K=\frac23\mathbf b_1+\frac13\mathbf b_2
=\left(\frac{4\pi}{3},0\right).
\end{gathered}
```

Allowed momenta are $`\mathbf k=(m/L_x)\mathbf b_1+(n/L_y)\mathbf b_2`$.
The existing $`K`$-point estimators require both lengths to be multiples of
three. On other sizes their Fortran output remains zero for these channels;
choose a compatible momentum and implement its estimator for a new study.
Density and energy measurements remain available on other lattice sizes.

## Parameters and current interfaces

| Physical quantity | Existing control |
| --- | --- |
| Lattice dimensions $`L_x,L_y`$ | Runtime inputs `Nlx,Nly`; BAFQMC accepts different positive lattice lengths |
| Temperature $`\beta`$ and time step $`\Delta\tau=\beta/L_\tau`$ | Runtime inputs `Beta,Ltrot` |
| Interaction strength $`U`$ and chemical potential $`\mu`$ | Runtime inputs `U1` (set to $`U`$), `U2` (set to `0` for convergent runs), and `mu` |
| Real onsite pairing $`\Delta`$ | Runtime input `RDelta` in the paired solver |
| Hopping $`t`$ | Set to `RT=1.d0` by `Params_set` in each solver's `src/calc_basic.f90`; change the implementation and rebuild to vary it |
| Crystal geometry, bond amplitudes, extra interactions or pairing patterns | Model development; use the [extension guide](model-development.md) |

A JSON `t` field alone does not change the current Fortran hopping. The
provided number-conserving interacting ED workflow targets the $`3\times3`$
benchmark lattice; the paired ED implementations accept small $`L_x\times L_y`$
cells subject to their basis cutoffs. Extending a BAFQMC calculation to a new
geometry includes choosing and implementing a matching reference calculation.

## From interactions to auxiliary fields

For $`U\geq0`$, the local HS identity decouples $`U(\hat n_{b,i}-\hat n_{c,i})^2`$
on each site and imaginary-time slice via a real Gaussian field $`\phi`$:

```math
e^{-\Delta\tau U(\hat n_{b,i}-\hat n_{c,i})^2}
=\int\frac{d\phi}{\sqrt{2\pi}}e^{-\phi^2/2}
  e^{\mathrm i\sqrt{2\Delta\tau U}\,\phi(\hat n_{b,i}-\hat n_{c,i})}.
```

The purely imaginary coupling assigns opposite imaginary potentials to the two
flavors, generating unitary auxiliary-field factors on every time slice. With
$`\mu<-3t-|\Delta|`$, all free Bogoliubov excitation energies of $`\hat H_0-\mu\hat N`$
are strictly positive, so **Theorem 1** guarantees a finite bosonic trace for
every real auxiliary-field configuration. Moreover, for both $`\Delta=0`$ and
$`\Delta\neq0`$, every slice preserves the antiunitary TRS
$`\Theta=e^{-\mathrm i\theta}\sigma_x\mathcal{K}`$ ($`\Theta^2=+I`$, where
$`\sigma_x`$ exchanges $`\hat b_i\leftrightarrow\hat c_i`$ and
$`\theta=\arg\Delta`$ for $`\Delta\neq0`$, $`\theta=0`$ for $`\Delta=0`$), so
**Theorem 2** guarantees strictly positive configuration weights.

For number-conserving propagation ($`\Delta=0`$), the two flavors see conjugate
onsite potentials; consequently $`\mathcal B_c(\phi)=\overline{\mathcal B_b(\phi)}`$,
and the code obtains the $`c`$-sector Green function from the $`b`$ sector by
conjugation. The paired implementation evaluates the full Nambu Gaussian trace
with determinant square root. Local field updates, stabilized propagation, and
Wick estimators are implemented in Fortran; Python handles ED, campaigns, and
analysis.

(The executables also retain a legacy `U2 <= 0` slot with real coupling
$`\sqrt{-2\Delta\tau U_2}\,\phi_2(\hat n_{b,i}+\hat n_{c,i})`$ for backward
compatibility and fixed-field testing; by Theorem 1, $`U_2<0`$ violates trace
convergence at large auxiliary fields and is set to zero in all convergent
simulations.) For a new Hamiltonian, establish both Theorem 1 (trace
convergence) and Theorem 2 (TRS protection) together with its implementation,
as explained in the [model-development guide](model-development.md).

## Benchmark models and observables

| Scan | Hamiltonian parameters | Geometry and ensemble |
| --- | --- | --- |
| Interaction scan (Fig. 2a–d) | $`U=0,\dots,2`$ (`U1=U, U2=0`), $`\Delta=0`$ | $`3\times3`$, $`t=1`$, $`\beta=4`$, $`\mu=-3.5`$ |
| Pairing scan (Fig. 2e–h) | $`U=1`$ (`U1=1, U2=0`), $`\Delta=0,\dots,0.3`$ | $`3\times3`$, $`t=1`$, $`\beta=4`$, $`\mu=-5`$ |

The paper writes the pair term with a minus sign. Its operators and the
implementation's operators are related by
$`b_{\mathrm{code}}=b_{\mathrm{paper}}`$ and
$`c_{\mathrm{code}}=-c_{\mathrm{paper}}`$. Density, energy, and both benchmark
structure factors are invariant under this phase change; the anomalous pair
amplitude changes sign.

For $`\hat n_i=\hat n_{b,i}+\hat n_{c,i}`$, the benchmark observables are

```math
\begin{aligned}
\rho&=\frac{\langle\hat N\rangle}{N_s},\qquad E=\langle\hat H\rangle,\\
S_{\mathrm{SF}}(\mathbf k)&=\frac1{N_s^2}\sum_{ij}
e^{\mathrm i\mathbf k\cdot(\mathbf r_i-\mathbf r_j)}
\left\langle\hat b_i^+\hat b_j+\hat c_i^+\hat c_j\right\rangle,\\
S_{\mathrm{DW}}(\mathbf k)&=\frac1{N_s^2}\sum_{ij}
e^{\mathrm i\mathbf k\cdot(\mathbf r_i-\mathbf r_j)}
\left\langle\hat n_i\hat n_j\right\rangle.
\end{aligned}
```

The [output-observable guide](observables.md) defines every current physical
output and its normalization. `energy_density` is $`E/N_s`$, excluding the chemical-potential term; the paper
plots $`-E=-N_s\,\texttt{energy\_density}`$. The code's anomalous amplitude is
$`\texttt{pair\_equal}=N_s^{-1}\sum_i\langle b_i^+c_i^++b_ic_i\rangle_{\mathrm{code}}`$,
so its pairing energy per site is $`\Delta\,\texttt{pair\_equal}`$.
The paper's anomalous amplitude is the negative of this value.

The workflow reports means, block-based standard errors of the mean (SEM),
reference values, and differences. The main paired ED setting
`nmax=3,ncut=4` contains 7297 basis states; number-conserving ED accumulates
particle-number and translation sectors. Noninteracting references are
also calculated directly from the free-boson dispersion. Each comparison
records its sampling parameters and ED cutoffs.

See [benchmark inputs and settings](../benchmarks/paper/README.md),
[scientific tests](testing.md), and the detailed
[number-conserving](solvers/number_conserving/physics.md) and
[paired](solvers/pairing/physics.md) implementation guides.
