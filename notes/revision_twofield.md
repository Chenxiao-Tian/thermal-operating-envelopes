# Selective shared potential and flux corrections

## Executed contribution

`revision_twofield.py` executes a shared correction of both potential and
admissible heat-flux fields. The fixed alternating schedule uses one combined
potential right-hand side, then one combined divergence-free flux right-hand
side. Each accepted mode updates all eight source fields and all five adjoints.
The code does not compute optimal fine fields or use their snapshots to choose
the modes. Complete fine-space block corrections and a fresh globally
minimizing flux reconstruction occur only afterward as comparison checks.

This closes the fixed-flux floor observed in potential-only Ritz enrichment.
The selective curves have nested output intervals at every accepted update.
The fixed alternation is deliberately simple; no optimal scheduling claim is
made.

## Discrete flux direction and update

Let M be the augmented bulk/Robin RT0 mass, B the element-divergence matrix,
and H=H_bulk−H_Robin. For all current states, the flux objective gradient is

\[
R_\tau=M\Tau+HU+R_R.
\]

A flux direction obeys B psi=0 and psi^T M psi=1. For g=R_tau^T psi, the
shared updates are

\[
\Tau^+=\Tau-\psi g^T,\qquad
S^+=S-gg^T,\qquad
C^+=C-\tfrac12 g_{\rm dual}g_{\rm primal}^T.
\]

The negative center change differs from potential enrichment, which has a
positive center change. The constraint B Tau=F_cell is preserved because the
correction is divergence-free.

For an active upper output endpoint, the flux candidate uses the normalized
source-plus-adjoint combination; the potential candidate uses their difference.
For the active lower endpoint, these signs reverse. Both use the same radial
capacity derivative and fixed initial-capacity normalization. A diagonal proxy
ranks candidates; the actual energy solve and the actual Gram update determine
the certificate.

## Exact local RT0 transfer

Every fine RT0 degree of freedom belongs to one facet. Its normal trace on that
facet is constant. The old coarse RT0 flux has a constant normal component on
each nested fine facet as well. The fine coefficients can therefore be recovered
by integrating the old normal flux against the fine normal basis and dividing
by the diagonal facet-normal mass. An exact midpoint rule suffices. No global
transfer solve is used.

The code checks the transferred element divergence against the source moments.
The residual is around machine precision. Small off-diagonal trace-mass values
arise only from floating-point evaluation; no dense or iterative transfer solve
is hidden in the procedure.

## SPD streamfunction realization

The current domain is a simply connected two-dimensional square, and all
boundary RT0 flux degrees of freedom are free. Therefore

\[
\ker(B)=\operatorname{curl}(P_1)/\mathbb R.
\]

A sparse matrix Z maps nodal streamfunctions, with one scalar gauge removed,
to these divergence-free RT0 coefficients. It is assembled from exact facet
normal moments of the curl of the P1 basis. The flux mode is obtained from

\[
(Z^T MZ)w=Z^T R_\tau a,\qquad \psi=Zw,
\]

followed by M-normalization. This is equivalent to the constrained mixed solve

\[
\begin{bmatrix}M&B^T\\B&0\end{bmatrix}
\begin{bmatrix}\psi\\\lambda\end{bmatrix}
=\begin{bmatrix}R_\tau a\\0\end{bmatrix}.
\]

All streamfunction vertices are included except the one gauge vertex. The
Dirichlet constraints of the temperature must **not** be imposed on the
streamfunction. The implementation verifies BZ approximately zero and
Z^T H_free approximately zero, where H_free includes only admissible
zero-Dirichlet temperature columns.

On the n=64 grid, the flux correction has 4,224 streamfunction unknowns,
compared with 12,416 RT0 coefficients plus 8,192 multipliers in a 20,608-unknown
mixed KKT system. The potential correction has 4,160 free unknowns. These are
matrix dimensions, not a hardware speedup estimate.

A separate post-selection KKT solve checks the SPD equivalence for the first
selected flux right-hand side. Relative M-norm discrepancies are between
5.3e-15 and 6.1e-15 across the three executed cases. The algorithm itself uses
zero mixed KKT right-hand sides; that single mixed solve is an explicitly
reported independent audit.

The streamfunction equivalence requires the stated topology and free boundary
flux degrees of freedom. Holes, imposed Neumann fluxes or a three-dimensional
mesh require a correspondingly different admissible curl space.

## Actual engineering runs

The eight-source, five-noncollocated-sensor Robin model is used at conductivity
contrast ten and film coefficients 0.5, 2 and 8. Coarse n=16 fields are corrected
on a nested n=64 potential/flux space. Selection uses 392 directions. Evaluation
uses 6,152 directions, with independent random mixtures and intentionally common
pure-source vertices, as in the enrichment experiments.

The reported mean normalized interval gap is

\[
\frac1N\sum_j
\frac{\lambda_j^{\rm out}-\lambda_j^{\rm in}}
     {\lambda_{j,0}^{\rm in}}.
\]

Its denominator is fixed at the initial certificate. It is not an
8-dimensional volume, a probability, or a physical expansion of safe power.

| Film h | Initial gap | All-field potential-only floor | Final two-field gap | Reduction relative to potential floor | First update below potential floor |
|---:|---:|---:|---:|---:|---:|
| 0.5 | 0.0837477 | 0.0385276 | 0.00694963 | 81.9620% | 14 = 7 potential + 7 flux |
| 2 | 0.1165479 | 0.0526194 | 0.00942679 | 82.0850% | 13 = 7 potential + 6 flux |
| 8 | 0.1806547 | 0.0801999 | 0.01463012 | 81.7579% | 13 = 7 potential + 6 flux |

Each final curve uses thirteen accepted potential modes and thirteen accepted
flux modes, with no rejected attempts in these three cases. The final Gram and
center agree with the complete two-field block correction and the independently
refreshed fine certificate to floating-point precision. At intermediate budgets
the output intervals are already nested; the theorem does not wait for all
thirteen directions to be resolved.

The strong block baseline solves all thirteen potential and all thirteen
streamfunction right-hand sides in batches using the same fine operators. Its
potential-only result defines the fixed-flux floor. It is computed only after
the selective run, so it cannot inform candidate selection.

## Independent checks

Actual current potentials and current flux coefficients are used to reintegrate
the physical augmented defects, including the Robin boundary term, at the
initial state, after six accepted updates, and at the end. Across the three
cases:

- Gram update versus direct bulk/Robin quadrature: at most 1.27e-16;
- corrected center versus direct field/load/defect evaluation: at most 3.17e-15;
- no signed-load endpoint nesting violation on independent checks;
- every evaluated output and radial interval contains the stated n=256 P1
  reference;
- the flux divergence remains at roundoff level after all selective updates.

The fine reference remains an approximation. The continuum-of-loads statement
comes from the projection theorem, not from the finite direction tests. All
computations use ordinary double precision; no outward-rounding guarantee is
claimed.

## Timing and fair interpretation

The incremental algorithm includes fine potential assembly, augmented flux
assembly, local RT transfer, curl-space assembly, both SPD factorizations,
candidate ranking, attempted solves and updates. Evaluation, direct physical
audits and complete-field comparison solves are measured separately. The common
coarse certificate cost is also listed separately.

The recorded incremental algorithm costs are approximately 0.394s, 0.564s and
0.383s for h=0.5,2,8 respectively, in the saved run. The first primary-case RT
transfer alone costs about 0.273s; the later cases take about 0.14s for that
step. This variation illustrates setup and environment effects.

After common preparation, the fully batched thirteen-plus-thirteen block
baseline takes approximately 0.027--0.056s for its own factorization, solves and
matrix updates. The selective method spends additional work on candidate
ranking and sequential updates. Consequently the current small benchmark does
**not** support a claim of wall-time superiority. Its demonstrated contribution
is a sequence of guaranteed nested certificates, a selective correction
mechanism that removes both components of the error floor, and an exact SPD
realization of the admissible flux correction. Larger workloads, repeated
queries or cost-aware schedules would need separate performance evidence.

## Files and return interface

Run all three cases with:

```bash
python revision_twofield.py
```

Run only the primary case with `--quick`. Saved results are under
`data/revision_twofield/`:

- `results.json`: full cases, setup/solve costs, comparisons and diagnostics;
- `summary.json`: floor crossings, final reductions and audit summaries;
- `convergence.csv`: one row per accepted update and film case;
- `robin_bi*_c10_n16_to_64.npz`: every S and C, capacity curves, potential and
  streamfunction modes, update coefficients, final fields and geometry;
- `metadata.json`: exact algorithm, comparison timing and assumptions.

The public functions `prepare_flux`, `selective_twofield` and
`full_block_baselines` return reusable scipy/skfem operators, reports and arrays.
The algorithm-return interface does not require disk-loaded optimal fields.
`run_case` constructs the complete executable case and performs its independent
comparisons after candidate decisions have finished.
