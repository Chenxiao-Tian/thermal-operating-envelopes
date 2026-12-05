# Revision: mixed cooling and eight independently controlled sources

## Executed extension

`revision_engineering.py` implements and executes a new model independent of the
original fully Dirichlet two-source example. It uses eight different source
patches, five different sensor patches, and mixed Dirichlet/Robin cooling. Every
source and sensor profile integrates to one. All source and sensor interiors
are disjoint, so the thirteen right-hand sides are distinct. Every sensor is
active for at least one of the tested reference load directions.

The complete run is:

```bash
python revision_engineering.py
```

The standalone Robin manufactured tests are:

```bash
python revision_engineering.py --verify-only
```

All outputs are under `data/revision_engineering/`. The run writes twelve
engineering mesh cases, eight manufactured tests, three fine references,
6,152 common directions, `results.json/csv`, `metadata.json`, and `summary.json`.
No original solver or manuscript file is modified.

## PDE and correct Robin certificate

The left edge is held at zero temperature rise. The other three edges satisfy

\[
-k\nabla u\cdot n=h u-r,
\qquad h>0.
\]

Equivalently, \(k\partial_nu+hu=r\). The engineering runs have \(r=0\).
The weak form is

\[
a(u,v)=\int_\Omega k\nabla u\cdot\nabla v
       +\int_{\Gamma_R}huv,
\quad
F(v)=\int_\Omega fv+\int_{\Gamma_R}rv.
\]

A physical flux reconstruction satisfies only
\(\nabla\cdot\tau=f\) in each element, with globally continuous normal trace.
Its normal flux is free on both the Dirichlet and Robin parts. The Robin
condition is included in the constitutive mismatch, rather than imposed as an
incorrect exact condition using the discrete temperature.

The augmented defect is

\[
\mathcal R_h=
\left(k^{-1/2}(\tau+k\nabla u_h),
      h^{-1/2}(h u_h-\tau\cdot n-r)\right).
\]

The corresponding Gram inner product contains a bulk integral and a Robin
boundary integral. The source Gram, source/adjoint cross terms, and dual defect
norms all use this same augmented inner product. The centered interval remains

\[
J_m(u(p))\in C_m p\pm\tfrac12\eta_{z_m}\sqrt{p^T Gp},
\]

where the center includes the residual correction
\(z_{h,m}^T(F_i-Ku_{h,i})\) using the full Robin stiffness and load.

To see the sign convention, write \(\tau=-k\nabla u+a\), where
\(\nabla\cdot a=0\). For an admissible potential error \(e\), integration by
parts gives
\(\int_\Omega a\cdot\nabla e=\int_{\Gamma_R}(a\cdot n)e\), because
\(e=0\) on the Dirichlet part. The bulk and boundary cross terms therefore
cancel in the augmented hypercircle identity. Reversing only one of these
signs would invalidate the certificate.

The constrained RT0 system is

\[
\begin{bmatrix}M_{\Omega}+M_R&B^T\\B&0\end{bmatrix}
\begin{bmatrix}\tau\\\lambda\end{bmatrix}
=
\begin{bmatrix}-H_\Omega U+H_RU-R_R\\F_{\rm cell}\end{bmatrix},
\]

with

\[
(M_R)_{ab}=\int_{\Gamma_R}h^{-1}(\psi_a\cdot n)(\psi_b\cdot n),
\quad(H_R)_{aj}=\int_{\Gamma_R}\phi_j(\psi_a\cdot n),
\quad(R_R)_a=\int_{\Gamma_R}h^{-1}r(\psi_a\cdot n).
\]

The mathematical auditor independently checked these signs and the implemented
boundary terms. All engineering data are fitted piecewise constants. Degree-two
quadrature is exact for the bulk and boundary polynomial products in exact
arithmetic. The manufactured tests use degree-six quadrature to integrate their
nonzero polynomial Robin loading and its squared defect.

## Geometry and parameters

The domain is the unit square. Background conductivity is one. A connected
T-shaped conductive path has conductivity ten: horizontal strip
\(4/16<y<6/16\) and vertical branch
\(7/16<x<9/16,\ 4/16<y<14/16\).

Source boxes are listed as integer coordinates divided by 16:

| Source | xmin | xmax | ymin | ymax |
|---|---:|---:|---:|---:|
| H1 | 2 | 4 | 11 | 13 |
| H2 | 6 | 8 | 12 | 14 |
| H3 | 10 | 12 | 11 | 13 |
| H4 | 13 | 15 | 8 | 10 |
| H5 | 10 | 12 | 5 | 7 |
| H6 | 6 | 8 | 3 | 5 |
| H7 | 2 | 4 | 5 | 7 |
| H8 | 3 | 5 | 1 | 3 |

Sensor boxes, also divided by 16, are:

| Sensor | xmin | xmax | ymin | ymax |
|---|---:|---:|---:|---:|
| S1 | 4 | 6 | 10 | 12 |
| S2 | 8 | 10 | 12 | 14 |
| S3 | 12 | 14 | 5 | 7 |
| S4 | 7 | 9 | 6 | 8 |
| S5 | 3 | 5 | 7 | 9 |

Each sensor measures its regional average, with dimensionless allowable rise
0.30. The Robin coefficient is varied over 0.5, 2 and 8. These are three fixed
operators, not a parameter-uniform coefficient certificate. Structured fitted
meshes use n=16,32,64,128 subdivisions per side. Independent P1 reference
responses use n=256, with the n=128 response retained to quantify refinement
change.

The common directional test set consists of the eight pure-source vertices plus
2,048 samples from each Dirichlet simplex distribution with concentration
0.2, 1 and 5; the fixed seed is 20261205. Thus the test includes sparse,
uniform-simplex and approximately balanced mixtures. It is a deterministic
recorded stress-test design, not an assumed distribution of actual operation.

## Actual results

For the primary film coefficient h=2:

| n | Free P1 DOFs | Median Gram/triangle radius | Median relative capacity gap |
|---:|---:|---:|---:|
| 16 | 272 | 0.460071 | 9.8351% |
| 32 | 1,056 | 0.462847 | 2.8296% |
| 64 | 4,160 | 0.465932 | 0.7846% |
| 128 | 16,512 | 0.470487 | 0.2164% |

At n=128 the median radius is 52.9513% smaller than the scalar triangle bound,
using identical fields and identical augmented flux reconstructions. The median
ratio of the capacity interval widths is 0.470484. These are directional
interval statistics, not an eight-dimensional volume claim.

Across all twelve engineering cases, all 6,152 sampled output vectors and
capacity intervals contain the n=256 P1 reference. The largest relative change
between n=128 and n=256 reference response entries is 0.0428%, 0.0523% and
0.0738% for h=0.5,2,8 respectively. Those references remain approximations.
The analytical certificate, not sample inclusion, is the reason an all-load
bound follows under its assumptions.

All forty entries of the reference response matrix decrease as cooling is
strengthened from h=0.5 to 2 to 8. The five active-sensor counts at h=2 are
534, 3641, 1548, 331 and 98, so no output is included only as an inactive
placeholder.

The maximum free-row algebraic residual is 1.47e-14. The maximum
cell-integrated flux-balance residual is 2.02e-15; the maximum L2 divergence
residual is 4.70e-13. Robin boundary defect contributions are explicitly
retained even when small: at h=2,n=128 they account for approximately
0.0328%--0.5688% of the squared source-defect norms.

## Manufactured tests and arithmetic limitation

An affine patch solution \(u=x\) has volume source zero and Robin loading
\(r=\partial_nu+hu\). Nodal errors are at most 1.86e-14 over n=8,16,32,64.
The exact mean is 1/2. Its theoretical defect is zero, and computed interval
radii are around 1e-17, below ordinary floating-point integration/solve error.
Consequently **the strict floating-point intervals do not contain exactly
1/2**; center errors reach 5.50e-15. The JSON records this as a failed strict
containment and separately records an explicitly named 1e-12 diagnostic
tolerance. No hidden interval widening is performed. This test exposes the
absence of directed-rounding certification.

A nontrivial quadratic solution \(u=x-x^2/2\) has volume source one, nonzero
Robin loading \(r=\partial_nu+hu=hu\), and exact mean 1/3. Every strict
computed interval contains the exact mean on n=8,16,32,64. The radii are
9.4833e-4, 2.3903e-4, 5.9897e-5 and 1.4984e-5, respectively. This verifies
the boundary sign, nonzero Robin load, full-energy residual correction and
asymptotic contraction without relying on a finite PDE reference.

## Interface for shared Ritz enrichment

```python
import revision_engineering as re
coarse = re.solve_engineering(n=32, film=2.0, contrast=10.0)
fine = re.assemble_engineering(n=128, film=2.0, contrast=10.0)
```

`assemble_engineering` returns `mesh`, `p1`, `trace`, `free`, `K`, `F`,
`K_bulk`, `K_robin`, `q=8`, `m=5`, fitted volume data and Robin data without a
solve. `solve_engineering` adds `U`, `J`, `C`, `G`, `Z2`, `full_gram`,
`rt`, `rt_trace`, `tau`, `M_rt`, `B_div`, `H_bulk`, `H_robin`,
`volume_gram_by_cell`, and `boundary_gram_by_facet`.

The state-column order is the eight primal source fields followed by the five
sensor adjoints. Dirichlet nodal values are present and zero in `U`; `free`
identifies the unknown rows. The full Gram is 13 by 13; its first eight columns
and rows are the source Gram, and its final five diagonal entries are `Z2`.
The corrected center `C` is 5 by 8. A supplied refined `mesh=` can replace the
structured grid provided that it remains conforming and fitted. These objects
support an enrichment energy using the complete Robin `K`, with no changes to
the existing reconstructed fluxes.

## Timing scope

Each recorded `offline_seconds` includes geometry/FE assembly, all thirteen
P1 solves, augmented RT0 assembly and mixed solves, and bulk/boundary Gram
integration. The entire 6,152-direction workload has its own `query_seconds`;
the sum is also recorded. File output, plotting and reference solves are
excluded from these per-case costs and are identified explicitly. At h=2,
the recorded offline times are approximately 0.051s, 0.230s and 1.241s for
n=32,64,128; the online workload takes about 0.003s. These single-environment
measurements are not a general hardware speedup claim.
