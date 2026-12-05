# Shared Ritz enrichment for nested finite-element thermal operating envelopes

## Paper and materials

[**Revised paper (PDF)**](deliverables/Thermal_Operating_Envelopes.pdf) ·
[Chinese review and revision report](deliverables/Review_and_Revision_CN.pdf) ·
[Highlights](deliverables/Highlights.docx) ·
[Editable manuscript](manuscript/Thermal_Operating_Envelopes_Revised.tex)

[Research guide](deliverables/Research_Guide_CN.pdf) ·
[Original meta-prompt](deliverables/Meta_Prompt.md) ·
[Citation](CITATION.cff) ·
[Package contents](deliverables/Package_Contents.md)

[**Download the complete v1.0.0 materials**](https://github.com/Chenxiao-Tian/thermal-operating-envelopes/releases/tag/v1.0.0)

This repository includes **all archived numerical arrays**, the complete code,
all 18 figure groups, and the current manuscript deliverables. The revised
manuscript is the primary paper; the earlier manuscript and research guide
remain available as historical supporting material.

![Shared potential and flux corrections for three Robin cooling strengths](figures/Figure_15_Two_Field_Updates.png)

*Alternating shared corrections reduce the measured capacity uncertainty beyond
the fixed-flux potential-only floor. The manuscript also reports the faster
batched comparator and the limits of ordinary floating-point verification.*

To regenerate the revised experiments and figures, install `requirements.txt`
and run `python run_revision.py`. To redraw the revised figures directly from
the included arrays, run `python make_revision_figures.py`. Detailed commands,
assumptions, dataset descriptions and timing qualifications follow below.

**Archive provenance.** [Archive_Manifest.json](deliverables/Archive_Manifest.json)
is preserved unchanged as the manifest of the original complete source ZIP.
Repository-only additions to this README, citation and Git configuration, and
the packaging helper's directory setup were made afterward; that archived
manifest is not a checksum manifest for these later repository changes. All
research arrays, manuscript sources, figures and manuscript deliverables retain
their original bytes.

---

This package accompanies the revised research manuscript
`manuscript/Thermal_Operating_Envelopes_Revised.tex`. It contains executable
finite-element experiments, original and revised numerical datasets, independent
verification, plotting scripts and editable LaTeX sources.

**Authors:** Chenxiao Tian and Zehui Zhu (Loris), co-first authors with equal
contribution as supplied for this manuscript revision.

- Chenxiao Tian — Princeton University: ct3471@alumni.princeton.edu
- Zehui Zhu (Loris) — University of Toronto: loris.zhu@alumni.utoronto.ca

The university affiliations were explicitly confirmed by the user.

The earlier `manuscript/Thermal_Operating_Envelopes.tex` is retained as the legacy
manuscript. The revised manuscript is the primary paper in this package.

## Scientific scope and method

The application is a steady, linear, two-dimensional heterogeneous heat-spreading
plate with multiple independently controlled sources. The main revised model
has eight source patches, five noncollocated patch-average sensor outputs,
a prescribed-temperature left edge and convective Robin cooling on the other
three edges. Source and sensor interiors are disjoint. All coefficients and
patch interfaces are fitted by the meshes.

The starting certificate uses established equilibrated primal--adjoint output
bounds with a residual Gram matrix. The revised method applies a **shared
spatial correction to all source and adjoint fields**. For a unit-energy
potential mode, with residual coefficients b, the complete defect Gram and
output center update as

$$
S^+=S-bb^T,\qquad
C^+=C+\tfrac12 b_{\rm dual}b_{\rm primal}^T.
$$

A shared divergence-free flux mode has the corresponding updates

$$
S^+=S-gg^T,\qquad
C^+=C-\tfrac12 g_{\rm dual}g_{\rm primal}^T.
$$

The opposite center signs are essential. Under the stated exact-equilibrium,
conformity and exact-inner-product assumptions, every successive output
interval is nested for every real load vector. Physical powers remain
nonnegative. The inner operating set consequently retains decisions certified
earlier in the sequence.

The Robin certificate includes both the bulk constitutive defect and the
weighted boundary defect. In the simply connected square with free boundary
flux coefficients, the divergence-free RT0 correction is represented exactly
by the curl of a continuous P1 streamfunction modulo constants. Each selective
flux mode uses one SPD streamfunction right-hand side. A separate constrained
KKT solve verifies that realization independently.

Capacity, output-width and energy policies rank corrections using inexpensive
proxies. Their ranking is heuristic. Capacity selection is not uniformly
better than the output-width comparator, and the current sparse-direct
implementation is not faster than fully batched corrections at the tested
sizes. Its demonstrated result is a sequence of reusable, nested certificates
at intermediate correction budgets, including selective removal of the
fixed-flux error floor.

The constraints concern **regional mean temperatures**, not pointwise maxima.
The model does not include uncertain materials, experimental calibration,
three-dimensional packaging, through-thickness variation, face cooling,
transient peaks or nonlinear thermal effects. The computations use ordinary
double precision, not outward-rounded verified arithmetic. Mathematical bounds
and floating-point diagnostics are distinguished throughout the paper.

## Reproduce the revised results

The numerical dependencies in `requirements.txt` are pinned:

- NumPy 2.3.5;
- SciPy 1.17.0;
- scikit-fem 12.0.2;
- Matplotlib 3.10.8.

The saved environment used Python 3.12. In a suitable Python environment, run
from the package root:

```bash
python -m pip install -r requirements.txt
python run_revision.py
```

The driver executes these stages in order:

1. `revision_engineering.py`
2. `revision_enrichment.py`
3. `revision_enrichment_independent_audit.py`
4. `revision_twofield.py`
5. `make_revision_figures.py`

Before starting, it checks for the legacy response references
`data/reference_c1.json`, `data/reference_c10.json` and
`data/reference_c100.json`. When all are present, it reuses the included legacy
datasets. If any is missing, it first runs `run_all.py` to regenerate the
legacy data. To request a complete legacy rebuild explicitly:

```bash
python run_revision.py --rebuild-legacy
```

The driver sets `OPENBLAS_NUM_THREADS=1`, `OMP_NUM_THREADS=1` and
`MKL_NUM_THREADS=1` in every child process **before** NumPy or SciPy are imported.
It records stage completion, environment settings and elapsed times in
`data/revision_run_receipt.json`. That receipt describes the new reproduction;
it does not relabel the archived runs. A failed child process stops the driver
and records the failure.

The driver regenerates the revised numerical data, independent audit, figures
11--18 and numerical LaTeX tables. It does not compile the manuscript. Run the
following from the package root with a working LaTeX installation:

```bash
cd manuscript
pdflatex -interaction=nonstopmode -halt-on-error Thermal_Operating_Envelopes_Revised.tex
pdflatex -interaction=nonstopmode -halt-on-error Thermal_Operating_Envelopes_Revised.tex
cd ..
```

Compilation must run in `manuscript/` because the source uses relative figure
and LaTeX input paths. The resulting PDF is
`manuscript/Thermal_Operating_Envelopes_Revised.pdf`.

To redraw the retained legacy figures from their included datasets:

```bash
python make_figures.py
```

To regenerate only the revised figures and tables after numerical data already
exist:

```bash
python make_revision_figures.py
```

The drivers need no proprietary geometry, experimental dataset, downloaded
mesh, trained model or paid API. The large legacy reference and mixed solves
can require more memory than the small revised correction cases. Runtime and
small floating-point details can vary across machines. Existing numerical
outputs are replaced when their experiment drivers are rerun.

## What was executed

| Study | Executed cases | Main purpose |
|---|---|---|
| Legacy Dirichlet mesh study | 89 mesh cases across three conductivity contrasts and four refinement policies | Original Gram aggregation and mesh-refinement evidence |
| Robin engineering study | 12 certificate cases: film coefficients 0.5, 2 and 8; n=16,32,64,128 | Eight sources, five distinct noncollocated outputs and mixed cooling |
| Shared potential enrichment | 9 configurations, each with energy, output-width and capacity policies | Equal-mode comparisons, parameter/threshold changes and fixed-flux floors |
| Selective potential/flux enrichment | 3 Robin cases, each with 13 accepted potential and 13 accepted flux modes | Nested alternating updates beyond the potential-only floor |
| Independent checks | Exact, manufactured, spectral, algebraic, direct physical-quadrature and KKT/streamfunction checks | Verification separate from the recursive update formulas |

The nine potential-enrichment configurations comprise three legacy Dirichlet
contrasts, three Robin cooling strengths, one finer Robin search pair and two
altered sensor-threshold sets. The main pair is n=16 to n=64; the finer pair is
n=32 to n=128. Mesh sizes count Cartesian subdivisions per side, with two
triangles per square.

The main Robin limit is 0.30 for every sensor. The additional threshold cases
multiply that vector by `(1,1,0.65,1,1)` and `(1.3,0.8,1.2,0.8,1.3)`.
The material and PDE fields remain fixed within each threshold comparison.

## Workloads, solve counts and stopping

For eight-source mode selection, the training workload contains 128 simplex
mixtures for each Dirichlet concentration 0.2, 1 and 5, plus eight pure-source
vertices: **392 directions**, seed 20261205. Evaluation uses 2,048 mixtures per
concentration plus the vertices: **6,152 directions**, random seed 20261206.
Random mixtures are separate from training; the pure-source vertices are
intentionally shared. For two sources, 65 angles choose modes and a denser
1,025-angle grid evaluates them; the latter contains the training angles.

The standalone twelve-case Robin certificate sweep has no training stage. Its
6,152-direction stress set uses seed 20261205. These distributions are benchmark
choices, not a model of actual power-use probabilities. All datasets explicitly
retain their direction arrays or generation seeds.

The main scalar objective averages

$$
(\lambda_{\rm out}-\lambda_{\rm in})/
\lambda_{\rm in}^{(0)}
$$

over the evaluation directions. Its denominator is fixed at the initial inner
capacity. It is not an eight-dimensional volume. This workload objective is
used only after finite outer and finite positive initial inner capacities are
available.

Every accepted potential mode uses one combined potential RHS; every accepted
flux mode uses one combined streamfunction RHS. **Attempted solves and accepted
modes are recorded separately.** A rejected exhaustion attempt still counts.
The legacy energy policy, for example, can accept three modes after four
attempts. That legacy five-column example has only three distinct fields because
of collocated sources and sensors; the revised Robin case has thirteen distinct
right-hand sides.

Stopping because no eligible active target remains on a finite training set
is not the same as complete residual-space exhaustion. In the alternating-limit
case, capacity selection stops at eleven modes and its evaluated gap remains
approximately 3.72e-5 above the all-field potential-only result. The tight-sensor
case can match the evaluated capacity metric before all field directions have
been resolved. Such outcomes are retained in the data.

In the three two-field runs, thirteen potential and thirteen flux modes are
accepted, without a rejected attempt. Their final certificates agree with
complete fine-field corrections. The potential-only mean-gap floor is first
crossed after thirteen or fourteen total updates. That intermediate comparison
concerns the mean workload metric, not pointwise dominance over the entire
potential-only comparator. Nesting holds along the selective sequence.

Complete all-field block corrections and fine flux reconstructions are
**comparison calculations performed after selection**. They do not supply
snapshots or oracle values to the candidate policy. The one mixed KKT RHS per
two-field case is a separately counted post-selection validation of the SPD
streamfunction solve, not an algorithmic mode-generation cost.

## Verification and limits of the numerical evidence

The quadratic Robin solution `u=x-x*x/2`, with its exact nonzero Robin loading,
has mean `1/3`; all four tested meshes enclose this value. The exactly
representable affine solution `u=x` exposes a different issue: its theoretical
defect vanishes, but roundoff can exceed the computed tiny half-width. The saved
strict floating-point intervals fail this degenerate test. Both that failure
and the explicitly labeled diagnostic tolerance are reported; the intervals
were not silently widened.

For the homogeneous legacy problem, an independent double-sine expansion at
2,048 by 2,048 modes has a computed exact-arithmetic truncation bound below
2.445e-9 per response entry. Coefficient-box vertices are checked against the
output ellipsoids. Trigonometric sums and matrix evaluations still use ordinary
floating point.

The independent enrichment audit evaluates old RT0 fluxes at fine quadrature
points and reintegrates the actual updated bulk and Robin defects. It verifies
the potential downdate and the opposite-sign flux center correction independently
of the recursive matrix formulas. The two-field runs also check flux balance,
streamfunction/KKT equivalence, direct defect integration and signed-load
nesting. Finite references and sampled loads support implementation consistency;
they do not replace the continuous-load theorem.

## Important files and data

| Path | Contents and interpretation |
|---|---|
| `manuscript/Thermal_Operating_Envelopes_Revised.tex` | Primary revised manuscript; includes theory, references, generated tables and result sections |
| `manuscript/Shared_Ritz_Theory.tex` | Shared-correction analysis and assumptions |
| `manuscript/Two_Field_Results.tex` | Selective potential/flux results and cost interpretation |
| `manuscript/Revision_Budget_Table.tex` | Table regenerated from equal accepted-mode comparisons |
| `manuscript/Revision_Floor_Table.tex` | Table regenerated from initial, potential-only and refreshed-flux results |
| `manuscript/Thermal_Operating_Envelopes.tex` | Legacy manuscript, retained for context |
| `run_revision.py` | Thread-controlled revised pipeline with automatic legacy-reference prerequisite handling |
| `revision_engineering.py` | Mixed Dirichlet/Robin assembly, augmented RT0 certificate, twelve engineering cases and manufactured checks |
| `revision_enrichment.py` | Shared potential corrections, three selection policies, full-field and flux-refresh comparisons |
| `revision_enrichment_independent_audit.py` | Independent bulk/Robin quadrature and nested flux-refresh identity checks |
| `revision_twofield.py` | Selective alternating potential/flux correction, exact local RT transfer, SPD curl-space solve and explicit comparisons |
| `make_revision_figures.py` | Figures 11--18 as PDF/SVG/PNG and the two numerical LaTeX tables |
| `data/revision_engineering/results.json` and `.csv` | Twelve mesh cases, response/Gram matrices, coverage diagnostics and timing components |
| `data/revision_engineering/metadata.json` | Eight source and five sensor boxes, limits, film values, workload and quadrature definitions |
| `data/revision_engineering/bi*_n*.npz` | Computed fields, geometry, flux coefficients, centers, Grams and query intervals |
| `data/revision_engineering/reference_bi*.json` and `.npz` | n=256 P1 reference responses, n=128 comparison and reference geometry/fields |
| `data/revision_engineering/manufactured.json` | Both Robin manufactured tests, including the strict affine roundoff failure |
| `data/revision_enrichment/results.json` | Nine configurations, all three policies, per-step metrics, attempted counts and timing/audit components |
| `data/revision_enrichment/*_energy.npz`, `*_width.npz`, `*_capacity.npz` | Every saved certificate, capacities, direction sets, modes and coefficients |
| `data/revision_enrichment/*_all_field.npz` | Complete potential-only Ritz comparison on the same fine space |
| `data/revision_enrichment/independent_quadrature_audit.json` and `.npz` | Direct physical quadrature, center and flux-removal checks |
| `data/revision_twofield/results.json` | Three selective sequences, preparation, factorization/solve counts, comparisons and KKT audits |
| `data/revision_twofield/convergence.csv` and `summary.json` | Per-update curves, floor crossings and concise aggregate checks |
| `data/revision_twofield/robin_bi*_c10_n16_to_64.npz` | Full S/C histories, capacity arrays, potential/streamfunction modes and final fields |
| `data/convergence.json` and `.csv` | The 89 retained legacy mesh cases |
| `data/reference_c*.npz` | **Legacy n=256 full-field snapshots**, retained for visualization; these contain the older n=256 response matrices |
| `data/reference_response_c*.npz` and `data/reference_c*.json` | **Legacy upgraded n=512 response references**, used by the final legacy comparison fields |
| `data/series_reference.json` and `series_reference_c1.npz` | Independent homogeneous series reference, tail bounds and coefficient-box checks |
| `data/four_source.json` and `data/shifted_heater.json` | Supporting legacy four-source and geometry-perturbation studies |
| `data/revision_summary.json` | Summary generated with the revised figures |
| `notes/` | Mathematical audits, numerical reviews, implementation details and study limitations |
| `figures/` | Vector and raster publication figures; file numbering identifies figure groups, not necessarily manuscript float numbers |

All snapshot matrices have explicit field ordering in their driver. In the main
Robin case, columns are the eight source fields followed by the five adjoints;
the full Gram is13 by13, its source block is8 by8, and the corrected center is
5 by8. The public assembly functions return live scipy/skfem objects for further
analysis. Fine correction meshes must genuinely nest the coarse fitted mesh.
The two-field entry point checks these conditions and validates the reference
cache's film, contrast, grid and matrix shape.

## Timing and environment interpretation

The archived potential-only enrichment comparisons explicitly used one BLAS
thread. The archived Robin and two-field runs used the execution environment's
defaults. Their timings are compared within their respective experiments and
are not pooled across drivers. `run_revision.py` pins one thread for a new
reproduction; newly measured times can therefore differ from those printed in
the supplied manuscript.

The two-field selective total includes fine matrix assembly, exact potential
and flux transfers, curl-space assembly, two factorizations, candidate scans,
attempted solves and updates. The batched kernel is supplied with common
preparation already done. A fair comparison must add that preparation to the
batch, without adding it a second time to the selective total. Matched recorded
incremental totals are:

| Robin coefficient | Selective total, seconds | Batched total with matching preparation, seconds |
|---:|---:|---:|
|0.5|0.393917|0.284241|
|2|0.564347|0.425672|
|8|0.383217|0.243440|

These totals exclude the common coarse certificate, reference calculations,
evaluation/audits and file output as documented in the timing fields. The batch
is faster in these small cases. Timing values are single-environment descriptive
measurements, not a general performance guarantee.

The legacy `time_total` key and its exported alias
`assembly_solve_seconds` include assembly, P1 solves, RT0 reconstruction and
defect integration. They exclude angle evaluation, marking, mesh refinement and
file writing. They are not end-to-end adaptive runtime. Newer datasets separate
these scopes more explicitly.

## Legacy pipeline

The legacy numerical order remains available through:

```bash
python run_all.py
```

That driver runs `fem_envelope.py`, `supplementary.py`,
`independent_checks.py` and `export_metrics.py`. The supplementary stage upgrades
the legacy response references to n=512 while retaining the n=256 full-field
snapshots. This distinction is intentional and should be preserved when making
new plots. The archived legacy mesh-refinement results do not show universal
superiority of the original envelope indicator.

## Authorship review, copyright and license

The revised manuscript contains a declaration of AI-assisted formulation,
implementation, checks and writing. The package is provided for the named
authors' scientific review; it does not assert that final independent author
approval, submission or journal acceptance has occurred.

**Copyright notice and license: not specified in the supplied materials.**
No license file, copyright assignment or public-domain dedication is supplied
by this package.
