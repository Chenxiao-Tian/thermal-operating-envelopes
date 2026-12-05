# Final numerical and reproducibility review of the revised manuscript

## Scope

Reviewed `manuscript/Thermal_Operating_Envelopes_Revised.tex`,
`Two_Field_Results.tex`, the generated budget/floor tables,
`make_revision_figures.py`, and the saved engineering, enrichment and two-field
results. No edits were made to the root manuscript or figure script. The
permitted non-output-changing input/cache guards were added to
`revision_twofield.py`.

The revised manuscript's numerical headline statements and table entries match
the saved calculations. The two material timing/initialization wording issues
identified during review have been corrected in the inspected manuscript:
thread settings are now distinguished by experiment, and preparation is no
longer double-counted in the two-field timing comparison.

## Headline checks

| Statement | Data check |
|---|---|
| Legacy mesh-study count | 89 unique cases:31+29+29 across contrasts1,10,100 |
| Revised engineering count |12 cases:3 films times4 meshes |
| Shared-enrichment configurations |9 cases times3 policies; all stored reference checks pass |
| Selective two-field sequences |3 cases;13 accepted potential and13 accepted flux modes each |
| Legacy Gram improvement range |19.93597%--24.05876%, correctly rounded19.94%--24.06% |
| Dirichlet first capacity mode |0.2017920165 to0.1324691071, reduction34.35364% |
| Primary Robin potential-only reduction |0.1165479335 to0.0526194292, reduction54.85168% |
| Primary full fine certificate |0.00942679183, approximately91.91% below initial |
| Principal capacity versus width at4modes |ratio1.05944777, or5.94% worse |
| Tight sensor3, capacity versus width at4modes |ratio0.92716445, or7.28% better |
| Alternating limits at8modes |ratio0.90958313, or9.04% better |
| Alternating stopping gap above all-field floor |3.71788098e-5 |
| Two-field versus potential-only floor, Bi2 |82.08496% reduction |
| Same, Bi0.5 |81.96197% reduction |
| Same, Bi8 |81.75793% reduction |
| Largest shared assembled-center audit error |4.08006962e-15 |

All entries in `Revision_Budget_Table.tex` and `Revision_Floor_Table.tex` are
consistent with their source JSON and percent scaling. The budget table uses
accepted modes, not attempted solves. The floor table's final percentage is the
reduction from the initial certificate to the all-field potential-only floor.

## Counts, directions and stopping

The eight-source shared-enrichment selection set contains392 directions:
128 draws for each concentration0.2,1,5 plus8vertices. Its evaluation set has
6,152 directions:2,048 draws for each concentration plus8vertices. Training and
random evaluation seeds are20261205 and20261206. The common pure-source axes
are intentionally not held out. The q=2 evaluation grid contains the training
grid, which is correctly described as a denser deterministic evaluation.

The standalone twelve-case Robin certificate sweep uses its own6,152-direction
stress set generated with seed20261205, with no training stage. This is a small
scope clarification to retain in the final protocol or README; the seed06
statement applies to the shared-enrichment/two-field evaluation mixtures.

Attempted solve counts now include rejected terminal attempts. In the legacy
Dirichlet energy cases, three accepted modes can require four attempted solves.
The larger Robin cases have thirteen distinct right-hand sides, unlike the
collocated two-source visualization example.

The alternating-threshold capacity run stops after eleven accepted modes by
finite-training target exhaustion and remains3.72e-5 above the evaluated
all-field floor. The manuscript correctly avoids calling that complete residual
span saturation. First crossing of the potential-only floor in the two-field
experiment refers to the mean fixed-normalizer metric, not pointwise dominance
over the complete potential-only comparator at that intermediate step.

## Finite and zero bounds

The radial formulas correctly ignore nonpositive denominator constraints and
assign an empty minimum infinity. The workload objective additionally requires
finite outer capacities and finite positive initial inner capacities. The
manuscript now states this initialization condition and the need to improve an
initial approximation if it fails. All executed workload cases satisfy it.

The affine Robin test is accurately described as an arithmetic-limit example:
strict uninflated floating-point intervals do not contain the exact mean when
the theoretical defect vanishes. The nontrivial quadratic test contains its
exact mean on all four meshes. No machine-verified guarantee is inferred from
those finite-precision checks.

The mathematical generality would be clearest with an explicit uniformly
positive lower bound on h, or an explicit assumption that the weighted boundary
defects belong to L2. Every executed h is a positive constant and satisfies the
stronger condition automatically.

## Directional engineering figure

The Figure18 path satisfies sum(w)=1 exactly to floating-point precision:
six fractions remain0.05 while source1 and source4 share0.70. Its smallest
initial output lower denominator is0.04466764, so the plotting routine's direct
positive-denominator formulas are valid for every plotted point. Initial,
potential-only and two-field intervals all contain the specified n=256
reference along this path. The limiting reference sensors are1 and3, so the
reported active-sensor switch is real.

The illustrative dimensional conversion is consistent:10W/(m K) times0.002m
times50K gives a1W power scale; limit0.30 gives15K; Bi2 withL0.10m corresponds
to200W/(m2K). These are stated illustrative scales, not measured properties.

## Timing corrections and comparable totals

Only the saved potential-only enrichment run explicitly records one BLAS thread.
The engineering/two-field runs used execution defaults. The revised text now
states this accurately, confines comparisons within experiments, and explains
that a new runner may pin all future reproductions. Existing archive timings
must not be relabeled retrospectively as a single-thread benchmark.

The selective two-field incremental total already includes fine assembly,
flux/curl setup and both transfers. The batched kernel omits preparation. The
following like-for-like incremental totals add
fine_potential_assembly+flux_setup+potential_transfer to the batched kernel:

| Bi | Selective total, s | Batch total with matching preparation, s |
|---:|---:|---:|
|0.5|0.393917|0.284241|
|2|0.564347|0.425672|
|8|0.383217|0.243440|

All exclude the common coarse certificate, reference/comparison validation,
evaluation/audit work and file output as documented. Thus the revised
0.38--0.56s versus0.24--0.43s comparison is supported. Neither accepted-mode
counts nor smaller streamfunction dimension are used as a substitute for an
actual speedup measurement.

## Pipeline dependencies

A complete additive execution order is:

1. Optionally regenerate the legacy datasets with `run_all.py`; otherwise retain
   the archived legacy data, especially `reference_c1.json`,
   `reference_c10.json` and `reference_c100.json` required by the Dirichlet
   enrichment comparisons.
2. Run `revision_engineering.py`.
3. Run `revision_enrichment.py`.
4. Run `revision_enrichment_independent_audit.py`.
5. Run `revision_twofield.py`.
6. Run `make_revision_figures.py` and optionally the legacy `make_figures.py`.
7. Compile the revised LaTeX from the `manuscript/` directory.

The independent audit requires the Robin Bi2 reference generated in step2.
The figure script requires all three revised result groups and writes the
numerical tables before LaTeX compilation. All currently included LaTeX input
files exist. A standalone figure driver should create `figures/` if needed;
the provided archive already contains it, but directory creation makes clean
regeneration more robust.

A runner that skips the optional legacy run should check for its required
archived references and fail clearly or regenerate them, rather than silently
proceed with missing data. Setting BLAS environment variables must precede the
Python subprocess imports. Reproduced timings can differ from the archived
ones even when the numerical results agree.

## Permitted API guards implemented

`revision_twofield.run_case` now rejects:

- noninteger or non-fitted mesh sizes; each must be a positive multiple of16;
- a fine Cartesian grid that is not an integer multiple of the coarse grid;
- nonfinite or nonpositive Robin/conductivity coefficients;
- negative or noninteger update budgets.

The reference cache is accepted only when film, contrast, n=256, response
matrix dimensions and finite entries match the requested case. Otherwise the
reference is recomputed. Noninteger contrast values get distinct output tags.
All archived configurations pass these guards unchanged. Only invalid-input
checks were executed after the changes; the numerical experiments were not
unnecessarily repeated.
