# Revised manuscript package — 5 December 2026

## Start here

- `deliverables/Thermal_Operating_Envelopes.pdf`: revised English manuscript.
- `deliverables/Review_and_Revision_CN.pdf`: Chinese review and revision report.
- `deliverables/Highlights.docx`: four concise journal highlights.
- `manuscript/Thermal_Operating_Envelopes_Revised.tex`: editable main manuscript.
- `README.md`: methods, reproducibility commands, data inventory and limitations.

Authors are Chenxiao Tian, Princeton University (ct3471@alumni.princeton.edu),
and Zehui Zhu (Loris), University of Toronto (loris.zhu@alumni.utoronto.ca),
with shared first authorship. These university affiliations were explicitly
confirmed by the user. Corresponding author, CRediT roles, funding and
competing-interest declarations remain author-provided submission information.

## Two archives

`Manuscript_and_Figures.zip` is the smaller review and editing package. It
contains all manuscript sources, all 18 figure groups in PDF/SVG/PNG, all
experiment code, JSON/CSV numerical summaries, and the four NPZ arrays needed
by `make_revision_figures.py`. It can compile the revised manuscript and redraw
all revised figures without rerunning the experiments. Most other full spatial
arrays are omitted to reduce download size. The supplied experiment drivers can
regenerate them; use the full archive to obtain the archived arrays directly.

`Thermal_Operating_Envelopes_Source.zip` contains all of the above plus every
archived NPZ array for the legacy and revised studies. This is the complete
reproduction and inspection package.

Both archives extract to `thermal_paper/`. Each contains a `MANIFEST.json`
with relative paths, byte counts and SHA-256 hashes for every included file
except the manifest itself. Transient rendering files, TeX logs, tool receipts
and local environment files are excluded. The archives were checked by reading
all ZIP members and verifying their CRCs.

## Reproduction

Read `README.md` before running. The numerical entry point is
`python run_revision.py`; the plotting-only command is
`python make_revision_figures.py`. The runner pins BLAS/OpenMP thread settings
for a new reproduction and records new elapsed times without reinterpreting
the thread settings used for the supplied historical runs.

Compile the English manuscript with two pdflatex passes from `manuscript/`.
The Chinese review uses XeLaTeX and Noto Serif/Sans CJK SC fonts. The authoring
script for Highlights requires python-docx, which is separate from the pinned
numerical requirements.

## Original material and evidence scope

`manuscript/Thermal_Operating_Envelopes.tex` is the earlier paper, retained for
comparison. The primary revised source has `_Revised` in its name. The earlier
research guide source and reusable meta-prompt remain historical supporting
material; use the new review report for the current scientific assessment.

The calculations concern a linear two-dimensional heat-conduction model and
regional mean-temperature constraints. They are computed benchmark evidence,
not measurements of a physical device. Continuous enclosure theorems assume
exact equilibrium and inner products; the computations use ordinary double
precision. The manuscript reports the zero-defect floating-point limitation,
mixed selector performance and faster batched comparator explicitly.

This package is a revised manuscript for author review and submission
preparation. It does not assert author approval of every scientific claim,
journal submission, editorial endorsement or guaranteed acceptance.
