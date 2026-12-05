# Independent editorial review of the revised manuscript

Reviewed: `manuscript/Thermal_Operating_Envelopes_Revised.tex`, its introduction/theory/results/reference fragments, and the first 22-page revised PDF. Date: 2026-12-05. This is a critical internal review, not a prediction of editorial acceptance or an exhaustive priority proof.

## Assessment

The revised paper has a coherent finite-element numerical-methods contribution and a credible FEAD-oriented engineering interpretation. The principal contribution is now the shared full-certificate projection update, its opposite center signs for conforming and admissible-flux corrections, and interval nesting for every load combination. This is substantially more precise than the original Gram-versus-triangle comparison. The latter is correctly retained only as a secondary consequence of a known norm inequality.

The introduction treats hypercircle/constitutive-relation-error bounds, certified reduced-basis outputs, goal-oriented enrichment and vector-valued outputs as established. Hoang et al. (2016), Zahm et al. (2017), Creusé et al. (2023), Yano (2018) and Zhang (2020) are meaningfully positioned, rather than merely appended to the bibliography. There is no unsupported priority claim. The residual novelty risk is intellectual proximity to classical projection/CRE identities: a referee can reasonably regard parts of the algebra as consequences of that framework. The manuscript therefore should retain its narrow formulation and explicit all-load nesting result, and should not be described externally as a demonstrated breakthrough or as guaranteed publishable.

The experiments support the stated scope. The eight-source/five-sensor Robin problem gives thirteen distinct states; the three cooling cases test both correction fields; physical quadrature and exact/Fourier checks provide independent diagnostics. The paper distinguishes the continuous mathematical theorem from ordinary-double-precision computations and finite-mesh reference values. The observed selector advantage is mixed, and the batched sparse-direct comparator is faster. Those negative results are stated directly in the abstract, results and conclusions. No larger experiment is required to make these particular claims honest.

## Text issues reported for correction

1. The introduction should call the nine comparisons configurations, not nine material/cooling cases: they include a mesh pair and altered threshold sets.
2. Robin assumptions should require a positive lower bound on the coefficient, or explicitly impose the relevant weighted trace regularity; the defect contains its inverse square root. Boundary/domain regularity and a positive-measure Dirichlet part should be stated precisely.
3. The streamfunction right-hand side and its residual-screening proxy should be defined, rather than leaving `r_flux` unexplained.
4. Runtime comparisons must charge common preparation consistently and accurately describe actual threading. The text should retain the no-speedup conclusion.
5. The AI declaration should appear immediately before the references, after appendices, under the current publisher policy. It should not assert author review or approval that has not occurred.
6. Numbered bibliography entries should follow first citation. All nineteen keys are cited and all citations resolve.

The parent reported applying these items in the final build.

## Bibliographic checks

All five newly added close-work references were verified against publisher or author primary sources during the literature audit. All nineteen bibliography keys occur in the revised text; no missing or uncited item was found. Two potentially suspicious titles were checked again and should not be silently corrected: Yano (2016) really uses “simultaneous finite-element reduced-basis refinement,” and Mell et al. (2023) uses “Support vectors machines.” Verified DOI records are https://doi.org/10.1051/m2an/2015039 and https://doi.org/10.1016/j.strusafe.2023.102321.

## Visual review of the initial revised build

All twenty-two pages were rendered and visually inspected. No content clipping, missing mathematical symbols, unresolved reference markers, or plot/table overlap was observed. Three presentation fixes were reported: overlapping minor/major horizontal tick labels in Figure 2(a); excessive vertical space on the float-only page containing Figure 4 and Table 3; and a one-line discussion continuation at the top of the following page. The final recompiled PDF still needs the requested follow-up visual check.

## Submission facts still belonging to the authors

The supplied co-first-author names and email addresses can be printed as instructed. Following this scientific review, the user explicitly confirmed the affiliations: Chenxiao Tian — Princeton University; Zehui Zhu (Loris) — University of Toronto. These have now been added to the active manuscript and supporting materials. Corresponding-author designation, funding, competing interests, CRediT roles, and author approval remain unprovided. These administrative facts distinguish a reviewable manuscript package from an actually submitted or author-approved paper.


## Final-build visual follow-up

The exact 22-page PDF of 847,239 bytes (SHA-256 `ff72f381c519045c521798e871f865770814948b6e3021b3e7982d5861b72bc1`) was rendered and all pages visually inspected. The author names, equal-first statement and email block are correct as instructed. All seven figures, all three numbered tables, and the appendix inventory are readable. The previous Figure 2 tick collision and sparse float page are fixed. References now appear in first-citation order, and the AI declaration is immediately before the references. No clipping, missing reference marker, equation overflow, or content overlap was found.

Three minor pagination details were reported for final polishing: a one-line continuation after Figure 5 on page 17 (“complete residual-space saturation.”); a one-line continuation at the top of page 19 (“successively tighter certificates at intermediate correction budgets.”); and the first line of the Figure 7 introductory paragraph stranded at the bottom of page 17 before continuing on page 18. These are cosmetic, not scientific blockers. Shortening the first two preceding paragraphs and keeping the Figure 7 introduction together should resolve them. Other reviewed content passes the stated visual/editorial check.


## Final disposition: PASS

The final cosmetic rebuild was checked on pages 16–19, the only affected pages. The one-line continuations are gone; the target-exhaustion paragraph fits completely, the allocation-path setup has two complete lines at the page foot, and Section 7.5 starts cleanly at the top of page 19. The timing caveats and charged preparation terms remain visible. No new overlap or clipping was introduced.

Final accepted audit artifact: 22 pages, 847,019 bytes, SHA-256 `b11802689a643397fac44b4493a79da126875d1db9eedb87be6568243fe35cc9`. Based on the full preceding-page review and this targeted recheck, the English PDF passes the requested visual/editorial QA. No remaining scientific or presentation blocker was identified within the reviewed scope. This disposition is an internal quality check, not author approval or a journal acceptance prediction.
