# Strict revision audit: novelty, implementable contribution, and FEAD preparation

Reviewed: 5 December 2026. Internal research/editing note; no manuscript edits made.

## 1. Editorial decision

The current manuscript is a transparent and well-verified computational study, but its present central result is not a sufficiently strong methods contribution for a confident FEAD submission. The full residual norm must dominate the sum-of-component norm bound; the 20–38% numerical improvements establish the relevance of retaining interactions, not a new error-estimation principle. The mesh indicator is explicitly heuristic and does not outperform the conventional multi-goal baseline consistently. The additional theorem is a conditional consequence of product-estimator convergence. Neither a longer paper nor more attractive figures resolves that novelty problem.

The current numerical setup is also unusually low dimensional: two source patches and three sensors give only three distinct right-hand sides, while the four-source extension uses four collocated sensors. This is adequate for verification and visualization but weak evidence for a many-query computational advantage. Total timing is not yet measured, and free P1 unknown counts exclude the mixed reconstruction systems.

Recommendation: proceed with the shared conforming Ritz-defect enrichment proposed during this revision, and make its exact low-rank certificate update, all-load interval nesting, fixed-flux reuse, and operating-domain selection the core. Do not add an SDP or polygonal approximation merely to create another algorithmic ingredient. This recommendation is a plausible research direction, not a finding that its novelty or superiority is already established.

## 2. Eight closest primary papers

The following records were checked against publisher or author/institutional primary pages. The first, second, third, fifth and sixth are especially important additions when discussing the proposed enrichment. Existing older foundations should remain cited where actually used.

1. **K. C. Hoang, P. Kerfriden, S. P. A. Bordas (2016).** “A fast, certified and ‘tuning free’ two-field reduced basis method for the metamodelling of affinely-parametrised elasticity problems.” *Computer Methods in Applied Mechanics and Engineering* **298**, 121–158. DOI: [10.1016/j.cma.2015.08.016](https://doi.org/10.1016/j.cma.2015.08.016). [Publisher](https://www.sciencedirect.com/science/article/pii/S0045782515002741); [author manuscript](https://orca.cardiff.ac.uk/id/eprint/80422/1/TFRBM.pdf). **Closest algorithmic collision:** CRE/hypercircle certification with goal-oriented greedy trial enrichments of primal, flux and adjoint reduced spaces. Therefore, choosing an enrichment by its output-bound improvement is established. The proposed fixed-flux, shared-vector, all-load monotone update is more specific. A conventional output-width-greedy comparator using the same candidate set is essential.

2. **Olivier Zahm, Marie Billaud-Friess, Anthony Nouy (2017).** “Projection-Based Model Order Reduction Methods for the Estimation of Vector-Valued Variables of Interest.” *SIAM Journal on Scientific Computing* **39**(4), A1647–A1674. DOI: [10.1137/16M106385X](https://doi.org/10.1137/16M106385X). [Publisher](https://epubs.siam.org/doi/10.1137/16M106385X). The paper treats vector outputs, primal/dual approximation spaces, an enhanced projection construction and greedy algorithms. Merely reusing one enriched space for many outputs, or selecting goal-oriented basis vectors, is not an unoccupied contribution.

3. **Emmanuel Creusé, Serge Nicaise, Zuqi Tang (2023).** “Goal-oriented error estimation based on equilibrated flux and potential reconstruction for the approximation of elliptic and parabolic problems.” *Computers & Mathematics with Applications* **146**, 323–338. DOI: [10.1016/j.camwa.2023.07.008](https://doi.org/10.1016/j.camwa.2023.07.008). [Publisher](https://www.sciencedirect.com/science/article/pii/S0898122123003000); [authors’ institutional record](https://www.uphf.fr/en/ceramaths/publications?doctype_s=ART&page=9). A computable output correction plus a bounded primal–dual product remainder, including richer dual approximation, is established. This rules out presenting ordinary enriched-adjoint correction as the new estimator.

4. **Núria Parés, Ngoc-Cuong Nguyen, Pedro Díez, Jaime Peraire (2021).** “A posteriori goal-oriented bounds for the Poisson problem using potential and equilibrated flux reconstructions: Application to the hybridizable discontinuous Galerkin method.” *Computer Methods in Applied Mechanics and Engineering* **386**, 114088. DOI: [10.1016/j.cma.2021.114088](https://doi.org/10.1016/j.cma.2021.114088). [Publisher](https://www.sciencedirect.com/science/article/pii/S0045782521004199); [author PDF](https://www.mit.edu/~cuongng/project/hdg11/hdg11.pdf). This is a direct foundation for guaranteed output bounds from conforming potentials and equilibrated primal/adjoint fluxes. The base enclosure and its validity for the continuous PDE must be attributed accordingly.

5. **Shun Zhang (2020).** “Primal-Dual Reduced Basis Methods for Convex Minimization Variational Problems: Robust True Solution a Posteriori Error Certification and Adaptive Greedy Algorithms.” *SIAM Journal on Scientific Computing* **42**(6), A3638–A3676. DOI: [10.1137/19M1281551](https://doi.org/10.1137/19M1281551). [Publisher](https://epubs.siam.org/doi/10.1137/19M1281551). Primal–dual gap certification, a generalized Prager–Synge identity, and balanced adaptive greedy treatment of FE and reduced-basis errors are already developed. The revision should not claim the first continuum-certified primal–dual enrichment or first adaptive balancing principle.

6. **Masayuki Yano (2018).** “A Reduced Basis Method for Coercive Equations with an Exact Solution Certificate and Spatio-Parameter Adaptivity: Energy-Norm and Output Error Bounds.” *SIAM Journal on Scientific Computing* **40**(1), A388–A420. DOI: [10.1137/16M1071341](https://doi.org/10.1137/16M1071341). [Publisher](https://epubs.siam.org/doi/10.1137/16M1071341). Exact weak-solution output certification, offline–online decomposition and simultaneous spatial/parameter adaptation are established, including a thermal-block example. Use the published year 2018, not a 2017 submission date.

7. **Mark Ainsworth, Richard Rankin (2012).** “Guaranteed computable bounds on quantities of interest in finite element computations.” *International Journal for Numerical Methods in Engineering* **89**(13), 1605–1634. DOI: [10.1002/nme.3276](https://doi.org/10.1002/nme.3276). [Publisher](https://onlinelibrary.wiley.com/doi/10.1002/nme.3276); [institutional record](https://strathprints.strath.ac.uk/40298/). Fully computable elliptic output bounds without unknown multiplicative constants are established. Keep this as a foundation rather than a distant generic citation.

8. **Igor Mozolevski, Serge Prudhomme (2015).** “Goal-oriented error estimation based on equilibrated-flux reconstruction for finite element approximations of elliptic problems.” *Computer Methods in Applied Mechanics and Engineering* **288**, 127–145. DOI: [10.1016/j.cma.2014.09.025](https://doi.org/10.1016/j.cma.2014.09.025). [Publisher](https://www.sciencedirect.com/science/article/pii/S004578251400348X); [author institutional record](https://publications.polymtl.ca/11028/). This directly combines dual-weighted residual ideas and equilibrated primal/dual fluxes. More accurate adjoints and residual corrections should be compared within this established framework.

Other existing manuscript context remains relevant: Sen et al. (2006) for certified parameter possibility regions, Endtmayer et al. (2019) for multiple-output adaptivity, and Mell et al. (2023) for safe/fail classification. If the revision explicitly analyzes inexact correction solves, add Mallik, Vohralík and Yousef, *JCAM* 366 (2020), 112367, DOI [10.1016/j.cam.2019.112367](https://doi.org/10.1016/j.cam.2019.112367), rather than implying that algebraic-error-aware goal bounds are new.

### Search scope and limit

Searches included current publisher results for enriched/equilibrated adjoints, hypercircle reduced bases, goal-oriented greedy bound minimization, monotone output enclosures, residual Gram updates and recent 2024–2026 developments. No exact published match to the shared rank-one all-load interval-nesting formula below was located in this scoped search. This is not proof of absence. Several 2026 search hits were unrelated or unreviewed and are not needed for positioning. Do not use a “first” claim.

## 3. What the shared Ritz extension actually contributes

This section is an independent mathematical assessment, not a claim taken from the cited papers.

Let a unit-energy conforming direction satisfy a(φ,φ)=1. For the current conforming approximations define

    b_i = F_i(φ) − a(u_i,φ),
    d_m = J_m(φ) − a(φ,z_m).

Keep all equilibrated fluxes fixed and update u_i⁺=u_i+b_i φ and z_m⁺=z_m+d_m φ. Integration by parts with the equilibrated flux gives the exact inner products needed for

    G⁺ = G − b bᵀ,
    (η_m⁺)² = η_m² − d_m²,
    C⁺ = C + ½ d bᵀ.

The last identity requires the general center retaining the residual correction; it should not be derived by silently reimposing coarse Galerkin orthogonality after an arbitrary update. A shared energy-orthonormal collection gives the corresponding block downdates. If “Ritz enrichment” is used as the term, state whether the new directions are orthogonal only to earlier corrections or also to the original coarse FE space; the exact certificate identities allow arbitrary initial conforming approximations, while a full Galerkin interpretation has additional projection requirements.

For a load vector p, put x²=pᵀGp, y²=η_m², α=bᵀp, β=d_m. The key inequality is

    |αβ| + sqrt((x²−α²)(y²−β²)) ≤ xy.

This is Cauchy–Schwarz in two dimensions. Therefore the absolute center movement plus the new half-width is at most the old half-width. Every output interval is nested for every load vector, not merely for sampled directions. The derived inner operating sets expand monotonically and outer sets contract monotonically. The theorem does not establish that a particular greedy choice is optimal or that its finite candidate set is complete.

The defensible novelty package is therefore specific: a fixed-equilibrium certificate can be maintained by shared low-rank downdates while all engineering constraints inherit interval nesting, and enrichment directions can be selected using the resulting operating-domain change. Orthogonal projection, Pythagorean reduction, Cauchy–Schwarz, primal–dual correction and greedy enrichment are inherited components.

### Essential limitation: a fixed-flux floor

Fixed equilibrated fluxes contain a component orthogonal to the weighted gradient space. Conforming potential corrections cannot remove that component. In the ideal limit of enriching through all conforming gradients, the residual Gram matrix retains the Gram matrix of these solenoidal components, and each adjoint norm retains its solenoidal norm. Thus this construction can plateau even after the potential error is removed. It cannot be advertised as producing arbitrarily tight bounds without flux refresh or a larger admissible-flux space.

A plateau is a scientific result to explain, not a failure to hide. Include a comparison against full fine potential/flux recomputation and distinguish reusable certificate improvement from convergence of the entire FEM/reconstruction method.

## 4. Concrete implementation recommendation

### Recommended first implementation

Implement the exact shared-vector update on a common finer conforming P1 search mesh, while retaining coarse RT0 fluxes. Use a finite dictionary of fine edge/patch hat functions, or small patch residual solves, and energy-orthogonalize accepted directions. Evaluate each candidate through the small updates to G, C and η², and select by the decrease in a prescribed sampled operating-domain objective. Recheck the accepted update using direct field integration as an implementation audit.

Do not use only element-interior bubbles. For coarse P1 fields and piecewise-constant fitted conductivity, integration of the constant gradient against an interior bubble gradient vanishes. Such bubbles respond to element source terms but miss interelement flux-jump errors, which can be crucial near material interfaces. Fine edge/patch functions can represent this information.

Balanced primal/dual residual correction directions from a fine sparse solve are a useful second implementation and potentially more effective per accepted vector. They should be generated only when selected by a clearly specified rule, or their whole precomputation must be charged. If fine residual corrections for every q+M right-hand side are generated first, the experiment studies basis/rank compression; it does not show a reduction in PDE-query count. A common stiffness factorization does not make all its right-hand-side solves and candidate scans free.

### Required comparisons using identical underlying fields and budget accounting

1. Unenriched full-Gram certificate: establishes the actual gain beyond the old paper.
2. Energy-greedy shared enrichment: selects by total reduction in primal/adjoint energy error information.
3. Output-width-greedy shared enrichment: selects by a normalized worst/summed output half-width objective, using the same candidates. This addresses the closest Hoang-style algorithmic idea without claiming to reimplement every part of that paper.
4. Proposed operating-domain-greedy shared enrichment: selects by actual candidate update of the geometric objective, including the center change, not only a frozen-center derivative.
5. Full enriched-adjoint or all-state fine solve with refreshed fluxes: measures how much the fixed-flux reuse sacrifices and what extra cost achieves.

A triangle baseline can remain as a secondary explanatory ablation, but cannot carry the revised novelty claim.

For a fixed candidate dictionary, compare equal accepted-vector budgets and report total candidate scan/orthogonalization costs. For solve-generated candidates, compare equal sparse right-hand-side counts and total runtime. Report separately: mesh assembly, factorization, RHS solves, flux reconstruction, candidate creation, candidate evaluation, orthogonalization, certificate updates and online queries. Do not infer timing from free-node counts.

### Minimum useful benchmark expansion

Keep the existing two-source case for pictures and independent Fourier verification. Add a noncollocated case such as eight sources and five sensors, with some active and some inactive constraints. Existing examples have only three or four independent RHSs; exact fine residual directions saturate after at most that many independent vectors, making a small-budget result nearly inevitable. For the new case, prespecify several threshold sets that change which sensor bounds the domain; otherwise a method can appear superior only because the scenario was tailored to its objective.

Use q=2 for actual area metrics. For q>2, report directional capacity statistics with a fixed test distribution and retained coordinate directions; avoid calling them volume reductions. Evaluate on a held-out dense directional set as an empirical generalization check, while proving all-load certificate containment independently. Maintain at least one adverse or neutral case.

### Decision rule for the final paper

If the shared-update theorem and implementation pass but domain-greedy selection performs similarly to output-width-greedy, position the contribution as monotone reusable certification with evaluated selection strategies. If it consistently reduces uncertainty at a measured equal cost across distinct active-constraint configurations, the decision-oriented selection can be a coequal contribution. If the improvement is only versus triangle aggregation or uncharged precomputation, the revision has not closed the original editorial gap.

## 5. Polygon and SDP ideas

An adaptive polygonal approximation of a known conic safe set mainly reduces query/plotting cost; it does not reduce discretization uncertainty. It also introduces an approximation whose containment orientation must be proved. This is lower priority than the shared enrichment.

Intersections of several valid coefficient sets can improve support functions, but require additional genuinely informative certificates. Sampling more directions from the same ellipsoid does not create new physical error information. A generic SDP using residual correlation is not justified unless an additional, valid cross-output constraint excludes coefficient errors admitted by the current set. The cost of certifying the optimizer and its tolerance would also need treatment. No SDP is recommended for this revision.

## 6. FEAD scope and current preparation requirements

### Verified directly from current official publisher pages

The official FEAD scope emphasizes mathematical foundations, implementation and challenging engineering applications; routine application of existing FE techniques to widely studied problems is disfavored. This supports the recommendation to lead with a substantive computational mechanism rather than the heat-conduction application alone. Source: [official FEAD description](https://shop.elsevier.com/journals/finite-elements-in-analysis-and-design/0168-874X), accessed 5 December 2026.

The live FEAD-specific Guide for Authors URL is [here](https://www.sciencedirect.com/journal/finite-elements-in-analysis-and-design/publish/guide-for-authors). Direct retrieval failed repeatedly in the research tool. Search exposed copies and third-party summaries, but this audit does not treat them as verified primary evidence. In particular, FEAD-specific mandatory/optional status of highlights and its exact data-policy tier should be rechecked in the live submission interface before actual submission. Do not claim this entire guide was successfully read.

The following publisher-wide instructions were directly verified and are enough to prepare the files now:

- **Highlights:** prepare a separate editable Word file containing 3–5 bullets, each at most 85 characters including spaces. The official general page describes final-file-stage use; this alone does not establish that FEAD requires highlights at initial submission. [Elsevier highlights](https://www.elsevier.com/researcher/author/tools-and-resources/highlights).
- **Author contributions:** supply an accurate CRediT statement with roles agreed by the authors; roles do not themselves determine eligibility for authorship. [Official CRediT guidance](https://www.elsevier.com/researcher/author/policies-and-guidelines/credit-author-statement).
- **Competing interests:** prepare the declaration file. Elsevier's current Editorial Manager instructions identify the manuscript and competing-interest declaration as mandatory files; journal-specific extra files vary. [Official submission support](https://www.elsevier.support/publishing/answer/author-guide-to-editorial-managers-new-submission-experience).
- **Funding and data/code:** add factually correct funding and availability statements. The reproducible package exists, but a package in the working folder is not a deposited, citable public dataset. A repository DOI should appear only after an actual deposit; do not invent one. The precise FEAD data-policy tier remains unverified in this audit.
- **Author block:** use only supplied names, affiliation addresses, corresponding-author contact and roles. Do not fill unknown affiliations, grants, ORCID identifiers or contributions by inference.

### Current AI disclosure policy relevant to this manuscript

Elsevier's current official policy requires a separate manuscript-preparation declaration before references; AI used in code/research methods also needs reproducible Methods disclosure. Identify tool/model, purpose and actual oversight. Code-derived plots are allowed when faithfully reproducible from the study data; AI-created explanatory diagrams need caption disclosure. These provisions were verified on the current policy, which differs from older blanket descriptions of image restrictions. [Official AI policy](https://www.elsevier.com/about/policies-and-standards/generative-ai-policies-for-journals).

The existing declaration's broad disclosure of formulation, proof/code and verification assistance is appropriate. It should not be reduced to “language polishing.” A statement that human authors reviewed and approved everything must describe a completed author action, not a future requirement disguised as fact. Prepare the concrete author/declaration material, then obtain missing real author information through the parent workflow.

## 7. Suggested revised focus and contribution wording

Working title: **Monotone shared-space enrichment of equilibrated finite-element bounds for thermal operating envelopes**.

Defensible contribution sentence, conditional on implementation validation:

“We formulate a shared conforming correction procedure that reuses equilibrated fluxes, maintains the multi-load output certificate through low-rank updates, and produces nested output intervals for the continuous load family. Candidate corrections are selected by operating-domain improvement and evaluated against energy- and output-oriented selection under matched computational budgets.”

Avoid: “first certified adaptive thermal method,” “new hypercircle theory,” “first goal-oriented greedy enrichment,” “guaranteed optimal selection,” “guaranteed runtime speedup,” and “publication-ready” before the revised evidence and actual author review exist.

## 8. Retrieval references for the parent agent

Useful tool source IDs (open or search them in the parent before citing in a user-facing answer):

- Hoang primary publisher: `turn791255204search0`; author PDF: `turn339141894view0`.
- Zahm primary: `turn934982370view0`.
- Creusé primary: `turn934982370search1`.
- Parés primary: `turn106439671search1`; author PDF: `turn106439671search24`.
- Zhang primary: `turn339141894view1`; publication details: `turn106439671view0`.
- Yano primary: `turn922205952view0`; publication details: `turn103012211view2`.
- Ainsworth primary institutional record: `turn922205952view1`.
- Mozolevski primary publisher: `turn922205952search0`; author record: `turn922205952search5`.
- Official FEAD scope: `turn582779218view0`.
- Official AI policy: `turn830684687view2`.
- Official highlights: `turn684710462view1`.
- Official CRediT: `turn684710462view0`.
- Official submission file requirements: `turn364687402search4`.

