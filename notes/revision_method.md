# Revision method: shared Ritz corrections and nested operating-envelope certificates

Independent derivation and implementation guidance, 2026-12-05. This note proposes a substantive extension of the original residual-Gram prototype. It does not claim that Ritz projection, hypercircle bounds, reduced-basis enrichment, or goal-oriented greedy algorithms are new. The specific contribution to assess is the shared rank-one update for an entire multi-load certificate, an exact endpoint-improvement characterization, and nested operating envelopes with an explicit fixed-flux limitation.

## 1. Recommended backbone

Retain the original equilibrated primal and adjoint fluxes, but improve all conforming primal and adjoint fields using one shared spatial correction vector at a time. A single fine-space right-hand-side solve supplies that vector; all q+M fields and their small certificate matrices are updated by scalar residual evaluations and rank-one operations. Each accepted correction shrinks every output interval for every load vector in exact arithmetic. The resulting inner safe sets grow and outer sets shrink, independently of which target is selected.

This is stronger than the original mesh-indicator claim: it gives a genuine monotonicity theorem. It also exposes a saturation floor due to unchanged fluxes. A later global reconstruction on a nested flux space has a corresponding monotonicity theorem and can remove that floor. Arbitrary unrelated flux reconstructions do not inherit that result.

## 2. Common energy setting, including Robin boundaries

Let V be the homogeneous Dirichlet energy space and let

\[
a(v,w)=\int_\Omega k\nabla v\cdot\nabla w
 +\int_{\Gamma_R}hvw,\qquad h>0.
\]

For source i, let

\[
F_i(v)=\int_\Omega f_i v+\int_{\Gamma_R}r_i^{\rm data}v.
\]

The PDE boundary law is \(k\partial_nu+hu=r_i^{\rm data}\), so physical flux \(\tau=-k\nabla u\) satisfies \(\tau\cdot n=hu-r_i^{\rm data}\). The engineering experiment has homogeneous Robin loading; the manufactured checks use nonzero data.

Use the Hilbert space

\[
\mathcal H=L^2(\Omega)^d\times L^2(\Gamma_R),\qquad
\mathcal Yv=(k^{1/2}\nabla v,h^{1/2}v).
\]

For any conforming approximation \(u_i^h\) and flux with \(\operatorname{div}\tau_i=f_i\), define

\[
r_i=\left(k^{-1/2}(\tau_i+k\nabla u_i^h),
 h^{-1/2}(h u_i^h-\tau_i\cdot n-r_i^{\rm data})\right).
\]

Then, for every \(v\in V\), integration by parts gives the critical identity

\[
\langle r_i,\mathcal Yv\rangle=-R_i(v),\qquad
R_i(v)=F_i(v)-a(u_i^h,v).
\tag{1}
\]

An analogous defect \(s_m\) and residual \(D_m(v)=J_m(v)-a(z_m^h,v)\) apply to every adjoint. This augmented formulation reduces to the original one when the Robin boundary is empty. On Neumann boundaries, the normal flux must be imposed and the h^{-1} term omitted; h=0 must not be inserted into the Robin formula.

The existing centered certificate is

\[
C_{mi}=J_m(u_i^h)+R_i(z_m^h)+\tfrac12\langle r_i,s_m\rangle,
\quad G_{ij}=\langle r_i,r_j\rangle,
\quad \eta_m^2=\|s_m\|^2,
\]

\[
J_m(u(p))\in[L_m(p),U_m(p)]
=C_mp\pm\tfrac12\eta_m\sqrt{p^TGp}.
\tag{2}
\]

The algebraic residual term must be retained. The theorem below does not require the starting fields to be exact Galerkin approximations.

## 3. Shared rank-one Ritz correction theorem

**Theorem 1.** Let \(\phi\in V\) satisfy \(a(\phi,\phi)=1\). Define

\[
b_i=R_i(\phi),\qquad d_m=D_m(\phi),
\]

and update every field using the same vector:

\[
u_i^{h,+}=u_i^h+b_i\phi,\qquad
z_m^{h,+}=z_m^h+d_m\phi.
\tag{3}
\]

Keep the equilibrated fluxes unchanged. Then

\[
G^+=G-bb^T,\qquad
\eta_m^{+,2}=\eta_m^2-d_m^2,\qquad
C^+=C+\tfrac12db^T.
\tag{4}
\]

For the full Gram matrix S of all q primal and M adjoint defects, let c=(b,d). The complete update is simply \(S^+=S-cc^T\).

**Proof.** By (1), the new defects are

\[
r_i^+=r_i+b_i\mathcal Y\phi
=r_i-\langle r_i,\mathcal Y\phi\rangle\mathcal Y\phi,
\]

and likewise for s_m. Thus they are orthogonal projections onto the complement of the unit vector \(\mathcal Y\phi\), proving the Gram updates. Directly using the residual-corrected center,

\[
J_m(u_i^{h,+})+R_i^+(z_m^{h,+})
-J_m(u_i^h)-R_i(z_m^h)=b_id_m,
\]

while \(\langle r_i^+,s_m^+\rangle-\langle r_i,s_m\rangle=-b_id_m\). Hence the center moves by \(+b_id_m/2\).

**No orthogonality hypothesis is required for this one-step identity or its validity.** Choosing phi energy-orthogonal to previously accepted corrections is nevertheless important for interpreting the accumulated update as the Ritz projection onto an expanding space and for avoiding repeated work.

## 4. Every output interval is nested for every load vector

Fix p and m, and put

\[
e=\sqrt{p^TGp},\quad z=\eta_m,\quad B=b^Tp,\quad D=d_m.
\]

If e,z>0, define x=B/e and y=D/z. Projection implies |x|,|y|<=1. The old radius is \(\rho=ez/2\); the new center shift is \(\rho xy\), and the new radius is

\[
\rho^+=\rho\sqrt{(1-x^2)(1-y^2)}.
\]

Cauchy--Schwarz in R^2 gives

\[
|xy|+\sqrt{(1-x^2)(1-y^2)}\le1.
\tag{5}
\]

Therefore

\[
L_m(p)\le L_m^+(p)\le J_m(u(p))
\le U_m^+(p)\le U_m(p)
\quad\text{for every }p\in\mathbb R^q.
\tag{6}
\]

Zero-norm cases follow by continuity and force the corresponding projection coefficient to vanish. The result holds simultaneously for all loads and all sensors, including negative transformed load coordinates when they represent the same physical cone.

**Operating-set corollary.** Inner admissible sets increase and outer admissible sets decrease after every correction. Every radial inner capacity is nondecreasing; every outer capacity is nonincreasing. For finite capacities, any fixed nonnegative weighted sum of radial widths or relative widths is nonincreasing. In two dimensions the exact unresolved area is nonincreasing. Its fixed-node positive-weight quadrature is also nonincreasing. No property of the target-selection heuristic is needed for these facts.

This monotonicity does not prove fast convergence, optimal target selection, or a speed advantage.

## 5. General finite-dimensional correction spaces and the fine Ritz oracle

Let W have basis w_alpha, energy matrix \(K_W\), and residual evaluation matrix B with columns for all primal and adjoint problems. The correction vectors solve the Ritz residual equations in W. Their energy Gram matrix is

\[
E=B^TK_W^{-1}B.
\]

The corrected certificate is

\[
S^+=S-E,\qquad
C^+=C+\tfrac12 E_{\rm dual,primal}.
\tag{7}
\]

If W_1 is contained in W_2, their output intervals are nested. The difference between the two Ritz projections is an orthogonal projection onto the added energy subspace, so the proof of (5) applies verbatim.

The full fine-space Ritz solve for all q+M right-hand sides gives the best certificate in this conforming-correction family on that fixed fine space with those unchanged fluxes: it contains every smaller correction space, and its intervals are inside their intervals. It is a necessary saturation comparator. It is not an oracle for the exact PDE error or for all possible flux reconstructions.

If every accepted phi is a fine-space residual Riesz representative and the initial state is coarse Galerkin, all correction vectors belong to the span of the q+M full fine correction solutions. Thus the relevant rank is at most q+M. Reaching that rank can recover the full fixed-flux fine Ritz certificate, although a given target policy may stop or stall earlier.

## 6. Exact endpoint gains and a one-right-hand-side optimal surrogate

The exact output-endpoint improvements are

\[
\Delta U:=U-U^+
=\rho\left[1-xy-\sqrt{(1-x^2)(1-y^2)}\right],
\]

\[
\Delta L:=L^+-L
=\rho\left[1+xy-\sqrt{(1-x^2)(1-y^2)}\right].
\tag{8}
\]

The arithmetic--geometric mean inequality yields

\[
\Delta U\ge\frac{ez}{4}(x-y)^2,\qquad
\Delta L\ge\frac{ez}{4}(x+y)^2.
\tag{9}
\]

For small projection coefficients these are also the leading quadratic improvements. Equality in the displayed lower bound holds when |x|=|y|.

Let W_f be the eligible fine correction space. Define normalized residual functionals

\[
\ell_-(v)=R_p(v)/e-D_m(v)/z,
\qquad
\ell_+(v)=R_p(v)/e+D_m(v)/z,
\quad R_p=\sum_i p_iR_i.
\]

Solve exactly one fine Ritz problem

\[
a(\psi_\pm,v)=\ell_\pm(v)\quad\forall v\in W_f.
\tag{10}
\]

If psi is nonzero, choose \(\phi_\pm=\psi_\pm/\|\psi_\pm\|_a\). Riesz representation proves

\[
\max_{\phi\in W_f,\,\|\phi\|_a=1}|\ell_\pm(\phi)|^2
=\|\psi_\pm\|_a^2.
\tag{11}
\]

**Theorem 2.** The difference mode phi_minus maximizes the guaranteed lower bound in (9) for decreasing the selected upper output endpoint. The sum mode phi_plus maximizes the guaranteed lower bound for increasing the selected lower endpoint. The respective achieved guaranteed improvement is at least

\[
\frac{ez}{4}\|\psi_\pm\|_a^2.
\tag{12}
\]

This theorem optimizes the stated lower-bound surrogate, not the exact endpoint improvement and not the global operating-domain objective. The distinction should be explicit.

**Sign rule:** use the difference for expansion of an inner safe capacity (reduce U); use the sum for contraction of an outer capacity (increase L). Reversing this rule is a substantive implementation error. The same rule holds with Robin terms because they are included in a and both residuals.

If the current states are Galerkin on the existing common space, the normalized residual functionals vanish there, and their fine Ritz representatives are automatically energy-orthogonal to that space in exact arithmetic. Reorthogonalization is recommended numerically. For arbitrary initial approximations, either allow the full fine correction space or explicitly impose the desired orthogonal complement; the one-step theorem itself remains valid.

## 7. Capacity improvements and active-constraint switching

For a selected sensor with positive coefficients, the individual inner-capacity improvement is exactly

\[
\frac{t}{U-\Delta U}-\frac{t}{U}
=\frac{t\,\Delta U}{U(U-\Delta U)}.
\tag{13}
\]

The individual outer-capacity reduction is

\[
\frac{t}{L}-\frac{t}{L+\Delta L}
=\frac{t\,\Delta L}{L(L+\Delta L)}.
\tag{14}
\]

These expressions describe the selected sensor. They must not be silently identified with the global minimum over sensors.

Let alpha be the old inner capacity and m an old active inner sensor. If delta_m is its improvement from (13), then

\[
0\le\alpha^+-\alpha\le\delta_m.
\]

If \(\gamma=\min_{j\ne m}(t_j/U_j-\alpha)\) is the old separation from the other inner constraints, nesting of every sensor gives the useful lower bound

\[
\alpha^+-\alpha\ge\min(\delta_m,\gamma).
\tag{15}
\]

At a tie gamma can vanish, even when the selected endpoint improves.

For an old active outer sensor m with finite positive L, let epsilon_m be (14). Then

\[
\beta-\beta^+\ge\epsilon_m.
\tag{16}
\]

A different sensor becoming active can only increase that reduction. In computations, simply reevaluate all small-matrix output intervals after the rank-one update and take the minima. This is cheap and treats switching exactly.

For more than two powers, a weighted sample of directions gives a directional diagnostic. Dirichlet-simplex samples do not by themselves approximate uniform spherical measure or power-domain volume. Do not label the sampled mean radial gap a q-dimensional volume without the appropriate measure transformation.

## 8. Fixed-flux saturation and the compliant obstruction

Let P be the projection onto the full energy-gradient space. In the ideal limit of exact conforming fields with the original fluxes fixed,

\[
r_i^\infty=(I-P)r_i,\qquad
s_m^\infty=(I-P)s_m.
\]

These are flux-reconstruction errors. The limiting center and radius are

\[
C_{mi}^\infty=A_{mi}+\tfrac12\langle r_i^\infty,s_m^\infty\rangle,
\quad
\rho_m^\infty(p)=\tfrac12\|s_m^\infty\|\,\|\sum_i p_i r_i^\infty\|.
\tag{17}
\]

They need not collapse to the exact output.

In the compliant case where the selected load functional equals the output and primal/dual approximations and fluxes coincide, x=y for every conforming mode. Equation (8) gives **zero upper-endpoint improvement**. The normalized difference right-hand side is zero. The upper complementary-energy value remains fixed while the lower energy value improves. In the full-Dirichlet, homogeneous-data setting, that unchanged upper bound is simply the weighted reconstructed-flux energy. The Robin formulation has the analogous augmented complementary energy.

This is an exact limitation, not an implementation failure. A plateau must be compared with the full fixed-flux fine Ritz oracle and reported. If the desired operating accuracy is below that floor, the flux approximation must also be improved.

## 9. Nested flux enrichment removes the floor without losing monotonicity

Let Z be a linear space of admissible flux corrections with zero divergence and zero normal correction on any prescribed Neumann boundary. In the Robin product space, a correction a maps to

\[
\mathcal Za=(k^{-1/2}a,-h^{-1/2}a\cdot n).
\]

Its range is orthogonal to the energy-gradient space because integration by parts gives \(\langle\mathcal Za,\mathcal Yv\rangle=0\). With conforming states fixed, exact minimum-defect reconstruction in an enriched common feasible flux space removes the projection of every defect onto the newly available solenoidal space:

\[
r_i^+=r_i-Q_Zr_i,\qquad s_m^+=s_m-Q_Zs_m.
\]

If E_flux is the Gram matrix of those projections, then

\[
S^+=S-E_{\rm flux},\qquad
C^+=C-\tfrac12(E_{\rm flux})_{\rm dual,primal}.
\tag{18}
\]

The sign of the center correction is opposite to conforming Ritz enrichment. The same inequality (5) proves all-load interval nesting. Thus alternating conforming and feasible-flux enrichment preserves monotonically improving capacity brackets.

A full global RT0 refresh on a refined mesh has this property when the old RT space is embedded in the new one, the data are unchanged and exactly representable, and both reconstructions are global minimizers. The original coarse flux is a feasible point in the fine affine constraint set; minimization is an orthogonal projection over its divergence-free differences. The argument also covers Robin boundary norms with the same h and boundary partition.

Consequently, complete solves on nested conforming P1 and RT0 spaces also have nested centered output intervals in exact arithmetic. This is a monotonicity result, not an optimality theorem for mesh marking. Arbitrary flux recovery, changes of coefficient geometry, unrelated meshes without a common embedding, or inexact equilibration do not automatically satisfy it.

For a single unit solenoidal mode with projections b and d, flux enrichment reverses the endpoint sign rule: the sum promotes upper-endpoint decrease; the difference promotes lower-endpoint increase. A constrained homogeneous-divergence mixed solve can construct such a mode. This optional extension need not be implemented if a full nested flux refresh already demonstrates the saturation mechanism.

## 10. Stable implementation: avoid repeated cancellation of small Gram matrices

The rank-one formulas are exact mathematical identities, but repeated subtraction S <- S-cc^T can lose relative accuracy after substantial enrichment. Use them for predicted scores and inexpensive online updates, then regularly recompute from actual defect fields.

Recommended implementation:

1. Assemble and factor the fine Robin energy matrix once. Charge assembly and factorization to every compared strategy.
2. Prolong the coarse conforming states and original equilibrated fluxes exactly to the common fine integration mesh. Subdivision preserves fitted piecewise-constant data and the RT0 polynomial fields; interpolation must preserve normal continuity and divergence.
3. Form a target right-hand side from the current primal and adjoint residual vectors. One backsolve computes psi. Remove projections onto accepted correction vectors with two-pass energy Gram--Schmidt, then normalize with the full energy matrix including Robin terms.
4. Recompute b and d by direct residual-vector dot products with the final normalized phi. Do not reuse coefficients from before orthogonalization.
5. Update all state columns. Recompute their volume and boundary defects against the unchanged fluxes at exact-order quadrature. The direct residual-field computation is preferred to subtracting two large energies.
6. Form weighted defect columns D by multiplying each volume/boundary quadrature value by the square root of its quadrature weight. Then S=D^TD. Compute centers from their defining output plus residual plus half-cross expression.
7. For a large or nearly dependent source basis, take a thin QR factorization D_primal=QR and evaluate the source norm online as ||R p||. This avoids cancellation in p^TGp and stores the same geometric information. Do not silently replace a materially negative quadratic form or eigenvalue by zero.
8. Record the discrepancy between direct recomputation and the rank-one identities, energy orthogonality defects, the fine-solve residual, source/divergence balance, and the largest observed interval-nesting violation on the fixed test workload. These are diagnostics, not directed-rounding proofs.

Keeping a low-rank state representation is possible: U=U_base+Phi Bcoeff. Only accepted spatial vectors need be stored, together with their coefficients for all right-hand sides. Full state arrays can be reconstructed for final verification and figure generation. The costs of quadrature and residual evaluation must still be counted.

An inexact fine solve does not invalidate the one-step projection theorem if the actual conforming phi is normalized and b,d are its actual residual evaluations: any such phi is eligible. It does invalidate a claim of attaining the exact optimizer in (11). Floating-point normalization and evaluation errors remain outside a formally verified certificate unless explicitly enclosed.

## 11. Required comparisons and cost accounting

The minimum useful comparison set is:

- Original residual-Gram certificate on the coarse fields, with zero enrichment.
- A conventional normalized output-width greedy policy using the same one-vector generator, the same number of fine solves, and the same eligible correction space.
- The proposed operating-endpoint or capacity-oriented target policy, changing only the selection objective.
- Full fine Ritz solves for all q+M fields while keeping the original fluxes, establishing the attainable floor on that fine space.
- Full fine primal/adjoint and nested global flux reconstruction, showing what improving the flux space adds.

If candidate modes are trial-solved and rejected, all those solves count. If an oracle Gram of fine residual Riesz representatives is used to score every possible target, constructing that oracle costs q+M fine solves and must not be described as a zero-cost selector. Both greedy policies should receive the same candidate construction and sign-selection resources.

Report accepted correction rank, actual right-hand-side solves, assembly/factorization time, backsolve time, orthogonalization/update time, quadrature/recomputation time, and query time. A batch of q+M fine solves may be faster than sequential greedy solves despite using more right-hand sides. A result should not be called an end-to-end speedup unless the measured complete workflow supports it.

The new method is useful even if one case shows little wall-time gain: it supplies monotone certificates, a precise degree of certification per accepted common correction, and a transparent stopping/saturation rule. Such qualitative benefits should not substitute for honest performance comparison.

## 12. Literature position and restrained claim

Two close primary-source precedents must be discussed explicitly:

- K. C. Hoang, P. Kerfriden and S. P. A. Bordas, "A fast, certified and tuning free two-field reduced basis method for the metamodelling of affinely-parametrised elasticity problems", Computer Methods in Applied Mechanics and Engineering 298 (2016), 121-158. DOI: https://doi.org/10.1016/j.cma.2015.08.016 . Publisher record: https://www.sciencedirect.com/science/article/pii/S0045782515002741 . This uses constitutive-relation-error certification and greedy enrichment of primal and flux reduced spaces, including a goal-oriented construction.
- O. Zahm, M. Billaud-Friess and A. Nouy, "Projection-Based Model Order Reduction Methods for the Estimation of Vector-Valued Variables of Interest", SIAM Journal on Scientific Computing 39(4) (2017), A1647-A1674. DOI: https://doi.org/10.1137/16M106385X . This treats vector-valued goals, primal/dual projection spaces and goal-oriented greedy construction.

The defensible proposed distinction is a common spatial correction that updates the full source/sensor certificate by rank-one algebra; explicit lower bounds on individual upper/lower endpoint improvements; the corresponding sum/difference Ritz selection; and monotone inner/outer multi-load operating sets, together with a demonstrated fixed-flux floor and nested flux refresh. These are deductions within established projection and hypercircle frameworks. Priority must not be asserted without a more exhaustive comparison of the full preceding papers.

## 13. Audit of the Robin implementation

The current revision_engineering.py was inspected. Its boundary KKT right-hand side -H_bulk U + H_robin U - R_boundary, augmented defects h u_h - tau.n - r, complete Robin residual correction, and manufactured boundary data are consistent with (1). Degree-two quadrature is exact for the fitted constant engineering data and P1/RT0 defect products; degree-six quadrature is sufficient for the stated polynomial manufactured Robin data.

The affine manufactured example has zero exact primal defect. Its floating-point center error can exceed the product radius at the scale of 1e-15, which the script reports transparently. That is appropriate evidence of the distinction between exact-arithmetic analytical guarantees and ordinary floating-point realization. It must not be hidden or repaired by an arbitrary unproved interval widening.
