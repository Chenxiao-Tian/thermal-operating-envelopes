# Independent mathematical and implementation audit

Date: 2026-12-05. Scope: `fem_envelope.py`, the continuous PDE certificate, and the proposed multi-load operating-envelope extension. This note records an independent derivation and the limits of the evidence. It is not a proof of publication-level novelty.

## 1. Model and scope

Let V = H_0^1(Omega), with a(u,v) = integral_Omega k grad(u).grad(v), k bounded above and below by positive constants. The implementation uses a unit square, full homogeneous Dirichlet data, fitted elementwise-constant conductivity, and normalized piecewise-constant source and sensor functions. For source i, u_i solves a(u_i,v) = F_i(v). For sensor m, z_m solves a(v,z_m) = J_m(v).

The load parameter is p and u(p) = sum_i p_i u_i. The certified quantities are region-average temperatures J_m(u) = integral_{S_m}u / |S_m|. They are bounded linear functionals. They are not pointwise maxima. Satisfying every region-average constraint does not prove a bound on max_x u(x).

Source functions integrate to one. In a thin-plate interpretation with thickness t, reference conductivity kappa_0 and temperature scale DeltaT_0, dimensionless load amplitudes map to physical source powers P_i = t kappa_0 DeltaT_0 p_i. Any proposed numerical values of those scales are illustrative until a device and its boundary conditions have been validated.

## 2. Equilibrated flux signs and certificate

Use physical heat flux sigma_i = -k grad(u_i). Reconstruct tau_i in H(div) with div(tau_i) = f_i. For dual flux rho_m, require div(rho_m) = g_m. Set

    r_i = tau_i + k grad(u_hi),
    s_m = rho_m + k grad(z_hm).

All norms and inner products on flux defects below use k^{-1} weighting. Define

    G_ij = <r_i,r_j>_{k^{-1}},
    eta_zm^2 = <s_m,s_m>_{k^{-1}},
    C_mi = J_m(u_hi) + R_i(z_hm) + (1/2)<r_i,s_m>_{k^{-1}},
    R_i(z_hm) = F_i(z_hm) - a(u_hi,z_hm).

The residual correction is zero for exact Galerkin solves on the common space. Including it makes the identity valid for arbitrary conforming approximate states when flux equilibration is exact.

For every real load vector p, not merely the sampled plotting directions,

    |J_m(u(p)) - C_m p| <= R_m(p),
    R_m(p) = (1/2) eta_zm sqrt(p^T G p).

The center correction has a plus sign. This is a classical centered primal-dual hypercircle/constitutive-relation bound specialized to linear load combinations. The manuscript must not claim this scalar bound as newly invented.

### Proof and the coefficient-error ellipsoid

Let P be the orthogonal projection in L2(Omega)^d onto the closed weighted-gradient space {k^{1/2}grad(v): v in V}. Write the scaled defect as rbar_i = k^{-1/2}r_i. Since tau_i - sigma_i is divergence free,

    P rbar_i = -k^{1/2}grad(u_i-u_hi).

Let T = 2P-I. It is an isometric self-adjoint reflection. The analogous identity holds for sbar_m. Galerkin orthogonality, or the explicitly retained residual correction, then yields

    d_mi := J_m(u_i)-C_mi = (1/2)<rbar_i,T sbar_m>.

Define R: R^n -> L2(Omega)^d by Rp = sum_i p_i rbar_i. Then G = R*R and d_m = (1/2)R*T sbar_m. Consequently

    d_m belongs to range(G),
    d_m^T G^dagger d_m <= eta_zm^2 / 4.

Here G^dagger denotes the Moore-Penrose inverse. The support function of this ellipsoid gives the displayed load-direction bound. This is a useful proposition for the paper because it states precisely which deterministic coupling is retained. It is not a probability distribution or a statistical covariance estimate.

## 3. Convex safe set and radial capacities

Let t_m > 0 be prescribed sensor thresholds and p >= 0. The inner set

    S_in = {p >= 0 : C_m p + (eta_zm/2)||G^{1/2}p||_2 <= t_m for all m}

is a convex second-order-cone representable subset of the true safe set. Each true sensor response is linear in p, so the exact safe set for this fixed linear PDE is polyhedral. The curvature of the computed inner envelope reflects the error enclosure, not nonlinear thermal physics.

The set defined using C_m p - R_m(p) <= t_m for every m is a superset of the true safe set. It is generally not convex or second-order-cone representable. A point is certified unsafe when at least one lower sensor bound exceeds its threshold.

For a nonnegative direction w with ||w||_2 = 1, let U_m = C_m w + R_m(w) and L_m = C_m w - R_m(w). When U_m > 0, define

    lambda_in = min_m t_m/U_m,
    lambda_out = min_{m : L_m > 0} t_m/L_m.

The minimum over an empty set is infinity. These bounds enclose the true radial capacity lambda_star. A zero or negative L_m is not evidence of an infinite physical capacity; it means that this sensor supplies no finite outer bound on that mesh.

The code's geometric settings produce positive U_m. A generic implementation should check that assumption explicitly instead of dividing by a nonpositive upper response.

## 4. Triangle baseline and strict improvement condition

The same center can be paired with the triangle radius

    R_tri,m(p) = (eta_zm/2) sum_i |p_i| sqrt(G_ii).

Triangle inequality proves R_m(p) <= R_tri,m(p) for every p. Therefore the Gram inner set contains the triangle inner set, and its outer enclosure is no wider along every ray for which the formulas are defined. This comparison requires the same states, fluxes and center.

For two sources, define rho = G_12/sqrt(G_11 G_22). For nonnegative p and x=p_1 sqrt(G_11), y=p_2 sqrt(G_22), the radius ratio is

    R_Gram/R_triangle = sqrt(x^2+y^2+2 rho x y)/(x+y).

For x=y this reduces to sqrt((1+rho)/2). Strict improvement occurs unless the relevant scaled residual fields are positively collinear. No gain should be promised for rho close to one. This deterministic residual inner-product coupling is familiar in offline/online residual-norm evaluation for reduced-basis methods; the research contribution must be formulated at the envelope and adaptation level.

## 5. Elementwise allocation and adaptation

For a load direction w and sensor m, define

    A_K(w) = w^T G_K w,
    B_mK = integral_K k^{-1}|s_m|^2,
    eta_p = sqrt(sum_K A_K),
    eta_z = sqrt(sum_K B_mK).

The nonnegative allocation

    r_mK(w) = (1/4)[(eta_z/eta_p) A_K + (eta_p/eta_z) B_mK]

satisfies sum_K r_mK = R_m(w). If a norm is zero, the corresponding radius is zero and the allocation must be handled by a limiting/zero branch.

The band-area diagnostic is E = (1/2) integral_0^{pi/2}(beta^2-alpha^2)dtheta, with alpha=lambda_in and beta=lambda_out. With interval centers and active constraints held fixed, the radius sensitivity for the active inner/outer sensor is

    dE/dR_m = t_m^2/(C_m w +/- R_m)^3,

where the plus sign is for the inner boundary and minus sign for the outer boundary. Both contributions are positive. Multiplying these weights by r_mK and summing the angular quadrature gives the implemented indicator. The omitted common angular step has no effect on bulk marking.

This is a heuristic first-order marking rule. Mesh refinement also changes centers, active constraints and globally reconstructed fluxes. The derivation does not establish contraction, monotonicity, or rate optimality of the adaptive loop. Such claims must not be made.

A rigorous but potentially conservative scalar allocation is available if needed: choose the active inner sensor a and assume L_a>0. Then

    beta-alpha <= t_a/L_a - t_a/U_a
               = 2 t_a R_a/(C_a^2-R_a^2).

Allocate the right side proportionally through r_aK. This does not by itself prove adaptive contraction either.

## 6. Conditional envelope convergence theorem

Assume finite fixed sources and sensors, energy estimators eta_ui <= A_i h^{s_u}, eta_zm <= B_m h^{s_z}, and exact directional responses j_m(w)>=j_min>0 uniformly over nonnegative unit directions. Then R_m(w)=O(h^{s_u+s_z}) uniformly.

For sufficiently small h so that all R_m <= j_min/4, L_m >= j_min/2 and U_m >= j_min. Therefore

    0 <= lambda_out-lambda_in
       <= max_m [2 t_m R_m/(C_m^2-R_m^2)]
       <= 4 t_max R_max/j_min^2
       = O(h^{s_u+s_z}).

Sensor switching does not invalidate this estimate because the minimum of a finite vector is 1-Lipschitz in the infinity norm. When s_u=s_z=s, the conditional rate is O(h^{2s}), or O(N^{-s}) for two-dimensional quasi-uniform meshes. The area gap has the same order if outer capacities are uniformly bounded. This is inherited product-estimator behavior, not a separate superconvergence phenomenon.

For a true decision margin delta>0, a safe point is certified once all relevant radii are smaller than delta/2; an unsafe point is certified once that holds for a violating sensor. At an exact threshold the method may remain unresolved indefinitely. Budget exhaustion must be reported as unresolved.

## 7. RT0 reconstruction and integration

With global RT0 edge flux coefficients t, weighted mass matrix M, integrated-divergence matrix B, P1-to-RT gradient coupling H and P1 state vector u_h, solve

    [ M  B^T ] [t     ] = [-H u_h       ],
    [ B   0  ] [lambda]   [integral_K f ].

All boundary flux degrees of freedom remain free for the full-Dirichlet problem. The reconstructed flux is globally H(div)-conforming. The full-Dirichlet divergence constraints have no global zero-integral compatibility requirement.

For fitted constant k,f,g and affine triangles, defect products have degree at most two; degree-two triangle quadrature is exact in exact arithmetic. Adaptive refinement preserves original interfaces because it subdivides existing fitted triangles.

The global minimum-norm flux is independent of the chosen conforming state in exact arithmetic: <tau,grad(u_h)>=-F(u_h) is constant over feasible equilibrated tau. Global saddle reconstruction is therefore a valid reproducible prototype but should not be described as cheap local flux recovery. Its solve cost and scalability must be included in performance comparisons.

Useful independent identities are

    G_ij = tau_i^T M tau_j - u_i^T A u_j

for exact Galerkin/equilibrium solves, and, for a compliant sensor g=f_i,

    interval = [J(u_hi), J(u_hi)+eta_ui^2].

Computing defects directly at quadrature points, as in the code, is more stable than subtracting two large energies. The energy identities are appropriate validation checks.

## 8. Floating-point and reference limitations

The theorem requires exact equilibration and integration; the implementation uses double precision and sparse direct solves, not outward-rounded interval arithmetic. It records algebraic residuals and exact-polynomial quadrature order. These support a numerically checked realization of a mathematically guaranteed method. They do not constitute machine-verified enclosure proofs.

The maximum integrated element residual max_K |B tau - Fdiv| should be supplemented with the L2 divergence residual sqrt(sum_K residual_K^2/area_K). A raw integrated residual can hide scaling on very small elements.

With residual source delta_f=f-div(tau), an energy correction can be bounded by C_P ||delta_f||_L2/sqrt(k_min); a formal fully validated bound additionally requires verified norm evaluation and a rigorously bounded Poincare constant. This correction is not implemented in the reported certificate and should not be implied.

Dense P1 reference solutions are numerical comparison solutions. The two-grid change is evidence of reference stability, not a rigorous bound on reference error. Seeing every sampled reference value inside an enclosure is a useful check, not a replacement for the continuous proof. Angular trapezoidal areas and sampled maximum radial gaps are numerical diagnostics; the proof of loadwise inclusion holds for every p, while the plotted integral areas have not themselves been enclosed by validated quadrature.

## 9. Code-review outcome

The current implementation was checked for physical-flux signs, KKT constraint signs, source/sensor normalization, homogeneous boundary treatment, polynomial quadrature, matrix indices, residual correction, nonnegative-direction triangle baseline, radial positivity handling, and band-area sensitivity. No mathematical error invalidating the current fitted benchmark was found. The implemented area-gradient weighting agrees with the frozen-center differentiation above. The code correctly labels this as a heuristic.

The principal reporting risks are overstating novelty, describing region-average constraints as peak-temperature safety, treating numerical reference solutions as exact, claiming unconditional convergence of the proposed marking, or claiming formally verified floating-point certificates. The manuscript should explicitly avoid each of these.

## 10. Literature positioning references to verify in the manuscript

- Classical output bounds with adaptive heat-transfer computations predate this work: "A posteriori finite element output bounds with adaptive mesh refinement: application to a heat transfer problem in a three-dimensional rectangular duct", CMAME, publisher record https://www.sciencedirect.com/science/article/pii/S0045782502004206 .
- Equilibrated-flux goal estimation is established: "Goal-oriented error estimation based on equilibrated-flux reconstruction for finite element approximations of elliptic problems", publisher record https://www.sciencedirect.com/science/article/pii/S004578251400348X .
- Unified modern treatment: "Goal-oriented error estimation based on equilibrated flux and potential reconstruction for the approximation of elliptic and parabolic problems", publisher record https://www.sciencedirect.com/science/article/pii/S0898122123003000 .
- Offline/online error estimation is established in reduced-basis methods: S. Sen, K. Veroy, D.B.P. Huynh, S. Deparis, N.C. Nguyen and A.T. Patera, "Natural norm a posteriori error estimators for reduced basis approximations", Journal of Computational Physics 217 (2006), 37-62, DOI 10.1016/j.jcp.2006.02.012, author-hosted paper https://www.mit.edu/~cuongng/project/rbm7/rbm7.pdf .
- An explicit modern residual-Gram derivation from a research-software author course is at https://feelpp.github.io/course-rom/rom/certification/residual-bound.html . Prefer the foundational papers for formal citation.

The independently defensible contribution is the integration and experimental study of continuum multi-load sensor constraints, deterministic cross-load residual information, radial capacity certificates, and operating-envelope-driven marking. A broader literature search is necessary before making any priority claim.

## 11. Independent Fourier-reference audit for unit conductivity

For k=1 on the unit square and a normalized rectangle B=[a,b]x[c,d], let

    I_n(a,b) = [cos(n pi a)-cos(n pi b)]/(n pi),
    F_B(n,m) = I_n(a,b) I_m(c,d)/|B|.

The exact source-to-sensor response is

    J_m(u_i) = (4/pi^2) sum_{n,m>=1} F_i(n,m) F_sensor(n,m)/(n^2+m^2).

Since |F_B(n,m)|<=4/(pi^2 |B| n m), truncation to 1<=n,m<=N has absolute error bounded by

    64/(9 pi^4 |B_i| |B_sensor| N^3).

Proof: split the omitted index set into n>N and m>N, allowing overlap. Bound 1/[n^2 m^2(n^2+m^2)] by 1/(n^4 m^2) in the first tail, use sum_{n>N}n^{-4}<=1/(3N^3), and use sum_{m>=1}m^{-2}=pi^2/6. The second tail is identical. For both rectangle areas 1/64 and N=2048 the bound is about 3.48e-8. This agrees with the independently derived bound of the literature-review agent.

A sharper computable tail bound follows from Parseval. With orthonormal sine basis 2 sin(n pi x)sin(m pi y), define

    E_B = 1/|B| - 4 sum_{1<=n,m<=N} F_B(n,m)^2.

Then the response truncation error is at most sqrt(E_source E_sensor) / [pi^2((N+1)^2+1)]. The denominator is a lower bound for every omitted eigenvalue. The sums are separable for rectangles. This bound must be computed conservatively if claimed as an interval-arithmetic result; ordinary double precision still has rounding error.

To independently check the simultaneous-load ellipsoid, the spectral response row lies in a two-dimensional coefficient box a_Fourier +/- tail. The maximum of (a-C)^T G^{-1}(a-C) over that box occurs at a vertex because the quadratic is convex. Evaluating all four vertices and comparing with eta_z^2/4 validates the complete omitted-series response box against the theoretical coefficient ellipsoid, rather than checking only a finite list of load directions. The claimed mathematical coverage remains subject to floating-point evaluation error unless outward rounding is used.
