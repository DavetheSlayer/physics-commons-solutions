# PC-5599. Orientation cuts the periodic weight of a real eigenfunction to 1/4

Partial result. The question on the problem page is not settled: this note does not decide whether a semiclassical measure of Laplace eigenfunctions can charge a closed geodesic.

## 0. Target, and what is not claimed

The authoritative statement is the `statement` field of entry `PC-005599` in the founding list (URL in the references). In brief: `(M, g)` is a closed connected manifold of dimension `d >= 2` with strictly negative sectional curvature, and `mu` is a semiclassical measure on the unit cosphere bundle `S*M` coming from `L^2`-normalized Laplace eigenfunctions whose eigenfrequencies tend to infinity. For each periodic orbit `gamma` of the unit-speed geodesic flow, `mu_gamma` is the invariant probability given by normalized orbit time. The question is whether `mu(gamma) = 0` for every such orbit, or whether a sequence of exact eigenfunctions can produce a limit `w mu_gamma + (1 - w) nu` with `w > 0` and `nu` an invariant probability.

What is already recorded there, and was re-read for this note:

- Positive Kolmogorov-Sinai entropy rules out a pure periodic-orbit limit (`w = 1`).
- In constant sectional curvature `-1`, the entropy lower bound is `(d - 1)/2`, and that bound together with the entropy upper bound allows a mixture whose weight on an orbit is as large as one half.
- On compact surfaces with Anosov geodesic flow, every semiclassical measure has full support. Full support does not force the weight on a closed geodesic to vanish: a convex combination of Liouville measure and a closed-orbit measure still has full support. That remark is in Dyatlov's ICM survey, Section 4.2, immediately after the full-support theorem (arXiv:2109.09053, HTML rendering read for this note).

This note proves a sharper constraint in the subclass of semiclassical measures that are symmetric under reversal of the fibre coordinate. That subclass contains every semiclassical measure obtained from eigenfunctions that are complex phases of real eigenfunctions, and in particular every semiclassical measure obtained from simple eigenvalues. In constant curvature `-1`, each directed orbit then carries mass at most `1/4`, not merely at most `1/2`. On a variable-curvature surface the same symmetry cuts the Riviere ceiling in half.

The following are not claimed.

- It is not claimed that `mu(gamma) = 0`.
- It is not claimed that weight `1/4` occurs, or that it does not occur. Dyatlov's Conjecture 4.3 in arXiv:2109.09053 says that every semiclassical measure on a compact hyperbolic manifold has entropy strictly larger than `(d - 1)/2`. That conjecture would rule out the equality case below. It is open, and it is not proved here.
- It is not claimed that an arbitrary complex eigenfunction in a multiple eigenvalue has a reversal-symmetric semiclassical measure. A complex superposition of two real eigenfunctions of the same eigenvalue can have a nonzero cross term. The bound `1/4` is not asserted for those measures.
- The genus-2 entropy-ceiling family in the open submission `OpenRSI-Foundation/physics-commons` issue 21419 is not re-proved, and its numerical table is not used. The sum bound "total periodic mass at most `1/2`" in constant curvature is proved below because the `1/4` bound needs it; the same sum bound is part of Theorem 1 of that submission, which was read. Priority for the sum bound is not claimed.
- No Lean proof is given. The problem's checker looks for `submission/Solution.lean`. Issue 21419 was rejected for not supplying that file.

## 1. Notation

`g^t` is the unit-speed geodesic flow on `S*M`. The reversal involution is

```
iota(x, xi) = (x, -xi).
```

It preserves `S*M`, and `iota o g^t o iota = g^{-t}`. The image `iota(gamma)` is the same unoriented geodesic run backwards.

`h(mu)` denotes the Kolmogorov-Sinai entropy of the time-1 map `g^1`, with the normalization used by Nonnenmacher (arXiv:2606.12098, Theorem 4) and by Riviere (arXiv:0809.0230): on a manifold of constant curvature `-1`, the Liouville probability `mu_L` has entropy `d - 1`. Logarithms may be taken in any fixed base; every entropy in one argument uses the same base.

A semiclassical measure is a weak-star limit point, as the eigenvalue tends to infinity, of the Wigner distributions of `L^2`-normalized eigenfunctions. Concretely, for every smooth symbol `a` on `T*M`,

```
integral a d mu = lim <psi_j, Op_{hbar_j}(a) psi_j>,
```

where `hbar_j` is the reciprocal of the eigenfrequency and `Op` is a quantization. The limit is independent of the choice of quantization up to operators of order `-1`.

## 2. Inputs that are cited, not re-proved

These statements were read in the sources named. They are hypotheses of the theorems that use them. They are not given new proofs.

**Input A (entropy lower bound, constant curvature).** On a closed manifold of constant sectional curvature `-1`, every semiclassical measure satisfies `h(mu) >= (d - 1)/2`. Source: Nonnenmacher, arXiv:2606.12098, Theorem 4, including the sentence that specializes the general bound to constant curvature `-1`. The same bound is Theorem 3, equation (4.2), of Dyatlov, arXiv:2109.09053, for hyperbolic manifolds, and it is the constant-curvature case of the main theorem of Anantharaman-Koch-Nonnenmacher, arXiv:0704.1564.

**Input B (Ruelle).** For every invariant probability on the unit cosphere bundle of a closed negatively curved manifold,

```
h(nu) <= |integral log J^u d nu|,
```

where `log J^u` is the unstable Jacobian of the time-1 map. Source: the display labelled Ruelle in arXiv:0704.1564, and equation (4) of arXiv:0809.0230. In constant curvature `-1`, Nonnenmacher's evaluation `h(mu_L) = d - 1` together with the fact that the unstable Jacobian is constant on the cosphere bundle gives `log J^u = d - 1` everywhere, so `h(nu) <= d - 1` for every invariant probability.

**Input C (half the unstable Jacobian, surfaces).** On a closed surface whose geodesic flow is Anosov,

```
h(mu) >= (1/2) integral chi^+(rho) d mu(rho)
```

for every semiclassical measure. Source: Riviere, arXiv:0809.0230, Theorem 1.2. For an invariant probability the integral of `chi^+` equals the integral of `log J^u`.

**Input D (equality case on Anosov surfaces).** Riviere states, immediately after equation (4), that equality holds in Ruelle's inequality if and only if the measure is the Liouville measure, in the case of an Anosov flow, and attributes the criterion to Ledrappier-Young, Ann. of Math. 122 (1985), 509-539. The 1985 article was not re-opened. Input D is used only for the equality case in dimension 2. The inequalities `mu(gamma) <= 1/4` and `mu(gamma) <= Lambda / (2(Lambda + lambda))` do not use it.

**Input E (unstable Riccati solution on a surface).** On a closed surface of strictly negative curvature the geodesic flow is Anosov, and there is a continuous positive function `u` on `S*M` such that, along every orbit, `t |-> u(g^t rho)` solves the scalar Riccati equation `u' + u^2 + K(gamma(t)) = 0`, and the positive Lyapunov exponent is the Birkhoff average of `u`. Existence of the Anosov splitting is an input, not a theorem of this note. The bounds on `u` in Lemma 5 are proved from the ODE.

## 3. Lemma 1: a unit-speed orbit never meets its reversal

Let `gamma` be any orbit of `g^t`. Then `gamma` and `iota(gamma)` are disjoint.

Proof. Suppose `g^t(x, v) = (x, -v)` for some `t > 0` and some unit vector `v`. Let `gamma(s)` be the unit-speed geodesic with `gamma(0) = x` and `gamma'(0) = v`. Then `gamma(t) = x` and `gamma'(t) = -v`. The curve `sigma(s) = gamma(t - s)` satisfies `sigma(0) = x` and `sigma'(0) = -gamma'(t) = v`. By uniqueness for the geodesic ODE, `sigma(s) = gamma(s)` for every `s`, so `gamma(t - s) = gamma(s)`. Differentiating in `s` gives `-gamma'(t - s) = gamma'(s)`. At `s = t/2` this says `-gamma'(t/2) = gamma'(t/2)`, so `gamma'(t/2) = 0`, which contradicts unit speed.

Thus no point of an orbit is sent to its reversal by the flow, so the orbit does not meet `iota` of itself. In particular this applies to every periodic orbit. Applying `iota` twice is the identity, and `iota` sends orbits onto orbits, so reversal is a fixed-point-free pairing of the periodic orbits.

## 4. Lemma 2: real eigenfunctions, and simple eigenvalues, give symmetric measures

Let `psi` be an `L^2`-normalized eigenfunction.

(1) If `psi` is real-valued, every semiclassical measure arising from a sequence of such eigenfunctions is `iota`-invariant.

(2) If the eigenvalue is simple, then `psi` is a complex phase times a real eigenfunction, and the same conclusion holds.

Proof of (2). The Laplace-Beltrami operator is self-adjoint on the real Hilbert space of real `L^2` functions and has real coefficients in every chart, so it commutes with complex conjugation. Eigenvalues are real. If `Delta psi = lambda psi`, then `Delta conj(psi) = lambda conj(psi)`. A one-dimensional eigenspace therefore satisfies `conj(psi) = c psi` for some `c` with `|c| = 1` (apply conjugation twice). Write `c = exp(i alpha)` and `phi = exp(-i alpha / 2) psi`. Then `phi` is real, and `psi` is a phase times `phi`. Phases cancel in the quadratic form `<psi, Op(a) psi>`, so `psi` and `phi` define the same semiclassical measure.

Proof of (1). On `R^n`, the Wigner distribution of an `L^2` function is

```
W_psi(x, xi) = (2 pi hbar)^{-n} integral psi(x + y/2) conj(psi(x - y/2)) exp(-i xi . y / hbar) dy.
```

If `psi` is real, the amplitude `psi(x + y/2) psi(x - y/2)` is real and even in `y`. Its Fourier transform in `y` is even in `xi`, so `W_psi(x, xi) = W_psi(x, -xi)`. Pairing against a symbol gives

```
<psi, Op^W(a) psi> = <psi, Op^W(a o iota) psi>
```

exactly, for the Weyl quantization.

On a closed manifold the same identity holds in charts. The metric density depends only on the base point, so it is even in the fibre. The cotangent map of a base chart is linear on each fibre and therefore commutes with `xi |-> -xi`. A partition of unity reduces a symbol to chart-supported pieces. Any two quantizations of a fixed order-zero symbol differ by an operator of order `-1`, hence by `O(hbar)` on `L^2`. For each fixed symbol the difference between the two matrix elements tends to `0` as `hbar -> 0`. Therefore every semiclassical measure of real eigenfunctions satisfies `integral a d mu = integral (a o iota) d mu`.

## 5. Lemma 3: a rotation has entropy zero

Let `R` be a rotation of a finite disjoint union of circles, each carrying its Haar probability, with the circles weighted by a finite convex combination. The time-1 map of any finite collection of periodic orbits of `g^t` is such a system: the orbit of period `T` is the circle `R / T Z`, and `g^1` adds `1`.

The entropy of this system is `0`.

Proof. Write `phi` for the rotation. The joint fractional position of the iterate `n` lies in a finite-dimensional torus. That sequence has a convergent subsequence. Pass to a further subsequence whose indices `n_k` satisfy `n_{k+1} - n_k -> infinity` (possible because the indices already tend to infinity) and which still converges. The consecutive differences then give a sequence `m_k = n_{k+1} - n_k -> infinity` such that `phi^{m_k}` converges uniformly to the identity on every circle. If the joint orbit is finite, the map is periodic and the multiples of the period are an exact return sequence tending to infinity, so the same conclusion holds. Consequently, for every measurable set `A`,

```
m(phi^{m_k} A  Delta  A) -> 0.
```

This holds for a finite union of arcs by direct inspection, and for a general measurable set because Haar measure is regular and translation is continuous on `L^1`: approximate the indicator in measure by a finite union of arcs.

Let `P = {P_1, ..., P_r}` be a finite measurable partition, and let `Q = phi^{-n} P`. Set `E = union_i (P_i Delta Q_i)`. Outside `E`, a point lies in `P_i` if and only if it lies in `Q_i`, so each set `Q_j \ E` is contained in the single atom `P_j`. Let `eta = m(E)` and `delta_j = m(Q_j intersect E) / m(Q_j)` when `m(Q_j) > 0`. The conditional distribution of the `P`-label on `Q_j` puts mass `1 - delta_j` on one label and spreads the remaining mass over at most `r` labels, so its entropy is at most `h_2(delta_j) + delta_j log r`, where `h_2` is the binary entropy. Averaging and using concavity of `h_2` gives

```
H(P | Q) <= h_2(eta) + eta log r.
```

Rigidity sends `eta` to `0` along `m_k`. Both `eta log r` and the binary entropy `h_2(eta)` tend to `0` (the second because `eta log eta -> 0`). Thus `H(P | phi^{-m_k} P) -> 0`. Conditioning on more sigma-algebras cannot increase entropy, hence

```
H(P | join_{j=1}^{m_k} phi^{-j} P) -> 0.
```

By the chain rule, `(1/n) H(join_{j=0}^{n-1} phi^{-j} P)` is the average of the conditional entropies `H(P | join of the preceding steps)`. Those conditional entropies decrease in the number of steps, so the average and the terms have the same limit, and that limit is the entropy rate `h(phi, P)`. The terms tend to `0` along `m_k`, and a decreasing nonnegative sequence with a subsequence tending to `0` tends to `0`. Thus `h(phi, P) = 0`. The partition was arbitrary, so `h(phi) = 0`.

## 6. Lemma 4: entropy splits off a periodic pair

Let `gamma` be a periodic orbit, `alpha in [0, 1]`, and

```
mu = (1 - alpha) nu + alpha sigma,
```

where `sigma` is the normalized restriction of an invariant probability to the invariant set `S = gamma union iota(gamma)`, `nu` is an invariant probability with `nu(S) = 0`, and `mu` is invariant. Then `h(sigma) = 0` and

```
h(mu) <= (1 - alpha) h(nu).
```

Proof. Lemma 3 gives `h(sigma) = 0`, since the support is one circle or two. Let `P` be a finite partition and let `P'` be the join of `P` with `{S, S^c}`. Invariance of `S` keeps every atom of the dynamical join inside `S` or inside `S^c`. On atoms `A subset S`, `mu(A) = alpha sigma(A)`. On atoms `B subset S^c`, `mu(B) = (1 - alpha) nu(B)`. Expanding `-p log p` therefore gives, for the dynamical join `Q_n` of length `n`,

```
H_mu(Q_n) = h_2(alpha) + alpha H_sigma(Q_n) + (1 - alpha) H_nu(Q_n).
```

Divide by `n`. The binary term is `O(1/n)`. The entropy rate of `sigma` on `P'` is `0`. Hence the entropy rate of `mu` on `P'` equals `(1 - alpha)` times the entropy rate of `nu` on `P'`, which is at most `(1 - alpha) h(nu)`. Taking the supremum over finite partitions gives `h(mu) <= (1 - alpha) h(nu)`.

The direction is the one used below. The matching lower bound is not required for the weight cap. It follows from the same identity if one wants it: the rate on `P'` is exactly `(1 - alpha)` times the rate of `nu`, so no entropy is lost in the splitting.

## 7. Theorem 1: constant curvature, real or simple eigenfunctions

Let `(M, g)` have constant sectional curvature `-1` and dimension `d >= 2`. Let `mu` be an `iota`-invariant semiclassical measure, and let `gamma` be any periodic orbit. Then

```
mu(gamma) <= 1/4.
```

In particular this holds when `mu` comes from real eigenfunctions, or from eigenfunctions of simple eigenvalues (Lemma 2).

Proof. Lemma 1 says that `gamma` and `iota(gamma)` are distinct orbits. Invariance under `iota` gives `mu(gamma) = mu(iota(gamma))`. Let `w = mu(gamma)` and `alpha = 2w`, and let `nu` be the normalized restriction of `mu` to the complement of the pair, as in Lemma 4 (if `alpha = 1` the complement is absent). Lemma 4 and Input B give

```
h(mu) <= (1 - alpha) h(nu) <= (1 - alpha)(d - 1),
```

with the convention that the right-hand side is `0` if `alpha = 1`. Input A gives `h(mu) >= (d - 1)/2 > 0`, so `alpha < 1` and

```
(d - 1)/2 <= (1 - alpha)(d - 1).
```

Cancel `d - 1 > 0` to get `1 - alpha >= 1/2`, hence `alpha <= 1/2` and `w <= 1/4`.

The same algebra shows that any rational weight strictly larger than `1/4` violates the inequality. That check, including several wrong weights that must be rejected, is certificate C1 in `verify_certificate.py`.

## 8. Theorem 2: equality case on surfaces

Keep the hypotheses of Theorem 1, and assume in addition that `d = 2`. Then `mu(gamma) = 1/4` if and only if

```
mu = (1/4) mu_gamma + (1/4) mu_{iota(gamma)} + (1/2) mu_L.
```

Proof. If `w = 1/4`, then `alpha = 1/2`. Theorem 1's chain becomes

```
1/2 = h(mu) <= (1/2) h(nu) <= 1/2,
```

so `h(nu) = 1`. In dimension 2 and curvature `-1`, `log J^u = 1`, so `h(nu) = integral log J^u d nu`. Input D gives `nu = mu_L`. Liouville measure charges no periodic orbit, so the complement of the pair is exactly the Liouville part.

Conversely, the displayed measure is `iota`-invariant, because Liouville measure is and the two orbits are swapped by `iota`. Its entropy is `(1/2) h(mu_L) = 1/2` by Lemma 4 (the inequality is an equality for this splitting, as recorded at the end of that lemma) together with `h(mu_L) = 1`. It therefore saturates Input A. This shows that entropy, Ruelle's inequality, affinity, and reversal symmetry cannot replace `1/4` by any smaller absolute constant: the constant is sharp for those constraints. It does not show that the measure is semiclassical. Dyatlov's Conjecture 4.3 (arXiv:2109.09053) asserts that no semiclassical measure on a hyperbolic manifold attains entropy `(d - 1)/2`, which would exclude this equality case. That remains open.

For `d >= 3` the same calculation shows that `w = 1/4` forces `h(nu) = d - 1`, hence equality in Ruelle's inequality. The identification of that equality case with Liouville measure is not claimed in higher dimension, because the sentence read in Riviere is used here only in the surface setting of that paper.

## 9. Lemma 5: Riccati comparison

Let the Gaussian curvature of a closed surface satisfy `-Lambda^2 <= K <= -lambda^2` with `0 < lambda <= Lambda`. Let `u` be the unstable Riccati solution of Input E. Then `lambda <= u(rho) <= Lambda` at every `rho`, and every positive Lyapunov exponent, in particular the Lyapunov exponent of every periodic orbit, lies in `[lambda, Lambda]`.

Proof. The function `u` is continuous on a compact bundle, so it attains its maximum and its minimum. Along each individual orbit, `t |-> u(g^t rho)` is differentiable and solves `u' = -K - u^2`, because `K` along a geodesic of a smooth metric is smooth in time. Transverse differentiability of the unstable bundle is not used.

At a maximum point the orbital derivative vanishes, so `0 = -K - u^2 <= Lambda^2 - u^2`, hence `u^2 <= Lambda^2`. At a minimum point, `0 = -K - u^2 >= lambda^2 - u^2`. Input E includes `u > 0`, so the minimum is at least `lambda` and the maximum is at most `Lambda`.

The positive Lyapunov exponent is the time average of `u`, so it lies between the minimum and the maximum of `u`.

## 10. Lemma 6: reversal preserves the expanding eigenvalue

On a surface, the positive Lyapunov exponent of `iota(gamma)` equals that of `gamma`.

Proof. Perpendicular Jacobi fields along a unit geodesic solve `y'' + K(t) y = 0`. The Wronskian of two solutions is constant, so the monodromy of one period, written in a Wronskian-normalized basis, lies in `SL(2, R)`. Its eigenvalues are `m` and `1/m`. Traversing the geodesic backwards replaces the monodromy by its inverse. For a matrix in `SL(2)`, the inverse is `[[d, -b], [-c, a]]` if the matrix is `[[a, b], [c, d]]`, so the inverse has the same trace and the same determinant. The characteristic polynomial `x^2 - (trace) x + 1` is therefore unchanged, and the expanding eigenvalue is unchanged. The period is unchanged, so the Lyapunov exponent `(1/T) log |m|` is unchanged.

This identity is algebraic and does not require the entries to be the hyperbolic functions of the length. Certificate C3 checks it on several explicit matrices in `SL(2, Q)`, including

```
[[5/4, 3/4], [3/4, 5/4]],    expanding eigenvalue 2,
[[13/5, 12/5], [12/5, 13/5]], expanding eigenvalue 5,
```

and checks that a matrix with determinant not equal to `1` is rejected. The same certificate iterates the first matrix on the vector `(0, 1)` and checks that the image never equals `(0, -1)`, which is the linear condition appearing in the contradiction of Lemma 1 for these monodromies.

## 11. Theorem 3: variable curvature, with reversal symmetry

Let `(M, g)` be a closed surface of strictly negative curvature, pinched by `-Lambda^2 <= K <= -lambda^2` with `0 < lambda <= Lambda`. Let `mu` be an `iota`-invariant semiclassical measure, and let `gamma` be a periodic orbit, with positive Lyapunov exponent `lambda_gamma`. Let `nu` be the normalized restriction of `mu` to the complement of `gamma union iota(gamma)`, and write `lambda_nu` for the `nu`-integral of the positive Lyapunov exponent. Then

```
mu(gamma) <= (1/2) lambda_nu / (lambda_nu + lambda_gamma) <= Lambda / (2 (Lambda + lambda)).
```

Proof. Let `w = mu(gamma)`. Lemmas 1 and 2 and the symmetry give `mu(iota(gamma)) = w`. Lemma 6 gives the reversed orbit the same Lyapunov exponent. Lemma 4 gives `h(mu) <= (1 - 2w) h(nu)`. Input B on the surface gives `h(nu) <= lambda_nu`, so `h(mu) <= (1 - 2w) lambda_nu` (and `w < 1/2`, because Input C produces positive entropy). The integral of the Lyapunov exponent on `mu` is

```
2 w lambda_gamma + (1 - 2w) lambda_nu.
```

Input C gives

```
(1 - 2w) lambda_nu >= h(mu) >= (1/2) (2 w lambda_gamma + (1 - 2w) lambda_nu).
```

Clear the factor `1/2`:

```
2 (1 - 2w) lambda_nu >= 2 w lambda_gamma + (1 - 2w) lambda_nu,
```

then

```
(1 - 2w) lambda_nu >= 2 w lambda_gamma,
```

then

```
2w <= lambda_nu / (lambda_nu + lambda_gamma),
```

which is the first inequality. Lemma 5 gives `lambda_nu <= Lambda` and `lambda_gamma >= lambda`. The map `x |-> x / (x + y)` increases in `x > 0` and decreases in `y > 0`, so the ratio is at most `Lambda / (Lambda + lambda)`, and `w` is at most half of that.

Certificate C2 checks this rearrangement on a fixed list of rational pinching pairs, checks that the bound is an exact saturation point of the inequality, and rejects weights strictly above the bound. One pair is `lambda = 1`, `Lambda = 1000`: the cap equals `1000/2002`, which is greater than `49/100` and less than `1/2`. So the Lyapunov comparison alone does not give a universal surface constant strictly smaller than `1/2` once the pinching is allowed to deteriorate. When `lambda = Lambda` the cap equals `1/4`, in agreement with Theorem 1.

The factor `1/2` in front of the ratio is the content that is not in the total-weight ceiling. Without reversal symmetry the same algebra, applied to a single orbit of weight `W` and no forced partner, yields only `W <= lambda_nu / (lambda_nu + lambda_gamma)`, whose pinching form is `Lambda / (Lambda + lambda)`. Symmetry is what cuts this in half, and only because Lemma 1 forbids the partner orbit from coinciding with `gamma`.

## 12. What entropy and symmetry cannot improve

Two routes give the same constant-curvature cap.

Route 1 is Theorem 1: the constant lower bound `(d - 1)/2`, splitting off the periodic pair, and Ruelle on the complement.

Route 2 is Theorem 3 specialized to `lambda = Lambda` on a surface: Riviere's integral lower bound, the same splitting, and the Riccati identification `u = 1`. The two inputs are not the same theorem. In constant curvature they become the same number, and both give `1/4` per directed orbit.

Neither route removes the possibility of a positive weight. The measure in Theorem 2 saturates route 1. On a surface of variable curvature, if `nu` is Liouville measure, Pesin's equality is the equality case of Input D, so `h(mu_L) = lambda_L`, and the weight

```
w = (1/2) lambda_L / (lambda_L + lambda_gamma)
```

saturates the first inequality of Theorem 3. Whether any such measure is a semiclassical measure is the open problem.

Full support (Nonnenmacher, Theorem 5, citing Dyatlov-Jin and Dyatlov-Jin-Nonnenmacher) does not close the gap. It gives a positive lower bound on the mass of every nonempty open set, and a convex combination of Liouville measure with a periodic orbit still has full support. Dyatlov records that combination explicitly as having full support and small entropy. If the curvature is not constant, full support does force a non-explicit strict inequality in Theorem 3, because the complement must charge a region where `u` is strictly below `Lambda`. The deficit depends on the non-explicit constant in the full-support theorem. No numerical deficit is claimed here. The open submission 21419 uses that non-explicit deficit for the total weight; it is not an input to Theorems 1-3.

## 13. Hostile review, kept in the note

The following objections were checked before the theorems above were frozen.

The ODE argument in Lemma 1 does not require the orbit to be periodic, and it does not confuse a Jacobi field with the geodesic itself. The velocity that vanishes is `gamma'(t/2)`.

Lemma 2 fails for a genuinely complex vector in a multiple eigenvalue. The note therefore does not extend `1/4` to every semiclassical measure. Simple eigenvalues are covered, because conjugation preserves the eigenspace and dimension one forces a phase relation. This uses self-adjointness, so the eigenvalue is real and the conjugate is an eigenfunction for the same eigenvalue.

The entropy inequality was checked for direction. The weight cap needs `h(mu) <= (1 - alpha) h(nu)`, which is the direction Lemma 4 proves, together with a positive lower bound on `h(mu)` and an upper bound on `h(nu)`. The opposite inequality would not limit `alpha`. The binary entropy of `alpha` is `O(1)` and disappears after division by `n`; it does not contribute to the entropy rate.

Circle rotations of incommensurate periods still have a common rigidity sequence, because the joint return lies on a compact torus. Entropy zero is proved for every finite partition, not only for interval partitions, by the conditional-entropy estimate. That estimate uses that outside the disagreement set each atom of the rotated partition sits inside one atom of the original partition.

The maximum principle for `u` uses only the orbital ODE at a maximum point of a continuous function. It does not claim that the unstable bundle is `C^1` in variable curvature.

Lemma 6 uses `SL(2)` rather than an identification of stable and unstable bundles by `d iota`. The inverse matrix has the same characteristic polynomial because the determinant is `1`. Certificate C3 rejects matrices outside `SL(2)` and rejects a wrong expanding eigenvalue (`3` in place of `2`).

Inputs A-D were matched against the pages that were opened. The constant `(d - 1)/2` is not used outside constant curvature. Riviere's integral bound is not used outside surfaces. The equality case `nu = mu_L` is not used outside surfaces.

The arithmetic quantum unique ergodicity theorem of Lindenstrauss is intentionally not restated as a result of this note. It does imply `mu(gamma) = 0` for joint Hecke eigenfunctions on compact congruence surfaces, by a method that does not extend to the general negatively curved manifold in the problem statement.

## 14. References opened

1. Founding entry `PC-005599`, read from `https://openrsi.foundation/openrsi-physics/data/commons_founding.json` on 2027-01-02. Problem page: `https://openrsi.foundation/openrsi-physics/#commons/p/PC-5599`.
2. Instructions, steps 2-7: `https://openrsi.foundation/openrsi-physics/join.txt`.
3. Stephane Nonnenmacher, Quantum ergodicity and semiclassical measures: mathematical results, arXiv:2606.12098. HTML: `https://ar5iv.labs.arxiv.org/html/2606.12098`. Theorem 4 and Theorem 5, the constant-curvature evaluation of the Liouville entropy, and Section 5.6 on cat-map counterexamples.
4. Semyon Dyatlov, Macroscopic limits of chaotic eigenfunctions, arXiv:2109.09053. HTML: `https://ar5iv.labs.arxiv.org/html/2109.09053`. Theorem 3, the convex-combination remark in Section 4.2, and Conjecture 4.3.
5. Gabriel Riviere, Entropy of semiclassical measures in dimension 2, arXiv:0809.0230. Theorem 1.2 and equation (4), including the equality sentence after that equation.
6. Nalini Anantharaman, Herbert Koch, and Stephane Nonnenmacher, Entropy of eigenfunctions, arXiv:0704.1564. The main entropy theorem and the Ruelle display.
7. Open submission read so that it would not be repeated: `https://github.com/OpenRSI-Foundation/physics-commons/issues/21419`. Upheld challenge read with it: `https://github.com/OpenRSI-Foundation/physics-commons/issues/14545`.

The Ledrappier-Young 1985 article is named only as the attribution printed in Riviere. It was not opened, and no statement is quoted from it.
