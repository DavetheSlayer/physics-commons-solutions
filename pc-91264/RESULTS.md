# PC-91264 RESULTS (Partial progress)

Problem: Issue #11308. Is $E_N=T_N-P_N=C+bN^{-\alpha}+o(N^{-\alpha})$ for the square array of evaporating drops ($a=1/4$)?

Revision 2 (2026-12-29): attribution added and Theorem 5 narrowed; see REVISIONS.md.

## Relation to earlier work

This builds on Xinglang Zhang and Zhiqing Cui, [proof.md at commit 3453a170](https://github.com/DelicateNorman/evaporating-square-array/blob/3453a170fff1059dce13318b0ad7ec034bf768f0/proof.md), linked from Issue #11308 (ZC). Theorem 1 overlaps the mean-value identities in ZC Sections 3 and 6. The reflection ordering and the center dying last repeat ZC Section 4. The exact sum for $E_N$ from the central potential repeats ZC Section 5. The outward dipole moments repeat ZC Section 6. Boundedness of $E_N$ was shown in ZC Section 10. ZC Section 2 states the stronger result that $E_N\to C(a)<0$ (ZC Sections 22 and 26); this package does not prove or claim that limit.

Added here, relative to ZC: the explicit remainder bound, the explicit upper bound valid for every $N$, the explicit lower bound for each fixed $N$, and the explicit upper bound on the outer center terms. ZC Sections 27–29 give explicit bounds for the limiting constant instead.

## Results under (H), every $N\ge1$, every $0<a<1/2$

1. **Exact lifetime identity (Thm 1; cf. ZC Sections 3 and 6).** $Q_i=R_i(1-\Phi_i)$ with $\Phi_i=\sum_{k\ne i}u_k(X_i)\in[0,1)$, where $u_k$ is the single-layer potential of the flux density on $\partial B_k$. Hence $\tau_i=a^2/2+\int_0^{\tau_i}\Phi_i\,dt$ exactly.
2. **Ordering (Lemma R, Thm 2; Zhang and Cui, ZC Section 4).** Moving-plane comparison plus Nagumo invariance show that $R_i(t)$ is nonincreasing in $|i_1|$ and in $|i_2|$. So the center has the largest radius, dies last, and $T_N=\tau_0$.
3. **Exact multipole representation and outward dipoles (Thm 3; Zhang and Cui, ZC Sections 5 and 6, with an explicit remainder added here).**
   $E_N=\sum_{k\ne0}\int_0^{\tau_k}(-p_k\cdot k/|k|^3+\rho_k)\,dt$, with $|\rho_k|\le Q_kR_k^2/(|k|^2(|k|-R_k))$ and **$p_k\cdot k\ge0$ always**. Every dipole contribution to $E_N$ is nonpositive.
4. **Explicit bounds (Cor. 4).** $E_N\le\frac{a^5}{3}\sum_{I_N\setminus0}|k|^{-2}(|k|-a)^{-1}<\frac{a^5}{3}S(a)$. For $a=1/4$: $S(1/4)<10971/1000$ and **$E_N<0.0035668779<1/280$ for all $N$**. The lower bound is $E_N\ge-\frac{a^4}{3}\sum_{I_N\setminus0}|k|^{-2}-\frac{a^5}{3}S(a)$. This lower bound depends on $N$ and tends to $-\infty$; the uniform boundedness of $E_N$ from below is credited to Zhang and Cui (ZC Section 10).
5. **Upper bound on the outer center terms (Thm 5).** For $1\le M<N$, $\sum_{k\in I_N\setminus I_M}D_k^{(N)}\le\frac{a^5}{3}\tau(M)$ uniformly in $N$, with $M\tau(M)\le8$ for $M\ge10$ ($a=1/4$). Thus this sum, computed in the larger array $I_N$, is at most $8a^5/(3M)$.
   This is not a bound on $E_N-E_M$, because
   $$E_N-E_M=\sum_{k\in I_M\setminus\{0\}}\Big(D_k^{(N)}-D_k^{(M)}\Big)+\sum_{k\in I_N\setminus I_M}D_k^{(N)},$$
   and the outer drops change the inner terms. The earlier claims that adding distant drops raises $E_N$ by at most this amount, and that all slowly decaying effects of distant drops enter through the nonpositive dipole channel, are withdrawn.

## Certificates

`verify_certificate.py` (stdlib only; exact Fraction and outward-rounded dyadic integers): 5325 positive exact checks plus 19/19 adversarial negative controls rejected (5344 total). It prints VERDICT: PASS and exits 0; under -O it exits 2. Some checks in Block D use formal algebraic data, not a simulation.
- $\sum_{0<|k|_\infty\le200}|k|^{-2}(|k|-\tfrac14)^{-1}\in[10.9258490993,\,10.9258490994]$; tail $\le0.0315993673$.
- $U(1/4)=(a^5/3)S\le0.0035668778$.

## Open

- A bound on $E_N-E_M$ that controls the change of the inner center terms and tends to zero as $M$ grows.
- The exponent $\alpha$ and coefficient $b$, i.e. whether a pure power law holds at all. A heuristic conductor-patch analysis (proof.md Section 6, **not claimed**) suggests that outward dipoles at the moving edge give a negative correction of order $N^{-5/6}$. A proof would need the discrete moving-edge cell problem and the square-patch collapse.
- Matching the proposer's sharp bracket $-C(1/4)\in(3.77,3.99)\times10^{-5}$ with quantitative finite-$N$ bounds.
