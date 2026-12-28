# PC-91264 RESULTS (Partial progress)

Problem: Issue #11308. Is $E_N=T_N-P_N=C+bN^{-\alpha}+o(N^{-\alpha})$ for the square array of evaporating drops ($a=1/4$)?

## Proved (unconditional, every $N\ge1$, every $0<a<1/2$; only the classical well-posedness the problem presupposes is assumed)

1. **Exact lifetime identity (Thm 1).** $Q_i=R_i(1-\Phi_i)$ with $\Phi_i=\sum_{k\ne i}u_k(X_i)\in[0,1)$, where $u_k$ is the single-layer potential of the flux density on $\partial B_k$. Hence $\tau_i=a^2/2+\int_0^{\tau_i}\Phi_i\,dt$ exactly.
2. **Ordering (Lemma R, Thm 2).** Moving-plane comparison plus Nagumo invariance show that $R_i(t)$ is nonincreasing in $|i_1|$ and in $|i_2|$. So the center has the largest radius, dies last, and $T_N=\tau_0$.
3. **Exact multipole representation and outward-dipole theorem (Thm 3).**
   $E_N=\sum_{k\ne0}\int_0^{\tau_k}(-p_k\cdot k/|k|^3+\rho_k)\,dt$, with $|\rho_k|\le Q_kR_k^2/(|k|^2(|k|-R_k))$ and **$p_k\cdot k\ge0$ always**. Every dipole contribution to $E_N$ is nonpositive.
4. **$N$-uniform bounds (Cor. 4).** $E_N\le\frac{a^5}{3}\sum_{I_N\setminus0}|k|^{-2}(|k|-a)^{-1}<\frac{a^5}{3}S(a)$. For $a=1/4$: $S(1/4)<10971/1000$ and **$E_N<0.0035668779<1/280$ for all $N$**. The lower bound is $E_N\ge-\frac{a^4}{3}\sum_{I_N\setminus0}|k|^{-2}-\frac{a^5}{3}S(a)$.
5. **One-sided far-field localization (Thm 5).** $\sum_{k\in I_N\setminus I_M}D_k\le\frac{a^5}{3}\tau(M)$ uniformly in $N$, with $M\tau(M)\le8$ for $M\ge10$ ($a=1/4$). Distant drops can raise $E_N$ by at most $8a^5/(3M)$. Any slower far-field effect comes only through the nonpositive dipole channel.

## Certificates

`verify_certificate.py` (stdlib only; exact Fraction and outward-rounded dyadic integers): 5115 positive exact checks plus 8/8 adversarial negative controls rejected (5123 total), about 0.4 s. It prints VERDICT: PASS and exits 0; under -O it exits 2.
- $\sum_{0<|k|_\infty\le200}|k|^{-2}(|k|-\tfrac14)^{-1}\in[10.9258490993,\,10.9258490994]$; tail $\le0.0315993673$.
- $U(1/4)=(a^5/3)S\le0.0035668778$.

## Open

- The exponent $\alpha$ and coefficient $b$, i.e. whether a pure power law holds at all. A heuristic conductor-patch analysis (proof.md Section 6, **not claimed**) suggests that outward dipoles at the moving edge give a negative correction of order $N^{-5/6}$. A proof would need the discrete moving-edge cell problem and the square-patch collapse.
- Matching the proposer's sharp bracket $-C(1/4)\in(3.77,3.99)\times10^{-5}$ with quantitative finite-$N$ bounds.
