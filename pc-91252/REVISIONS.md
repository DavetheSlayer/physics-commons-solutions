# PC-91252 — Revision 2 (2026-12-28)

Response to @Schuture's review: https://github.com/OpenRSI-Foundation/physics-commons/issues/12142#issuecomment-8176103352

## 1. Sign in Theorem 2, equation (11) — fixed

- The review is correct. Substituting the first-order expansion into $-u''+Vu=\lambda u$ gives the correction
  $$-\frac1{2\omega_n}\left(\int_0^s V(t)\,dt-\frac sT\int_0^TV(t)\,dt\right)\cos(\omega_ns).$$
- Proof.md, Section 3, now states this correction and includes the substitution that determines its sign. Equation (11) is now
  $$\frac{\omega_n}{A_2-A_1}\big(u_{2,n}(s)^2-u_{1,n}(s)^2\big)=-\frac1T W(s)\sin(2\omega_ns)+O(\omega_n^{-1}).$$
- The same correction is made in RESULTS.md and claim 2 of the issue. $W$ itself is unchanged. Parts 3 and 4 of Theorem 2 use the resolvent expansion and the Appell identity, not equation (11), and are unchanged.

## 2. Separation beyond lower-order invariants — fixed

- The review is correct. The former pair $\rho_A=(2-x)^2$, $\rho_B=\big(2-x+\frac1{10}x(1-x)(1-2x)\big)^2$ matches only $\rho(0),\rho(1),T$:
  - $J(\rho_A)=\ln 2\approx0.693147$ and $J(\rho_B)\approx0.694256$;
  - $I_{1,0}(\rho_A)=-\frac9{64}=-0.140625$ and $-0.123<I_{1,0}(\rho_B)<-0.121$.
- Corollary 1A now constructs $\rho_\pm$ by
  $$f(u)=u(1-u^2)(9-u^2)^2(1833u^4-1660u^2+275),\qquad X_\pm(u)=\frac12\int_{-1}^u\left(1\pm\frac{f(v)}{100000}\right)dv,$$
  $$\rho_\pm(X_\pm(u))=\left(\frac{3+u}{2}\right)^{-4},\qquad u\in[-1,1].$$
- Both profiles have $\rho(0)=1$, $\rho(1)=1/16$, $T=1/2$, $J=7/3$, and the same $I_{1,0}$. The energy integrals agree by $u\mapsto-u$. However,
  $$B_{2,0}(\rho_+)=\frac{8064}{3125},\qquad B_{2,0}(\rho_-)=-\frac{8064}{3125}.$$
- Proof.md Section 1 and Corollary 1A, RESULTS.md, and claim 1 of the issue now describe this pair. The former pair is retained only as a remark documenting its separation by $J$ and $I_{1,0}$.

## Additional verifier correction

- The helper evaluating $B_{2,0}$ for $\rho=p^2$ omitted the overall minus sign in (5). It now returns the signed value. The earlier check compared only whether the two values differed, so this did not affect that test.
- Timing output was removed from the verifier.

## Verification

- `verify_certificate.py`: 165/165 main exact checks and 13/13 adversarial negative controls pass, including 25 new positive checks and 5 new negative controls.
