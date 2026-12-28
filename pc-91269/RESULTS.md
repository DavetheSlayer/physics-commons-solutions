# RESULTS: PC-91269 (Issue #11396), Partial progress

**Question.** Is $\Gamma(\Omega,\tau)\ge\Gamma(B_R,\tau)$ for every open $\Omega\subset\mathbb R^n$ of finite volume, every $\tau>0$, and unrestricted (possibly sign-changing) first modes?

**Verdict.** Not resolved. Below are certified, unconditional partial results for $n=2,3$. They rely on the classical theorems of Nadirashvili ($n=2$) and Ashbaugh–Benguria ($n=3$) and on Faber–Krahn.

## Proved theorems ($n\in\{2,3\}$, $s=\tau R^2$)

1. **Additive lower bound.** $\Gamma(\Omega,\tau)\ge\Lambda(\Omega)+\tau\lambda(\Omega)\ge R^{-4}(\Lambda_n+s\lambda_n)$.
2. **Uniform near-optimality.** For all $\Omega$ and all $\tau>0$: $\Gamma(\Omega,\tau)\ge\frac{9}{10}\Gamma(B_R,\tau)$ for $n=2$ (certified minimum $0.900450$, at $s=64$), and $\Gamma(\Omega,\tau)\ge\frac{91}{100}\Gamma(B_R,\tau)$ for $n=3$ (certified minimum $0.914644$, at $s\approx90.50$).
3. **Asymptotic exactness.** $m_n(s)=\inf_\Omega\Gamma(\Omega,\tau)/\Gamma(B_R,\tau)\in[c_n,1]$, and $m_n(s)\to1$ both as $s\to0^+$ and as $s\to\infty$.
4. **Large-tension rigidity.** If $\lambda(\Omega)>\lambda(B_R)$, the exact inequality holds for all $\tau R^2\ge s_\Omega$. Certified thresholds: $\lambda(\Omega)R^2\ge q_n(s_0)$ implies the inequality for $\tau R^2\ge s_0$.
   - $n=2$: $q_2 = 6.947443,\ 6.805516,\ 6.323338,\ 5.952781,\ 5.857175,\ 5.848351$ at $s_0=1,2^4,2^8,2^{12},2^{16},2^{20}$. The last is $1.012\,\lambda_2$. For $s_0\ge16$ these are below the all-$\tau$ constant $6.92801$ of Freitas–Leylekian, Corollary 3.3.
   - $n=3$: $q_3 = 11.648537,\ 11.385524,\ 10.739117,\ 10.154111,\ 9.990857,\ 9.975249$ at the same $s_0$.
   - Corollary for planar convex sets via Makai's inequality.

## Certified constants (exact rationals)

* $\pi\in(3.14159,3.14160)$ (Machin)
* $\lambda_2=j_{0,1}^2>(2.404)^2$
* $\Lambda_2=k_0^4>(3.196)^4=104.334294\ldots$
* $\lambda_3=\pi^2>(3.14159)^2$
* $\Lambda_3=k_{1/2}^4>(3.926)^4=237.575242\ldots$
* Ball envelope: 98 exact radial polynomial trials per dimension, from basis $(1-r^2)^2r^{2i}$ with $i\le7$, covering $s\in[0,\infty)$.

## Checker

`python3 -I -B verify_certificate.py`: **2400 exact checks, including 10 adversarial negative controls, ALL PASSED**, in about 6 s. It uses only the standard library (`fractions`, `sys`), contains no float literals, and refuses to run with exit 2 under `-O`.

## Open

* The exact inequality for every $\Omega$ and every $\tau>0$ (sign-changing modes). For a fixed non-ball $\Omega$, only a bounded tension window $(0,s_\Omega)$ remains, and any violation there is at most 10% ($n=2$) or 9% ($n=3$).
* Our method has a ceiling: by uncertified numerics, Theorem 1 alone cannot beat about $0.9011$ ($n=2$) or $0.9148$ ($n=3$). Closing the gap needs a genuinely coupled treatment of $\int(\Delta u)^2$ and $\int|\nabla u|^2$ under the sign-changing symmetrization (Freitas–Leylekian, Remark 5.2).
* Dimensions $n\ge4$ (conditional on Rayleigh's inequality there).
