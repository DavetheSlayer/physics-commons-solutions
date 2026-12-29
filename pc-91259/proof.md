# Partial Progress on PC-91259: Exact Symmetrized Variational Structure, Universal High-Mode Truncation, Sharp $L^1$ Wall-Slip Bound, Explicit Uniform Ceilings, and 2-Mode Dividing-Streamline Geometry

## 1. Problem Setup and Notation

Let $\Omega := \{x \in \mathbb{R}^3 : r = |x| > 1\}$ be the exterior of the unit sphere, with spherical coordinates $(r, \theta, \phi)$, $\mu = \cos\theta \in [-1, 1]$, $w = 1 - \mu^2$, $\lambda_n = n(n+1)$, and Legendre polynomials $P_n$ normalized by $P_n(1) = 1$.

An **admissible slip profile** is a finitely supported real sequence $B = (B_n)_{n \in 2\mathbb{N}}$ on even integers $n \ge 2$ satisfying the normalized mechanical power constraint
$$
\sum_{n \ge 2\text{ even}} b_n^2 \le 1, \qquad b_n := \frac{B_n}{\sqrt{\lambda_n}}.
$$
The associated axisymmetric, equatorially mirror-symmetric, swirl-free decaying Stokes velocity field $u = (u_r, u_\theta, 0)$ in $\Omega$ is
$$
u_r(r, \mu) = \sum_{n \ge 2\text{ even}} B_n (r^{-n-2} - r^{-n}) P_n(\mu),
\qquad
u_\theta(r, \mu) = \sqrt{w} \sum_{n \ge 2\text{ even}} \frac{B_n P_n'(\mu)}{\lambda_n} \big[n r^{-n-2} - (n-2) r^{-n}\big],
$$
with Stokes streamfunction
$$
\psi(r, \mu) = -(r^2 - 1) w \sum_{n \ge 2\text{ even}} \frac{B_n}{\lambda_n} r^{-n} P_n'(\mu),
\qquad
u_r = -\frac{\psi_\mu}{r^2},
\qquad
u_\theta = -\frac{\psi_r}{r\sqrt{w}}.
$$
At the wall $r = 1$, $u_r(1, \mu) = 0$ and $u_\theta(1, \mu) = \sqrt{w}\,F(\mu)$ where
$$
F(\mu) := \sum_{n \ge 2\text{ even}} \frac{2 B_n}{\lambda_n} P_n'(\mu),
\qquad
\zeta(\mu) := w F(\mu) = -\psi_r(1, \mu).
$$
For Péclet budget $P > 0$, let $T = T_{P,B}$ be the unique decaying solution of
$$
\Delta T = P u \cdot \nabla T \quad \text{in } \Omega,
\qquad
T|_{r=1} = 1,
\qquad
T(x) \to 0 \quad (|x| \to \infty),
$$
with normalized heat flux
$$
J(P, B) := -\frac{1}{2} \int_{-1}^1 T_r(1, \mu)\,d\mu = \frac{1}{4\pi} \int_\Omega |\nabla T|^2\,dV,
\qquad
M(P) := \sup_B J(P, B).
$$
The target comparison constants are
$$
K^2 := \sum_{n=2,4,\ldots} \frac{4\lambda_n P_n(0)^2}{(\lambda_n - 2)^2},
\qquad
C_* := \frac{2\sqrt{K}}{\sqrt{\pi}},
\qquad
C_{2,4} := \frac{2}{\sqrt{\pi}} \left(\frac{59}{144}\right)^{1/4}.
$$

### Scope of Results

Revision 2 (2026-12-28) repairs the choice of $\epsilon$ in Theorem 3(4) and restates Theorem 4(2)-(3) as properties of an unproven boundary-layer model; see REVISIONS.md. This document presents four theorems and one pure-rational numerical certification for PC-91259, building on the pinned baseline analysis of Xinglang Zhang and Zhiqing Cui:
1. **Theorem 1** (PDE theorem): Exact symmetrized variational principle for $4\pi J(P, B)$, exact $L^2(\Omega)$ orthogonality of the Stokes modes with $\|u_n\|_{L^2(\Omega)}^2 = \frac{16\pi}{(2n-3)(2n+1)} b_n^2$, universal $L^2$-Lipschitz stability of $\sqrt{J(P, B)}$, and a universal high-mode truncation bound proving that modes $n > N(P)$ with $N(P)/P^{3/4} \to \infty$ contribute uniformly $o(\sqrt{P})$ to $M(P)$.
2. **Theorem 2** (Harmonic analysis / PDE theorem): Exact $\mathbb{R}^5$ exterior harmonic representation of $-\psi/(r^2(r^2-1)w)$ (ruling out interior closed eddies for all one-way slips, including non-strict ones), exact positivity of the even-mode wall-slip Gram kernel $\mathcal{K}(\mu, \nu) > 0$ on $(0, 1)^2$ via the $\mathbb{R}^5$ zonal Poisson kernel, and the sharp all-mode $L^1$ wall-slip bound $\int_0^1 |\zeta(\mu)|\,d\mu \le K$ (strictly $< K$ whenever $\zeta$ changes sign).
3. **Theorem 3** (PDE theorem): Exact spherical Laplacian formula for $\psi_n$, certified far-field majorants on $r \ge 2$, an explicit far-field bound $J(P, B) \le \frac{57}{10} P^{1/3} + \frac{4}{3\sqrt{3}} P |B_2|$ for all $P \ge 2$, and an explicit uniform ceiling $\limsup_{P\to\infty} M(P)/\sqrt{P} \le 2\sqrt{910} < 60.34 < 61$. The adaptive cutoff construction and the existence of a uniform $\sqrt{P}$ ceiling are due to the baseline analysis; Theorem 3(3)-(4) make the constants explicit.
4. **Theorem 4** (Exact geometry and properties of an unproven boundary-layer model): Exact closed-form rational formulas in $s = r_{\max} > 1$ for the 2-mode $(B_2, B_4)$ dividing-streamline integrals $A_{\mathrm{open}}, A_{\mathrm{eddy}}, A_{\mathrm{div}}$ on both polar-eddy and equatorial-eddy branches. For the formal 3-layer Prandtl-Batchelor boundary-layer model, certified global interval bounds give $\sup_{s \ge 1} C_{\mathrm{var}}^{\mathrm{pol}}(s) < 0.8945 < C_{2,4}$ and $\sup_{s \ge 1} C_{\mathrm{var}}^{\mathrm{eq}}(s) < 0.7020 < C_{2,4}$. In the alternative formal model with $\widehat{T}|_{\Gamma_{\mathrm{div}}} = 1$, the coefficient $\frac{2}{\sqrt{\pi}}\sqrt{A_{\mathrm{open}} + A_{\mathrm{div}}}$ tends to $\frac{2}{\sqrt{\pi}}\sqrt{13\sqrt{5}/28} > 1.149 > C_*$ as $B_2 \to 0^+$. Parts (2) and (3) are not derived from the exterior PDE and give no bound on the flux $J$.
5. **Proposition 5** (Exact certification): Pure-rational brackets $0.91453891 < C_* < 0.91453892$ and $0.90277066 < C_{2,4} < 0.90277067$ with zero floating-point arithmetic.

**What remains open:** The full sharp all-mode upper bound $\limsup_{P\to\infty} M(P)/\sqrt{P} \le C_*$ (in particular, controlling modes $n \lesssim P^{3/4}$ with arbitrary sign reversals and rigorously passing from the exterior PDE to the closed-eddy boundary-layer functional for reversing profiles) remains open.

---

## 2. Theorem 1: Exact Symmetrized Variational Principle, Exact $L^2$ Orthogonality, and Universal High-Mode Truncation

### Theorem 1
Let $P > 0$ and let $B$ be any admissible slip profile with Stokes velocity field $u$.

1. **(Exact symmetrized variational principle)** Let $\dot{H}^1(\Omega) := \{v \in L^6(\Omega) : \nabla v \in L^2(\Omega)\}$. Then
   $$
   4\pi J(P, B) = \min \left\{ \int_\Omega \big(|\nabla\tilde\theta|^2 + |q|^2\big)\,dV : \tilde\theta \in \dot{H}^1(\Omega),\; \tilde\theta|_{r=1} = 1,\; q \in L^2(\Omega; \mathbb{R}^3),\; \nabla \cdot q = P u \cdot \nabla\tilde\theta \right\},
   $$
   where $\nabla \cdot q = P u \cdot \nabla\tilde\theta$ holds weakly in $\Omega$ (i.e., $\int_\Omega q \cdot \nabla\phi\,dV = -\int_\Omega (P u \cdot \nabla\tilde\theta)\phi\,dV$ for all $\phi \in C_c^\infty(\Omega)$). The unique minimizer is $\theta = \frac{T + T^*}{2} \in [0, 1]$ and $q = \nabla\eta$ with $\eta = \frac{T - T^*}{2} \in \dot{H}_0^1(\Omega)$, where $T^*$ is the unique decaying solution of $\Delta T^* = -P u \cdot \nabla T^*$ with $T^*|_{r=1} = 1$.

2. **(Exact $L^2$ mode orthogonality)** The individual Stokes mode fields $u_n$ (for even $n \ge 2$) are mutually orthogonal in $L^2(\Omega; \mathbb{R}^3)$, and
   $$
   \|u\|_{L^2(\Omega)}^2 = \sum_{n \ge 2\text{ even}} \frac{16\pi}{(2n-3)(2n+1)} \frac{B_n^2}{\lambda_n} \le \frac{16\pi}{5}.
   $$

3. **(Universal $L^2$-Lipschitz stability)** For any two admissible profiles $B, \tilde{B}$ with velocities $u, \tilde{u}$ and any $P > 0$,
   $$
   \left|\sqrt{J(P, B)} - \sqrt{J(P, \tilde{B})}\right| \le \frac{P}{2\sqrt{\pi}} \|u - \tilde{u}\|_{L^2(\Omega)}.
   $$

4. **(Universal high-mode truncation)** For every even $N \ge 2$, every $P > 0$, and every admissible $B$, let $B_{\le N}$ denote the truncation $(B_n)_{2 \le n \le N}$. Then
   $$
   \left|\sqrt{J(P, B)} - \sqrt{J(P, B_{\le N})}\right|
   \le \frac{2P}{\sqrt{(2N+1)(2N+5)}} \left(\sum_{n > N\text{ even}} \frac{B_n^2}{\lambda_n}\right)^{1/2}
   \le \frac{2P}{\sqrt{(2N+1)(2N+5)}}.
   $$
   In particular, for any cutoff sequence $N(P)$ satisfying $N(P) / P^{3/4} \to \infty$,
   $$
   \lim_{P\to\infty} \sup_B \frac{|J(P, B) - J(P, B_{\le N(P)})|}{\sqrt{P}} = 0.
   $$

### Proof of Theorem 1

**Part 1.** For fixed admissible $B$ (finite support) and $P > 0$, $u$ is smooth on $\overline{\Omega}$ with $|u| = O(r^{-2})$ as $r \to \infty$. Both $T$ (for $u$) and $T^*$ (for $-u$) exist uniquely, satisfy $0 \le T, T^* \le 1$ by the maximum principle, and obey $T, T^* = O(r^{-3/4})$ and $\nabla T, \nabla T^* = O(r^{-7/4})$ as $r \to \infty$ (by comparison with $C r^{-3/4}$ and scaled elliptic interior estimates, as established in the problem's baseline analysis). Hence $T, T^* \in \dot{H}^1(\Omega)$ with trace $1$ on $r = 1$.

Set $\theta = \frac{T + T^*}{2}$ and $\eta = \frac{T - T^*}{2}$. Then $\theta|_{r=1} = 1$, $0 \le \theta \le 1$, $\eta|_{r=1} = 0$, and adding/subtracting the PDEs $\Delta T = P u \cdot \nabla T$ and $\Delta T^* = -P u \cdot \nabla T^*$ yields
$$
-\Delta\theta + P u \cdot \nabla\eta = 0, \qquad -\Delta\eta + P u \cdot \nabla\theta = 0 \qquad \text{in } \Omega.
$$
In particular, $q_0 := \nabla\eta \in L^2(\Omega; \mathbb{R}^3)$ satisfies $\nabla \cdot q_0 = \Delta\eta = P u \cdot \nabla\theta$. Testing $-\Delta\theta + P u \cdot \nabla\eta = 0$ with $\theta$ and $-\Delta\eta + P u \cdot \nabla\theta = 0$ with $\eta$ (the boundary terms at infinity vanish by the $O(r^{-3/4})$ and $O(r^{-7/4})$ decay, and $u \cdot n = 0$ on $r = 1$ with $\nabla \cdot u = 0$):
$$
\int_\Omega |\nabla\theta|^2\,dV + P \int_\Omega (u \cdot \nabla\eta)\theta\,dV = -\int_{r=1} \theta_r\,dS = \frac{1}{2}(4\pi J(P, B) + 4\pi J(P, -B)) = 4\pi J(P, B),
$$
where $J(P, -B) = J(P, B)$ by testing $\Delta T = P u \cdot \nabla T$ with $T^*$ and $\Delta T^* = -P u \cdot \nabla T^*$ with $T$. Meanwhile,
$$
\int_\Omega |\nabla\eta|^2\,dV + P \int_\Omega (u \cdot \nabla\theta)\eta\,dV = 0
\implies
P \int_\Omega (u \cdot \nabla\eta)\theta\,dV = -P \int_\Omega (u \cdot \nabla\theta)\eta\,dV = \int_\Omega |\nabla\eta|^2\,dV.
$$
Therefore,
$$
4\pi J(P, B) = \int_\Omega \big(|\nabla\theta|^2 + |\nabla\eta|^2\big)\,dV.
$$
Now let $(\tilde\theta, q)$ be any admissible pair, and write $\tilde\theta = \theta + \phi$ with $\phi \in \dot{H}_0^1(\Omega)$ and $q = \nabla\eta + \sigma$ with $\sigma \in L^2(\Omega; \mathbb{R}^3)$ satisfying $\nabla \cdot \sigma = P u \cdot \nabla\phi$ weakly. Expanding the quadratic functional:
$$
\int_\Omega \big(|\nabla\tilde\theta|^2 + |q|^2\big)\,dV
= 4\pi J(P, B) + \int_\Omega \big(|\nabla\phi|^2 + |\sigma|^2\big)\,dV
  + 2\int_\Omega \nabla\theta \cdot \nabla\phi\,dV
  + 2\int_\Omega \nabla\eta \cdot \sigma\,dV.
$$
By density of $C_c^\infty(\Omega)$ in $\dot{H}_0^1(\Omega)$ (since $u \in L^2(\Omega) \cap L^\infty(\Omega)$ and $\nabla\theta, \nabla\eta \in L^2(\Omega)$), integration by parts gives
$$
\int_\Omega \nabla\theta \cdot \nabla\phi\,dV
= -\int_\Omega (\Delta\theta)\phi\,dV
= -\int_\Omega (P u \cdot \nabla\eta)\phi\,dV
= \int_\Omega (P u \cdot \nabla\phi)\eta\,dV,
$$
while the weak divergence identity $\nabla \cdot \sigma = P u \cdot \nabla\phi$ tested against $\eta \in \dot{H}_0^1(\Omega)$ gives
$$
\int_\Omega \nabla\eta \cdot \sigma\,dV = -\int_\Omega (P u \cdot \nabla\phi)\eta\,dV.
$$
The two cross terms cancel identically, yielding
$$
\int_\Omega \big(|\nabla\tilde\theta|^2 + |q|^2\big)\,dV = 4\pi J(P, B) + \int_\Omega \big(|\nabla\phi|^2 + |\sigma|^2\big)\,dV \ge 4\pi J(P, B),
$$
with equality if and only if $\phi = 0$ and $\sigma = 0$.

**Part 2.** Since $u = (u_r, u_\theta, 0)$ is axisymmetric, $dV = 2\pi r^2\,dr\,d\mu$, and the angular functions $\{P_n(\mu)\}$ and $\{\sqrt{w} P_n'(\mu)\}$ are each mutually orthogonal on $L^2([-1, 1])$:
$$
\int_{-1}^1 P_n(\mu) P_m(\mu)\,d\mu = \frac{2}{2n+1}\delta_{nm},
\qquad
\int_{-1}^1 w P_n'(\mu) P_m'(\mu)\,d\mu = \frac{2\lambda_n}{2n+1}\delta_{nm}.
$$
Hence the mode fields $u_n$ are mutually orthogonal in $L^2(\Omega; \mathbb{R}^3)$. For each even $n \ge 2$, the radial integrals are elementary:
$$
I_r(n) := \int_1^\infty (r^{-n-2} - r^{-n})^2 r^2\,dr
= \frac{1}{2n+1} - \frac{2}{2n-1} + \frac{1}{2n-3}
= \frac{8}{(2n-3)(2n-1)(2n+1)},
$$
$$
I_\theta(n) := \int_1^\infty (n r^{-n-2} - (n-2) r^{-n})^2 r^2\,dr
= \frac{n^2}{2n+1} - \frac{2n(n-2)}{2n-1} + \frac{(n-2)^2}{2n-3}
= \frac{4(2n^2 - 2n - 1)}{(2n-3)(2n-1)(2n+1)}.
$$
Substituting $B_n^2 = \lambda_n b_n^2$ and combining:
$$
\|u_n\|_{L^2(\Omega)}^2
= 2\pi b_n^2 \cdot \frac{2}{2n+1} \big(\lambda_n I_r(n) + I_\theta(n)\big).
$$
The numerator of $\lambda_n I_r(n) + I_\theta(n)$ simplifies identically:
$$
8 n(n+1) + 4(2n^2 - 2n - 1) = 4(4n^2 - 1) = 4(2n-1)(2n+1).
$$
The factor $(2n-1)(2n+1)$ cancels completely, leaving
$$
\|u_n\|_{L^2(\Omega)}^2 = \frac{16\pi}{(2n-3)(2n+1)} b_n^2.
$$
Summing over even $n \ge 2$ and using $(2n-3)(2n+1) \ge 5$ (attained at $n = 2$) with $\sum b_n^2 \le 1$ gives $\|u\|_{L^2(\Omega)}^2 \le 16\pi/5$.

**Part 3.** Let $(\theta_1, q_1)$ be the exact minimizer for $u_1 = u(B)$ from Part 1, so $0 \le \theta_1 \le 1$ and $\nabla \cdot q_1 = P u_1 \cdot \nabla\theta_1$. Define $q_2 := q_1 + P \theta_1 (u_2 - u_1) \in L^2(\Omega; \mathbb{R}^3)$, where $u_2 = u(\tilde{B})$. Since $\nabla \cdot (u_2 - u_1) = 0$ in $\Omega$, for every $\phi \in C_c^\infty(\Omega)$,
$$
\int_\Omega q_2 \cdot \nabla\phi\,dV
= -\int_\Omega (P u_1 \cdot \nabla\theta_1)\phi\,dV - P \int_\Omega ((u_2 - u_1) \cdot \nabla\theta_1)\phi\,dV
= -\int_\Omega (P u_2 \cdot \nabla\theta_1)\phi\,dV.
$$
Thus $(\theta_1, q_2)$ is admissible for $u_2$. By Part 1 and Minkowski's inequality on $L^2(\Omega; \mathbb{R}^3) \times L^2(\Omega; \mathbb{R}^3)$:
$$
\sqrt{4\pi J(P, \tilde{B})}
\le \left(\int_\Omega |\nabla\theta_1|^2\,dV + \int_\Omega |q_1 + P\theta_1(u_2 - u_1)|^2\,dV\right)^{1/2}
\le \sqrt{4\pi J(P, B)} + P \|\theta_1 (u_2 - u_1)\|_{L^2(\Omega)}.
$$
Using $0 \le \theta_1 \le 1$ and dividing by $2\sqrt{\pi}$ yields $\sqrt{J(P, \tilde{B})} - \sqrt{J(P, B)} \le \frac{P}{2\sqrt{\pi}} \|u_2 - u_1\|_{L^2(\Omega)}$. Swapping $B$ and $\tilde{B}$ completes Part 3.

**Part 4.** Apply Part 3 with $\tilde{B} = B_{\le N}$. By Part 2, since the smallest omitted even mode is $n = N + 2$ where $(2n-3)(2n+1) = (2N+1)(2N+5)$,
$$
\|u - u_{\le N}\|_{L^2(\Omega)}^2
= \sum_{n > N\text{ even}} \frac{16\pi}{(2n-3)(2n+1)} b_n^2
\le \frac{16\pi}{(2N+1)(2N+5)} \sum_{n > N\text{ even}} b_n^2.
$$
Dividing $\sqrt{16\pi} = 4\sqrt{\pi}$ by $2\sqrt{\pi}$ gives the factor $2$. Finally, since $J(P, B) \le C P^{1/2}$ uniformly for large $P$ (Theorem 3), $\sqrt{J(P, B)} + \sqrt{J(P, B_{\le N})} \le 2\sqrt{C} P^{1/4}$, so
$$
\frac{|J(P, B) - J(P, B_{\le N})|}{\sqrt{P}}
\le 2\sqrt{C} P^{-1/4} \cdot \frac{2P}{\sqrt{(2N+1)(2N+5)}}
\le \frac{2\sqrt{C} P^{3/4}}{N} \to 0
$$
whenever $N(P) / P^{3/4} \to \infty$. $\square$

---

## 3. Theorem 2: $\mathbb{R}^5$ Zonal Harmonic Sign-Preservation and Sharp $L^1$ Wall-Slip Bound

### Theorem 2
1. **($\mathbb{R}^5$ exterior harmonicity and sign-preservation)** For any admissible profile $B$, the function
   $$
   H_5(r, \mu) := \frac{-\psi(r, \mu)}{r^2(r^2 - 1)(1 - \mu^2)} = \sum_{n \ge 2\text{ even}} \frac{B_n}{\lambda_n} r^{-n-2} P_n'(\mu)
   $$
   is harmonic on the exterior domain $\{x \in \mathbb{R}^5 : |x| > 1\}$ (with $r = |x|$ and $\mu = x_5 / |x|$) and odd in $x_5$. Consequently, if $F(\mu) \ge 0$ on $[0, 1]$ and $B \not\equiv 0$, then $\psi(r, \mu) < 0$ everywhere in $\{r > 1, 0 < \mu < 1\}$; in particular, no one-way slip (even a non-strict one with interior zeros) can produce an interior closed recirculation eddy.

2. **(Strict positivity of the wall-slip Gram kernel)** For all $\mu, \nu \in (0, 1)$, the even-mode wall-slip Gram kernel
   $$
   \mathcal{K}(\mu, \nu) := \sum_{n \ge 2\text{ even}} \frac{4}{\lambda_n} (1 - \mu^2)(1 - \nu^2) P_n'(\mu) P_n'(\nu)
   $$
   admits the exact integral representation
   $$
   \mathcal{K}(\mu, \nu) = 6(1 - \mu^2)(1 - \nu^2) \int_0^1 s^2 \, P_{\mathbb{R}^5}^{\mathrm{odd}}(s^2; \mu, \nu)\,ds > 0,
   $$
   where $P_{\mathbb{R}^5}^{\mathrm{odd}}(t; \mu, \nu) = \frac{1}{2}\big(P_{\mathbb{R}^5}(t; \mu, \nu) - P_{\mathbb{R}^5}(t; \mu, -\nu)\big)$ is the odd part of the zonal Poisson kernel of the unit ball $B^5 \subset \mathbb{R}^5$:
   $$
   P_{\mathbb{R}^5}(t; \mu, \nu) := \frac{2}{\pi} \int_{-1}^1 \sqrt{1 - u^2}\, \frac{1 - t^2}{\big(1 - 2t(\mu\nu + \sqrt{1-\mu^2}\sqrt{1-\nu^2}\,u) + t^2\big)^{5/2}}\,du.
   $$

3. **(Sharp all-mode $L^1$ wall-slip bound)** For every admissible profile $B$ (allowing arbitrary sign changes and arbitrary finite even support),
   $$
   \int_0^1 |\zeta(\mu)|\,d\mu \le K,
   $$
   with strict inequality whenever $\zeta$ changes sign on $(0, 1)$, and $\sup_B \int_0^1 |\zeta(\mu)|\,d\mu = K$.

### Proof of Theorem 2

**Part 1.** Differentiating the Legendre equation $((1-\mu^2) P_n')' + \lambda_n P_n = 0$ with respect to $\mu$ yields
$$
(1 - \mu^2) P_n'''(\mu) - 4\mu P_n''(\mu) + (\lambda_n - 2) P_n'(\mu) = 0.
$$
In $\mathbb{R}^5$, the Laplacian on a zonal function $f(r, \mu)$ (where $\mu = x_5/r$) is
$$
\Delta_{\mathbb{R}^5} f = f_{rr} + \frac{4}{r} f_r + \frac{1}{r^2}\big((1 - \mu^2) f_{\mu\mu} - 4\mu f_\mu\big).
$$
For $f(r, \mu) = r^{-n-2} P_n'(\mu)$, the radial operator gives $[(n+2)(n+3) - 4(n+2)] r^{-n-4} = (n+2)(n-1) r^{-n-4} = (\lambda_n - 2) r^{-n-4}$. Hence $\Delta_{\mathbb{R}^5}(r^{-n-2} P_n'(\mu)) = 0$ for every $n \ge 1$, so $H_5$ is harmonic in $\{|x| > 1\} \subset \mathbb{R}^5$. Because $P_n'(\mu)$ is odd for even $n$, $H_5 = 0$ on the hyperplane $x_5 = 0$ ($\mu = 0$). On $|x| = 1$ with $x_5 > 0$, $H_5(1, \mu) = \frac{1}{2} F(\mu) \ge 0$, and $H_5(x) \to 0$ as $|x| \to \infty$. By the strong maximum principle on the half-exterior $\{x \in \mathbb{R}^5 : |x| > 1,\; x_5 > 0\}$, if $B \not\equiv 0$ then $H_5 > 0$ strictly everywhere there, so $\psi(r, \mu) = -r^2(r^2-1)(1-\mu^2) H_5(r, \mu) < 0$ for all $r > 1$ and $\mu \in (0, 1)$.

**Part 2.** On the unit sphere $S^4 \subset \mathbb{R}^5$, the zonal Gegenbauer polynomials $C_k^{3/2}(\mu)$ coincide with $P_{k+1}'(\mu)$, with $C_k^{3/2}(1) = \binom{k+2}{2} = \frac{(k+1)(k+2)}{2} = \frac{\lambda_{k+1}}{2}$. The Poisson kernel of the unit ball $B^5 \subset \mathbb{R}^5$, averaged over the $S^3$ azimuthal sphere (where the projection $u \in [-1, 1]$ has normalized density $\frac{2}{\pi}\sqrt{1-u^2}\,du$), has the standard zonal spherical harmonic expansion (converging uniformly on compact subsets of $t \in [0, 1)$):
$$
P_{\mathbb{R}^5}(t; \mu, \nu)
= \sum_{k=0}^\infty \frac{2k + 3}{3} \frac{C_k^{3/2}(\mu) C_k^{3/2}(\nu)}{C_k^{3/2}(1)} t^k
= \sum_{n=1}^\infty \frac{2(2n+1)}{3\lambda_n} P_n'(\mu) P_n'(\nu)\, t^{n-1}.
$$
Taking the odd part in $\nu$ retains precisely the even indices $n \ge 2$:
$$
P_{\mathbb{R}^5}^{\mathrm{odd}}(t; \mu, \nu)
= \sum_{n \ge 2\text{ even}} \frac{2(2n+1)}{3\lambda_n} P_n'(\mu) P_n'(\nu)\, t^{n-1}.
$$
For $\mu, \nu \in (0, 1)$ and $t \in (0, 1)$, let $a = \mu\nu > 0$ and $b(u) = \sqrt{1-\mu^2}\sqrt{1-\nu^2}\,u$. Because $z \mapsto (1 - 2tz + t^2)^{-5/2}$ is strictly increasing on $[-1, 1]$ and $a + b(u) > -a + b(u)$ for every $u \in (-1, 1)$, we have
$$
\frac{1}{(1 - 2t(a + b(u)) + t^2)^{5/2}} > \frac{1}{(1 - 2t(-a + b(u)) + t^2)^{5/2}}
\qquad \forall\, u \in (-1, 1).
$$
Integrating against $\frac{1}{\pi}\sqrt{1-u^2}(1-t^2)\,du > 0$ yields $P_{\mathbb{R}^5}^{\mathrm{odd}}(t; \mu, \nu) > 0$ for all $t \in (0, 1)$ and $\mu, \nu \in (0, 1)$.

Substituting $t = s^2$ and integrating against $6(1-\mu^2)(1-\nu^2) s^2\,ds$ on $(0, 1)$, using $\int_0^1 s^{2n}\,ds = \frac{1}{2n+1}$:
$$
6(1 - \mu^2)(1 - \nu^2) \int_0^1 s^2 \, P_{\mathbb{R}^5}^{\mathrm{odd}}(s^2; \mu, \nu)\,ds
= 6(1 - \mu^2)(1 - \nu^2) \sum_{n \ge 2\text{ even}} \frac{2(2n+1)}{3\lambda_n} \cdot \frac{1}{2n+1} P_n'(\mu) P_n'(\nu)
= \mathcal{K}(\mu, \nu) > 0.
$$

**Part 3.** Let $B$ be any admissible profile and set $\sigma(\mu) := \operatorname{sgn}(\zeta(\mu)) \in \{-1, +1\}$ on $(0, 1)$. Then
$$
\int_0^1 |\zeta(\mu)|\,d\mu
= \int_0^1 \sigma(\mu) \zeta(\mu)\,d\mu
= \sum_{n \ge 2\text{ even}} b_n \left( \frac{2}{\sqrt{\lambda_n}} \int_0^1 \sigma(\mu) (1-\mu^2) P_n'(\mu)\,d\mu \right).
$$
By Cauchy-Schwarz and $\sum b_n^2 \le 1$,
$$
\left(\int_0^1 |\zeta(\mu)|\,d\mu\right)^2
\le \sum_{n \ge 2\text{ even}} \frac{4}{\lambda_n} \left(\int_0^1 \sigma(\mu)(1-\mu^2) P_n'(\mu)\,d\mu\right)^2
= \int_0^1 \int_0^1 \sigma(\mu) \sigma(\nu) \mathcal{K}(\mu, \nu)\,d\mu\,d\nu.
$$
Because $\mathcal{K}(\mu, \nu) > 0$ everywhere on $(0, 1)^2$ and $|\sigma(\mu)\sigma(\nu)| = 1$,
$$
\int_0^1 \int_0^1 \sigma(\mu)\sigma(\nu) \mathcal{K}(\mu, \nu)\,d\mu\,d\nu
\le \int_0^1 \int_0^1 \mathcal{K}(\mu, \nu)\,d\mu\,d\nu
= \sum_{n \ge 2\text{ even}} \frac{4}{\lambda_n} \left(\int_0^1 (1-\mu^2) P_n'(\mu)\,d\mu\right)^2
= K^2,
$$
where the final equality uses $\int_0^1 (1-\mu^2) P_n'(\mu)\,d\mu = -\frac{\lambda_n}{\lambda_n - 2} P_n(0)$ (verified by two integrations by parts). If $\zeta$ changes sign on $(0, 1)$, then $E_+ := \{\mu \in (0, 1) : \zeta(\mu) > 0\}$ and $E_- := \{\mu \in (0, 1) : \zeta(\mu) < 0\}$ both have positive measure, so $\sigma(\mu)\sigma(\nu) = -1$ on $(E_+ \times E_-) \cup (E_- \times E_+)$, giving a strict drop of $2\iint_{E_+ \times E_-} \mathcal{K}(\mu, \nu)\,d\mu\,d\nu > 0$ and hence $\int_0^1 |\zeta(\mu)|\,d\mu < K$. Finally, the damped positive approximants of the baseline analysis achieve $\int_0^1 \zeta(\mu)\,d\mu \uparrow K$, so $\sup_B \int_0^1 |\zeta(\mu)|\,d\mu = K$. $\square$

---

## 4. Theorem 3: Exact Laplacian Identity, Explicit Far-Field Bound, and Explicit Uniform $\sqrt{P}$ Ceiling

### Theorem 3
1. **(Exact spherical Laplacian of $\psi_n$)** For every even $n \ge 2$, the $n$-th mode streamfunction $\psi_n(r, \mu) = -(r^2 - 1) w \frac{B_n}{\lambda_n} r^{-n} P_n'(\mu)$ satisfies
   $$
   \Delta \psi_n = \frac{B_n}{\lambda_n} \Big[ \big(6(n-1) r^{-n} - 2n r^{-n-2}\big) w P_n'(\mu) - 2\lambda_n (r^{-n} - r^{-n-2}) \mu P_n(\mu) \Big].
   $$

2. **(Certified far-field majorants)** Splitting $\psi = \psi_2 + \psi_{\mathrm{hi}}$ (where $\psi_{\mathrm{hi}} = \sum_{n \ge 4\text{ even}} \psi_n$), every admissible profile $B$ satisfies on $r \ge 2$:
   $$
   |\psi_{\mathrm{hi}}| \le \frac{103}{100} r^{-2},
   \qquad
   |\partial_\mu \psi_{\mathrm{hi}}| \le \frac{24}{5} r^{-2},
   \qquad
   |\partial_r \psi_{\mathrm{hi}}| \le \frac{23}{10} r^{-3},
   \qquad
   |\Delta \psi_{\mathrm{hi}}| \le 30 r^{-4}.
   $$

3. **(Explicit far-field $P^{1/3}$ bound)** For every $P \ge 2$ and every admissible profile $B$,
   $$
   J(P, B) \le \frac{57}{10} P^{1/3} + \frac{4}{3\sqrt{3}} P |B_2|.
   $$
   In particular, whenever $B_2 = 0$, $J(P, B) \le \frac{57}{10} P^{1/3}$ for all $P \ge 2$.

4. **(Explicit uniform $\sqrt{P}$ ceiling)** Uniformly over all admissible profiles $B$,
   $$
   \limsup_{P \to \infty} \frac{M(P)}{\sqrt{P}} \le 2\sqrt{910} < 60.34 < 61.
   $$

### Proof of Theorem 3

**Part 1.** Write $f_n(r) = r^{2-n} - r^{-n}$. Then
$$
\left(\partial_{rr} + \frac{2}{r}\partial_r\right) f_n(r) = (n-2)(n-3) r^{-n} - n(n-1) r^{-n-2}.
$$
For the angular Laplacian, using $(w P_n')' = -\lambda_n P_n$ and $(w P_n')'' = -\lambda_n P_n'$:
$$
\partial_\mu\big(w \partial_\mu (w P_n')\big) = w (w P_n')'' - 2\mu (w P_n')' = -\lambda_n w P_n' + 2\lambda_n \mu P_n.
$$
Multiplying by $-\frac{B_n}{\lambda_n}$ and combining radial and angular terms gives the coefficients of $w P_n'$: at $r^{-n}$, $-[(n-2)(n-3) - n(n+1)] = 6(n-1)$; at $r^{-n-2}$, $-[-n(n-1) + n(n+1)] = -2n$; and of $\mu P_n$, $-2\lambda_n (r^{-n} - r^{-n-2})$. This establishes Part 1.

**Part 2.** Using $|P_n(\mu)| \le 1$, the exact Legendre identity $w P_n'(\mu) = \frac{\lambda_n}{2n+1}(P_{n-1}(\mu) - P_{n+1}(\mu))$ (so $|w P_n'| \le \frac{2\lambda_n}{2n+1}$), and $|\partial_\mu(w P_n')| = \lambda_n |P_n| \le \lambda_n$, together with $|f_n(r)| \le r^{2-n}$, $|f_n'(r)| = |(n-2)r^{1-n} - n r^{-1-n}| \le (n-2) r^{1-n}$ (for $n \ge 4, r \ge 2$), and $0 < 6(n-1) - 2n r^{-2} \le 6(n-1)$, Cauchy-Schwarz with $\sum_{n \ge 4} b_n^2 \le 1$ and $r^{4-n} \le 2^{4-n}$ on $r \ge 2$ yields:
- $|\psi_{\mathrm{hi}}| \le c_0 r^{-2}$ with $c_0^2 = \sum_{j \ge 2} \frac{4\lambda_{2j}}{(4j+1)^2} 16^{2-j} < (103/100)^2$,
- $|\partial_\mu \psi_{\mathrm{hi}}| \le c_\mu r^{-2}$ with $c_\mu^2 = \sum_{j \ge 2} \lambda_{2j} 16^{2-j} < (24/5)^2$,
- $|\partial_r \psi_{\mathrm{hi}}| \le c_r r^{-3}$ with $c_r^2 = \sum_{j \ge 2} (2j-2)^2 \frac{4\lambda_{2j}}{(4j+1)^2} 16^{2-j} < (23/10)^2$,
- $|\Delta \psi_{\mathrm{hi}}| \le c_{\mathrm{lap}} r^{-4}$ with $c_{\mathrm{lap}}^2 = \sum_{j \ge 2} \left(\frac{16(2j) - 10}{4j+1}\right)^2 \lambda_{2j} 16^{2-j} < 30^2$.

Each series is certified with an exact geometric tail bound in verify_certificate.py.

**Part 3.** Recall the baseline energy comparison $4\pi J \le \int |\nabla\Phi|^2\,dV + 2P \int |u \cdot \nabla\Phi|\,dV$ for any compactly supported Lipschitz $\Phi$ with $\Phi|_{r=1} = 1$. Taking $\Phi = g_R(r)$ (equal to $1$ on $[1, R]$, linear on $[R, 2R]$, and $0$ on $[2R, \infty)$) with $R \ge 2$:
$$
\frac{1}{4\pi} \int |\nabla g_R|^2\,dV = \frac{1}{R^2} \int_R^{2R} r^2\,dr = \frac{7}{3} R.
$$
For the advection term, using $|u_r| = |\psi_\mu|/r^2$, $\int_{-1}^1 |\psi_{2,\mu}|\,d\mu = |B_2|(1 - r^{-2}) \int_0^1 |1 - 3\mu^2|\,d\mu \le \frac{4}{3\sqrt{3}} |B_2|$, and $|\psi_{\mathrm{hi},\mu}| \le \frac{24}{5} r^{-2}$:
$$
\frac{2P}{4\pi} \int |u \cdot \nabla g_R|\,dV
= \frac{P}{R} \int_R^{2R} \int_{-1}^1 |\psi_\mu|\,d\mu\,dr
\le P \left(\frac{4}{3\sqrt{3}} |B_2| + \frac{24}{5 R^2}\right),
$$
since $\frac{1}{R}\int_R^{2R} 2 r^{-2}\,dr = \frac{1}{R^2}$. Choosing $R = (144 P / 35)^{1/3}$ (which satisfies $R > 2$ for all $P \ge 2$ since $288 > 280$) minimizes $\frac{7}{3} R + \frac{24}{5} P R^{-2}$ at $\left(\frac{882}{5} P\right)^{1/3} < \frac{57}{10} P^{1/3}$.

**Part 4.** We quantify the adaptive cutoff construction $\Phi = g_R(r)(1 - |\psi|/\delta)_+$ of the baseline analysis with explicit constants.
- **Inner shell $1 < r < 2$:** By the Stokes dissipation identity $\int_\Omega |\nabla u|^2\,dV + \int_{r=1} |u|^2\,dS = 16\pi \sum b_n^2 \le 16\pi$ and Theorem 1(2) ($\|u\|_{L^2(\Omega)}^2 \le 16\pi/5$), using $\Delta\psi = 2 u_z + s(\partial_s u_z - \partial_z u_s)$ with $s = r\sqrt{w}$, $|\partial_s u_z - \partial_z u_s| \le \sqrt{2}|\nabla u|$, $\operatorname{Vol}(1 < r < 2) = \frac{28\pi}{3}$, and $\int_{1 < r < 2} r^2 w\,dV = \frac{248\pi}{15}$, Cauchy-Schwarz yields
  $$
  \int_{1 < r < 2} |\Delta\psi|\,dV \le 4\pi \left(\sqrt{\frac{112}{15}} + \sqrt{\frac{496}{15}}\right) < 4\pi \cdot \frac{17}{2}.
  $$
- **Outer shell $2 < r < 2R$:** By Part 1 for $n = 2$, $\Delta\psi_2 = B_2 [r^{-2}(4\mu - 6\mu^3) + r^{-4}(5\mu^3 - 3\mu)]$. Exact integration gives $\int_0^1 |4\mu - 6\mu^3|\,d\mu = \frac{5}{6}$ and $\int_0^1 |5\mu^3 - 3\mu|\,d\mu = \frac{13}{20}$, so for $R \ge 2$,
  $$
  \int_{2 < r < 2R} |\Delta\psi_2|\,dV \le 4\pi |B_2|\left(\frac{5}{6}(2R - 2) + \frac{13}{20}\cdot\frac{1}{2}\right) \le 4\pi \cdot \frac{5}{3} |B_2| R.
  $$
  By Part 2, $\int_{2 < r < 2R} |\Delta\psi_{\mathrm{hi}}|\,dV \le 4\pi \cdot 30 \int_2^{2R} r^{-2}\,dr \le 4\pi \cdot 15$.
- **Gradient on $R < r < 2R$:** On $r \ge 2$, $|\nabla\psi_2| \le \frac{3}{4} |B_2| r^{-1}$ and $|\nabla\psi_{\mathrm{hi}}| \le \sqrt{(23/10)^2 + (24/5)^2}\, r^{-3} \le \frac{54}{10} r^{-3}$, so
  $$
  \frac{2}{R} \int_{R < r < 2R} |\nabla\psi|\,dV \le 4\pi \left(\frac{9}{4} |B_2| R + \frac{54}{5} \frac{\ln 2}{R}\right) \le 4\pi \left(\frac{9}{4} |B_2| R + 4\right).
  $$
- **Streamline energy $I := \int_{|\psi| < \delta} g_R^2 |\nabla\psi|^2\,dV$:** Integrating $\Delta\psi$ against $g_R^2 \max(-\delta, \min(\delta, \psi))$ gives
  $$
  I \le 4\pi \delta \left(\frac{55}{2} + \frac{47}{12} |B_2| R\right).
  $$
- **Adaptive cutoff $R := 6 / \sqrt{\max(\delta, |B_2|)}$:** Since $|B_2| \le \sqrt{6}$, for $\delta < 1$ we have $R \ge 6 / 6^{1/4} > 2$ and $|B_2| R \le 6 \cdot 6^{1/4}$, so $I \le 4\pi \delta \cdot 65$. On $r \ge R$, when $|B_2| > \delta$, $r^{-2} \le |B_2|/36$, so $|\psi_{\mathrm{hi},\mu}| \le \frac{2}{15}|B_2| < \frac{33}{128}|B_2|$ guarantees strict monotonicity of $\psi(r, \cdot)$ on $[0, 1/4]$ and $[3/4, 1]$, while on $[1/4, 3/4]$ we have $|\psi| \ge (\frac{45}{512} - \frac{103}{3600})|B_2| > \frac{1}{17}|B_2|$. Checking all three cases ($|B_2| \le \delta$; $|B_2| > 17\delta$; $\delta < |B_2| \le 17\delta$) gives $\int_{\{\mu \in [0, 1] : |\psi| \le \delta\}} |\psi_\mu|\,d\mu \le 7\delta$ for all $r \in [R, 2R]$. Hence
  $$
  \frac{2P}{4\pi} \int |u \cdot \nabla\Phi|\,dV \le 14 P \delta.
  $$
- **Optimization:** Let $\Phi = g_R (1 - |\psi|/\delta)_+$. Away from a null set, $\nabla\Phi = X + Y$ with $X = -\operatorname{sgn}(\psi)\, g_R \nabla\psi / \delta$ on $\{|\psi| < \delta\}$ (and $X = 0$ elsewhere) and $Y = (1 - |\psi|/\delta)_+ \nabla g_R$. For every $\epsilon > 0$,
  $$
  (1 + \epsilon)|X|^2 + (1 + \epsilon^{-1})|Y|^2 - |X + Y|^2 \ge \epsilon |X|^2 - 2|X||Y| + \epsilon^{-1}|Y|^2 = \left(\sqrt{\epsilon}\,|X| - \epsilon^{-1/2}|Y|\right)^2 \ge 0.
  $$
  Integrating and using $|Y| \le |\nabla g_R|$ gives the weighted estimate. Also $R = 6/\sqrt{\max(\delta, |B_2|)} \le 6/\sqrt{\delta}$, and $\frac{1}{4\pi}\int |\nabla g_R|^2\,dV = \frac{7}{3}R$, so for $P > 65/14$ (ensuring $\delta < 1$),
  $$
  J(P, B) \le (1 + \epsilon)\frac{65}{\delta} + 14 P \delta + (1 + \epsilon^{-1})\frac{7}{3}\frac{6}{\sqrt{\delta}}.
  $$
  With $\delta = \sqrt{65/(14P)}$, the individual terms are
  $$
  \frac{65}{\delta} = 14 P \delta = \sqrt{910}\,\sqrt{P},
  \qquad
  \frac{7}{3}\frac{6}{\sqrt{\delta}} = 14 \left(\frac{14}{65}\right)^{1/4} P^{1/4}.
  $$
  The earlier choice $\epsilon = P^{-1/4}$ made the last term $\Theta(\sqrt{P})$: that estimate, divided by $\sqrt{P}$, tends to $2\sqrt{910} + 14(14/65)^{1/4}$, which lies between $69.86$ and $69.88$, and therefore did not prove the claimed ceiling.

  Now choose $\epsilon = P^{-1/8}$. Then every admissible $B$ satisfies
  $$
  \begin{aligned}
  J(P, B)
  &\le (1 + P^{-1/8}) \frac{65}{\delta} + 14 P \delta + (1 + P^{1/8}) \frac{7}{3} \frac{6}{\sqrt{\delta}} \\
  &= 2\sqrt{910}\,\sqrt{P}
  + \left[\sqrt{910} + 14\left(\frac{14}{65}\right)^{1/4}\right] P^{3/8}
  + 14\left(\frac{14}{65}\right)^{1/4} P^{1/4} \\
  &= 2\sqrt{910}\,\sqrt{P} + O(P^{3/8}),
  \end{aligned}
  $$
  with the implied constant independent of $B$. Taking the supremum over $B$, dividing by $\sqrt{P}$, and letting $P \to \infty$ gives the limit superior at most $2\sqrt{910}$. Since $60.33^2 < 4 \cdot 910 = 3640 < 60.34^2$, this is less than $60.34 < 61$. The normalized remainder is positive and decreasing in $P$; exact evaluation at $P = 64^8$ in verify_certificate.py shows that it is below $61 - 2\sqrt{910}$ there, so the same estimate also gives $M(P) < 61\sqrt{P}$ for every $P \ge 64^8$. This threshold is a coarse sufficient one. $\square$

---

## 5. Theorem 4: Exact 2-Mode Dividing-Streamline Geometry and Properties of an Unproven Boundary-Layer Model

Consider the 2-mode family $B = (B_2, B_4)$ with $B_2^2/6 + B_4^2/20 = 1$ and $B_2 > 0$ (by adjoint symmetry $B \mapsto -B$, $B_2 < 0$ is identical; $B_2 = 0$ has $J \le \frac{57}{10} P^{1/3}$ by Theorem 3). Here
$$
\psi(r, \mu) = -(r^2 - 1)(1 - \mu^2)\mu \left[ \frac{B_2}{2} r^{-2} + \frac{B_4}{8} r^{-4}(7\mu^2 - 3) \right].
$$
The slip is a one-way conveyor ($\zeta \ge 0$ on $[0, 1]$) if and only if $-B_2 \le B_4 \le \frac{4}{3} B_2$, with maximum conveyor coefficient $C_{2,4} = \frac{2}{\sqrt{\pi}} (59/144)^{1/4}$ at $B_4/B_2 = -5/9$. Outside this range, $\psi$ has a single closed recirculation eddy $D = \{\psi > 0\}$ in the northern hemisphere, bounded by a wall segment $\Gamma_{\mathrm{eddy}} \subset \{r = 1\}$ and an interior dividing streamline $\Gamma_{\mathrm{div}} = \{\psi = 0, r > 1\}$:
- **Polar-eddy branch** ($B_4 < -B_2$): set $K_r := -B_4 / (4 B_2) > 1/4$ and $s := \sqrt{4 K_r} > 1$. Then $\Gamma_{\mathrm{div}}$ is given by $r^2 = K_r(7\mu^2 - 3)$ for $\mu \in [\mu_*, 1]$, where $\mu_*^2 = (3 + 1/K_r)/7$, reaching $r_{\max} = s$ at the pole $\mu = 1$, and $B_2 = \sqrt{60 / (10 + 3 s^4)}$.
- **Equatorial-eddy branch** ($B_4 > \frac{4}{3} B_2$): set $K_r := B_4 / (4 B_2) > 1/3$ and $s := \sqrt{3 K_r} > 1$. Then $\Gamma_{\mathrm{div}}$ is given by $r^2 = K_r(3 - 7\mu^2)$ for $\mu \in [0, \mu_*]$, where $\mu_*^2 = (3 - 1/K_r)/7$, reaching $r_{\max} = s$ at the equator $\mu = 0$, and $B_2 = \sqrt{90 / (15 + 8 s^4)}$.

Define the three streamline-coordinate integrals
$$
A_{\mathrm{open}} := \int_{\Gamma_{\mathrm{open}}} \zeta(\mu)\,d\mu,
\qquad
A_{\mathrm{eddy}} := \int_{\Gamma_{\mathrm{eddy}}} (-\zeta(\mu))\,d\mu,
\qquad
A_{\mathrm{div}} := \int_{\Gamma_{\mathrm{div}}} r\sqrt{w}\,|\nabla\psi|\,ds,
$$
and define the formal 3-layer Prandtl-Batchelor boundary-layer model functional (obtained by minimizing, over a model parameter $c \in [0, 1]$ representing a constant eddy core temperature, the expression $(1-c)^2 \frac{2}{\sqrt{\pi}}\sqrt{A_{\mathrm{eddy}}} + c^2 \frac{1}{\sqrt{\pi}}\sqrt{A_{\mathrm{div}}}$, and adding the open-wall model term $\frac{2}{\sqrt{\pi}}\sqrt{A_{\mathrm{open}}}$):
$$
C_{\mathrm{var}}(B_2, B_4) := \frac{2}{\sqrt{\pi}} \left( \sqrt{A_{\mathrm{open}}} + \frac{\sqrt{A_{\mathrm{eddy}}}\sqrt{A_{\mathrm{div}}}}{2\sqrt{A_{\mathrm{eddy}}} + \sqrt{A_{\mathrm{div}}}} \right).
$$

Define also the formal $\widehat{T} = 1$ model coefficient
$$
C_{\mathrm{T1}}(s) := \frac{2}{\sqrt{\pi}}\sqrt{A_{\mathrm{open}}(s) + A_{\mathrm{div}}(s)}.
$$
**Status of the model.** Both $C_{\mathrm{var}}$ and $C_{\mathrm{T1}}$ are functionals of the geometric integrals. We have not shown that either is a limit, an upper bound, or a lower bound of the normalized flux $J(P, B)/\sqrt{P}$ of the exterior PDE. The statement of the formal model assumes a constant eddy core temperature and separate boundary-layer contributions with prescribed inlet data; these assumptions have not been justified for $T$. The baseline derivation of limiting fluxes is only for fixed strict one-way profiles. Only Part 1 below concerns the geometry of the streamfunction directly; Parts 2 and 3 are exact statements about the two model functionals.

### Theorem 4
1. **(Exact closed-form dividing-streamline integrals)** On the polar-eddy branch ($s > 1$):
   $$
   \frac{A_{\mathrm{open}}}{B_2} = \frac{(3s^2 + 4)^2 (9s^2 - 2)}{1176\, s^4},
   \qquad
   \frac{A_{\mathrm{eddy}}}{B_2} = \frac{4(s - 1)^3 (s + 1)^3}{147\, s^4},
   \qquad
   \frac{A_{\mathrm{div}}}{B_2} = \frac{8(s - 1)^3 (3s + 1)}{147\, s^2}.
   $$
   On the equatorial-eddy branch ($s > 1$):
   $$
   \frac{A_{\mathrm{open}}}{B_2} = \frac{(4s^2 + 3)^3}{1764\, s^4},
   \qquad
   \frac{A_{\mathrm{eddy}}}{B_2} = \frac{3(s - 1)^2 (s + 1)^2 (6s^2 + 1)}{196\, s^4},
   \qquad
   \frac{A_{\mathrm{div}}}{B_2} = \frac{(s - 1)^2 (32s^2 + 37s - 6)}{147\, s^2}.
   $$

2. **(Certified bounds for the unproven boundary-layer model)** Uniformly over all reversing 2-mode profiles ($s \ge 1$), the formal model functional $C_{\mathrm{var}}$ satisfies:
   $$
   \sup_{s \ge 1} C_{\mathrm{var}}^{\mathrm{pol}}(s) < 0.8945 < C_{2,4} < C_*,
   \qquad
   \sup_{s \ge 1} C_{\mathrm{var}}^{\mathrm{eq}}(s) < 0.7020 < C_{2,4} < C_*.
   $$

3. **(Limiting value of the unproven $\widehat{T} = 1$ boundary-layer model)** On the polar-eddy branch as $s \to \infty$ ($B_2 \to 0^+$),
   $$
   A_{\mathrm{open}}(s) \to \frac{27\sqrt{5}}{196},
   \qquad
   A_{\mathrm{div}}(s) \to \frac{16\sqrt{5}}{49},
   \qquad
   A_{\mathrm{open}}(s) + A_{\mathrm{div}}(s) \to \frac{13\sqrt{5}}{28} > 1.038 > K,
   $$
   and consequently the formal model coefficient $C_{\mathrm{T1}}$ associated with $\widehat{T} = 1$ on $\Gamma_{\mathrm{open}} \cup \Gamma_{\mathrm{div}}$ satisfies
   $$
   \frac{2}{\sqrt{\pi}} \sqrt{A_{\mathrm{open}} + A_{\mathrm{div}}} \to \frac{2}{\sqrt{\pi}} \sqrt{\frac{13\sqrt{5}}{28}} > 1.149 > C_*.
   $$

These two model results carry no conclusion about $J(P, B)$ or about the reversing 2-mode profiles' contribution to $M(P)$. We withdraw the earlier statements that Part 2 establishes eddy-dominance for the exterior problem, that Part 3 is an obstruction for the exterior PDE, and that any sharp all-mode upper bound must retain the closed-eddy thermal balance. Part 3 shows only that this particular formal $\widehat{T} = 1$ model expression is larger than $C_*$.

### Proof of Theorem 4

**Part 1.** Substituting $x = \mu^2$ (so $\mu\,d\mu = dx/2$) turns $A_{\mathrm{open}}$ and $A_{\mathrm{eddy}}$ into elementary polynomial integrals on $[0, x_*]$ and $[x_*, 1]$, giving the stated rational functions of $s$. For $A_{\mathrm{div}}$, write $\psi = -(r^2 - 1) w \mu G(r, \mu)$ where $G = \frac{B_2}{2} r^{-2} + \frac{B_4}{8} r^{-4}(7\mu^2 - 3)$. On $\Gamma_{\mathrm{div}}$ where $G = 0$, we have $G_r = B_2 r^{-3}$ and $G_\mu = \frac{7}{4} B_4 r^{-4} \mu$, so $\psi_r = -(r^2 - 1) w \mu B_2 r^{-3}$ and $\psi_\mu / \psi_r = \pm 7 K_r \mu / r$. Since $dr/d\mu = -\psi_\mu/\psi_r$, the arclength element satisfies $ds = \frac{r}{\sqrt{w}|\psi_r|} |\nabla\psi|\,d\mu$, hence
$$
r\sqrt{w}\,|\nabla\psi|\,ds
= r^2 \frac{|\nabla\psi|^2}{|\psi_r|}\,d\mu
= B_2 (r^2 - 1) w \mu \left(\frac{1}{r} + \frac{49 K_r^2 \mu^2 w}{r^5}\right) d\mu.
$$
Setting $t = r \in [1, s]$ (so $u = t^2$, $\mu\,d\mu = \pm \frac{t\,dt}{7 K_r}$) converts the integrand into an explicit Laurent polynomial in $t$ with no $t^{-1}$ term, whose exact integral over $[1, s]$ gives the stated formulas (verified symbolically in verify_certificate.py).

**Part 2.** First record the minimization inside the model. For $s > 1$, put $\alpha = \sqrt{A_{\mathrm{eddy}}} > 0$ and $\beta = \sqrt{A_{\mathrm{div}}} > 0$. Completing the square gives, for every real $c$,
$$
2\alpha (1 - c)^2 + \beta c^2 - \frac{2\alpha\beta}{2\alpha + \beta} = (2\alpha + \beta)\left(c - \frac{2\alpha}{2\alpha + \beta}\right)^2,
$$
so the displayed formula for $C_{\mathrm{var}}$ is the minimum of the formal model expression. This identity does not involve $T$.

Setting $u = 1/s \in [0, 1]$ maps $[1, \infty)$ to $[0, 1]$. The singular factors $(1 - u)^3$ (polar branch) and $(1 - u)^2$ (equatorial branch) cancel identically in the ratio $r(u) := \sqrt{A_{\mathrm{div}} / A_{\mathrm{eddy}}}$, yielding smooth strictly positive expressions on all of $[0, 1]$:
$$
r_{\mathrm{pol}}(u) = \sqrt{\frac{2(3 + u)}{(1 + u)^3}},
\qquad
r_{\mathrm{eq}}(u) = \sqrt{\frac{4(32 + 37u - 6u^2)}{9(1 + u)^2(6 + u^2)}}.
$$
Subdividing $[0, 1]$ into $1024$ subintervals and evaluating $C_{\mathrm{var}}$ in pure exact rational interval arithmetic (verify_certificate.py) certifies $\sup_{u \in [0, 1]} C_{\mathrm{var}}^{\mathrm{pol}}(u) < 0.8945 < C_{2,4}$ and $\sup_{u \in [0, 1]} C_{\mathrm{var}}^{\mathrm{eq}}(u) < 0.7020 < C_{2,4}$. At $s = 1$ the values are understood by continuous extension.

**Part 3.** As $s \to \infty$, $B_2 s^2 = \sqrt{60 / (10 s^{-4} + 3)} \to \sqrt{20} = 2\sqrt{5}$. Substituting into Part 1 gives $A_{\mathrm{open}} \to 2\sqrt{5} \cdot \frac{81}{1176} = \frac{27\sqrt{5}}{196}$ and $A_{\mathrm{div}} \to 2\sqrt{5} \cdot \frac{24}{147} = \frac{16\sqrt{5}}{49} = \frac{64\sqrt{5}}{196}$, so $A_{\mathrm{open}} + A_{\mathrm{div}} \to \frac{91\sqrt{5}}{196} = \frac{13\sqrt{5}}{28}$. Exact rational interval arithmetic certifies $\frac{2}{\sqrt{\pi}}\sqrt{\frac{13\sqrt{5}}{28}} > 1.149 > C_*$. $\square$

---

## 6. Proposition 5: Pure-Rational Exact Brackets for $C_*$ and $C_{2,4}$

### Proposition 5
$$
0.91453891 < C_* < 0.91453892,
\qquad
0.90277066 < C_{2,4} < 0.90277067.
$$

### Proof of Proposition 5
Using Machin's formula $\pi = 16\arctan(1/5) - 4\arctan(1/239)$ with alternating Taylor remainder bounds gives an exact rational interval for $\pi$ of width $< 2^{-120}$. For $C_{2,4}$, $C_{2,4}^4 = \frac{16}{\pi^2} \cdot \frac{59}{144} = \frac{59}{9\pi^2}$, and two exact integer-sqrt rational square-root enclosures yield $0.90277066 < C_{2,4} < 0.90277067$. For $C_*$, summing the first $M = 20000$ terms of $K^2 = \sum_{j \ge 1} \frac{4\lambda_{2j} P_{2j}(0)^2}{(\lambda_{2j} - 2)^2}$ via exact fixed-point integer enclosure (scale $B = 10^{26}$) using $P_{2j}(0)^2 = P_{2j-2}(0)^2 \frac{(2j-1)^2}{(2j)^2}$ together with the exact tail bound $0 < \sum_{j > M} \frac{4\lambda_{2j} P_{2j}(0)^2}{(\lambda_{2j} - 2)^2} \le \frac{1}{M^2}$ (since $P_{2j}(0)^2 \le \frac{1}{j+1}$ and $\frac{4\lambda_{2j}}{(\lambda_{2j}-2)^2} \le \frac{2}{j^2}$ for $j \ge 2$) certifies $0.91453891 < C_* < 0.91453892$ in verify_certificate.py. $\square$
