# Partial Progress on PC-90871: Exact Spectral, Moment-Hierarchy, and Periodic-Box Mean-Energy Analysis of the Kraichnan–Kazantsev Dynamo on $\mathbb{T}^3$

## 1. Setup and Exact Model Specification

We work directly in the exact setting of **PC-90871** (*Does turbulence amplify a magnetic field in a typical realisation, or only on average?*).

- **Domain and state space.** Let $\mathbb{T}^3 = (\mathbb{R}/2\pi\mathbb{Z})^3$, and let $H$ be the real Hilbert space of divergence-free fields $B \in L^2(\mathbb{T}^3; \mathbb{R}^3)$ with zero spatial mean ($\int_{\mathbb{T}^3} B\,dx = 0$), equipped with the $L^2(\mathbb{T}^3)$ norm $\|\cdot\|_H$. In Fourier coordinates $B(x) = \sum_{m \in \mathbb{Z}^3 \setminus \{0\}} \hat{B}_m e^{i m \cdot x}$, $B \in H$ satisfies $m \cdot \hat{B}_m = 0$, $\hat{B}_{-m} = \overline{\hat{B}_m}$, and $\|B\|_H^2 = (2\pi)^3 \sum_{m \neq 0} |\hat{B}_m|^2$.
- **Velocity white noise.** Fix roughness exponent $\xi \in (0, 2)$ and integer cutoff $N \ge 1$. Set $B_N := \{k \in \mathbb{Z}^3 : 1 \le |k| \le N\}$, where $|k| = (k_1^2 + k_2^2 + k_3^2)^{1/2}$. For each $k \in B_N$, fix an orthonormal basis $\{e_1(k), e_2(k)\}$ of $k^\perp \subset \mathbb{R}^3$, and let $\{\beta_{k,\sigma}, \beta'_{k,\sigma}\}$ be independent standard real Brownian motions. Define
  $$W^N(x, t) = \sum_{k \in B_N} |k|^{-(3+\xi)/2} \sum_{\sigma=1,2} e_\sigma(k)\,\bigl[\cos(k \cdot x)\,\beta_{k,\sigma}(t) + \sin(k \cdot x)\,\beta'_{k,\sigma}(t)\bigr],$$
  with spatial covariance $\mathbb{E}[W^N_i(x, t) W^N_j(y, t)] = t\,D^N_{ij}(x - y)$, where
  $$D^N_{ij}(r) = \sum_{k \in B_N} |k|^{-3-\xi} P^k_{ij} \cos(k \cdot r), \qquad P^k_{ij} := \delta_{ij} - \frac{k_i k_j}{|k|^2}.$$
- **Stochastic induction equation.** For resistivity $\eta > 0$, the Stratonovich induction equation $\partial_t B = \nabla \times (v \times B) + \eta \Delta B$ ($v\,dt = dW^N$) reads in Itô form
  $$dB = (\eta + K_N)\Delta B\,dt + \nabla \times (dW^N \times B), \qquad K_N := \frac{1}{3}\sum_{k \in B_N} |k|^{-3-\xi}.$$
  At fixed $N \ge 1$ and $\eta > 0$, this defines a random linear cocycle $\Phi^N_\eta(t) : H \to H$ with $\Phi^N_\eta(t) B(0) = B(t)$, Hilbert–Schmidt for $t > 0$, and top almost-sure Lyapunov exponent
  $$\lambda_N(\xi, \eta) := \lim_{t \to \infty} \frac{1}{t}\,\mathbb{E}\log\|\Phi^N_\eta(t)\| = \lim_{t \to \infty} \frac{1}{t}\log\|\Phi^N_\eta(t)\| \quad \text{a.s.}, \qquad \Lambda(\xi, \eta) := \liminf_{N \to \infty} \lambda_N(\xi, \eta).$$
  We denote by
  $$\gamma_{2,N}(\xi, \eta) := \sup_{\|B_0\|_H = 1} \limsup_{t \to \infty} \frac{1}{t}\log \mathbb{E}\|\Phi^N_\eta(t) B_0\|_H^2$$
  the second-moment (mean magnetic energy) growth rate at cutoff $N$ and resistivity $\eta$, and by $\mu_{N,\eta}(p) := \lim_{t\to\infty}\frac{1}{t}\log\mathbb{E}\|\Phi^N_\eta(t)\|^p$ ($p > 0$) the $p$-th operator-norm moment Lyapunov exponent.

**Honest Status of Open Targets.** All five theorems below are proved unconditionally directly on the PC-90871 model (and its exact local/continuum reductions). None of them resolves the almost-sure operator-norm dynamo threshold in the ordered limit $t \to \infty$, then $N \to \infty$, then $\eta \to 0^+$: the **Main Task**, **Milestone 1** (smooth flow at fixed $N$), and **Milestone 2** (Kolmogorov $\xi = 4/3$) all remain **OPEN**.

---

## 2. Theorem 1: Exact Stratonovich–Itô Conversion, Pointwise Quadratic-Variation Cancellation, and Universal High-Resistivity Anti-Dynamo Bound

**Theorem 1.** *Let $N \ge 1$, $\xi \in (0, 2)$, and $\eta > 0$. Define the lattice sums*
$$S_N(\xi) := \sum_{k \in B_N} |k|^{-3-\xi}, \qquad K_N(\xi) := \frac{1}{3}S_N(\xi), \qquad G_N(\xi) := \sum_{k \in B_N} |k|^{-1-\xi}.$$
*For each $k \in B_N$ and $\sigma \in \{1, 2\}$, let $a = |k|^{-(3+\xi)/2} e_\sigma(k)$, $u_c(x) = a\cos(k \cdot x)$, $u_s(x) = a\sin(k \cdot x)$, and $\mathcal{L}_u B := \nabla \times (u \times B) = (B \cdot \nabla) u - (u \cdot \nabla) B$. Then:*
1. *(Exact pointwise Stratonovich–Itô identity.) For every smooth divergence-free field $B$ on $\mathbb{T}^3$,*
   $$\mathcal{L}_{u_c}^2 B + \mathcal{L}_{u_s}^2 B = (a \cdot \nabla)^2 B \quad \text{pointwise on } \mathbb{T}^3,$$
   *with exact cancellation of all lower-order stretching–advection cross terms. Summing $\frac{1}{2}(\mathcal{L}_{u_c}^2 + \mathcal{L}_{u_s}^2)B$ over $k \in B_N$, $\sigma \in \{1, 2\}$ yields the exact Itô diffusivity $K_N \Delta B$, and $D^N_{ij}(0) = 2 K_N \delta_{ij}$.*
2. *(Exact pointwise quadratic-variation cancellation and global $L^2$ energy identity.) For every smooth divergence-free $B$,*
   $$|\mathcal{L}_{u_c} B|^2 + |\mathcal{L}_{u_s} B|^2 = |a|^2 |k \cdot B|^2 + |(a \cdot \nabla)B|^2 \quad \text{pointwise on } \mathbb{T}^3.$$
   *Consequently, for every $B_0 \in H$, the $\pm 2 K_N \|\nabla B\|_{L^2}^2$ terms cancel identically in Itô's formula for $\|B(t)\|_H^2$, yielding*
   $$\frac{d}{dt}\mathbb{E}\|B(t)\|_H^2 = -2\eta\,\mathbb{E}\|\nabla B(t)\|_{L^2}^2 + \frac{2}{3} G_N(\xi)\,\mathbb{E}\|B(t)\|_H^2.$$
3. *(Universal operator-norm upper bound and high-resistivity anti-dynamo regime.) For all $N \ge 1$, $\xi \in (0, 2)$, and $\eta > 0$,*
   $$\lambda_N(\xi, \eta) \le \frac{1}{2}\gamma_{2,N}(\xi, \eta) \le \frac{1}{3} G_N(\xi) - \eta.$$
   *In particular, whenever $\eta > \frac{1}{3} G_N(\xi)$, one has $\lambda_N(\xi, \eta) < 0$ (almost-sure exponential decay). At $\xi = 1$, the exact rational thresholds are $\frac{1}{3}G_1(1) = 2$, $\frac{1}{3}G_2(1) = \frac{97}{18}$, and $\frac{1}{3}G_3(1) = \frac{149}{15}$; as $N \to \infty$, $G_N(\xi) \asymp N^{2-\xi} \to \infty$ for every $\xi \in (0, 2)$.*

### Proof of Theorem 1

**Part 1.** Since $a \cdot k = 0$, we have $(a \cdot \nabla)\cos(k \cdot x) = 0$ and $(a \cdot \nabla)\sin(k \cdot x) = 0$. Computing $\mathcal{L}_{u_c} B = (B \cdot \nabla)u_c - (u_c \cdot \nabla)B$ gives
$$T_c := \mathcal{L}_{u_c} B = -a (k \cdot B)\sin(k \cdot x) - \cos(k \cdot x)(a \cdot \nabla)B.$$
Taking the inner product with $k$ and using $k \cdot a = 0$ gives $k \cdot T_c = -\cos(k \cdot x)(a \cdot \nabla)(k \cdot B)$. Applying $\mathcal{L}_{u_c}$ a second time yields
$$\begin{aligned}
\mathcal{L}_{u_c}^2 B &= -a(k \cdot T_c)\sin(k \cdot x) - \cos(k \cdot x)(a \cdot \nabla)T_c \\
&= a\sin(k \cdot x)\cos(k \cdot x)(a \cdot \nabla)(k \cdot B) \\
&\quad - \cos(k \cdot x)\bigl[-a\sin(k \cdot x)(a \cdot \nabla)(k \cdot B) - \cos(k \cdot x)(a \cdot \nabla)^2 B\bigr] \\
&= 2a\sin(k \cdot x)\cos(k \cdot x)(a \cdot \nabla)(k \cdot B) + \cos^2(k \cdot x)(a \cdot \nabla)^2 B.
\end{aligned}$$
Similarly, $T_s := \mathcal{L}_{u_s} B = a(k \cdot B)\cos(k \cdot x) - \sin(k \cdot x)(a \cdot \nabla)B$ satisfies $k \cdot T_s = -\sin(k \cdot x)(a \cdot \nabla)(k \cdot B)$, and hence
$$\begin{aligned}
\mathcal{L}_{u_s}^2 B &= a(k \cdot T_s)\cos(k \cdot x) - \sin(k \cdot x)(a \cdot \nabla)T_s \\
&= -2a\sin(k \cdot x)\cos(k \cdot x)(a \cdot \nabla)(k \cdot B) + \sin^2(k \cdot x)(a \cdot \nabla)^2 B.
\end{aligned}$$
Adding the two expressions cancels the cross terms identically and leaves $\mathcal{L}_{u_c}^2 B + \mathcal{L}_{u_s}^2 B = (a \cdot \nabla)^2 B$. Summing over $\sigma = 1, 2$ uses $\sum_{\sigma=1,2} e_{\sigma,i}(k) e_{\sigma,j}(k) = P^k_{ij} = \delta_{ij} - k_i k_j/|k|^2$. Summing over $k \in B_N$ with weight $|k|^{-3-\xi}$ and using the cubic ($O_h$) symmetry of $B_N$ gives
$$\sum_{k \in B_N} |k|^{-3-\xi} \frac{k_i k_j}{|k|^2} = \frac{1}{3}\delta_{ij}\sum_{k \in B_N} |k|^{-3-\xi} = \frac{1}{3} S_N \delta_{ij},$$
so $D^N_{ij}(0) = \sum_{k \in B_N} |k|^{-3-\xi} P^k_{ij} = \frac{2}{3} S_N \delta_{ij} = 2 K_N \delta_{ij}$. Multiplying by $\frac{1}{2}$ gives the Stratonovich-to-Itô correction $\frac{1}{2} D^N_{ij}(0)\partial_i \partial_j B = K_N \Delta B$.

**Part 2.** Taking the pointwise Euclidean norm squared of $T_c$ and $T_s$ gives
$$|T_c|^2 = |a|^2|k \cdot B|^2\sin^2(k \cdot x) + |(a \cdot \nabla)B|^2\cos^2(k \cdot x) + 2\sin(k \cdot x)\cos(k \cdot x)(k \cdot B)\,a \cdot (a \cdot \nabla)B,$$
$$|T_s|^2 = |a|^2|k \cdot B|^2\cos^2(k \cdot x) + |(a \cdot \nabla)B|^2\sin^2(k \cdot x) - 2\sin(k \cdot x)\cos(k \cdot x)(k \cdot B)\,a \cdot (a \cdot \nabla)B.$$
Adding them cancels the cross terms identically, leaving $|T_c|^2 + |T_s|^2 = |a|^2|k \cdot B|^2 + |(a \cdot \nabla)B|^2$. Summing over $\sigma = 1, 2$ (using $|e_\sigma(k)| = 1$ and $\sum_{\sigma=1,2} e_{\sigma,i} e_{\sigma,j} = P^k_{ij}$) and over $k \in B_N$ with weight $|k|^{-3-\xi}$ yields
$$\sum_{k \in B_N}\sum_{\sigma=1,2} \bigl(|\mathcal{L}_{u_{k,\sigma,c}} B|^2 + |\mathcal{L}_{u_{k,\sigma,s}} B|^2\bigr) = 2\sum_{k \in B_N} |k|^{-3-\xi} (k \cdot B)^2 + \sum_{k \in B_N} |k|^{-3-\xi} P^k_{ij} (\partial_i B \cdot \partial_j B).$$
By cubic symmetry of $B_N$, $\sum_{k \in B_N} |k|^{-3-\xi} k_i k_j = \frac{1}{3}\delta_{ij}\sum_{k \in B_N} |k|^{-1-\xi} = \frac{1}{3}G_N \delta_{ij}$, while the second sum equals $2 K_N |\nabla B|^2$. Integrating over $\mathbb{T}^3$ and applying Itô's formula to $\|B(t)\|_H^2$,
$$\frac{d}{dt}\mathbb{E}\|B(t)\|_H^2 = 2(\eta + K_N)\mathbb{E}\langle B, \Delta B\rangle + 2 K_N \mathbb{E}\|\nabla B\|_{L^2}^2 + \frac{2}{3}G_N \mathbb{E}\|B\|_H^2 = -2\eta\,\mathbb{E}\|\nabla B\|_{L^2}^2 + \frac{2}{3}G_N \mathbb{E}\|B\|_H^2.$$

**Part 3.** On $H$ (zero spatial mean on $\mathbb{T}^3$), every nonzero Fourier mode has $|m|^2 \ge 1$, so Poincaré's inequality gives $\|\nabla B\|_{L^2}^2 \ge \|B\|_H^2$. Hence $\frac{d}{dt}\mathbb{E}\|B(t)\|_H^2 \le 2(\frac{1}{3}G_N - \eta)\mathbb{E}\|B(t)\|_H^2$, which by Grönwall's inequality implies
$$\mathbb{E}\|\Phi^N_\eta(t) B_0\|_H^2 \le e^{2(\frac{1}{3}G_N - \eta)t}\|B_0\|_H^2 \qquad \forall t \ge 0,\; \forall B_0 \in H.$$
This proves $\frac{1}{2}\gamma_{2,N}(\xi, \eta) \le \frac{1}{3}G_N - \eta$. For the operator norm, fix $t > 1$ and factor the cocycle as $\Phi^N_\eta(t) = \Phi^N_\eta(t, 1) \circ \Phi^N_\eta(1, 0)$, where $\Phi^N_\eta(t, 1)$ is independent of $\Phi^N_\eta(1, 0)$ and has the law of $\Phi^N_\eta(t - 1)$. Letting $\{e_n\}$ be an orthonormal basis of $H$ and using $\|\Phi\|^2 \le \|\Phi\|_{\mathrm{HS}}^2 = \sum_n \|\Phi e_n\|_H^2$,
$$\begin{aligned}
\mathbb{E}\|\Phi^N_\eta(t)\|^2 &\le \mathbb{E}\|\Phi^N_\eta(t)\|_{\mathrm{HS}}^2 = \sum_n \mathbb{E}\Bigl[\mathbb{E}\bigl[\|\Phi^N_\eta(t, 1) v\|_H^2\bigr]\Big|_{v = \Phi^N_\eta(1,0)e_n}\Bigr] \\
&\le e^{2(\frac{1}{3}G_N - \eta)(t-1)} \mathbb{E}\|\Phi^N_\eta(1)\|_{\mathrm{HS}}^2.
\end{aligned}$$
Since $\Phi^N_\eta(1)$ is Hilbert–Schmidt with finite mean Hilbert–Schmidt norm squared for every $\eta > 0$, Jensen's inequality gives
$$\lambda_N(\xi, \eta) = \lim_{t\to\infty}\frac{1}{t}\mathbb{E}\log\|\Phi^N_\eta(t)\| \le \liminf_{t\to\infty}\frac{1}{2t}\log\mathbb{E}\|\Phi^N_\eta(t)\|^2 \le \frac{1}{3}G_N(\xi) - \eta.$$
More generally, replacing $2(\frac{1}{3}G_N - \eta)$ by $\gamma_{2,N}(\xi, \eta) + \varepsilon$ (for any $\varepsilon > 0$) in the same Hilbert–Schmidt splitting gives $\lambda_N(\xi, \eta) \le \frac{1}{2}\gamma_{2,N}(\xi, \eta)$. Finally, integral comparison on $\mathbb{Z}^3 \setminus \{0\}$ yields $G_N(\xi) = \sum_{1\le|k|\le N} |k|^{-1-\xi} \asymp \int_1^N r^2 r^{-1-\xi}\,dr \asymp \frac{N^{2-\xi}}{2-\xi} \to \infty$ as $N \to \infty$ for all $\xi \in (0, 2)$. $\square$

---

## 3. Theorem 2: Exact Torus Second-Moment / Kazantsev Operator and Exact Continuum Radial Schrödinger Threshold at $\xi = 1$

**Theorem 2.**
1. *(Exact closed torus second-moment operator in physical and Fourier space.) Let $B_0 \in H$ be a statistically homogeneous random initial field independent of $W^N$ with finite second moment, and define the two-point covariance tensor $R_{ij}(r, t) := \frac{1}{(2\pi)^3}\int_{\mathbb{T}^3}\mathbb{E}[B_i(x, t) B_j(x + r, t)]\,dx$ and its Fourier coefficients $C_{ij}(m, t) := \mathbb{E}[\hat{B}_{m,i}(t)\overline{\hat{B}_{m,j}(t)}]$ ($m \in \mathbb{Z}^3 \setminus \{0\}$). Then $R_{ij}$ solves the exact closed PDE on $\mathbb{T}^3$*
   $$\partial_t R_{ij} = 2\eta \Delta R_{ij} + \kappa^N_{pq}(r)\partial_p\partial_q R_{ij} - (\partial_p \kappa^N_{iq})\partial_q R_{pj} - (\partial_p \kappa^N_{jq})\partial_q R_{ip} + (\partial_p\partial_q \kappa^N_{ij}) R_{pq},$$
   *where $\kappa^N_{ij}(r) := D^N_{ij}(0) - D^N_{ij}(r)$ is the velocity structure tensor. Equivalently, $C(m, t)$ solves the exact closed Fourier master equation on $\mathbb{Z}^3 \setminus \{0\}$:*
   $$\frac{d}{dt} C(m, t) = (\mathcal{K}_{N,\eta} C)(m, t) := -2(\eta + K_N)|m|^2 C(m, t) + \sum_{k \in B_N} |k|^{-3-\xi} \mathcal{J}_k\bigl(m, C(m - k, t)\bigr),$$
   *where, independently of the choice of $\{e_1(k), e_2(k)\}$,*
   $$\mathcal{J}_k(m, C) := \sum_{\sigma=1,2} M_{k,\sigma}(m)\,C\,M_{k,\sigma}(m)^T = (k^T C k) P^k - (P^k m)(C k)^T - (C k)(P^k m)^T + (m^T P^k m) C,$$
   *with $M_{k,\sigma}(m) := e_\sigma(k) k^T - (e_\sigma(k) \cdot m) I_3$. Moreover, $\mathcal{J}_k(m, \cdot)$ is completely positive on $\mathrm{Sym}_3^+$, preserves solenoidality ($C(m - k)(m - k) = 0 \implies \mathcal{J}_k(m, C(m - k)) m = 0$), and satisfies the exact trace identity $\sum_{k \in B_N}|k|^{-3-\xi}\operatorname{tr}\mathcal{J}_k(q + k, C) = \bigl(2 K_N |q|^2 + \frac{2}{3}G_N\bigr)\operatorname{tr}(C)$ whenever $C = C^T$ and $C q = 0$.*
2. *(Exact continuum radial Schrödinger reduction and sharp threshold at $\xi = 1$.) In the infinite-volume isotropic inertial range with incompressible structure tensor $\kappa_{ij}(r) = D_0 r^\xi\bigl[(1 + \frac{\xi}{2})\delta_{ij} - \frac{\xi}{2}\frac{r_i r_j}{r^2}\bigr]$ ($D_0 > 0$, $\xi \in (0, 2)$) and solenoidal magnetic correlation $R_{ij}(r, t) = M_N(r, t)\delta_{ij} + (M_L(r, t) - M_N(r, t))\frac{r_i r_j}{r^2}$ ($M_N = M_L + \frac{r}{2}\partial_r M_L$), the longitudinal function $M_L(r, t)$ satisfies the exact Sturm–Liouville equation*
   $$\partial_t M_L = \frac{1}{r^4}\partial_r\bigl(r^4 \kappa_{\mathrm{eff}}(r)\partial_r M_L\bigr) + \Bigl(\frac{4}{r}\kappa_{\mathrm{eff}}'(r) + \kappa_{\mathrm{eff}}''(r)\Bigr)M_L, \qquad \kappa_{\mathrm{eff}}(r) := 2\eta + D_0 r^\xi.$$
   *Under the exact Liouville transformation $M_L(r) = \psi(r)/\bigl(r^2 \kappa_{\mathrm{eff}}(r)^{1/2}\bigr)$, the eigenvalue problem $\mathcal{L}_{\mathrm{Kaz}} M_L = \gamma M_L$ transforms into the radial Schrödinger equation*
   $$-\psi''(r) + V_\eta(r)\psi(r) = -\frac{\gamma}{\kappa_{\mathrm{eff}}(r)}\psi(r), \qquad V_\eta(r) = \frac{1}{r^2}\Bigl[2 - \frac{\xi(\xi + 3)}{2} u(r) - \frac{\xi^2}{4} u(r)^2\Bigr],$$
   *where $u(r) := \frac{D_0 r^\xi}{2\eta + D_0 r^\xi} \in (0, 1)$. In the inertial range $u \to 1$, $V_\eta(r) \to c(\xi)/r^2$ with*
   $$c(\xi) = 2 - \frac{3}{2}\xi - \frac{3}{4}\xi^2, \qquad c(\xi) + \frac{1}{4} = -\frac{3}{4}(\xi - 1)(\xi + 3).$$
   *Consequently:*
   - *For every $\xi \in (0, 1]$ and every $\eta > 0$, $V_\eta(r) > c(\xi)/r^2 \ge -\frac{1}{4r^2}$ for all $r > 0$, so Hardy's inequality forbids any bound state ($\gamma_2(\xi, \eta) \le 0$).*
   - *For every $\xi \in (1, 2)$ and every $\eta > 0$, setting $\nu(\xi)^2 := -c(\xi) - \frac{1}{4} = \frac{3}{4}(\xi - 1)(\xi + 3) > 0$ (at Kolmogorov roughness $\xi = \frac{4}{3}$, $c(\frac{4}{3}) = -\frac{4}{3}$ and $\nu(\frac{4}{3})^2 = \frac{13}{12}$), the rescaling $r = r_\eta s$ with $r_\eta := (2\eta/D_0)^{1/\xi}$ gives the exact ground-state scaling law*
     $$\gamma_2(\xi, \eta) = D_0^{2/\xi}(2\eta)^{-(2-\xi)/\xi} E_0(\xi), \qquad E_0(\xi) > 0 \text{ independent of } \eta.$$

### Proof of Theorem 2

**Part 1.** In Fourier space, for a single mode $k \in B_N$ and polarization $a = |k|^{-(3+\xi)/2} e_\sigma(k)$ ($a \cdot k = 0$), expanding $\cos(k \cdot x) = \frac{1}{2}(e^{i k \cdot x} + e^{-i k \cdot x})$ and $\sin(k \cdot x) = \frac{1}{2i}(e^{i k \cdot x} - e^{-i k \cdot x})$ gives
$$(\widehat{\mathcal{L}_{u_c} B})_m = \frac{i}{2}(X_+ - X_-), \qquad (\widehat{\mathcal{L}_{u_s} B})_m = \frac{1}{2}(X_+ + X_-),$$
where $X_+ = a(k \cdot \hat{B}_{m-k}) - (a \cdot m)\hat{B}_{m-k} = |k|^{-(3+\xi)/2} M_{k,\sigma}(m)\hat{B}_{m-k}$ and $X_- = a(k \cdot \hat{B}_{m+k}) + (a \cdot m)\hat{B}_{m+k} = -|k|^{-(3+\xi)/2} M_{-k,\sigma}(m)\hat{B}_{m+k}$ (using $a \cdot k = 0$). In the Itô quadratic variation for $\hat{B}_m \hat{B}_m^*$,
$$\frac{i}{2}(X_+ - X_-)\Bigl(\frac{i}{2}(X_+ - X_-)\Bigr)^* + \frac{1}{2}(X_+ + X_-)\Bigl(\frac{1}{2}(X_+ + X_-)\Bigr)^* = \frac{1}{2}\bigl(X_+ X_+^* + X_- X_-^*\bigr),$$
so cross terms between $m - k$ and $m + k$ cancel identically. Since $B_N$ is inversion-symmetric ($k \in B_N \iff -k \in B_N$), summing $\frac{1}{2}(X_+ X_+^* + X_- X_-^*)$ over all $k \in B_N$ doubles the $X_+ X_+^*$ sum and removes the factor $\frac{1}{2}$. Combining with the deterministic drift $-2(\eta + K_N)|m|^2 C(m, t)$ from $d\hat{B}_m = -(\eta + K_N)|m|^2 \hat{B}_m\,dt + \dots$ yields $\frac{d}{dt} C = \mathcal{K}_{N,\eta} C$.

Expanding $M_{k,\sigma}(m) C M_{k,\sigma}(m)^T$ for symmetric $C$ and summing over $\sigma = 1, 2$ using $\sum_{\sigma=1,2} e_\sigma(k) e_\sigma(k)^T = P^k$ gives the basis-independent formula for $\mathcal{J}_k(m, C)$. Because $\mathcal{J}_k(m, C) = \sum_{\sigma=1,2} M_{k,\sigma}(m) C M_{k,\sigma}(m)^T$, complete positivity on $\mathrm{Sym}_3^+$ is immediate. For solenoidality, if $C(m - k) = 0$ then $C k = C m$, so
$$M_{k,\sigma}(m)^T m = k(e_\sigma(k) \cdot m) - (e_\sigma(k) \cdot m)m = -(e_\sigma(k) \cdot m)(m - k) \implies C M_{k,\sigma}(m)^T m = 0,$$
hence $\mathcal{J}_k(m, C) m = 0$. For the trace identity, let $m = q + k$ with $C q = 0$; then $P^k m = P^k q$, $(P^k q) \cdot (C k) = q^T C k - \frac{q \cdot k}{|k|^2}(k^T C k) = -\frac{q \cdot k}{|k|^2}(k^T C k)$ (odd in $k$, so it sums to $0$ over $B_N$), $\operatorname{tr}(P^k) = 2$, and therefore
$$\sum_{k \in B_N} |k|^{-3-\xi} \operatorname{tr}\mathcal{J}_k(q + k, C) = \sum_{k \in B_N}|k|^{-3-\xi}\bigl(2 k^T C k + (q^T P^k q)\operatorname{tr}(C)\bigr) = \Bigl(\frac{2}{3}G_N + 2 K_N |q|^2\Bigr)\operatorname{tr}(C).$$
Taking the inverse Fourier transform of $\frac{d}{dt} C = \mathcal{K}_{N,\eta} C$ (using $D^N_{ij}(0) - D^N_{ij}(r) = \kappa^N_{ij}(r)$) produces the physical-space Kazantsev PDE for $R_{ij}(r, t)$.

**Part 2.** For any smooth scalar $h(r)$, the isotropic tensor $T_{ij}(x) = (h(r) + \frac{r}{2}h'(r))\delta_{ij} - \frac{r}{2}h'(r)\frac{x_i x_j}{r^2}$ satisfies $\partial_j T_{ij} = 0$ identically on $\mathbb{R}^3 \setminus \{0\}$. Evaluating the physical-space Kazantsev PDE at $x = (r, 0, 0)$ for $(i, j) = (1, 1)$ (where $R_{11}(r, 0, 0) = M_L(r)$ and $\kappa_{11}(r, 0, 0) = \kappa_L(r) = D_0 r^\xi$, while $2\eta \Delta R_{11}$ adds $2\eta$ to $\kappa_L$) yields
$$\partial_t M_L = \kappa_{\mathrm{eff}}(r) M_L'' + \Bigl(\frac{4}{r}\kappa_{\mathrm{eff}}(r) + \kappa_{\mathrm{eff}}'(r)\Bigr)M_L' + \Bigl(\frac{4}{r}\kappa_{\mathrm{eff}}'(r) + \kappa_{\mathrm{eff}}''(r)\Bigr)M_L,$$
which rearranges into the stated Sturm–Liouville form $\frac{1}{r^4}\partial_r(r^4 \kappa_{\mathrm{eff}} \partial_r M_L) + (\frac{4}{r}\kappa_{\mathrm{eff}}' + \kappa_{\mathrm{eff}}'')M_L$. Substituting $M_L(r) = w(r)^{-1}\psi(r)$ with $w(r) := r^2 \kappa_{\mathrm{eff}}(r)^{1/2}$ eliminates the first derivative: direct differentiation of $(r^4 \kappa_{\mathrm{eff}}(w^{-1}\psi)')' = (w^2(w^{-1}\psi)')' = w\psi'' - w''\psi$ yields
$$-\frac{r^2}{\kappa_{\mathrm{eff}}^{1/2}}\mathcal{L}_{\mathrm{Kaz}}\Bigl(\frac{\psi}{r^2 \kappa_{\mathrm{eff}}^{1/2}}\Bigr) = -\psi'' + \Bigl(\frac{w''}{w} - \frac{4\kappa_{\mathrm{eff}}'}{r\kappa_{\mathrm{eff}}} - \frac{\kappa_{\mathrm{eff}}''}{\kappa_{\mathrm{eff}}}\Bigr)\psi = -\psi'' + V_\eta(r)\psi,$$
where computing $w''/w = \frac{2}{r^2} + \frac{2\kappa_{\mathrm{eff}}'}{r\kappa_{\mathrm{eff}}} + \frac{\kappa_{\mathrm{eff}}''}{2\kappa_{\mathrm{eff}}} - \frac{(\kappa_{\mathrm{eff}}')^2}{4\kappa_{\mathrm{eff}}^2}$ gives
$$V_\eta(r) = \frac{2}{r^2} - \frac{2\kappa_{\mathrm{eff}}'}{r\kappa_{\mathrm{eff}}} - \frac{\kappa_{\mathrm{eff}}''}{2\kappa_{\mathrm{eff}}} - \frac{(\kappa_{\mathrm{eff}}')^2}{4\kappa_{\mathrm{eff}}^2}.$$
For $\kappa_{\mathrm{eff}}(r) = 2\eta + D_0 r^\xi$, we have $\frac{r\kappa_{\mathrm{eff}}'}{\kappa_{\mathrm{eff}}} = \xi u(r)$ and $\frac{r^2 \kappa_{\mathrm{eff}}''}{\kappa_{\mathrm{eff}}} = \xi(\xi - 1)u(r)$ with $u(r) = \frac{D_0 r^\xi}{2\eta + D_0 r^\xi} \in (0, 1)$, hence
$$V_\eta(r) = \frac{1}{r^2}\Bigl[2 - 2\xi u - \frac{\xi(\xi - 1)}{2}u - \frac{\xi^2}{4}u^2\Bigr] = \frac{1}{r^2}\Bigl[2 - \frac{\xi(\xi + 3)}{2}u - \frac{\xi^2}{4}u^2\Bigr].$$
Since $p_\xi(u) := 2 - \frac{\xi(\xi+3)}{2}u - \frac{\xi^2}{4}u^2$ is strictly decreasing on $[0, 1]$, we have $p_\xi(u(r)) > p_\xi(1) = c(\xi) = 2 - \frac{3}{2}\xi - \frac{3}{4}\xi^2$ for all $r > 0$. Notice the exact factorization $c(\xi) + \frac{1}{4} = -\frac{3}{4}(\xi - 1)(\xi + 3)$.
- For $\xi \in (0, 1]$, $c(\xi) \ge -\frac{1}{4}$, so by Hardy's inequality $\int_0^\infty |\psi'(r)|^2\,dr \ge \frac{1}{4}\int_0^\infty r^{-2}|\psi(r)|^2\,dr$ for all $\psi \in H^1_0(0, \infty)$, the quadratic form $\int_0^\infty (|\psi'|^2 + V_\eta |\psi|^2)\,dr$ is strictly positive on $H^1_0(0, \infty) \setminus \{0\}$, ruling out any positive eigenvalue $\gamma > 0$.
- For $\xi \in (1, 2)$, set $r = r_\eta s$ with $r_\eta = (2\eta/D_0)^{1/\xi}$ and $\tilde{\psi}(s) = \psi(r_\eta s)$. Then $\kappa_{\mathrm{eff}}(r_\eta s) = 2\eta(1 + s^\xi)$ and $V_\eta(r_\eta s) = r_\eta^{-2} V_1(s)$ with $V_1(s) = s^{-2} p_\xi(\frac{s^\xi}{1+s^\xi})$ independent of $\eta$, transforming the eigenvalue problem into
  $$-\tilde{\psi}''(s) + V_1(s)\tilde{\psi}(s) = -\frac{\gamma r_\eta^2}{2\eta}\frac{1}{1 + s^\xi}\tilde{\psi}(s).$$
  Hence the maximal eigenvalue is $\gamma_2(\xi, \eta) = \frac{2\eta}{r_\eta^2} E_0(\xi) = D_0^{2/\xi}(2\eta)^{-(2-\xi)/\xi} E_0(\xi)$, where
  $$E_0(\xi) = \sup_{\tilde{\psi} \in C^\infty_c(0,\infty)\setminus\{0\}} \frac{-\int_0^\infty \bigl(|\tilde{\psi}'(s)|^2 + V_1(s)|\tilde{\psi}(s)|^2\bigr)\,ds}{\int_0^\infty (1 + s^\xi)^{-1}|\tilde{\psi}(s)|^2\,ds}.$$
  To prove $E_0(\xi) > 0$, choose $A > 0$ large enough that $u_{\min} := \frac{e^{\xi A}}{1 + e^{\xi A}}$ satisfies $p_\xi(u_{\min}) + \frac{1}{4} = -\delta < 0$ (possible since $p_\xi(1) + \frac{1}{4} = -\nu(\xi)^2 < 0$), choose $L > \pi/\sqrt{\delta}$, and set $\tilde{\psi}(s) := s^{1/2}\sin\bigl(\frac{\pi(\ln s - A)}{L}\bigr)$ for $s \in [e^A, e^{A+L}]$ and $0$ otherwise (in $H^1_0(0, \infty)$). Changing variables to $y = \ln s - A \in [0, L]$ gives $\int_0^\infty (|\tilde{\psi}'|^2 - \frac{1}{4 s^2}|\tilde{\psi}|^2)\,ds = \int_0^L \bigl(\frac{\pi}{L}\cos\frac{\pi y}{L}\bigr)^2 dy = \frac{\pi^2}{2L}$, whereas $\int_0^\infty (V_1(s) + \frac{1}{4s^2})|\tilde{\psi}|^2\,ds \le -\delta \int_0^L \sin^2(\frac{\pi y}{L})\,dy = -\frac{\delta L}{2}$. Thus the numerator is at least $\frac{L}{2}(\delta - \frac{\pi^2}{L^2}) > 0$, proving $E_0(\xi) > 0$ for every $\xi \in (1, 2)$. (At $\xi = \frac{4}{3}$, choosing $u_{\min} = \frac{9}{10}$ gives $p_{4/3}(\frac{9}{10}) = -\frac{24}{25}$, $\delta = \frac{71}{100}$, and $L = 4$ satisfies $\frac{\pi^2}{16} < \frac{10}{16} = \frac{5}{8} < \frac{71}{100}$.) $\square$

---

## 4. Theorem 3: Moment-Hierarchy Convexity, Small-Moment Disproof Criterion, and Exact Intermittency Gap in the Local Batchelor–Kraichnan Cocycle

**Theorem 3.**
1. *(Exact operator-norm moment hierarchy on $\mathbb{T}^3$.) For every fixed $N \ge 1$, $\xi \in (0, 2)$, $\eta > 0$, and $p > 0$, the limit $\mu_{N,\eta}(p) := \lim_{t\to\infty}\frac{1}{t}\log\mathbb{E}\|\Phi^N_\eta(t)\|^p$ exists in $[-\infty, \infty)$. Moreover, $p \mapsto \mu_{N,\eta}(p)$ is convex on $(0, \infty)$, $p \mapsto \mu_{N,\eta}(p)/p$ is nondecreasing on $(0, \infty)$, and*
   $$\lambda_N(\xi, \eta) \le \inf_{p > 0} \frac{\mu_{N,\eta}(p)}{p} \le \frac{\mu_{N,\eta}(2)}{2} \le \frac{1}{2}\gamma_{2,N}(\xi, \eta).$$
   *In particular, if for some $\xi \in (1, 2)$ and sequence $\eta_j \to 0^+$ there exist $p_j > 0$ with $\liminf_{N\to\infty} \mu_{N,\eta_j}(p_j) \le 0$ for all $j$, then $\Lambda(\xi, \eta_j) \le 0$ for all $j$, disproving the PC-90871 Task.*
2. *(Exact closed-form solution and strict intermittency gap of the local isotropic $d$-dimensional Batchelor–Kraichnan stretching cocycle.) Let $d \ge 2$ and let $A(t)$ be a $d \times d$ traceless Gaussian white-in-time matrix process with isotropic incompressible covariance*
   $$\mathbb{E}[A_{ij}(t) A_{kl}(t)] = t\,\sigma^2\bigl((d + 1)\delta_{ik}\delta_{jl} - \delta_{ij}\delta_{kl} - \delta_{il}\delta_{jk}\bigr), \qquad \sigma > 0.$$
   *For the Stratonovich local stretching SDE $dB_i = \sum_{j=1}^d B_j \circ dA_{ij}$ on $\mathbb{R}^d \setminus \{0\}$:*
   - *The Stratonovich-to-Itô drift matrix $M_{il} = \frac{1}{2}\sum_{j=1}^d C_{ijjl} = 0$ vanishes identically.*
   - *For every $p \in \mathbb{R}$, $\mathbb{E}|B(t)|^p = |B(0)|^p e^{\gamma_p^{\mathrm{loc}} t}$ with exact moment growth rate and almost-sure Furstenberg–Khasminskii Lyapunov exponent*
     $$\gamma_p^{\mathrm{loc}} = \frac{d - 1}{2}\sigma^2\,p(p + d), \qquad \lambda_1^{\mathrm{loc}} = \left.\frac{d}{dp}\gamma_p^{\mathrm{loc}}\right|_{p=0} = \frac{d(d - 1)}{2}\sigma^2.$$
   - *There is a strict universal intermittency gap*
     $$\frac{\gamma_2^{\mathrm{loc}}}{2} - \lambda_1^{\mathrm{loc}} = (d - 1)\sigma^2 > 0, \qquad \frac{\lambda_1^{\mathrm{loc}}}{\gamma_2^{\mathrm{loc}}/2} = \frac{d}{d + 2}.$$
   - *In $d = 3$, matching total gradient variance $\sum_{i,j} C_{ijij} = 30\sigma^2$ to the PC-90871 variance $2 G_N$ gives $\sigma^2 = \frac{1}{15}G_N$, whence $\gamma_2^{\mathrm{loc}} = \frac{2}{3}G_N$ (matching Theorem 1 at $\eta = 0$), $\lambda_1^{\mathrm{loc}} = \frac{1}{5}G_N$, and $\frac{\gamma_2^{\mathrm{loc}}}{2} - \lambda_1^{\mathrm{loc}} = \frac{2}{15}G_N$. Adding isotropic damping $-\nu B\,dt$ creates an exact separation window $\nu \in (\frac{1}{5}G_N, \frac{1}{3}G_N)$ in which $\gamma_2 = \frac{2}{3}G_N - 2\nu > 0$ while $\lambda_1 = \frac{1}{5}G_N - \nu < 0$ (e.g. at $\nu = \frac{1}{4}G_N$, $\gamma_2 = \frac{1}{6}G_N > 0$ yet $\lambda_1 = -\frac{1}{20}G_N < 0$).*
3. *(Exact Rogachevskii–Kleeorin convexity dichotomy.) For any random cocycle whose moment exponent satisfies the product-ansatz formula $\mu(p) = \frac{1}{2}p(p - 1)\gamma_2$ ($\gamma_2 > 0$) on $(0, 2]$ [9], one has $\mu(1) = 0$, $\mu(p) < 0$ for all $p \in (0, 1)$, and $\lambda_1 \le \lim_{p \downarrow 0} \mu(p)/p = -\frac{1}{2}\gamma_2 < 0$, strictly opposite in sign to the local smooth Batchelor limit $\lim_{p \downarrow 0}\gamma_p^{\mathrm{loc}}/p = +\frac{3}{5}(\frac{1}{2}\gamma_2^{\mathrm{loc}}) > 0$.*

### Proof of Theorem 3

**Part 1.** By the cocycle property $\|\Phi^N_\eta(t + s)\| \le \|\Phi^N_\eta(t + s, t)\|\,\|\Phi^N_\eta(t)\|$ and independence and stationarity of increments of $W^N$, the function $f_p(t) := \log\mathbb{E}\|\Phi^N_\eta(t)\|^p$ is subadditive: $f_p(t + s) \le f_p(t) + f_p(s)$. By Fekete's lemma, $\mu_{N,\eta}(p) = \lim_{t\to\infty} f_p(t)/t = \inf_{t > 0} f_p(t)/t$ exists. For any $0 < p_1 < p_2$ and $\theta \in (0, 1)$, Hölder's inequality gives $\mathbb{E}[X^{\theta p_1 + (1-\theta)p_2}] \le (\mathbb{E}[X^{p_1}])^\theta (\mathbb{E}[X^{p_2}])^{1-\theta}$, so $f_p(t)$ and hence $\mu_{N,\eta}(p)$ is convex in $p > 0$. Likewise, Lyapunov's inequality $(\mathbb{E}[X^p])^{1/p} \le (\mathbb{E}[X^q])^{1/q}$ for $0 < p \le q$ implies $\mu_{N,\eta}(p)/p \le \mu_{N,\eta}(q)/q$. Finally, Jensen's inequality gives $\frac{1}{t}\mathbb{E}\log\|\Phi^N_\eta(t)\| \le \frac{1}{pt}\log\mathbb{E}\|\Phi^N_\eta(t)\|^p$ for every $p > 0$, so taking $t \to \infty$ yields $\lambda_N(\xi, \eta) \le \mu_{N,\eta}(p)/p$ for all $p > 0$, and $\mu_{N,\eta}(2) \le \gamma_{2,N}(\xi, \eta)$ follows from the Hilbert–Schmidt splitting in Theorem 1.

**Part 2.** Let $C_{ijkl} = \sigma^2((d+1)\delta_{ik}\delta_{jl} - \delta_{ij}\delta_{kl} - \delta_{il}\delta_{jk})$. Incompressibility holds because $\sum_{i=1}^d C_{iikl} = \sigma^2((d+1)\delta_{kl} - d\delta_{kl} - \delta_{kl}) = 0$. The Stratonovich-to-Itô drift matrix is
$$M_{il} = \frac{1}{2}\sum_{j=1}^d C_{ijjl} = \frac{\sigma^2}{2}\sum_{j=1}^d \bigl((d+1)\delta_{ij}\delta_{jl} - \delta_{ij}\delta_{jl} - \delta_{il}\delta_{jj}\bigr) = \frac{\sigma^2}{2}\bigl((d+1) - 1 - d\bigr)\delta_{il} = 0.$$
Thus $dB_i = \sum_j B_j\,dA_{ij}$ in Itô form with quadratic covariation $d\langle B_i, B_k\rangle = \sum_{j,l} C_{ijkl} B_j B_l\,dt$. By $SO(d)$-invariance, it suffices to evaluate the generator $\mathcal{G}$ on $f(B) = |B|^p$ at $B = e_1 = (1, 0, \dots, 0)$, where $\partial_i\partial_k |B|^p|_{e_1} = p\delta_{ik} + p(p - 2)\delta_{i1}\delta_{k1}$. Using $C_{1111} = (d - 1)\sigma^2$ and $\sum_{i=1}^d C_{i1i1} = \sigma^2(d(d+1) - 1 - 1) = (d^2 + d - 2)\sigma^2 = (d - 1)(d + 2)\sigma^2$, Itô's formula gives
$$\begin{aligned}
\frac{\mathcal{G}(|B|^p)}{|B|^p}\Big|_{e_1} &= \frac{1}{2}\sum_{i,k=1}^d \bigl(p\delta_{ik} + p(p - 2)\delta_{i1}\delta_{k1}\bigr) C_{i1k1} \\
&= \frac{p}{2}(d - 1)(d + 2)\sigma^2 + \frac{p(p - 2)}{2}(d - 1)\sigma^2 = \frac{d - 1}{2}\sigma^2\,p(p + d) =: \gamma_p^{\mathrm{loc}}.
\end{aligned}$$
Hence $d(|B(t)|^p) = \gamma_p^{\mathrm{loc}}|B(t)|^p\,dt + dM_p(t)$ is an exact exponential martingale after scaling by $e^{-\gamma_p^{\mathrm{loc}} t}$, giving $\mathbb{E}|B(t)|^p = |B(0)|^p e^{\gamma_p^{\mathrm{loc}} t}$ for all $p \in \mathbb{R}$. Applying Itô's formula to $\log|B(t)|$ directly gives
$$d\log|B(t)| = \Bigl(\frac{1}{2}\sum_{i=1}^d C_{i1i1} - C_{1111}\Bigr)dt + d\tilde{M}(t) = \frac{d(d - 1)}{2}\sigma^2\,dt + d\tilde{M}(t),$$
where $d\langle \tilde{M}\rangle_t = C_{1111}\,dt = (d - 1)\sigma^2\,dt$ is constant. Thus $\log|B(t)|$ is Brownian motion with constant drift $\lambda_1^{\mathrm{loc}} = \frac{d(d-1)}{2}\sigma^2$ and variance $(d-1)\sigma^2 t$, so by the strong law of large numbers $\lim_{t\to\infty}\frac{1}{t}\log|B(t)| = \lambda_1^{\mathrm{loc}}$ almost surely. Substituting $p = 2$ gives $\frac{1}{2}\gamma_2^{\mathrm{loc}} = \frac{(d-1)(d+2)}{2}\sigma^2$, so $\frac{1}{2}\gamma_2^{\mathrm{loc}} - \lambda_1^{\mathrm{loc}} = (d - 1)\sigma^2$ and $\lambda_1^{\mathrm{loc}}/(\frac{1}{2}\gamma_2^{\mathrm{loc}}) = \frac{d}{d+2}$. Adding $-\nu B\,dt$ shifts $\gamma_p$ by $-p\nu$ and $\lambda_1$ by $-\nu$, yielding the stated separation window.

**Part 3.** Direct evaluation of $\mu(p) = \frac{1}{2}p(p - 1)\gamma_2$ gives $\mu(1) = 0$, $\mu(p) < 0$ on $(0, 1)$, and $\mu(p)/p = \frac{1}{2}(p - 1)\gamma_2 \to -\frac{1}{2}\gamma_2 < 0$ as $p \downarrow 0$, which by Part 1 forces $\lambda_1 \le -\frac{1}{2}\gamma_2 < 0$. $\square$

---

## 5. Theorem 4: Exact Stochastic Zel'dovich 2D-Flow Anti-Dynamo Theorem and Exact $O_h$ Cubic-Symmetry Anisotropy Defect of $W^N$

**Theorem 4.**
1. *(Exact Stochastic Zel'dovich Anti-Dynamo Theorem on $\mathbb{T}^3$.) Restrict the PC-90871 white-in-time velocity to planar horizontal modes ($k_3 = 0$, $e(k) = (-k_2, k_1, 0)/|k|$, so $v_3 \equiv 0$ and $\partial_3 v \equiv 0$). Then for every $N \ge 1$, $\xi \in (0, 2)$, $\eta > 0$, and every $B_0 \in H$:*
   - *The vertical component $B_3$ satisfies the exact pathwise dissipation identity*
     $$\frac{d}{dt}\|B_3(t)\|_{L^2}^2 = -2\eta\|\nabla B_3(t)\|_{L^2}^2 \le -2\eta\|B_3(t)\|_{L^2}^2 \quad \text{a.s.},$$
     *with zero Itô energy production, hence $\|B_3(t)\|_{L^2} \le e^{-\eta t}\|B_3(0)\|_{L^2}$ almost surely.*
   - *On the 2D-invariant subspace $\{B \in H : \partial_3 B = 0\}$, writing $(B_1, B_2) = (\partial_2 A, -\partial_1 A)$ with zero-mean scalar flux function $A \in H^1(\mathbb{T}^2)$, $A$ satisfies the exact pathwise identity*
     $$\frac{d}{dt}\|A(t)\|_{L^2}^2 = -2\eta\|\nabla A(t)\|_{L^2}^2 = -2\eta\|B_\perp(t)\|_{L^2}^2 \quad \text{a.s.},$$
     *whence $\|A(t)\|_{L^2} \le e^{-\eta t}\|A(0)\|_{L^2}$ and $\int_T^\infty \|B_\perp(t)\|_{L^2}^2\,dt \le \frac{1}{2\eta}e^{-2\eta T}\|A(0)\|_{L^2}^2$ almost surely for all $T \ge 0$, ruling out any dynamo on the 2D sector.*
2. *(Exact $O_h$ cubic-symmetry tensor decomposition and anisotropy defect of $W^N$.) For every $N \ge 1$ and $\xi \in (0, 2)$, the velocity-gradient covariance tensor $T^{(N)}_{ijkl} := \mathbb{E}[\partial_j W^N_i(0, 1)\partial_l W^N_k(0, 1)] = \sum_{k \in B_N} |k|^{-3-\xi} P^k_{ik} k_j k_l$ is completely determined by the two cubic lattice invariants*
   $$I_4(N, \xi) := \sum_{k \in B_N} |k|^{-5-\xi} k_1^4, \qquad I_{22}(N, \xi) := \sum_{k \in B_N} |k|^{-5-\xi} k_1^2 k_2^2,$$
   *satisfying the exact identity $3 I_4(N, \xi) + 6 I_{22}(N, \xi) = G_N(\xi)$. Exact $SO(3)$ isotropy holds if and only if the anisotropy defect $\Delta_{\mathrm{iso}}(N, \xi) := I_4(N, \xi) - 3 I_{22}(N, \xi)$ vanishes (equivalently $I_4/G_N = \frac{1}{5}$). For the PC-90871 cutoff $B_N$,*
   $$\Delta_{\mathrm{iso}}(1, \xi) = 2 \;\;(\forall \xi \in (0, 2)), \qquad \Delta_{\mathrm{iso}}(2, 1) = \frac{38}{27}, \qquad \Delta_{\mathrm{iso}}(3, 1) = \frac{51677}{48600},$$
   *showing maximal anisotropy at $N = 1$ ($I_{22}(1) = 0$, $I_4(1)/G_1 = \frac{1}{3}$).*

### Proof of Theorem 4

**Part 1.** Since $v_3 \equiv 0$ and $\partial_3 v \equiv 0$, the third component of $\mathcal{L}_v B = (B \cdot \nabla)v - (v \cdot \nabla)B$ is simply $(\mathcal{L}_v B)_3 = -(v \cdot \nabla) B_3$, so $B_3$ obeys the pure Stratonovich passive-scalar advection-diffusion equation $dB_3 = \eta\Delta B_3\,dt - (dW^{N,\mathrm{2D}} \cdot \nabla)B_3 \circ$. Because $\nabla \cdot W^{N,\mathrm{2D}} = 0$, the operator $-(u \cdot \nabla)$ is skew-adjoint on $L^2(\mathbb{T}^3)$ for every smooth divergence-free $u$, so the Stratonovich advection term satisfies $\langle B_3, -(u \cdot \nabla) B_3\rangle = 0$ identically; by the Stratonovich chain rule,
$$d\|B_3(t)\|_{L^2}^2 = 2\eta\langle B_3, \Delta B_3\rangle\,dt = -2\eta\|\nabla B_3(t)\|_{L^2}^2\,dt \le -2\eta\|B_3(t)\|_{L^2}^2\,dt \quad \text{pathwise a.s.},$$
yielding $\|B_3(t)\|_{L^2} \le e^{-\eta t}\|B_3(0)\|_{L^2}$. On the 2D-invariant subspace $\partial_3 B = 0$, writing $B_\perp = \nabla \times (A e_3) = (\partial_2 A, -\partial_1 A, 0)$ with $\int_{\mathbb{T}^2} A = 0$, one has $\nabla \times (v \times \nabla \times (A e_3)) = \nabla \times (-(v \cdot \nabla A) e_3)$ whenever $v = (v_1(x_1, x_2), v_2(x_1, x_2), 0)$ is divergence-free. Thus $A$ obeys the exact same Stratonovich passive-scalar equation $dA = \eta\Delta A\,dt - (dW^{N,\mathrm{2D}} \cdot \nabla)A \circ$, giving $\frac{d}{dt}\|A(t)\|_{L^2}^2 = -2\eta\|\nabla A(t)\|_{L^2}^2 = -2\eta\|B_\perp(t)\|_{L^2}^2$ pathwise a.s. Integrating from $T$ to $\infty$ gives $\int_T^\infty \|B_\perp(t)\|_{L^2}^2\,dt \le \frac{1}{2\eta}\|A(T)\|_{L^2}^2 \le \frac{1}{2\eta}e^{-2\eta T}\|A(0)\|_{L^2}^2$ a.s.

**Part 2.** By $O_h$ symmetry (coordinate permutations and sign flips) of $B_N$, the sum $\sum_{k \in B_N} |k|^{-5-\xi} k_i k_j k_k k_l$ vanishes unless the indices $(i, j, k, l)$ occur in even multiplicities; it equals $I_4(N, \xi)$ when $i = j = k = l$ and $I_{22}(N, \xi)$ when the indices form two distinct pairs. Summing $(k_1^2 + k_2^2 + k_3^2)^2 = |k|^4$ over $B_N$ with weight $|k|^{-5-\xi}$ gives
$$G_N(\xi) = \sum_{k \in B_N} |k|^{-1-\xi} = \sum_{k \in B_N} |k|^{-5-\xi}(k_1^4 + k_2^4 + k_3^4 + 2 k_1^2 k_2^2 + 2 k_2^2 k_3^2 + 2 k_3^2 k_1^2) = 3 I_4(N, \xi) + 6 I_{22}(N, \xi).$$
Under $SO(3)$ isotropy, a totally symmetric 4-tensor is a scalar multiple of $\delta_{ij}\delta_{kl} + \delta_{ik}\delta_{jl} + \delta_{il}\delta_{jk}$, whose $(1,1,1,1)$ entry is $3$ times its $(1,1,2,2)$ entry, i.e., $I_4 = 3 I_{22}$ ($\Delta_{\mathrm{iso}} = 0$, $I_4/G_N = 1/5$). Direct exact rational summation over $B_1$ (6 axial modes), $B_2$ (32 modes), and $B_3$ (122 modes) yields the stated exact values. $\square$

---

## 6. Theorem 5: Unconditional Exact-Rational Periodic-Box Mean-Energy Dynamo at $N = 1$ via an 8-Orbit Loewner Sub-Eigenvector Certificate

**Theorem 5.** *Consider the exact PC-90871 periodic-box model on $\mathbb{T}^3$ at cutoff $N = 1$ (where $B_1 = \{\pm e_1, \pm e_2, \pm e_3\}$, $|k| = 1$ for all $k \in B_1$, $K_1 = 2$, and $G_1 = 6$, independent of $\xi \in (0, 2)$). Let $\Omega_8 := \{m \in \mathbb{Z}^3 \setminus \{0\} : \|m\|_\infty \le 2,\ |m|^2 \le 9\}$ (116 Fourier modes forming 8 $O_h$-orbits). Then there exists an explicit, $O_h$-symmetric, finitely supported family of exact rational solenoidal symmetric $3 \times 3$ matrices $\{C(m)\}_{m \in \Omega_8}$ (constructed by projecting the 8 integer seed matrices in Table 1 onto $m^\perp$ via $C(m) = P^m M_{\mathrm{raw}}(m) P^m$) such that:*
1. *For every $m \in \Omega_8$, $C(m) = C(m)^T$, $C(m) m = 0$, $\operatorname{tr}(C(m)) > 0$, and $s_2(C(m)) > 0$ (strictly positive definite on $m^\perp$).*
2. *For every $m \in \Omega_8$, the residual matrix $D(m) := (\mathcal{K}_{1,0} C)(m) - \frac{3}{20} C(m)$ satisfies $D(m) = D(m)^T$, $D(m) m = 0$, $\operatorname{tr}(D(m)) > 0$, and $s_2(D(m)) > 0$, hence $(\mathcal{K}_{1,0} C)(m) \succeq \frac{3}{20} C(m)$ in Loewner order.*
3. *Consequently, for every $\xi \in (0, 2)$ and every $\eta \in (0, \frac{1}{120})$, the exact PC-90871 $N = 1$ periodic-box flow is unconditionally a mean-energy dynamo with*
   $$\gamma_{2,1}(\xi, \eta) \ge \frac{3}{20} - 18\eta > 0.$$
   *Combined with Theorem 1 ($\gamma_{2,1}(\xi, \eta) \le 4 - 2\eta$), the exact critical resistivity $\eta_c^{(2)}(1)$ for second-moment growth at $N = 1$ is unconditionally bracketed by*
   $$\frac{1}{120} \le \eta_c^{(2)}(1) \le 2.$$

| $O_h$ orbit rep $m$ | $|m|^2$ | Orbit size | Seed matrix $(M_{11}, M_{22}, M_{33}, M_{12}, M_{13}, M_{23})$ |
| --- | --- | --- | --- |
| $(1, 0, 0)$ | $1$ | $6$ | $(0, 5000, 5000, 0, 0, 0)$ |
| $(1, 1, 0)$ | $2$ | $12$ | $(2893, 2893, 4668, -2893, 0, 0)$ |
| $(1, 1, 1)$ | $3$ | $8$ | $(3119, 3119, 3119, -1560, -1560, -1560)$ |
| $(2, 0, 0)$ | $4$ | $6$ | $(0, 2595, 2595, 0, 0, 0)$ |
| $(2, 1, 0)$ | $5$ | $24$ | $(598, 2393, 2259, -1196, 0, 0)$ |
| $(2, 1, 1)$ | $6$ | $24$ | $(860, 1938, 1938, -860, -860, -218)$ |
| $(2, 2, 0)$ | $8$ | $12$ | $(985, 985, 1170, -985, 0, 0)$ |
| $(2, 2, 1)$ | $9$ | $24$ | $(786, 786, 926, -670, -231, -231)$ |

### Proof of Theorem 5

**Step 1 (Exact rational Loewner verification on $\Omega_8$).** For any real symmetric $3 \times 3$ matrix $A$ satisfying $A m = 0$ ($m \neq 0$), $0$ is an eigenvalue of $A$ with eigenvector $m$, so its characteristic polynomial is $\det(x I - A) = x\bigl(x^2 - \operatorname{tr}(A) x + s_2(A)\bigr)$, where $s_2(A) := A_{11}A_{22} + A_{22}A_{33} + A_{33}A_{11} - A_{12}^2 - A_{23}^2 - A_{13}^2$. Therefore, $A$ is strictly positive definite on $m^\perp$ (and positive semidefinite on $\mathbb{R}^3$) if and only if $\operatorname{tr}(A) > 0$ and $s_2(A) > 0$. Setting $C(m) = P^m M_{\mathrm{raw}}(m) P^m$ for the 8 orbit representatives in Table 1 and extending to all 116 modes of $\Omega_8$ by $O_h$ equivariance ($C(O m) = O C(m) O^T$), exact rational arithmetic (`verify_certificate.py`, checks P15–P16) verifies for all 116 modes $m \in \Omega_8$ that $C(m) = C(m)^T$, $C(m)m = 0$, $\operatorname{tr}(C(m)) > 0$, $s_2(C(m)) > 0$, and that $D(m) = (\mathcal{K}_{1,0} C)(m) - \frac{3}{20} C(m)$ satisfies $D(m) = D(m)^T$, $D(m)m = 0$, $\operatorname{tr}(D(m)) > 0$, and $s_2(D(m)) > 0$. Hence $(\mathcal{K}_{1,0} C)(m) \succeq \frac{3}{20} C(m)$ for all $m \in \Omega_8$.

**Step 2 (Zero-truncation-error extension to all of $\mathbb{Z}^3 \setminus \{0\}$ and $\eta > 0$).** Extend $C$ by $C(m) := 0$ for all $m \notin \Omega_8$. For every $m \in \Omega_8$, $|m|^2 \le 9$, so
$$(\mathcal{K}_{1,\eta} C)(m) = (\mathcal{K}_{1,0} C)(m) - 2\eta|m|^2 C(m) \succeq \Bigl(\frac{3}{20} - 18\eta\Bigr) C(m).$$
For every $m \notin \Omega_8$, $C(m) = 0$ and $C(m - k) \succeq 0$ for all $k \in B_1$; by complete positivity of $\mathcal{J}_k$ (Theorem 2),
$$(\mathcal{K}_{1,\eta} C)(m) = \sum_{k \in B_1} \mathcal{J}_k(m, C(m - k)) \succeq 0 = \Bigl(\frac{3}{20} - 18\eta\Bigr) C(m).$$
Let $\mathcal{K}_{1,\eta}^{(\Omega_8)}$ be the finite-dimensional Dirichlet truncation of $\mathcal{K}_{1,\eta}$ to $\Omega_8$ (zero outside $\Omega_8$). Because $\mathcal{K}_{1,\eta}^{(\Omega_8)} = A^{(\Omega_8)} + \mathcal{J}^{(\Omega_8)}$ has diagonal $A^{(\Omega_8)}$ and completely positive off-diagonal $\mathcal{J}^{(\Omega_8)}$, its matrix exponential preserves the Loewner PSD cone and satisfies $e^{t \mathcal{K}_{1,\eta}^{(\Omega_8)}} C \succeq e^{(\frac{3}{20} - 18\eta)t} C$ for all $t \ge 0$. Furthermore, because the omitted couplings $\mathcal{J} - \mathcal{J}^{(\Omega_8)}$ are completely positive, the full semigroup on $\ell^1(\mathbb{Z}^3 \setminus \{0\}; \mathrm{Sym}_3^+)$ dominates the Dirichlet truncation monotonically:
$$e^{t \mathcal{K}_{1,\eta}} C \succeq e^{t \mathcal{K}_{1,\eta}^{(\Omega_8)}} C \succeq e^{(\frac{3}{20} - 18\eta)t} C \qquad \forall t \ge 0.$$

**Step 3 (From Fourier covariance to deterministic initial field in $H$).** Construct a statistically homogeneous real Gaussian initial field $B_0 \in H$ independent of $W^1$ by setting $\hat{B}_m(0) = C(m)^{1/2} Z_m$ for $m \in \Omega_8$ (with $\hat{B}_{-m}(0) = \overline{\hat{B}_m(0)}$ and independent standard complex Gaussians $Z_m$ on one half of $\Omega_8$, zero outside $\Omega_8$). Then $\mathbb{E}[B_0] = 0$, $\nabla \cdot B_0 = 0$ (since $C(m) m = 0$), and $\mathbb{E}[\hat{B}_m(0)\hat{B}_{m'}(0)^*] = \delta_{m,m'} C(m)$. By Theorem 2 and Parseval's identity,
$$\mathbb{E}\|\Phi^1_\eta(t) B_0\|_H^2 = (2\pi)^3 \sum_{m \neq 0} \operatorname{tr}\bigl((e^{t\mathcal{K}_{1,\eta}} C)(m)\bigr) \ge e^{(\frac{3}{20} - 18\eta)t}\,\mathbb{E}\|B_0\|_H^2 \qquad \forall t \ge 0.$$
Decomposing each $C(m) = \sum_{\tau=1}^2 \mu_{m,\tau} v_{m,\tau} v_{m,\tau}^T$ expresses $\mathbb{E}\|\Phi^1_\eta(t) B_0\|_H^2$ as a finite positive linear combination of $\mathbb{E}\|\Phi^1_\eta(t)\psi_{m,\tau}\|_H^2$ over the at most $232$ deterministic real Fourier modes $\psi_{m,\tau} \in H$ supported in $\Omega_8$. By the pigeonhole principle, at least one deterministic mode $\psi_{m,\tau} \in H$ satisfies $\limsup_{t\to\infty}\frac{1}{t}\log\mathbb{E}\|\Phi^1_\eta(t)\psi_{m,\tau}\|_H^2 \ge \frac{3}{20} - 18\eta$, proving $\gamma_{2,1}(\xi, \eta) \ge \frac{3}{20} - 18\eta > 0$ for all $0 < \eta < \frac{1}{120}$. Combining with Theorem 1 ($\gamma_{2,1}(\xi, \eta) \le \frac{2}{3}G_1 - 2\eta = 4 - 2\eta$) yields $\frac{1}{120} \le \eta_c^{(2)}(1) \le 2$. $\square$

---

## 7. References

Only references present in the PC-90871 problem statement are cited:
- [2] D. Vincenzi, "The Kraichnan–Kazantsev dynamo", *J. Stat. Phys.* **106**, 1073–1091 (2002), arXiv:physics/0106090.
- [4] S. Boldyrev, F. Cattaneo, "Magnetic-field generation in Kolmogorov turbulence", *Phys. Rev. Lett.* **92**, 144501 (2004), arXiv:astro-ph/0310780.
- [5] F. Rincon, "Dynamo theories", *J. Plasma Phys.* **85**, 205850401 (2019), arXiv:1903.07829.
- [6] K. Seshasayanan, F. Pétrélis, "Growth rate distribution and intermittency in kinematic turbulent dynamos: which moment predicts the dynamo onset?", *Europhys. Lett.* **122**, 64004 (2018), arXiv:1809.01877.
- [7] M. Chertkov, G. Falkovich, I. Kolokolov, M. Vergassola, "Small-scale turbulent dynamo", *Phys. Rev. Lett.* **83**, 4065–4068 (1999), arXiv:chao-dyn/9906030.
- [9] I. Rogachevskii, N. Kleeorin, "Intermittency and anomalous scaling for magnetic fluctuations", *Phys. Rev. E* **56**, 417–426 (1997).
- [10] P. H. Baxendale, B. L. Rozovskii, "Kinematic dynamo and intermittence in a turbulent flow", *Geophys. Astrophys. Fluid Dyn.* **73**, 33–60 (1993).
