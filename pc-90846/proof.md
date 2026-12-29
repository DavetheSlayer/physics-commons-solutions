# PC-90846: Variational, Fock-Space Spectral, and Phonon-Dispersion Theorems and an Exact Conditional Reduction for Lattice Electron Self-Trapping

## 1. Model, Notation, and Honest Scope

We study the exact infinite-lattice electron--phonon model of Physics Commons problem **PC-90846** (Issue `#6884`).
On the three-dimensional simple cubic lattice $\mathbb{Z}^3$, let $\langle x,y\rangle$ denote unordered nearest-neighbour pairs and let the discrete Laplacian be
$$(-\Delta_{\mathbb{Z}^3} \psi)_x = \sum_{|e|=1} (\psi_x - \psi_{x+e}) = 6\psi_x - \sum_{|e|=1} \psi_{x+e},$$
where $|e|=1$ runs over the six unit lattice vectors $\{\pm e_1, \pm e_2, \pm e_3\}$.
For dispersion parameter $\kappa > 0$ (with $\kappa = 0$ also included where stated for comparison), define the positive definite elastic operator $D = I + \kappa(-\Delta_{\mathbb{Z}^3})$ on $\ell^2(\mathbb{Z}^3)$, with quadratic form
$$\langle q, D q \rangle = \sum_{x \in \mathbb{Z}^3} q_x^2 + \kappa \sum_{\langle x,y\rangle} (q_x - q_y)^2.$$
In Fourier space on the Brillouin zone $\mathbb{T}^3 = (-\pi, \pi]^3$ with normalized Haar measure $\frac{dp}{(2\pi)^3}$,
$$\mathcal{E}(p) := 2\sum_{j=1}^3 (1 - \cos p_j) \in [0, 12], \qquad \omega(p) := \bigl(1 + \kappa \mathcal{E}(p)\bigr)^{1/2} \in \bigl[1, \sqrt{1 + 12\kappa}\bigr].$$

At total momentum $0$, in the Lee--Low--Pines frame of the electron, the Hamiltonian acts on the symmetric bosonic Fock space $\mathcal{F} = \bigoplus_{n=0}^{\infty} \mathcal{F}^{(n)}$ over $L^2(\mathbb{T}^3)$, with canonical commutation relations $[a_p, a_{p'}^*] = \delta(p - p')$, as
$$H_\varepsilon = \varepsilon d\Gamma(\omega) - \sum_{|e|=1} e^{i e \cdot P} - \alpha q_0, \qquad H_\varepsilon + 6 = H_0 - \alpha q_0,$$
where
$$H_0 := \varepsilon d\Gamma(\omega) + \mathcal{E}(P), \qquad P := \int_{\mathbb{T}^3} p\, a_p^* a_p\, dp, \qquad q_0 := a(g_\varepsilon) + a^*(g_\varepsilon),$$
$$g_\varepsilon(p) := \frac{1}{(2\pi)^{3/2}} \sqrt{\frac{\varepsilon}{2\omega(p)}}, \qquad \|g_\varepsilon\|_{L^2(\mathbb{T}^3)}^2 = \frac{\varepsilon}{2} I_1(\kappa), \qquad I_1(\kappa) := \int_{\mathbb{T}^3} \frac{dp}{(2\pi)^3 \omega(p)}.$$
Here $\Omega \in \mathcal{F}^{(0)}$ is the Fock vacuum (free electron at the band bottom, zero phonons), and the survival lifetime is
$$T(\varepsilon) := \inf\bigl\{ t > 0 : |\langle \Omega, e^{-itH_\varepsilon} \Omega \rangle|^2 \le \tfrac12 \bigr\} \in (0, \infty], \qquad \inf \emptyset = \infty.$$

For real $q \in \ell^2(\mathbb{Z}^3)$, the electronic tight-binding Hamiltonian is $(h(q)\psi)_x = -\sum_{|e|=1}\psi_{x+e} - \alpha q_x \psi_x$ on $\ell^2(\mathbb{Z}^3)$, so $h(q) + 6 = -\Delta_{\mathbb{Z}^3} - \alpha \operatorname{diag}(q)$, and the adiabatic potential is
$$U(q) := \tfrac12 \langle q, D q \rangle + \inf \operatorname{spec} h(q) + 6.$$
The critical coupling is $\alpha_c(\kappa) := \inf\{\alpha > 0 : \inf_{q \in \ell^2(\mathbb{Z}^3)} U(q) < 0\}$, and for $\alpha > \alpha_c(\kappa)$ the tunnelling action is
$$S(\alpha, \kappa) := \inf_{\gamma} \int_0^1 \sqrt{2\max(U(\gamma(s)), 0)}\, \|\dot\gamma(s)\|_{\ell^2}\, ds,$$
over absolutely continuous paths $\gamma : [0,1] \to \ell^2(\mathbb{Z}^3)$ with $\gamma(0) = 0$, $\gamma(1) \ne 0$, and $U(\gamma(1)) \le 0$.

**Honest Scope.** The full Task ($\lim_{\varepsilon \to 0^+} \varepsilon \log T(\varepsilon) = 2S(\alpha,\kappa)$ for all $\kappa > 0$ and continuity points $\alpha > \alpha_c(\kappa)$) and Milestones 1--2 remain open. We prove five self-contained theorems (Theorems 1--5, which do not depend on Inputs A and B of Theorem 6) establishing exact variational, barrier-action, Fock-space spectral, supercritical quasimode-lifetime, and phonon-kinematic / resonant-breather results for the exact PC-90846 model, followed by an Exact Conditional Reduction Theorem (Theorem 6) isolating analytical/spectral inputs that, if established, would settle the Task.

**Revision 2 (2026-12-28).** In answer to the maintainer review: the proof of Theorem 2, Part 4 is repaired on the full stated range using the exact tent values and an exact polynomial certificate (the earlier floor step was false); Theorem 6 now states the window condition $E_{\mathrm{in}} \in I_\varepsilon$ as an explicit hypothesis (Input B, item 3), and a positivity claim for $\Gamma$ in its proof is restricted to the shrunk window where it is actually used. See `REVISIONS.md`.

---

## 2. Theorem 1: Dual Pekar Principle, Discrete Loomis--Whitney Sobolev Constants, and Sharp Scaling of $\alpha_c(\kappa)$

### Lemma 1.1 (Exact Discrete 3D Loomis--Whitney Sobolev Inequalities)
For every $\psi \in \ell^2(\mathbb{Z}^3)$:
$$\|\psi\|_{\ell^3(\mathbb{Z}^3)}^4 \le \frac{1}{3} \|\psi\|_{\ell^2(\mathbb{Z}^3)}^2 \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle, \qquad \|\psi\|_{\ell^6(\mathbb{Z}^3)}^2 \le \frac{4}{3} \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle.$$

**Proof.** By density of finitely supported functions in $\ell^2(\mathbb{Z}^3)$, assume $\psi$ has finite support. For any finitely supported $v : \mathbb{Z}^3 \to [0, \infty)$ and any $x = (x_1, x_2, x_3) \in \mathbb{Z}^3$, telescoping from $-\infty$ and from $+\infty$ along coordinate $1$ yields
$$v(x) = \sum_{k=-\infty}^{x_1-1} \bigl(v(k+1,x_2,x_3) - v(k,x_2,x_3)\bigr) \le \sum_{k=-\infty}^{x_1-1} |v(k+1,x_2,x_3) - v(k,x_2,x_3)|,$$
$$v(x) = \sum_{k=x_1}^{\infty} \bigl(v(k,x_2,x_3) - v(k+1,x_2,x_3)\bigr) \le \sum_{k=x_1}^{\infty} |v(k+1,x_2,x_3) - v(k,x_2,x_3)|.$$
Adding the two inequalities gives $v(x) \le B_1(x_2, x_3) := \frac12 \sum_{k \in \mathbb{Z}} |v(k+1,x_2,x_3) - v(k,x_2,x_3)|$, and analogously $v(x) \le B_2(x_1,x_3)$ and $v(x) \le B_3(x_1,x_2)$. Taking the geometric mean of the three bounds and applying Cauchy--Schwarz first in $x_1$ and then in $(x_2, x_3)$ yields the discrete Loomis--Whitney inequality:
$$\sum_{x \in \mathbb{Z}^3} v(x)^{3/2} \le \sum_{x_2, x_3} B_1(x_2,x_3)^{1/2} \left(\sum_{x_1} B_2(x_1,x_3)\right)^{1/2} \left(\sum_{x_1} B_3(x_1,x_2)\right)^{1/2} \le \left(\sum B_1\right)^{1/2} \left(\sum B_2\right)^{1/2} \left(\sum B_3\right)^{1/2}.$$

1. Set $v(x) = |\psi(x)|^2$. Using $\bigl||a|^2 - |b|^2\bigr| \le |a - b|(|a| + |b|)$, $(|a|+|b|)^2 \le 2(|a|^2 + |b|^2)$, and Cauchy--Schwarz:
$$2\sum_{x_2,x_3} B_1(x_2,x_3) = \sum_{x \in \mathbb{Z}^3} \bigl||\psi(x+e_1)|^2 - |\psi(x)|^2\bigr| \le \|\partial_1 \psi\|_{\ell^2} \left(\sum_x 2(|\psi(x+e_1)|^2 + |\psi(x)|^2)\right)^{1/2} = 2\|\partial_1 \psi\|_{\ell^2}\|\psi\|_{\ell^2},$$
where $(\partial_j \psi)_x := \psi(x+e_j) - \psi(x)$. Thus $\sum B_j \le \|\partial_j \psi\|_{\ell^2}\|\psi\|_{\ell^2}$. By AM--GM on the three directions,
$$\|\psi\|_{\ell^3}^3 \le \|\psi\|_{\ell^2}^{3/2} \left(\prod_{j=1}^3 \|\partial_j \psi\|_{\ell^2}^2\right)^{1/4} \le \|\psi\|_{\ell^2}^{3/2} \left(\frac{\sum_{j=1}^3 \|\partial_j \psi\|_{\ell^2}^2}{3}\right)^{3/4} = 3^{-3/4}\|\psi\|_{\ell^2}^{3/2}\langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle^{3/4}.$$
Raising both sides to the $4/3$ power gives $\|\psi\|_{\ell^3}^4 \le \frac13 \|\psi\|_{\ell^2}^2 \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle$.

2. Set $v(x) = |\psi(x)|^4$. For $a, b \ge 0$, $(a+b)(a^2+b^2) = a^3 + b^3 + ab(a+b) \le 2(a^3 + b^3)$ since $a^3 + b^3 - ab(a+b) = (a-b)^2(a+b) \ge 0$. Hence $\bigl||a|^4 - |b|^4\bigr| \le 2|a-b|(|a|^3 + |b|^3)$, and Cauchy--Schwarz gives
$$2\sum B_j \le 2\|\partial_j \psi\|_{\ell^2} \left(\sum_x 2(|\psi(x+e_j)|^6 + |\psi(x)|^6)\right)^{1/2} = 4\|\partial_j \psi\|_{\ell^2}\|\psi\|_{\ell^6}^3,$$
so $\sum B_j \le 2\|\partial_j \psi\|_{\ell^2}\|\psi\|_{\ell^6}^3$. By Loomis--Whitney and AM--GM,
$$\|\psi\|_{\ell^6}^6 \le 2^{3/2} \|\psi\|_{\ell^6}^{9/2} \left(\frac{\langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle}{3}\right)^{3/4} \implies \|\psi\|_{\ell^6}^{3/2} \le \left(\frac{4}{3}\right)^{3/4} \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle^{3/4},$$
which raises to the $4/3$ power as $\|\psi\|_{\ell^6}^2 \le \frac43 \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle$. $\square$

### Theorem 1 (Dual Pekar Principle and Sharp Two-Sided Scaling of $\alpha_c(\kappa)$)
For every $\kappa \ge 0$ and $\alpha > 0$:
1. **(Exact Dual Pekar Variational Identity)**
   $$\inf_{q \in \ell^2(\mathbb{Z}^3)} U(q) = \inf_{\|\psi\|_{\ell^2}=1} \left( \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle - \frac{\alpha^2}{2} \langle |\psi|^2, D^{-1} |\psi|^2 \rangle \right),$$
   where for each normalized $\psi \in \ell^2(\mathbb{Z}^3)$, the unique minimizer over $q$ is $q_*(\psi) = \alpha D^{-1}(|\psi|^2) \in \ell^2(\mathbb{Z}^3)$. Consequently,
   $$\alpha_c(\kappa)^2 = \inf_{\|\psi\|_{\ell^2}=1} \frac{2\langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle}{\langle |\psi|^2, D^{-1}|\psi|^2 \rangle}.$$
2. **(Exact Two-Sided Bounds and Asymptotic Scaling)** Let $J_3(\kappa) := \int_{\mathbb{T}^3} \frac{dp}{(2\pi)^3 (1 + \kappa \mathcal{E}(p))^3}$. Then for every $\kappa \ge 0$,
   $$\alpha_c(\kappa)^2 \ge \frac{6}{J_3(\kappa)^{1/3}} \ge 6 \max\left(1,\, \left(\frac{256}{\pi^2}\right)^{1/3} \sqrt{\kappa}\right) > 6 \max\left(1,\, \frac{29}{10}\sqrt{\kappa}\right),$$
   and
   $$\alpha_c(\kappa)^2 \le \min\left(\frac{12}{(D^{-1})_{00}},\; 250(1 + \sqrt{\kappa})\right) \le 12(1 + 6\kappa).$$
   In particular, $\alpha_c(\kappa) \asymp (1 + \kappa)^{1/4}$ uniformly for all $\kappa \ge 0$.
3. **(Monotonicity and Continuity)** The map $\kappa \mapsto \alpha_c(\kappa)$ is nondecreasing and continuous on $[0, \infty)$.
4. **(Exact Benchmark Certification)** Using the 7-site cubic-symmetric trial state $\psi_{1/10} \propto \delta_0 + \frac{1}{10}\sum_{|e|=1}\delta_e$ and finite Neumann partial sums of $D^{-1} = \frac{1}{1+6\kappa}\sum_{n=0}^{\infty} (\frac{\kappa}{1+6\kappa})^n A^n$, we certify in exact rational arithmetic that $\alpha_c(0.005)^2/2 < 5.6263 < 6$ and $\alpha_c(0.05)^2/2 < 7.0095 < 8$, proving $\inf U < 0$ at all three PC-90846 numerical benchmark points $(0.005, 6)$, $(0.005, 8)$, and $(0.05, 8)$.

**Proof.**
*Part 1.* By definition of $\inf\operatorname{spec} h(q)$,
$$\inf_{q \in \ell^2} U(q) = \inf_{q \in \ell^2} \inf_{\|\psi\|_{\ell^2}=1} \left(\frac12 \langle q, Dq \rangle - \alpha \langle q, |\psi|^2 \rangle + \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle\right).$$
Interchanging the two infima and completing the square using $D \ge I > 0$ gives
$$\frac12 \langle q, Dq \rangle - \alpha \langle q, |\psi|^2 \rangle = \frac12 \langle q - q_*(\psi), D(q - q_*(\psi)) \rangle - \frac{\alpha^2}{2}\langle |\psi|^2, D^{-1}|\psi|^2 \rangle,$$
with $q_*(\psi) = \alpha D^{-1}(|\psi|^2) \in \ell^2(\mathbb{Z}^3)$ (since $|\psi|^2 \in \ell^1 \subset \ell^2$ and $D^{-1}$ is bounded on $\ell^2$). Thus $\inf U < 0$ iff there exists $\|\psi\|_{\ell^2}=1$ with $\alpha^2 \langle |\psi|^2, D^{-1}|\psi|^2\rangle > 2\langle \psi, (-\Delta_{\mathbb{Z}^3})\psi\rangle$, yielding the formula for $\alpha_c(\kappa)^2$.

*Part 2 (Lower bound).* Let $f = |\psi|^2$ with $\|\psi\|_{\ell^2}=1$. By the Hausdorff--Young inequality on $\mathbb{Z}^3$ (Riesz--Thorin interpolation between $\|\hat{f}\|_{L^\infty(\mathbb{T}^3)} \le \|f\|_{\ell^1}$ and $\|\hat{f}\|_{L^2(\mathbb{T}^3)} = \|f\|_{\ell^2}$ with constant $1$), $\|\hat{f}\|_{L^3(\mathbb{T}^3)} \le \|f\|_{\ell^{3/2}(\mathbb{Z}^3)} = \|\psi\|_{\ell^3}^2$. Applying Hölder's inequality with exponents $(3/2, 3)$ in Fourier space and Lemma 1.1:
$$\langle f, D^{-1} f \rangle = \int_{\mathbb{T}^3} \frac{|\hat{f}(p)|^2}{1 + \kappa \mathcal{E}(p)}\,\frac{dp}{(2\pi)^3} \le \|\hat{f}\|_{L^3}^2 J_3(\kappa)^{1/3} \le \|\psi\|_{\ell^3}^4 J_3(\kappa)^{1/3} \le \frac{1}{3} J_3(\kappa)^{1/3} \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle.$$
Hence $\alpha_c(\kappa)^2 \ge 6 / J_3(\kappa)^{1/3}$. Trivially $J_3(\kappa) \le 1$. For $\kappa > 0$, using $1 - \cos p_j = 2\sin^2(p_j/2) \ge \frac{2}{\pi^2} p_j^2$ on $[-\pi, \pi]$ gives $\mathcal{E}(p) \ge \frac{4}{\pi^2}|p|^2$, so
$$J_3(\kappa) \le \int_{\mathbb{R}^3} \frac{dp}{(2\pi)^3 (1 + \frac{4\kappa}{\pi^2}|p|^2)^3} = \frac{4\pi}{(2\pi)^3} \left(\frac{\pi}{2\sqrt{\kappa}}\right)^3 \int_0^\infty \frac{u^2\, du}{(1+u^2)^3} = \frac{1}{2\pi^2}\cdot\frac{\pi^3}{8\kappa^{3/2}}\cdot\frac{\pi}{16} = \frac{\pi^2}{256\,\kappa^{3/2}},$$
since $\int_0^\infty \frac{u^2 du}{(1+u^2)^3} = \int_0^{\pi/2} \sin^2\theta \cos^2\theta\, d\theta = \frac{\pi}{16}$. Since $\pi < 3.1416$, $256/\pi^2 > 25.93 > (2.9)^3 = 24.389$, giving the exact rational bound.

*Part 2 (Upper bound).* For any nonzero $f \in \ell^2(\mathbb{Z}^3)$, Cauchy--Schwarz on $\langle f, f \rangle = \langle D^{1/2}f, D^{-1/2}f \rangle$ yields the exact lower bound $\langle f, D^{-1} f \rangle \ge \|f\|_{\ell^2}^4 / \langle f, D f \rangle$. Testing $\psi = \delta_0$ gives $\alpha_c(\kappa)^2 \le 12/(D^{-1})_{00} \le 12(1+6\kappa)$. For general $\kappa > 0$, define for integer $L \ge 1$ the 1D discrete tent $t_L(n) = \max(0, L - |n|)$ and the normalized 3D product tent $\psi_L(x) = s_2(L)^{-3/2} \prod_{j=1}^3 t_L(x_j)$. Exact finite sums give:
$$s_2(L) = \sum_n t_L(n)^2 = \frac{L(2L^2+1)}{3}, \qquad s_4(L) = \sum_n t_L(n)^4 = \frac{L(6L^4 + 10L^2 - 1)}{15},$$
$$g_2(L) = \sum_n (t_L(n+1) - t_L(n))^2 = 2L, \qquad g_{4,\mathrm{sq}}(L) = \sum_n (t_L(n+1)^2 - t_L(n)^2)^2 = \frac{2L(4L^2-1)}{3}.$$
Hence $K(L) := \langle \psi_L, (-\Delta_{\mathbb{Z}^3})\psi_L \rangle = \frac{3 g_2(L)}{s_2(L)} = \frac{18}{2L^2+1} < \frac{9}{L^2}$. Letting $f_L = |\psi_L|^2$, we have
$$\|f_L\|_{\ell^2}^2 = \left(\frac{s_4(L)}{s_2(L)^2}\right)^3 = \left(\frac{3(6L^4 + 10L^2 - 1)}{5L(2L^2+1)^2}\right)^3 > \left(\frac{9}{10L}\right)^3 = \frac{729}{1000 L^3},$$
because $3(6L^4 + 10L^2 - 1) - \frac92(2L^2+1)^2 = 12L^2 - \frac{15}{2} \ge \frac92 > 0$ for all $L \ge 1$; and
$$\frac{\|\nabla f_L\|_{\ell^2}^2}{\|f_L\|_{\ell^2}^2} = \frac{3 g_{4,\mathrm{sq}}(L)}{s_4(L)} = \frac{30(4L^2 - 1)}{6L^4 + 10L^2 - 1} \le \frac{20}{L^2},$$
because $20(6L^4 + 10L^2 - 1) - 30L^2(4L^2 - 1) = 230L^2 - 20 > 0$ for all $L \ge 1$. Therefore
$$\alpha_c(\kappa)^2 \le \frac{2 K(L)}{\|f_L\|_{\ell^2}^2}\left(1 + \kappa \frac{\|\nabla f_L\|_{\ell^2}^2}{\|f_L\|_{\ell^2}^2}\right) < \frac{18}{L^2}\cdot\frac{1000 L^3}{729}\left(1 + \frac{20\kappa}{L^2}\right) = \frac{2000}{81}\left(L + \frac{20\kappa}{L}\right).$$
For $\kappa \le 1$, $L=1$ gives $\alpha_c(\kappa)^2 \le 12(1+6\kappa) \le 84 < 250(1+\sqrt{\kappa})$. For $\kappa > 1$, choosing $L = \lceil\sqrt{20\kappa}\rceil$ satisfies $\sqrt{20\kappa} \le L < \sqrt{20\kappa} + 1$, so $L + 20\kappa/L < 2\sqrt{20\kappa} + 1 < 10\sqrt{\kappa}$, yielding $\alpha_c(\kappa)^2 < \frac{20000}{81}\sqrt{\kappa} < 250(1+\sqrt{\kappa})$.

*Part 3.* For $0 \le \kappa_1 \le \kappa_2$, $D(\kappa_1) \le D(\kappa_2)$ implies $D(\kappa_2)^{-1} \le D(\kappa_1)^{-1}$, so $\alpha_c(\kappa_1) \le \alpha_c(\kappa_2)$. Moreover, for any $0 \le \kappa_1 < \kappa_2$, in Fourier space $(1 + \kappa_1 \mathcal{E}(p))/(1 + \kappa_2 \mathcal{E}(p)) \ge \frac{1 + 12\kappa_1}{1 + 12\kappa_2}$ (and for $\kappa_1 > 0$, $\ge \kappa_1/\kappa_2$), so $\frac{1+12\kappa_1}{1+12\kappa_2} D(\kappa_1)^{-1} \le D(\kappa_2)^{-1} \le D(\kappa_1)^{-1}$, which implies $\alpha_c(\kappa_1)^2 \le \alpha_c(\kappa_2)^2 \le \frac{1+12\kappa_2}{1+12\kappa_1} \alpha_c(\kappa_1)^2$. Thus $\kappa \mapsto \alpha_c(\kappa)$ is locally Lipschitz and hence continuous on $[0, \infty)$.

*Part 4.* Since $D = (1+6\kappa)I - \kappa A$ with $A \ge 0$ entrywise and $\|\frac{\kappa}{1+6\kappa} A\| = \frac{6\kappa}{1+6\kappa} < 1$, the Neumann series $D^{-1} = \frac{1}{1+6\kappa}\sum_{n=0}^\infty (\frac{\kappa}{1+6\kappa})^n A^n$ converges in operator norm and has strictly non-negative terms when paired with $f = |\psi_{1/10}|^2 \ge 0$. Truncating at $N=4$ ($\kappa=0.005$) and $N=6$ ($\kappa=0.05$) yields the certified rational upper bounds in `verify_certificate.py` (`P04`). $\square$

---

## 3. Theorem 2: Non-Negativity Reduction, Universal Action Lower Bound $S(\alpha,\kappa) \ge \frac{2}{3\alpha^4}$, Closed-Form Ray Upper Bound, and Large-$\alpha$ Scaling

### Theorem 2 (Exact Barrier Geometry and Two-Sided Action Bounds)
1. **(Non-Negativity Reduction and Monotonicity)** For every $q \in \ell^2(\mathbb{Z}^3)$, $U(|q|) \le U(q)$, where $|q|_x = |q_x|$. Moreover, for any absolutely continuous path $\gamma : [0,1] \to \ell^2(\mathbb{Z}^3)$, $|\gamma|$ is absolutely continuous with $\|\frac{d}{ds}|\gamma(s)|\|_{\ell^2} \le \|\dot\gamma(s)\|_{\ell^2}$ for a.e. $s \in [0,1]$. Consequently, the infimum defining $S(\alpha,\kappa)$ may be restricted to paths with $q \ge 0$; $\alpha \mapsto S(\alpha,\kappa)$ is nonincreasing on $(\alpha_c(\kappa), \infty)$; and $\kappa \mapsto S(\alpha,\kappa)$ is nondecreasing wherever $\alpha > \alpha_c(\kappa)$.
2. **(Exact Gagliardo--Nirenberg Potential Bound and Universal Action Lower Bound)** For every $q \in \ell^2(\mathbb{Z}^3)$, $\alpha > 0$, and $\kappa \ge 0$:
   $$\inf \operatorname{spec} h(q) + 6 \ge -\frac{1}{4} \alpha^4 \|q\|_{\ell^2}^4, \qquad U(q) \ge \frac{1}{2} \|q\|_{\ell^2}^2 - \frac{1}{4} \alpha^4 \|q\|_{\ell^2}^4.$$
   Consequently, for every $\kappa \ge 0$ and $\alpha > \alpha_c(\kappa)$:
   - every $q \ne 0$ with $U(q) \le 0$ satisfies $\|q\|_{\ell^2} \ge \sqrt{2}/\alpha^2$;
   - the barrier height satisfies $B(\alpha,\kappa) := \inf_\gamma \max_{s \in [0,1]} U(\gamma(s)) \ge \frac{1}{4\alpha^4}$;
   - the tunnelling action satisfies the universal exact lower bound
     $$S(\alpha, \kappa) \ge \frac{2}{3\alpha^4}.$$
3. **(Exact Closed-Form Convex-Secant Ray Upper Bound)** Let $q_1 \in \ell^2(\mathbb{Z}^3) \setminus \{0\}$ and $\psi \in \ell^2(\mathbb{Z}^3)$ with $\|\psi\|_{\ell^2} = 1$. Set $a := \frac12 \langle q_1, D q_1 \rangle > 0$, $K := \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle > 0$, and $b := \alpha \langle q_1, |\psi|^2 \rangle > 0$. Whenever $b^2 > 4 a K$, setting $t_0 := K/b$ and $t_1 := \frac{b - \sqrt{b^2 - 4aK}}{2a} \in (t_0, 2t_0)$ gives
   $$S(\alpha, \kappa) \le \|q_1\|_{\ell^2} \sqrt{2a}\, \frac{t_0(4 t_1 - t_0)}{6} < \frac{7}{6} \|q_1\|_{\ell^2} \sqrt{\langle q_1, D q_1 \rangle}\, \frac{K^2}{b^2}.$$
4. **(Discrete-Lattice Large-$\alpha$ Scaling Law; proof repaired in Revision 2)** For every fixed $\kappa \ge 0$ and all $\alpha$ satisfying $\alpha^2 \ge \frac{4000}{81}\max(1, \sqrt{20\kappa})$,
   $$\frac{2}{3\alpha^4} \le S(\alpha, \kappa) < \frac{19000}{\alpha^4}.$$

**Proof.**
*Part 1.* By the reverse triangle inequality, $| |q|_x - |q|_y | \le |q_x - q_y|$, so $\langle |q|, D|q| \rangle \le \langle q, Dq \rangle$. Similarly, for any normalized $\psi \in \ell^2(\mathbb{Z}^3)$, $\langle |\psi|, (-\Delta_{\mathbb{Z}^3})|\psi| \rangle \le \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle$ and $-\alpha \sum_x |q_x| |\psi_x|^2 \le -\alpha \sum_x q_x |\psi_x|^2$, so $\inf\operatorname{spec} h(|q|) \le \inf\operatorname{spec} h(q)$, proving $U(|q|) \le U(q)$. For an absolutely continuous path $\gamma$, each coordinate $\gamma_x$ is absolutely continuous with $|\frac{d}{ds}|\gamma_x(s)|| = |\dot\gamma_x(s)|$ a.e., so $\|\frac{d}{ds}|\gamma(s)|\|_{\ell^2} \le \|\dot\gamma(s)\|_{\ell^2}$ a.e. Thus replacing $\gamma$ by $|\gamma|$ does not increase the action functional and preserves $\gamma(0)=0$, $\gamma(1) \ne 0$, and $U(\gamma(1)) \le 0$. For $q \ge 0$, $h(q)$ is operator-nonincreasing in $\alpha$ and $D$ is operator-nondecreasing in $\kappa$, giving both monotonicities.

*Part 2.* For any normalized $\psi \in \ell^2(\mathbb{Z}^3)$, Hölder's inequality between $\ell^2$ and $\ell^6$ ($\frac14 = \frac{1/4}{2} + \frac{3/4}{6}$) and Lemma 1.1 give
$$\|\psi\|_{\ell^4}^2 \le \|\psi\|_{\ell^2}^{1/2} \|\psi\|_{\ell^6}^{3/2} \le \left(\frac{4}{3}\right)^{3/4} K^{3/4}, \qquad K := \langle \psi, (-\Delta_{\mathbb{Z}^3})\psi \rangle.$$
By Cauchy--Schwarz and Young's inequality $AB \le \frac34 A^{4/3} + \frac14 B^4$ with $A = (4/3)^{3/4} K^{3/4}$ and $B = \alpha \|q\|_{\ell^2}$:
$$\alpha \sum_x q_x |\psi_x|^2 \le \alpha \|q\|_{\ell^2} \|\psi\|_{\ell^4}^2 \le \left(\frac{4}{3}\right)^{3/4} K^{3/4} (\alpha \|q\|_{\ell^2}) \le K + \frac{1}{4} \alpha^4 \|q\|_{\ell^2}^4.$$
Rearranging gives $\langle \psi, (h(q)+6)\psi \rangle \ge -\frac14 \alpha^4 \|q\|_{\ell^2}^4$. Since $D \ge I$, $U(q) \ge \frac12 \|q\|_{\ell^2}^2 - \frac14 \alpha^4 \|q\|_{\ell^2}^4$.
For any admissible path $\gamma$, $r(s) := \|\gamma(s)\|_{\ell^2}$ is absolutely continuous with $r(0) = 0$, $r(1) \ge \sqrt{2}/\alpha^2$, and $|\dot{r}(s)| \le \|\dot\gamma(s)\|_{\ell^2}$ a.e. By intermediate value, $r(s)$ hits $r_* = 1/\alpha^2$, where $U(\gamma(s)) \ge \frac12 r_*^2 - \frac14 \alpha^4 r_*^4 = \frac{1}{4\alpha^4}$, proving $B(\alpha,\kappa) \ge \frac{1}{4\alpha^4}$. Let $s_1 = \inf\{s : r(s) = \sqrt{2}/\alpha^2\}$; then
$$\int_0^{s_1} \sqrt{2\max(U(\gamma(s)),0)}\,\|\dot\gamma(s)\|_{\ell^2}\, ds \ge \int_0^{\sqrt{2}/\alpha^2} \sqrt{r^2 - \tfrac12 \alpha^4 r^4}\, dr = \frac{1}{\alpha^4}\int_0^{\sqrt{2}} u\sqrt{1 - \tfrac12 u^2}\, du = \frac{2}{3\alpha^4}.$$

*Part 3.* Consider the straight-line path $\gamma(t) = t q_1$ for $t \in [0, t_1]$. For all $t \ge 0$, $U(t q_1) \le \frac12 t^2 \langle q_1, Dq_1 \rangle = a t^2$ (since $\inf\operatorname{spec} h(tq_1) + 6 \le 0$) and also $U(t q_1) \le a t^2 + K - b t$ (by testing $\psi$ in $h(tq_1)+6$). At $t = t_1$, $a t_1^2 - b t_1 + K = 0$, so $U(t_1 q_1) \le 0$. The two upper bounds cross at $t_0 = K/b \in (0, t_1)$. On $[0, t_0]$, $\int_0^{t_0} \sqrt{2a}\, t\, dt = \sqrt{2a}\, t_0^2 / 2$. On $[t_0, t_1]$, the convex quadratic $f(t) = a t^2 - b t + K$ satisfies $f(t_0) = a t_0^2$ and $f(t_1) = 0$, so by convexity $f(t) \le a t_0^2 \frac{t_1 - t}{t_1 - t_0}$, whence
$$\int_{t_0}^{t_1} \sqrt{2 f(t)}\, dt \le \sqrt{2a}\, t_0 \int_{t_0}^{t_1} \sqrt{\frac{t_1 - t}{t_1 - t_0}}\, dt = \frac{2}{3} \sqrt{2a}\, t_0 (t_1 - t_0).$$
Adding the two integrals and multiplying by $\|q_1\|_{\ell^2}$ gives $S(\alpha,\kappa) \le \|q_1\|_{\ell^2}\sqrt{2a}\,\frac{t_0(4t_1 - t_0)}{6}$. Since $t_1 = \frac{2K}{b + \sqrt{b^2 - 4aK}} < \frac{2K}{b} = 2t_0$, we have $4t_1 - t_0 < 7 t_0$.

*Part 4 (proof repaired in Revision 2).* Put $x := \frac{81}{4000}\alpha^2$ and $L := \lfloor x \rfloor$. The hypothesis $\alpha^2 \ge \frac{4000}{81}\max(1,\sqrt{20\kappa})$ says exactly that $x \ge 1$ and $20\kappa \le x^2$; hence $L \ge 1$ and $x \in [L, L+1)$. (The first version of this proof asserted $L \ge \sqrt{20\kappa}$ and hence $\langle f_L, Df_L\rangle \le 2\|f_L\|_{\ell^2}^2$. That step is false when $\sqrt{20\kappa}$ is not an integer: for $\kappa = 0.19$, $\alpha^2 = 96.3$ one gets $L = 1 < \sqrt{3.8}$ and $\langle f_1, Df_1\rangle = 2.14\,\|f_1\|_{\ell^2}^2$. The argument below does not use it; it works directly with the exact tent values.)

Take the 3D tent state $\psi_L$ and $q_1 = f_L = |\psi_L|^2$ from Theorem 1. With the polynomials $A_L := 3(6L^4 + 10L^2 - 1)$, $B_L := 5L(2L^2+1)^2$, $R_L := 4L^2 - 1$, the exact values from the proof of Theorem 1 are
$$F_L := \|f_L\|_{\ell^2}^2 = \Bigl(\frac{A_L}{B_L}\Bigr)^3, \qquad K_L := \langle \psi_L, (-\Delta_{\mathbb{Z}^3})\psi_L\rangle = \frac{18}{2L^2+1}, \qquad \langle f_L, Df_L\rangle = F_L(1 + \kappa r_L), \quad r_L := \frac{\|\nabla f_L\|_{\ell^2}^2}{\|f_L\|_{\ell^2}^2} = \frac{90 R_L}{A_L}.$$
In the notation of Part 3, $2a = F_L(1+\kappa r_L)$, $K = K_L$ and $b = \alpha F_L$.

(a) *Ray condition.* $b^2 > 4aK$ is equivalent to $\alpha^2 F_L > 2K_L(1+\kappa r_L)$. Since $\alpha^2 = \frac{4000}{81}x$ and $\kappa \le x^2/20$, it suffices that
$$\Phi_1(x) := \frac{4000x}{81}F_L - 2K_L\Bigl(1 + \frac{x^2 r_L}{20}\Bigr) > 0 \qquad \text{for all } x \in [L, L+1].$$
$\Phi_1$ is a concave quadratic in $x$, so it suffices to check $x = L$ and $x = L+1$. After multiplying by the positive factor $20 \cdot 81\, A_L B_L^3 (2L^2+1)$, these two conditions become $P_1(L) > 0$ and $P_2(L) > 0$ for explicit polynomials of degree $17$ with rational coefficients. Writing $L = 1 + m$, every coefficient of $P_1(1+m)$ and of $P_2(1+m)$ is nonnegative and the constant terms are positive, so $P_1(L), P_2(L) > 0$ for all $L \ge 1$. The expansion is computed in exact arithmetic by `verify_certificate.py` (check `P09`). In particular $U(tq_1) < 0$ for some $t > 0$, and the same holds for all slightly smaller $\alpha$, so $\alpha > \alpha_c(\kappa)$ and $S(\alpha,\kappa)$ is defined.

(b) *The bound.* By Part 3, with $\|q_1\|_{\ell^2}\sqrt{\langle q_1, Dq_1\rangle} = F_L\sqrt{1+\kappa r_L}$,
$$S(\alpha,\kappa) < \frac{7}{6}\,\frac{\sqrt{1+\kappa r_L}\,K_L^2}{\alpha^2 F_L},$$
so $S(\alpha,\kappa) < \frac{19000}{\alpha^4}$ follows from $\alpha^2\sqrt{1+\kappa r_L} \le \frac{114000\,F_L}{7K_L^2}$. The left side increases in $\alpha^2$ and in $\kappa$, and $\alpha^2 < \frac{4000}{81}(L+1)$, $\kappa \le x^2/20 < (L+1)^2/20$. So it suffices that
$$\Phi_2(L) := \Bigl(\frac{114000\,F_L}{7K_L^2}\Bigr)^2 - \Bigl(\frac{4000(L+1)}{81}\Bigr)^2\Bigl(1 + \frac{(L+1)^2 r_L}{20}\Bigr) > 0.$$
Multiplying by $49 \cdot 18^4 \cdot 81^2 \cdot 20\, A_L B_L^6$ gives a polynomial $P_3(L)$ of degree $36$; again all coefficients of $P_3(1+m)$ are nonnegative with positive constant term (check `P09`). Hence $S(\alpha,\kappa) < 19000/\alpha^4$ on the whole stated range. The lower bound $S(\alpha,\kappa) \ge \frac{2}{3\alpha^4}$ is Part 2. $\square$

*Remark.* The verifier also evaluates the construction directly in exact arithmetic at $28$ points of the stated range, including $(\kappa, \alpha^2) = (0.19, 96.3)$ and points with $\kappa = x^2/20$ on the boundary of the range; check `N13` confirms that the superseded step fails at $(0.19, 96.3)$.

---

## 4. Theorem 3: Exact Fock-Space Operator Inequalities, Subcritical Spectral Gap, and Unconditional Infinite-Lifetime Phase $T(\varepsilon) = \infty$

Let $G_3(0) := \int_{\mathbb{T}^3} \frac{dp}{(2\pi)^3 \mathcal{E}(p)}$ be the 3D simple cubic Watson integral, and for $\kappa \ge 0$ let $G_3(\kappa) := \int_{\mathbb{T}^3} \frac{dp}{(2\pi)^3 \omega(p) \mathcal{E}(p)} \le G_3(0)$.

### Lemma 3.1 (Elementary Pure-Rational Enclosure of $G_3(0)$ and Shift-Resolvent Bounds)
1. $\frac{1}{6} < G_3(0) < \frac{2}{5}$ (proved in pure rational arithmetic without special functions).
2. For every $\delta > 0$,
   $$\int_{\mathbb{T}^3} \frac{dp}{(2\pi)^3 (\delta + \mathcal{E}(p))^2} \le \frac{\pi^2}{64} \delta^{-1/2} < \frac{1}{6} \delta^{-1/2}.$$
3. For every $n \ge 0$ and $\psi_n \in \mathcal{F}^{(n)}$,
   $\|\mathcal{E}(P)^{-1/2} a^*(g_\varepsilon) \psi_0\|_{\mathcal{F}^{(1)}}^2 = \frac{G_3(\kappa)}{2}\varepsilon \|\psi_0\|^2, \qquad \|\mathcal{E}(P)^{-1/2} a^*(g_\varepsilon) \psi_n\|_{\mathcal{F}^{(n+1)}}^2 \le \frac{G_3(0)}{2} (n+1)\varepsilon \|\psi_n\|_{\mathcal{F}^{(n)}}^2 \quad (n \ge 1),$
   $$\|H_0^{-1} a^*(g_\varepsilon)\|_{\mathcal{F}^{(n)} \to \mathcal{F}^{(n+1)}} = \|a(g_\varepsilon) H_0^{-1}\|_{\mathcal{F}^{(n+1)} \to \mathcal{F}^{(n)}} \le \frac{\pi}{8 \cdot 2^{1/4}} \bigl((n+1)\varepsilon\bigr)^{1/4} < \frac{1}{3} \bigl((n+1)\varepsilon\bigr)^{1/4}.$$

**Proof.**
*Part 1.* Since $\mathcal{E}(p) \ge 0$ is non-constant with mean $\int_{\mathbb{T}^3} \mathcal{E}(p)\,\frac{dp}{(2\pi)^3} = 6$, strict Jensen's inequality for $u \mapsto u^{-1}$ gives $G_3(0) > 1/6$. For the upper bound, by symmetry $G_3(0) = \pi^{-3} \int_{[0,\pi]^3} \mathcal{E}(p)^{-1}\, dp$. Partition $[0,\pi]^3$ into $M^3$ subcubes of side $\pi/M$ ($M = 12$). On the corner subcube $[0,\pi/M]^3$, $\mathcal{E}(p) \ge \frac{4}{\pi^2}|p|^2$, so its contribution is bounded by $\pi^{-3}\cdot\frac{\pi^2}{4}\int_{|p|\le \sqrt{3}\pi/M, p\ge 0} |p|^{-2}\, dp = \frac{\sqrt{3}\pi}{8M} < \frac{7}{10M}$. On every other subcube $(i,j,k) \ne (0,0,0)$, $\mathcal{E}(p)$ is strictly increasing in each coordinate and attains its minimum at $(i\pi/M, j\pi/M, k\pi/M)$, where $1 - \cos x \ge \max(\frac12 x^2 - \frac{1}{24} x^4, \mathbf{1}_{x \ge \pi/2})$. Summing in exact rational arithmetic (`verify_certificate.py`, `P10`) yields $G_3(0) \le 0.385499 < 2/5$.

*Part 2.* Using $\mathcal{E}(p) \ge \frac{4}{\pi^2}|p|^2$ on $[-\pi,\pi]^3$,
$$\int_{\mathbb{T}^3} \frac{dp}{(2\pi)^3 (\delta + \mathcal{E}(p))^2} \le \int_{\mathbb{R}^3} \frac{dp}{(2\pi)^3 (\delta + \frac{4}{\pi^2}|p|^2)^2} = \frac{4\pi}{(2\pi)^3}\left(\frac{\pi}{2}\right)^3 \delta^{-1/2}\int_0^\infty \frac{u^2\, du}{(1+u^2)^2} = \frac{\pi^2}{64}\delta^{-1/2},$$
since $\int_0^\infty \frac{u^2 du}{(1+u^2)^2} = \frac{\pi}{4}$.

*Part 3.* For symmetric $\psi_n \in \mathcal{F}^{(n)}$, $(a^*(g_\varepsilon)\psi_n)(p_1,\dots,p_{n+1}) = \frac{1}{\sqrt{n+1}}\sum_{r=1}^{n+1} g_\varepsilon(p_r)\psi_n(\widehat{p_r})$. By Cauchy--Schwarz in $r$, for any multiplier $W(P) > 0$ depending only on the total momentum $P = p_1 + \dots + p_{n+1}$,
$$\|W(P)^{-1/2} a^*(g_\varepsilon)\psi_n\|^2 \le \sum_{r=1}^{n+1} \int_{\mathbb{T}^{3(n+1)}} \frac{|g_\varepsilon(p_r)|^2 |\psi_n(\widehat{p_r})|^2}{W(Q_r + p_r)}\, dp_1\cdots dp_{n+1},$$
where $Q_r = \sum_{s \ne r} p_s$. Integrating over $p_r$ first, using $|g_\varepsilon(p_r)|^2 = \frac{\varepsilon}{2(2\pi)^3 \omega(p_r)} \le \frac{\varepsilon}{2(2\pi)^3}$ (since $\omega \ge 1$) and translation invariance of Haar measure on $\mathbb{T}^3$ gives
$$\|W(P)^{-1/2} a^*(g_\varepsilon)\psi_n\|^2 \le (n+1)\frac{\varepsilon}{2} \left(\int_{\mathbb{T}^3} \frac{dp}{(2\pi)^3 W(p)}\right) \|\psi_n\|^2.$$
For $n = 0$, $Q_1 = 0$ and the integral equals $\frac{\varepsilon}{2} G_3(\kappa)\|\psi_0\|^2$ exactly; for $n \ge 1$, taking $W(p) = \mathcal{E}(p)$ yields the $\frac{G_3(0)}{2}(n+1)\varepsilon$ bound. Since $H_0|_{\mathcal{F}^{(n+1)}} \ge (n+1)\varepsilon + \mathcal{E}(P)$, taking $W(p) = ((n+1)\varepsilon + \mathcal{E}(p))^2$ and applying Part 2 yields $\|H_0^{-1} a^*(g_\varepsilon)\psi_n\|^2 \le (n+1)\frac{\varepsilon}{2}\cdot\frac{\pi^2}{64}((n+1)\varepsilon)^{-1/2}\|\psi_n\|^2$, whose square root is $\frac{\pi}{8 \cdot 2^{1/4}}((n+1)\varepsilon)^{1/4} < \frac13((n+1)\varepsilon)^{1/4}$. The adjoint norm is identical. $\square$

### Theorem 3 (Non-Perturbative Fock-Space Inequality, Subcritical Spectral Gap, and $T(\varepsilon) = \infty$)
1. **(Exact Fock-Space Quadratic-Form Inequality)** For all $\alpha > 0$, $\kappa \ge 0$, $\varepsilon > 0$, and every $\psi = \sum_{n=0}^\infty \psi_n \in \mathcal{D}(d\Gamma(\omega))$:
   $\langle \psi, (H_\varepsilon + 6)\psi \rangle \ge -\frac{\alpha^2 G_3(\kappa)}{2}\varepsilon \|\psi_0\|^2 + \sum_{n=1}^\infty \left(n - \frac{\alpha^2 G_3(0)}{2}(n+1)\right)\varepsilon \|\psi_n\|^2.$
2. **(Subcritical Unique Ground State and Spectral Gap)** Whenever $x := \alpha^2 G_3(0) < 1$ (which holds in particular for all $\alpha^2 \le 5/2$ by Lemma 3.1), for every $\kappa \ge 0$ and every $\varepsilon > 0$:
   - $\inf\operatorname{spec}(H_\varepsilon + 6) \ge -\frac{\alpha^2 G_3(\kappa)}{2}\varepsilon \ge -\frac{x}{2}\varepsilon$, while $(H_\varepsilon + 6)|_{\Omega^\perp} \ge (1 - x)\varepsilon > 0$;
   - $H_\varepsilon$ has a unique simple isolated ground-state eigenvalue $E_0(\varepsilon) \in [-6 - \frac{x}{2}\varepsilon, -6]$ below $-6 + (1-x)\varepsilon$, with normalized eigenvector $\Phi_\varepsilon$ satisfying
     $$|\langle \Omega, \Phi_\varepsilon \rangle|^2 \ge \frac{1 - x}{1 - x/2}.$$
3. **(Unconditional Infinite-Lifetime Phase)**
   - For every $\alpha, \kappa$ with $\alpha^2 G_3(0) \le \frac{1}{4}$ (e.g. $\alpha^2 \le \frac{5}{8}$) and **every** $\varepsilon > 0$, $|\langle \Omega, e^{-itH_\varepsilon}\Omega \rangle|^2 \ge \frac{25}{49} > \frac{1}{2}$ for all $t \in \mathbb{R}$, hence $T(\varepsilon) = \infty$.
   - For every $\alpha, \kappa$ with $\alpha^2 G_3(0) < 1$, $|\langle \Omega, \Phi_\varepsilon \rangle|^2 = 1 - O(\varepsilon^{1/2}) \to 1$ as $\varepsilon \to 0^+$, hence $T(\varepsilon) = \infty$ for all sufficiently small $\varepsilon > 0$.

**Proof.**
*Part 1.* For $\psi \in \mathcal{D}(d\Gamma(\omega))$, $\langle \psi, (H_\varepsilon+6)\psi\rangle = \varepsilon\langle \psi, d\Gamma(\omega)\psi\rangle + \langle \psi, \mathcal{E}(P)\psi\rangle - 2\alpha\sum_{n=0}^\infty \operatorname{Re}\langle \psi_{n+1}, a^*(g_\varepsilon)\psi_n \rangle$. By Cauchy--Schwarz, Young's inequality $2ab \le a^2 + b^2$, and Lemma 3.1(3):
$$2\alpha|\langle \psi_{n+1}, a^*(g_\varepsilon)\psi_n \rangle| \le \|\mathcal{E}(P)^{1/2}\psi_{n+1}\|^2 + \alpha^2\|\mathcal{E}(P)^{-1/2} a^*(g_\varepsilon)\psi_n\|^2 \le \|\mathcal{E}(P)^{1/2}\psi_{n+1}\|^2 + \frac{\alpha^2 G_3(0)}{2}(n+1)\varepsilon \|\psi_n\|^2.$$
Summing over $n \ge 0$ cancels $\langle \psi, \mathcal{E}(P)\psi \rangle$ (since $\mathcal{E}(P)\psi_0 = 0$) and uses $\varepsilon\langle \psi_n, d\Gamma(\omega)\psi_n\rangle \ge n\varepsilon \|\psi_n\|^2$.

*Part 2.* For $x = \alpha^2 G_3(0) < 1$ and every $n \ge 1$, $n - \frac{x}{2}(n+1) \ge (1-x)n \ge 1-x > 0$, so $(H_\varepsilon + 6)|_{\Omega^\perp} \ge (1-x)\varepsilon$ and $H_\varepsilon + 6 \ge -\frac{x}{2}\varepsilon$. By the min--max principle on the codimension-$1$ subspace $\Omega^\perp$, the spectral projection of $H_\varepsilon + 6$ onto $(-\infty, (1-x)\varepsilon)$ has rank at most $1$. Since $\langle \Omega, (H_\varepsilon + 6)\Omega \rangle = 0 < (1-x)\varepsilon$, its rank is exactly $1$, giving a unique simple ground state $\Phi_\varepsilon$ with $E_0(\varepsilon) + 6 \in [-\frac{x}{2}\varepsilon, 0]$. Writing $\Omega = c\Phi_\varepsilon + \Phi_\perp$ with $\Phi_\perp \perp \Phi_\varepsilon$ (hence supported in $[(1-x)\varepsilon, \infty)$):
$$0 = \langle \Omega, (H_\varepsilon+6)\Omega \rangle \ge |c|^2\left(-\frac{x}{2}\varepsilon\right) + (1 - |c|^2)(1-x)\varepsilon \implies |c|^2 \ge \frac{1-x}{1 - x/2}.$$

*Part 3.* For any $t \in \mathbb{R}$, $|\langle \Omega, e^{-itH_\varepsilon}\Omega\rangle| = | |c|^2 e^{-itE_0} + \langle \Phi_\perp, e^{-itH_\varepsilon}\Phi_\perp\rangle | \ge |c|^2 - (1 - |c|^2) = 2|c|^2 - 1$. At $x \le 1/4$, $|c|^2 \ge \frac{3/4}{7/8} = \frac{6}{7}$, so $2|c|^2 - 1 \ge \frac{5}{7}$ and $(5/7)^2 = \frac{25}{49} > \frac{1}{2}$, proving $T(\varepsilon) = \infty$ for all $\varepsilon > 0$. For any $x < 1$, let $\Psi_1 = \Omega + \phi_1$ and $e_2 \in (-\frac{\alpha^2 G_3(\kappa)}{2}\varepsilon, 0)$ be the 1-phonon self-consistent dressed vacuum of Theorem 4 below. Since $(H_\varepsilon + 6 - e_2)\Psi_1 = -\alpha a^*(g_\varepsilon)\phi_1 \in \mathcal{F}^{(2)}$ is orthogonal to $\Psi_1 \in \mathcal{F}^{(0)} \oplus \mathcal{F}^{(1)}$, we have $\langle \hat{\Psi}_1, (H_\varepsilon + 6)\hat{\Psi}_1 \rangle = e_2$. Comparing $e_2$ with the exact ground-state lower bound $E_0(\varepsilon) + 6 \ge -\frac{\alpha^2 G_3(\kappa)}{2}\varepsilon$:
$0 \le e_2 - (E_0(\varepsilon) + 6) \le \frac{\alpha^2 \varepsilon}{2} \int_{\mathbb{T}^3} \frac{\varepsilon\omega(p) - e_2}{\omega(p)\mathcal{E}(p)(\varepsilon\omega(p) - e_2 + \mathcal{E}(p))}\,\frac{dp}{(2\pi)^3} \le C(\alpha,\kappa)\varepsilon^{3/2},$
because $\varepsilon\omega(p) - e_2 = O(\varepsilon)$ and $\int_{\mathbb{T}^3} \frac{dp}{\mathcal{E}(p)(\varepsilon + \mathcal{E}(p))} = O(\varepsilon^{-1/2})$ in three dimensions. Decomposing $\hat{\Psi}_1 = c_1 \Phi_\varepsilon + \Phi_{1,\perp}$ with $\Phi_{1,\perp}$ supported in $[(1-x)\varepsilon, \infty)$ yields
$C(\alpha,\kappa)\varepsilon^{3/2} \ge \langle \hat{\Psi}_1, (H_\varepsilon - E_0(\varepsilon))\hat{\Psi}_1 \rangle \ge (1 - |c_1|^2)(1-x)\varepsilon \implies 1 - |c_1|^2 = O(\varepsilon^{1/2}).$
Since $\|\Omega - \hat{\Psi}_1\| \le \|\phi_1\| = O(\varepsilon^{1/4})$, the triangle inequality gives $|\langle \Omega, \Phi_\varepsilon \rangle| \ge |c_1| - \|\Omega - \hat{\Psi}_1\| = 1 - O(\varepsilon^{1/4}) \to 1$, hence $T(\varepsilon) = \infty$ for all sufficiently small $\varepsilon > 0$. $\square$

---

## 5. Theorem 4: Supercritical Quantum Lifetime Lower Bounds via Bare, 1-Phonon, and 2-Phonon Self-Consistent Dressed Quasimodes

### Lemma 4.1 (Duhamel Quasimode Survival Lemma)
Let $H$ be self-adjoint, $\Omega$ a unit vector, $\Psi \in \mathcal{D}(H)$ with $\Psi = \Omega + \phi$, $\phi \perp \Omega$, $\rho := \|\phi\|$, and $E \in \mathbb{R}$. Then $\hat{\Psi} := \Psi / \|\Psi\|$ satisfies $\|\Omega - \hat{\Psi}\| \le \rho$, and for all $t \ge 0$:
$$|\langle \Omega, e^{-itH} \Omega \rangle| \ge 1 - 2\rho - t \|(H - E)\Psi\|.$$

**Proof.** Since $\phi \perp \Omega$, $\|\Psi\| = \sqrt{1 + \rho^2} \ge 1$, so $\|\Omega - \hat{\Psi}\|^2 = 2 - \frac{2}{\sqrt{1+\rho^2}} = \frac{2\rho^2}{\sqrt{1+\rho^2}(\sqrt{1+\rho^2}+1)} \le \rho^2$. By Duhamel's formula, $\|e^{-itH}\hat{\Psi} - e^{-itE}\hat{\Psi}\| = \|\int_0^t e^{-i(t-s)H}(H - E)\hat{\Psi}\, ds\| \le t \|(H-E)\hat{\Psi}\| \le t\|(H-E)\Psi\|$. Since $|\langle \Omega, e^{-itH}\Omega\rangle - \langle \hat{\Psi}, e^{-itH}\hat{\Psi}\rangle| \le 2\|\Omega - \hat{\Psi}\| \le 2\rho$, the bound follows. $\square$

### Theorem 4 (Unconditional Supercritical Lifetime Lower Bounds for All $\alpha > 0, \kappa \ge 0$)
1. **(Exact Vacuum Moments and Mandelstam--Tamm Bound)** For all $\alpha > 0$, $\kappa \ge 0$, and $\varepsilon > 0$:
   $$\langle \Omega, H_\varepsilon \Omega \rangle = -6, \qquad \operatorname{Var}_\Omega(H_\varepsilon) = \|(H_\varepsilon + 6)\Omega\|^2 = \frac{\alpha^2 I_1(\kappa)}{2}\varepsilon, \qquad \frac{1}{\sqrt{1+12\kappa}} \le I_1(\kappa) \le 1.$$
   Hence $T(\varepsilon) \ge \frac{\pi}{4\alpha \sqrt{I_1(\kappa)/2}} \varepsilon^{-1/2}$ for all $\varepsilon > 0$.
2. **(Self-Consistent 1-Phonon Dressed Vacuum)** For every $\alpha > 0, \kappa \ge 0, \varepsilon > 0$, the equation $e_2 = -\alpha^2 \langle \Omega, a(g_\varepsilon)(H_0 - e_2)^{-1} a^*(g_\varepsilon)\Omega \rangle$ has a unique solution $e_2 \in (-\frac{\alpha^2 G_3(0)}{2}\varepsilon, 0)$. Setting $\phi_1 := \alpha (H_0 - e_2)^{-1} a^*(g_\varepsilon)\Omega \in \mathcal{F}^{(1)}$ and $\Psi_1 := \Omega + \phi_1$ cancels the $\mathcal{F}^{(0)}$ and $\mathcal{F}^{(1)}$ residuals identically, with $\|\phi_1\| \le \frac{\alpha}{3}\varepsilon^{1/4}$ and $\|(H_\varepsilon + 6 - e_2)\Psi_1\| = \alpha \|a^*(g_\varepsilon)\phi_1\| \le \frac{\alpha^2}{3}\varepsilon^{3/4}$, proving $T(\varepsilon) \ge c_1 \alpha^{-2} \varepsilon^{-3/4}$ for all small $\varepsilon > 0$.
3. **(Self-Consistent 2-Phonon Dressed Vacuum)** Setting $\phi_2 := \alpha (H_0 - e_2)^{-1} a^*(g_\varepsilon)\phi_1 \in \mathcal{F}^{(2)}$ and $\Psi_2 := \Omega + \phi_1 + \phi_2$ cancels the $\mathcal{F}^{(0)}$ and $\mathcal{F}^{(2)}$ residuals identically, leaving residual $-\alpha a(g_\varepsilon)\phi_2 - \alpha a^*(g_\varepsilon)\phi_2 \in \mathcal{F}^{(1)} \oplus \mathcal{F}^{(3)}$ with exact norm bound
   $$\|(H_\varepsilon + 6 - e_2)\Psi_2\| \le \frac{1}{4} \alpha^3 \varepsilon,$$
   and $\|\Psi_2 - \Omega\| \le \frac{\alpha}{3}\varepsilon^{1/4} + \frac{2^{1/4}\alpha^2}{9}\varepsilon^{1/2}$. Consequently, for every $\alpha > 0$ and $\kappa \ge 0$:
   $$T(\varepsilon) \ge \frac{1}{3\alpha^3 \varepsilon} \qquad \text{for all } 0 < \varepsilon \le \left(\frac{3}{20\alpha}\right)^4.$$
4. **(Diagnosis of the Bare-Perturbation Obstruction)** In $\mathcal{F}^{(1)}$, the exact 2-phonon annihilation feedback $(H_0 - e_2)^{-1} \alpha a(g_\varepsilon)\phi_2$ contains the 1-phonon self-energy ratio $\frac{\Sigma_1(p_1)}{H_0(p_1) - e_2}$, which at $p_1 = 0$ is $\sim \frac{\frac12 \alpha^2 G_3(0)}{1 + \frac12 \alpha^2 G_3(0)} \in (0, 1)$ (an $O(1)$ factor independent of $\varepsilon$). Thus naive bare Rayleigh--Schrödinger iteration does not gain further powers of $\varepsilon$ beyond $\Psi_2$ without resumming the 1-phonon self-energy into the shifted denominator.

**Proof.**
*Part 1.* Since $H_0\Omega = 0$ and $a(g_\varepsilon)\Omega = 0$, $(H_\varepsilon+6)\Omega = -\alpha a^*(g_\varepsilon)\Omega$, whose norm squared is $\alpha^2\|g_\varepsilon\|^2 = \frac{\alpha^2 I_1(\kappa)}{2}\varepsilon$. By the standard Mandelstam--Tamm inequality $|\langle \Omega, e^{-itH}\Omega\rangle| \ge \cos(t\sqrt{\operatorname{Var}_\Omega(H)})$ for $t\sqrt{\operatorname{Var}_\Omega(H)} \le \pi/2$, the survival probability stays $> 1/2$ until $t\sqrt{\operatorname{Var}_\Omega(H)} = \pi/4$.

*Part 2.* On $(-\infty, 0]$, $F(x) := -\alpha^2 \langle \Omega, a(g_\varepsilon)(H_0 - x)^{-1} a^*(g_\varepsilon)\Omega \rangle$ is continuous and nonincreasing in $x$ (as $x \le 0$ decreases, $H_0 - x = H_0 + |x|$ increases, so $(H_0 - x)^{-1}$ decreases and $F(x)$ increases). Thus $x \mapsto x - F(x)$ is strictly increasing on $(-\infty, 0]$, positive at $x = 0$ (since $F(0) < 0$), and negative at $x = -\frac{\alpha^2 G_3(0)}{2}\varepsilon$ (since $|F(x)| < |F(0)| < \frac{\alpha^2 G_3(0)}{2}\varepsilon$ as $\omega(p) \ge 1$ and $\varepsilon\omega(p) > 0$). Hence a unique fixed point $e_2 \in (-\frac{\alpha^2 G_3(0)}{2}\varepsilon, 0)$ exists. Because $H_0 - e_2 > H_0$, Lemma 3.1(3) gives $\|\phi_1\| \le \alpha \|H_0^{-1} a^*(g_\varepsilon)\|_{\mathcal{F}^{(0)} \to \mathcal{F}^{(1)}} \le \frac{\alpha}{3}\varepsilon^{1/4}$. Direct evaluation gives $(H_0 - \alpha q_0 - e_2)\Psi_1 = -\alpha a^*(g_\varepsilon)\phi_1$, with norm $\le \alpha\sqrt{2}\|g_\varepsilon\|\|\phi_1\| \le \alpha\sqrt{2}\sqrt{\varepsilon/2}\cdot\frac{\alpha}{3}\varepsilon^{1/4} = \frac{\alpha^2}{3}\varepsilon^{3/4}$.

*Part 3.* With $\phi_2 = \alpha (H_0 - e_2)^{-1} a^*(g_\varepsilon)\phi_1 \in \mathcal{F}^{(2)}$, Lemma 3.1(3) gives $\|\phi_2\| \le \frac{\alpha}{3}(2\varepsilon)^{1/4}\|\phi_1\| \le \frac{2^{1/4}\alpha^2}{9}\varepsilon^{1/2}$. Computing $(H_0 - \alpha q_0 - e_2)(\Omega + \phi_1 + \phi_2)$ sector by sector cancels $\mathcal{F}^{(0)}$ and $\mathcal{F}^{(2)}$ identically and leaves $-\alpha a(g_\varepsilon)\phi_2 \in \mathcal{F}^{(1)}$ and $-\alpha a^*(g_\varepsilon)\phi_2 \in \mathcal{F}^{(3)}$. By Lemma 3.1(3) and $\|g_\varepsilon\| \le \sqrt{\varepsilon/2}$:
$$\|\alpha a^*(g_\varepsilon)\phi_2\| \le \alpha\sqrt{3}\sqrt{\frac{\varepsilon}{2}}\cdot\frac{2^{1/4}\alpha^2}{9}\varepsilon^{1/2} = \frac{\sqrt{3}}{9 \cdot 2^{1/4}}\alpha^3\varepsilon < \frac{1}{6}\alpha^3\varepsilon,$$
$$\|\alpha a(g_\varepsilon)\phi_2\| = \alpha^2\|a(g_\varepsilon)(H_0 - e_2)^{-1} a^*(g_\varepsilon)\phi_1\| \le \alpha^2\cdot\frac{1}{3}(2\varepsilon)^{1/4}\cdot\sqrt{2}\sqrt{\frac{\varepsilon}{2}}\|\phi_1\| \le \frac{2^{1/4}}{9}\alpha^3\varepsilon < \frac{2}{15}\alpha^3\varepsilon.$$
By orthogonality of $\mathcal{F}^{(1)}$ and $\mathcal{F}^{(3)}$, $\|(H_\varepsilon + 6 - e_2)\Psi_2\| \le \sqrt{\frac{1}{36} + \frac{4}{225}}\,\alpha^3\varepsilon < \frac{1}{4}\alpha^3\varepsilon$. For $\varepsilon \le (\frac{3}{20\alpha})^4$, $\rho = \|\Psi_2 - \Omega\| \le \frac{1}{20} + \frac{2^{1/4}}{400} < \frac{1}{10}$. By Lemma 4.1, for all $t < \frac{1}{3\alpha^3\varepsilon}$:
$$|\langle \Omega, e^{-itH_\varepsilon}\Omega\rangle| > \frac{4}{5} - \frac{1}{12} = \frac{43}{60} > \frac{1}{\sqrt{2}},$$
since $(43/60)^2 = \frac{1849}{3600} > \frac{1}{2}$ (all six rational inequalities are certified in `verify_certificate.py`, `P13`).

*Part 4.* Evaluating $(a(g_\varepsilon)\phi_2)(p_1)$ explicitly yields the direct term $\frac{\alpha g_\varepsilon(p_1)}{H_0(p_1)-e_2} \cdot \alpha^2 \int_{\mathbb{T}^3} \frac{|g_\varepsilon(p_2)|^2}{H_0(p_1,p_2)-e_2}\, dp_2$, whose ratio to $\phi_1(p_1)$ is $\Sigma_1(p_1)/(H_0(p_1)-e_2) \sim \frac{\frac12 \alpha^2 G_3(0)}{1 + \frac12 \alpha^2 G_3(0)}$ at $p_1 = 0$. $\square$

---

## 6. Theorem 5: Exact Phonon Dispersion Kinematics, Multi-Phonon Band-Overlap Threshold, and Resonant-Breather Failure Theorem

### Theorem 5 (Phonon Kinematics and Quantitative Resonant-Breather Failure)
1. **(Exact 3D Maximum Phonon Group Velocity)** For every $\kappa > 0$,
   $$v_{\max}(\kappa) := \max_{p \in \mathbb{T}^3} |\nabla \omega(p)| = \frac{\sqrt{1 + 12\kappa} - 1}{2\sqrt{3}},$$
   attained uniquely (up to cubic symmetries) on the body diagonals $p = (\pm p_*, \pm p_*, \pm p_*)$ with $1 - \cos p_* = \frac{\sqrt{1+12\kappa}-1}{6\kappa} \in (0, 1)$. This strictly exceeds the 1D coordinate-axis maximum $v_{\mathrm{axis}}(\kappa) = \frac{\sqrt{1+4\kappa}-1}{2}$ for all $\kappa > 0$.
2. **(Exact Multi-Phonon Band-Overlap Threshold)** The $m$-phonon continuum band of $\varepsilon d\Gamma(\omega)$ is $[m\varepsilon, m\varepsilon\sqrt{1+12\kappa}]$. Successive bands $m$ and $m+1$ overlap iff
   $$m \ge m_*(\kappa) := \left\lceil \frac{1}{\sqrt{1+12\kappa} - 1} \right\rceil.$$
   In particular, $m_*(0.005) = 34$ and $m_*(0.05) = 4$.
3. **(Exact Quantitative Resonant-Breather Failure Theorem)** Let $H$ be any self-adjoint operator on a Hilbert space $\mathcal{H}$ and $\Omega \in \mathcal{H}$ a unit vector. Suppose there exist orthonormal $u_0, u_1 \in \mathcal{D}(H)$ with $\|\Omega - u_0\| \le \eta$, diagonal entries $E_j = \langle u_j, H u_j\rangle$, coupling $V := |\langle u_0, H u_1\rangle| > 0$, and exterior leakages $r_j := \|(I - P) H u_j\|$ where $P = |u_0\rangle\langle u_0| + |u_1\rangle\langle u_1|$. If
   $$|E_0 - E_1| \le V, \qquad \eta \le \frac{1}{20}, \qquad r_0 + r_1 \le \frac{1}{20} V,$$
   then the survival lifetime $T = \inf\{t > 0 : |\langle \Omega, e^{-itH}\Omega\rangle|^2 \le \frac12\}$ satisfies
   $$T \le \frac{\pi}{2\sqrt{V^2 + \frac14(E_0 - E_1)^2}} \le \frac{\pi}{2V}.$$
   Consequently, if along a sequence $\varepsilon_N \to 0^+$ the Hamiltonian $H_{\varepsilon_N}$ admits a quantized breather quasimode $u_1$ at resonance $|E_0 - E_1| \le V_N$ with $V_N = e^{-(S_b + o(1))/\varepsilon_N}$, $S_b < 2S(\alpha,\kappa)$, and $r_0 + r_1 = o(V_N)$, then $\liminf_{\varepsilon \to 0^+} \varepsilon \log T(\varepsilon) \le S_b < 2S(\alpha,\kappa)$, disproving the tunnelling law.

**Proof.**
*Part 1.* Set $u_j = 1 - \cos p_j \in [0, 2]$ and $s = u_1 + u_2 + u_3 \in [0, 6]$. Then $\sin^2 p_j = u_j(2 - u_j)$, so
$$|\nabla \omega(p)|^2 = \frac{\kappa^2 \sum_{j=1}^3 u_j(2 - u_j)}{1 + 2\kappa s} = \frac{\kappa^2 (2s - \sum_{j=1}^3 u_j^2)}{1 + 2\kappa s} \le \frac{\kappa^2 (2s - s^2/3)}{1 + 2\kappa s},$$
with equality iff $u_1 = u_2 = u_3 = s/3$ (by Cauchy--Schwarz $\sum u_j^2 \ge s^2/3$). Differentiating $g(s) = \frac{6s - s^2}{1 + 2\kappa s}$ gives $g'(s) = \frac{2(3 - s - \kappa s^2)}{(1+2\kappa s)^2}$, whose unique positive root is $s_* = \frac{\sqrt{1+12\kappa}-1}{2\kappa} \in (0, 3)$ (so $u_* = s_*/3 \in (0, 1) \subset (0, 2)$). At $s_*$, $g(s_*) = \frac{6 - 2s_*}{2\kappa} = \frac{3 - s_*}{\kappa}$, hence
$$v_{\max}(\kappa)^2 = \frac{\kappa^2}{3} g(s_*) = \frac{\kappa(3 - s_*)}{3} = \frac{1 + 6\kappa - \sqrt{1+12\kappa}}{6} = \frac{(\sqrt{1+12\kappa}-1)^2}{12}.$$
Along a coordinate axis ($u_2 = u_3 = 0$), the same calculation in 1D gives $v_{\mathrm{axis}}(\kappa) = \frac{\sqrt{1+4\kappa}-1}{2}$. To see $v_{\max}(\kappa) > v_{\mathrm{axis}}(\kappa)$ for all $\kappa > 0$, note that $v_{\max}^2 / v_{\mathrm{axis}}^2 = \frac{(\sqrt{1+12\kappa}-1)^2}{3(\sqrt{1+4\kappa}-1)^2} = \frac{3(\sqrt{1+4\kappa}+1)^2}{(\sqrt{1+12\kappa}+1)^2} > 1$ iff $\sqrt{3}(\sqrt{1+4\kappa}+1) > \sqrt{1+12\kappa}+1$, which holds since squaring gives $3(2 + 4\kappa + 2\sqrt{1+4\kappa}) = 6 + 12\kappa + 6\sqrt{1+4\kappa} > 2 + 12\kappa + 2\sqrt{1+12\kappa}$ (as $6\sqrt{1+4\kappa} = 2\sqrt{9 + 36\kappa} > 2\sqrt{1 + 12\kappa}$).

*Part 2.* Band $m$ and band $m+1$ overlap iff $m\sqrt{1+12\kappa} \ge m + 1 \iff m(\sqrt{1+12\kappa}-1) \ge 1$, giving $m_*(\kappa)$. The values $m_*(0.005)=34$ and $m_*(0.05)=4$ are verified in `verify_certificate.py` (`P15`).

*Part 3.* Let $H_{\mathrm{eff}} = P H P$, $\Delta = \frac{E_0 - E_1}{2}$, $\omega_R = \sqrt{V^2 + \Delta^2}$, and $\phi(t) = e^{-itH_{\mathrm{eff}}} u_0 \in \operatorname{Ran}(P)$. By Duhamel's formula,
$$\|e^{-itH} u_0 - \phi(t)\| = \left\|\int_0^t e^{-i(t-s)H}(I - P)H\phi(s)\, ds\right\| \le t \sqrt{r_0^2 + r_1^2} \le t(r_0 + r_1).$$
By exact $2 \times 2$ exponentiation, $|\langle u_0, \phi(t)\rangle|^2 = \cos^2(\omega_R t) + \frac{\Delta^2}{\omega_R^2}\sin^2(\omega_R t)$. At $t_* = \frac{\pi}{2\omega_R}$, $|\langle u_0, \phi(t_*)\rangle| = \frac{|\Delta|}{\omega_R} \le \frac{1}{\sqrt{5}}$ (since $|\Delta| \le \frac12 V$). Passing from $u_0$ to $\Omega$:
$$|\langle \Omega, e^{-it_* H}\Omega\rangle| \le \frac{1}{\sqrt{5}} + \frac{\pi}{2V}(r_0 + r_1) + 2\eta \le \frac{1}{\sqrt{5}} + \frac{\pi}{40} + \frac{1}{10} < \frac{1}{\sqrt{2}},$$
certified in pure rational arithmetic (`P15`). Hence $|\langle \Omega, e^{-it_* H}\Omega\rangle|^2 < \frac12$ and $T \le t_* \le \frac{\pi}{2V}$. $\square$

---

## 7. Theorem 6: Exact Conditional Reduction Theorem for PC-90846

### Theorem 6 (Exact Conditional Reduction to Barrier Quasimode + Non-Resonant Exterior Resolvent)
Fix $\kappa > 0$ and $\alpha > \alpha_c(\kappa)$. Suppose that for all sufficiently small $\varepsilon > 0$ there exists a unit vector $\Psi_{\mathrm{in}} = \Psi_{\mathrm{in}}(\varepsilon) \in \mathcal{D}(H_\varepsilon)$ with orthogonal decomposition $P = |\Psi_{\mathrm{in}}\rangle\langle \Psi_{\mathrm{in}}|$, $Q = I - P$, $E_{\mathrm{in}} = \langle \Psi_{\mathrm{in}}, H_\varepsilon \Psi_{\mathrm{in}}\rangle$, $\phi_{\mathrm{bdy}} = Q H_\varepsilon \Psi_{\mathrm{in}}$, $\sigma_\varepsilon := \|\phi_{\mathrm{bdy}}\|$, and $H_{\mathrm{ext}} = Q H_\varepsilon Q$ on $\operatorname{Ran}(Q)$, satisfying the following two analytical hypotheses:

- **(Input A — Sharp Agmon--WKB Barrier Quasimode):** $\|\Psi_{\mathrm{in}}(\varepsilon) - \Omega\| \to 0$ as $\varepsilon \to 0^+$, and
  $$\lim_{\varepsilon \to 0^+} (-\varepsilon \log \sigma_\varepsilon) = S(\alpha, \kappa).$$
- **(Input B — Non-Resonant Exterior Limiting-Absorption and Spectral-Density Control):** There exist constants $M, K, C, c > 0$ (independent of $\varepsilon$) such that on the energy window $I_\varepsilon = [\tilde{E}_\varepsilon - W_\varepsilon, \tilde{E}_\varepsilon + W_\varepsilon]$ of half-width $W_\varepsilon = \varepsilon^K$, the boundary self-energy $\Sigma(\lambda + i0^+) := \lim_{\eta \to 0^+} \langle \phi_{\mathrm{bdy}}, (H_{\mathrm{ext}} - \lambda - i\eta)^{-1}\phi_{\mathrm{bdy}}\rangle = \Delta(\lambda) + \frac{i}{2}\Gamma(\lambda)$ exists continuously on $I_\varepsilon$, where $\tilde{E}_\varepsilon := E_{\mathrm{in}} - \Delta(E_{\mathrm{in}})$ and $\Gamma_0 := \Gamma(\tilde{E}_\varepsilon)$, and satisfies:
  1. *(Polynomial resolvent / Lipschitz control — no exponentially sharp exterior breather resonances)* For all $\lambda \in I_\varepsilon$,
     $$|\Sigma(\lambda + i0^+)| \le C\varepsilon^{-M}\sigma_\varepsilon^2, \qquad |\Sigma(\lambda + i0^+) - \Sigma(\tilde{E}_\varepsilon + i0^+)| \le C\varepsilon^{-M}\sigma_\varepsilon^2 |\lambda - \tilde{E}_\varepsilon|;$$
  2. *(Non-vanishing radiative spectral density)* $\Gamma_0 \ge c\varepsilon^M \sigma_\varepsilon^2$;
  3. *(Window condition, added in Revision 2)* the boundary value $\Sigma(E_{\mathrm{in}} + i0^+)$ exists and $E_{\mathrm{in}} \in I_\varepsilon$, equivalently $|\Delta(E_{\mathrm{in}})| \le W_\varepsilon$. This is an assumption; it is not derived from the other hypotheses. (The bounds in item 1 are assumed only on $I_\varepsilon$, and $\tilde{E}_\varepsilon$ itself is defined through $\Delta(E_{\mathrm{in}})$, so without item 3 nothing controls $\Delta(E_{\mathrm{in}})$; check `N14` in the verifier gives a toy self-energy that satisfies the item 1 bounds on $I_\varepsilon$ while $|\Delta(E_{\mathrm{in}})|$ is far larger.) Once item 3 holds, item 1 at $\lambda = E_{\mathrm{in}}$ gives $|\Delta(E_{\mathrm{in}})| \le C\varepsilon^{-M}\sigma_\varepsilon^2$, which is much smaller than $W_\varepsilon$, so the condition is self-consistent.

**Then** the full PC-90846 tunnelling law holds at $(\alpha, \kappa)$:
$$\lim_{\varepsilon \to 0^+} \varepsilon \log T(\varepsilon) = 2 S(\alpha, \kappa).$$

**Proof.**
1. *Exact Feshbach--Schur representation.* For every $z \in \mathbb{C} \setminus \mathbb{R}$, the block-operator Schur complement gives
   $$F(z) := \langle \Psi_{\mathrm{in}}, (H_\varepsilon - z)^{-1} \Psi_{\mathrm{in}} \rangle = \frac{1}{E_{\mathrm{in}} - z - \Sigma(z)}, \qquad \Sigma(z) = \langle \phi_{\mathrm{bdy}}, (H_{\mathrm{ext}} - z)^{-1} \phi_{\mathrm{bdy}} \rangle.$$
   By Input B, $\Sigma(\lambda + i0^+)$ is continuous on $I_\varepsilon$, and $|\Gamma(\lambda) - \Gamma_0| \le 2C\varepsilon^{-M}\sigma_\varepsilon^2 |\lambda - \tilde{E}_\varepsilon|$. On the shrunk window $I'_\varepsilon$ of Step 2 (half-width $W'_\varepsilon \le \varepsilon^{2M+1}$) this gives $|\Gamma(\lambda) - \Gamma_0| \le \frac{2C}{c}\varepsilon^{M+1}\Gamma_0$, so $\Gamma(\lambda) > 0$ there for small $\varepsilon$ and $F(\lambda + i0^+)$ is continuous and finite on $I'_\varepsilon$. (Revision 2: the first version claimed $\Gamma > 0$ on all of $I_\varepsilon$ via an "exponentially small" ratio; that ratio is only polynomial, $\frac{C}{c}\varepsilon^{K-2M}$, and positivity is needed only on $I'_\varepsilon$.) By Stone's formula, the spectral probability measure $d\mu$ of $H_\varepsilon$ at $\Psi_{\mathrm{in}}$ is purely absolutely continuous on $I'_\varepsilon$ with exact density
   $$\rho(\lambda) := \frac{d\mu(\lambda)}{d\lambda} = \frac{1}{2\pi} \frac{\Gamma(\lambda)}{(\lambda - E_{\mathrm{in}} + \Delta(\lambda))^2 + \frac14 \Gamma(\lambda)^2}.$$

2. *$L^1$ comparison with the exact Lorentzian.* Let $L(\lambda) := \frac{1}{2\pi} \frac{\Gamma_0}{(\lambda - \tilde{E}_\varepsilon)^2 + \frac14 \Gamma_0^2}$ be the normalized Lorentzian probability density with exact Fourier transform $\int_{\mathbb{R}} e^{-it\lambda} L(\lambda)\, d\lambda = e^{-it\tilde{E}_\varepsilon} e^{-\Gamma_0 |t|/2}$.
   First note that, by the window condition (Input B, item 3), $E_{\mathrm{in}} \in I_\varepsilon$, so item 1 applies at $\lambda = E_{\mathrm{in}}$ and gives $|E_{\mathrm{in}} - \tilde{E}_\varepsilon| = |\Delta(E_{\mathrm{in}})| \le C\varepsilon^{-M}\sigma_\varepsilon^2$; and for all $\lambda \in I_\varepsilon$, writing $x := \lambda - \tilde{E}_\varepsilon$ and applying the Lipschitz bound of item 1 at $\lambda$ and at $E_{\mathrm{in}}$:
   $$|\Delta(\lambda) - \Delta(E_{\mathrm{in}})| \le C\varepsilon^{-M}\sigma_\varepsilon^2 (|x| + |\Delta(E_{\mathrm{in}})|) \le C\varepsilon^{-M}\sigma_\varepsilon^2 |x| + C^2\varepsilon^{-2M}\sigma_\varepsilon^4.$$
   Set the shrunk comparison window $I'_\varepsilon := [\tilde{E}_\varepsilon - W'_\varepsilon, \tilde{E}_\varepsilon + W'_\varepsilon]$ with $W'_\varepsilon := \min(W_\varepsilon, \varepsilon^{2M+1})$. On $I'_\varepsilon$: $\frac{|\Gamma(\lambda) - \Gamma_0|}{\Gamma_0} \le \frac{2C}{c}\varepsilon^{M+1} \to 0$ uniformly, AND $|(\lambda - E_{\mathrm{in}} + \Delta(\lambda)) - x| = |\Delta(\lambda) - \Delta(E_{\mathrm{in}})| \le 2C\varepsilon^{-M}\sigma_\varepsilon^2(|x| + C\varepsilon^{-M}\sigma_\varepsilon^2) = o(|x| + \Gamma_0)$ uniformly (the first term is $o(|x|)$ because $\varepsilon^{-M}\sigma_\varepsilon^2 \to 0$, and the second is $o(\Gamma_0)$ because $C^2\varepsilon^{-2M}\sigma_\varepsilon^4 / (c\varepsilon^M\sigma_\varepsilon^2) = \frac{C^2}{c}\varepsilon^{-3M}\sigma_\varepsilon^2 \to 0$).
   Consequently, $\sup_{\lambda \in I'_\varepsilon} \left|\frac{\rho(\lambda)}{L(\lambda)} - 1\right| \le \delta_\varepsilon \to 0$ as $\varepsilon \to 0^+$. Therefore
   $$\int_{I'_\varepsilon} |\rho(\lambda) - L(\lambda)|\, d\lambda \le \delta_\varepsilon \int_{I'_\varepsilon} L(\lambda)\, d\lambda \le \delta_\varepsilon.$$

3. *Tail control and uniform survival asymptotics.* Outside $I'_\varepsilon$, the Lorentzian tail satisfies
   $$\int_{\mathbb{R} \setminus I'_\varepsilon} L(\lambda)\, d\lambda = 1 - \frac{2}{\pi}\arctan\left(\frac{2W'_\varepsilon}{\Gamma_0}\right) = \frac{2}{\pi}\arctan\left(\frac{\Gamma_0}{2W'_\varepsilon}\right) \le \frac{\Gamma_0}{\pi W'_\varepsilon} \to 0,$$
   because $\Gamma_0 \le 2C\varepsilon^{-M}\sigma_\varepsilon^2$ is exponentially small while $W'_\varepsilon = \varepsilon^{\max(K, 2M+1)}$ is polynomial. Since both $d\mu$ and $L(\lambda)\,d\lambda$ are probability measures on $\mathbb{R}$,
   $$\mu(\mathbb{R} \setminus I'_\varepsilon) = 1 - \int_{I'_\varepsilon} \rho(\lambda)\, d\lambda \le \delta_\varepsilon + \frac{\Gamma_0}{\pi W'_\varepsilon}.$$
   Hence for **every** $t \ge 0$ uniformly,
   $$\left|\langle \Psi_{\mathrm{in}}, e^{-itH_\varepsilon}\Psi_{\mathrm{in}} \rangle - e^{-it\tilde{E}_\varepsilon} e^{-\Gamma_0 t/2}\right| \le \int_{I'_\varepsilon} |\rho - L|\, d\lambda + \mu(\mathbb{R}\setminus I'_\varepsilon) + \int_{\mathbb{R}\setminus I'_\varepsilon} L\, d\lambda \le 2\delta_\varepsilon + \frac{2\Gamma_0}{\pi W'_\varepsilon} \to 0.$$
   By Input A, $|\langle \Omega, e^{-itH_\varepsilon}\Omega\rangle - \langle \Psi_{\mathrm{in}}, e^{-itH_\varepsilon}\Psi_{\mathrm{in}}\rangle| \le 2\|\Omega - \Psi_{\mathrm{in}}\| \to 0$, so uniformly in $t \ge 0$,
   $$|\langle \Omega, e^{-itH_\varepsilon}\Omega\rangle|^2 = e^{-\Gamma_0 t} + o(1) \qquad (\varepsilon \to 0^+).$$
   Thus $T(\varepsilon) = \frac{\ln 2 + o(1)}{\Gamma_0}$. Since $c\varepsilon^M \sigma_\varepsilon^2 \le \Gamma_0 \le 2C\varepsilon^{-M}\sigma_\varepsilon^2$ and $-\varepsilon\log \sigma_\varepsilon \to S(\alpha,\kappa)$, taking $\varepsilon \log$ yields $\lim_{\varepsilon \to 0^+} \varepsilon \log T(\varepsilon) = 2 S(\alpha, \kappa)$. $\square$

---

## 8. Verification Summary

The algebraic identities, finite-dimensional instances of the discrete Sobolev inequalities, Neumann-series benchmark certifications, ray upper bounds, rational $G_3(0)$ enclosure, subcritical gap and $T(\varepsilon) = \infty$ thresholds, 2-phonon quasimode constants, 3D group-velocity and band-overlap formulas, resonant-breather bounds, the polynomial certificate for Theorem 2, Part 4, and toy Feshbach--Schur / window checks for Theorem 6 are checked in pure Python 3 rational arithmetic (`fractions.Fraction`, zero floats, zero `math` imports) by `verify_certificate.py` (`17/17` positive checks and `14/14` negative controls passing; `ALL_CHECKS_PASSED`). The verifier checks the exact constants and finite instances used in the proofs; the analytic steps are in this file.
