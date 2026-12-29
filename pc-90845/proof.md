# PC-90845: Partial Progress on the Asymptotic Attraction Between Two Distant 2D Electron Layers

**Problem:** Physics Commons PC-90845 (Issue #6882) -- *Two distant electron layers: prove or disprove that their attraction is $-\kappa\sqrt{n}\,d^{-5/2}$ at every density*.

**Scope of this work (Revisions 2 and 3, 2026-12-28).** This document proves five theorems (Theorems 1--5) for the exact many-body bilayer 2D jellium Hamiltonian $H_N(d)$ at every density $n > 0$, under the hypotheses stated in each theorem (for example $N \ge 6$ and $d \ge \sqrt{14/(3\pi n)}$ in Theorem 2). These are partial results. The former Theorem 6, a claimed conditional reduction of Milestones 1 and 2, is withdrawn in Revision 2: its hypotheses, stated for an arbitrary unitary with remainders defined by subtraction, are essentially the inequalities to be proved (see the note that replaces Theorem 6, and `REVISIONS.md`). Revision 2 also corrects the third-moment remainder in Theorem 4(3), writes the bilayer remainder out in full, corrects the direction of the dilatation in Theorem 3(3), and removes an underived perturbation-theory comparison from Theorem 3(3). **Revision 3 (2026-12-28)** corrects Theorem 5(1): the symmetric curvature formula for $f''_0(0)$ can fail when the layer ground state has nonzero total momentum. Theorem 5(1) now gives the exact general formula, keeps the symmetric formula and the $\frac{3}{256}$ bound under an inversion-symmetry hypothesis (S) or for the inversion-averaged layer state, and proves only a weaker $\frac{1}{128}$ limit for pure product states without (S). `verify_certificate.py` checks the algebraic identities and rational bounds in exact rational arithmetic (21 positive checks and 19 negative controls). These checks cover identities and bounds; they do not replace the analytic steps of the proofs.

---

## 0. Exact Model and Notation

We work in Hartree atomic units ($\hbar = m = e = 1$). Fix a density $n > 0$, particle number $N \in \mathbb{N}$ per layer, and interlayer separation $d > 0$. Set $\ell := (N/n)^{1/2}$ so that $N/\ell^2 = n$, let $\mathbb{T}_\ell := (\mathbb{R}/\ell\mathbb{Z})^2$ be the flat 2D square torus of side length $\ell$, and let $\Lambda_\ell^* := \frac{2\pi}{\ell}\mathbb{Z}^2$ be its reciprocal lattice. Define the zero-mode-omitted periodic intralayer and interlayer Coulomb potentials:
$$
v_\ell(x) = \frac{1}{\ell^2}\sum_{q \in \Lambda_\ell^* \setminus \{0\}} \frac{2\pi}{|q|}\,e^{iq\cdot x}, \qquad
w_{\ell,d}(x) = \frac{1}{\ell^2}\sum_{q \in \Lambda_\ell^* \setminus \{0\}} \frac{2\pi}{|q|}\,e^{-|q|d}\,e^{iq\cdot x}.
$$
We write $\hat{v}(q) := 2\pi/|q|$ and $\hat{w}_d(q) := (2\pi/|q|)e^{-|q|d}$ for $q \neq 0$.

The single-layer Hamiltonian on $\mathcal{H}_N := L^2_{\mathrm{asym}}((\mathbb{T}_\ell \times \{\uparrow,\downarrow\})^N)$ is
$$
H_N = T^{(x)} + V^{(x)} := -\frac{1}{2}\sum_{i=1}^N \Delta_{x_i} + \sum_{1 \le i < j \le N} v_\ell(x_i - x_j),
$$
defined via its closed, semibounded quadratic form (proved semibounded explicitly in Theorem 2 below). The coupled two-layer Hamiltonian on $\mathcal{H}_N \otimes \mathcal{H}_N$ (antisymmetric separately in $x_1,\dots,x_N$ and in $y_1,\dots,y_N$, with no interlayer tunnelling and unrestricted spin) is
$$
H_N(d) = H_0 + W_{N,d}, \qquad H_0 := H_N^{(x)} + H_N^{(y)}, \qquad W_{N,d} := \sum_{i,j=1}^N w_{\ell,d}(x_i - y_j).
$$
Let $E_N := \inf \sigma(H_N)$ and $E_N(d) := \inf \sigma(H_N(d))$, and define at fixed $n > 0$ and $d > 0$:
$$
e^+(d) := \limsup_{N\to\infty}\frac{E_N(d) - 2E_N}{\ell^2}, \qquad
e^-(d) := \liminf_{N\to\infty}\frac{E_N(d) - 2E_N}{\ell^2}.
$$
For $q \in \Lambda_\ell^* \setminus \{0\}$, define the layer density operators and collective in-phase ($+$) and out-of-phase ($-$) density operators:
$$
\rho_q^{(x)} := \sum_{i=1}^N e^{-iq\cdot x_i}, \qquad \rho_q^{(y)} := \sum_{j=1}^N e^{-iq\cdot y_j}, \qquad \rho_q^\pm := \frac{1}{\sqrt{2}}\left(\rho_q^{(x)} \pm \rho_q^{(y)}\right).
$$
Note that $(\rho_q^{(\alpha)})^\dagger = \rho_{-q}^{(\alpha)}$ and $[\rho_q^{(\alpha)}, \rho_{q'}^{(\beta)}] = 0$ for all $q, q', \alpha, \beta$. The interlayer interaction has the exact Fourier representation
$$
W_{N,d} = \frac{1}{\ell^2}\sum_{q \neq 0} \hat{w}_d(q)\, \rho_q^{(x)}\rho_{-q}^{(y)}
= \frac{1}{2\ell^2}\sum_{q \neq 0} \hat{w}_d(q)\left(|\rho_q^+|^2 - |\rho_q^-|^2\right),
$$
where $|A|^2 := A^\dagger A$. We also define the 2D plasmon frequencies
$$
\omega_q := \sqrt{2\pi n |q|}, \qquad \omega_\pm(q) := \omega_q \sqrt{1 \pm e^{-|q|d}} = \sqrt{2\pi n |q|\,(1 \pm e^{-|q|d})}.
$$
Finally, the target universal constant is
$$
\kappa := \frac{1}{2\sqrt{2\pi}}\int_0^\infty x^{3/2}\left[2 - \sqrt{1 + e^{-x}} - \sqrt{1 - e^{-x}}\right] dx.
$$

---

## Theorem 1: Exact Hypergeometric Series, Certified Rational Brackets, and Plasmon Integral Equivalence for $\kappa$

**Theorem 1.** *Let $\kappa$ be defined as above. Then:*

1. *(Exact positive-term series)* *For every integer $m \ge 1$, define*
   $$
   c_m := -\binom{1/2}{2m} = \frac{(4m-3)!!}{(2m)!\,2^{2m}} = \frac{(4m)!}{2^{4m}(4m-1)\,((2m)!)^2} > 0,
   $$
   *which satisfies $c_1 = 1/8$ and the exact recurrence*
   $$
   c_{m+1} = c_m\,\frac{(4m-1)(4m+1)}{4(2m+1)(2m+2)} \qquad (m \ge 1).
   $$
   *Then $\kappa$ admits the absolutely convergent positive-term series*
   $$
   \kappa = \frac{3}{32}\sum_{m=1}^\infty \frac{c_m}{m^{5/2}},
   $$
   *whose $m=1$ term is exactly the single-displacement constant $\kappa_1 := \frac{3}{32} c_1 = \frac{3}{256} = 0.01171875$.*

2. *(Monotonicity and exact tail bound)* *The sequence $b_m := c_m m^{3/2}$ is strictly decreasing for all $m \ge 1$. Consequently, for every integer $M \ge 1$,*
   $$
   0 < \kappa - \frac{3}{32}\sum_{m=1}^M \frac{c_m}{m^{5/2}} \le \frac{c_{M+1}(M+1)^{3/2}}{32\,M^3}.
   $$

3. *(Certified rational bracket)* *Evaluating the series at $M = 250$ in exact rational arithmetic yields*
   $$
   \frac{12562285}{10^9} < \kappa < \frac{12562286}{10^9} \qquad (\text{i.e., } \kappa = 0.012562285\ldots),
   $$
   *and hence $0.9328 < \kappa_1/\kappa < 0.9329$.*

4. *(Exact 2D plasmon integral and finite-torus convergence)* *For every $n > 0$ and $d > 0$,*
   $$
   \int_{\mathbb{R}^2}\frac{d^2q}{(2\pi)^2}\,\frac{1}{2}\left(\omega_+(q) + \omega_-(q) - 2\omega_q\right) = -\kappa\sqrt{n}\,d^{-5/2},
   $$
   *and the finite-torus Riemann sum satisfies*
   $$
   \lim_{\ell\to\infty}\frac{1}{2\ell^2}\sum_{q \in \Lambda_\ell^* \setminus \{0\}} \left(\omega_+(q) + \omega_-(q) - 2\omega_q\right) = -\kappa\sqrt{n}\,d^{-5/2}.
   $$

### Proof of Theorem 1

*(1) Series representation.* For $t \in [0, 1)$, the binomial series $(1 \pm t)^{1/2} = \sum_{k=0}^\infty \binom{1/2}{k} (\pm t)^k$ converges absolutely. Averaging the two signs cancels all odd powers:
$$
\sqrt{1+t} + \sqrt{1-t} = 2\sum_{m=0}^\infty \binom{1/2}{2m} t^{2m} = 2 - 2\sum_{m=1}^\infty c_m t^{2m},
$$
where $c_m = -\binom{1/2}{2m}$. For $m \ge 1$,
$$
\binom{1/2}{2m} = \frac{\frac{1}{2}\left(-\frac{1}{2}\right)\left(-\frac{3}{2}\right)\cdots\left(\frac{1}{2} - 2m + 1\right)}{(2m)!}
= -\frac{1\cdot 3\cdot 5 \cdots (4m-3)}{2^{2m}(2m)!} = -\frac{(4m-3)!!}{2^{2m}(2m)!} < 0,
$$
so $c_m > 0$ for all $m \ge 1$, with $c_1 = \frac{1}{2^2 \cdot 2!} = \frac{1}{8}$. Multiplying numerator and denominator by $(4m-1)(4m)!! = (4m-1)\cdot 2^{2m}(2m)!$ gives $c_m = \frac{(4m)!}{2^{4m}(4m-1)((2m)!)^2}$. Taking the ratio $c_{m+1}/c_m$ yields
$$
\frac{c_{m+1}}{c_m} = \frac{(4m-1)(4m+1)}{2^2(2m+1)(2m+2)} = \frac{(4m-1)(4m+1)}{4(2m+1)(2m+2)}.
$$
Substituting $t = e^{-x}$ for $x > 0$, we have $2 - \sqrt{1+e^{-x}} - \sqrt{1-e^{-x}} = 2\sum_{m=1}^\infty c_m e^{-2mx}$, a series of strictly positive measurable functions on $(0,\infty)$. By the Tonelli monotone convergence theorem, we may integrate term by term:
$$
\int_0^\infty x^{3/2} e^{-2mx}\,dx = \frac{\Gamma(5/2)}{(2m)^{5/2}} = \frac{\frac{3}{4}\sqrt{\pi}}{4\sqrt{2}\,m^{5/2}} = \frac{3\sqrt{\pi}}{16\sqrt{2}\,m^{5/2}}.
$$
Multiplying by $\frac{2}{2\sqrt{2\pi}} = \frac{1}{\sqrt{2\pi}}$ gives
$$
\kappa = \frac{1}{\sqrt{2\pi}}\sum_{m=1}^\infty c_m \frac{3\sqrt{\pi}}{16\sqrt{2}\,m^{5/2}} = \frac{3}{32}\sum_{m=1}^\infty \frac{c_m}{m^{5/2}}.
$$
For $m=1$, $\kappa_1 = \frac{3}{32}\cdot\frac{1}{8} = \frac{3}{256}$.

*(2) Strict monotonicity of $b_m = c_m m^{3/2}$ and tail bound.* For every integer $m \ge 1$, $b_{m+1} < b_m$ is equivalent (since $b_m > 0$) to $(c_{m+1}/c_m)^2 ((m+1)/m)^3 < 1$. Substituting the recurrence:
$$
\left(\frac{(4m-1)(4m+1)}{4(2m+1)(2m+2)}\right)^2 \frac{(m+1)^3}{m^3}
= \frac{(16m^2 - 1)^2 (m+1)}{64(2m+1)^2 m^3}.
$$
Computing the exact polynomial difference between denominator and numerator:
$$
64(2m+1)^2 m^3 - (16m^2 - 1)^2(m+1)
= (256m^5 + 256m^4 + 64m^3) - (256m^5 + 256m^4 - 32m^3 - 32m^2 + m + 1)
= 96m^3 + 32m^2 - m - 1.
$$
For every $m \ge 1$, $96m^3 + 32m^2 - m - 1 \ge 96 + 32 - 1 - 1 = 126 > 0$. Hence $b_{m+1} < b_m$ for all $m \ge 1$. Consequently, for any $M \ge 1$,
$$
\sum_{m=M+1}^\infty \frac{c_m}{m^{5/2}} = \sum_{m=M+1}^\infty \frac{b_m}{m^4}
\le b_{M+1}\sum_{m=M+1}^\infty \frac{1}{m^4}
\le b_{M+1}\int_M^\infty \frac{dx}{x^4} = \frac{b_{M+1}}{3M^3}.
$$
Multiplying by $3/32$ gives $0 < \kappa - \frac{3}{32}\sum_{m=1}^M \frac{c_m}{m^{5/2}} \le \frac{c_{M+1}(M+1)^{3/2}}{32\,M^3}$.

*(3) Certified rational bracket.* For each $m \in \{1,\dots,250\}$, using exact integer square roots $s_m := \lfloor 10^{12}\sqrt{m} \rfloor$ satisfying $s_m \le 10^{12}\sqrt{m} < s_m + 1$, we obtain exact rational lower and upper bounds on $m^{-5/2} = m^{-2}/\sqrt{m}$ and on $(M+1)^{3/2}$ in pure `Fraction` arithmetic. Summing for $M = 250$ (verified in `verify_certificate.py`, check `P03`) proves $\frac{12562285}{10^9} < \kappa < \frac{12562286}{10^9}$ and $0.9328 < \kappa_1/\kappa < 0.9329$.

*(4) Plasmon integral and Riemann-sum limit.* Writing $q$ in polar coordinates ($d^2q = |q|\,d|q|\,d\theta$) and substituting $x = |q|d$:
$$
\int_{\mathbb{R}^2}\frac{d^2q}{(2\pi)^2}\,\frac{1}{2}\left(\omega_+(q)+\omega_-(q)-2\omega_q\right)
= \frac{2\pi}{(2\pi)^2}\cdot\frac{\sqrt{2\pi n}}{2}\int_0^\infty |q|^{3/2}\left(\sqrt{1+e^{-|q|d}}+\sqrt{1-e^{-|q|d}}-2\right)d|q|
= -\kappa\sqrt{n}\,d^{-5/2}.
$$
For fixed $d > 0$, the integrand $F_d(q) := \frac{1}{2}(\omega_+(q)+\omega_-(q)-2\omega_q)$ is continuous on $\mathbb{R}^2$, vanishes at $q=0$ (as $O(|q|^{1/2})$), and satisfies $|F_d(q)| \le C_d |q|^{1/2} e^{-2|q|d}$ for $|q|d \ge 1$ (since $0 \le 2 - \sqrt{1+t} - \sqrt{1-t} \le t^2$ for $t \in [0,1]$). Thus $F_d$ is continuous and dominated by an integrable radially decreasing function on $\mathbb{R}^2$, so the lattice Riemann sum $\frac{1}{\ell^2}\sum_{q \in \Lambda_\ell^* \setminus \{0\}} F_d(q)$ converges to $\int_{\mathbb{R}^2}\frac{d^2q}{(2\pi)^2} F_d(q) = -\kappa\sqrt{n}\,d^{-5/2}$ as $\ell \to \infty$. $\blacksquare$

---

## Theorem 2: Exact Superharmonic 3D-Ball Onsager Stability and Uniform Kinetic-Energy Control

**Theorem 2.** *Let $n > 0$, $N \in \mathbb{N}$, $\ell = (N/n)^{1/2}$, and $d > 0$. Define the periodic 3D electrostatic Green's function on $\mathbb{T}_\ell \times \mathbb{R}$,*
$$
G_\ell(x, z) := \frac{1}{\ell^2}\sum_{q \in \Lambda_\ell^* \setminus \{0\}} \frac{2\pi}{|q|}\,e^{-|q||z|}\,e^{iq\cdot x},
$$
*and for any radius $R \in (0, \ell/4)$, let $\eta_R(u) := \frac{3}{4\pi R^3}\mathbf{1}_{|u| \le R}$ be the uniform probability density on the 3D ball $B_R \subset \mathbb{T}_\ell \times \mathbb{R}$. Define the non-negative smeared electrostatic field energies*
$$
\mathcal{E}_R^{(x)} := \frac{1}{2\ell^2}\sum_{q \neq 0}\int_{-\infty}^\infty \frac{dk_z}{2\pi}\,\frac{4\pi}{|q|^2 + k_z^2}\left|\hat{\eta}_R\!\left(\sqrt{|q|^2 + k_z^2}\right)\right|^2 \left|\rho_q^{(x)}\right|^2 \ge 0,
$$
$$
\mathcal{E}_R(x, y; d) := \frac{1}{2\ell^2}\sum_{q \neq 0}\int_{-\infty}^\infty \frac{dk_z}{2\pi}\,\frac{4\pi}{|q|^2 + k_z^2}\left|\hat{\eta}_R\!\left(\sqrt{|q|^2 + k_z^2}\right)\right|^2 \left|\rho_q^{(x)} + e^{-ik_z d}\rho_q^{(y)}\right|^2 \ge 0.
$$
*Then:*

1. *(Exact single-layer Onsager inequality)* *For every $R \in (0, \ell/4)$ and every configuration $(x_1,\dots,x_N) \in \mathbb{T}_\ell^N$,*
   $$
   V^{(x)} \ge \mathcal{E}_R^{(x)} - \frac{3N}{5R} - \frac{18\pi}{35}\,n N R.
   $$
   *In particular, for every $N \ge 6$ (choosing $R_{\mathrm{opt}} = \sqrt{\frac{7}{6\pi n}} < \ell/4$),*
   $$
   \frac{E_N}{N} \ge \frac{\inf V^{(x)}}{N} \ge -C_{\mathrm{stab}}\sqrt{n}, \qquad C_{\mathrm{stab}} := \frac{6\sqrt{6\pi}}{5\sqrt{7}} \in (1.9691,\, 1.9692).
   $$

2. *(Exact bilayer Onsager inequality with zero interlayer error)* *For every $R \in (0, \min(\ell/4, d/2))$ and every configuration $(x_1,\dots,x_N; y_1,\dots,y_N) \in \mathbb{T}_\ell^{2N}$,*
   $$
   V_{\mathrm{tot}}(d) := V^{(x)} + V^{(y)} + W_{N,d} \ge \mathcal{E}_R(x, y; d) - \frac{6N}{5R} - \frac{36\pi}{35}\,n N R.
   $$
   *In particular, for every $N \ge 6$ and $d \ge \sqrt{\frac{14}{3\pi n}}$,*
   $$
   \frac{E_N(d)}{N} \ge -2 C_{\mathrm{stab}}\sqrt{n}.
   $$

3. *(Uniform kinetic-energy and fluctuation bounds)* *For any single-layer ground state $\psi_0$ of $H_N$ and any bilayer ground state $\Psi_d$ of $H_N(d)$ (with $N \ge 6$ and $d \ge \sqrt{\frac{14}{3\pi n}}$),*
   $$
   \frac{\langle \psi_0, T^{(x)} \psi_0 \rangle}{N} \le \frac{E_N^{\mathrm{FS}}}{N} + C_{\mathrm{stab}}\sqrt{n}, \qquad
   \frac{\langle \Psi_d, (T^{(x)} + T^{(y)} + \mathcal{E}_{R_{\mathrm{opt}}}(x,y;d)) \Psi_d \rangle}{N} \le 2\frac{E_N^{\mathrm{FS}}}{N} + 2 C_{\mathrm{stab}}\sqrt{n},
   $$
   *where $E_N^{\mathrm{FS}}$ is the kinetic energy of the spin-unpolarized plane-wave Fermi-sea Slater determinant on $\mathbb{T}_\ell$, satisfying $\lim_{N\to\infty} E_N^{\mathrm{FS}}/N = \frac{\pi n}{2}$.*

*(Remark: $C_{\mathrm{stab}} \approx 1.96917$ is within $0.44\%$ of the exact 2D triangular Wigner crystal Madelung constant $1.96051\ldots$)*

### Proof of Theorem 2

**Step 1 (Superharmonic shift of $G_\ell$).** In the sense of distributions on $\mathbb{T}_\ell \times \mathbb{R}$, $-\partial_z^2 e^{-|q||z|} = (2|q|\delta(z) - |q|^2)e^{-|q||z|}$, so
$$
-\Delta_{x,z} G_\ell(x, z) = \frac{1}{\ell^2}\sum_{q \neq 0} \frac{2\pi}{|q|}\left(|q|^2 + 2|q|\delta(z) - |q|^2\right) e^{-|q||z|} e^{iq\cdot x}
= 4\pi\,\delta(z)\left(\delta_{\mathbb{T}_\ell}(x) - \frac{1}{\ell^2}\right).
$$
Since $\partial_z^2 |z| = 2\delta(z)$, the shifted Green's function
$$
\widetilde{G}_\ell(x, z) := G_\ell(x, z) - \frac{2\pi}{\ell^2}|z|
$$
satisfies $-\Delta_{x,z}\widetilde{G}_\ell(x,z) = 4\pi\,\delta_{\mathbb{T}_\ell}(x)\delta(z) \ge 0$ globally on $\mathbb{T}_\ell \times \mathbb{R}$. Hence $\widetilde{G}_\ell$ is globally superharmonic on $\mathbb{T}_\ell \times \mathbb{R}$, and its regular part $\widetilde{h}_\ell(x, z) := \widetilde{G}_\ell(x, z) - (|x|^2 + z^2)^{-1/2}$ is harmonic on $(-\ell/2, \ell/2)^2 \times \mathbb{R}$.

**Step 2 (Exact 3D ball integrals).** Let $u_1 = (x_1, z_1)$ and $u_2 = (x_2, z_2)$ be independent uniform random points in the 3D ball $B_R$ of radius $R$.
- *Self-energy:* The Newtonian potential inside a uniform 3D ball of radius $R$ and unit charge is $\Phi_R(r) = (3R^2 - r^2)/(2R^3)$, so
  $$
  \frac{1}{2}\iint_{B_R \times B_R} \frac{\eta_R(u_1)\eta_R(u_2)}{|u_1 - u_2|}\,du_1\,du_2
  = \frac{1}{2}\int_0^R \frac{3R^2 - r^2}{2R^3}\cdot\frac{3r^2}{R^3}\,dr = \frac{3}{5R}.
  $$
- *Vertical $z$-marginal expectation:* By rescaling $z = R s$, the marginal density of $s = z/R$ on $[-1, 1]$ is $p(s) = \frac{3}{4}(1 - s^2)$. For $s \in [-1, 1]$,
  $$
  \int_{-1}^s p(t)\,dt = \frac{1}{4}(2 + 3s - s^3), \qquad \int_{-1}^s t\,p(t)\,dt = -\frac{3}{16}(1 - s^2)^2.
  $$
  Hence
  $$
  \mathbb{E}[|z_1 - z_2|] = 2R\int_{-1}^1 p(s)\left[\frac{s}{4}(2 + 3s - s^3) + \frac{3}{16}(1 - s^2)^2\right] ds
  = \frac{3R}{2}\left[\frac{1}{4}\int_{-1}^1(3s^2 - 4s^4 + s^6)\,ds + \frac{3}{16}\int_{-1}^1 (1-s^2)^3\,ds\right]
  = \frac{3R}{2}\left(\frac{6}{35} + \frac{6}{35}\right) = \frac{18}{35}R.
  $$
- *Disjoint-layer vertical expectation:* When $R \le d/2$, we have $|z_1 - z_2| \le 2R \le d$, so $|d + z_1 - z_2| = d + z_1 - z_2$ identically; since $\mathbb{E}[z_1] = \mathbb{E}[z_2] = 0$, $\mathbb{E}[|d + z_1 - z_2|] = d$.

**Step 3 (Negativity of the 2D square Madelung constant $h_\ell(0,0)$).** Using $\frac{1}{|r|} = \frac{1}{\sqrt{\pi}}\int_0^\infty t^{-1/2} e^{-t|r|^2}\,dt$ and Poisson summation on $\mathbb{Z}^2$ with $\theta_3(s) := \sum_{k\in\mathbb{Z}} e^{-\pi k^2 s} = s^{-1/2}\theta_3(1/s)$, the regular part $h_\ell(0,0) = \widetilde{h}_\ell(0,0) = \lim_{x\to 0}(v_\ell(x) - 1/|x|)$ equals
$$
h_\ell(0,0) = \frac{1}{\ell}\left[\int_1^\infty \frac{\theta_3(s)^2 - 1}{\sqrt{s}}\,ds - \int_1^\infty \frac{ds}{s^{3/2}} + \int_0^1 \frac{\theta_3(s)^2 - s^{-1} - 1}{\sqrt{s}}\,ds\right]
= \frac{2}{\ell}\left(\int_1^\infty \frac{\theta_3(u)^2 - 1}{\sqrt{u}}\,du - 2\right),
$$
where the second equality substitutes $s = 1/u$ in the $(0,1)$ integral and uses $\theta_3(1/u)^2 = u\,\theta_3(u)^2$. For all $u \ge 1$,
$$
\theta_3(u) - 1 = 2\sum_{k=1}^\infty e^{-\pi k^2 u} \le 2\sum_{k=1}^\infty e^{-\pi k u} = \frac{2e^{-\pi u}}{1 - e^{-\pi u}} \le \frac{2e^{-\pi u}}{1 - e^{-\pi}}.
$$
Since $e^\pi > 23$, $1 - e^{-\pi} > \frac{22}{23}$ and $\theta_3(u) + 1 \le 2 + \frac{46}{22} e^{-\pi} < \frac{5}{2}$, whence $\theta_3(u)^2 - 1 \le 6 e^{-\pi u}$ for all $u \ge 1$. Therefore
$$
\int_1^\infty \frac{\theta_3(u)^2 - 1}{\sqrt{u}}\,du \le 6\int_1^\infty e^{-\pi u}\,du = \frac{6}{\pi e^\pi} < \frac{6}{3\cdot 23} = \frac{2}{23},
$$
and consequently $h_\ell(0,0) < \frac{2}{\ell}(\frac{2}{23} - 2) = -\frac{88}{23\ell} < 0$.

**Step 4 (Assembling the Onsager bound).** Let $R \in (0, \min(\ell/4, d/2))$. Because $2R < \ell/2$, the ball $B_{2R}(0,0)$ embeds isometrically in $(-\ell/2,\ell/2)^2 \times \mathbb{R}$. By the superharmonic mean-value inequality $(\eta_R * \eta_R * \widetilde{G}_\ell)(x,z) \le \widetilde{G}_\ell(x,z)$ and the harmonic mean-value property $(\eta_R * \eta_R * \widetilde{h}_\ell)(0,0) = \widetilde{h}_\ell(0,0) = h_\ell(0,0) < 0$:
1. *Diagonal ($i=j$, same layer):*
   $$
   \frac{1}{2}(\eta_R * \eta_R * G_\ell)(0,0) = \frac{3}{5R} + \frac{1}{2}h_\ell(0,0) + \frac{\pi}{\ell^2}\cdot\frac{18}{35}R < \frac{3}{5R} + \frac{18\pi}{35\ell^2}R.
   $$
2. *Intralayer off-diagonal ($i \neq j$, same layer):*
   $$
   (\eta_R * \eta_R * G_\ell)(x_i - x_j, 0) = (\eta_R * \eta_R * \widetilde{G}_\ell)(x_i - x_j, 0) + \frac{2\pi}{\ell^2}\cdot\frac{18}{35}R \le v_\ell(x_i - x_j) + \frac{36\pi}{35\ell^2}R.
   $$
3. *Interlayer ($i, j$, different layers):* Since $R \le d/2$, $\mathbb{E}[|d + z_1 - z_2|] = d$, so
   $$
   (\eta_R * \eta_R * G_\ell)(x_i - y_j, d) = (\eta_R * \eta_R * \widetilde{G}_\ell)(x_i - y_j, d) + \frac{2\pi}{\ell^2}d \le \widetilde{G}_\ell(x_i - y_j, d) + \frac{2\pi}{\ell^2}d = w_{\ell,d}(x_i - y_j).
   $$

Expanding $\mathcal{E}_R(x,y;d) = \frac{1}{2}\iint \mu_R(r)\mu_R(r')G_\ell(r-r')\,dr\,dr'$ for $\mu_R(x,z) = \sum_i \eta_R(x-x_i,z) + \sum_j \eta_R(x-y_j,z-d)$ and summing the three contributions gives
$$
0 \le \mathcal{E}_R(x,y;d) \le V_{\mathrm{tot}}(d) + 2N\left(\frac{3}{5R} + \frac{18\pi}{35\ell^2}R\right) + 2\binom{N}{2}\frac{36\pi}{35\ell^2}R
= V_{\mathrm{tot}}(d) + \frac{6N}{5R} + \frac{36\pi}{35}\,n N R,
$$
using $N + 2\binom{N}{2} = N^2$ and $N/\ell^2 = n$. The single-layer bound follows identically by omitting layer $y$. Optimizing $f(R) = \frac{3}{5R} + \frac{18\pi}{35} n R$ at $R_{\mathrm{opt}} = \sqrt{\frac{7}{6\pi n}}$ yields $f(R_{\mathrm{opt}}) = \frac{6\sqrt{6\pi}}{5\sqrt{7}}\sqrt{n} = C_{\mathrm{stab}}\sqrt{n}$. The constraint $R_{\mathrm{opt}} < \ell/4$ holds iff $N = n\ell^2 > \frac{112}{6\pi} \approx 5.94$, i.e., for all $N \ge 6$; and $R_{\mathrm{opt}} \le d/2$ holds iff $d \ge \sqrt{\frac{14}{3\pi n}}$.

**Step 5 (Kinetic-energy upper bound).** For a spin-unpolarized plane-wave Slater determinant $\Psi_{\mathrm{FS}}$ occupying the $N$ lowest momentum-spin states on $\mathbb{T}_\ell$, the direct Coulomb energy vanishes (since $q=0$ is omitted) and the exchange energy is non-positive:
$$
\langle \Psi_{\mathrm{FS}}, V^{(x)} \Psi_{\mathrm{FS}} \rangle = -\frac{1}{2\ell^2}\sum_{q \neq 0} \frac{2\pi}{|q|}\sum_{\sigma\in\{\uparrow,\downarrow\}} \#\{k \in \mathcal{F}_\sigma : k+q \in \mathcal{F}_\sigma\} \le 0.
$$
Thus $E_N \le \langle \Psi_{\mathrm{FS}}, H_N \Psi_{\mathrm{FS}} \rangle \le \langle \Psi_{\mathrm{FS}}, T^{(x)} \Psi_{\mathrm{FS}} \rangle =: E_N^{\mathrm{FS}}$, with $E_N^{\mathrm{FS}}/N \to \frac{k_F^2}{4} = \frac{\pi n}{2}$. Since $E_N(d) \le 2E_N \le 2E_N^{\mathrm{FS}}$ (Theorem 3(1)) and $V^{(x)} \ge -C_{\mathrm{stab}}\sqrt{n}\,N$, $V_{\mathrm{tot}}(d) \ge \mathcal{E}_{R_{\mathrm{opt}}}(x,y;d) - 2C_{\mathrm{stab}}\sqrt{n}\,N$, we immediately obtain Part (3). $\blacksquare$

---

## Theorem 3: Non-Positivity, Strict Finite-Volume Attraction, and Exact Density-Distance Rescaling

**Theorem 3.** *For every $n > 0$, $N \in \mathbb{N}$, and $d > 0$:*

1. *(Exact non-positivity and interlayer energy decomposition)* *Let $\psi_0$ be a single-layer ground state of $H_N$ that is a joint eigenstate of total momentum $P = \sum_{i=1}^N (-i\nabla_{x_i})$, $P\psi_0 = K\psi_0$, and let $\Psi_0 := \psi_0^{(x)} \otimes \psi_0^{(y)}$. Then $\langle \Psi_0, W_{N,d} \Psi_0 \rangle = 0$ identically, so $E_N(d) \le 2E_N$ and $e^-(d) \le e^+(d) \le 0$. Moreover, for any ground state $\Psi_d$ of $H_N(d)$,*
   $$
   \langle \Psi_d, W_{N,d} \Psi_d \rangle \le E_N(d) - 2E_N \le 0, \qquad
   D_N(d) := \langle \Psi_d, (H_0 - 2E_N)\Psi_d \rangle \ge 0.
   $$

2. *(Strict finite-volume attraction)* *For every $N \ge 1$, $n > 0$, and $d > 0$, the attraction is strict: $E_N(d) < 2E_N$. Explicitly, for every $q \in \Lambda_\ell^* \setminus \{0\}$, with $S_N(q) := \frac{1}{N}\langle \psi_0, |\rho_q|^2 \psi_0 \rangle > 0$ and $O_q := \rho_q^{(x)}\rho_{-q}^{(y)} + \rho_{-q}^{(x)}\rho_q^{(y)}$,*
   $$
   E_N(d) - 2E_N \le -\frac{a^2}{b + 2(a^2/b)\,N^2 S_N(q)^2} < 0,
   $$
   *where $a := \frac{2}{\ell^2}\hat{w}_d(q)\,N^2 S_N(q)^2 > 0$ and $b := 2N^2 |q|^2 S_N(q) + \langle \Psi_0, O_q W_{N,d} O_q \Psi_0 \rangle_+ > 0$ (with $x_+ := \max(x, 0)$).*

3. *(Exact unitary density-distance rescaling)* *The dilatation $(U_n \Psi)(\tilde{x},\tilde{y}) := n^{-N}\Psi(n^{-1/2}\tilde{x}, n^{-1/2}\tilde{y})$ maps $\mathcal{H}_N(\mathbb{T}_\ell)^{\otimes 2}$ unitarily onto $\mathcal{H}_N(\mathbb{T}_{\sqrt{N}})^{\otimes 2}$ and satisfies*
   $$
   U_n H_N(d; n)\, U_n^\dagger = n\left[T_{\tilde{x}} + T_{\tilde{y}} + n^{-1/2}\left(V_{\tilde{x}} + V_{\tilde{y}} + W_{\sqrt{n}\,d}\right)\right].
   $$
   *Consequently, with $\tilde{d} := \sqrt{n}\,d$ and $r_s := (\pi n)^{-1/2}$, the energy per area is $(E_N(d) - 2E_N)/\ell^2 = n^2(\tilde{E}_N(\tilde{d}) - 2\tilde{E}_N)/N$, where $\tilde{E}_N(\tilde{d})$ and $\tilde{E}_N$ are the ground-state energies of the rescaled operators with coupling $g = n^{-1/2} = \pi^{1/2} r_s$. The target law reads $-\kappa\sqrt{n}\,d^{-5/2} = -\kappa\, n^{7/4}\tilde{d}^{-5/2} = -\kappa\, n^2 (\pi^{1/4} r_s^{1/2}) \tilde{d}^{-5/2}$.* (Revision 2 removes the comparison with second-order perturbation theory that Revision 1 appended here. It was not derived in the proof, and the scaling it stated was wrong. In Hartree units the free-fermion second-order estimate is proportional to $\sqrt{n}/d$, as the maintainer notes. We do not derive it here and make no claim about it.)

### Proof of Theorem 3

*(1) Non-positivity.* Since $H_N$ is translation invariant on $\mathbb{T}_\ell$, $[H_N, P] = 0$, and because $H_N$ has compact resolvent on $\mathbb{T}_\ell^N$ (bounded below by Theorem 2, with $-\frac{1}{2}\Delta$ having discrete spectrum), its ground-state eigenspace is finite-dimensional and contains a joint eigenstate $H_N\psi_0 = E_N\psi_0$, $P\psi_0 = K\psi_0$. For every $q \neq 0$, $P(\rho_q \psi_0) = (K - q)\rho_q \psi_0$, so $\rho_q \psi_0 \perp \psi_0$ and $\langle \psi_0, \rho_q \psi_0 \rangle = 0$. Therefore
$$
\langle \Psi_0, W_{N,d} \Psi_0 \rangle = \frac{1}{\ell^2}\sum_{q\neq 0} \hat{w}_d(q)\,\langle \psi_0, \rho_q \psi_0 \rangle\langle \psi_0, \rho_{-q} \psi_0 \rangle = 0,
$$
giving $E_N(d) \le \langle \Psi_0, H_N(d)\Psi_0 \rangle = 2E_N$. Dividing by $\ell^2$ and taking $\liminf/\limsup$ as $N\to\infty$ gives $e^-(d) \le e^+(d) \le 0$. For any ground state $\Psi_d$ of $H_N(d)$, $H_0 \ge 2E_N$ implies $D_N(d) = \langle \Psi_d, (H_0 - 2E_N)\Psi_d \rangle \ge 0$, hence $\langle \Psi_d, W_{N,d}\Psi_d \rangle = E_N(d) - 2E_N - D_N(d) \le E_N(d) - 2E_N \le 0$.

*(2) Strict finite-volume attraction.* Fix any $q \in \Lambda_\ell^* \setminus \{0\}$ and define the self-adjoint bounded multiplication operator $O_q := \rho_q^{(x)}\rho_{-q}^{(y)} + \rho_{-q}^{(x)}\rho_q^{(y)}$ and the trial state $\Psi(\alpha) := (1 - \alpha O_q)\Psi_0$ for $\alpha > 0$. Since $O_q$ is smooth on $\mathbb{T}_\ell^{2N}$, $\Psi(\alpha)$ lies in the form domain of $H_N(d)$. Because $q \in \frac{2\pi}{\ell}\mathbb{Z}^2 \setminus \{0\}$ implies $2q \neq 0$, the states $\psi_0$, $\rho_q\psi_0$, and $\rho_{-q}\psi_0$ have pairwise distinct total momenta $K$, $K-q$, and $K+q$, so they are pairwise orthogonal:
- $\langle \Psi_0, O_q \Psi_0 \rangle = 0$,
- $\|O_q \Psi_0\|^2 = 2\langle |\rho_q|^2 \rangle^2 = 2N^2 S_N(q)^2$, so $\|\Psi(\alpha)\|^2 = 1 + 2\alpha^2 N^2 S_N(q)^2$,
- $\langle \Psi_0, W_{N,d} O_q \Psi_0 \rangle = \frac{1}{\ell^2}\sum_{k\neq 0} \hat{w}_d(k)\left(\langle \rho_k \rho_q \rangle\langle \rho_{-k}\rho_{-q} \rangle + \langle \rho_k \rho_{-q}\rangle\langle \rho_{-k}\rho_q\rangle\right) = \frac{2}{\ell^2}\hat{w}_d(q) N^2 S_N(q)^2 = a$,
- By the exact f-sum rule proved in Theorem 4(1) below ($\langle \rho_q\psi_0, (H_N - E_N)\rho_q\psi_0 \rangle + \langle \rho_{-q}\psi_0, (H_N - E_N)\rho_{-q}\psi_0 \rangle = N|q|^2 > 0$), we have $S_N(q) > 0$, and
  $$
  \langle O_q \Psi_0, (H_0 - 2E_N) O_q \Psi_0 \rangle = 2 N S_N(q)\left(\langle \rho_q\psi_0, (H_N - E_N)\rho_q\psi_0\rangle + \langle \rho_{-q}\psi_0, (H_N - E_N)\rho_{-q}\psi_0\rangle\right) = 2 N^2 |q|^2 S_N(q).
  $$
Therefore, with $b := 2N^2|q|^2 S_N(q) + \langle \Psi_0, O_q W_{N,d} O_q \Psi_0 \rangle_+ > 0$,
$$
E_N(d) - 2E_N \le \frac{-2\alpha a + \alpha^2 b}{1 + 2\alpha^2 N^2 S_N(q)^2}.
$$
Choosing $\alpha^* := a/b > 0$ gives $-2\alpha^* a + (\alpha^*)^2 b = -a^2/b < 0$, and hence
$$
E_N(d) - 2E_N \le -\frac{a^2}{b + 2(a^2/b)\,N^2 S_N(q)^2} < 0.
$$

*(3) Unitary rescaling.* $U_n$ is unitary: each of the $2N$ particles contributes a factor $n$ to $d\tilde{x}\,d\tilde{y}$ relative to $dx\,dy$, which the prefactor $|n^{-N}|^2 = n^{-2N}$ compensates; $U_n$ also preserves the separate antisymmetry in the $x$ and $y$ variables. (Revision 1 wrote the inverse map, $n^{N}\Psi(n^{1/2}\cdot)$, by mistake.) Under $x_i = n^{-1/2}\tilde{x}_i$, $y_j = n^{-1/2}\tilde{y}_j$, we have $\Delta_{x_i} = n \Delta_{\tilde{x}_i}$, $\ell = n^{-1/2}\sqrt{N}$, $q = n^{1/2}\tilde{q}$, $\ell^{-2}\frac{2\pi}{|q|} = n^{1/2} N^{-1}\frac{2\pi}{|\tilde{q}|}$, and $|q|d = |\tilde{q}|(\sqrt{n}\,d)$. Thus $U_n H_N(d;n) U_n^\dagger = n[T_{\tilde{x}} + T_{\tilde{y}} + n^{-1/2}(V_{\tilde{x}} + V_{\tilde{y}} + W_{\sqrt{n}\,d})]$. Dividing $E_N(d) - 2E_N = n[\tilde{E}_N(\tilde{d}; r_s) - 2\tilde{E}_N(r_s)]$ by $\ell^2 = N/n$ gives $n^2 (\tilde{E}_N(\tilde{d}; r_s) - 2\tilde{E}_N(r_s))/N$. Substituting $d = \tilde{d}\, n^{-1/2}$ into $-\kappa\sqrt{n}\,d^{-5/2}$ gives $-\kappa n^{7/4}\tilde{d}^{-5/2} = -\kappa n^2 n^{-1/4}\tilde{d}^{-5/2} = -\kappa n^2 (\pi^{1/4} r_s^{1/2})\tilde{d}^{-5/2}$ (checked in P09). $\blacksquare$

---

## Theorem 4: Exact Single-Layer and Coupled-Bilayer Spectral Sum Rules

**Theorem 4.** *Let $n > 0$, $N \in \mathbb{N}$, $d > 0$, and $q \in \Lambda_\ell^* \setminus \{0\}$. For a single-layer ground state $\psi_0$ of $H_N$ and a coupled-bilayer ground state $\Psi_d$ of $H_N(d)$, define the $\pm q$-symmetrized spectral moments ($k = 0, 1, 2, 3$):*
$$
m_k(q) := \frac{1}{2N}\left(\langle \rho_q\psi_0, (H_N - E_N)^k \rho_q\psi_0 \rangle + (q \leftrightarrow -q)\right),
$$
$$
m_k^\pm(q; d) := \frac{1}{2N}\left(\langle \rho_q^\pm\Psi_d, (H_N(d) - E_N(d))^k \rho_q^\pm\Psi_d \rangle + (q \leftrightarrow -q)\right),
$$
*and the mode potential and longitudinal current energies per area:*
$$
P_q := \frac{\pi}{|q|\ell^4}\langle |\rho_q|^2 \rangle = \frac{\omega_q^2}{2|q|^2\ell^2} m_0(q), \qquad
Q_q := \frac{1}{4n\ell^4}\left(\langle |J_q|^2 \rangle + \langle |J_{-q}|^2 \rangle\right) = \frac{m_2(q)}{2|q|^2\ell^2},
$$
$$
P_q^\pm(d) := \frac{\pi(1 \pm e^{-|q|d})}{|q|\ell^4}\langle |\rho_q^\pm|^2 \rangle_d = \frac{\omega_\pm(q)^2}{2|q|^2\ell^2} m_0^\pm(q;d), \qquad
Q_q^\pm(d) := \frac{1}{4n\ell^4}\left(\langle |J_q^\pm|^2 \rangle_d + \langle |J_{-q}^\pm|^2 \rangle_d\right) = \frac{m_2^\pm(q;d)}{2|q|^2\ell^2},
$$
*where $|q| J_q := [H_N, \rho_q]$ and $|q| J_q^\pm := [H_N(d), \rho_q^\pm]$. Then:*

1. *(Exact single-layer and bilayer f-sum rules)*
   $$
   m_1(q) = \frac{|q|^2}{2}, \qquad m_1^+(q; d) = m_1^-(q; d) = \frac{|q|^2}{2}.
   $$

2. *(Exact mode-energy product and sum bounds)*
   $$
   (\ell^2 P_q)(\ell^2 Q_q) \ge \frac{\omega_q^2}{16}, \qquad \ell^2(P_q + Q_q) \ge \frac{\omega_q}{2},
   $$
   $$
   (\ell^2 P_q^\pm(d))(\ell^2 Q_q^\pm(d)) \ge \frac{\omega_\pm(q)^2}{16}, \qquad \ell^2\left(P_q^\pm(d) + Q_q^\pm(d)\right) \ge \frac{\omega_\pm(q)}{2},
   $$
   *with equality in $\ell^2(P_q + Q_q) = \omega_q/2$ (resp. $\ell^2(P_q^\pm(d)+Q_q^\pm(d)) = \omega_\pm(q)/2$) if and only if $\rho_{\pm q}\psi_0$ (resp. $\rho_{\pm q}^\pm\Psi_d$) is an exact eigenstate of $H_N - E_N$ with eigenvalue $\omega_q$ (resp. of $H_N(d) - E_N(d)$ with eigenvalue $\omega_\pm(q)$).*

3. *(Exact third-moment sum rules)* *With $p_i = -i\nabla_{x_i}$ and $p_i^{(x)} = -i\nabla_{x_i}$, $p_i^{(y)} = -i\nabla_{y_i}$,*
   $$
   m_3(q) = \frac{|q|^6}{8} + \frac{3|q|^2}{2N}\sum_{i=1}^N \langle (q\cdot p_i)^2 \rangle + \frac{1}{2}\omega_q^2 |q|^2 + R_N^{\mathrm{int}}(q),
   $$
   $$
   m_3^\pm(q; d) = \frac{|q|^6}{8} + \frac{3|q|^2}{4N}\sum_{\alpha\in\{x,y\}}\sum_{i=1}^N \langle (q\cdot p_i^{(\alpha)})^2 \rangle_d + \frac{1}{2}\omega_\pm(q)^2 |q|^2 + R_{N,d}^{\mathrm{int},\pm}(q),
   $$
   *where, with the convention $\hat{v}(0) = \hat{w}_d(0) := 0$ (zero mode omitted) and*
   $$
   B_v(q,k) := (q\cdot(k+q))^2\hat{v}(k+q) + (q\cdot(k-q))^2\hat{v}(k-q) - 2(q\cdot k)^2\hat{v}(k),
   $$
   *the single-layer correlation remainder is (corrected in Revision 2)*
   $$
   R_N^{\mathrm{int}}(q) = -\frac{|q|^4\hat{v}(q)}{2\ell^2} + \frac{1}{4\ell^2}\sum_{k \neq 0} B_v(q,k)\left(S_N(k) - 1\right).
   $$
   *Here the $k = \pm q$ terms are included in the sum; together they equal $\frac{|q|^4}{\ell^2}(2\hat{v}(2q) - \hat{v}(q))(S_N(q) - 1)$. The bilayer correlation remainder, written out in full, is*
   $$
   R_{N,d}^{\mathrm{int},\pm}(q) = -\frac{|q|^4\hat{v}(q)}{2\ell^2} + \frac{1}{4\ell^2}\sum_{k \neq 0} B_v(q,k)\left(\frac{S_d^{(x)}(k) + S_d^{(y)}(k)}{2} - 1\right) + \frac{1}{4\ell^2}\sum_{k \neq 0} B_w^\pm(q,k)\,C_d(k),
   $$
   $$
   B_w^\pm(q,k) := \pm(q\cdot(k+q))^2\hat{w}_d(k+q) \pm (q\cdot(k-q))^2\hat{w}_d(k-q) - 2(q\cdot k)^2\hat{w}_d(k),
   $$
   *where $S_d^{(\alpha)}(k) := \frac{1}{N}\langle |\rho_k^{(\alpha)}|^2 \rangle_d$ and $C_d(k) := \frac{1}{N}\langle \rho_{-k}^{(x)}\rho_k^{(y)} \rangle_d$ (so $C_d(-k) = \overline{C_d(k)}$ and the last sum is real). For the Coulomb potentials the $k$-sums are understood as limits of partial sums over $|k| \le K$, $K \to \infty$, as in Revision 1; we have not re-examined their convergence in this revision. For cut-off potentials the sums are finite.*

4. *(Cauchy-Schwarz moment consequences)* *For every $q \neq 0$,*
   $$
   m_2(q) \le \frac{|q|}{\sqrt{2}}\sqrt{m_3(q)}, \qquad \ell^2 Q_q \le \frac{\sqrt{m_3(q)}}{2\sqrt{2}\,|q|}, \qquad S_N(q) \ge \frac{|q|^3}{2\sqrt{2\,m_3(q)}},
   $$
   *and identically for $m_2^\pm(q;d)$, $Q_q^\pm(d)$, and $S_N^\pm(q;d) := m_0^\pm(q;d)$ with $m_3^\pm(q;d)$.*

### Proof of Theorem 4

*(1) f-sum rules.* Because $V^{(x)}$ and $W_{N,d}$ are multiplication operators, $[H_N, \rho_q] = [T^{(x)}, \rho_q] = -\frac{1}{2}\sum_{i=1}^N (q\cdot p_i e^{-iq\cdot x_i} + e^{-iq\cdot x_i} q\cdot p_i)$. Using $[e^{iq\cdot x_i}, -q\cdot p_i] = |q|^2 e^{iq\cdot x_i}$, we obtain the operator identity
$$
[\rho_{-q}, [H_N, \rho_q]] = N |q|^2.
$$
Taking the ground-state expectation value $\langle \psi_0, \cdot \psi_0 \rangle$ yields
$$
\langle \rho_q\psi_0, (H_N - E_N)\rho_q\psi_0 \rangle + \langle \rho_{-q}\psi_0, (H_N - E_N)\rho_{-q}\psi_0 \rangle = N |q|^2,
$$
so $m_1(q) = |q|^2/2$. For the coupled bilayer, $[H_N(d), \rho_q^\pm] = \frac{1}{\sqrt{2}}([T^{(x)}, \rho_q^{(x)}] \pm [T^{(y)}, \rho_q^{(y)}])$, and since $x$- and $y$-operators commute,
$$
[\rho_{-q}^\pm, [H_N(d), \rho_q^\pm]] = \frac{1}{2}\left([\rho_{-q}^{(x)}, [T^{(x)}, \rho_q^{(x)}]] + [\rho_{-q}^{(y)}, [T^{(y)}, \rho_q^{(y)}]]\right) = \frac{1}{2}(N|q|^2 + N|q|^2) = N|q|^2,
$$
giving $m_1^\pm(q;d) = |q|^2/2$.

*(2) Mode-energy inequalities.* By the spectral theorem for the non-negative self-adjoint operator $H_N - E_N$, there is a non-negative Borel measure $\mu_q$ on $[0, \infty)$ such that $m_k(q) = \int_0^\infty \omega^k\,d\mu_q(\omega)$ for $k = 0, 1, 2, 3$. By Cauchy-Schwarz,
$$
\frac{|q|^4}{4} = m_1(q)^2 \le m_0(q) m_2(q) = \left(\frac{2|q|^2}{\omega_q^2}\ell^2 P_q\right)\left(2|q|^2\ell^2 Q_q\right) = \frac{4|q|^4}{\omega_q^2}(\ell^2 P_q)(\ell^2 Q_q),
$$
so $(\ell^2 P_q)(\ell^2 Q_q) \ge \omega_q^2/16$. By AM-GM, $\ell^2(P_q + Q_q) \ge 2\sqrt{(\ell^2 P_q)(\ell^2 Q_q)} \ge \omega_q/2$. Equality in Cauchy-Schwarz holds iff $\mu_q$ is supported on a single point $\omega_* > 0$, and equality in AM-GM holds iff $\ell^2 P_q = \ell^2 Q_q = \omega_q/4$, which fixes $\omega_* = m_1(q)/m_0(q) = \omega_q$. The exact same proof applies to $\rho_q^\pm$ with $\omega_\pm(q)$ in place of $\omega_q$.

*(3) Third-moment sum rules.* Set $A_q := [H_N, \rho_q]$, so $A_q^\dagger = -[H_N, \rho_{-q}]$. Then
$$
2N m_3(q) = \langle A_q\psi_0, (H_N - E_N) A_q\psi_0 \rangle + \langle A_q^\dagger\psi_0, (H_N - E_N) A_q^\dagger\psi_0 \rangle = \langle \psi_0, [A_q^\dagger, [H_N, A_q]] \psi_0 \rangle.
$$
Split $[A_q^\dagger, [H_N, A_q]] = [A_q^\dagger, [T^{(x)}, A_q]] + [A_q^\dagger, [V^{(x)}, A_q]]$.
- *Kinetic part:* In the single-particle plane-wave basis $|k\rangle$, $a_q |k\rangle = -(q\cdot k - |q|^2/2)|k-q\rangle$ and $a_q^\dagger |k\rangle = -(q\cdot k + |q|^2/2)|k+q\rangle$. With $T(k) = |k|^2/2$,
  $$
  \langle k | [a_q^\dagger, [T, a_q]] | k \rangle = (q\cdot k + |q|^2/2)^3 - (q\cdot k - |q|^2/2)^3 = 3|q|^2(q\cdot k)^2 + \frac{|q|^6}{4},
  $$
  using $(u+v)^3 - (u-v)^3 = 6u^2 v + 2v^3$. Summing over $i=1,\dots,N$ and dividing by $2N$ gives $\frac{|q|^6}{8} + \frac{3|q|^2}{2N}\sum_{i=1}^N \langle (q\cdot p_i)^2 \rangle$.
- *Single-layer potential part:* Using $[V^{(x)}, A_q] = -i\sum_i e^{-iq\cdot x_i}(q\cdot\nabla_{x_i} V^{(x)})$ and $[A_q^\dagger, F] = i\sum_j e^{iq\cdot x_j}(q\cdot\nabla_{x_j} F)$, together with translation invariance $\sum_i \nabla_{x_i} V^{(x)} = 0$, we obtain
  $$
  [A_q^\dagger, [V^{(x)}, A_q]] = \sum_{i\neq j}\left(1 - e^{iq\cdot(x_j - x_i)}\right)(q\cdot\nabla)^2 v_\ell(x_i - x_j).
  $$
  Substituting $(q\cdot\nabla)^2 v_\ell(r) = -\frac{1}{\ell^2}\sum_{k\neq 0} (q\cdot k)^2 \hat{v}(k) e^{ik\cdot r}$ and writing $\sum_{i\neq j} e^{ik\cdot(x_i-x_j)} = |\rho_k|^2 - N$ (valid also for $k=0$, where $|\rho_0|^2 = N^2$), we obtain the operator identity
  $$
  [A_q^\dagger, [V^{(x)}, A_q]] = -\frac{1}{\ell^2}\sum_{k\neq 0}(q\cdot k)^2\hat{v}(k)\left[\left(|\rho_k|^2 - N\right) - \left(|\rho_{k-q}|^2 - N\right)\right].
  $$
  Take the expectation and set $\Pi(k) := \langle |\rho_k|^2 \rangle - N$, so that $\Pi(k) = N(S_N(k)-1)$ for $k \neq 0$ and $\Pi(0) = N(N-1)$. The only term with $k - q = 0$ is $k = q$. It contributes $+\frac{1}{\ell^2}|q|^4\hat{v}(q)\,N(N-1)$, which after division by $2N$ is $\frac{N}{2\ell^2}|q|^4\hat{v}(q) - \frac{1}{2\ell^2}|q|^4\hat{v}(q)$. In the remaining terms of the second sum substitute $k \to k+q$. The value $k = -q$ that this excludes carries the factor $(q\cdot 0)^2\hat{v}(0) = 0$ in our convention $\hat{v}(0) := 0$, so the result is $\frac{1}{2\ell^2}\sum_{k\neq 0}\left[(q\cdot(k+q))^2\hat{v}(k+q) - (q\cdot k)^2\hat{v}(k)\right](S_N(k)-1)$. The left side is invariant under $q \to -q$ (exchange $i \leftrightarrow j$ and use that $v_\ell$ is even), so averaging over $\pm q$ gives
  $$
  \frac{1}{2N}\langle [A_q^\dagger, [V^{(x)}, A_q]] \rangle = \frac{1}{2}\omega_q^2 |q|^2 - \frac{|q|^4\hat{v}(q)}{2\ell^2} + \frac{1}{4\ell^2}\sum_{k\neq 0}B_v(q,k)\left(S_N(k)-1\right) = \frac{1}{2}\omega_q^2|q|^2 + R_N^{\mathrm{int}}(q).
  $$
  *Correction in Revision 2.* Revision 1 gave the diagonal term as $-\frac{|q|^4\hat{v}(q)}{2\ell^2}S_N(q)$ and omitted the $k = \pm q$ terms of the sum. Both errors came from the step "$N(N-1) - N(S_N(-q) - 1) = N^2 - N S_N(q)$", which moved a term that belongs to the correlation sum into the diagonal term. The $k = \pm q$ terms of the sum contribute $\frac{|q|^4}{\ell^2}(2\hat{v}(2q) - \hat{v}(q))(S_N(q) - 1)$ in total. In `verify_certificate.py`, P12 checks the corrected formula exactly by evaluating the left side directly in position space. It uses $N = 2$ and $N = 5$ particles at explicit configurations, three wavevectors and two cut-off potentials. N13 rejects the Revision 1 formula, and N14 rejects the variant that has the corrected diagonal term but drops the $k = \pm q$ terms.
- *Coupled-bilayer potential part (written out in full in Revision 2):* Let $A_q^{(\alpha)} := [T^{(\alpha)}, \rho_q^{(\alpha)}]$ and $A_q^\pm := [H_N(d), \rho_q^\pm] = \frac{1}{\sqrt{2}}(A_q^{(x)} \pm A_q^{(y)})$. As in the single-layer case, $2N m_3^\pm(q;d) = \langle [(A_q^\pm)^\dagger, [H_N(d), A_q^\pm]] \rangle_d$. The kinetic part is half the sum of the two single-layer kinetic terms, which gives the first two terms of $m_3^\pm$. We have $[V^{(x)}, A_q^{(y)}] = 0$, and $[V^{(x)}, A_q^{(x)}]$ is a multiplication operator in the $x$ variables, so it commutes with $A_q^{(y)}$. Hence $[(A_q^\pm)^\dagger, [V^{(x)} + V^{(y)}, A_q^\pm]] = \frac{1}{2}\left([(A_q^{(x)})^\dagger, [V^{(x)}, A_q^{(x)}]] + [(A_q^{(y)})^\dagger, [V^{(y)}, A_q^{(y)}]]\right)$, and the single-layer computation applies in each layer, with $S_N$ replaced by $S_d^{(x)}$ and $S_d^{(y)}$. For the interlayer part write $f := (q\cdot\nabla)^2 w_{\ell,d}$. The same calculus gives
  $$
  [(A_q^{(x)})^\dagger, [W_{N,d}, A_q^{(x)}]] = \sum_{i,j} f(x_i - y_j) - i|q|^2\sum_i q\cdot\nabla_{x_i}W_{N,d}, \qquad
  [(A_q^{(y)})^\dagger, [W_{N,d}, A_q^{(y)}]] = \sum_{i,j} f(x_i - y_j) - i|q|^2\sum_j q\cdot\nabla_{y_j}W_{N,d},
  $$
  $$
  [(A_q^{(x)})^\dagger, [W_{N,d}, A_q^{(y)}]] = -\sum_{i,j} e^{iq\cdot(x_i - y_j)} f(x_i - y_j), \qquad
  [(A_q^{(y)})^\dagger, [W_{N,d}, A_q^{(x)}]] = -\sum_{i,j} e^{-iq\cdot(x_i - y_j)} f(x_i - y_j).
  $$
  The first-order terms cancel in the sum, because $\sum_i \nabla_{x_i}W_{N,d} = -\sum_j \nabla_{y_j}W_{N,d}$. Therefore
  $$
  [(A_q^\pm)^\dagger, [W_{N,d}, A_q^\pm]] = \sum_{i,j=1}^N \left(1 \mp \cos(q\cdot(x_i - y_j))\right) f(x_i - y_j).
  $$
  With $f(r) = -\frac{1}{\ell^2}\sum_{k\neq 0}(q\cdot k)^2\hat{w}_d(k)e^{ik\cdot r}$ and $\sum_{i,j}e^{ik\cdot(x_i - y_j)} = \rho^{(x)}_{-k}\rho^{(y)}_k$, this gives
  $$
  \frac{1}{2N}\langle [(A_q^\pm)^\dagger, [W_{N,d}, A_q^\pm]] \rangle_d = -\frac{1}{2\ell^2}\sum_{k\neq 0}(q\cdot k)^2\hat{w}_d(k)\left[C_d(k) \mp \frac{1}{2}\left(C_d(k+q) + C_d(k-q)\right)\right], \qquad C_d(0) = N.
  $$
  The terms with $k \pm q = 0$ give $\pm\frac{N}{2\ell^2}|q|^4\hat{w}_d(q) = \pm\frac{1}{2}(2\pi n|q|e^{-|q|d})|q|^2$. Shifting $k \to k \mp q$ in the other terms (with $\hat{w}_d(0) := 0$) gives $\frac{1}{4\ell^2}\sum_{k\neq 0}B_w^\pm(q,k)\,C_d(k)$. No diagonal correction appears here, because $\rho^{(x)}_{-k}\rho^{(y)}_k$ contains no self-interaction terms. Adding the intralayer contribution $\frac{1}{2}\omega_q^2|q|^2 - \frac{|q|^4\hat{v}(q)}{2\ell^2} + \frac{1}{4\ell^2}\sum_{k\neq 0}B_v(q,k)\left(\frac{S_d^{(x)}(k) + S_d^{(y)}(k)}{2} - 1\right)$ gives $\frac{1}{2}\omega_\pm(q)^2|q|^2 + R_{N,d}^{\mathrm{int},\pm}(q)$, with $R_{N,d}^{\mathrm{int},\pm}$ as stated in Theorem 4(3). P17 checks this formula exactly by direct position-space evaluation. It uses two configurations with $N = 2$ and $N = 3$ particles per layer, three wavevectors, both signs, and cut-off $v$ and $w$. N15 rejects the Revision 1 verbal description ("all $k \neq 0, \pm q$ terms plus the $-S_N$ diagonal subtraction").

*(4) Cauchy-Schwarz consequences.* For the spectral measure $\mu_q$, $m_2(q)^2 \le m_1(q) m_3(q) = \frac{|q|^2}{2} m_3(q)$, giving $m_2(q) \le \frac{|q|}{\sqrt{2}}\sqrt{m_3(q)}$ and $\ell^2 Q_q = \frac{m_2(q)}{2|q|^2} \le \frac{\sqrt{m_3(q)}}{2\sqrt{2}|q|}$. Combined with $m_1(q)^2 \le m_0(q) m_2(q)$, we obtain $S_N(q) = m_0(q) \ge \frac{|q|^4}{4 m_2(q)} \ge \frac{|q|^3}{2\sqrt{2\,m_3(q)}}$. The exact same inequalities hold for the bilayer $\pm$ modes. $\blacksquare$

---

## Theorem 5: Exact Unitary Displacement and Collective-Mode Squeezing Functionals

**Theorem 5.** *Let $\Psi_0 = \psi_0^{(x)} \otimes \psi_0^{(y)}$ be the momentum-eigenstate product of single-layer ground states from Theorem 3.*

1. *(Exact one-layer unitary displacement curvature; corrected in Revision 3)* *For any real even coefficients $\{\alpha_q\}_{q\neq 0}$ ($\alpha_q = \alpha_{-q} \in \mathbb{R}$, finitely supported), define the self-adjoint displacement generator*
   $$
   G := \frac{1}{\ell^2}\sum_{q\neq 0} \alpha_q \left(i A_q^{(x)}\right)\rho_{-q}^{(y)}, \qquad A_q^{(x)} := [H_N^{(x)}, \rho_q^{(x)}],
   $$
   *and the unitary family $U(t) := e^{itG}$ with energy $f(t) := \langle \Psi_0, e^{-itG} H_N(d) e^{itG} \Psi_0 \rangle$. Here $\psi_0^{(x)} = \psi_0$ is a single-layer ground state that is a momentum eigenstate with total momentum $K$, and $\psi_0^{(y)}$ is either $\psi_0$ or its spatial inversion $P\psi_0$, $(P\psi)(x_1,\dots,x_N) := \psi(-x_1,\dots,-x_N)$ (spins unchanged), which is again a ground state, with momentum $-K$. For a single-layer state $\psi$ write $M_k^{\psi}(q) := \langle \rho_q\psi, (H_N - E_N)^k \rho_q\psi \rangle$ ($k = 0,\dots,3$) for the unsymmetrised moments, so that the $\pm q$-symmetrised moments of Theorem 4 are $m_k(q) = \frac{1}{2N}(M_k^{\psi_0}(q) + M_k^{\psi_0}(-q))$ and $S_N(q) = m_0(q) = M_0^{\psi_0}(q)/N$. These symmetrised quantities are the same for $\psi_0$ and $P\psi_0$. Then $f(0) = 2E_N$ and the first derivative is strictly extensive:*
   $$
   \frac{f'(0)}{\ell^2} = -\frac{n^2}{\ell^2}\sum_{q\neq 0} \hat{w}_d(q)\,\alpha_q |q|^2 S_N(q).
   $$
   *(a) (General $H_0$-curvature, valid for every $K$.)*
   $$
   f''_0(0) := \langle \Psi_0, [G, [H_0, G]] \Psi_0 \rangle = \frac{2}{\ell^4}\sum_{q\neq 0} \alpha_q^2\left[M_3^{\psi_0^{(x)}}(q)\,M_0^{\psi_0^{(y)}}(q) + M_2^{\psi_0^{(x)}}(q)\,M_1^{\psi_0^{(y)}}(-q)\right].
   $$
   *(b) (Symmetric form.) Suppose hypothesis*
   *(S): $\psi_0^{(y)} = \psi_0$ and $P\psi_0 = c\,\psi_0$ for some $|c| = 1$ (this holds automatically when the ground state of $H_N$ is non-degenerate, and forces $K = 0$).*
   *Then*
   $$
   \frac{f''_0(0)}{\ell^2} = \frac{n^2}{\ell^2}\sum_{q\neq 0} \alpha_q^2\left(2 m_3(q) S_N(q) + |q|^2 m_2(q)\right).
   $$
   *Without (S), the same formula holds exactly for the inversion-averaged functional $\bar f(t) := \operatorname{tr}\big(\bar\varrho\, e^{-itG} H_N(d) e^{itG}\big)$ with the layer-wise averaged product state $\bar\varrho := \bar\varrho_x \otimes \bar\varrho_y$, $\bar\varrho_\alpha := \frac{1}{2}\big(|\psi_0\rangle\langle\psi_0| + |P\psi_0\rangle\langle P\psi_0|\big)$: $\bar f(0) = 2E_N$, $\bar f'(0)$ is given by the formula for $f'(0)$ above, and $\bar f''_0(0) := \operatorname{tr}(\bar\varrho\,[G,[H_0,G]]) = n^2\sum_{q\neq 0}\alpha_q^2(2 m_3(q) S_N(q) + |q|^2 m_2(q))$. If (S) holds, $\bar\varrho = |\Psi_0\rangle\langle\Psi_0|$ and nothing changes.* *Without (S) the formula can fail for the pure state $\Psi_0$: for free fermions with $N = 3$, momenta $0, 0$ and $(1,0)$ in units of $2\pi/\ell$, and $\alpha_q = 1$ only for $q = (\pm 1, 0)$, the left side of (a) is $22$ and the symmetric formula gives $24$ (with the common factor $\ell^{-4}$ removed), and for $\psi_0^{(y)} = P\psi_0$ the left side is $26$. So the symmetric formula is neither exact nor a one-sided bound for pure states in general.*

   *(c) (Quadratic minimum.) Defining $\delta_q := \frac{m_3(q)}{\frac{1}{2}\omega_q^2 |q|^2} - 1 > -1$, under (S), or for the inversion-averaged functional $\bar f$ in place of $f$, the unconstrained minimum over $\{\alpha_q\}$ satisfies (no upper bound on $S_N(q)$ is needed)*
   $$
   \min_{\{\alpha_q\}} \frac{1}{\ell^2}\left(f'(0) + \frac{1}{2}f''_0(0)\right)
   = -\frac{n^2}{2\ell^2}\sum_{q\neq 0}\frac{\hat{w}_d(q)^2 |q|^4 S_N(q)^2}{2 m_3(q) S_N(q) + |q|^2 m_2(q)}
   \le -\frac{1}{8\ell^2}\sum_{q\neq 0} \frac{\omega_q\, e^{-2|q|d}}{(1 + \delta_q)^{3/2}}.
   $$
   *In the plasmonic limit $\delta_q \to 0$ and $\ell \to \infty$, the right-hand side converges to $-\frac{3}{256}\sqrt{n}\,d^{-5/2} = -\kappa_1\sqrt{n}\,d^{-5/2}$. For the pure product state $\Psi_0$ without (S) (either choice of $\psi_0^{(y)}$), we prove only the weaker bound*
   $$
   \min_{\{\alpha_q\}} \frac{1}{\ell^2}\left(f'(0) + \frac{1}{2}f''_0(0)\right)
   \le -\frac{n^2}{2\ell^2}\sum_{q\neq 0}\frac{\hat{w}_d(q)^2 |q|^4 S_N(q)^2}{2 m_3(q) S_N(q) + 2|q|^2 m_2(q)}
   \le -\frac{1}{12\ell^2}\sum_{q\neq 0} \frac{\omega_q\, e^{-2|q|d}}{(1 + \delta_q)^{3/2}},
   $$
   *whose right-hand side converges to $-\frac{1}{128}\sqrt{n}\,d^{-5/2} = -\frac{2}{3}\kappa_1\sqrt{n}\,d^{-5/2}$ in the same limit.*

2. *(Exact harmonic squeezing algebraic collapse to $\kappa$)* *For each $q \in \Lambda_\ell^* \setminus \{0\}$, define the quadratic collective-mode squeezing functional with parameters $\theta_q^\pm \in \mathbb{R}$:*
   $$
   \mathcal{Q}_q^{\mathrm{sq}}(\theta_q^+, \theta_q^-) := \left[e^{2\theta_q^+}(1+e^{-|q|d}) + e^{2\theta_q^-}(1-e^{-|q|d}) - 2\right] P_q
   + \left[e^{-2\theta_q^+} + e^{-2\theta_q^-} - 2\right] Q_q.
   $$
   *Choosing the harmonic squeezing parameters $e^{2\theta_q^\pm} := (1 \pm e^{-|q|d})^{-1/2}$, the coefficients of $P_q$ and $Q_q$ become identically equal and strictly negative:*
   $$
   \mathcal{Q}_q^{\mathrm{sq}}(\theta_q^+, \theta_q^-) = (P_q + Q_q)\left[\sqrt{1 + e^{-|q|d}} + \sqrt{1 - e^{-|q|d}} - 2\right].
   $$
   *By the f-sum rule $\ell^2(P_q + Q_q) \ge \omega_q/2$ (Theorem 4(2)),*
   $$
   \sum_{q\neq 0} \mathcal{Q}_q^{\mathrm{sq}}(\theta_q^+, \theta_q^-) \le \frac{1}{2\ell^2}\sum_{q\neq 0} \omega_q\left[\sqrt{1 + e^{-|q|d}} + \sqrt{1 - e^{-|q|d}} - 2\right] \xrightarrow{\ell\to\infty} -\kappa\sqrt{n}\,d^{-5/2}.
   $$

### Proof of Theorem 5

*(1) Unitary displacement.* Since $(A_q^{(x)})^\dagger = -A_{-q}^{(x)}$, $(i A_q^{(x)})^\dagger = i A_{-q}^{(x)}$, so $\alpha_q = \alpha_{-q} \in \mathbb{R}$ implies $G^\dagger = G$. Write $\psi_x := \psi_0^{(x)}$ and $\psi_y := \psi_0^{(y)}$. Because $H_0 \Psi_0 = 2E_N\Psi_0$, $\langle \Psi_0, i[H_0, G]\Psi_0 \rangle = 0$, and hence
$$
f'(0) = \langle \Psi_0, i[W_{N,d}, G]\Psi_0 \rangle = \frac{i}{\ell^4}\sum_{k,q\neq 0} \hat{w}_d(k)\alpha_q\, i[\rho_k^{(x)}, A_q^{(x)}]\rho_{-k}^{(y)}\rho_{-q}^{(y)}.
$$
Since $[\rho_k^{(x)}, A_q^{(x)}] = -(k\cdot q)\rho_{k+q}^{(x)}$ and $\langle \psi_x, \rho_{k+q}^{(x)}\psi_x \rangle = N\delta_{k+q, 0}$ (momentum conservation), only $k = -q$ survives, giving
$$
f'(0) = -\frac{N}{\ell^4}\sum_{q\neq 0} \hat{w}_d(q)\alpha_q |q|^2 \langle \rho_q^{(y)}\rho_{-q}^{(y)} \rangle_{\psi_y} = -n^2\sum_{q\neq 0}\hat{w}_d(q)\alpha_q |q|^2 S_N(q),
$$
because $\langle \rho_q\rho_{-q}\rangle_{\psi} = M_0^{\psi}(-q) = M_0^{\psi}(q)$ (the $\rho$'s commute) and $M_0^{P\psi_0}(q) = M_0^{\psi_0}(-q)$; so $S_N$ is even in $q$ and the same for $\psi_0$ and $P\psi_0$.

*(a) General curvature (Revision 3).* We have $f''_0(0) = \langle \Psi_0, [G, [H_0, G]]\Psi_0 \rangle = 2\langle G\Psi_0, (H_0 - 2E_N)G\Psi_0 \rangle$ and $G\Psi_0 = \ell^{-2}\sum_q \alpha_q\, (iA_q\psi_x)\otimes(\rho_{-q}\psi_y)$. The vector $A_q\psi_x$ has momentum $K_x - q$, so terms with $q \neq q'$ are orthogonal. Since $A_q\psi_x = (H_N - E_N)\rho_q\psi_x$ and $(H_0 - 2E_N)(\phi\otimes\chi) = ((H_N - E_N)\phi)\otimes\chi + \phi\otimes(H_N - E_N)\chi$,
$$
f''_0(0) = \frac{2}{\ell^4}\sum_{q\neq 0}\alpha_q^2\Big[\langle A_q\psi_x, (H_N - E_N)A_q\psi_x\rangle\,\|\rho_{-q}\psi_y\|^2 + \|A_q\psi_x\|^2\,\langle \rho_{-q}\psi_y, (H_N - E_N)\rho_{-q}\psi_y\rangle\Big],
$$
which is (a): $M_3^{\psi_x}(q)M_0^{\psi_y}(-q) + M_2^{\psi_x}(q)M_1^{\psi_y}(-q)$ with $M_0^{\psi_y}(-q) = M_0^{\psi_y}(q)$. This uses only translation invariance and $H_N\psi = E_N\psi$, so it holds for the interacting $H_N$.

*Where Revision 2 went wrong.* Pair the terms $q$ and $-q$ (same $\alpha_q$). The $M_3 M_0$ terms give $M_0^{\psi_y}(q)(M_3^{\psi_x}(q) + M_3^{\psi_x}(-q))$, which is already in symmetrised form. The f-sum rule fixes only the sum $M_1^{\psi}(q) + M_1^{\psi}(-q) = \langle[\rho_{-q},[H_N,\rho_q]]\rangle = N|q|^2$. Writing $M_1^{\psi_y}(\pm q) = \frac{N|q|^2}{2} \pm D_y(q)$, the cross terms are
$$
M_2^{\psi_x}(q)M_1^{\psi_y}(-q) + M_2^{\psi_x}(-q)M_1^{\psi_y}(q) = \frac{N|q|^2}{2}\big(M_2^{\psi_x}(q) + M_2^{\psi_x}(-q)\big) - D_y(q)\big(M_2^{\psi_x}(q) - M_2^{\psi_x}(-q)\big).
$$
Revision 2 kept only the first term; the second need not vanish when $K \neq 0$. In the maintainer's free-fermion example ($q = (1,0)$, momenta in units of $2\pi/\ell$, energies in units of $(2\pi/\ell)^2$) one finds $(M_0, M_1, M_2, M_3)(q) = (2, 1, \frac{1}{2}, \frac{1}{4})$ and $(M_0, M_1, M_2, M_3)(-q) = (2, 2, \frac{5}{2}, \frac{7}{2})$. This gives $2[(\frac{1}{4}\cdot 2 + \frac{1}{2}\cdot 2) + (\frac{7}{2}\cdot 2 + \frac{5}{2}\cdot 1)] = 22$, while the symmetric formula gives $2\cdot 9\cdot(2\cdot\frac{5}{8}\cdot\frac{2}{3} + \frac{1}{2}) = 24$, as the maintainer stated. With $\psi_y = P\psi_0$ the sign of $D_y$ flips and the value is $26$.

*(b) Symmetric form.* $P$ commutes with $H_N$ ($v_\ell$ is even and $P$ maps the torus to itself and preserves antisymmetry), and $P\rho_qP^{-1} = \rho_{-q}$. Hence $M_k^{P\psi}(q) = M_k^{\psi}(-q)$. Under (S), $M_k^{\psi_0}$ is even in $q$, so $D_y = 0$ and $M_2^{\psi_x}(q) - M_2^{\psi_x}(-q) = 0$. The pair sum is then $2N^2(2 m_3(q) S_N(q) + |q|^2 m_2(q))$, which gives (b). If the ground state is non-degenerate, $P\psi_0$ is a ground state and so $P\psi_0 = c\,\psi_0$. Since $PK = -K$ on $\Lambda_\ell^*$, this forces $K = 0$. For $\bar f$, everything is linear in $\bar\varrho = \frac{1}{4}\sum_{\sigma_x,\sigma_y}|\psi_{\sigma_x}\otimes\psi_{\sigma_y}\rangle\langle\psi_{\sigma_x}\otimes\psi_{\sigma_y}|$ ($\psi_\sigma \in \{\psi_0, P\psi_0\}$). So $\bar f(0) = 2E_N$, and $\bar f'(0)$ and $\bar f''_0(0)$ are the averages of the four pure-state values. In (a) the averages factor: the average of $M_k^{\psi_\sigma}(q)$ is $N m_k(q)$, which is even in $q$, so the correction term averages to $0$ (averaging one layer already suffices). This gives (b) for $\bar f$.

*(c) Quadratic minimum.* Since $\alpha_q = \alpha_{-q}$, write $L_q := -n^2\hat{w}_d(q)|q|^2 S_N(q)$ and $\bar C_q := \frac{1}{2}(C_q + C_{-q})$, where $C_q$ is the $q$-summand coefficient of $\alpha_q^2$ in $f''_0(0)$, so that $f'(0) + \frac{1}{2}f''_0(0) = \sum_{q\neq 0}(\alpha_q L_q + \frac{1}{2}\alpha_q^2\bar C_q)$. Minimising over each pair $\{q, -q\}$ gives $\min = -\sum_{q\neq 0} L_q^2/(2\bar C_q)$, and a larger $\bar C_q$ makes this less negative. Under (S) or for $\bar f$, $\bar C_q = n^2(2 m_3 S_N + |q|^2 m_2)$ exactly. In general $0 \le M_1^{\psi_y}(\mp q) \le N|q|^2$ (because both $M_1$'s are non-negative and sum to $N|q|^2$). So the cross terms are at most $N|q|^2(M_2^{\psi_x}(q) + M_2^{\psi_x}(-q))$, and $\bar C_q \le n^2(2 m_3 S_N + 2|q|^2 m_2)$. Minimizing then gives the two displayed equalities and inequalities. By Theorem 4(4), with $m_3(q) = \frac{1}{2}\omega_q^2 |q|^2 (1+\delta_q)$,
$$
m_2(q) \le \frac{1}{2}\omega_q |q|^2\sqrt{1+\delta_q}, \qquad S_N(q) \ge \frac{|q|^2}{2\omega_q\sqrt{1+\delta_q}},
$$
whence $\frac{2 m_3(q)}{S_N(q)} \le 2\omega_q^3(1+\delta_q)^{3/2}$ and $\frac{|q|^2 m_2(q)}{S_N(q)^2} \le 2\omega_q^3(1+\delta_q)^{3/2}$. In the symmetric case the denominator (divided by $S_N^2$) is at most $4\omega_q^3(1+\delta_q)^{3/2}$, so each mode contributes at most $-\frac{n^2 \hat{w}_d(q)^2 |q|^4}{8\omega_q^3 (1+\delta_q)^{3/2}} = -\frac{\omega_q e^{-2|q|d}}{8(1+\delta_q)^{3/2}}$ (using $n^2 \hat{w}_d(q)^2 |q|^4 = 4\pi^2 n^2 |q|^2 e^{-2|q|d} = \omega_q^4 e^{-2|q|d}$). In the general case it is at most $6\omega_q^3(1+\delta_q)^{3/2}$, giving $-\frac{\omega_q e^{-2|q|d}}{12(1+\delta_q)^{3/2}}$. As $\ell\to\infty$ and $\delta_q\to 0$, $\frac{1}{8\ell^2}\sum_{q\neq 0}\omega_q e^{-2|q|d} \to \frac{1}{8}\int \frac{d^2q}{(2\pi)^2}\sqrt{2\pi n|q|} e^{-2|q|d} = \frac{3}{256}\sqrt{n}\,d^{-5/2}$, and the $\frac{1}{12}$ version tends to $\frac{2}{3}\cdot\frac{3}{256} = \frac{1}{128}$ times $\sqrt{n}\,d^{-5/2}$.

*Checks.* P19 evaluates $f''_0(0)$ directly in free-fermion Fock space for three open-shell ground states with $K \neq 0$, for both $\psi_0^{(y)} \in \{\psi_0, P\psi_0\}$ and three choices of $\{\alpha_q\}$, and confirms (a) and the value $22$ in the maintainer's example. P20 confirms that the inversion average equals the symmetric formula, and that the formula holds for two inversion-symmetric closed shells ($N = 2, 10$). P21 checks the general pure-state bound and the constant $\frac{1}{12}$. N17--N19 reject, respectively, the Revision 2 formula for the $K \neq 0$ example, the factorisation of the cross term, and the claim that the symmetric formula is an upper bound for every pure product state.

*(2) Squeezing collapse.* Substituting $e^{2\theta_q^\pm} = (1 \pm e^{-|q|d})^{-1/2}$ into $\mathcal{Q}_q^{\mathrm{sq}}$ gives:
- Coefficient of $P_q$: $\frac{1+e^{-|q|d}}{\sqrt{1+e^{-|q|d}}} + \frac{1-e^{-|q|d}}{\sqrt{1-e^{-|q|d}}} - 2 = \sqrt{1+e^{-|q|d}} + \sqrt{1-e^{-|q|d}} - 2 < 0$.
- Coefficient of $Q_q$: $\sqrt{1+e^{-|q|d}} + \sqrt{1-e^{-|q|d}} - 2 < 0$.
Since both coefficients are equal and strictly negative, Theorem 4(2) ($\ell^2(P_q + Q_q) \ge \omega_q/2$) directly implies the stated upper bound, whose $\ell\to\infty$ limit is $-\kappa\sqrt{n}\,d^{-5/2}$ by Theorem 1(4). $\blacksquare$

---

## Former Theorem 6 (withdrawn in Revision 2)

Revision 1 stated an "Exact Conditional Reduction Theorem". Its hypotheses (U), (L1) and (L2) concerned the remainders of an arbitrary unitary $U_{\mathrm{sq}}(\Lambda)$ that realised the harmonic squeezing "up to nonlinear remainders", with the remainders $R_N^{\mathrm{fwd}}$ and $R_N^{\mathrm{inv}}$ defined by subtraction. As the maintainer pointed out, this is not a reduction. Because $U_{\mathrm{sq}}(\Lambda)$ was arbitrary, one may take $U_{\mathrm{sq}}(\Lambda)\Psi_0 = \Psi_d$ in (U), or $U_{\mathrm{sq}}(\Lambda)^\dagger\Psi_d = \Psi_0$ in (L1). Then, for example, $R_N^{\mathrm{fwd}}/\ell^2 = (E_N(d) - 2E_N)/\ell^2 - \sum_q \mathcal{Q}_q^{\mathrm{sq}}(\theta_q^+, \theta_q^-)$, and (U) turns back into a statement about the ground-state energies that is essentially the Milestone 1 inequality itself. The same happens with (L1) and the lower bound. So the hypotheses do not isolate a smaller missing input, and the claim that Theorem 6 identified "minimal missing inputs" is not supported.

We therefore withdraw Theorem 6 in full, including its Parts (1)--(3) and its proof. We do not replace it with a statement about an explicitly constructed unitary, because we have not constructed one with controlled remainders. In `verify_certificate.py`, P18 and N16 record the collapse algebra (with $U\Psi_0 = \Psi_d$, (U) is equivalent to the energy inequality). The exact algebraic identity for the inverse-squeezing coefficients (P15) is kept only as an identity.

Consequences: the quadratic functionals of Theorem 5 are correct statements about those quadratic expressions, but they are not by themselves bounds on $E_N(d) - 2E_N$. Milestones 1 and 2 and the full Task remain open in this submission.

---

## Summary of Proof Debt and Exact Open Bottlenecks

| Component | Status | Exact Mathematical Content |
|---|---|---|
| Exact series, monotonicity, and rational bracket for $\kappa$ | **Proved** (Theorem 1) | $\kappa = \frac{3}{32}\sum_{m=1}^\infty c_m m^{-5/2} \in (0.012562285, 0.012562286)$, $\kappa_1 = 3/256$ |
| Single-layer & bilayer stability + uniform kinetic bound | **Proved** (Theorem 2) | $E_N/N \ge -C_{\mathrm{stab}}\sqrt{n}$, $E_N(d)/N \ge -2C_{\mathrm{stab}}\sqrt{n}$ ($C_{\mathrm{stab}} = \frac{6\sqrt{6\pi}}{5\sqrt{7}}$) |
| Non-positivity, strict attraction, and rescaling law | **Proved** (Theorem 3) | $E_N(d) < 2E_N$ for all $N \ge 1, d > 0$; exact density-distance rescaling |
| Single-layer & coupled-bilayer f-sum and 3rd-moment rules | **Proved** (Theorem 4) | $\ell^2(P_q + Q_q) \ge \omega_q/2$, $\ell^2(P_q^\pm + Q_q^\pm) \ge \omega_\pm(q)/2$, exact $m_3, m_3^\pm$ (remainders corrected / written in full in Revision 2) |
| Unitary displacement & harmonic squeezing collapse | **Proved** (Theorem 5) | Quadratic displacement $\le -\frac{3}{256}\sqrt{n}\,d^{-5/2}$ under (S) or for the inversion-averaged layer state, $\le -\frac{1}{128}\sqrt{n}\,d^{-5/2}$ for pure product states in general (Theorem 5(1) corrected in Revision 3); squeezing functional $\le -\kappa\sqrt{n}\,d^{-5/2}$ (quadratic functionals only, not energy bounds) |
| Milestone 1 (upper bound) | **Open** (former Theorem 6(1) withdrawn in Revision 2) | No reduction is claimed; an explicitly constructed squeezing unitary with controlled remainders would be needed |
| Milestone 2 & sharp lower bound | **Open** (former Theorem 6(2) withdrawn in Revision 2) | No reduction is claimed; an upper bound on long-wavelength out-of-phase fluctuations is one natural missing ingredient, stated here as a heuristic only |
