# PC-90895: Exact Structural Obstructions, Magnetic-Potential Rigidity, Nash-Elsässer Algebraic Decomposition, and Newton-Nash Exponent Ledger for 2D Ideal MHD Below Hölder Exponent 1/3

## Scope and Status

This document establishes **Partial progress** on Physics Commons problem **PC-90895** (*Onsager-type flexibility below Hölder exponent $1/3$ for two-dimensional ideal MHD with non-constant cross-helicity*, 2D case of Buckmaster-Vicol / Miao-Nie-Ye Conjecture 1.1(b)). We prove **five unconditional theorems** (Theorems 1-5) and one **Exact Conditional Reduction Theorem** (Theorem 6) isolating the minimal unresolved one-step analytical proposition (**Proposition (2D-MHD-NN)**) that implies the full flexibility statement for every $\alpha \in (0, 1/3)$. Every algebraic identity, rational constant, LP exponent ceiling, and feasibility witness is independently certified in pure Python 3 exact rational/integer arithmetic in `verify_certificate.py` (`18/18` positive certificates `P01`-`P18` and `12/12` adversarial negative controls `N01`-`N12`; verbatim output in `check_output.txt`). We do **not** claim an unconditional resolution of PC-90895.

---

## 0. System, Weak Formulation, and Notation

Let $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z})^2$ and $T > 0$. The two-dimensional incompressible ideal magnetohydrodynamics (MHD) equations for $u, b : \mathbb{T}^2 \times [0,T] \to \mathbb{R}^2$ and scalar total pressure $p : \mathbb{T}^2 \times [0,T] \to \mathbb{R}$ are
$$\partial_t u + \operatorname{div}(u \otimes u - b \otimes b) + \nabla p = 0, \qquad \partial_t b + \operatorname{div}(u \otimes b - b \otimes u) = 0, \qquad \operatorname{div} u = \operatorname{div} b = 0,$$
with matrix divergence convention $(\operatorname{div} M)_j = \sum_{i=1}^2 \partial_i M_{ij}$ and spatial mean zero $\int_{\mathbb{T}^2} u(x,t)\,dx = \int_{\mathbb{T}^2} b(x,t)\,dx = 0$. Define the total energy and cross-helicity
$$\mathcal{E}(t) := \frac{1}{2}\int_{\mathbb{T}^2} \bigl(|u(x,t)|^2 + |b(x,t)|^2\bigr)\,dx, \qquad \mathcal{H}_c(t) := \int_{\mathbb{T}^2} u(x,t) \cdot b(x,t)\,dx,$$
and the Elsässer variables $z_+ := u + b$, $z_- := u - b$, with Elsässer energies $E_\pm(t) := \frac{1}{2}\int_{\mathbb{T}^2} |z_\pm(x,t)|^2\,dx$. Let
$$J := \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}, \qquad \nabla^\perp f := (-\partial_2 f, \partial_1 f), \qquad v \wedge w := v_1 w_2 - v_2 w_1.$$
Because $\operatorname{div} b = 0$ and $\int_{\mathbb{T}^2} b\,dx = 0$, there is a unique zero-mean scalar magnetic potential $\psi = (-\Delta)^{-1}(\partial_1 b_2 - \partial_2 b_1)$ such that $b = \nabla^\perp \psi = (-\partial_2 \psi, \partial_1 \psi)$, and the mean-square magnetic potential is
$$\mathcal{A}(t) := \frac{1}{2}\int_{\mathbb{T}^2} |\psi(x,t)|^2\,dx.$$

---

## Theorem 1 (Exact Elsässer Reformulation, CET/CKS Commutator Conservation Identities, and Anisotropic Rigidity)

**Statement.** Let $(u, b) \in C^0([0,T] \times \mathbb{T}^2; \mathbb{R}^2 \times \mathbb{R}^2)$ be a zero-mean weak solution of 2D incompressible ideal MHD.

1. **(Exact algebraic equivalence and discrete symmetries.)** In terms of $z_\pm = u \pm b$,
   $$u \otimes u - b \otimes b = \frac{1}{2}(z_+ \otimes z_- + z_- \otimes z_+), \qquad u \otimes b - b \otimes u = \frac{1}{2}(z_- \otimes z_+ - z_+ \otimes z_-),$$
   so the weak MHD system is equivalent to $\partial_t z_\pm + \operatorname{div}(z_\mp \otimes z_\pm) + \nabla p = 0$, $\operatorname{div} z_\pm = 0$. Moreover,
   $$\mathcal{E}(t) = \frac{1}{2}\bigl(E_+(t) + E_-(t)\bigr), \qquad \mathcal{H}_c(t) = \frac{1}{2}\bigl(E_+(t) - E_-(t)\bigr), \qquad |\mathcal{H}_c(t)| \le \mathcal{E}(t),$$
   with equality $|\mathcal{H}_c(t)| = \mathcal{E}(t)$ if and only if $z_-(\cdot,t) \equiv 0$ or $z_+(\cdot,t) \equiv 0$. The reflections $\mathcal{S}(u,b,p) = (u,-b,p)$ and $\mathcal{T}(u,b,p)(x,t) = (-u,b,p)(x,T-t)$ preserve the weak formulation and send $\mathcal{H}_c \mapsto -\mathcal{H}_c$; any solution with $E_+(t) \equiv E_-(t)$ (in particular $b \equiv 0$, $u \equiv 0$, or $u \cdot b \equiv 0$) forces $\mathcal{H}_c(t) \equiv 0$.
2. **(Exact CET/CKS commutator identity.)** Let $\varphi \in C_c^\infty(B_1(0))$ be radial, nonnegative, with $\int \varphi = 1$, $\varphi_\ell(x) = \ell^{-2}\varphi(x/\ell)$, and $f^\ell = \varphi_\ell * f$. Define $r^\pm_\ell := (z_\mp \otimes z_\pm)^\ell - z_\mp^\ell \otimes z_\pm^\ell$. Then pointwise,
   $$r^\pm_\ell(x,t) = \int_{\mathbb{T}^2} \varphi_\ell(y)\,\delta_y z_\mp(x,t) \otimes \delta_y z_\pm(x,t)\,dy - \bigl(z_\mp(x,t) - z_\mp^\ell(x,t)\bigr) \otimes \bigl(z_\pm(x,t) - z_\pm^\ell(x,t)\bigr),$$
   where $\delta_y f(x) := f(x-y) - f(x)$, and for all $0 < t_1 < t_2 < T$,
   $$E_\pm^\ell(t_2) - E_\pm^\ell(t_1) = -\int_{t_1}^{t_2} \Pi_\pm(\ell, t)\,dt, \qquad \Pi_\pm(\ell, t) := -\int_{\mathbb{T}^2} \nabla z_\pm^\ell(x,t) : r^\pm_\ell(x,t)\,dx.$$
   Accordingly, $\Pi_{\mathcal{E}}(\ell, t) = \frac{1}{2}(\Pi_+ + \Pi_-)$ and $\Pi_c(\ell, t) = \frac{1}{2}(\Pi_+ - \Pi_-)$.
3. **(Quantitative bounds and sharp isotropic/anisotropic thresholds.)** If $z_\pm \in C^0([0,T]; C^{\alpha_\pm}(\mathbb{T}^2))$ with $\alpha_\pm \in (0, 1)$, then for every $\ell > 0$ and $t \in [0,T]$,
   $$|\Pi_+(\ell, t)| \le 2(2\pi)^2 \|\nabla\varphi\|_{L^1} [z_-]_{C^{\alpha_-}} [z_+]_{C^{\alpha_+}}^2 \,\ell^{2\alpha_+ + \alpha_- - 1},$$
   $$|\Pi_-(\ell, t)| \le 2(2\pi)^2 \|\nabla\varphi\|_{L^1} [z_+]_{C^{\alpha_+}} [z_-]_{C^{\alpha_-}}^2 \,\ell^{\alpha_+ + 2\alpha_- - 1}.$$
   Consequently:
   - $E_+(t)$ is constant on $[0,T]$ whenever $2\alpha_+ + \alpha_- > 1$;
   - $E_-(t)$ is constant on $[0,T]$ whenever $\alpha_+ + 2\alpha_- > 1$;
   - Both $\mathcal{E}(t)$ and $\mathcal{H}_c(t)$ are constant whenever $\min(2\alpha_+ + \alpha_-, \alpha_+ + 2\alpha_-) > 1$ (isotropically $\alpha > 1/3$);
   - In the asymmetric regime $2\alpha_+ + \alpha_- > 1 \ge \alpha_+ + 2\alpha_-$, $E_+(t)$ is conserved, locking any variation to $\Delta \mathcal{H}_c = -\Delta \mathcal{E}$ (i.e., $\mathcal{E}(t) + \mathcal{H}_c(t) \equiv \text{const}$).

**Proof.**
*Part 1.* Expanding $z_+ \otimes z_- = (u+b)\otimes(u-b) = u\otimes u - u\otimes b + b\otimes u - b\otimes b$ and $z_- \otimes z_+ = u\otimes u + u\otimes b - b\otimes u - b\otimes b$, adding and subtracting yields the two matrix identities immediately (certified in `P01`; wrong sign rejected in `N01`). Adding and subtracting the weak momentum and induction equations gives $\partial_t z_\pm + \operatorname{div}(z_\mp \otimes z_\pm) + \nabla p = 0$. Expanding $|u \pm b|^2 = |u|^2 + |b|^2 \pm 2 u\cdot b$ and integrating over $\mathbb{T}^2$ yields $\mathcal{E} = \frac{1}{2}(E_+ + E_-)$ and $\mathcal{H}_c = \frac{1}{2}(E_+ - E_-)$; nonnegativity of $E_\pm$ gives $\mathcal{E} \pm \mathcal{H}_c = E_\pm \ge 0$, with equality iff $z_\pm \equiv 0$ (certified in `P02`). Checking the action of $\mathcal{S}$ and $\mathcal{T}$ on $(u,b)$ gives $(z_+, z_-) \mapsto (z_-, z_+)$ under $\mathcal{S}$ and $\mathcal{H}_c \mapsto -\mathcal{H}_c$ under both $\mathcal{S}$ and $\mathcal{T}$ (certified in `P03`; degeneracies rejected in `N02`).

*Part 2.* Expanding the right-hand side of the CET identity with $\int \varphi_\ell(y)\,dy = 1$ gives
$$\int \varphi_\ell(y)\,(z_\mp(x-y)-z_\mp(x))\otimes(z_\pm(x-y)-z_\pm(x))\,dy = (z_\mp\otimes z_\pm)^\ell - z_\mp^\ell\otimes z_\pm - z_\mp\otimes z_\pm^\ell + z_\mp\otimes z_\pm,$$
while $(z_\mp - z_\mp^\ell)\otimes(z_\pm - z_\pm^\ell) = z_\mp\otimes z_\pm - z_\mp^\ell\otimes z_\pm - z_\mp\otimes z_\pm^\ell + z_\mp^\ell\otimes z_\pm^\ell$; subtracting cancels all three cross/base terms identically, leaving $(z_\mp\otimes z_\pm)^\ell - z_\mp^\ell\otimes z_\pm^\ell = r^\pm_\ell$ (certified in `P04`). Mollifying the weak Elsässer equation in space gives $\partial_t z_\pm^\ell + \operatorname{div}(z_\mp^\ell \otimes z_\pm^\ell) + \nabla p^\ell = -\operatorname{div} r^\pm_\ell$ in $\mathcal{D}'((0,T)\times\mathbb{T}^2)$ with $\operatorname{div} z_\pm^\ell = 0$. Testing with $z_\pm^\ell$ (justified via time-mollification and letting the time-mollification parameter vanish using $z_\pm \in C^0([0,T]\times\mathbb{T}^2)$) eliminates $\int z_\pm^\ell \cdot \nabla p^\ell = 0$ and $\int z_\pm^\ell \cdot (z_\mp^\ell \cdot \nabla z_\pm^\ell) = \frac{1}{2}\int z_\mp^\ell \cdot \nabla |z_\pm^\ell|^2 = 0$, leaving $\frac{d}{dt} E_\pm^\ell(t) = \int_{\mathbb{T}^2} \nabla z_\pm^\ell : r^\pm_\ell\,dx = -\Pi_\pm(\ell, t)$.

*Part 3.* Since $\int \nabla\varphi_\ell(y)\,dy = 0$ and $\operatorname{supp}\varphi_\ell \subset B_\ell(0)$,
$$|\nabla z_\pm^\ell(x)| = \left|\int \nabla\varphi_\ell(y)\,(z_\pm(x-y) - z_\pm(x))\,dy\right| \le \|\nabla\varphi\|_{L^1} [z_\pm]_{C^{\alpha_\pm}} \ell^{\alpha_\pm - 1}.$$
Likewise $|\delta_y z_\pm(x)| \le [z_\pm]_{C^{\alpha_\pm}} \ell^{\alpha_\pm}$ on $|y| \le \ell$ and $|z_\pm(x) - z_\pm^\ell(x)| \le [z_\pm]_{C^{\alpha_\pm}} \ell^{\alpha_\pm}$, whence $\|r^\pm_\ell\|_{L^\infty} \le 2 [z_\mp]_{C^{\alpha_\mp}} [z_\pm]_{C^{\alpha_\pm}} \ell^{\alpha_+ + \alpha_-}$. Integrating over $\mathbb{T}^2$ (area $(2\pi)^2$) yields the stated bounds on $|\Pi_\pm(\ell, t)|$. As $\ell \to 0^+$, $E_\pm^\ell(t) \to E_\pm(t)$ uniformly on $[0,T]$ by continuity, so $2\alpha_+ + \alpha_- > 1$ forces $E_+(t_2) = E_+(t_1)$ and $\alpha_+ + 2\alpha_- > 1$ forces $E_-(t_2) = E_-(t_1)$ (certified in `P05`; overclaims rejected in `N03`-`N04`). $\square$

---

## Theorem 2 (Exact 2D Magnetic-Potential Rigidity, Conservation Contrast, and Universal Poincaré Energy Floor)

**Statement.** Let $(u, b) \in C^0([0,T] \times \mathbb{T}^2; \mathbb{R}^2 \times \mathbb{R}^2)$ be a zero-mean weak solution of 2D incompressible ideal MHD with zero-mean magnetic potential $\psi$ ($b = \nabla^\perp \psi$).

1. **(Exact 2D induction-to-transport identity.)** Pointwise for smooth fields (and distributionally for $C^0$ weak solutions),
   $$u \otimes b - b \otimes u = -(u \cdot \nabla \psi) J, \qquad \operatorname{div}(u \otimes b - b \otimes u) = +\nabla^\perp(u \cdot \nabla \psi),$$
   so the weak induction equation is equivalent (with zero-mean gauge) to the scalar transport equation $\partial_t \psi + \operatorname{div}(u \psi) = 0$.
2. **(Strict conservation of $\mathcal{A}(t)$ for all $C^0$ / $C^\alpha$ weak solutions, $\alpha \ge 0$.)** With $r^\psi_\ell := (u\psi)^\ell - u^\ell \psi^\ell$, the mollified mean-square magnetic potential satisfies
   $$\mathcal{A}^\ell(t_2) - \mathcal{A}^\ell(t_1) = \int_{t_1}^{t_2} \int_{\mathbb{T}^2} \nabla\psi^\ell(x,t) \cdot r^\psi_\ell(x,t)\,dx\,dt.$$
   If $u \in C^0([0,T]; C^{\alpha_u}(\mathbb{T}^2))$ with $\alpha_u \ge 0$, then for every $\ell > 0$,
   $$\left|\int_{\mathbb{T}^2} \nabla\psi^\ell \cdot r^\psi_\ell\,dx\right| \le 2(2\pi)^2 \|b\|_{L^\infty}^2 [u]_{C^{\alpha_u}} \ell^{1 + \alpha_u} \xrightarrow{\ell \to 0^+} 0$$
   (with $[u]_{C^0}\ell^0$ replaced by the spatial modulus of continuity $\omega_u(\ell)$ when $\alpha_u = 0$). Hence $\mathcal{A}(t) \equiv \mathcal{A}(0)$ for every $C^\alpha$ weak solution with $\alpha \ge 0$. In Besov scaling $u \in L^3_t B^{\alpha_u}_{3,\infty}, b \in L^3_t B^{\alpha_b}_{3,\infty}$ ($\alpha_b \in (-1, 0)$), the commutator scales as $\ell^{\alpha_u + 2\alpha_b + 1}$, giving the isotropic threshold $\alpha > -1/3$ for $\mathcal{A}(t)$ versus $\alpha > +1/3$ for $(\mathcal{E}, \mathcal{H}_c)$ (an exact exponent gap of $2/3$).
3. **(Universal 2D Poincaré energy floor.)** For every $t \in [0,T]$,
   $$\mathcal{E}(t) \ge \frac{1}{2}\|b(t)\|_{L^2}^2 = \frac{1}{2}\|\nabla\psi(t)\|_{L^2}^2 \ge \frac{1}{2}\|\psi(t)\|_{L^2}^2 = \mathcal{A}(t) = \mathcal{A}(0).$$
   In particular, no $C^\alpha$ ($\alpha \ge 0$) weak solution with nontrivial initial magnetic field $b(\cdot, 0) \not\equiv 0$ can dissipate its total energy below $\mathcal{A}(0) > 0$ or decay to $b(\cdot, T) \equiv 0$.

**Proof.**
*Part 1.* For $M = u \otimes b - b \otimes u$, we have $M_{11} = M_{22} = 0$ and $M_{12} = u_1 b_2 - b_1 u_2 = -M_{21}$. With $b = (-\partial_2\psi, \partial_1\psi)$, $u_1 b_2 - u_2 b_1 = u_1 \partial_1 \psi + u_2 \partial_2 \psi = u \cdot \nabla \psi =: f$. Since $J_{12} = -1, J_{21} = +1$, we get $M = -f J$. Applying $(\operatorname{div} M)_j = \sum_i \partial_i M_{ij}$ gives $(\operatorname{div}(-f J))_1 = \partial_2(-f) = -\partial_2 f$ and $(\operatorname{div}(-f J))_2 = \partial_1(f) = +\partial_1 f$, i.e. $\operatorname{div}(u\otimes b - b\otimes u) = +\nabla^\perp(u\cdot\nabla\psi)$ (certified in `P06`; wrong sign rejected in `N05`). Because $\nabla^\perp$ is injective on zero-mean distributions on $\mathbb{T}^2$, $\partial_t b + \operatorname{div}(u\otimes b - b\otimes u) = 0$ is equivalent to $\partial_t \psi + u \cdot \nabla \psi = 0$ (up to $c(t)$ fixed to $0$ by zero mean, since $\int u\cdot\nabla\psi = 0$).

*Part 2.* Mollifying $\partial_t \psi + \operatorname{div}(u\psi) = 0$ gives $\partial_t \psi^\ell + u^\ell \cdot \nabla\psi^\ell = -\operatorname{div} r^\psi_\ell$. Testing against $\psi^\ell$ and integrating by parts gives $\frac{d}{dt}\mathcal{A}^\ell = \int_{\mathbb{T}^2} \nabla\psi^\ell \cdot r^\psi_\ell\,dx$. Because $|\nabla\psi| = |b| \in L^\infty$, we have both $\|\nabla\psi^\ell\|_{L^\infty} \le \|b\|_{L^\infty}$ (zero loss in $\ell$) and $|\delta_y \psi(x)| \le \|b\|_{L^\infty}|y| \le \|b\|_{L^\infty}\ell$ for $|y| \le \ell$. Combining with $|\delta_y u(x)| \le [u]_{C^{\alpha_u}} \ell^{\alpha_u}$ in the exact CET formula for $r^\psi_\ell$ yields $\|r^\psi_\ell\|_{L^\infty} \le 2[u]_{C^{\alpha_u}}\|b\|_{L^\infty} \ell^{1+\alpha_u}$, whence the flux bound $2(2\pi)^2 \|b\|_{L^\infty}^2 [u]_{C^{\alpha_u}} \ell^{1+\alpha_u} \to 0$ (certified in `P07`).

*Part 3.* On $\mathbb{T}^2 = (\mathbb{R}/2\pi\mathbb{Z})^2$, Parseval's identity gives $\|\nabla\psi\|_{L^2}^2 = (2\pi)^2 \sum_{k \in \mathbb{Z}^2\setminus\{0\}} |k|^2 |\hat{\psi}(k)|^2 \ge (2\pi)^2 \sum_{k \neq 0} |\hat{\psi}(k)|^2 = \|\psi\|_{L^2}^2$ since $\min_{k\in\mathbb{Z}^2\setminus\{0\}} |k|^2 = 1$ (attained on $(\pm 1,0),(0,\pm 1)$). Combining with $\mathcal{E}(t) \ge \frac{1}{2}\|b(t)\|_{L^2}^2$ and $\mathcal{A}(t) = \mathcal{A}(0)$ gives $\mathcal{E}(t) \ge \mathcal{A}(0)$ (certified in `P08`; violation rejected in `N06`). $\square$

---

## Theorem 3 (Exact 2D Maxwell-Stress Obstruction, Rational 3-Direction Nash Lemma, and Elsässer Symmetry-Breaking Criterion)

Consider the relaxed 2D ideal MHD-Reynolds system
$$\partial_t u_q + \operatorname{div}(u_q \otimes u_q - b_q \otimes b_q) + \nabla p_q = \operatorname{div} \mathring{R}_q, \qquad \partial_t b_q + \operatorname{div}(u_q \otimes b_q - b_q \otimes u_q) = \operatorname{div} M_q,$$
with symmetric trace-free $\mathring{R}_q \in \mathcal{S}_0^{2\times 2}$ and skew-symmetric $M_q = m_q J \in \mathcal{A}^{2\times 2}$.

**Statement.**
1. **(Exact 2D Single-Wavevector and Zero-Mean Parseval Maxwell Obstruction.)**
   - For any single wavevector $k \in \mathbb{Z}^2\setminus\{0\}$, divergence-free modes $\hat{w}_u(k), \hat{w}_b(k) \in k^\perp$ are collinear (since $\dim k^\perp = 1$ in 2D), so every single-direction 2D Mikado/shear/plane-wave pair $(w_u, w_b)$ satisfies $w_u \otimes w_b - w_b \otimes w_u \equiv 0$ identically.
   - More generally, for **any** zero-mean divergence-free fields $w_u, w_b \in L^2(\mathbb{T}^2; \mathbb{R}^2)$,
     $$\int_{\mathbb{T}^2} (w_u \otimes w_b - w_b \otimes w_u)\,dx = 0 \quad \text{identically.}$$
     Consequently, no zero-mean divergence-free perturbation $(w_u, w_b)$ can cancel a nonzero constant Maxwell stress $M_q = m_0 J$ ($m_0 \neq 0$), and any high-frequency perturbation at scale $\lambda$ has low-frequency Maxwell projection suppressed by $\lambda^{-1}$ since $w_u \otimes w_b - w_b \otimes w_u = -\operatorname{div}(w_u \psi_b) J$ with $\|\psi_b\| \sim \lambda^{-1}\|w_b\|$.
2. **(Elsässer stress duality.)** In Elsässer variables $z_q^\pm = u_q \pm b_q$, the relaxed stresses $\mathcal{R}_q^+ := \mathring{R}_q + m_q J$ and $\mathcal{R}_q^- := \mathring{R}_q - m_q J$ satisfy $\mathcal{R}_q^- = (\mathcal{R}_q^+)^T$, $\operatorname{tr}(\mathcal{R}_q^\pm) = 0$, and the exact Frobenius orthogonality $\|\mathcal{R}_q^\pm\|_F^2 = \|\mathring{R}_q\|_F^2 + 2 m_q^2$.
3. **(Exact rational 3-direction Nash Geometric Lemma on $\mathcal{S}^{2\times 2}$.)** Let $\xi_1 = (1,0)$, $\xi_2 = (3/5, 4/5)$, $\xi_3 = (-3/5, 4/5) \in S^1 \cap \mathbb{Q}^2$. Then $\{\xi_k \otimes \xi_k\}_{k=1}^3$ is an exact rational basis of $\mathcal{S}^{2\times 2}$ with coordinate determinant $\det B = -384/625 \neq 0$. For every $\rho > 0$ and trace-free symmetric $\mathring{R} = \begin{pmatrix} r_1 & r_2 \\ r_2 & -r_1 \end{pmatrix}$,
   $$\rho I - \mathring{R} = \sum_{k=1}^3 c_k (\xi_k \otimes \xi_k),$$
   with exact rational weights
   $$c_1 = \frac{7}{16}\rho - \frac{25}{16} r_1, \qquad c_2 = \frac{25}{32}(\rho + r_1) - \frac{25}{24} r_2, \qquad c_3 = \frac{25}{32}(\rho + r_1) + \frac{25}{24} r_2.$$
   All three weights are strictly positive whenever $|r_1| < \frac{7}{25}\rho$ and $|r_2| < \frac{3}{4}(\rho + r_1)$; on the closed stress box $|r_1|, |r_2| \le \frac{1}{5}\rho$, they satisfy the uniform lower bounds $c_1 \ge \frac{1}{8}\rho$ and $c_2, c_3 \ge \frac{5}{12}\rho$.
4. **(Sharp Elsässer symmetry-breaking criterion for $\Delta\mathcal{H}_c \neq 0$.)** Given $c_k > 0$ ($k=1,2,3$) as in Part 3 and any uniform Elsässer bias $\sigma > 0$, set $a_k^+ = \sigma \sqrt{c_k}$, $a_k^- = \sigma^{-1}\sqrt{c_k}$ (equivalently $a_{u,k} = \frac{\sigma+\sigma^{-1}}{2}\sqrt{c_k}$, $a_{b,k} = \frac{\sigma-\sigma^{-1}}{2}\sqrt{c_k}$). Then:
   - The symmetric Reynolds stress $\sum_{k=1}^3 (a_{u,k}^2 - a_{b,k}^2)\xi_k\otimes\xi_k = \sum_{k=1}^3 c_k \xi_k\otimes\xi_k = \rho I - \mathring{R}$ is **identically independent of $\sigma$**;
   - The total energy and cross-helicity increments satisfy
     $$\Delta\mathcal{E} = \frac{\sigma^2 + \sigma^{-2}}{2}\rho, \qquad \Delta\mathcal{H}_c = \frac{\sigma^2 - \sigma^{-2}}{2}\rho, \qquad \frac{\Delta\mathcal{H}_c}{\Delta\mathcal{E}} = \frac{\sigma^4 - 1}{\sigma^4 + 1} \in (-1, 1).$$
   Thus $\Delta\mathcal{H}_c \neq 0$ if and only if $\sigma \neq 1$, and varying $\sigma \in (0, \infty)$ sweeps the entire open Alfvén cone $(-\Delta\mathcal{E}, +\Delta\mathcal{E})$ while preserving exact Reynolds stress cancellation.

**Proof.**
*Part 1.* By Parseval's identity on $\mathbb{T}^2$, $\frac{1}{(2\pi)^2}\int_{\mathbb{T}^2}(w_{u,1} w_{b,2} - w_{u,2} w_{b,1})\,dx = \sum_{k \in \mathbb{Z}^2\setminus\{0\}} (\hat{w}_{u,1}(k)\overline{\hat{w}_{b,2}(k)} - \hat{w}_{u,2}(k)\overline{\hat{w}_{b,1}(k)})$. Since $k \cdot \hat{w}_u(k) = k \cdot \hat{w}_b(k) = 0$ in $\mathbb{C}^2$, we have $\hat{w}_u(k) = c_u(k) k^\perp$ and $\hat{w}_b(k) = c_b(k) k^\perp$ for every $k \neq 0$, whence $\hat{w}_{u,1}(k)\overline{\hat{w}_{b,2}(k)} - \hat{w}_{u,2}(k)\overline{\hat{w}_{b,1}(k)} = c_u(k)\overline{c_b(k)}(-k_2 k_1 + k_1 k_2) = 0$ mode-by-mode. Equivalently, $w_u \wedge w_b = w_u \cdot \nabla \psi_b = \operatorname{div}(w_u \psi_b)$ integrates to $0$ on $\mathbb{T}^2$ (certified in `P09`; nonzero-mean cancellation rejected in `N07`).

*Part 2.* Direct $2\times 2$ matrix algebra using $\mathring{R}_q^T = \mathring{R}_q$, $J^T = -J$, $\operatorname{tr}(\mathring{R}_q) = \operatorname{tr}(J) = 0$, and $\mathring{R}_q : J = 0$ (certified in `P10`).

*Part 3.* In coordinates $(S_{11}, S_{22}, S_{12})$, the matrix $B$ with columns $(\xi_{k,1}^2, \xi_{k,2}^2, \xi_{k,1}\xi_{k,2})^T$ is
$$B = \begin{pmatrix} 1 & 9/25 & 9/25 \\ 0 & 16/25 & 16/25 \\ 0 & 12/25 & -12/25 \end{pmatrix}, \qquad \det B = -\frac{384}{625} \neq 0.$$
Inverting $B$ yields $c_2 = \frac{25}{32}S_{22} + \frac{25}{24}S_{12}$, $c_3 = \frac{25}{32}S_{22} - \frac{25}{24}S_{12}$, $c_1 = S_{11} - \frac{9}{16}S_{22}$. Substituting $S_{11} = \rho - r_1$, $S_{22} = \rho + r_1$, $S_{12} = -r_2$ gives the stated formulas and uniform box bounds (certified in `P11`; 2-direction rank deficiency rejected in `N08`, outside-cone stress rejected in `N09`).

*Part 4.* Since $a_{u,k}^2 - a_{b,k}^2 = a_k^+ a_k^- = (\sigma\sqrt{c_k})(\sigma^{-1}\sqrt{c_k}) = c_k$, the Reynolds stress is independent of $\sigma$. Moreover $\sum_{k=1}^3 c_k = \operatorname{tr}(\sum_{k=1}^3 c_k \xi_k\otimes\xi_k) = \operatorname{tr}(\rho I - \mathring{R}) = 2\rho$, so $\Delta\mathcal{E} = \frac{1}{4}\sum_k c_k(\sigma^2 + \sigma^{-2}) = \frac{\sigma^2 + \sigma^{-2}}{2}\rho$ and $\Delta\mathcal{H}_c = \frac{1}{4}\sum_k c_k(\sigma^2 - \sigma^{-2}) = \frac{\sigma^2 - \sigma^{-2}}{2}\rho$ (certified in `P12`; $\sigma=1$ rejected in `N10`). $\square$

---

## Theorem 4 (Exact 2D Intermittency-vs.-Hölder Scaling-Exponent Ledger and $M$-Step Newton-Nash Linear Program)

Consider a super-exponential convex-integration scale $\lambda_q = a^{b^q}$ ($a > 1, b > 1$) with stress amplitude $\delta_q = \lambda_q^{-2\alpha}$ ($\alpha \in (0, 1/3)$), perturbation amplitude $\delta_{q+1}^{1/2} = \lambda_{q+1}^{-\alpha}$, coarse Lipschitz scale $\tau_q^{-1} = \lambda_q^{1-\alpha}$, and temporal oscillation frequency $\kappa_{q+1} = \lambda_q^c$.

**Statement.**
1. **(Classical 3D disjoint-Mikado / no-intersection ceiling.)** Requiring the transport error $\delta_{q+1}^{1/2}\tau_q^{-1}\lambda_{q+1}^{-1} \le \delta_{q+2}$ gives the exact exponent inequality $\alpha(2b^2 - b - 1) \le b - 1$. Using the exact factorization $2b^2 - b - 1 = (b-1)(2b+1)$ ($b > 1$), this is equivalent to
   $$\alpha \le \frac{1}{2b+1} \xrightarrow{b \to 1^+} \frac{1}{3}.$$
2. **(Exact 2D 1-step time-oscillation / spatial-separation barrier: $\alpha < 1/5$.)** In 2D without multi-step Newton iteration, avoiding pipe self-intersections via temporal oscillation frequency $\kappa_{q+1} = \lambda_q^c$ requires simultaneously:
   - Transport bound: $\delta_{q+1}^{1/2} \kappa_{q+1} \lambda_{q+1}^{-1} \le \delta_{q+2} \iff c \le b + b\alpha - 2\alpha b^2$;
   - 1-step time-oscillation bound: $\delta_{q+1} \lambda_q^{1-\alpha} \kappa_{q+1}^{-1} \le \delta_{q+2} \iff c \ge 1 - \alpha - 2\alpha b + 2\alpha b^2$.
   A feasible exponent $c$ exists if and only if $\alpha(4b^2 - 3b - 1) \le b - 1$. Using the exact factorization $4b^2 - 3b - 1 = (b-1)(4b+1)$ ($b > 1$), this is equivalent to
   $$\alpha \le \frac{1}{4b+1} \xrightarrow{b \to 1^+} \frac{1}{5},$$
   explaining the exact $1/5$ ceiling of 2D schemes without multi-step Newton iteration (including Miao-Nie-Ye Theorem 1.3).
3. **(Exact $M$-step Newton-Nash LP ceiling reaching arbitrary $\alpha < 1/3$.)** With $M \ge 1$ Newton transport-cancellation sub-steps per convex-integration stage reducing the time-oscillation remainder to $\delta_{q+1}(\lambda_q^{1-\alpha}/\kappa_{q+1})^M \le \delta_{q+2}$, the feasible interval for $c = \log_{\lambda_q}\kappa_{q+1}$ is
   $$c_{\min}(M, b, \alpha) := 1 - \alpha + \frac{2\alpha b(b-1)}{M} \le c \le b + b\alpha - 2\alpha b^2 =: c_{\max}(b, \alpha).$$
   Using the exact factorization $2b^2 - b - 1 + \frac{2b(b-1)}{M} = (b-1)\bigl(2b + 1 + \frac{2b}{M}\bigr)$, this LP is feasible if and only if
   $$\alpha \le \alpha_{\max}(M, b) := \frac{M}{(2M+2)b + M} \xrightarrow{b \to 1^+} \frac{M}{3M + 2} \xrightarrow{M \to \infty} \frac{1}{3}.$$
   For any target $\alpha \in (0, 1/3)$, the exact minimum number of Newton sub-steps is
   $$M_{\min}(\alpha) = \left\lfloor \frac{2\alpha}{1 - 3\alpha} \right\rfloor + 1,$$
   and for every integer $M \ge M_{\min}(\alpha)$, the exact open frequency-ratio window with strict positive LP slack is
   $$1 < b < b_{\max}(M, \alpha) := \frac{M(1 - \alpha)}{2\alpha(M + 1)}.$$
4. **(Magnetic-potential transport scaling match.)** For $b_{q+1} - b_q = \nabla^\perp \delta\psi_{q+1}$ of amplitude $\delta_{q+1}^{1/2}$ at frequency $\lambda_{q+1}$, $\|\delta\psi_{q+1}\|_{C^0} \sim \lambda_{q+1}^{-1}\delta_{q+1}^{1/2}$, so the induction transport error $\|\partial_t \delta\psi_{q+1} + u_q \cdot \nabla \delta\psi_{q+1}\|_{C^0} \sim \kappa_{q+1} \lambda_{q+1}^{-1} \delta_{q+1}^{1/2}$ obeys the exact same upper bound $c \le c_{\max}(b, \alpha)$ as the momentum transport error.

**Proof.**
Taking $\log_{\lambda_q}$ of each inequality using $\lambda_{q+1} = \lambda_q^b$ and $\lambda_{q+2} = \lambda_q^{b^2}$ converts the multiplicative error inequalities into linear inequalities in $(c, \alpha)$.
- In Part 1, $-b\alpha + (1-\alpha) - b \le -2\alpha b^2 \iff \alpha(2b^2 - b - 1) \le b - 1$; dividing by $b - 1 > 0$ gives $\alpha \le 1/(2b+1)$ (certified in `P13`).
- In Part 2, $c_{\min}(1, b, \alpha) \le c_{\max}(b, \alpha) \iff 1 - \alpha - 2\alpha b + 2\alpha b^2 \le b + b\alpha - 2\alpha b^2 \iff \alpha(4b^2 - 3b - 1) \le b - 1$; dividing by $b-1 > 0$ gives $\alpha \le 1/(4b+1)$ (certified in `P14`; $\alpha=1/4, M=1$ rejected in `N11`).
- In Part 3, $-2\alpha b + M(1 - \alpha - c) \le -2\alpha b^2 \iff c \ge 1 - \alpha + \frac{2\alpha b(b-1)}{M} = c_{\min}(M,b,\alpha)$. Comparing $c_{\min} \le c_{\max}$ yields $\alpha(b-1)(2b + 1 + 2b/M) \le b - 1$, i.e., $\alpha \le \frac{M}{(2M+2)b + M}$. Requiring $b_{\max}(M, \alpha) > 1$ is equivalent to $M(1-\alpha) > 2\alpha(M+1) \iff M(1-3\alpha) > 2\alpha \iff M \ge \lfloor \frac{2\alpha}{1-3\alpha} \rfloor + 1$ (certified in `P15`; $M=6$ at $\alpha=3/10$ rejected in `N12`).
- Part 4 follows directly from $\|M_q\|_{C^0} = \|g_q\|_{C^0}$ (since $\operatorname{div}(-g_q J) = \nabla^\perp g_q$) and $\|\delta\psi_{q+1}\| \sim \lambda_{q+1}^{-1}\|w_{b,q+1}\|$. $\square$

---

## Theorem 5 (Exact $C^\alpha$ Convergence, Geometric Tail Bound, and Admissible Energy/Cross-Helicity Profile Realization)

**Statement.** Let $a > 1, b > 1$, $\lambda_q = a^{b^q}$, $\delta_q = \lambda_q^{-2\beta}$ with $0 < \alpha < \beta < 1/3$. Suppose $(u_q, b_q)_{q \ge 0}$ is a sequence of smooth zero-mean divergence-free fields on $[0,T] \times \mathbb{T}^2$ satisfying
$$\|u_{q+1} - u_q\|_{C^0} + \|b_{q+1} - b_q\|_{C^0} \le C_0 \delta_{q+1}^{1/2}, \qquad \|u_{q+1} - u_q\|_{C^1} + \|b_{q+1} - b_q\|_{C^1} \le C_1 \delta_{q+1}^{1/2} \lambda_{q+1}.$$
1. **(Exact $C^\alpha$ convergence and rational geometric tail bound.)** For every $q \ge 0$,
   $$\|u_{q+1} - u_q\|_{C^\alpha} + \|b_{q+1} - b_q\|_{C^\alpha} \le 2 C_0^{1-\alpha} C_1^\alpha \lambda_{q+1}^{-(\beta - \alpha)}.$$
   By Bernoulli's inequality $b^q \ge 1 + q(b-1)$ ($q \ge 0, b > 1$), $\lambda_q \ge a^{1 + (b-1)q}$, so $(u_q, b_q)$ is Cauchy in $C^\alpha([0,T]\times\mathbb{T}^2)$ with explicit tail bound for every $q_0 \ge 0$:
   $$\sum_{q = q_0}^\infty \lambda_q^{-(\beta - \alpha)} \le \frac{\lambda_{q_0}^{-(\beta - \alpha)}}{1 - a^{-(b-1)(\beta - \alpha)}} < \infty.$$
2. **(Admissible profile cone and strict dissipation + non-constant $\mathcal{H}_c$.)** Let $e, h \in C^1([0,T]; \mathbb{R})$ satisfy the two necessary admissibility conditions of Theorems 1-2:
   $$e'(t) < 0, \qquad e(t) > \mathcal{A}(0), \qquad |h(t)| < e(t) \quad \forall t \in [0,T], \qquad \text{and } h(t_1) \neq h(t_2) \text{ for some } t_1, t_2 \in [0,T].$$
   (For any $T > 0$ and $\mathcal{A}(0) > 0$, this admissible cone is nonempty; e.g., linear profiles $e(t) = e_0 - c_e t$, $h(t) = h_0 + c_h t$ are admissible whenever $c_e > 0$, $c_h \neq 0$, $e_0 - c_e T > \mathcal{A}(0)$, $|h_0| < e_0$, and $|h_0 + c_h T| < e_0 - c_e T$.) If $\sup_{t\in[0,T]}|\mathcal{E}_q(t) - e(t)| \to 0$ and $\sup_{t\in[0,T]}|\mathcal{H}_{c,q}(t) - h(t)| \to 0$, then the limit $(u,b) \in C^\alpha([0,T]\times\mathbb{T}^2)$ satisfies $\mathcal{E}(t) = e(t)$ (strictly decreasing on $[0,T]$) and $\mathcal{H}_c(t) = h(t)$ (non-constant on $[0,T]$).

**Proof.**
*Part 1.* For any $f \in C^1$ and any $x \neq y$, $|f(x)-f(y)| \le \min(2\|f\|_{C^0}, \|f\|_{C^1}|x-y|) \le (2\|f\|_{C^0})^{1-\alpha}(\|f\|_{C^1}|x-y|)^\alpha$, giving $[f]_{C^\alpha} \le 2^{1-\alpha}\|f\|_{C^0}^{1-\alpha}\|f\|_{C^1}^\alpha$ and $\|f\|_{C^\alpha} \le 2\|f\|_{C^0}^{1-\alpha}\|f\|_{C^1}^\alpha$. Substituting $\delta_{q+1}^{1/2} = \lambda_{q+1}^{-\beta}$ yields the increment bound. Since $b > 1$, $b^{q+k} = b^q b^k \ge b^q (1 + k(b-1)) \ge b^q + k(b-1)$ for all $k \ge 0$ (as $b^q \ge 1$), whence $\lambda_{q_0+k}^{-(\beta-\alpha)} \le \lambda_{q_0}^{-(\beta-\alpha)} (a^{-(b-1)(\beta-\alpha)})^k$; summing the geometric series yields the stated tail bound (certified in `P16`).

*Part 2.* Strong convergence in $C^\alpha \hookrightarrow C^0$ implies uniform convergence of $\mathcal{E}_q(t) \to \mathcal{E}(t)$ and $\mathcal{H}_{c,q}(t) \to \mathcal{H}_c(t)$ on $[0,T]$, so $\mathcal{E} \equiv e$ and $\mathcal{H}_c \equiv h$. Convexity of $|h(t)| - e(t)$ for linear profiles ensures endpoint checking suffices on $[0,T]$ (certified in `P17`). $\square$

---

## Theorem 6 (Exact Conditional Reduction Theorem for PC-90895)

Fix any $\alpha \in (0, 1/3)$ and $T > 0$. Choose $\beta \in (\alpha, 1/3)$, an integer $M \ge M_{\min}(\beta) = \lfloor \frac{2\beta}{1-3\beta} \rfloor + 1$, a frequency ratio $b \in (1, b_{\max}(M, \beta))$, a base $a > 1$, and smooth admissible profiles $(e(t), h(t))$ on $[0,T]$ satisfying Theorem 5(2) with some $\mathcal{A}(0) > 0$.

**Proposition (2D-MHD-NN) [Unresolved Analytical Hypothesis].** *There exists a sequence $(u_q, b_q, p_q, \mathring{R}_q, g_q)_{q \ge 0}$ of smooth zero-mean divergence-free approximate solutions on $[0,T]\times\mathbb{T}^2$ to the potential-form relaxed 2D ideal MHD system*
$$\partial_t u_q + \operatorname{div}(u_q \otimes u_q - b_q \otimes b_q) + \nabla p_q = \operatorname{div} \mathring{R}_q, \qquad \partial_t \psi_q + u_q \cdot \nabla \psi_q = g_q, \qquad b_q = \nabla^\perp \psi_q,$$
*satisfying at every stage $q \ge 0$:*
1. *(Error decay)* $\|\mathring{R}_q\|_{C^0} \le \delta_{q+1}$ and $\|g_q\|_{C^0} \le \delta_{q+1}$, with $\delta_q = \lambda_q^{-2\beta}$, $\lambda_q = a^{b^q}$;
2. *(Increment control)* $\|u_{q+1}-u_q\|_{C^0} + \|b_{q+1}-b_q\|_{C^0} \le C_0 \delta_{q+1}^{1/2}$ and $\|u_{q+1}-u_q\|_{C^1} + \|b_{q+1}-b_q\|_{C^1} \le C_1 \delta_{q+1}^{1/2}\lambda_{q+1}$;
3. *(Energy and cross-helicity tracking)* $\sup_{t\in[0,T]}|\mathcal{E}_q(t) - e(t)| \le \varepsilon_q \to 0$ and $\sup_{t\in[0,T]}|\mathcal{H}_{c,q}(t) - h(t)| \le \eta_q \to 0$.

**Theorem 6 (Conditional Reduction).** *If Proposition (2D-MHD-NN) holds for every $\alpha \in (0, 1/3)$ and $T > 0$, then PC-90895 holds in full: for every $\alpha \in (0, 1/3)$ and $T > 0$, there exists a zero-mean weak solution $(u, b) \in C^\alpha([0,T]\times\mathbb{T}^2; \mathbb{R}^2 \times \mathbb{R}^2)$ of 2D incompressible ideal MHD with strictly decreasing total energy $\mathcal{E}(t) = e(t)$, non-constant cross-helicity $\mathcal{H}_c(t) = h(t)$, and conserved mean-square magnetic potential $\mathcal{A}(t) \equiv \mathcal{A}(0) < \inf_{[0,T]} e(t)$.*

**Proof.** By Theorem 5(1), hypothesis (2) implies $(u_q, b_q) \to (u, b)$ strongly in $C^\alpha([0,T]\times\mathbb{T}^2)$ (hence uniformly on $[0,T]\times\mathbb{T}^2$), preserving zero spatial mean and distributional divergence-free constraints. By Theorem 2(1), the potential equation $\partial_t \psi_q + u_q\cdot\nabla\psi_q = g_q$ implies $\partial_t b_q + \operatorname{div}(u_q\otimes b_q - b_q\otimes u_q) = \nabla^\perp g_q = \operatorname{div}(-g_q J)$. Testing both relaxed equations against any divergence-free $\phi \in C_0^\infty([0,T)\times\mathbb{T}^2; \mathbb{R}^2)$ and integrating by parts gives error integrals $\iint \nabla\phi : \mathring{R}_q\,dx\,dt$ and $\iint \nabla\phi : (-g_q J)\,dx\,dt$, which both vanish as $q \to \infty$ by hypothesis (1) since $\delta_{q+1} \to 0$. Uniform convergence passes the quadratic fluxes $u_q\otimes u_q - b_q\otimes b_q$ and $u_q\otimes b_q - b_q\otimes u_q$ to the limit, so $(u, b)$ is a weak solution of 2D ideal MHD. By Theorem 5(2) and hypothesis (3), $\mathcal{E}(t) = e(t)$ is strictly decreasing and $\mathcal{H}_c(t) = h(t)$ is non-constant; by Theorem 2(2)-(3), $\mathcal{A}(t) \equiv \mathcal{A}(0) < \inf_{[0,T]} e(t)$. An explicit rational instantiation of the Theorem 4/6 parameters at $\alpha = 3/10 \in (1/5, 1/3)$ ($\beta = 31/100, M = 10, b = 101/100 < 345/341$) is certified in `P18`. $\square$

### Why Proposition (2D-MHD-NN) Remains Open

The exact unresolved analytical bottleneck isolated by Theorems 3, 4, and 6 is constructing the coupled $M$-step Newton transport-cancellation step in 2D that simultaneously reduces **both** $\mathring{R}_q$ and the scalar potential error $g_q$ under a nontrivial Elsässer bias $\sigma_q \neq 1$ (needed by Theorem 3(4) for $\Delta\mathcal{H}_c \neq 0$), while controlling the low-frequency magnetic advection cross-term $w_{u,q+1} \cdot \nabla \psi_q$ without violating the Theorem 3(1) zero-mean Maxwell obstruction or the $C^\beta$ budget.
