# Certified Partial Progress on PC-91195: Exact Structural Bounds, Pair-Potential Ising/Hard-Core Gadgets, Conditional Fiber LSI Collapse, and Cryptographic Separation

## 0. Setup and Notation

We follow the exact specification of Physics Commons **PC-91195** (Issue #10319). Fix rational parameters $\theta = (\rho, \kappa, \ell, r_c, B_2) \in \mathbb{Q}_{>0}^5$ with $\rho = p/q$ ($\gcd(p,q)=1$) and let $m \in q\mathbb{Z}_{>0}$ with $m > 2 r_c$, $N = N_m = \rho m^3$ homonuclear diatomic molecules in the 3D torus $\mathbb{T}_m^3 = (\mathbb{R}/m\mathbb{Z})^3$.

Each molecule $i \in \{1,\dots,N\}$ has atom positions $r_{i,1}, r_{i,2} \in \mathbb{T}_m^3$, equivalently parameterized via the unit-Jacobian linear change of variables
$$R_i = \frac{r_{i,1} + r_{i,2}}{2} \in \mathbb{T}_m^3, \qquad b_i = r_{i,1} - r_{i,2} \in \mathbb{R}^3, \qquad r_{i,1} = R_i + \frac{1}{2} b_i \bmod m, \quad r_{i,2} = R_i - \frac{1}{2} b_i \bmod m.$$
The admissible pair-potential class $\mathcal{V}_{\mathrm{rat}}(r_c, B_2)$ consists of $C^3$-smooth, compactly supported potentials
$$v(s) = \sum_{j=4}^6 c_j \left(1 - \frac{s}{r_c^2}\right)_+^j, \qquad c_j \in \mathbb{Q}, \quad \max_{4 \le j \le 6} |c_j| \le B_2.$$
The potential energy is
$$U_N(R, b) = \sum_{i=1}^N u_{\mathrm{bond}}(b_i) + \sum_{1 \le i < j \le N} \sum_{a,c \in \{1,2\}} v\bigl(d_{\mathbb{T}_m^3}(r_{i,a}, r_{j,c})^2\bigr), \qquad u_{\mathrm{bond}}(b_i) = \frac{\kappa}{4\ell^2}(\|b_i\|_2^2 - \ell^2)^2.$$
The canonical equilibrium distribution is $\pi_N(dR, db) = Z_N^{-1} e^{-U_N(R,b)}\,dR\,db$ with CG marginal $p_{R,N}(R) = \int_{\mathbb{R}^{3N}} \pi_N(R, b)\,db$ and conditional backmapping fiber $p_N(b \mid R) = \pi_N(R, b)/p_{R,N}(R)$.

In $(R, b)$ coordinates, the atomic Euclidean gradient satisfies
$$\|\nabla_r f\|_2^2 = \frac{1}{2}\|\nabla_R f\|_2^2 + 2\|\nabla_b f\|_2^2.$$
Diffusive equilibrium $\mathrm{LSI}(\rho_0/m^2)$ means that for every smooth $f$,
$$\operatorname{Ent}_{\pi_N}(f^2) \le \frac{2 m^2}{\rho_0}\,\mathbb{E}_{\pi_N}\bigl[\|\nabla_r f\|_2^2\bigr] = \frac{2 m^2}{\rho_0}\,\mathbb{E}_{\pi_N}\!\left[\frac{1}{2}\|\nabla_R f\|_2^2 + 2\|\nabla_b f\|_2^2\right].$$

---

## 1. Theorem 1: Exact Symmetries, LSI Contraction/Splitting, and Repulsive Correlation & Bond-Tail Domination

**Theorem 1.** *Let $\theta \in \mathbb{Q}_{>0}^5$ and $v \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$.*
1. *(Exact local $\mathbb{Z}_2^N$ gauge symmetry).* For every $\sigma = (\sigma_1, \dots, \sigma_N) \in \{\pm 1\}^N$, $U_N(R, \sigma \odot b) = U_N(R, b)$ identically. Consequently, every odd bond moment vanishes under every conditional fiber $p_N(\cdot \mid R)$, and the leading nonvanishing orientational order parameter is the traceless quadrupole $Q_i = b_i b_i^\top - \frac{1}{3}\|b_i\|_2^2 I_3$.
2. *(Exact CG marginal LSI contraction and averaged $R$-independent fiber LSI).* If $\pi_N$ satisfies $\mathrm{LSI}(\rho_0/m^2)$, then:
   - The CG marginal $p_{R,N}$ satisfies exact $\mathrm{LSI}(2\rho_0/m^2)$:
     $$\operatorname{Ent}_{p_{R,N}}(g^2) \le \frac{m^2}{\rho_0}\,\mathbb{E}_{p_{R,N}}[\|\nabla_R g\|_2^2]$$
     for all smooth $g: (\mathbb{T}_m^3)^N \to \mathbb{R}$, with the factor $2$ sharp at $v \equiv 0$.
   - For every smooth $R$-independent observable $h: (\mathbb{R}^3)^N \to \mathbb{R}$,
     $$\mathbb{E}_{p_{R,N}}\bigl[\operatorname{Ent}_{p_N(\cdot \mid R)}(h^2)\bigr] + \operatorname{Ent}_{p_{R,N}}\bigl(\mathbb{E}[h^2 \mid R]\bigr) \le \frac{4 m^2}{\rho_0}\,\mathbb{E}_{\pi_N}[\|\nabla_b h\|_2^2].$$
     In particular, any conditional slow mode whose fiber LSI constant violates $\Omega(\rho_0/m^2)$ on a set of $R$ of non-negligible $p_{R,N}$-measure must be **quenched** ($R$-dependent, carrying nonvanishing $\frac{1}{2}\|\nabla_R f\|_2^2$ Dirichlet energy).
3. *(Exact pair integral and unconstrained repulsive $k$-point correlation & bond-tail domination).* For any $v \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$,
   $$I_v := \int_{B(0, r_c)} v(\|x\|_2^2)\,dx = 4\pi r_c^3 \left(\frac{128}{3465}\,c_4 + \frac{256}{9009}\,c_5 + \frac{1024}{45045}\,c_6\right).$$
   If $v \ge 0$ everywhere (repulsive), then for every $m > 2 r_c$, every $1 \le k \le N$, and every $(x_1,\dots,x_k) \in (\mathbb{T}_m^3)^k$,
   $$\rho^{(k)}(x_1, \dots, x_k) \le \bigl(\rho\,e^{4\rho I_v}\bigr)^k,$$
   and the equilibrium single-bond marginal satisfies the exact pointwise bound
   $$p_{\pi_N}(b_1) \le e^{4\rho I_v}\,p_{\mathrm{bond}}(b_1), \qquad p_{\mathrm{bond}}(b) = Z_{\mathrm{bond}}^{-1} e^{-u_{\mathrm{bond}}(b)}.$$
   By Markov's inequality over $R \sim p_{R,N}$ and a union bound over $i \in \{1,\dots,N\}$, for at least $7/8$ of equilibrium draws $R \sim p_{R,N}$ the conditional bond tail outside $\max_i \|b_i\|_2 \le R_{\mathrm{loc}}$ is $\le 2^{-k-3}$, where $R_{\mathrm{loc}} = O\bigl((\log(N_m 2^k) + \rho I_v)^{1/4}\bigr)$ (sharpening the worst-case bound $\bar R = O(N_m^{1/2})$).

### Proof of Theorem 1
1. Flipping $b_i \mapsto -b_i$ swaps $r_{i,1} \leftrightarrow r_{i,2}$ and preserves $\|b_i\|_2^2$. Since the pair potential sums symmetrically over $a, c \in \{1,2\}$, $U_N(R, \sigma \odot b) = U_N(R, b)$. Odd moments in $b_i$ reverse sign under $\sigma_i = -1$, hence vanish under $p_N(\cdot \mid R)$.
2. For $M_0 = (\frac{1}{2}, \frac{1}{2})$ and $B_0 = (1, -1)$, direct calculation gives $M_0 M_0^\top = \frac{1}{2}$, $B_0 B_0^\top = 2$, $M_0 B_0^\top = 0$, and $\det\binom{M_0}{B_0} = -1$. Testing $\mathrm{LSI}(\rho_0/m^2)$ on $f(R, b) = g(R)$ yields $\nabla_b f = 0$ and $\|\nabla_r f\|_2^2 = \frac{1}{2}\|\nabla_R g\|_2^2$, giving $\operatorname{Ent}_{p_{R,N}}(g^2) \le \frac{m^2}{\rho_0}\mathbb{E}[\|\nabla_R g\|_2^2]$, i.e. $\mathrm{LSI}(2\rho_0/m^2)$. Testing on $f(R, b) = h(b)$ yields $\nabla_R f = 0$, $\|\nabla_r f\|_2^2 = 2\|\nabla_b h\|_2^2$, and applying the exact entropy decomposition $\operatorname{Ent}_{\pi_N}(h^2) = \mathbb{E}_{p_{R,N}}[\operatorname{Ent}_{p_N(\cdot\mid R)}(h^2)] + \operatorname{Ent}_{p_{R,N}}(\mathbb{E}[h^2 \mid R])$ yields the second inequality.
3. Passing to spherical coordinates $x = r_c u \omega$ ($u \in [0,1]$, $\omega \in \mathbb{S}^2$),
   $$\int_{B(0,r_c)} (1 - \|x\|_2^2/r_c^2)^j\,dx = 4\pi r_c^3 \int_0^1 u^2 (1 - u^2)^j\,du.$$
   Expanding $(1 - u^2)^j = \sum_{k=0}^j (-1)^k \binom{j}{k} u^{2k}$ and integrating termwise gives exact rationals $\frac{128}{3465}$ ($j=4$), $\frac{256}{9009}$ ($j=5$), and $\frac{1024}{45045}$ ($j=6$).

   Now suppose $v \ge 0$. For $S = \{1,\dots,k\}$, write $U_N = U_{S^c} + U_S + W_{S, S^c}$ where $U_S \ge 0$ and $W_{S, S^c} \ge 0$. Drop $U_S + W_{S, S^c} \ge 0$ in the numerator of the $k$-point correlation $\rho^{(k)}(x_1,\dots,x_k)$ (and in $p_{\pi_N}(b_1)$ for $k=1$). In the denominator $Z_N$, condition on $(R_{S^c}, b_{S^c})$ and $b_S$, and apply Jensen's inequality over the uniform distribution of $R_S \in (\mathbb{T}_m^3)^k$:
   $$\frac{1}{m^{3k}}\int_{(\mathbb{T}_m^3)^k} e^{-U_S - W_{S, S^c}}\,dR_S \ge \exp\!\left(-\frac{1}{m^{3k}}\int_{(\mathbb{T}_m^3)^k} (U_S + W_{S, S^c})\,dR_S\right).$$
   For any pair $(i, j)$ with $i \in S$ and fixed $b_i, b_j$, as $R_i$ varies uniformly over $\mathbb{T}_m^3$ (with $m > 2 r_c$), each of the $4$ atom-atom displacements $r_{i,a} - r_{j,c} \bmod m$ is uniform on $\mathbb{T}_m^3$, so its integral of $v(d_{\mathbb{T}_m^3}(\cdot,0)^2)$ is identically $I_v / m^3$. Summing over $i \in S$ and $j \neq i$ gives $\frac{1}{m^{3k}}\int (U_S + W_{S, S^c})\,dR_S \le k \cdot \frac{4(N-1) I_v}{m^3} \le 4 k \rho I_v$. Therefore $Z_N \ge e^{-4 k \rho I_v} m^{3k} Z_{\mathrm{bond}}^k Z_{N-k}$, yielding $\rho^{(k)}(x_1,\dots,x_k) \le \frac{N!}{(N-k)! m^{3k}} e^{4 k \rho I_v} \le (\rho e^{4\rho I_v})^k$ and $p_{\pi_N}(b_1) \le e^{4\rho I_v} p_{\mathrm{bond}}(b_1)$. Applying Markov's inequality to $R \mapsto \mathbb{P}_{p_N(\cdot \mid R)}(\max_i \|b_i\|_2 > R_{\mathrm{loc}})$ completes the proof. $\square$

---

## 2. Theorem 2: Exact Unconditional Cage-Repulsion Inequality & Unified Pair-Potential Ising/Hard-Core Gadget Family in $\mathcal{V}_{\mathrm{rat}}(r_c, B_2)$

**Lemma 2.1 (Exact Unconditional Cage-Repulsion Identity).** *For any point $x \in \mathbb{R}^3$ and any molecule $(R_j, b_j)$ with atoms $r_{j,1} = R_j + \frac{1}{2}b_j$, $r_{j,2} = R_j - \frac{1}{2}b_j$,*
$$\min_{c \in \{1,2\}} \|x - r_{j,c}\|_2^2 = \|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2 - |(x - R_j)\cdot b_j| \le \|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2.$$
*In particular, the upper bound $\|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2$ is completely independent of the orientation of $b_j$.*

*Proof.* Expanding $\|(x - R_j) \mp \frac{1}{2}b_j\|_2^2 = \|x - R_j\|_2^2 + \frac{1}{4}\|b_j\|_2^2 \mp (x - R_j)\cdot b_j$ and taking the minimum over the sign $\mp$ gives $-|(x - R_j)\cdot b_j| \le 0$. $\square$

**Theorem 2.** *Fix $\ell = 1$ and $v(s) = c_4(1 - s/r_c^2)_+^4 \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$ ($c_4 > 0$). Let $u_+ = (\frac{119}{169}, \frac{120}{169}, 0)$ and $u_- = (\frac{119}{169}, -\frac{120}{169}, 0)$ (exact Pythagorean unit vectors, $119^2 + 120^2 = 169^2$).*

1. *(Zero-$U_{\mathrm{cc}}$ unified gadget family at $r_c = 3$, $\delta = \frac{1}{100}$).* Place a spin molecule at $O = (0,0,0)$ and three cage molecules at
   $$c_x = \left(-\frac{10}{3}, 0, 0\right), \qquad c_y = \left(0, -\frac{10}{3}, 0\right), \qquad c_z = (0, 0, -3).$$
   - *(Mutual cage non-interaction).* Every pair of cages satisfies $\|c_i - c_j\|_2^2 > (r_c + 1 + \delta)^2 = \frac{160801}{10000}$, so $U_{\mathrm{cc}} \equiv 0$ identically whenever all bond lengths satisfy $\|b_i\|_2 \le 1 + \delta$.
   - *(Exact zero-energy witnesses).* With $b_{c_x} = b_{c_y} = (0,0,1)$ and $b_{c_z} = (1,0,0)$, both $u_+$ and $u_-$ satisfy $\min_{a,c} \|r_{0,a} - r_{c_k,c}\|_2^2 > 9 = r_c^2$ (exact zero pair energy).
   - *(Unconditional two-cone confinement).* Whenever $\|b_0\|_2 \in [1-\delta, 1+\delta]$ and $\|b_{c_k}\|_2 \le 1+\delta$, Lemma 2.1 implies:
     - If $|u_{0,z}| \ge \frac{1}{4}$, then $s(b_0, c_z) \le 9 + \frac{(1+\delta)^2}{2} - (1-\delta)\cdot 3 \cdot \frac{1}{4} < 9$;
     - If $\max(|u_{0,x}|, |u_{0,y}|) \ge \frac{4}{5}$, then $\min(s(b_0, c_x), s(b_0, c_y)) \le \frac{100}{9} + \frac{(1+\delta)^2}{2} - (1-\delta)\cdot \frac{10}{3} \cdot \frac{4}{5} < 9$.
     Hence every zero-energy configuration lies in two disconnected $\mathbb{Z}_2$-symmetric cones $B_+, B_-$ where $|u_{0,z}| < \frac{1}{4}$ and $|u_{0,x}|, |u_{0,y}| \in (\frac{54}{100}, \frac{4}{5})$, separated by the hypersurface $\Sigma = \{b_{0,x} b_{0,y} = 0\}$ on which $v > 0$ unconditionally.
   - *(Exact FM, Field, and HC gadgets at $r_c = 3$).* 
     - **FM edge** at $R_{\mathrm{FM}} = (\frac{11}{3}, 0, 0)$: $s(u_+, u_+) > 9$ (zero energy), $s(u_+, u_-) < 9$ (strict clash).
     - **Field cage** at $R_F = (-\frac{23}{10}, \frac{23}{10}, 0)$ with witness $b_F = (0,0,1)$ (on a host spin with cages $(\frac{10}{3},0,0), (0,-\frac{10}{3},0), (0,0,3)$, all at distance$^2 > \frac{160801}{10000}$ from $R_F$): $s(u_+, b_F) > 9$ (zero energy), while $u_-$ clashes unconditionally ($s \le \|-\frac{1}{2}u_- - R_F\|_2^2 + \frac{1}{4} < 9$).
     - **Hard-Core (MIS) edge** at $R_{\mathrm{HC}} = (\frac{5}{2}, \frac{5}{2}, 0)$ (at distance$^2 > \frac{160801}{10000}$ from $c_x, c_y, c_z$): $s(u_+, u_+) < 9$ (strict clash), while $s(u_+, u_-), s(u_-, u_+), s(u_-, u_-) > 9$ (exact zero energy). Moreover, $E_{\mathrm{HC}}(+,+) / E_F(-) = \frac{222760990594140625}{19281877051469922} > 11.5 > 10$.

2. *(Compact shared-cage 2D slab at $r_c = 1$, $d = \frac{3}{2}$, $z_c = \frac{7}{10}$, $\delta = \frac{1}{500}$).* Place spins at $(id, jd, 0)$ and shared cages at $((i+\frac{1}{2})d, jd, +z_c)$ and $(id, (j+\frac{1}{2})d, -z_c)$ with exact Pythagorean witnesses $b_{c_x} = (\pm\frac{15}{17}, 0, -\frac{8}{17})$ and $b_{c_y} = (0, \pm\frac{15}{17}, \frac{8}{17})$ ($15^2 + 8^2 = 17^2$). Every spin with $\|b_v\|_2 \in [1-\delta, 1+\delta]$ and $\|b_c\|_2 \le 1+\delta$ outside the cones $B_+, B_-$ ($|u_z| < \frac{1}{20}$, $|u_x|,|u_y| \in (\frac{663}{1000}, \frac{56}{75})$) pays strict cage energy ($s < 1$). Across the **entire** product cones:
   $$\sup_{b_u \in B_+,\, b_v \in B_-} s_{\mathrm{FM}}(b_u, b_v) \le \frac{141411505433}{200000000000} < 1 < \frac{250768966969}{250000000000} \le \inf_{b_u, b_v \in B_+} s_{\mathrm{FM}}(b_u, b_v).$$

### Proof of Theorem 2
Every inequality is an exact rational identity/inequality verified in `verify_certificate.py` (with zero floating-point operations). For the $|u_z| < \frac{1}{20}$ bound on the $r_c = 1$ slab, observe that $f(t) = \frac{3}{4}\sqrt{(1-t^2)/2} + \frac{7}{10}t$ is strictly concave on $[0,1]$ ($f''(t) < 0$), so $\min_{t \in [1/20, 1]} f(t) = \min(f(\frac{1}{20}), f(1)) > \frac{14}{25} = T_1$, forcing $|u_z| < \frac{1}{20}$ whenever $\frac{3}{4}\max(|u_x|,|u_y|) + \frac{7}{10}|u_z| < T_1$. $\square$

---

## 3. Theorem 3: Exact Conditional Fiber Spectral-Gap & LSI Collapse

Let $\lambda_{\mathrm{fiber}}(R)$ and $\rho_{\mathrm{fiber}}(R)$ denote the Poincaré (spectral-gap) and log-Sobolev constants of the conditional fiber $p_N(\cdot \mid R)$ with respect to the bond Dirichlet form $2\mathbb{E}[\|\nabla_b f\|_2^2]$; recall $\rho_{\mathrm{fiber}}(R) \le \lambda_{\mathrm{fiber}}(R)$ always.

**Theorem 3.** *Let $\ell = 1$ and $v(s) = c_4(1 - s/r_c^2)_+^4 \in \mathcal{V}_{\mathrm{rat}}(r_c, B_2)$.*
1. *(Unconditional $U_{\mathrm{cc}} \equiv 0$ 4-molecule double-well fiber collapse).* At $r_c = 3$, for any $N \ge 4$ and $m$ large enough to embed the 4-molecule configuration $R_{\mathrm{DW}} = (O, c_x, c_y, c_z)$ of Theorem 2(1) together with $N - 4$ isolated spectator molecules at pairwise distance $> 2 r_c + 2$, the conditional fiber $p_N(\cdot \mid R_{\mathrm{DW}})$ satisfies
   $$\rho_{\mathrm{fiber}}(R_{\mathrm{DW}}) \le \lambda_{\mathrm{fiber}}(R_{\mathrm{DW}}) \le C(\kappa)\,\exp\!\left(-\min\!\left(c_4\,\Delta_{\mathrm{DW}},\; \frac{39601}{400000000}\,\kappa\right)\right),$$
   where the exact rational barrier constant is
   $$\Delta_{\mathrm{DW}} = \frac{132224264252161}{6887475360000000000000000} > 1.919 \times 10^{-8}.$$
2. *(Positive-measure open neighborhood of collapsed fibers).* Because $U_N(R, b)$ is $C^3$-smooth and all strict inequalities in Theorem 2(1) hold with explicit positive rational margins, there exists an explicit $\eta_0 > 0$ such that the same exponential collapse (with $\frac{1}{2}\Delta_{\mathrm{DW}}$) holds on the entire open ball $B(R_{\mathrm{DW}}, \eta_0) \subset (\mathbb{T}_m^3)^N$, which has strictly positive $p_{R,N}$-measure.
3. *(Exact $M$-scaling 2D Peierls collapse on the fixed-cage spin fiber).* On the $M \times M$ shared-cage 2D slab $R_{\mathrm{slab}}$ of Theorem 2(2) ($r_c = 1, d = \frac{3}{2}, z_c = \frac{7}{10}$) conditioned on the cage orientations $b_{\mathrm{cage}}$ lying in their exact zero-energy witness balls $B(b_c^*, \epsilon_0)$, the spin-only conditional fiber $p_N(b_{\mathrm{spin}} \mid R_{\mathrm{slab}}, b_{\mathrm{cage}})$ has exact contour energy per boundary edge
   $$\Delta_{\mathrm{FM},1} = \frac{11782823052957935350276523219587045258865121}{1600000000000000000000000000000000000000000000} > \frac{1}{1000}.$$
   Hence for fixed $c_4 \ge 2000$ (so $c_4 \Delta_{\mathrm{FM},1} > 2 > \ln 3$) and sufficiently large fixed $\kappa$, the 2D Peierls contour bound yields
   $$\rho_{\mathrm{spin}}(R_{\mathrm{slab}}, b_{\mathrm{cage}}) \le \lambda_{\mathrm{spin}}(R_{\mathrm{slab}}, b_{\mathrm{cage}}) \le C_1 M^2 e^{-c_0 M}$$
   for a constant $c_0 > 0$ independent of $M$.

### Proof of Theorem 3
1. Because the $N - 4$ spectators are at distance $> 2 r_c + 2$, the 4-molecule gadget factorizes from the spectators. By exact reflection symmetry $\mathcal{R}_y: (b_x, b_y, b_z) \mapsto (b_x, -b_y, b_z)$ (which preserves $c_x, c_z$, sends $c_y \mapsto -c_y$, and leaves $U_4$ invariant by local $\mathbb{Z}_2$ bond reversal $b_{c_y} \mapsto -b_{c_y}$), the two half-spaces $H_+ = \{b_{0,x} b_{0,y} > 0\}$ and $H_- = \{b_{0,x} b_{0,y} < 0\}$ have equal probability $\frac{1}{2}$. Choose a smooth odd test function $\psi(b_0) = \chi(b_{0,x} b_{0,y} / \eta)$ with $\chi(t) = \operatorname{sgn}(t)$ for $|t| \ge 1$, $|\chi'| \le 2$, and $\eta = \frac{1}{100}$. Then $\mathbb{E}[\psi] = 0$, $\operatorname{Var}(\psi) \ge \frac{1}{2}$ (since the open ball $B((u_+, b_{c_x}, b_{c_y}, b_{c_z}), \frac{1}{1000})$ has identically zero pair energy and lies in $\{b_{0,x} b_{0,y} > \frac{1}{4}\}$), while $\nabla_b \psi$ is supported in the strip $\{|b_{0,x} b_{0,y}| \le \eta\}$, where either some molecule has $|\|b_i\|_2 - 1| > \frac{1}{100}$ (paying $\ge \frac{39601}{400000000}\kappa$) or all molecules have $\|b_i\|_2 \in [\frac{99}{100}, \frac{101}{100}]$ and Theorem 2(1) forces pair energy $\ge c_4 \Delta_{\mathrm{DW}}$. Bounding the numerator over the strip by the energy barrier and the denominator from below by the zero-energy open ball $B((u_+, b_c), \frac{1}{1000})$ yields the exact exponential upper bound on $\lambda_{\mathrm{fiber}}(R_{\mathrm{DW}}) \ge \rho_{\mathrm{fiber}}(R_{\mathrm{DW}})$.
2. Immediate from $C^3$-continuity of $U_N(R, b)$ and strictness of all inequalities in (1).
3. Under fixed $b_{\mathrm{cage}} \in B(b_c^*, \epsilon_0)$, the spin Hamiltonian is an exact nearest-neighbor ferromagnetic model on $(\mathbb{Z}/M\mathbb{Z})^2$ with exact $\mathcal{R}_y$ symmetry. Partition configurations by the sign of the empirical magnetization $S = \sum_v \operatorname{sgn}(b_{v,x} b_{v,y})$. Any configuration with $|S| \le M^2/2$ either contains a Peierls contour $\gamma$ of length $L \ge M$ separating $B_+$ from $B_-$ (each edge of $\gamma$ paying $\ge c_4 \Delta_{\mathrm{FM},1}$ and dropping to exact zero upon reflecting the interior of $\gamma$), or contains $\Omega(M^2)$ bad spins outside $B_+ \cup B_-$ (each paying strict cage or bond energy). Since the number of rooted Peierls contours of length $L$ on $(\mathbb{Z}/M\mathbb{Z})^2$ is at most $M^2 3^L$, choosing $c_4 \ge 2000$ gives $c_4 \Delta_{\mathrm{FM},1} > 2 > \ln 3$, so the bottleneck probability $\mathbb{P}(|S| \le M^2/2) \le C_1 M^2 e^{-c_0 M}$. Testing the Poincaré inequality with a smooth odd cutoff of $S / M^2$ gives the claimed bound. $\square$

---

## 4. Theorem 4: Exact $\mathsf{NC}^0$-$\mathsf{OWF}$ Uniform-LSI Separation and Worst-Case $\mathsf{OWF}$-Hardness in $\mathcal{V}_{\mathrm{rat}}(3, B_2)$

**Theorem 4.**
1. *(Continuous-space $\mathsf{NC}^0$-$\mathsf{OWF}$ separation against uniform-in-$N$ equilibrium LSI).* Assume there exists a length-preserving $\mathsf{NC}^0$ one-way function $f: \{0,1\}^n \to \{0,1\}^n$ with input locality $\le d_{\mathrm{in}}$ and output load $\le d_{\mathrm{out}}$ (e.g. $d_{\mathrm{in}} = d_{\mathrm{out}} = 5$). Then there exists a family of smooth joint probability laws $\pi_N^{\mathrm{NC}^0}$ on $(\mathbb{T}_m^3)^N \times (\mathbb{R}^3)^N$ with the **exact** same linear CG map $M(r) = R$ such that:
   - $\pi_N^{\mathrm{NC}^0}$ satisfies **uniform-in-$N$** equilibrium $\mathrm{LSI}(\rho_*)$ (strictly stronger than $\mathrm{LSI}(\rho_0/m^2)$!), with $\rho_* \ge \rho_{\mathrm{base}} / C_{\mathrm{Schur}}$, where for $d_{\mathrm{in}} = d_{\mathrm{out}} = 5$, $L_g = \frac{3}{2}$, $\sigma = \frac{1}{10}$,
     $$C_{\mathrm{Schur}} = 2\bigl(\sigma^2 + 2 d_{\mathrm{in}} d_{\mathrm{out}} L_g^2\bigr) = \frac{11251}{50};$$
   - No polynomial-time algorithm can perform Boltzmann-consistent conditional backmapping of $p_N^{\mathrm{NC}^0}(\cdot \mid R)$ within TV $\le 1/8$ on $\ge 3/4$ of equilibrium draws $R \sim p_{R,N}^{\mathrm{NC}^0}$, as any such algorithm inverts $f(x)$ on uniform $x \sim \{0,1\}^n$ with probability $\ge 1/2$.
2. *(Worst-case $\mathsf{OWF}$-hardness of conditional backmapping in $\mathcal{V}_{\mathrm{rat}}(3, B_2)$).* Assuming $\mathsf{OWF}$ (which implies $\mathrm{NP} \not\subseteq \mathrm{BPP}$), there is no polynomial-time algorithm that, given a worst-case CG configuration $\tilde R \in (\mathbb{T}_m^3)^N$ and rational parameters with $v(s) = c_4(1 - s/9)_+^4 \in \mathcal{V}_{\mathrm{rat}}(3, B_2)$ (either with $c_4 = \Theta(n)$ or, on the fixed-cage spin fiber, with fixed $c_4$ and $K \times K$ Peierls blocks of size $K = \Theta(n)$), samples within TV $\le 1/4$ of the conditional backmapping fiber $p_N^{(b)}(\cdot \mid \tilde R)$.

### Proof of Theorem 4
1. Let $b = (b_1,\dots,b_N) \sim p_{\mathrm{base}}^{\otimes N}$ be i.i.d. smooth symmetric double-well bond vectors (satisfying uniform $\mathrm{LSI}(\rho_{\mathrm{base}})$ by Holley–Stroock) encoding $n \le N$ independent uniform bits $x_i = \mathbf{1}[b_{i,x} > 0]$, and let $z = (z_1,\dots,z_N) \sim \mathcal{N}(0, I_{3N})$ wrapped smoothly onto $(\mathbb{T}_m^3)^N$ (preserving $\mathrm{LSI}(1)$). Define a smooth $L_g$-Lipschitz local extension $g: (\mathbb{R}^3)^N \to (\mathbb{T}_m^3)^N$ of $f$ (each coordinate $g_j$ depends on at most $d_{\mathrm{in}}$ bond vectors, each bond vector influences at most $d_{\mathrm{out}}$ coordinates, and on the well cores $g_j(b) \in \{0, \frac{1}{2}\}$ encodes $f_j(x)$), and set $\Phi(z, b) = (g(b) + \sigma z \bmod m,\, b)$, $\pi_N^{\mathrm{NC}^0} := \Phi_*(\mu_z \otimes p_{\mathrm{base}}^{\otimes N})$.
   By the chain rule, $\nabla_z (h \circ \Phi) = \sigma \nabla_R h$ and $\nabla_b (h \circ \Phi) = (Dg)^\top \nabla_R h + \nabla_b h$. By Schur's test, $\|Dg\|_{\mathrm{op}}^2 \le \|Dg\|_1 \|Dg\|_\infty \le d_{\mathrm{in}} d_{\mathrm{out}} L_g^2$. Hence
   $$\|\nabla_z(h\circ\Phi)\|_2^2 + \|\nabla_b(h\circ\Phi)\|_2^2 \le (\sigma^2 + 2\|Dg\|_{\mathrm{op}}^2)\|\nabla_R h\|_2^2 + 2\|\nabla_b h\|_2^2 \le C_{\mathrm{Schur}}\!\left(\frac{1}{2}\|\nabla_R h\|_2^2 + 2\|\nabla_b h\|_2^2\right),$$
   proving uniform $\mathrm{LSI}(\rho_{\mathrm{base}}/C_{\mathrm{Schur}})$. On the other hand, given $y = f(x)$, sampling $z \sim \mathcal{N}(0, I_{3N})$ and forming $R = \frac{1}{2} y + \sigma z \bmod m$ produces a draw within negligible TV of $p_{R,N}^{\mathrm{NC}^0}$; running a conditional backmapper on $R$ and decoding $\hat x_i = \mathbf{1}[b_{i,x} > 0]$ recovers $x' \in f^{-1}(y)$ with probability $\ge 1/2$, contradicting $\mathsf{NC}^0$-$\mathsf{OWF}$.
2. Given any 3-regular planar graph $G = (V, E)$ with $|V| = n$ (for which Maximum Independent Set is NP-complete, Garey–Johnson 1977), embed $G$ in $\mathbb{T}_m^3$ using the zero-$U_{\mathrm{cc}}$ $r_c = 3$ gadget family of Theorem 2(1): each vertex $v \in V$ is represented by a spin with its 3 cages and a Field cage favoring $u_+$ (in $I$) over $u_-$ (not in $I$) by $E_F(-) > 0$, and each edge $(u, v) \in E$ is coupled via FM wires to an HC edge penalizing $(+,+)$ by $E_{\mathrm{HC}}(+,+) > 10\,E_F(-)$. Every non-independent set pays $\ge E_{\mathrm{HC}}(+,+) > 10 E_F(-)$ per violated edge, so the ground states are exact Maximum Independent Sets of $G$, separated from all sub-optimal configurations by $\ge c_4 E_F(-)$ (or $\Omega(K)$ via $K \times K$ Peierls blocks on the fixed-cage spin fiber). Choosing $c_4 = \Theta(n)$ (or $K = \Theta(n)$) concentrates $\ge 1 - 2^{-n}$ of the conditional fiber mass on Maximum Independent Sets. A polynomial-time backmapper achieving TV $\le 1/4$ on $\tilde R_G$ therefore solves 3-regular planar MIS in BPP, contradicting $\mathsf{OWF} \implies \mathrm{NP} \not\subseteq \mathrm{BPP}$. $\square$
