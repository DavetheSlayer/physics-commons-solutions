# Exact Structural, Sum-Rule, Limiting-Regime, and Stieltjes-Measure Theorems for the Four-Copper Plaquette Impurity Dipole Response (PC-91201)

## 0. Scope and Classification

This document presents **partial progress**, consisting of mathematical identities and inequalities with the limitations noted below, on Physics Commons problem **PC-91201** (*How large is the vertex correction to the dipole response of a doped four-copper impurity with twelve bath levels at 200 K?*).

See `REVISIONS.md` for the corrections made in Revision 2.

We do **not** claim numerical evaluation of the interacting 16-orbital grand-canonical thermal averages $D_m$, $B_m$, $R_m$, or $D'_m$ at $T = 200\text{ K}$ (whose largest fixed-$(N_\uparrow, N_\downarrow)$ sectors reach $1.31 \times 10^8$ states before symmetry reduction and exceed the 3.0 GiB available RAM on the execution host). Instead, we prove six exact, non-perturbative mathematical theorems governing the full model for arbitrary bath multiplicity $L \ge 1$, interaction $U \in \mathbb{R}$, and temperature $T > 0$, together with an **Exact Conditional Reduction Theorem** for the 16-orbital 200 K decision problem. `verify_certificate.py` checks selected instances of the algebraic identities, combinatorial formulas, rational benchmarks, operator-norm bounds, Stieltjes inequalities, and truncation estimates in pure standard-library rational arithmetic (`int` and `fractions.Fraction`, zero floating-point operations). The general statements rest on the written proofs below, and checks using published numerical data are conditional on those inputs.

---

## 1. Model Definition and Notation

Let the four interacting copper sites be indexed by $i \in \{0, 1, 2, 3\}$ at plaquette coordinates
$$r_0 = (0,0), \quad r_1 = (1,0), \quad r_2 = (0,1), \quad r_3 = (1,1),$$
with cluster momenta $K \in \mathcal{K} = \{(0,0), (\pi,0), (0,\pi), (\pi,\pi)\} \cong \mathbb{Z}_2 \times \mathbb{Z}_2$ and Walsh-Hadamard orthogonal transformation
$$d_{K\sigma} = \sum_{i=0}^3 W_{Ki} d_{i\sigma}, \qquad W_{Ki} = \frac{1}{2} e^{-i K \cdot r_i} = \frac{1}{2} (-1)^{q_x x_i + q_y y_i} \in \left\{-\frac{1}{2}, +\frac{1}{2}\right\},$$
where $K = (\pi q_x, \pi q_y)$ with $q_x, q_y \in \{0, 1\}$, so $W^T = W$ and $W^2 = I_4$.

For $L \ge 1$ bath levels per momentum ($L = 3$ in the full 16-orbital model; $L = 1$ in the 8-orbital test case), the Hamiltonian is $H = H_0 + H_U$ with
$$H_0 = H_d + H_{\mathrm{bath}} + H_{\mathrm{hyb}},$$
$$H_d = \varepsilon_d \sum_{K,\sigma} d^\dagger_{K\sigma} d_{K\sigma} = \varepsilon_d \sum_{i,\sigma} n_{i\sigma}, \qquad H_{\mathrm{bath}} = \sum_{K,l,\sigma} e_{Kl} b^\dagger_{Kl\sigma} b_{Kl\sigma},$$
$$H_{\mathrm{hyb}} = \sum_{K,l,\sigma} V_{Kl} \left(d^\dagger_{K\sigma} b_{Kl\sigma} + b^\dagger_{Kl\sigma} d_{K\sigma}\right), \qquad H_U = U \sum_{i=0}^3 n_{i\uparrow} n_{i\downarrow}.$$
In all four doping sets of `model.json` ($p \in \{0.15, 0.18, 0.21, 0.26\}$), the bath parameters satisfy the $x \leftrightarrow y$ reflection symmetry
$$(e_{(\pi,0),l}, V_{(\pi,0),l}) = (e_{(0,\pi),l}, V_{(0,\pi),l}) \qquad (l = 1, \dots, L).$$

Let $x_i = (-\frac{1}{2}, +\frac{1}{2}, -\frac{1}{2}, +\frac{1}{2})$ for $i = 0,1,2,3$, so $x_i = -\frac{1}{2} e^{i Q \cdot r_i}$ with $Q = (\pi, 0)$. The two dipole operators are
$$P = \sum_{i,\sigma} x_i n_{i\sigma}, \qquad P' = P + \alpha \sum_{l=1}^L \sum_{i,\sigma} x_i b^\dagger_{il\sigma} b_{il\sigma} \quad \left(\alpha = \frac{3}{2}\right),$$
where $b_{il\sigma} = \sum_K W_{Ki} b_{Kl\sigma}$.

At inverse temperature $\beta = (k_B T)^{-1} > 0$, bosonic Matsubara frequencies $\nu_m = 2\pi m / \beta$ ($m \in \mathbb{Z}_{\ge 0}$), and fermionic Matsubara frequencies $\omega_n = (2n+1)\pi / \beta$ ($n \in \mathbb{Z}$), the grand-canonical dipole response, moved-bath dipole response, bubble response, and vertex ratio are
$$D_m = \int_0^\beta d\tau\, e^{i\nu_m \tau} \langle P(\tau) P \rangle = \frac{1}{Z} \sum_{a,b} e^{-\beta E_a} |\langle b | P | a \rangle|^2 \frac{2(E_b - E_a)}{(E_b - E_a)^2 + \nu_m^2} \quad (m \ge 1),$$
$$D'_m = \int_0^\beta d\tau\, e^{i\nu_m \tau} \langle P'(\tau) P' \rangle, \qquad B_m = -\frac{1}{2\beta} \sum_{n \in \mathbb{Z}} \sum_{K \in \mathcal{K}} G_K(i\omega_n + i\nu_m) G_{K+Q}(i\omega_n), \qquad R_m = \frac{D_m}{B_m},$$
where $Z = \operatorname{Tr}(e^{-\beta H})$, $G_K(i\omega_n) = -\int_0^\beta d\tau\, e^{i\omega_n \tau} \langle d_{K\sigma}(\tau) d^\dagger_{K\sigma} \rangle$ is spin-independent, and at $m = 0$ the spectral factor $2(E_b - E_a)/[(E_b - E_a)^2 + \nu_m^2]$ is replaced by $\beta$ for degenerate pairs $E_a = E_b$.

---

## 2. Theorem 1: Exact $D_4 \times SU(2) \times U(1)_\uparrow \times U(1)_\downarrow$ Symmetry, Selection Rules, and Closed-Form Momentum-Block Dimensions

**Theorem 1.** *Let $(e_{(\pi,0),l}, V_{(\pi,0),l}) = (e_{(0,\pi),l}, V_{(0,\pi),l})$ for all $l = 1,\dots,L$. Then:*

1. **Momentum-basis form of $P$ and $P'$:**
   $$P = -\frac{1}{2} \sum_{K,\sigma} d^\dagger_{K+Q,\sigma} d_{K\sigma}, \qquad P' = -\frac{1}{2} \sum_{K,\sigma} d^\dagger_{K+Q,\sigma} d_{K\sigma} - \frac{3}{4} \sum_{K,l,\sigma} b^\dagger_{K+Q,l,\sigma} b_{Kl\sigma}.$$

2. **Exact symmetry group and operator parities:** Let $T_x, T_y, \sigma_d$ be the unitary Fock-space representations of the site permutations $(0,0)\leftrightarrow(1,0), (0,1)\leftrightarrow(1,1)$ ($T_x$), $(0,0)\leftrightarrow(0,1), (1,0)\leftrightarrow(1,1)$ ($T_y$), and $(1,0)\leftrightarrow(0,1)$ ($\sigma_d$). They generate the dihedral group $D_4$ of order 8, commute with $H$, $N_\uparrow$, $N_\downarrow$, and total spin $\mathbf{S}^2$, and act on $P, P'$ by
   $$T_x P T_x^{-1} = -P, \quad T_y P T_y^{-1} = +P, \quad T_x P' T_x^{-1} = -P', \quad T_y P' T_y^{-1} = +P'.$$

3. **Exact vanishing averages, selection rules, and Green-function reduction:** For all $U \in \mathbb{R}$ and $T > 0$:
   - $\langle P \rangle = \langle P' \rangle = 0$ identically, and $\langle a | P | a \rangle = \langle a | P' | a \rangle = 0$ for every $T_x$-eigenstate $|a\rangle$.
   - $P$ and $P'$ connect only eigenstates with identical $(N_\uparrow, N_\downarrow)$, identical total spin $S$, identical $T_y$-eigenvalue ($\Delta k_y = 0$), and opposite $T_x$-eigenvalue ($\Delta k_x = \pi \pmod{2\pi}$).
   - $G_{(\pi,0)}(z) = G_{(0,\pi)}(z)$ identically for all $z \in \mathbb{C} \setminus \mathbb{R}$, reducing $B_m$ to two distinct pairs involving only the three independent Green functions $\{G_{(0,0)}, G_{(\pi,0)}, G_{(\pi,\pi)}\}$:
     $$B_m = -\frac{1}{\beta} \sum_{n \in \mathbb{Z}} \operatorname{Re}\!\Big[ G_{(0,0)}(i\omega_n + i\nu_m) G_{(\pi,0)}(i\omega_n) + G_{(\pi,0)}(i\omega_n + i\nu_m) G_{(\pi,\pi)}(i\omega_n) \Big].$$

4. **Closed-form $\mathbb{Z}_2 \times \mathbb{Z}_2$ momentum-block dimensions:** In a model with $L + 1$ orbitals per momentum ($4(L+1)$ orbitals total per spin), the exact dimension of the fixed-$(n_\uparrow, n_\downarrow)$ sector with total momentum $K_{\mathrm{tot}} \in \mathbb{Z}_2 \times \mathbb{Z}_2$ is
   $$\dim \mathcal{H}_{n_\uparrow, n_\downarrow, K_{\mathrm{tot}}} = \frac{1}{4} \binom{4(L+1)}{n_\uparrow} \binom{4(L+1)}{n_\downarrow} + \frac{1}{4} \delta_{2 \mid n_\uparrow} \delta_{2 \mid n_\downarrow} (-1)^{(n_\uparrow + n_\downarrow)/2} \binom{2(L+1)}{n_\uparrow / 2} \binom{2(L+1)}{n_\downarrow / 2} \begin{cases} 3 & K_{\mathrm{tot}} = (0,0), \\ -1 & K_{\mathrm{tot}} \neq (0,0). \end{cases}$$

**Proof.**
(1) Since $x_i = -\frac{1}{2} e^{i Q \cdot r_i}$ and $d_{i\sigma} = \sum_K W_{Ki} d_{K\sigma}$ with $W_{Ki} = \frac{1}{2} e^{-i K \cdot r_i}$,
$$\sum_i x_i d^\dagger_{i\sigma} d_{i\sigma} = -\frac{1}{2} \sum_{K, K'} \left(\frac{1}{4} \sum_i e^{i(K - K' + Q)\cdot r_i}\right) d^\dagger_{K\sigma} d_{K'\sigma} = -\frac{1}{2} \sum_K d^\dagger_{K+Q,\sigma} d_{K\sigma},$$
using $\frac{1}{4} \sum_i e^{i P \cdot r_i} = \delta_{P, 0 \pmod{2\pi}}$ and $Q = -Q \pmod{2\pi}$. The identical calculation on $b_{il\sigma}$ scaled by $\alpha = 3/2$ gives the second term of $P'$.

(2) In the momentum basis, $T_x d_{K\sigma} T_x^{-1} = e^{i K_x} d_{K\sigma}$ and $T_y d_{K\sigma} T_y^{-1} = e^{i K_y} d_{K\sigma}$ (and similarly for $b_{Kl\sigma}$), while $\sigma_d$ fixes $(0,0), (\pi,\pi)$ and exchanges $(\pi,0) \leftrightarrow (0,\pi)$. Thus $T_x, T_y$ leave every diagonal term in $H_0$ and every $V_{Kl}(d^\dagger_{K\sigma} b_{Kl\sigma} + \mathrm{h.c.})$ invariant; $\sigma_d$ leaves $H_0$ invariant because $(e, V)_{(\pi,0)} = (e, V)_{(0,\pi)}$. Since $H_U = U \sum_i n_{i\uparrow} n_{i\downarrow}$ is invariant under all site permutations $S_4 \supset D_4$, $[g, H] = 0$ for all $g \in D_4$. For $P$, $T_x (d^\dagger_{K+Q,\sigma} d_{K\sigma}) T_x^{-1} = e^{i Q_x} d^\dagger_{K+Q,\sigma} d_{K\sigma} = -d^\dagger_{K+Q,\sigma} d_{K\sigma}$ and $T_y$ yields $e^{i Q_y} = +1$; the same holds for $P'$.

(3) By cyclicity of the trace and $T_x H T_x^{-1} = H$, $\langle P \rangle = \operatorname{Tr}(e^{-\beta H} T_x P T_x^{-1}) / Z = -\langle P \rangle \implies \langle P \rangle = 0$ (and likewise $\langle P' \rangle = 0$). Since $P, P'$ are spin-singlet particle-conserving operators with $(T_x, T_y)$ parities $(-1, +1)$, the selection rules follow immediately. Since $\sigma_d d_{(\pi,0),\sigma} \sigma_d^{-1} = d_{(0,\pi),\sigma}$ and $\sigma_d$ commutes with $H$, $G_{(\pi,0)}(z) = G_{(0,\pi)}(z)$. Finally, $G_K(-z) = G_K(z)^*$ for $z \in i\mathbb{R}$ implies that pairing $n$ with $-n - m - 1$ cancels all imaginary parts in $B_m$, while $K \leftrightarrow K+Q$ pairs $(0,0)\leftrightarrow(\pi,0)$ and $(0,\pi)\leftrightarrow(\pi,\pi)$ each with multiplicity 2, yielding the stated 2-pair real formula.

(4) For one spin species with $n$ electrons among $4(L+1)$ orbitals, the character generating function of $\mathbb{Z}_2 \times \mathbb{Z}_2$ on the exterior algebra $\Lambda^\bullet \mathbb{C}^{4(L+1)}$ is
$$\operatorname{Tr}_{\Lambda^\bullet}(g \, z^N) = \begin{cases} (1+z)^{4(L+1)} & g = e, \\ (1+z)^{2(L+1)} (1-z)^{2(L+1)} = (1-z^2)^{2(L+1)} & g \neq e, \end{cases}$$
since every nontrivial element $g \in \mathbb{Z}_2 \times \mathbb{Z}_2$ has eigenvalues $+1$ on $2(L+1)$ orbitals and $-1$ on the remaining $2(L+1)$ orbitals. Taking the coefficient of $z^{n_\uparrow}$ and $z^{n_\downarrow}$ gives the two-spin character
$$\chi_{n_\uparrow, n_\downarrow}(g) = \begin{cases} \binom{4(L+1)}{n_\uparrow} \binom{4(L+1)}{n_\downarrow} & g = e, \\ \delta_{2 \mid n_\uparrow} \delta_{2 \mid n_\downarrow} (-1)^{(n_\uparrow + n_\downarrow)/2} \binom{2(L+1)}{n_\uparrow/2} \binom{2(L+1)}{n_\downarrow/2} & g \neq e. \end{cases}$$
Projecting onto the irreducible character $\psi_{K_{\mathrm{tot}}}$ via $\dim \mathcal{H}_{n_\uparrow, n_\downarrow, K_{\mathrm{tot}}} = \frac{1}{4} \sum_{g \in \mathbb{Z}_2^2} \psi_{K_{\mathrm{tot}}}(g) \chi_{n_\uparrow, n_\downarrow}(g)$ and noting $\sum_{g \neq e} \psi_{K_{\mathrm{tot}}}(g) = 3$ for $K_{\mathrm{tot}} = (0,0)$ and $-1$ for $K_{\mathrm{tot}} \neq (0,0)$ completes the proof. $\square$

**Corollary 1.1 (Exact 16-orbital block dimensions).** For $L = 3$ ($4(L+1) = 16$, total Hilbert space $4^{16} = 4{,}294{,}967{,}296$), every sector with $n_\uparrow$ or $n_\downarrow$ odd splits into four **strictly equal** momentum blocks, whereas for $n_\uparrow$ and $n_\downarrow$ both even the momentum distribution is generally unequal. Subtracting the two cases of Theorem 1(4) gives, for every $K_{\mathrm{tot}} \neq (0,0)$,
$$\dim \mathcal{H}_{n_\uparrow, n_\downarrow, (0,0)} - \dim \mathcal{H}_{n_\uparrow, n_\downarrow, K_{\mathrm{tot}}} = (-1)^{(n_\uparrow + n_\downarrow)/2} \binom{8}{n_\uparrow/2}\binom{8}{n_\downarrow/2}.$$
Thus $K_{\mathrm{tot}} = (0,0)$ has an **excess** of $\binom{8}{n_\uparrow/2}\binom{8}{n_\downarrow/2}$ states over each other momentum when $(n_\uparrow + n_\downarrow)/2$ is even, and a **deficit** of the same magnitude when $(n_\uparrow + n_\downarrow)/2$ is odd. For general $L$ the same statement holds with $\binom{2(L+1)}{n_\uparrow/2}\binom{2(L+1)}{n_\downarrow/2}$ (zero if either binomial coefficient vanishes):
- $(8,8)$ ($N=16$): $165{,}636{,}900 = 41{,}412{,}900 + 3 \times 41{,}408{,}000$ (excess $70^2 = 4{,}900$).
- $(8,9)$ ($N=17$): $147{,}232{,}800 = 4 \times 36{,}808{,}200$.
- $(8,10)$ ($N=18$): $103{,}062{,}960 = 25{,}762{,}800 + 3 \times 25{,}766{,}720$ (deficit $70 \times 56 = 3{,}920$; the same holds for $(10,8)$).
- $(9,9)$ ($N=18$): $130{,}873{,}600 = 4 \times 32{,}718{,}400$.
- $(9,10)$ ($N=19$): $91{,}611{,}520 = 4 \times 22{,}902{,}880$.
- $(10,10)$ ($N=20$): $64{,}128{,}064 = 16{,}034{,}368 + 3 \times 16{,}031{,}232$ (excess $56^2 = 3{,}136$).
- $(10,11)$ ($N=21$): $34{,}978{,}944 = 4 \times 8{,}744{,}736$.

---

## 3. Theorem 2: Exact Non-Interacting Solution ($U = 0$) and Unconditional Proof of $R_m^{(0)} \equiv 1$

**Theorem 2.** *At $U = 0$, for every $L \ge 1$, every set of real parameters $(\varepsilon_d, e_{Kl}, V_{Kl})$, every temperature $T > 0$, and every $m \ge 0$:*

1. $H_0$ block-diagonalizes into four $(L+1) \times (L+1)$ real symmetric arrowhead matrices $h_K$ (one per momentum $K$, identical for both spins) with eigenpairs $(E_{K,\alpha}, u_{K,\alpha})$ ($\alpha = 0, \dots, L$), where the $d$-orbital weight is the exact residue of the non-interacting Green function $G_K^{(0)}(z) = \left(z - \varepsilon_d - \sum_{l=1}^L \frac{V_{Kl}^2}{z - e_{Kl}}\right)^{-1}$:
   $$|u_{K,\alpha}^{(0)}|^2 = \left(1 + \sum_{l=1}^L \frac{V_{Kl}^2}{(E_{K,\alpha} - e_{Kl})^2}\right)^{-1}, \qquad u_{K,\alpha}^{(l)} = \frac{V_{Kl}}{E_{K,\alpha} - e_{Kl}} u_{K,\alpha}^{(0)} \quad (l = 1, \dots, L)$$
   (whenever $E_{K,\alpha} \neq e_{Kl}$).

2. *The exact dipole response and exact bubble response coincide identically:*
   $$D_m^{(0)} = B_m^{(0)} = \frac{1}{2} \sum_{K \in \mathcal{K}} \sum_{\alpha, \gamma = 0}^L |u_{K,\alpha}^{(0)}|^2 |u_{K+Q,\gamma}^{(0)}|^2 \frac{\bigl(f(E_{K+Q,\gamma}) - f(E_{K,\alpha})\bigr)(E_{K,\alpha} - E_{K+Q,\gamma})}{(E_{K,\alpha} - E_{K+Q,\gamma})^2 + \nu_m^2},$$
   *where $f(\varepsilon) = (e^{\beta \varepsilon} + 1)^{-1}$ (and at $m = 0$, the ratio $\frac{f(\varepsilon') - f(\varepsilon)}{\varepsilon - \varepsilon'}$ is replaced by $\beta f(\varepsilon)(1 - f(\varepsilon))$ when $\varepsilon = \varepsilon'$). Consequently,*
   $$R_m^{(0)} = \frac{D_m^{(0)}}{B_m^{(0)}} \equiv 1$$
   *holds unconditionally (with zero approximation error) for all $L, T, m$.*

3. *The exact moved-bath dipole response at $U = 0$ is*
   $$D'^{(0)}_m = \frac{1}{2} \sum_{K \in \mathcal{K}} \sum_{\alpha, \gamma = 0}^L \left| u_{K,\alpha}^{(0)} u_{K+Q,\gamma}^{(0)} + \frac{3}{2} \sum_{l=1}^L u_{K,\alpha}^{(l)} u_{K+Q,\gamma}^{(l)} \right|^2 \frac{\bigl(f(E_{K+Q,\gamma}) - f(E_{K,\alpha})\bigr)(E_{K,\alpha} - E_{K+Q,\gamma})}{(E_{K,\alpha} - E_{K+Q,\gamma})^2 + \nu_m^2},$$
   *so $D'^{(0)}_m \neq B_m^{(0)}$ in general.*

**Proof.**
Let $c^\dagger_{K\alpha\sigma} = u_{K,\alpha}^{(0)} d^\dagger_{K\sigma} + \sum_{l=1}^L u_{K,\alpha}^{(l)} b^\dagger_{Kl\sigma}$ be the exact eigenmode operators, so $H_0 = \sum_{K,\alpha,\sigma} E_{K,\alpha} c^\dagger_{K\alpha\sigma} c_{K\alpha\sigma}$. Then $d_{K\sigma} = \sum_\alpha u_{K,\alpha}^{(0)} c_{K\alpha\sigma}$ and $b_{Kl\sigma} = \sum_\alpha u_{K,\alpha}^{(l)} c_{K\alpha\sigma}$, so $G_K^{(0)}(i\omega_n) = \sum_\alpha \frac{|u_{K,\alpha}^{(0)}|^2}{i\omega_n - E_{K,\alpha}}$.

For any one-body Hermitian operator $A = \sum_{K,\sigma} \sum_{\alpha,\gamma} A_{K;\alpha\gamma} c^\dagger_{K+Q,\gamma,\sigma} c_{K,\alpha,\sigma}$ with $\langle A \rangle = 0$ (which holds for both $P$ and $P'$ by Theorem 1), Wick's theorem at $U = 0$ gives
$$\langle A(\tau) A(0) \rangle = 2 \sum_K \sum_{\alpha,\gamma} |A_{K;\alpha\gamma}|^2 e^{(E_{K+Q,\gamma} - E_{K,\alpha})\tau} f(E_{K+Q,\gamma}) (1 - f(E_{K,\alpha}))$$
(the factor $2$ from summing over $\sigma \in \{\uparrow, \downarrow\}$). Integrating $\int_0^\beta d\tau\, e^{i\nu_m \tau}$ and using $e^{\beta(E_2 - E_1)} f(E_2)(1 - f(E_1)) - f(E_2)(1 - f(E_1)) = f(E_1) - f(E_2)$ yields
$$\int_0^\beta d\tau\, e^{i\nu_m \tau} \langle A(\tau) A(0) \rangle = 2 \sum_K \sum_{\alpha,\gamma} |A_{K;\alpha\gamma}|^2 \frac{f(E_{K+Q,\gamma}) - f(E_{K,\alpha})}{E_{K,\alpha} - E_{K+Q,\gamma} - i\nu_m}.$$
Symmetrizing $K \leftrightarrow K+Q$ cancels the imaginary part and replaces $(E_1 - E_2 - i\nu_m)^{-1}$ by $(E_1 - E_2)/[(E_1 - E_2)^2 + \nu_m^2]$. Substituting $A_{K;\alpha\gamma} = -\frac{1}{2} u_{K,\alpha}^{(0)} u_{K+Q,\gamma}^{(0)}$ for $P$ gives $|A_{K;\alpha\gamma}|^2 = \frac{1}{4} |u_{K,\alpha}^{(0)}|^2 |u_{K+Q,\gamma}^{(0)}|^2$, yielding the stated formula for $D_m^{(0)}$; substituting $A_{K;\alpha\gamma} = -\frac{1}{2} (u_{K,\alpha}^{(0)} u_{K+Q,\gamma}^{(0)} + \frac{3}{2} \sum_l u_{K,\alpha}^{(l)} u_{K+Q,\gamma}^{(l)})$ yields $D'^{(0)}_m$.

On the other hand, inserting $G_K^{(0)}(i\omega_n) = \sum_\alpha |u_{K,\alpha}^{(0)}|^2 / (i\omega_n - E_{K,\alpha})$ into $B_m$ and evaluating the exact Matsubara sum
$$-\frac{1}{\beta} \sum_{n \in \mathbb{Z}} \frac{1}{(i\omega_n + i\nu_m - \varepsilon_1)(i\omega_n - \varepsilon_2)} = \frac{f(\varepsilon_2) - f(\varepsilon_1)}{\varepsilon_1 - \varepsilon_2 - i\nu_m}$$
and symmetrizing $K \leftrightarrow K+Q$ reproduces the exact same expression as $D_m^{(0)}$, proving $D_m^{(0)} = B_m^{(0)}$ and $R_m^{(0)} \equiv 1$. $\square$

---

## 4. Theorem 3: Exact Atomic / Zero-Hybridization Solution ($V_{Kl} = 0$)

**Theorem 3.** *Set $V_{Kl} = 0$ for all $K, l$ while keeping arbitrary $U, \varepsilon_d, e_{Kl} \in \mathbb{R}$ and $\beta > 0$. Let $x = e^{-\beta \varepsilon_d} > 0$, $y = e^{-\beta U} > 0$, and $Z_{\mathrm{site}} = 1 + 2x + x^2 y$. Then:*

1. *The single-site spin occupation and double occupancy are*
   $$n_\sigma = \frac{x + x^2 y}{Z_{\mathrm{site}}}, \qquad d_{\mathrm{site}} = \langle n_{i\uparrow} n_{i\downarrow} \rangle = \frac{x^2 y}{Z_{\mathrm{site}}},$$
   *and the exact interacting Green function is the $K$-independent Hubbard-I two-pole function*
   $$G_K(z) = \frac{1 - n_\sigma}{z - \varepsilon_d} + \frac{n_\sigma}{z - (\varepsilon_d + U)}.$$

2. *The exact dipole response vanishes at every nonzero Matsubara frequency while its static value is positive:*
   $$D_m = 0 \quad (m \ge 1), \qquad D_0 = \beta \langle P^2 \rangle = \beta \frac{2x(1 + x^2 y) + 4 x^2 y}{Z_{\mathrm{site}}^2} > 0.$$

3. *The exact bubble response is strictly positive for all $U \neq 0$ and obeys the exact rational identity*
   $$B_m = 4 n_\sigma (1 - n_\sigma) \frac{(f(\varepsilon_d) - f(\varepsilon_d + U)) U}{U^2 + \nu_m^2} = \frac{4 U x^2 (1 - y)}{Z_{\mathrm{site}}^2 (U^2 + \nu_m^2)} > 0 \quad (m \ge 1),$$
   *so $R_m \equiv 0$ ($100\%$ vertex correction) for all $m \ge 1$ and $U \neq 0$.*

4. *The exact moved-bath dipole response reduces to the pure bath-to-bath response*
   $$D'_m = \frac{9}{8} \sum_{K \in \mathcal{K}} \sum_{l=1}^L \frac{(f(e_{Kl}) - f(e_{K+Q,l}))(e_{K+Q,l} - e_{Kl})}{(e_{K+Q,l} - e_{Kl})^2 + \nu_m^2} \quad (m \ge 1).$$

**Proof.**
At $V_{Kl} = 0$, $H = \sum_{i=0}^3 (\varepsilon_d (n_{i\uparrow} + n_{i\downarrow}) + U n_{i\uparrow} n_{i\downarrow}) + \sum_{K,l,\sigma} e_{Kl} b^\dagger_{Kl\sigma} b_{Kl\sigma}$ decouples into four identical independent Hubbard sites plus $4L$ independent bath levels.
(1) The single-site spectrum is $0$ (weight $1$), $\varepsilon_d$ (weight $2x$), and $2\varepsilon_d + U$ (weight $x^2 y$), giving $Z_{\mathrm{site}} = 1 + 2x + x^2 y$, $n_\sigma$, $d_{\mathrm{site}}$, and the Lehmann spectral function $A_K(\varepsilon) = (1 - n_\sigma)\delta(\varepsilon - \varepsilon_d) + n_\sigma \delta(\varepsilon - \varepsilon_d - U)$.
(2) $[P, H] = 0$ since $P$ is a linear combination of site occupations $n_{i\sigma}$. Hence $P(\tau) = P$, so $D_m = \langle P^2 \rangle \int_0^\beta e^{i\nu_m \tau} d\tau = 0$ for all $m \ge 1$, while $D_0 = \beta \langle P^2 \rangle = 4\beta (\frac{1}{2})^2 \operatorname{Var}(n_{i\uparrow} + n_{i\downarrow}) = \beta \frac{2x(1+x^2 y) + 4x^2 y}{Z_{\mathrm{site}}^2}$.
(3) In the spectral formula for $B_m$ (Theorem 5 below), same-pole terms have $\varepsilon_1 - \varepsilon_2 = 0$ and vanish for $m \ge 1$; the two cross-pole pairs $(\varepsilon_d, \varepsilon_d + U)$ and $(\varepsilon_d + U, \varepsilon_d)$ summed over 4 momenta $K$ give $B_m = \frac{1}{2} \cdot 4 \cdot 2 n_\sigma (1 - n_\sigma) \frac{(f(\varepsilon_d) - f(\varepsilon_d+U)) U}{U^2 + \nu_m^2}$. Substituting $f(\varepsilon_d) = \frac{x}{1+x}$, $f(\varepsilon_d+U) = \frac{xy}{1+xy}$, $n_\sigma = \frac{x(1+xy)}{Z_{\mathrm{site}}}$, $1 - n_\sigma = \frac{1+x}{Z_{\mathrm{site}}}$ yields the exact cancellation
$$n_\sigma (1 - n_\sigma)(f(\varepsilon_d) - f(\varepsilon_d + U)) = \frac{x(1+xy)(1+x)}{Z_{\mathrm{site}}^2} \cdot \frac{x(1-y)}{(1+x)(1+xy)} = \frac{x^2 (1-y)}{Z_{\mathrm{site}}^2} = n_\sigma^2 - d_{\mathrm{site}}.$$
(4) Since $P$ and $P' - P$ act on decoupled subsystems and $P$ is time-independent, $D'_m = \int_0^\beta d\tau\, e^{i\nu_m \tau} \langle (P' - P)(\tau) (P' - P) \rangle$, which is the free-fermion response of $P' - P = -\frac{3}{4} \sum_{K,l,\sigma} b^\dagger_{K+Q,l,\sigma} b_{Kl\sigma}$; Wick's theorem gives the factor $2 \cdot (-\frac{3}{4})^2 = \frac{9}{8}$. $\square$

**Physical significance for $p = 0.15, T = 200\text{ K}$:** Evaluating Theorem 3 at the `model.json` parameters gives $B_1(V=0) \approx 0.1528\text{ eV}^{-1}$ (from the Mott-gap transition $U = 6.543\text{ eV}$), already over half of the interacting $T=0$ bubble $0.2944\text{ eV}^{-1}$, while $D'_1(V=0) \approx 17.13\text{ eV}^{-1}$ and $D'_2(V=0) \approx 9.13\text{ eV}^{-1}$ — explaining why $D'_1 \approx 16.12\text{ eV}^{-1}$ in the $T=0$ baseline is $\sim 180\times$ larger than $D_1 \approx 0.0897\text{ eV}^{-1}$: over $90\%$ of $D'_m$ originates from low-energy bath-to-bath dipole transitions among the near-Fermi $l=2,3$ levels.

---

## 5. Theorem 4: Exact Non-Perturbative $f$-Sum Rules, High-Frequency Vertex-Correction Identity, and Universal Operator-Norm Bounds

**Theorem 4.** *For EVERY $L \ge 1$, $U \in \mathbb{R}$, $T > 0$, and real parameters $(\varepsilon_d, e_{Kl}, V_{Kl})$ with $(e,V)_{(\pi,0)} = (e,V)_{(0,\pi)}$:*

1. **Interaction-independence of dipole currents:** $[P, H_U] = 0$ and $[P', H_U] = 0$. Hence both dipole currents $J = i[H, P]$ and $J' = i[H, P']$ are purely one-body operators independent of $U$.

2. **Exact $f$-sum rules for $D_m$ and $D'_m$:**
   $$[[P, H], P] = -\frac{1}{4} H_{\mathrm{hyb}}, \qquad M_1(P) \equiv \lim_{\nu \to \infty} \nu^2 D(\nu) = \langle [[P, H], P] \rangle = -\frac{1}{4} \langle H_{\mathrm{hyb}} \rangle,$$
   $$[[P', H], P'] = \frac{9}{8} \sum_{K,l,\sigma} (e_{K+Q,l} - e_{Kl}) b^\dagger_{Kl\sigma} b_{Kl\sigma} + \sum_{K,l,\sigma} \left(\frac{3}{4} V_{K+Q,l} - \frac{13}{16} V_{Kl}\right) \left(d^\dagger_{K\sigma} b_{Kl\sigma} + b^\dagger_{Kl\sigma} d_{K\sigma}\right),$$
   *giving $M_1(P') \equiv \lim_{\nu \to \infty} \nu^2 D'(\nu) = \langle [[P', H], P'] \rangle$.* In addition to the general proof below, `verify_certificate.py` checks this moved-bath double commutator in $16 \times 16$ one-body arithmetic at all four dopings (P06) and on the $64 \times 64$ interacting $(n_\uparrow, n_\downarrow) = (1,1)$ sector of the 8-orbital model (P25).

3. **Exact bubble $f$-sum rule and non-perturbative high-frequency vertex-correction theorem:**
   $$M_1(B) \equiv \lim_{\nu \to \infty} \nu^2 B(\nu) = -\frac{1}{4} \langle H_{\mathrm{hyb}} \rangle + U \left( \frac{\langle N_d \rangle^2}{16} - \sum_{i=0}^3 \langle n_{i\uparrow} n_{i\downarrow} \rangle \right).$$
   *Subtracting $M_1(P)$ yields the exact non-perturbative vertex-correction sum rule*
   $$M_1(B) - M_1(P) = U \sum_{i=0}^3 \Big(\langle n_{i\uparrow} \rangle \langle n_{i\downarrow} \rangle - \langle n_{i\uparrow} n_{i\downarrow} \rangle\Big) = -U \sum_{i=0}^3 \operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow}),$$
   *and therefore the exact high-frequency limit of the vertex ratio is*
   $$R_\infty \equiv \lim_{m \to \infty} R_m = \frac{-\frac{1}{4} \langle H_{\mathrm{hyb}} \rangle}{-\frac{1}{4} \langle H_{\mathrm{hyb}} \rangle - U \sum_{i=0}^3 \operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow})}, \qquad 1 - R_\infty = \frac{-U \sum_{i=0}^3 \operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow})}{-\frac{1}{4} \langle H_{\mathrm{hyb}} \rangle - U \sum_{i=0}^3 \operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow})}.$$
   *In particular, whenever $U > 0$ and on-site double occupancy is suppressed below its uncorrelated value ($\operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow}) < 0$), the vertex correction $1 - R_m$ remains strictly positive even in the infinite-frequency limit $\nu_m \to \infty$.*

4. **Universal operator-norm bounds (independent of $U$ and all eigenstates):**
   - $\|P\|_{\mathrm{op}} = 2$, $\langle P^2 \rangle \le 4$, and $\|P'\|_{\mathrm{op}} = 2 + 3L$ ($= 11$ for $L = 3$).
   - $0 \le M_1(P) \le \frac{1}{2} \sum_{K \in \mathcal{K}} \sqrt{\sum_{l=1}^L V_{Kl}^2}$. For the full 16-orbital $p = 0.15$ model, this certifies $M_1(P) \le \frac{95653}{20000} < 4.783\text{ eV}$.
   - For all $m \ge 1$:
     $$D_m \le \min\!\left(\frac{\langle P^2 \rangle}{\nu_m},\; \beta \langle P^2 \rangle,\; \frac{M_1(P)}{\nu_m^2}\right) \le \frac{4}{\nu_m}, \qquad D'_m \le \frac{(2+3L)^2}{\nu_m}, \qquad B_m \le \min\!\left(\frac{1}{\nu_m},\; \frac{\beta}{2},\; \frac{M_1(B)}{\nu_m^2}\right).$$

**Proof.**
(1) $P$ is a function of $\{n_{i\sigma}\}$ alone, and $P' - P$ acts solely on the bath subspace; both commute with $H_U = U \sum_i n_{i\uparrow} n_{i\downarrow}$.

(2) For any Hermitian operator $A$, expanding the Lehmann representation gives
$$M_1(A) = \lim_{\nu \to \infty} \nu^2 D_A(\nu) = \frac{1}{Z} \sum_{a,b} e^{-\beta E_a} |\langle b | A | a \rangle|^2 \cdot 2(E_b - E_a) = \langle A H A - \tfrac{1}{2}(A^2 H + H A^2) \rangle \cdot 2 = \langle [[A, H], A] \rangle.$$
Since $[P, H_d + H_{\mathrm{bath}} + H_U] = 0$, only $H_{\mathrm{hyb}}$ contributes. Using $[P, d^\dagger_{K\sigma}] = -\frac{1}{2} d^\dagger_{K+Q,\sigma}$ and $[P, b^\dagger_{Kl\sigma}] = 0$ gives
$$[P, H_{\mathrm{hyb}}] = -\frac{1}{2} \sum_{K,l,\sigma} V_{Kl} (d^\dagger_{K+Q,\sigma} b_{Kl\sigma} - b^\dagger_{Kl\sigma} d_{K+Q,\sigma}), \qquad [[P, H_{\mathrm{hyb}}], P] = -\frac{1}{4} H_{\mathrm{hyb}}.$$
For $P' = P + \alpha P_b$ ($\alpha = 3/2$), $[P', H_{\mathrm{bath}}] = -\frac{\alpha}{2} \sum_{K,l,\sigma} (e_{Kl} - e_{K+Q,l}) b^\dagger_{K+Q,l,\sigma} b_{Kl\sigma}$, whose commutator with $P'$ gives $\frac{\alpha^2}{2} \sum_{K,l,\sigma} (e_{K+Q,l} - e_{Kl}) b^\dagger_{Kl\sigma} b_{Kl\sigma}$ (coefficient $\frac{9}{8}$ at $\alpha = 3/2$). For $H_{\mathrm{hyb}}$, $[P', d^\dagger_K b_{Kl}] = -\frac{1}{2} d^\dagger_{K+Q} b_{Kl} + \frac{\alpha}{2} d^\dagger_K b_{K+Q,l}$, and commuting with $P'$ again gives
$$[[P', d^\dagger_K b_{Kl}], P'] = -\frac{1 + \alpha^2}{4} d^\dagger_K b_{Kl} + \frac{\alpha}{2} d^\dagger_{K+Q} b_{K+Q,l}.$$
Relabeling $K \leftrightarrow K+Q$ on the second term and adding the Hermitian conjugate yields coefficient $\frac{\alpha}{2} V_{K+Q,l} - \frac{1+\alpha^2}{4} V_{Kl} = \frac{3}{4} V_{K+Q,l} - \frac{13}{16} V_{Kl}$ at $\alpha = 3/2$.

(3) From the exact spectral representation of $B_m$ (proved in Theorem 5),
$$M_1(B) = \lim_{\nu \to \infty} \nu^2 B(\nu) = \frac{1}{2} \sum_{K \in \mathcal{K}} \iint_{\mathbb{R}^2} A_K(\varepsilon_1) A_{K+Q}(\varepsilon_2) \bigl(f(\varepsilon_2) - f(\varepsilon_1)\bigr)(\varepsilon_1 - \varepsilon_2)\, d\varepsilon_1 d\varepsilon_2,$$
where $A_K(\varepsilon) \ge 0$ is the single-particle spectral function of $G_K$. Its exact moments are:
- $\int A_K(\varepsilon)\, d\varepsilon = \langle \{d_{K\sigma}, d^\dagger_{K\sigma}\} \rangle = 1$,
- $\mu_1(K) \equiv \int \varepsilon A_K(\varepsilon)\, d\varepsilon = \langle \{[d_{K\sigma}, H], d^\dagger_{K\sigma}\} \rangle = \varepsilon_d + \frac{U}{4} \langle N_{d,\bar{\sigma}} \rangle = \varepsilon_d + \frac{U}{8} \langle N_d \rangle$ (independent of $K$ by site uniformity and spin symmetry, since $[d_{K\sigma}, H_U] = \frac{U}{2} \sum_i e^{-i K \cdot r_i} d_{i\sigma} n_{i\bar{\sigma}}$),
- $n_K \equiv \int f(\varepsilon) A_K(\varepsilon)\, d\varepsilon = \langle d^\dagger_{K\sigma} d_{K\sigma} \rangle$, so $\sum_K n_K = \frac{1}{2} \langle N_d \rangle$,
- $E_1^<(K) \equiv \int \varepsilon f(\varepsilon) A_K(\varepsilon)\, d\varepsilon = \langle d^\dagger_{K\sigma} [d_{K\sigma}, H] \rangle$, so summing over $K$ (for fixed spin $\sigma$) gives
  $$\sum_K E_1^<(K) = \varepsilon_d \frac{\langle N_d \rangle}{2} + \frac{1}{4} \langle H_{\mathrm{hyb}} \rangle + U \sum_{i=0}^3 \langle n_{i\uparrow} n_{i\downarrow} \rangle,$$
  using $\sum_K \langle d^\dagger_{K\sigma} V_{Kl} b_{Kl\sigma} \rangle = \frac{1}{4} \langle H_{\mathrm{hyb}} \rangle$ by real symmetry and spin symmetry.
Expanding $(f(\varepsilon_2) - f(\varepsilon_1))(\varepsilon_1 - \varepsilon_2) = \varepsilon_1 f(\varepsilon_2) + \varepsilon_2 f(\varepsilon_1) - \varepsilon_1 f(\varepsilon_1) - \varepsilon_2 f(\varepsilon_2)$ and summing over $K$ gives
$$M_1(B) = \sum_K \mu_1 n_K - \sum_K E_1^<(K) = \left(\varepsilon_d + \frac{U}{8} \langle N_d \rangle\right)\frac{\langle N_d \rangle}{2} - \left(\varepsilon_d \frac{\langle N_d \rangle}{2} + \frac{1}{4} \langle H_{\mathrm{hyb}} \rangle + U \sum_{i=0}^3 \langle n_{i\uparrow} n_{i\downarrow} \rangle\right)$$
$$= -\frac{1}{4} \langle H_{\mathrm{hyb}} \rangle + U \left(\frac{\langle N_d \rangle^2}{16} - \sum_{i=0}^3 \langle n_{i\uparrow} n_{i\downarrow} \rangle\right).$$
By $D_4$ and spin symmetry, $\langle n_{i\uparrow} \rangle = \langle n_{i\downarrow} \rangle = \frac{1}{8} \langle N_d \rangle$ for all $i = 0,1,2,3$, so $\sum_{i=0}^3 \langle n_{i\uparrow} \rangle \langle n_{i\downarrow} \rangle = \frac{\langle N_d \rangle^2}{16}$, proving $M_1(B) - M_1(P) = -U \sum_i \operatorname{Cov}(n_{i\uparrow}, n_{i\downarrow})$.

(4) For $P$, 4 spin-orbitals have $x_i = +\frac{1}{2}$ and 4 have $x_i = -\frac{1}{2}$, so $\|P\|_{\mathrm{op}} = 4 \cdot \frac{1}{2} = 2$. Each bath shell $l$ contributes 4 spin-orbitals of weight $+\frac{3}{4}$ and 4 of weight $-\frac{3}{4}$, so $\|P'\|_{\mathrm{op}} = 2 + 3L$. For $H_{\mathrm{hyb}}$, define the normalized single-fermion bath mode $\tilde{b}_{K\sigma} = \tilde{V}_K^{-1} \sum_{l=1}^L V_{Kl} b_{Kl\sigma}$ where $\tilde{V}_K = \sqrt{\sum_{l=1}^L V_{Kl}^2}$; then $H_{\mathrm{hyb}} = \sum_{K,\sigma} \tilde{V}_K (d^\dagger_{K\sigma} \tilde{b}_{K\sigma} + \tilde{b}^\dagger_{K\sigma} d_{K\sigma})$. Each $(K,\sigma)$ term has eigenvalues $\{-\tilde{V}_K, 0, 0, +\tilde{V}_K\}$, so $\|H_{\mathrm{hyb}}\|_{\mathrm{op}} = 2 \sum_K \tilde{V}_K$ and $M_1(P) = -\frac{1}{4} \langle H_{\mathrm{hyb}} \rangle \le \frac{1}{2} \sum_K \tilde{V}_K$. Finally, pairing $(a,b)$ and $(b,a)$ in $D_A(\nu_m)$ and applying $\frac{2\omega}{\omega^2 + \nu_m^2} \le \frac{1}{\nu_m}$, $\tanh(\beta \omega / 2) \le \min(1, \beta \omega / 2)$, and $(\omega^2 + \nu_m^2)^{-1} \le \nu_m^{-2}$ gives $D_A(\nu_m) \le \min(\langle A^2 \rangle / \nu_m, \beta \langle A^2 \rangle, M_1(A) / \nu_m^2)$. For $B_m$, $|f(\varepsilon_2) - f(\varepsilon_1)| \le \min(1, \frac{\beta}{4} |\varepsilon_1 - \varepsilon_2|)$ and $\int A_K = 1$ yield $B_m \le \min(1/\nu_m, \beta/2, M_1(B)/\nu_m^2)$. $\square$

---

## 6. Theorem 5: Exact Stieltjes-Measure Structure and Sharp Static Lower Bounds

**Theorem 5.** *For every $L \ge 1$, $U \in \mathbb{R}$, and $T > 0$, each of the three functions $F(s) \in \{D(\sqrt{s}), D'(\sqrt{s}), B(\sqrt{s})\}$ ($s = \nu^2 > 0$) is a Stieltjes transform of a finite nonnegative Borel measure $d\rho_F$ on $(0, \infty)$:*
$$F(s) = \int_0^\infty \frac{d\rho_F(u)}{u + s}, \qquad \int_0^\infty d\rho_F(u) = M_1(F) < \infty.$$
*Whenever $d\rho_F$ is nonzero, $F$ is completely monotone on $(0, \infty)$, and both $s \mapsto 1/F(s)$ and $s \mapsto s F(s)$ are concave on $(0, \infty)$. Consequently, for $F_m = F(\nu_m^2)$ ($m = 0, 1, 2, 3$ with $\nu_m = m \nu_1$):*
1. $F_0 \ge F_1 > F_2 > F_3 > 0$,
2. $F_2 > \frac{1}{4} F_1$ and $F_3 > \frac{4}{9} F_2 > \frac{1}{9} F_1$,
3. $\displaystyle \frac{5}{32} F_1 + \frac{27}{32} F_3 \le F_2 \le \frac{8 F_1 F_3}{5 F_3 + 3 F_1}$,
4. $\displaystyle F_0 \ge \frac{3 F_1 F_2}{4 F_2 - F_1}$ *(sharp with equality on every single-pole spectrum $F(s) = w/(u+s)$).*

**Proof.**
For $D_A(\nu)$ ($A = P$ or $P'$), symmetrizing pairs $(a,b)$ with $E_b > E_a$ gives
$$D_A(\sqrt{s}) = \frac{2}{Z} \sum_{E_b > E_a} (e^{-\beta E_a} - e^{-\beta E_b}) |\langle b | A | a \rangle|^2 \frac{E_b - E_a}{(E_b - E_a)^2 + s},$$
where every weight $2(e^{-\beta E_a} - e^{-\beta E_b}) |\langle b | A | a \rangle|^2 (E_b - E_a) / Z \ge 0$. For $B(\nu)$, substituting the Lehmann representation $G_K(i\omega_n) = \int A_K(\varepsilon) (i\omega_n - \varepsilon)^{-1} d\varepsilon$ with $A_K(\varepsilon) \ge 0$, evaluating the Matsubara sum, and symmetrizing $K \leftrightarrow K+Q$ gives
$$B(\sqrt{s}) = \frac{1}{2} \sum_{K \in \mathcal{K}} \iint_{\mathbb{R}^2} A_K(\varepsilon_1) A_{K+Q}(\varepsilon_2) \frac{(f(\varepsilon_2) - f(\varepsilon_1))(\varepsilon_1 - \varepsilon_2)}{(\varepsilon_1 - \varepsilon_2)^2 + s}\, d\varepsilon_1 d\varepsilon_2,$$
whose numerator is nonnegative pointwise since $f$ is strictly decreasing. Thus all three are Stieltjes functions with total mass $M_1(F)$.

Differentiating under the integral gives $F'(s) = -\int (u+s)^{-2} d\rho_F < 0$ and $F''(s) = 2 \int (u+s)^{-3} d\rho_F > 0$. By Cauchy-Schwarz,
$$(F'(s))^2 = \left(\int (u+s)^{-1/2} (u+s)^{-3/2} d\rho_F\right)^2 \le \left(\int (u+s)^{-1} d\rho_F\right) \left(\int (u+s)^{-3} d\rho_F\right) = \frac{1}{2} F(s) F''(s),$$
hence $(1/F)'' = (2(F')^2 - F F'') / F^3 \le 0$, proving concavity of $1/F(s)$. Likewise,
$$(s F(s))'' = 2 F'(s) + s F''(s) = -2 \int_0^\infty \frac{u}{(u+s)^3} d\rho_F(u) \le 0,$$
proving concavity of $s F(s)$, while $(s F(s))' = \int_0^\infty u (u+s)^{-2} d\rho_F(u) > 0$ gives strict monotonicity of $s F(s)$ (hence $4 F_2 > F_1$ and $9 F_3 > 4 F_2$).

Evaluating the concavity of $1/F(s)$ and $s F(s)$ at $s_2 = 4\nu_1^2 = \frac{5}{8} s_1 + \frac{3}{8} s_3$ (with $s_1 = \nu_1^2, s_3 = 9\nu_1^2$) gives
$$\frac{1}{F_2} \ge \frac{5}{8} \frac{1}{F_1} + \frac{3}{8} \frac{1}{F_3} \iff F_2 \le \frac{8 F_1 F_3}{5 F_3 + 3 F_1}, \qquad 4 F_2 \ge \frac{5}{8} F_1 + \frac{3}{8} (9 F_3) \iff F_2 \ge \frac{5}{32} F_1 + \frac{27}{32} F_3.$$
Finally, since $F(0^+) \le F_0$ (with equality unless $E_a = E_b$ contributes a static zero-frequency weight), concavity of $1/F(s)$ at $s_1 = \frac{3}{4} \cdot 0 + \frac{1}{4} s_2$ gives $\frac{1}{F_1} \ge \frac{3}{4} \frac{1}{F(0^+)} + \frac{1}{4} \frac{1}{F_2} \ge \frac{3}{4 F_0} + \frac{1}{4 F_2}$, rearranging to $F_0 \ge \frac{3 F_1 F_2}{4 F_2 - F_1}$. Equality holds whenever $d\rho_F$ is a single Dirac mass at $u > 0$ with no $E_a = E_b$ zero-frequency contribution. $\square$

**Withdrawn numerical static lower bounds on existing baselines.** The six numerical static lower bounds previously reported here are withdrawn as results. They were obtained by applying the Theorem 5 inequality to the published 16-orbital $T = 0$ baselines (`zero_0.15.txt` and `zero_0.26.txt` at $\nu_m(200\text{ K})$). The arithmetic is exact for those printed decimal inputs, but the inputs are floating-point Lanczos values without certified error enclosures; the problem statement ([Issue #10755](https://github.com/OpenRSI-Foundation/physics-commons/issues/10755)) reports ground-vector residuals of $10^{-4}\text{ eV}$ and $3 \times 10^{-5}\text{ eV}$ and estimates that $D'_m$ is reliable to about $10^{-3}$ relative. The same problem statement already lists the ground-state values at the smaller frequency $\nu_1(100\text{ K}) = \nu_1(200\text{ K})/2$. By monotonicity, $F_0 \ge F(\nu_1(100\text{ K}))$, these give a strictly larger lower bound in all six cases. All values below are in $\text{eV}^{-1}$ and are conditional on taking the respective printed inputs at face value:

| $p$ | Response | Withdrawn extrapolation $3F_1F_2/(4F_2-F_1)$ from $\nu_m(200\text{ K})$ | Better bound $F_0 \ge F(\nu_1(100\text{ K}))$ from the problem statement |
|---|---|---|---|
| 0.15 | $D_0$ | $> 0.09047$ | $0.09116$ |
| 0.15 | $B_0$ | $> 0.30223$ | $0.30755$ |
| 0.15 | $D'_0$ | $> 23.54$ | $23.91100$ |
| 0.26 | $D_0$ | $> 0.11048$ | $0.11177$ |
| 0.26 | $B_0$ | $> 0.35454$ | $0.37652$ |
| 0.26 | $D'_0$ | $> 12.69$ | $14.86208$ |

The general Stieltjes inequalities of Theorem 5 are retained; their application to these numerical triples is only a consistency check.

---

## 7. Theorem 6: Grand-Canonical Sector Decomposition, Bubble Non-Linearity Obstruction, and Exact Conditional Reduction Theorem

Let $Z = \sum_{N=0}^{4(L+1)\cdot 2} Z_N$ be the electron-number partition function decomposition, with sector weights $w_N = Z_N / Z$. Let $\mathcal{S} \subset \{0, \dots, 8(L+1)\}$ be any subset of retained electron-number sectors (e.g. $\mathcal{S} = \{17, 18, 19, 20, 21\}$), and let $\eta = \sum_{N \notin \mathcal{S}} w_N \in [0, 1)$ be the omitted Boltzmann weight.

**Theorem 6 (Exact Conditional Reduction Theorem).**

1. **Linearity of $D_m, D'_m$ vs quadratic non-linearity of $B_m$:** Because $P$ and $P'$ conserve $N$, $D_m = \sum_N w_N D_m^{(N)}$ and $D'_m = \sum_N w_N D'^{(N)}_m$ are exact convex combinations of canonical sector averages. By contrast, writing the grand-canonical spectral function as $A_K = \sum_N w_N A_K^{(N)}$ (where $A_K^{(N)}$ is the normalized spectral contribution weighted by states in sector $N$), $B_m$ is a **bilinear** functional $\mathcal{B}_m[A, A]$:
   $$B_m = \sum_{N, N'} w_N w_{N'} \mathcal{B}_m\bigl[A^{(N)}, A^{(N')}\bigr] \neq \sum_N w_N \mathcal{B}_m\bigl[A^{(N)}, A^{(N)}\bigr]$$
   in general (with strict inequality already on a 2-sector counterexample where $\mathcal{B}_m[A^{(N)}, A^{(N)}] = 0$ for each $N$ while $B_m > 0$).

2. **Exact tail-truncation error bounds:** Let $D_m^{\mathcal{S}}, D'^{\mathcal{S}}_m, B_m^{\mathcal{S}}$ denote the responses computed by renormalizing the retained sectors $\mathcal{S}$ to total weight $1$ (with $A_K^{\mathcal{S}} = (1 - \eta)^{-1} \sum_{N \in \mathcal{S}} w_N A_K^{(N)}$). Then unconditionally, for every $m \ge 1$:
   $$|D_m - D_m^{\mathcal{S}}| \le \frac{4 \eta}{\nu_m}, \qquad |D'_m - D'^{\mathcal{S}}_m| \le \frac{(2+3L)^2 \eta}{\nu_m}, \qquad |B_m - B_m^{\mathcal{S}}| \le \frac{(2\eta - \eta^2)}{\nu_m} < \frac{2\eta}{\nu_m}.$$

3. **Exact Conditional Reduction for the 16-orbital 200 K target:** Suppose a symmetry-adapted finite-temperature solver (exploiting the $D_4 \times SU(2)$ reduction of Theorem 1) computes certified enclosures $[D_m^{\mathcal{S}} \pm \delta D_m]$, $[B_m^{\mathcal{S}} \pm \delta B_m]$, $[D'^{\mathcal{S}}_m \pm \delta D'_m]$ on a retained sector set $\mathcal{S}$ together with an upper bound $\eta \le \bar{\eta}$ on the omitted Boltzmann weight $Z_{\mathcal{S}^c}/Z$. Then the full grand-canonical quantities lie in
   $$D_m \in D_m^{\mathcal{S}} \pm \left(\delta D_m + \frac{4\bar{\eta}}{\nu_m}\right), \qquad B_m \in B_m^{\mathcal{S}} \pm \left(\delta B_m + \frac{2\bar{\eta}}{\nu_m}\right), \qquad D'_m \in D'^{\mathcal{S}}_m \pm \left(\delta D'_m + \frac{121\bar{\eta}}{\nu_m}\right),$$
   and $R_m = D_m / B_m$ inherits the exact interval ratio enclosure $[D_m^- / B_m^+, D_m^+ / B_m^-]$. In particular, if the resulting half-width satisfies $\varepsilon_{R_1} \le 0.01$ and the midpoint $\widehat{R}_1$ satisfies $|\widehat{R}_1 - 0.305| > 0.03 + \varepsilon_{R_1}$ (resp. $< 0.03 - \varepsilon_{R_1}$), the PC-91201 decision question ($|R_1(200\text{ K}) - 0.305| \gtrless 0.03$) is resolved, provided those enclosures and the bound on the omitted weight hold.

   Furthermore, consider $\mathcal{S} = \{16, \dots, 22\}$ at $p = 0.15$, $T = 200\text{ K}$. **Assuming** that its omitted weight satisfies $\eta \le 10^{-4}$, with $\bar{\eta} = 10^{-4}$, the universal tail error on $B_1$ is less than $2\bar{\eta}/\nu_1 < 0.001847\text{ eV}^{-1}$, under $0.7\%$ of the ground-state baseline $B_1 \approx 0.29437\text{ eV}^{-1}$. This package does **not** prove $\eta \le 10^{-4}$ for these sectors. The cited PC-90832 solution ([#7674](https://github.com/OpenRSI-Foundation/physics-commons/issues/7674)) reports a numerical estimate that $\{17..21\}$ carries $99.83\%$ of $Z$, not a certified bound of $10^{-4}$ on the omitted weight. Under the same assumption, the universal tail error on $D_1$ is $4\bar{\eta}/\nu_1 \in (0.003693, 0.003694)\text{ eV}^{-1}$, which is about $4.12\%$ of the ground-state value $D_1 = 0.08974\text{ eV}^{-1}$ (target $1\%$). Inserting the $p = 0.15$ ground-state values $(D_1, B_1) = (0.08974, 0.29437)$ as illustrative retained-sector values, even with zero solver error, gives an $R_1$ interval contained in $(0.29048, 0.31941)$, of width greater than $0.0289$ and half-width greater than $0.014$ (target $0.01$). At the $p = 0.26$ ground-state baseline, the same $D_1$ bound is about $3.37\%$ of $D_1$ and the $R_1$ interval width is again greater than $0.02$. Thus this assumption does not by itself establish the target accuracy for $D_1$ or $R_1$; a smaller certified omitted weight, or a tighter error estimate, is needed.

**Proof.**
(1) Since $P$ commutes with $N$, $D_m = \sum_N w_N D_m^{(N)}$ directly. For $B_m$, writing $A_K = (1 - \eta) A_K^{\mathcal{S}} + \eta A_K^{\mathcal{S}^c}$ where both $A_K^{\mathcal{S}}$ and $A_K^{\mathcal{S}^c}$ are nonnegative probability measures on $\mathbb{R}$, the spectral formula of Theorem 5 expresses $B_m$ as a bilinear form $\mathcal{B}_m[A, A]$ satisfying $0 \le \mathcal{B}_m[X, Y] \le 1/\nu_m$ for every pair of probability measures $X, Y$.
(2) For $D_m = (1 - \eta) D_m^{\mathcal{S}} + \eta D_m^{\mathcal{S}^c}$ with $D_m^{\mathcal{S}}, D_m^{\mathcal{S}^c} \in [0, 4/\nu_m]$ (by Theorem 4(4)), $|D_m - D_m^{\mathcal{S}}| = \eta |D_m^{\mathcal{S}^c} - D_m^{\mathcal{S}}| \le 4\eta / \nu_m$; the identical argument with $\|P'\|_{\mathrm{op}}^2 = (2+3L)^2$ gives $|D'_m - D'^{\mathcal{S}}_m| \le (2+3L)^2 \eta / \nu_m$. For $B_m$,
$$B_m - B_m^{\mathcal{S}} = -\eta(2 - \eta) \mathcal{B}_m[A^{\mathcal{S}}, A^{\mathcal{S}}] + \eta(1 - \eta)\bigl(\mathcal{B}_m[A^{\mathcal{S}}, A^{\mathcal{S}^c}] + \mathcal{B}_m[A^{\mathcal{S}^c}, A^{\mathcal{S}}]\bigr) + \eta^2 \mathcal{B}_m[A^{\mathcal{S}^c}, A^{\mathcal{S}^c}].$$
Because every term $\mathcal{B}_m[\cdot, \cdot] \in [0, 1/\nu_m]$, the difference lies in $[-\eta(2 - \eta)/\nu_m, +\eta(2 - \eta)/\nu_m]$, proving $|B_m - B_m^{\mathcal{S}}| \le (2\eta - \eta^2)/\nu_m < 2\eta/\nu_m$.
(3) Immediate from (2) and interval arithmetic. $\square$
