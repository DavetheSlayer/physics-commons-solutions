# Global Strict Two-Sided Unimodality of the Equal-Rate Flashing Sawtooth Ratchet in the Weak-Potential Regime

**Problem:** PC-91246 (Physics Commons Issue #11147: *Does the equal-rate flashing sawtooth ratchet always have a single transport peak?*)
**Result type:** Partial progress (global strict two-sided monotonicity on all of $(0, \infty)$ for small $H$ at fixed $a$, ruling out all secondary local peaks there; use of the known closed-form weak-potential current of Rozenbaum et al. (2016, 2023); optimal-rate scaling $f_* \sim 15/(4a)$ as $a \downarrow 0$; strict log-concavity of the deep-well limit $J_\infty$).

---

## 1. Setup and Main Theorems

Let $0 < a < 1/2$, $b = 1 - a$, and $H > 0$. Let $V_1$ be the 1-periodic unit-height sawtooth potential
$$
V_1(x) =
\begin{cases}
x/a, & 0 \le x \le a, \\
(1 - x)/b, & a \le x \le 1,
\end{cases}
$$
and set $V(x) = H V_1(x)$. With independent equal-rate Markov switching $\sigma_t \in \{0, 1\}$ at rate $f > 0$, the overdamped Langevin equation $dX_t = -\sigma_t V'(X_t)\,dt + \sqrt{2}\,dW_t$ admits a unique periodic stationary density pair $(u, v)$ conditional on ON/OFF (each integrating to $1$ over $\mathbb{T} = \mathbb{R}/\mathbb{Z}$) satisfying the forward system (Eq. (2) of Zhang and Cui, *flashing-ratchet-resonance*, commit `b745916`):
$$
u' + V' u = -j - v', \qquad v'' = f(v - u), \qquad j = 2 J(f; a, H) = -\int_0^1 V'(x) u(x)\,dx,
\tag{1.1}
$$
where $u, v, v'$ are continuous on $\mathbb{T}$ and $u' + V'u$ is continuous across the corners $x = 0, a$.

The open problem PC-91246 asks whether for every $(a, H) \in (0, 1/2) \times (0, \infty)$ there exists $f_* > 0$ such that $J(f; a, H)$ is strictly increasing on $(0, f_*]$ and strictly decreasing on $[f_*, \infty)$. Prior work by Zhang and Cui proved the endpoint asymptotics $J(f) = c_s f + O(f^2)$ ($f \downarrow 0$) and $J(f) = c_\infty / f + O(f^{-3/2})$ ($f \to \infty$), as well as eventual uniqueness of the global maximizer as $H \to \infty$ (at fixed $a$, and in the joint limit $a \downarrow 0$ with $Ha^2$ in a compact positive interval), while explicitly noting that neither limit rules out smaller secondary local peaks.

Rozenbaum et al. (2016), Eqs. (21)–(22), derived the high-temperature (weak-potential) current of the equal-rate on–off flashing sawtooth ratchet. Rozenbaum et al. (2023), Eqs. (12)–(13), restate this formula and attribute it to the 2016 paper. Both the closed form of $J_3$ and its low-frequency slope used below are known from these papers.

Rozenbaum et al. (2016) already plotted the frequency dependence of this current (Fig. 2) and analyzed its extremely asymmetric limits; Rozenbaum et al. (2023) plot it again in Fig. 4. Starting from this known current, the present package proves strict unimodality of $J_3(f; a)$ for every $a \in (0, 1/2)$ (Theorem 2), gives the asymptotic location $f_*(a) = 15/(4a) + O(a^{-1/2})$ of its peak and the deficit of the peak value as $a \downarrow 0$ (Theorem 3), and extends strict two-sided unimodality to the exact current for each fixed $a$ and sufficiently small $H > 0$ (Theorem 4), using the global-in-$f$ Neumann series of Theorem 1. Theorem 5 gives a separate log-concavity statement for the deep-well limit. The near-symmetric limit in Theorem 3 is a direct consequence of the known formula. No novelty is claimed for the closed form (1.2), the Fourier representation (1.3), or the leading endpoint coefficients.

The five theorems are as follows:

- **Theorem 1 (Odd-in-$H$ symmetry, global-in-$f$ Neumann series, and known closed-form & Fourier representations of $J_3$).** For every $a \in (0, 1/2)$ and $f > 0$, $J(f; a, H)$ extends to an odd real-analytic function of $H$ on $|H| < 2\pi a$ whose $L^2(\mathbb{T})$ Neumann series
  $$
  J(f; a, H) = \sum_{m=1}^{\infty} H^{2m+1} J_{2m+1}(f; a)
  $$
  converges absolutely and uniformly for all $f \in (0, \infty)$. With $s = \sqrt{f/2} > 0$, $x = as$, $y = bs$,
  $$
  h(z) = z\coth z, \qquad \psi_1(z) = \frac{\coth z - 1/z}{z}, \qquad \psi_2(z) = \frac{\coth z}{z} - \frac{1}{\sinh^2 z} = 2\psi_1(z) + z\psi_1'(z),
  $$
  $D(s) = b h(x) + a h(y)$, $\Delta_1(s) = \psi_1(x) - \psi_1(y)$, and $\Delta_2(s) = \psi_2(x) - \psi_2(y) = 2\Delta_1(s) + s\Delta_1'(s)$, the leading weak-potential current has the known closed form (equivalent to Rozenbaum et al. (2016), Eqs. (21)–(22); Rozenbaum et al. (2023), Eqs. (12)–(13), as shown in Section 2.4)
  $$
  J_3(2s^2; a) = P_1(s) + P_2(s), \qquad P_1(s) = \frac{\Delta_1(s)}{16 D(s)}, \qquad P_2(s) = \frac{\Delta_2(s)}{64 D(s)^2},
  \tag{1.2}
  $$
  and the equivalent Fourier triple-sum identity (with $w_k = 4\pi^2 k^2$; a general Fourier representation is Eq. (4) of Rozenbaum et al. (2016))
  $$
  J_3(f; a) = \frac{1}{6\pi^3 a^3 b^3} \sum_{\substack{m+n+p=0 \\ m,n,p \ne 0}} \frac{\sin(\pi m a)\sin(\pi n a)\sin(\pi p a)}{m n p} \cdot \frac{f\big(3f + \tfrac{1}{2}(w_m + w_n + w_p)\big)}{(2f + w_m)(2f + w_n)(2f + w_p)}.
  \tag{1.3}
  $$
  Its endpoint asymptotics are $J_3(f; a) = \frac{b-a}{720} f + O(f^2)$ as $f \downarrow 0$ (known: Rozenbaum et al. (2016), Eqs. (21) and (24); Rozenbaum et al. (2023), the unnumbered low-frequency limit following Eq. (14)) and $J_3(f; a) = \frac{b-a}{16 a^2 b^2 f} + O(f^{-3/2})$ as $f \to \infty$ (leading term from Rozenbaum et al. (2016), Eqs. (21) and (28)), matching the $O(H^3)$ terms of $c_s$ and $c_\infty$.

- **Theorem 2 (Strict unimodality of $J_3(f; a)$ for every $a \in (0, 1/2)$).** For every $a \in (0, 1/2)$, $J_3(f; a) > 0$ for all $f > 0$ and there exists a unique $f_*(a) > 0$ such that $J_3'(f; a) > 0$ on $(0, f_*(a))$, $J_3'(f; a) < 0$ on $(f_*(a), \infty)$, and $J_3''(f_*(a); a) < 0$.

- **Theorem 3 (Weak-potential peak scaling as $a \downarrow 0$ and near-symmetric limit $a \uparrow 1/2$).** As $a \downarrow 0$, the unique peak of $J_3(f; a)$ satisfies
  $$
  f_*(a) = \frac{15}{4a} + O(a^{-1/2}), \qquad J_3(f_*(a); a) = \frac{1}{32} - \sqrt{\frac{5}{384}\,a} + O(a),
  \tag{1.4}
  $$
  giving a $1/a$ weak-potential optimal-rate scaling distinct from the deep-well $4/a^2$ scaling. The leading peak value $1/32$ agrees with the previously known high-frequency current of the extremely asymmetric potential (Rozenbaum et al. (2016), Eq. (27) and the following sentence; Rozenbaum et al. (2023), Eq. (14) and the discussion following it). As $a = \frac{1}{2} - \varepsilon \uparrow \frac{1}{2}$, for every fixed $z > 0$,
  $$
  \lim_{\varepsilon \downarrow 0} \frac{J_3(8z^2; \frac{1}{2} - \varepsilon)}{\varepsilon} = \frac{g_1(z)}{4 h(z)} + \frac{g_2(z)}{16 h(z)^2},
  $$
  where $g_j(z) = -z\psi_j'(z)$.

- **Theorem 4 (Global strict two-sided unimodality of the exact current $J(f; a, H)$ for small $H$).** For every fixed $a \in (0, 1/2)$, there exists $H_0(a) > 0$ such that for every $0 < H < H_0(a)$, the exact steady current $J(f; a, H)$ has a unique critical point $f_*(a, H) > 0$ on $(0, \infty)$, with $J'(f; a, H) > 0$ on $(0, f_*(a, H))$, $J'(f; a, H) < 0$ on $(f_*(a, H), \infty)$, and $J''(f_*(a, H); a, H) < 0$. In particular, no secondary local peaks exist anywhere on $(0, \infty)$.

- **Theorem 5 (Strict log-concavity of the deep-well limit $J_\infty$).** For every $a \in (0, 1/2)$, the deep-well limiting current $J_\infty(f; a) = \frac{f}{4}\frac{\sinh((1/2-a)\sqrt{f})}{\sinh(\sqrt{f}/2)}$ is strictly log-concave in $\log f$ on $(0, \infty)$.

---

## 2. Proof of Theorem 1: Odd Symmetry, Global Neumann Series, and Exact Formulas for $J_3$

### 2.1 Oddness in $H$ and global-in-$f$ Neumann series

Observe that on $\mathbb{T} = \mathbb{R}/\mathbb{Z}$, $V_1(a - x) = 1 - V_1(x)$, so $-V(x) = H V_1(a - x) - H$. Since shifting the potential by a constant $-H$ does not alter $V'$, replacing $H \mapsto -H$ is equivalent to the spatial reflection $x \mapsto a - x$, which negates the stationary current:
$$
J(f; a, -H) = -J(f; a, H).
$$

Write $u = 1 + w$ with $\int_0^1 w\,dx = 0$. In Fourier modes $k \in \mathbb{Z} \setminus \{0\}$ with $\omega_k = 2\pi k$, the OFF equation $v'' = f(v - u)$ gives
$$
\widehat{v}_k = \frac{f}{f + \omega_k^2} \widehat{u}_k, \qquad \widehat{(u' + v')}_k = i\omega_k R_k(f) \widehat{w}_k, \qquad R_k(f) := \frac{2f + \omega_k^2}{f + \omega_k^2} = 1 + \frac{f}{f + \omega_k^2}.
$$
Let $T_f : L^2(\mathbb{T}) \to L^2_0(\mathbb{T})$ be the Fourier multiplier with $\widehat{T_f}(0) = 0$ and $\widehat{T_f}(k) = (i\omega_k R_k(f))^{-1}$ for $k \ne 0$, and define $\mathcal{B}_f(g) := T_f(V_1' g)$. Projecting $u' + v' = -H V_1'(1+w) - j$ onto mean-zero modes gives
$$
w = -H \mathcal{B}_f(1 + w), \qquad j = -H \langle V_1', w \rangle_{L^2(\mathbb{T})}.
\tag{2.1}
$$

For every $f \in \mathbb{C}$ with $\operatorname{Re} f \ge 0$ and every $k \ne 0$, we have $\operatorname{Re}\big(f/(f + \omega_k^2)\big) = (|f|^2 + \omega_k^2 \operatorname{Re} f)/|f + \omega_k^2|^2 \ge 0$, so $|R_k(f)| \ge \operatorname{Re} R_k(f) \ge 1$. Since $|\omega_k| \ge 2\pi$ and $\|V_1'\|_{L^\infty} = \max(1/a, 1/b) = 1/a$,
$$
\|\mathcal{B}_f\|_{L^2 \to L^2} \le \frac{1}{2\pi a} \qquad \text{for all } \operatorname{Re} f \ge 0.
\tag{2.2}
$$
Moreover, on the disk $|f| \le \pi^2$, since $\omega_k^2 \ge 4\pi^2$ for all $k \ne 0$,
$$
\left|\frac{1}{R_k(f)}\right| = \left|\frac{f + \omega_k^2}{2f + \omega_k^2}\right| \le \frac{\omega_k^2 + \pi^2}{\omega_k^2 - 2\pi^2} \le \frac{5}{2} \implies \|\mathcal{B}_f\|_{L^2 \to L^2} \le \frac{5}{4\pi a}.
\tag{2.3}
$$
Hence the Neumann series $w = \sum_{n=1}^{\infty} (-H)^n \mathcal{B}_f^n(1)$ converges in $L^2(\mathbb{T})$ uniformly on $\{\operatorname{Re} f \ge 0\} \times \{|H| \le r\}$ for any $r < 2\pi a$, and uniformly on $\{|f| \le \pi^2\} \times \{|H| \le r\}$ for any $r < \frac{4\pi a}{5}$. By oddness in $H$, all even powers vanish and
$$
J(f; a, H) = \frac{1}{2} \sum_{m=1}^{\infty} H^{2m+1} \big\langle V_1', \mathcal{B}_f^{2m}(1) \big\rangle = \sum_{m=1}^{\infty} H^{2m+1} J_{2m+1}(f; a).
\tag{2.4}
$$

### 2.2 Exact closed form of $J_3(f; a)$ (rederivation of the known formula)

At order $H^3$, $j_3 = 2 J_3 = -\langle V_1', w_2 \rangle$ where $w_1 = -T_f(V_1')$ and $w_2 = -T_f(V_1' w_1)$. Note that $1/R_k(f) = 1 - \frac{1}{2}\frac{2f}{2f + \omega_k^2} = 1 - \frac{1}{2}\widehat{K_t}(k)$ where $t = \sqrt{2f} = 2s$ and $K_t(x) = \frac{t}{2}\frac{\cosh(t(1/2 - x))}{\sinh(t/2)}$ ($0 \le x \le 1$) is the periodized Green's function of $I - t^{-2}\partial_x^2$ on $\mathbb{T}$. Define $M_t := I - \frac{1}{2} K_t *$. Since $\widehat{w_1}(k) = -\widehat{V_1}(k)/R_k(f)$ for $k \ne 0$, we have $w_1 = -M_t V_1 + c_1$ for a constant $c_1$. Because $R_k = R_{-k}$, $\langle V_1', M_t V_1 \rangle = \sum_{k \ne 0} i\omega_k |\widehat{V_1}(k)|^2 / R_k(f) = 0$, so $c_1$ drops out of
$$
j_3 = -\langle V_1', -T_f(V_1' w_1) \rangle = \sum_{k \ne 0} (i\omega_k \widehat{V_1}(-k)) \frac{1}{i\omega_k R_k(f)} \widehat{(V_1' w_1)}_k = \int_0^1 (M_t V_1)(x) V_1'(x) (-w_1(x))\,dx = \int_0^1 V_1'(x) \big((M_t V_1)(x)\big)^2\,dx.
$$
Set $\phi_t := K_t * V_1$ and $g_t := \phi_t - V_1$. In periodic distributions, $V_1''(x) = \frac{1}{ab}(\delta_0 - \delta_a)$, so
$$
\left(I - \frac{1}{t^2}\partial_x^2\right)(\phi_t - V_1) = \frac{1}{t^2} V_1'' = \frac{1}{ab t^2}(\delta_0 - \delta_a) \implies g_t(x) = \frac{K_t(x) - K_t(x - a)}{ab t^2}.
$$
Hence $M_t V_1 = V_1 - \frac{1}{2}\phi_t = \frac{1}{2}(V_1 - g_t)$. Using $\int_0^1 V_1' V_1^2\,dx = 0$, we obtain
$$
J_3(f; a) = \frac{1}{8} \int_0^1 V_1'(x) \big(-2 V_1(x) g_t(x) + g_t(x)^2\big)\,dx.
\tag{2.5}
$$

Let $u = at = 2x$ and $v = bt = 2y$, so $u + v = t = 2(x + y)$ and $E = 1 - e^{-t}$. On $[0, a]$, substituting $r = tx \in [0, u]$ gives
$$
g_t(r/t) = c_1 (e^{-r} - e^{r-u}), \qquad c_1 = \frac{t(1 - e^{-v})}{2 u v E} = \frac{x + y}{4xy} \frac{e^x \sinh y}{\sinh(x+y)}.
$$
On $[a, 1]$, substituting $r = t(x - a) \in [0, v]$ gives $g_t(a + r/t) = -c_2 (e^{-r} - e^{r-v})$ with $c_2 = \frac{x+y}{4xy}\frac{e^y \sinh x}{\sinh(x+y)}$. Direct integration yields
$$
L(2x) := \int_0^{2x} \frac{r}{2x}(e^{-r} - e^{r-2x})\,dr = 2 e^{-x}\left(\frac{\sinh x}{x} - \cosh x\right), \qquad Q(2x) := \int_0^{2x} (e^{-r} - e^{r-2x})^2\,dr = 2 e^{-2x}(\sinh(2x) - 2x).
$$
Notice that $e^x$ cancels $e^{-x}$ in $c_1 L(2x)$ and $e^{2x}$ cancels $e^{-2x}$ in $c_1^2 Q(2x)$. Moreover $\int_0^{2v}(e^{-r} - e^{r-2v})\,dr = 0$, so the branch integrals are exactly antisymmetric under $x \leftrightarrow y$. Using $\frac{\sinh x \sinh y}{\sinh(x+y)} = \frac{1}{\coth x + \coth y}$ and $D(s) = \frac{xy(\coth x + \coth y)}{x+y} = b x \coth x + a y \coth y$, we arrive at (1.2):
$$
J_3(2s^2; a) = \frac{\psi_1(x) - \psi_1(y)}{16 D(s)} + \frac{\psi_2(x) - \psi_2(y)}{64 D(s)^2} = P_1(s) + P_2(s).
$$
The identity $\psi_2(z) = \frac{1}{z}\frac{d}{dz}(z^2\psi_1(z)) = 2\psi_1(z) + z\psi_1'(z)$ follows immediately from $z^2\psi_1(z) = z\coth z - 1$, and implies $\Delta_2(s) = 2\Delta_1(s) + s\Delta_1'(s)$.

### 2.3 Fourier triple-sum identity and endpoint asymptotics

In Fourier modes, $j_3 = \sum_{m+n+p=0} i\omega_m \widehat{V_1}(m)\widehat{V_1}(n)\widehat{V_1}(p)/(R_n R_p)$. Symmetrizing cyclically over $(m, n, p)$ with $m+n+p = 0$ and $w_k = 4\pi^2 k^2$:
$$
\sum_{\text{cyc}} \frac{m}{R_n R_p} = \frac{m R_m + n R_n + p R_p}{R_m R_n R_p} = \frac{f\big(\frac{m}{f+w_m} + \frac{n}{f+w_n} + \frac{p}{f+w_p}\big)}{R_m R_n R_p} = -f m n p \cdot \frac{4\pi^2\big(3f + \frac{1}{2}(w_m+w_n+w_p)\big)}{(2f+w_m)(2f+w_n)(2f+w_p)},
$$
where the common denominator $(f+w_m)(f+w_n)(f+w_p)$ cancels identically against $R_m R_n R_p$. Since $\widehat{V_1}(k) = -(1 - e^{-2\pi i k a})/(4\pi^2 a b k^2)$ and $(1 - e^{-2\pi i m a})(1 - e^{-2\pi i n a})(1 - e^{-2\pi i p a}) = -8i\sin(\pi m a)\sin(\pi n a)\sin(\pi p a)$ for $m+n+p=0$, dividing $j_3$ by $2$ yields (1.3).

The following expansion rederives the known low-frequency slope. As $s \downarrow 0$: $\psi_1(z) = \frac{1}{3} - \frac{z^2}{45} + O(z^4)$, $\psi_2(z) = \frac{2}{3} - \frac{4z^2}{45} + O(z^4)$, $D(s) = 1 + O(s^2)$, and $b^2 - a^2 = b - a$, so
$$
J_3(2s^2; a) = (b - a) s^2 \left(\frac{1}{16 \cdot 45} + \frac{4}{64 \cdot 45}\right) + O(s^4) = \frac{b - a}{360} s^2 + O(s^4) = \frac{b - a}{720} f + O(f^2).
$$
As $s \to \infty$: $\psi_1(z) = z^{-1} + O(z^{-2})$, $\psi_2(z) = z^{-1} + O(e^{-2z})$, $D(s) = 2abs + O(e^{-2as})$, so $P_1(s) = \frac{1/a - 1/b}{32 a b s^2} + O(s^{-3}) = \frac{b-a}{16 a^2 b^2 f} + O(f^{-3/2})$ while $P_2(s) = O(s^{-3})$, giving $J_3(f; a) = \frac{b-a}{16 a^2 b^2 f} + O(f^{-3/2})$. $\square$

### 2.4 Equivalence with the previously published formula

Set the period and the diffusion coefficient to $1$ in Rozenbaum et al. In their notation, $\xi = a$, $\xi' = b$, $\beta\Delta V = H$ (with $V_0$ in place of $\Delta V$ in 2016), and their frequency parameter $z$ equals our $s$. In 2023, $z = \sqrt{\tau_D\gamma/2}$ with $\gamma = f$. In 2016, Sec. II, $\tau = 2/\gamma_+ = 2/f$ and $z = L/\sqrt{D_{\mathrm{diff}}\tau}$, so $z^2 = f/2$. The current given there is the $H^3$ term.

Equation (13) of Rozenbaum et al. (2023), equivalently Eq. (22) of Rozenbaum et al. (2016), defines
$$
f_1(s,a) = 1 - \frac{\sinh(as)\sinh(bs)}{ab\,s\sinh s}, \qquad
f_2(s,a) = 1 - \frac{\sinh(s(a-b))}{(a-b)\sinh s}.
$$
Equation (12) of 2023 then gives, as the cubic term,
$$
J_3(2s^2;a) = \frac{b-a}{128\,(ab\,s)^2}\left[6f_1 - 3f_2 + f_1 f_2\right].
\tag{2.6}
$$
Equations (21)–(22) of 2016 give the same current as $(L/\tau)\Phi_f = s^2\Phi_f$, where
$$
\Phi_f = \frac{(b-a)H^3}{128\,(ab\,s^2)^2}\left[6f_1 - 3f_2 + f_1 f_2\right].
$$

To compare (2.6) with (1.2), set $X = \coth x$, $Y = \coth y$ and $Q = X + Y$. The addition formulas for hyperbolic functions give
$$
\frac{\sinh s}{\sinh x\,\sinh y} = Q, \qquad
\frac{\sinh(x-y)}{\sinh s} = \frac{Y-X}{Q}.
$$
Hence $D(s) = ab\,s\,Q$, $f_1 = 1 - 1/D(s)$, and $f_2 = 1 - (Y-X)/((a-b)Q)$. Also $1/\sinh^2 x = X^2 - 1$ and likewise for $y$. Substituting these expressions into (1.2) and (2.6), and treating $x, y, X, Y$ as independent formal variables, the difference of the two rational functions has zero numerator after clearing denominators. This polynomial identity is checked with exact rational coefficients in `verify_certificate.py`. Thus (1.2) is an algebraic rewriting of the earlier formula.

The low-frequency slope is also known. Equation (24) of 2016 states that, as $s \downarrow 0$, $\Phi_f$ tends to $\frac{(b-a)H^3}{360}$; multiplying by $1/\tau = f/2$ gives $\frac{b-a}{720}H^3 f$. The same slope $J = \kappa(\beta\Delta V)^3\gamma/720$, with $\kappa = b-a$, is stated in 2023 following Eq. (14). Likewise, the leading term of Eq. (28) of 2016, $\Phi_f \sim \frac{(b-a)H^3}{32(ab)^2 s^4}$, multiplied by $s^2$, gives the high-frequency coefficient $\frac{b-a}{16a^2b^2f}$.

---

## 3. Proof of Theorem 2: Strict Unimodality of $J_3(f; a)$ for All $a \in (0, 1/2)$

Change variables to $u = \log s \in \mathbb{R}$ ($s = e^u$, $f = 2e^{2u}$). Derivatives with respect to $u$ are denoted by primes, so $\frac{d}{du} = s\frac{d}{ds} = 2f\frac{d}{df}$. We show that every critical point of $J_3(2e^{2u}; a) = P_1(e^u) + P_2(e^u)$ has strictly negative second derivative. Since $J_3(2e^{2u}; a) \to 0^+$ as $u \to \pm\infty$, this implies a unique critical point $u_*(a)$ with $J_3' > 0$ on $(-\infty, u_*)$, $J_3' < 0$ on $(u_*, \infty)$, and $J_3''(u_*) < 0$.

### Lemma 3.1 (Strict log-concavity of $g_1(e^v)$ and $g_2(e^v)$ and curvature bound)

Define $g_1(z) := -z\psi_1'(z) = \frac{\coth z}{z} - \frac{2}{z^2} + \frac{1}{\sinh^2 z}$ and $g_2(z) := -z\psi_2'(z) = \frac{1}{\sinh^2 z} + \frac{\coth z}{z} - \frac{2z\coth z}{\sinh^2 z}$. Then for all $v \in \mathbb{R}$:
$$
-2 < \frac{d^2}{dv^2}\log g_1(e^v) < 0, \qquad \frac{d^2}{dv^2}\log g_2(e^v) < 0.
\tag{3.1}
$$

*Proof.* Set $w = 2z = 2e^v > 0$ and $\theta = w\frac{d}{dw} = \frac{d}{dv}$. Using $\sinh^2 z = (\cosh w - 1)/2$ and $\coth z = \sinh w / (\cosh w - 1)$, we have $g_1(w/2) = 2 A_1(w)/B_1(w)$ and $g_2(w/2) = A_2(w)/B_2(w)$ with
$$
A_1(w) = w\sinh w - 4\cosh w + 4 + w^2, \qquad B_1(w) = w^2(\cosh w - 1),
$$
$$
A_2(w) = 2w(\cosh w - 1) + 2\sinh w(\cosh w - 1) - 2w^2\sinh w, \qquad B_2(w) = w(\cosh w - 1)^2.
$$
Note $A_1(w) = \sum_{k=3}^{\infty} \frac{2k-4}{(2k)!} w^{2k} > 0$, $B_1(w) > 0$, $A_2(w) > 0$, $B_2(w) > 0$ for $w > 0$. Define the numerators
$$
H_j(w) := B_j^2\big(A_j \theta^2 A_j - (\theta A_j)^2\big) - A_j^2\big(B_j \theta^2 B_j - (\theta B_j)^2\big) \quad (j = 1, 2), \qquad G_1(w) := 2 A_1^2 B_1^2 + H_1(w).
$$
Then $\theta^2 \log g_j(w/2) = H_j(w)/(A_j^2 B_j^2)$ and $2 + \theta^2 \log g_1(w/2) = G_1(w)/(A_1^2 B_1^2)$. Each of $-H_1(w)$, $G_1(w)$, and $-H_2(w)$ is an even finite linear combination of $w^r e^{k w}$ ($|k| \le 4$ for $-H_1, G_1$; $|k| \le 7$ for $-H_2$). Expanding in power series $\sum_{n \ge 0} c_{2n} w^{2n}/(2n)!$:

1. For $-16 H_1(w)$: $c_{2n} = 0$ for $0 \le n \le 10$, and for $n \ge 6$,
   $$
   \frac{c_{2n}}{n(n-1)(n-2)(2n-1)(2n-3)} = \frac{4^{2n}}{16} - \frac{128}{19683} P_{1,3}(n) 3^{2n} + \frac{1}{2} P_{1,2}(n) 2^{2n} - 128 P_{1,1}(n),
   $$
   where $P_{1,3}(n) = 4n^4 - 88n^3 + 719n^2 - 2342n + 2823$, $P_{1,2}(n) = 4n^4 - 60n^3 + 451n^2 - 1499n + 1766$, $P_{1,1}(n) = 32n^5 - 556n^4 + 3904n^3 - 13653n^2 + 23578n - 16013$. Exact integer evaluation verifies $c_{2n} > 0$ for $11 \le n \le 25$. For $n \ge 25$, shifting to $m = n - 25 \ge 0$ shows $P_{1,2}(n) > 0$, $P_{1,3}(n) < 4n^4$, and $P_{1,1}(n) < 32n^5$, so the reduced coefficient exceeds $\frac{4^{2n}}{16} - \frac{512}{19683} n^4 3^{2n} - 4096 n^5$, which is strictly positive at $n = 25$ and stays positive for all $n \ge 25$ by induction since $16 > 9(26/25)^4$ and $16 > (26/25)^5$.

2. For $16 G_1(w)$: $c_{2n} = 0$ for $0 \le n \le 9$, and for $n \ge 6$, $c_{2n} / [n(n-1)(2n-1)(2n-3)]$ has positive $4^{2n}$, $3^{2n}$, $1^{2n}$ terms for $n \ge 25$ and single negative term $-\frac{1}{2}(4n^5 - 76n^4 + 691n^3 - 3199n^2 + 7118n - 6776) 2^{2n} > -2 n^5 2^{2n}$. Exact integer evaluation verifies $c_{2n} > 0$ for $10 \le n \le 25$, and domination $\frac{1}{128}(2n^2 - 49n + 218) 4^{2n} > 2 n^5 2^{2n}$ holds at $n = 25$ and for all $n \ge 25$ since $16 > 4(26/25)^5$.

3. For $-256 H_2(w)$: $c_{2n} = 0$ for $0 \le n \le 12$, and for $n \ge 5$, $c_{2n} / [n(n-1)(2n-1)(2n-3)]$ has positive $7^{2n}, 6^{2n}, 4^{2n}, 2^{2n}$ terms for $n \ge 25$ and negative $5^{2n}, 3^{2n}, 1^{2n}$ terms bounded in magnitude by $n^4 5^{2n} + 30 n^4 3^{2n} + 350000 n^4$. Exact integer evaluation verifies $c_{2n} > 0$ for $13 \le n \le 25$, and domination $\frac{128}{117649}(2n^2 - 51n + 241) 7^{2n} > n^4(5^{2n} + 30 \cdot 3^{2n} + 350000)$ holds at $n = 25$ and for all $n \ge 25$ since $49 > 25(26/25)^4$.

All polynomial identities, finite evaluations, shifted-polynomial positivity checks, and induction ratios are certified in exact rational arithmetic by `verify_certificate.py`. Thus $-H_1(w) > 0$, $G_1(w) > 0$, and $-H_2(w) > 0$ for all $w > 0$, proving (3.1). $\square$

### Lemma 3.2 (Strict log-concavity of $\Delta_1(e^u)$ and $\Delta_2(e^u)$)

For every $a \in (0, 1/2)$ and $u \in \mathbb{R}$, set $\alpha(u) := (\log \Delta_1(e^u))'$. Then
$$
-2 < \alpha'(u) < 0, \qquad (\log \Delta_2(e^u))'' < 0, \qquad \alpha(u) < (\log g_1)'(\log(a e^u)).
\tag{3.2}
$$

*Proof.* Write $\Delta_j(e^u) = \psi_j(a e^u) - \psi_j(b e^u) = \int_{c_1}^{c_2} f_j(u + t)\,dt$, where $c_1 = \log a < c_2 = \log b$ and $f_j(v) = g_j(e^v) = e^{\varphi_j(v)}$ with $\varphi_j''(v) < 0$ by Lemma 3.1.

To prove $(\log \Delta_j(e^u))'' < 0$ self-containedly, fix $u \in \mathbb{R}$ and small $\varepsilon > 0$, and set $u_- = u - \varepsilon$, $u_+ = u + \varepsilon$. Define the monotone transport map $T : [c_1, c_2] \to [c_1, c_2]$ by
$$
\frac{1}{\Delta_j(e^{u_-})} \int_{c_1}^{t} f_j(u_- + \xi)\,d\xi = \frac{1}{\Delta_j(e^{u_+})} \int_{c_1}^{T(t)} f_j(u_+ + \eta)\,d\eta,
$$
so $T(c_1) = c_1$, $T(c_2) = c_2$, and $T'(t) = \frac{\Delta_j(e^{u_+})}{\Delta_j(e^{u_-})} \frac{f_j(u_- + t)}{f_j(u_+ + T(t))} > 0$. Set $m(t) = \frac{t + T(t)}{2}$, which maps $[c_1, c_2]$ monotonically onto $[c_1, c_2]$ with $m'(t) = \frac{1 + T'(t)}{2} \ge \sqrt{T'(t)}$ by AM-GM. Let $-\mu = \max_{[u+c_1-\varepsilon, u+c_2+\varepsilon]} \varphi_j'' < 0$. By Taylor's theorem,
$$
\varphi_j\big(u + m(t)\big) = \varphi_j\left(\frac{(u_- + t) + (u_+ + T(t))}{2}\right) \ge \frac{\varphi_j(u_- + t) + \varphi_j(u_+ + T(t))}{2} + \frac{\mu}{8}\big(2\varepsilon + T(t) - t\big)^2.
$$
Multiplying $f_j(u + m(t))$ by $m'(t) \ge \sqrt{T'(t)}$ and integrating over $t \in [c_1, c_2]$ yields
$$
\Delta_j(e^u) \ge \sqrt{\Delta_j(e^{u_-}) \Delta_j(e^{u_+})} \cdot \frac{1}{\Delta_j(e^{u_-})} \int_{c_1}^{c_2} f_j(u_- + t) \exp\!\left(\frac{\mu}{8}(2\varepsilon + T(t) - t)^2\right) dt.
$$
As $\varepsilon \downarrow 0$, $T(t) = t + O(\varepsilon)$ with $T(c_1) = c_1$, so $(2\varepsilon + T(t) - t)^2 = 4\varepsilon^2 + O(\varepsilon^2(t - c_1))$ near $t = c_1$, giving $\log \Delta_j(e^u) - \frac{1}{2}(\log \Delta_j(e^{u_-}) + \log \Delta_j(e^{u_+})) \ge c \varepsilon^2$ for a constant $c > 0$. Dividing by $\varepsilon^2/2$ and sending $\varepsilon \downarrow 0$ yields $(\log \Delta_j(e^u))'' \le -2c < 0$.

For the lower bound on $\alpha'(u)$, let $\mathbb{E}_u$ denote expectation under the probability density $f_1(u + t)/\Delta_1(e^u)$ on $[c_1, c_2]$. Differentiating $\log \Delta_1(e^u)$ twice gives
$$
\alpha(u) = \mathbb{E}_u[\varphi_1'(u + T)], \qquad \alpha'(u) = \mathbb{E}_u[\varphi_1''(u + T)] + \operatorname{Var}_u\big(\varphi_1'(u + T)\big) > -2 + 0 = -2,
$$
since $\varphi_1'' > -2$ by Lemma 3.1. Finally, because $\varphi_1'$ is strictly decreasing and $u + t > u + c_1 = \log(a e^u)$ for $t \in (c_1, c_2]$, we have $\alpha(u) = \mathbb{E}_u[\varphi_1'(u + T)] < \varphi_1'(\log(a e^u)) = (\log g_1)'(\log(a e^u))$. $\square$

### Lemma 3.3 (Differential inequalities for $D(e^u)$)

Recall $D(e^u) = b h(x) + a h(y)$ where $x = a e^u < y = b e^u$ and $h(z) = z\coth z$. Set $p(z) := \frac{z h'(z)}{h(z)} = 1 - \frac{2z}{\sinh(2z)} \in (0, 1)$, and $\beta(u) := (\log D(e^u))' = w_1 p(x) + w_2 p(y)$, where $w_1 = \frac{b h(x)}{D} = \frac{\coth x}{\coth x + \coth y} > \frac{1}{2}$ and $w_2 = 1 - w_1 < \frac{1}{2}$. Then for all $a \in (0, 1/2)$ and $u \in \mathbb{R}$:
1. $z p'(z) = (1 - p(z))(2z\coth(2z) - 1) > 2 p(z)(1 - p(z))$ for all $z > 0$.
2. $\beta'(u) > \beta(u)(1 - \beta(u))$ and $\beta'(u) > (1 - \beta(u))(3\beta(u) - 1)$.
3. If $\beta(u) > \frac{183}{200}$, then $x > \frac{19}{10}$ and $\beta'(u) > (1 - \beta(u))\left(\frac{14}{5}\beta(u) - \frac{153}{1000}\right)$.

*Proof.* (1) Differentiating $p(z) = 1 - 2z/\sinh(2z)$ gives $z p'(z) = (1 - p(z))(2z\coth(2z) - 1)$. With $w = 2z > 0$,
$$
(2z\coth(2z) - 1) - 2 p(z) = \frac{w\cosh w + 2w - 3\sinh w}{\sinh w} = \frac{1}{\sinh w} \sum_{k=2}^{\infty} \frac{2(k-1)}{(2k+1)!} w^{2k+1} > 0.
$$
(2) Differentiating $\beta = w_1 p(x) + w_2 p(y)$ yields $\beta' = w_1 x p'(x) + w_2 y p'(y) + w_1 w_2 (p(y) - p(x))^2$. Using $z p'(z) > p(z)(1 - p(z))$ gives
$$
\beta' > w_1 p(x)(1 - p(x)) + w_2 p(y)(1 - p(y)) + w_1 w_2 (p(y) - p(x))^2 = \beta(1 - \beta),
$$
since the variance term cancels identically. Using the sharper bound $z p'(z) > 2 p(z)(1 - p(z))$ gives
$$
\beta' > 2\beta(1 - \beta) - w_1 w_2 (p(y) - p(x))^2.
$$
Because $w_1 > 1/2$ and $p(y) < 1$, we have $1 - \beta = w_1(1 - p(x)) + w_2(1 - p(y)) > \frac{1}{2}(1 - p(x))$, so $p(y) - p(x) < 1 - p(x) < 2(1 - \beta)$. Since $w_1 w_2 \le 1/4$, we get $w_1 w_2 (p(y) - p(x))^2 < (1 - \beta)^2$, whence $\beta' > 2\beta(1 - \beta) - (1 - \beta)^2 = (1 - \beta)(3\beta - 1)$.

(3) If $\beta > 183/200$, then $1 - p(x) < 2(1 - \beta) < 17/100$, so $p(x) > 83/100$. Since $p$ is strictly increasing and `verify_certificate.py` certifies $p(19/10) < 83/100$, we obtain $x > 19/10$ (and $y > x > 19/10$). For every $z > 19/10$, $2z\coth(2z) - 1 > 2z - 1 > 14/5 > \frac{14}{5} p(z)$, so $z p'(z) > \frac{14}{5} p(z)(1 - p(z))$. Thus
$$
\beta' > \frac{14}{5}\beta(1 - \beta) - \frac{9}{5} w_1 w_2 (p(y) - p(x))^2.
$$
Using $w_1 w_2 \le 1/4$ and $(p(y) - p(x))^2 < \frac{17}{100} \cdot 2(1 - \beta)$ gives $\beta' > (1 - \beta)\big(\frac{14}{5}\beta - \frac{153}{1000}\big)$. $\square$

### Proof of Theorem 2

Write $\ell_1 := (\log P_1)' = \alpha - \beta$, $\ell_2 := (\log P_2)' = (\log \Delta_2)' - 2\beta$, and $r := P_2/P_1 = \frac{2 + \alpha}{4 D} \in (0, 1)$ (since $\alpha < 2$ and $D > 1$). By Lemmas 3.2 and 3.3, $\ell_1' = \alpha' - \beta' < 0$ and $\ell_2' = (\log \Delta_2)'' - 2\beta' < -2\beta' < 0$. Notice also $\ell_2 - \ell_1 = \frac{\alpha'}{2+\alpha} - \beta < 0$.

At any critical point $u_*$ of $J_3(2e^{2u}; a) = P_1(e^u) + P_2(e^u)$, we have $\ell_1 + r\ell_2 = 0$, hence $\ell_1 > 0 > \ell_2$ (so $\alpha > \beta > 0$) and $\ell_2 - \ell_1 = (1 + r)\ell_2$. Differentiating $(\log(P_1 + P_2))' = (\ell_1 + r\ell_2)/(1+r)$ at $u_*$ using $r' = r(\ell_2 - \ell_1)$ gives
$$
\frac{(P_1 + P_2)''(u_*)}{(P_1 + P_2)(u_*)} = \frac{\ell_1' + r\ell_2'}{1 + r} + \frac{r}{(1 + r)^2}(\ell_2 - \ell_1)^2.
$$
Thus $(P_1 + P_2)''(u_*) < 0$ holds whenever
$$
(-\ell_1') + r(-\ell_2') > \frac{r}{1+r}(\ell_1 - \ell_2)^2.
\tag{3.3}
$$
Set $Y := -\alpha'(u_*) \in (0, 2)$ and $W := Y / (2 + \alpha(u_*)) \in (0, 1)$ (since $\alpha > 0$). By Lemmas 3.2 and 3.3, the left-hand side of (3.3) exceeds $Y + (1 + 2r)\beta' = (2 + \alpha) W + (1 + 2r)\beta'$, while the right-hand side is $\frac{r}{1+r}(\beta + W)^2 = \frac{r}{1+r}\beta^2 + \frac{r}{1+r}(2\beta + W)W$. Since $r \in (0, 1)$, $\beta < 1$, and $W < 1$,
$$
\frac{r}{1+r}(2\beta + W) W < \frac{1}{2}(2 + 1) W = \frac{3}{2} W < 2 W < (2 + \alpha) W.
$$
Therefore (3.3) holds strictly whenever $(1 + 2r)\beta' \ge \frac{r}{1+r}\beta^2$, i.e., whenever
$$
\beta' \ge \frac{r}{(1+r)(1+2r)}\beta^2.
\tag{3.4}
$$
On $r \in (0, 1)$, the maximum of $\frac{r}{(1+r)(1+2r)}$ occurs at $r = 1/\sqrt{2}$ with value $3 - 2\sqrt{2} < \frac{172}{1000}$ (since $2828^2 = 7997584 < 8000000$). We check (3.4) in four exhaustive cases for $\beta = \beta(u_*)$:

- **Case 1 ($0 < \beta \le 17/20$):** By Lemma 3.3(2), $\beta' > \beta(1 - \beta) \ge \frac{3}{20}\beta > \frac{172}{1000}\beta^2$.
- **Case 2 ($17/20 < \beta \le 183/200$):** By Lemma 3.3(2), $\beta' > (1 - \beta)(3\beta - 1) > \frac{172}{1000}\beta^2$, certified on $[17/20, 183/200]$ by strict concavity of $(1 - \beta)(3\beta - 1) - \frac{172}{1000}\beta^2$ and exact positivity at both endpoints.
- **Case 3 ($183/200 < \beta \le 15/16$):** By Lemma 3.3(3), $\beta' > (1 - \beta)\big(\frac{14}{5}\beta - \frac{153}{1000}\big) > \frac{172}{1000}\beta^2$, certified on $[183/200, 15/16]$ by concavity and exact positivity at both endpoints.
- **Case 4 ($\beta > 15/16$):** Impossible at a critical point. Indeed, $\beta > 15/16$ implies $p(x) > 1 - 2(1/16) = 7/8$. Since `verify_certificate.py` certifies $p(21/10) < 7/8$ and $(\log g_1)'(\log(21/10)) < 15/16$, we get $x > 21/10$ and hence by Lemma 3.2, $\alpha(u_*) < (\log g_1)'(\log x) < (\log g_1)'(\log(21/10)) < 15/16 < \beta(u_*)$, contradicting $\ell_1(u_*) = \alpha(u_*) - \beta(u_*) > 0$.

Thus every critical point $u_*$ of $J_3(2e^{2u}; a)$ satisfies $J_3''(u_*) < 0$, proving Theorem 2. $\square$

---

## 4. Proof of Theorem 3: Weak-Potential Peak Scaling ($a \downarrow 0$) and Near-Symmetric Limit ($a \uparrow 1/2$)

Let $a \downarrow 0$ and set $s = \sigma / \sqrt{a}$ with $\sigma > 0$ in a compact subinterval of $(0, \infty)$, so $x = a s = \sigma\sqrt{a} \downarrow 0$ and $y = (1 - a)s = \sigma/\sqrt{a} + O(\sqrt{a}) \to \infty$. Then:
- $\psi_1(x) = \frac{1}{3} + O(a)$, $\psi_1(y) = \frac{1}{y} + O(a) = \frac{\sqrt{a}}{\sigma} + O(a)$,
- $\psi_2(x) = \frac{2}{3} + O(a)$, $\psi_2(y) = \frac{1}{y} + O(e^{-2y}) = \frac{\sqrt{a}}{\sigma} + O(a)$,
- $D(s) = (1 - a)(1 + O(a)) + a(y + O(e^{-2y})) = 1 + \sigma\sqrt{a} + O(a)$.

Substituting into (1.2) yields uniformly on compact $\sigma$-intervals (with two derivatives in $\sigma$):
$$
J_3(2\sigma^2/a; a) = \frac{1}{16(1 + \sigma\sqrt{a})}\left(\frac{1}{3} - \frac{\sqrt{a}}{\sigma}\right) + \frac{1}{64(1 + \sigma\sqrt{a})^2}\left(\frac{2}{3} - \frac{\sqrt{a}}{\sigma}\right) + O(a) = \frac{1}{32} - \sqrt{a}\left(\frac{\sigma}{24} + \frac{5}{64\sigma}\right) + O(a).
$$
The strictly convex function $\frac{\sigma}{24} + \frac{5}{64\sigma}$ has a unique nondegenerate minimizer at $\sigma_*^2 = \frac{5/64}{1/24} = \frac{15}{8}$, with minimum value $2\sqrt{\frac{1}{24}\cdot\frac{5}{64}} = \sqrt{\frac{5}{384}}$. Since $J_3$ is strictly unimodal (Theorem 2), its unique maximizer $f_*(a) = 2s_*^2$ satisfies
$$
f_*(a) = \frac{2\sigma_*^2}{a} + O(a^{-1/2}) = \frac{15}{4a} + O(a^{-1/2}), \qquad J_3(f_*(a); a) = \frac{1}{32} - \sqrt{\frac{5}{384}\,a} + O(a).
$$
For $a = \frac{1}{2} - \varepsilon$ ($\varepsilon \downarrow 0$) and $s = 2z$, we have $x = z - 2\varepsilon z$, $y = z + 2\varepsilon z$, $D(2z) = h(z) + O(\varepsilon^2)$, and $\Delta_j(2z) = -4\varepsilon z\psi_j'(z) + O(\varepsilon^3) = 4\varepsilon g_j(z) + O(\varepsilon^3)$ for $j = 1, 2$. Substituting into (1.2),
$$
J_3(8z^2; \tfrac12 - \varepsilon)
= \frac{4\varepsilon g_1(z) + O(\varepsilon^3)}{16\,(h(z) + O(\varepsilon^2))}
+ \frac{4\varepsilon g_2(z) + O(\varepsilon^3)}{64\,(h(z) + O(\varepsilon^2))^2}.
$$
For fixed $z > 0$, dividing by $\varepsilon$ and letting $\varepsilon \downarrow 0$ gives
$$
\lim_{\varepsilon \downarrow 0} \frac{J_3(8z^2; \frac{1}{2} - \varepsilon)}{\varepsilon}
= \frac{g_1(z)}{4 h(z)} + \frac{g_2(z)}{16 h(z)^2}. \qquad \square
$$

---

## 5. Proof of Theorem 4: Global Strict Two-Sided Unimodality of $J(f; a, H)$ for Small $H$

Fix $a \in (0, 1/2)$. By Theorem 1, $J(f; a, H) = H^3 J_3(f; a) + H^5 R_5(f; a, H)$, where $R_5(f; a, H) = \sum_{m=2}^{\infty} H^{2m-4} J_{2m+1}(f; a)$ is jointly analytic in $(f, H)$ on $\{|f| < \pi^2 \text{ or } \operatorname{Re} f > 0\} \times \{|H| \le H_1(a)\}$ with $H_1(a) := \min(\frac{1}{2}, \frac{2\pi a}{5})$. We control $\partial_f R_5$ and $\partial_f^2 R_5$ uniformly across all of $(0, \infty)$ in three overlapping regimes:

1. **Slow-switching regime $f \in (0, f_1]$ ($f_1 := \min(f_*(a)/2, \pi^2/2)$).** By (2.3)–(2.4), on $\{|f| \le \pi^2\} \times \{|H| \le H_1(a)\}$ we have $\|H \mathcal{B}_f\|_{L^2 \to L^2} \le \frac{1}{2}$, so $|R_5(f; a, H)| \le M_0(a)$ uniformly. By Cauchy's estimate on the disk of radius $\pi^2/2$ centered at any $f \in (0, f_1]$,
   $$
   \sup_{f \in (0, f_1],\; |H| \le H_1(a)} |\partial_f R_5(f; a, H)| \le \frac{2 M_0(a)}{\pi^2}.
   $$
   By Theorems 1 and 2, $J_3'(f; a) > 0$ on $(0, f_1]$ with $\lim_{f \downarrow 0} J_3'(f; a) = \frac{b-a}{720} > 0$, so $m_1(a) := \inf_{(0, f_1]} J_3'(f; a) > 0$. Hence $J'(f; a, H) > 0$ on $(0, f_1]$ whenever $H^2 < \frac{\pi^2 m_1(a)}{2 M_0(a)}$.

2. **Fast-switching regime $f \in [f_2, \infty)$.** Following the exact fast-switching reduction of Zhang and Cui (Eq. (4) of *flashing-ratchet-resonance*), set $w = (u + v)/2$, $t = \sqrt{2f}$, $B_t w = w - K_t * w$, $D_V = \frac{H}{2} V_1'$, $Z_\pm = \int_0^1 e^{\pm H V_1/2}\,dx$, and $F = D_V e^{H V_1/2}$. Then $w' + D_V w = -J - D_V B_t w$, $J = -Z_+^{-1} \int_0^1 F \cdot (B_t w)\,dx$, and integration by parts in periodic distributions ($t^2 B_t w = -\partial_x(K_t * w')$) gives
   $$
   t^2 J(t^2/2; a, H) = -\frac{1}{Z_+} \int_0^1 (K_t * w')\, dF.
   \tag{5.1}
   $$
   On the complex sector $\Sigma := \{t \in \mathbb{C} : |\arg t| \le \pi/6,\; |t| \ge t_0\}$, we have $\operatorname{Re} t \ge \frac{\sqrt{3}}{2}|t|$, so $\|K_t\|_{L^1(\mathbb{T})} \le \frac{|t|}{\operatorname{Re} t} \le \frac{2}{\sqrt{3}}$ and $\|B_t g\|_{L^\infty} \le C_1 |t|^{-1} \|g'\|_{L^\infty}$ for all $g \in W^{1,\infty}(\mathbb{T})$. Writing $w = w_* + \eta$ with $w_* = e^{-H V_1/2}/Z_-$ and $\int \eta = 0$, the zero-mean first-order inverse $\mathcal{I}_H$ of $\partial_x + D_V$ is uniformly bounded from $L^\infty$ to $W^{1,\infty}$ for $|H| \le 1$. Choosing $t_0 = t_0(a)$ large enough that the contraction factor $\|\mathcal{I}_H\| \cdot \|D_V\|_\infty \cdot C_1 / t_0 \le 1/2$ for $|H| \le 1$, the Neumann series for $\eta$ converges in $W^{1,\infty}(\mathbb{T})$ and yields joint analyticity of $w$ and $t^2 J(t^2/2; a, H)$ on $\Sigma \times \{|H| \le 1}$, with $\|w'\|_\infty \le C_2(a)|H|$ and $\operatorname{TV}(F) \le C_3(a)|H|$. Substituting into (5.1) gives
   $$
   |t^2 J(t^2/2; a, H)| \le C_4(a) \qquad \text{for all } t \in \Sigma,\; |H| \le 1.
   $$
   Since $t^2 J(t^2/2; a, H) = H^3 t^2 J_3(t^2/2; a) + H^5 t^2 R_5(t^2/2; a, H)$ is analytic in $H$ on $|H| \le 1$, Cauchy's integral formula on $|\zeta| = 1$ gives, for all $|H| \le 1/2$ and $t \in \Sigma$,
   $$
   |t^2 R_5(t^2/2; a, H)| = \left|\frac{1}{2\pi i} \oint_{|\zeta|=1} \frac{t^2 J(t^2/2; a, \zeta)}{\zeta^5(\zeta - H)}\,d\zeta\right| \le 2 C_4(a).
   $$
   Hence $g(f) := f R_5(f; a, H) = \frac{1}{2} t^2 R_5(t^2/2; a, H)$ is analytic on $\{f \in \mathbb{C} : |\arg f| \le \pi/3,\; |f| \ge t_0^2/2\}$ and bounded by $C_4(a)$. Set $f_2 := \max(2 f_*(a), t_0(a)^2)$. For every real $f \ge f_2$, the disk $\{|\zeta - f| \le f/2\}$ lies inside this sector, so Cauchy's estimate gives $|g'(f)| \le C_4(a)/(f/2) = 2 C_4(a)/f$, and therefore
   $$
   |f^2 \partial_f R_5(f; a, H)| = |f g'(f) - g(f)| \le 3 C_4(a) \qquad \text{for all } f \ge f_2,\; |H| \le \frac{1}{2}.
   \tag{5.2}
   $$
   By Theorems 1 and 2, $f^2 J_3'(f; a) < 0$ on $[f_2, \infty)$ with $\lim_{f \to \infty} f^2 J_3'(f; a) = -\frac{b-a}{16 a^2 b^2} < 0$, so $m_\infty(a) := \inf_{f \ge f_2} (-f^2 J_3'(f; a)) > 0$. Thus $J'(f; a, H) < 0$ on $[f_2, \infty)$ whenever $H^2 < m_\infty(a)/(3 C_4(a))$.

3. **Compact middle regime $f \in [f_1, f_2]$.** By Theorem 2, $f_*(a) \in (f_1, f_2)$ is the unique critical point of $J_3$ with $J_3''(f_*(a); a) < 0$. Choose $\delta > 0$ so that $[f_* - \delta, f_* + \delta] \subset (f_1, f_2)$ and $J_3''(f; a) \le -c_*(a) < 0$ on $[f_* - \delta, f_* + \delta]$. Then $J_3'(f; a) \ge m_*(a) > 0$ on $[f_1, f_* - \delta]$ and $J_3'(f; a) \le -m_*(a) < 0$ on $[f_* + \delta, f_2]$. Since $R_5$ is jointly analytic on $\{\operatorname{Re} f > 0\} \times \{|H| \le H_1(a)\}$, $\sup_{[f_1, f_2]} (|\partial_f R_5| + |\partial_f^2 R_5|) \le M_1(a)$ uniformly for $|H| \le H_1(a)$. Taking $H_0(a) > 0$ small enough that $H_0(a)^2 M_1(a) < \min(m_*(a), c_*(a))$ as well as the slow- and fast-switching thresholds above, we obtain for all $0 < H < H_0(a)$:
   - $J'(f; a, H) > 0$ on $(0, f_*(a) - \delta]$,
   - $J''(f; a, H) < 0$ on $[f_*(a) - \delta, f_*(a) + \delta]$ (so $J'$ crosses zero at a unique point $f_*(a, H)$ in this interval, with $J''(f_*(a, H); a, H) < 0$),
   - $J'(f; a, H) < 0$ on $[f_*(a) + \delta, \infty)$.

This proves global strict two-sided unimodality on all of $(0, \infty)$. $\square$

---

## 6. Proof of Theorem 5: Strict Log-Concavity of $J_\infty(e^u; a)$

Let $s = \sqrt{f} = e^{u/2} > 0$, $\alpha_0 = \frac{1}{2} - a \in (0, 1/2)$, and $\beta_0 = \frac{1}{2}$. Then
$$
\log J_\infty(s^2; a) = 2\log s - \log 4 + \log\sinh(\alpha_0 s) - \log\sinh(\beta_0 s).
$$
Differentiating twice with respect to $\log s$ yields
$$
\frac{d^2}{d(\log s)^2} \log J_\infty(s^2; a) = \phi(\alpha_0 s) - \phi(\beta_0 s), \qquad \phi(z) := z\frac{d}{dz}(z\coth z) = z\coth z - \left(\frac{z}{\sinh z}\right)^2.
$$
For $z > 0$, $z\coth z$ is strictly increasing ($\frac{d}{dz}(z\coth z) = \frac{\sinh(2z) - 2z}{2\sinh^2 z} > 0$) and $z/\sinh z$ is strictly positive and strictly decreasing (since $\sinh z / z = \sum_{k \ge 0} z^{2k}/(2k+1)!$ is strictly increasing), so $-(z/\sinh z)^2$ is strictly increasing. Hence $\phi(z)$ is strictly increasing on $(0, \infty)$. Since $0 < \alpha_0 s < \beta_0 s$, we conclude $\frac{d^2}{d(\log s)^2} \log J_\infty(s^2; a) < 0$ for all $s > 0$ and all $a \in (0, 1/2)$. $\square$

---

## 7. Sources Opened and Verified

- Physics Commons Issue #11147 (`/workspace/yang-mills/rmpr4/pc-91246_problem.md`), *Does the equal-rate flashing sawtooth ratchet always have a single transport peak?*
- V. M. Rozenbaum, I. V. Shapochkina, S.-Y. Sheu, D.-Y. Yang and S. H. Lin, *High-temperature ratchets with sawtooth potentials*, Phys. Rev. E **94**, 052140 (2016), https://doi.org/10.1103/PhysRevE.94.052140 (Section II; Section IV, Eqs. (18), (21)–(24), (26)–(28); Section V; Fig. 2).
- V. M. Rozenbaum, I. V. Shapochkina, Y. Teranishi, H. A. Witek and L. I. Trakhtenberg, *Extremely asymmetric sawtooth potential in the ratchet theory*, J. Chin. Chem. Soc. **70**, 209–218 (2023), https://doi.org/10.1002/jccs.202200400 (Section 4, Eqs. (12)–(14), the unnumbered low-frequency limit following Eq. (14), Fig. 4, and its reference [25]).
- Xinglang Zhang and Zhiqing Cui, *flashing-ratchet-resonance* repository at commit `b745916a45cb8220228d1ee2c61c942a67aa082b` (`README.md`, `proof.md`, `witness.py`, `blocks.py`, `limits.py`).
