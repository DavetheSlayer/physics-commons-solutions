# PC-91191: Exact Phase-Elimination Identity, Certified Sub-Regime Exclusions at $N = 2$, and One-Sided Takagi Phase Rigidity at $N = 2, 3$

**Classification:** Partial progress on PC-91191 (*Can temporal phase modulation improve optimal single-mode stimulated photon addition?*).

---

## 1. Setup and Statement of Main Results

In the proposers' formulation (Zhang & Cui, `DelicateNorman/stimulated-mode-loss`, commit `700f6b75`, Sections 1, 26, and 29), an excited two-level emitter couples resonantly to a single chiral waveguide channel with no other loss, driven by $n = N - 1$ photons in unit envelope $f in L^2(0, infty)$ and projected onto the $N$-photon Fock state in unit envelope $h in L^2(0, infty)$. For $\mathbb K \in \{\mathbb R, \mathbb C\}$,
$$
P_N^{\mathbb K} = \sup_{\|f\|_2 = \|h\|_2 = 1,\; f,h \in L^2(0,\infty;\mathbb K)} |A_N(f, h)|^2.
$$
At $N = 2$, eliminating the incident photon via Cauchy-Schwarz (proposers' Section 26) and changing variables to $v = e^{-r} \in [0, 1]$ with $Y(v) = \int_0^v \overline{Q(s)}\,ds$ ($Y(0) = 0$, $Y(1) = T$, $\|Y'\|_2 = 1$) yields
$$
P_2^{\mathbb K} = \sup_{Y \in H^1(0,1;\mathbb K),\; Y(0)=0,\; \|Y'\|_2=1} J_2[Y], \qquad J_2[Y] := 2\,\Phi[Y],
$$
$$
\Phi[Y] := \int_0^1 \left| T Y'(v) - \frac{Y(v)(T - Y(v))}{v} \right|^2 dv.
$$
From the proposers' degree-6 rational polynomial $Q(v) = 1000 + 2550 v + 2377 v^2 + 2287 v^3 + 1134 v^4 - 655 v^5 - 2626 v^6$ (Section 29), we have the certified exact lower bound
$$
P_2^{\mathbb R} \ge \frac{47742758341640670156872436743}{47907034792293775715455511946} > \frac{99657}{100000} =: P_2^{\mathrm{lb}}.
$$

Whenever $T = Y(1) \neq 0$, multiplying $Y$ by a constant unit phase leaves $J_2[Y]$ invariant and rotates $T$ to $T > 0$. Writing $Y = u + i w$ with real $u, w \in H^1(0,1)$, we have $u(0) = 0$, $u(1) = T > 0$, and $w \in H_0^1(0, 1)$. Decompose
$$
u(v) = T v + \eta(v), \qquad \eta \in H_0^1(0, 1),
$$
and set $\gamma^2 := \|\eta'\|_2^2$, $\alpha^2 := \|u'\|_2^2 = T^2 + \gamma^2$, and $\beta^2 := \|w'\|_2^2$, so that $\alpha^2 + \beta^2 = T^2 + \gamma^2 + \beta^2 = 1$.

We prove five unconditional theorems and an Exact Conditional Reduction Theorem:

- **Theorem 1 (Exact Elimination of $w'$ and Barta Quartic Bound at $N = 2$).**
  For every $u = T v + \eta$ ($\eta \in H_0^1(0,1)$) and $w \in H_0^1(0,1)$,
  $$
  \Phi[u + i w] = \Phi_{\mathrm{real}}[u] + T^2 \beta^2 + \mathcal B(T, \eta, w) + I_4(w),
  $$
  where
  $$
  \Phi_{\mathrm{real}}[u] = T^2 \alpha^2 - \frac{1}{3} T^4 + \int_0^1 \frac{u^4 - \frac{4}{3} T u^3}{v^2}\,dv \le \frac{1}{2} P_2^{\mathbb R} \alpha^4,
  $$
  $$
  \mathcal B(T, \eta, w) = \int_0^1 \frac{w(v)^2}{v}\left[-2 T^2(2 - v) + 4 T\big(\eta(v) - \eta'(v)\big) + 2\frac{\eta(v)^2}{v}\right] dv,
  \qquad
  I_4(w) = \int_0^1 \frac{w(v)^4}{v^2}\,dv.
  $$
  Moreover, $I_4(w) \le \frac{1}{5}\beta^4$ for all $w \in H_0^1(0,1)$ (certified by an explicit degree-5 Barta polynomial). In particular, if $T = 0$, then $J_2[Y] = 2\int_0^1 |Y|^4/v^2\,dv \le \frac{2}{5} < P_2^{\mathbb R}$.

- **Theorem 2 (Parameter-Free 1D Picone Spectral Bound on $\mathcal B$).**
  For all $T \ge 0$, $\eta, w \in H_0^1(0,1)$,
  $$
  \mathcal B(T, \eta, w) \le \beta^2 Q_0(\eta) \le \frac{32}{25}\beta^2 \gamma^2,
  $$
  where $Q_0(\eta) := \int_0^1 \left[\frac{2(1-v)}{2-v}(\eta')^2 + \left(-\frac{2}{(2-v)^2} + \frac{2(1-v)}{2-v} + \frac{2(1-v)}{v}\right)\eta^2\right] dv$. An elementary 2-line bound already gives $Q_0(\eta) \le \frac{47}{30}\gamma^2$; an explicit degree-7 rational Picone polynomial certified via 1D Bernstein coefficients sharpens this to $C = \frac{32}{25} = 1.28$ (within $2.4\%$ of the numerical top eigenvalue $\approx 1.2498$).

- **Theorem 3 (Unconditional Large-Phase and Small-Deviation Exclusions at $N = 2$).**
  Every complex pulse $Y = u + i w$ with $\beta > 0$ satisfies $J_2[Y] < P_2^{\mathbb R}$ strictly in each of the following regimes:
  1. **Zero endpoint:** $T = 0$ ($J_2[Y] \le \frac{2}{5} < P_2^{\mathbb R}$).
  2. **Large phase (unconditional):** $\beta^2 \ge \frac{49}{100}$ (in particular every pulse with at least half its $L^2$ energy in the imaginary component, $\beta^2 \ge \frac{1}{2}$).
  3. **$\gamma$-dependent phase exclusion:** $\left(\frac{4}{5} - \frac{1}{2} P_2^{\mathrm{lb}}\right)\beta^2 > (1 - P_2^{\mathrm{lb}})\alpha^2 + \frac{7}{25}\gamma^2$ (for example, whenever $\gamma^2 \le \frac{1}{5}\alpha^2$ and $\beta^2 \ge \frac{1}{5}$).
  4. **All-$\beta$ small-deviation exclusion:** $\gamma^2 \le \frac{1}{25}\alpha^2$ (i.e., $T \ge \frac{\sqrt{24}}{5}\alpha$), for **every** $\beta \in [0, 1]$, via an exact 5-term expansion proving $\Phi_{\mathrm{real}}[u] \le \frac{13589}{28125}\alpha^4 < \frac{97}{200}\alpha^4 < \frac{1}{2} P_2^{\mathrm{lb}}\alpha^4$.

- **Theorem 4 (Obstruction to Pointwise Dominance at $N = 2$ and Exact Conditional Reduction).**
  The naive pointwise comparison $\Phi[u + i w] \le \Phi_{\mathrm{real}}[u/\alpha]$ is **false** globally: at the linear real part $u(v) = \alpha v$ ($T = \alpha, \eta = 0$), adding the oscillatory imaginary mode $w(v) = \epsilon v^2(1-v)^2(1-2v)$ strictly increases $J_2[u + i w]$ above $J_2[u/\alpha] = \frac{2}{3}$. Consequently, resolving $P_2^{\mathbb C} = P_2^{\mathbb R}$ reduces unconditionally to ruling out the compact interior corner
  $$
  0 < \beta^2 < \frac{49}{100}, \qquad \gamma^2 > \frac{1}{25}\alpha^2, \qquad \left(\frac{4}{5} - \frac{1}{2} P_2^{\mathbb R}\right)\beta^2 \le (1 - P_2^{\mathbb R})\alpha^2 + \frac{7}{25}\gamma^2.
  $$

- **Theorem 5 (Exact One-Sided Phase Rigidity at $N = 2, 3$ via Takagi Factorization and All-$N$ Hessian Decoupling).**
  1. **At $N = 3$ for any fixed real target mode $h \in L^2(0, \infty; \mathbb R)$:** $A_3(f, h) = \langle \bar f, K_h f \rangle$ is a complex-symmetric quadratic form with real-symmetric Hilbert-Schmidt kernel $K_h$. By the spectral/Takagi theorem,
     $$
     \sup_{\|f\|_2 = 1,\; f \in \mathbb C} |A_3(f, h)|^2 = \sup_{\|f\|_2 = 1,\; f \in \mathbb R} |A_3(f, h)|^2.
     $$
     Thus temporal phase modulation of the two-photon input pulse cannot improve fidelity for any real target mode.
  2. **At $N = 2$ for any fixed real input mode $f \in L^2(0, \infty; \mathbb R)$:** $A_2(f, h) = \langle h, K_f \bar h \rangle$ is conjugate-quadratic with real-symmetric kernel $K_f$, giving
     $$
     \sup_{\|h\|_2 = 1,\; h \in \mathbb C} |A_2(f, h)|^2 = \sup_{\|h\|_2 = 1,\; h \in \mathbb R} |A_2(f, h)|^2.
     $$
  3. **For all $N \ge 2$:** By conjugation symmetry $A_N(\bar f, \bar h) = \overline{A_N(f, h)}$, the fidelity $|A_N(f_* + i\epsilon\delta f, h_* + i\epsilon\delta h)|^2$ is even in $\epsilon$ at every real pair $(f_*, h_*)$, so the second variation decouples orthogonally into real and imaginary blocks with zero cross-term and an exact 2-dimensional constant-phase kernel.

---

## 2. Proof of Theorem 1 (Exact Elimination of $w'$ and Barta Bound)

### 2.1 Exact Integration-by-Parts Identity
For $Y = u + i w$ with $u(0) = w(0) = w(1) = 0$ and $u(1) = T > 0$,
$$
Y(T - Y) = (u + i w)(T - u - i w) = \big(u(T - u) + w^2\big) + i w(T - 2 u),
$$
so $\Phi[u + i w] = \int_0^1 (\mathrm{Re}^2 + \mathrm{Im}^2)\,dv$ where
$$
\mathrm{Re} = T u' - \frac{u(T - u)}{v} - \frac{w^2}{v}, \qquad \mathrm{Im} = T w' - \frac{w(T - 2 u)}{v}.
$$
Expanding $\mathrm{Re}^2$ gives
$$
\int_0^1 \mathrm{Re}^2\,dv = \Phi_{\mathrm{real}}[u] + \int_0^1 \left(-2 T \frac{u'}{v} + 2\frac{T u - u^2}{v^2}\right) w^2\,dv + \int_0^1 \frac{w^4}{v^2}\,dv.
$$
For $\Phi_{\mathrm{real}}[u]$, integrating $-2 T^2 \int_0^1 \frac{u u'}{v}\,dv = -T^4 - T^2 \int_0^1 \frac{u^2}{v^2}\,dv$ and $2 T \int_0^1 \frac{u^2 u'}{v}\,dv = \frac{2}{3} T^4 + \frac{2}{3} T \int_0^1 \frac{u^3}{v^2}\,dv$ cancels the $T^2 u^2/v^2$ term identically and yields
$$
\Phi_{\mathrm{real}}[u] = T^2 \alpha^2 - \frac{1}{3} T^4 + \int_0^1 \frac{u^4 - \frac{4}{3} T u^3}{v^2}\,dv.
$$
(For $u \in H^1(0,1)$ with $u(0) = 0$, $|u(v)| \le \|u'\|_2 \sqrt{v}$ and similarly $|w(v)| \le \beta \sqrt{v(1-v)}$, so all boundary terms at $v = 0$ and $v = 1$ vanish on smooth approximations and extend by density in $H^1$.)

Expanding $\mathrm{Im}^2$ gives
$$
\int_0^1 \mathrm{Im}^2\,dv = T^2 \beta^2 - 2 T \int_0^1 w w' \frac{T - 2 u}{v}\,dv + \int_0^1 \frac{(T - 2 u)^2}{v^2} w^2\,dv.
$$
Integrating $-2 T w w' \frac{T - 2 u}{v} = -T (w^2)' \frac{T - 2 u}{v}$ by parts (boundary terms vanish since $w(0) = w(1) = 0$ and $w(v)^2/v \to 0$ as $v \to 0^+$):
$$
-2 T \int_0^1 w w' \frac{T - 2 u}{v}\,dv = T \int_0^1 w^2 \left(\frac{-2 u'}{v} - \frac{T - 2 u}{v^2}\right) dv.
$$
Summing all $w^2$ coefficients from $\mathrm{Re}^2$ and $\mathrm{Im}^2$:
$$
\left(-2 T \frac{u'}{v} + 2\frac{T u - u^2}{v^2}\right) + \left(-2 T \frac{u'}{v} - \frac{T^2 - 2 T u}{v^2}\right) + \frac{T^2 - 4 T u + 4 u^2}{v^2} = -4 T \frac{u'}{v} + 2\frac{u^2}{v^2}.
$$
Both $T^2/v^2$ and $T u/v^2$ cancel identically! Substituting $u = T v + \eta$ and $u' = T + \eta'$:
$$
-4 T \frac{T + \eta'}{v} + 2\frac{T^2 v^2 + 2 T v \eta + \eta^2}{v^2} = \frac{1}{v}\left[-2 T^2(2 - v) + 4 T(\eta - \eta') + 2\frac{\eta^2}{v}\right].
$$
This proves the exact identity $\Phi[u + i w] = \Phi_{\mathrm{real}}[u] + T^2 \beta^2 + \mathcal B(T, \eta, w) + I_4(w)$. By homogeneity of degree $4$ of $\Phi_{\mathrm{real}}$, $\Phi_{\mathrm{real}}[u] = \alpha^4 \Phi_{\mathrm{real}}[u/\alpha] \le \frac{1}{2} P_2^{\mathbb R} \alpha^4$.

### 2.2 Exact Barta Certificate for $I_4(w) \le \frac{1}{5} \beta^4$
For any $w \in H_0^1(0, 1)$, Cauchy-Schwarz gives $|w(v)|^2 \le v \int_0^v (w')^2$ and $|w(v)|^2 \le (1 - v)\int_v^1 (w')^2$, hence
$$
\frac{w(v)^2}{v(1 - v)} \le \int_0^v (w')^2 + \int_v^1 (w')^2 = \beta^2 \implies w(v)^2 \le \beta^2 v(1 - v).
$$
Therefore
$$
I_4(w) = \int_0^1 \frac{w(v)^2}{v^2} w(v)^2\,dv \le \beta^2 \int_0^1 \frac{1 - v}{v} w(v)^2\,dv.
$$
Define $\phi_0(v) := v(1 - v) P_0(v)$ with
$$
P_0(v) := 1 - \frac{3}{2} v + \frac{6}{5} v^2 - \frac{2}{5} v^3.
$$
All four degree-3 Bernstein coefficients of $P_0$ on $[0, 1]$ are strictly positive (Certificate `P05`), so $\phi_0 > 0$ on $(0, 1)$. Direct differentiation yields
$$
-\phi_0''(v) - 5 \frac{1 - v}{v} \phi_0(v) = v\left(2 v^4 - 10 v^3 + \frac{27}{2} v^2 - \frac{34}{5} v + \frac{13}{10}\right).
$$
All degree-10 Bernstein coefficients of the quartic factor on $[0, 1]$ are nonnegative (Certificate `P05`). By Picone's identity,
$$
\int_0^1 (w')^2\,dv - 5 \int_0^1 \frac{1 - v}{v} w^2\,dv = \int_0^1 \left(w' - \frac{\phi_0'}{\phi_0} w\right)^2 dv + \int_0^1 \frac{-\phi_0'' - 5\frac{1-v}{v}\phi_0}{\phi_0} w^2\,dv \ge 0,
$$
so $\int_0^1 \frac{1-v}{v} w^2\,dv \le \frac{1}{5}\beta^2$ and $I_4(w) \le \frac{1}{5}\beta^4$.

Finally, if $T = 0$, then $u, w \in H_0^1(0,1)$ with $\|u'\|_2^2 + \|w'\|_2^2 = 1$, so $|Y(v)|^2 = u(v)^2 + w(v)^2 \le v(1 - v)$ and
$$
J_2[Y] = 2\int_0^1 \frac{|Y|^4}{v^2}\,dv \le 2\int_0^1 \frac{1 - v}{v}(u^2 + w^2)\,dv \le \frac{2}{5}(\|u'\|_2^2 + \|w'\|_2^2) = \frac{2}{5} < P_2^{\mathrm{lb}} < P_2^{\mathbb R}. \qquad \square
$$

---

## 3. Proof of Theorem 2 (Parameter-Free 1D Picone Bound on $\mathcal B$)

Pointwise AM-GM gives, for every $v \in (0, 1)$,
$$
-2 T^2(2 - v) + 4 T(\eta - \eta') = \frac{2}{2 - v}(\eta - \eta')^2 - 2(2 - v)\left(T - \frac{\eta - \eta'}{2 - v}\right)^2 \le \frac{2}{2 - v}(\eta - \eta')^2.
$$
Using the universal envelope $\frac{w(v)^2}{\beta^2 v} \le 1 - v$ on the nonnegative integrand yields
$$
\mathcal B(T, \eta, w) \le \beta^2 \int_0^1 \left[a_0(v)(\eta - \eta')^2 + 2\frac{1 - v}{v}\eta^2\right] dv, \qquad a_0(v) := \frac{2(1 - v)}{2 - v}.
$$
**Elementary 2-line bound:** Since $0 \le a_0(v) \le 1$ and $\int_0^1 \eta \eta'\,dv = 0$,
$$
\int_0^1 a_0(v)(\eta - \eta')^2\,dv \le \int_0^1 (\eta')^2\,dv + \int_0^1 \eta^2\,dv \le \left(1 + \frac{1}{6}\right)\gamma^2,
$$
where $\int_0^1 \eta^2\,dv \le \gamma^2 \int_0^1 v(1-v)\,dv = \frac{1}{6}\gamma^2$. Together with $2\int_0^1 \frac{1-v}{v}\eta^2\,dv \le \frac{2}{5}\gamma^2$ (Theorem 1), this gives $Q_0(\eta) \le \left(1 + \frac{1}{6} + \frac{2}{5}\right)\gamma^2 = \frac{47}{30}\gamma^2$ (Certificate `P09`).

**Sharp 1D Picone bound $Q_0(\eta) \le \frac{32}{25}\gamma^2$:** Integrating $-2 a_0(v) \eta \eta' = -a_0(v)(\eta^2)'$ by parts gives
$$
Q_0(\eta) = \int_0^1 \Big[a_0(v)(\eta')^2 + q_0(v)\eta^2\Big] dv, \qquad q_0(v) := a_0'(v) + a_0(v) + 2\frac{1 - v}{v} = -\frac{2}{(2 - v)^2} + \frac{2(1 - v)}{2 - v} + \frac{2(1 - v)}{v}.
$$
For $C = \frac{32}{25}$, let $p_0(v) := C - a_0(v) = \frac{(2C - 2) + (2 - C)v}{2 - v} > 0$ on $[0, 1]$, and define $\phi(v) := v P_7(v)$ with
$$
P_7(v) = 1 - \frac{4479}{1000} v + \frac{2733}{250} v^2 - \frac{1863}{100} v^3 + \frac{22587}{1000} v^4 - \frac{18283}{1000} v^5 + \frac{8707}{1000} v^6 - \frac{73}{40} v^7.
$$
Every degree-17 Bernstein coefficient of $P_7$ on $[0, 1]$ is strictly positive, so $\phi > 0$ on $(0, 1]$, and every elevated Bernstein coefficient of the cleared numerator
$$
L_{\mathrm{num}}(v) := (2 - v)^3 \Big[-(p_0(v)\phi'(v))' - q_0(v)\phi(v)\Big]
$$
is strictly positive on $[0, 1]$ (Certificate `P11`). By Picone's identity (since $\eta(0) = \eta(1) = 0$, no boundary term arises at $v = 1$ even though $\phi(1) > 0$),
$$
C \gamma^2 - Q_0(\eta) = \int_0^1 p_0(v)\left(\eta' - \frac{\phi'}{\phi}\eta\right)^2 dv + \int_0^1 \frac{-(p_0\phi')' - q_0\phi}{\phi}\eta^2\,dv \ge 0. \qquad \square
$$

---

## 4. Proof of Theorems 3 and 4 (Sub-Regime Exclusions & Obstruction)

### 4.1 Large-Phase and $\gamma$-Dependent Exclusions
Combining Theorems 1 and 2 with $C = \frac{32}{25}$, $\alpha^2 = 1 - \beta^2 = T^2 + \gamma^2$, and $\Phi_{\mathrm{real}}[u] \le \frac{1}{2} P_2^{\mathbb R} \alpha^4$:
$$
\Phi[u + i w] - \frac{1}{2} P_2^{\mathbb R} \le \beta^2\left[(1 - P_2^{\mathbb R})\alpha^2 + (C - 1)\gamma^2 - \left(\frac{4}{5} - \frac{1}{2} P_2^{\mathbb R}\right)\beta^2\right].
$$
Since $P_2^{\mathbb R} > P_2^{\mathrm{lb}} = \frac{99657}{100000}$, this immediately yields Part 3 of Theorem 3. Using $\gamma^2 \le \alpha^2 = 1 - \beta^2$ gives
$$
\Phi[u + i w] - \frac{1}{2} P_2^{\mathbb R} \le \beta^2\left[(C - P_2^{\mathrm{lb}}) - \left(C - \frac{1}{5} - \frac{1}{2} P_2^{\mathrm{lb}}\right)\beta^2\right],
$$
which is strictly negative for all $\beta^2 \ge \frac{C - P_2^{\mathrm{lb}}}{C - \frac{1}{5} - \frac{1}{2} P_2^{\mathrm{lb}}} < \frac{49}{100} < \frac{1}{2}$ (Certificate `P12`).

### 4.2 All-$\beta$ Small-Deviation Exclusion ($\gamma^2 \le \frac{1}{25}\alpha^2$)
Rescale to $\alpha = 1$, so $T^2 + \gamma^2 = 1$ with $\gamma \le \frac{1}{5}$ and $T^2 \ge \frac{24}{25}$. Expanding $(T v + \eta)^4 - \frac{4}{3} T(T v + \eta)^3$ identically (Certificate `P14`) and dividing by $v^2$:
$$
\Phi_{\mathrm{real}}[u] = T^2 - \frac{2}{3} T^4 - 4 T^3 \int_0^1 (1 - v)\eta\,dv + 2 T^2 \int_0^1 \frac{3v - 2}{v}\eta^2\,dv + 4 T \int_0^1 \frac{v - \frac{1}{3}}{v^2}\eta^3\,dv + I_4(\eta).
$$
Bounding each term elementarily for $\gamma \le \frac{1}{5}$ and $T^2 \in [\frac{24}{25}, 1]$:
1. Since $t \mapsto t - \frac{2}{3} t^2$ is decreasing on $[\frac{3}{4}, 1]$, $T^2 - \frac{2}{3} T^4 \le \frac{24}{25} - \frac{2}{3}\left(\frac{24}{25}\right)^2 = \frac{216}{625}$.
2. Integrating by parts with $\int_0^1 \eta' = 0$, $\int_0^1 (1 - v)\eta\,dv = \int_0^1 (v - \frac{v^2}{2} - \frac{1}{3})\eta'\,dv$. Since $\|v - \frac{v^2}{2} - \frac{1}{3}\|_2^2 = \frac{1}{45}$ (Certificate `P15`) and $\frac{1}{\sqrt{45}} < \frac{3}{20}$, $|4 T^3 \int_0^1 (1 - v)\eta\,dv| \le 4\cdot \frac{1}{5}\cdot \frac{3}{20} = \frac{3}{25}$.
3. Since $3v - 2 \le 0$ on $[0, \frac{2}{3}]$ and $\frac{3v - 2}{v} \le 1$, $\eta(v)^2 \le \gamma^2(1 - v)$ on $[\frac{2}{3}, 1]$, $2 T^2 \int_0^1 \frac{3v - 2}{v}\eta^2\,dv \le 2\gamma^2 \int_{2/3}^1 (1 - v)\,dv = \frac{1}{9}\gamma^2 \le \frac{1}{225}$.
4. By Cauchy-Schwarz, $\left|\int_0^1 \frac{v - 1/3}{v^2}\eta^3\,dv\right| \le \sqrt{I_4(\eta)}\sqrt{\int_0^1 \frac{(v - 1/3)^2}{v^2}\eta^2\,dv}$. Using $\frac{(v - 1/3)^2}{v^2} = \frac{1}{9 v^2} - \frac{2}{3v} + 1 \le \frac{1}{9 v^2} + 1$, Hardy's inequality $\int_0^1 \frac{\eta^2}{v^2} \le 4\gamma^2$, and Poincaré's bound $\int_0^1 \eta^2 \le \frac{1}{6}\gamma^2$, the second factor is $\le \left(\frac{4}{9} + \frac{1}{6}\right)\gamma^2 = \frac{11}{18}\gamma^2$. Since $\sqrt{\frac{1}{5}\cdot\frac{11}{18}} < \frac{2}{5}$, the cubic term is $\le 4\cdot\frac{2}{5}\cdot\frac{1}{125} = \frac{8}{625}$.
5. $I_4(\eta) \le \frac{1}{5}\gamma^4 \le \frac{1}{3125}$.

Summing all five bounds gives $\Phi_{\mathrm{real}}[u] \le \frac{13589}{28125} < \frac{97}{200}$ (Certificate `P16`). Substituting $\Phi_{\mathrm{real}}[u] \le \frac{97}{200}\alpha^4$ and $T^2 + \frac{32}{25}\gamma^2 \le \left(1 + \frac{7}{25}\cdot\frac{1}{25}\right)\alpha^2 = \frac{632}{625}\alpha^2$ into Theorem 1 yields
$$
\Phi[u + i w] \le \frac{97}{200}(1 - x)^2 + \frac{632}{625} x(1 - x) + \frac{1}{5} x^2, \qquad x = \beta^2 \in [0, 1].
$$
This strictly concave quadratic achieves its global maximum strictly below $\frac{1}{2} P_2^{\mathrm{lb}}$ (Certificate `P17`), proving $J_2[Y] < P_2^{\mathbb R}$ for **every** $\beta \in [0, 1]$ whenever $\gamma^2 \le \frac{1}{25}\alpha^2$.

### 4.3 Obstruction to Pointwise Dominance (Theorem 4)
At $u(v) = \alpha v$ ($T = \alpha, \eta = 0$), $\Phi_{\mathrm{real}}[v] = \frac{1}{3}$. For $w_0(v) = v^2(1 - v)^2(1 - 2v) \in H_0^1(0, 1)$, exact rational evaluation (Control `N07`) shows $1 + \mathcal B(1, 0, w_0)/\|w_0'\|_2^2 > \frac{2}{3} = 2\Phi_{\mathrm{real}}[v]$. Setting $w = \epsilon w_0 / \|w_0'\|_2$ with $\alpha = \sqrt{1 - \epsilon^2}$ gives
$$
\Phi[\alpha v + i w] = \frac{1}{3} + \epsilon^2\left(1 + \frac{\mathcal B(1, 0, w_0)}{\|w_0'\|_2^2} - \frac{2}{3}\right) + O(\epsilon^4) > \frac{1}{3} = \Phi_{\mathrm{real}}[v]
$$
for all sufficiently small $\epsilon > 0$. Thus any complete proof of $P_2^{\mathbb C} = P_2^{\mathbb R}$ must distinguish the global real optimum from generic real shapes such as $u(v) = \alpha v$. $\square$

---

## 5. Proof of Theorem 5 (Takagi One-Sided Phase Rigidity at $N = 2, 3$ and All-$N$ Decoupling)

### 5.1 One-Sided Phase Rigidity at $N = 3$ (Real Target $h$) and $N = 2$ (Real Input $f$)
From the proposers' scalar definition (Section 1, Eq. (1)), $A_N(f, h)$ is a continuous homogeneous polynomial of degree $N - 1$ in $f$ and conjugate-homogeneous of degree $N$ in $h$ (Equivalently, in Section 29's polynomial representation, $A_N(P, Q)$ is homogeneous of degree $N - 1$ in $P$ and degree $N$ in $\bar Q$).

- **Case $N = 3$, real $h \in L^2(0, \infty; \mathbb R)$:** $A_3(f, h)$ is a continuous complex-quadratic form in $f$:
  $$
  A_3(f, h) = \langle \bar f, K_h f \rangle = \iint_{(0,\infty)^2} K_h(s, t) f(s) f(t)\,ds\,dt,
  $$
  where the symmetrized kernel $K_h(s, t) = K_h(t, s)$ is **real-valued** and Hilbert-Schmidt (explicitly, $A_3(f, h) = z^2 B_0 + \frac{2}{3} z B_1 + \frac{2}{9} B_2$ with real $h$ produces a sum of rank-1 and Volterra-type integral kernels in $f(s) f(t)$ with real coefficients; exact quadratic homogeneity and parallelogram identity are verified in Certificates `P18`–`P19`). Hence $K_h$ is a compact self-adjoint operator on $L^2(0, \infty; \mathbb R)$ (and extends to a real-symmetric compact operator on $L^2(0, \infty; \mathbb C)$). By the spectral theorem, $K_h$ admits a real orthonormal eigenbasis $\{e_k\}$ with real eigenvalues $\lambda_k$, so for any complex unit vector $f = \sum_k c_k e_k$ ($\sum |c_k|^2 = 1$),
  $$
  |A_3(f, h)| = \left|\sum_k \lambda_k c_k^2\right| \le \sum_k |\lambda_k| |c_k|^2 \le \sup_k |\lambda_k| = \sup_{\|r\|_2 = 1,\; r \in \mathbb R} |A_3(r, h)|.
  $$
  Squaring yields $\sup_{f \in \mathbb C} |A_3(f, h)|^2 = \sup_{f \in \mathbb R} |A_3(f, h)|^2$.

- **Case $N = 2$, real $f \in L^2(0, \infty; \mathbb R)$:** $A_2(f, h) = \langle h, K_f \bar h \rangle$ is a continuous real-symmetric quadratic form in $\bar h$ (Certificate `P20`), so the identical spectral argument gives $\sup_{h \in \mathbb C} |A_2(f, h)|^2 = \sup_{h \in \mathbb R} |A_2(f, h)|^2$.

*(Note: For $N \ge 4$, $A_N(f, h)$ is cubic or higher in $f$ and quartic or higher in $\bar h$, so Takagi reduction does not apply directly; see Control `N12`.)*

### 5.2 All-$N$ Real-Imaginary Decoupling
Because the defining ODE $a' = -\frac{q}{2} a - x f b$, $b' = \bar h a$ has real coefficients, complex conjugation yields $A_N(\bar f, \bar h) = \overline{A_N(f, h)}$ for all $N \ge 2$. Therefore, for any real pair $(f_*, h_*)$ and any real perturbations $(\delta f, \delta h)$,
$$
|A_N(f_* + i\epsilon\delta f, h_* + i\epsilon\delta h)|^2 = |A_N(f_* - i\epsilon\delta f, h_* - i\epsilon\delta h)|^2
$$
is an even function of $\epsilon$ (Certificate `P21`). Differentiating with respect to real and imaginary perturbation parameters at $\epsilon = 0$ shows that the mixed real-imaginary block of the Hessian of $|A_N|^2$ vanishes identically at every real pair $(f_*, h_*)$, while independent constant phases $(e^{i\theta_1} f_*, e^{i\theta_2} h_*)$ generate the exact 2-dimensional zero-mode kernel (Certificate `P22`). $\square$
