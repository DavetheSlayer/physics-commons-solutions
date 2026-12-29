# Partial Progress on PC-91219: Mixed Pulling Windows, High-Field Monotonicity, and a Restricted Inflection Barrier for Tethered Polymers

Revision 2 (2026-12-28) corrects the admissible range of the trial parameter in Theorem 1(4), Lemmas 1 and 2, and Theorem 3B, and narrows Theorems 3A and 3B; see `REVISIONS.md`. The thermodynamic reduction is taken from Zhang & Cui [ZC]; this package adds the certificates and the monotonicity arguments below.

## 1. Setup and Definitions

Consider $n$-edge nearest-neighbor self-avoiding walks (SAWs) $\omega = (\omega_0, \dots, \omega_n)$ in the upper half-plane $\mathbb{Z} \times \mathbb{Z}_{\ge 0}$ starting at $\omega_0 = (0,0)$. Write $H_j(\omega)$ for the vertical coordinate (height) of vertex $\omega_j$, and $V(\omega) = |\{1 \le j \le n : H_j(\omega) = 0\}|$ for the number of wall visits excluding the origin. For contact weight $a \ge 1$, dimensionless upward pulling force $f \ge 0$, and pulling location $t \in (0, 1/2)$, set
$$
Z_n(t, a, f) = \sum_{|\omega| = n} a^{V(\omega)} e^{f H_{\lfloor tn \rfloor}(\omega)}, \qquad
F_t(a, f) = \liminf_{n \to \infty} \frac{1}{n} \log Z_n(t, a, f).
$$
Let $\mathcal{M}_t$ be the set of $a \ge 1$ admitting a **mixed window**, i.e., a nonempty open interval of forces $f > 0$ throughout which
$$
F_t(a, f) > \max\{F_t(a, 0),\, F_t(1, f)\}.
$$
The open problem (PC-91219) asks whether there exists $t \in (0, 1/2)$ for which $\mathcal{M}_t$ is disconnected.

Let $\mu$ be the square-lattice connective constant, $c = \log \mu$, and define the standard single-mechanism free energies (with endpoint pulling for $P$):
$$
\kappa(a) = \lim_{n \to \infty} \frac{1}{n} \log \sum_{|\omega|=n} a^{V(\omega)}, \qquad
P(f) = \lim_{n \to \infty} \frac{1}{n} \log \sum_{|\omega|=n} e^{f H_n(\omega)}, \qquad
L(f) = P(f) - c, \qquad
R(x) = e^{P(\log x)} \quad (x \ge 1).
$$
Standard results (Beaton 2014 [B], Janse van Rensburg & Whittington 2016 [J, M], Bradly et al. 2019 [D]) establish that $P(0) = \kappa(1) = c$, both $\kappa(\log a)$ and $P(f)$ are convex and continuous, $\kappa(a) = c$ on $[1, a_c]$ and strictly increasing on $[a_c, \infty)$, $L(f) > 0$ for all $f > 0$, endpoint pulling with both weights has free energy $\max\{\kappa(a), P(f)\}$, and $F_t(1, f) = c + t L(f)$.

---

## 2. Theorem 1: Thermodynamic Reduction and Monotonicity-in-$\mu$ Criterion

We summarize and verify the exact thermodynamic reduction of Zhang & Cui (2026) [ZC] and state the exact algebraic dependence on $\mu$.

**Theorem 1 (Thermodynamic Reduction and Parameterized Ratio).**
1. For $a \le a_c$ and $f \ge 0$, $F_t(a, f) = c + t L(f)$, so $a \notin \mathcal{M}_t$.
2. For $a > a_c$, let $h = \kappa(a) - c > 0$ and let $g > 0$ be the unique solution to $L(g) = h$ (equivalently $e^{\kappa(a)} = R(e^g)$). Then the limit $F_t(a, f) = \lim_{n \to \infty} n^{-1} \log Z_n(t, a, f)$ exists and equals
   $$
   F_t(a, f) - c =
   \begin{cases}
   \max\{h,\, t L(f)\}, & 0 \le f \le 2g, \\
   \max\{t L(f),\, (1 - t) h + t L(f - g)\}, & f > 2g.
   \end{cases}
   $$
3. Consequently,
   $$
   a \in \mathcal{M}_t \quad \Longleftrightarrow \quad t < T(g) := \frac{L(g)}{L(2g)} = \frac{P(g) - \log \mu}{P(2g) - \log \mu}.
   $$
   Since $T$ is continuous on $(0, \infty)$, satisfies $0 < T(g) \le 1/2$, and $\lim_{g \to \infty} T(g) = 1/2$, there exists $t \in (0, 1/2)$ with $\mathcal{M}_t$ disconnected if and only if there exist $0 < g_1 < g_2$ with $T(g_1) > T(g_2)$.
4. For any trial constant $\nu \in (1, R(e^g))$, define the **parameterized ratio**
   $$
   T(g; \nu) := \frac{P(g) - \log \nu}{P(2g) - \log \nu},
   $$
   so that $T(g) = T(g; \mu)$. For any $0 < g_1 < g_2$, clearing positive denominators shows that the sign of $T(g_1; \nu) - T(g_2; \nu)$ is the sign of
   $$
   P(g_1) P(2g_2) - P(g_2) P(2g_1) - (\log \nu)\bigl((P(2g_2) - P(2g_1)) - (P(g_2) - P(g_1))\bigr).
   $$
   By convexity of $P$, $P(2g_2) - P(2g_1) > P(g_2) - P(g_1)$ for all $0 < g_1 < g_2$, so the numerator is strictly decreasing in $\nu$. Likewise, for positive rationals $L_1, U_1, U_2, L_2 > \nu$ with $R(e^{g_1}) > L_1$, $R(e^{2g_1}) \le U_1$, $R(e^{g_2}) \le U_2$, $R(e^{2g_2}) > L_2$, and $U_1 U_2 < L_1 L_2$, the certified difference
   $$
   \Delta(\nu) := \frac{\log(L_1 / \nu)}{\log(U_1 / \nu)} - \frac{\log(U_2 / \nu)}{\log(L_2 / \nu)}
   $$
   is strictly decreasing in its numerator as $\nu$ increases. Thus $\Delta(H) > 0$ implies that $\mu \le H$ forces $T(g_1) > T(g_2)$ and hence disconnected $\mathcal{M}_t$ for some $t \in (0, 1/2)$. Conversely, if $1 < \nu_0 < R(e^{g_1})$ and $T(g_1; \nu_0) < T(g_2; \nu_0)$, then $T(g_1; \nu) < T(g_2; \nu)$ for all $\nu_0 \le \nu < R(e^{g_1})$. (Here $P$ is strictly increasing on $[0, \infty)$: by convexity, for $0 < u < v$, $0 < L(u) \le \frac{u}{v} L(v) < L(v)$.) Thus both ratios are in the domain of their definition on this range.

*Proof sketch of Parts 1--4.* Parts 1--3 follow by splitting paths at the first wall return $m + j$ after $m = \lfloor tn \rfloor$ and distributing force $f = p + q$ across the outgoing arm of length $m$ and the reversed return arm of length $j$ (choosing $p = q = f/2$ for $f \le 2g$, and $q = g, p = f - g$ for $f > 2g$) for the upper bound, while matching the upper bound via unfolded arms of lengths $m = \lfloor tn \rfloor$ and $j = \lfloor rn \rfloor$ (with $r = t P'(f-g)/P'(g) < 1 - t$ at differentiability points, extended to corners by uniform Lipschitz continuity in $(\log a, f)$), or via Bradly et al.'s symmetric lower bound $2t L(f/2) + (1-2t)h$ at $f = 2g^+$ for sufficiency of $t < T(g)$ [ZC, sections 3--11]. Part 4 is an exact algebraic identity after clearing positive denominators, using convexity of $P$ to guarantee $(P(2g_2) - P(2g_1)) - (P(g_2) - P(g_1)) > 0$ (strict because $P(g) > P(0)$ for $g > 0$ and $P$ is nondecreasing with $P(g) \sim g$). $\square$

---

## 3. Exact Rational Enclosure Tools

### 3.1 Symmetry-Reduced Irreducible Bridges (Lower Bounds on $R(x)$)

A nonempty vertical bridge of length $n$ and height $h$ starts at $(0,0)$, has $H_j \ge 1$ for $1 \le j \le n$, and $H_n = \max_j H_j = h$. It is **irreducible** if no horizontal cut $(j, j+1)$ ($1 \le j < h$) is crossed exactly once. Unique factorization of bridges into irreducibles implies that for any finite subset of irreducible bridge counts $i_{n,h}$ and any $x \ge 1, L > 0$,
$$
\sum_{n \le N,\, h} i_{n,h} x^h L^{-n} > 1 \quad \Longrightarrow \quad R(x) > L.
$$
**Exact horizontal reflection symmetry:** The single-step vertical walk $(n, h) = (1, 1)$ is the unique pure-vertical irreducible bridge (any pure-vertical bridge with $h \ge 2$ crosses every intermediate cut once and is reducible). Every other irreducible bridge has at least one horizontal step; reflecting East $\leftrightarrow$ West pairs them bijectively, so restricting the first horizontal step to East ($+1$) enumerates exactly half of all irreducible bridges with $n \ge 2$. In `verify_certificate.py`, we enumerate all $1{,}051{,}501$ irreducible bridges of length $n \le 20$ from scratch in pure Python (65 nonzero $(n, h)$ entries) and independently cross-check the symmetry-reduced enumerator against an unreduced enumerator at $N = 10$ (exact agreement on all 17 entries).

### 3.2 Symmetry-Reduced Finite-Memory Automata (Upper Bounds on $R(x)$)

Every SAW of length $\ge h$ has every consecutive $h$-step subword self-avoiding. Let $S_h$ be the set of $(h-1)$-step SAW words, and let $M_h(x)$ be the nonnegative transfer matrix indexed by $S_h$ whose directed edges are valid $h$-step SAW words $w$ from prefix $w[:-1]$ to suffix $w[1:]$, weighted by $w(E) = w(W) = 1$, $w(N) = x$, $w(S) = x^{-1}$.

**Exact quotient by horizontal reflection:** Reflection $\sigma: (E \leftrightarrow W, N \mapsto N, S \mapsto S)$ is an automorphism of the directed graph preserving every edge weight. Partition $S_h$ into $\sigma$-orbits by choosing the canonical representative whose first horizontal step (if any) is $E$. For each canonical $(h-1)$-state $u$, include all valid single-step continuations $d \in \{E, N, W, S\}$ pointing to $\operatorname{canon}(u[1:] + d)$ (for the two pure-vertical states, both $E$ and $W$ are included and map to the same canonical target with multiplicity 2). Let $M_h^{\mathrm{sym}}(x)$ be the resulting quotient matrix. If $x = p/q$ in lowest terms, $A = pq M_h^{\mathrm{sym}}(x)$ has integer weights $(pq, p^2, pq, q^2)$. If an integer iterate $v = A^j \mathbf{1}$ satisfies
$$
A v \le pq U v \qquad \text{entrywise},
$$
then lifting $\tilde v(w) := v(\operatorname{canon}(w))$ gives $pq M_h(x) \tilde v \le pq U \tilde v$ entrywise on the full automaton, hence $R(x) \le U$ (valid even in the presence of trapped dead-end states with $v_i = (Av)_i = 0$). At $h = 8$ this gives $1{,}087$ states and $2{,}961$ edges; at $h = 10$ it gives $8{,}135$ states and $22{,}053$ edges. We cross-check $M_6^{\mathrm{sym}}(3)$ against the unreduced $M_6(3)$ in `verify_certificate.py` and obtain identical certified bounds.

### 3.3 Elementary Two-Sided Bounds $M(x) \le R(x) \le N(x)$

For all $x \ge 1$,
$$
M(x) := \frac{1}{2}\left(x + 1 + \sqrt{x^2 + 6x + 1}\right) \le R(x) \le N(x) := \frac{1}{2}\left(w(x) + \sqrt{w(x)^2 - 12}\right),
$$
where $w(x) = x + 2 + x^{-1}$ [ZC, section 18]. Moreover:
- For all $x \ge 1$: $M(x) > x + 2 - \frac{2}{x}$. Indeed $(x + 3 - 4/x)^2 = x^2 + 6x + 1 - \frac{24}{x} + \frac{16}{x^2} < x^2 + 6x + 1$ for $x \ge 1$, so $\sqrt{x^2 + 6x + 1} > x + 3 - 4/x$.
- For all $x > 1$: $N(x) < x + 2$. Indeed $(x + 2 + 1/x)^2 - 12 < (x + 2 - 1/x)^2 \iff 4(x + 2)/x < 12 \iff x > 1$.

---

## 4. Theorem 2: Improved Conditional Disconnection Theorem

**Theorem 2 (Improved Conditional Disconnection).**
1. At the calibrations $x_1 = e^{g_1} = 27/10$ and $x_2 = e^{g_2} = 3$, the symmetry-reduced $N \le 20$ irreducible bridge renewal sums and $h = 10$ finite-memory integer matrix inequalities certify:
   $$
   R\left(\frac{27}{10}\right) > 4.346111, \quad
   R\left(\frac{729}{100}\right) \le 9.094131, \quad
   R(3) \le 4.663117, \quad
   R(9) > 10.832335.
   $$
   These satisfy $U_1 U_2 < L_1 L_2$, and at $H = 2.6428 = 6607/2500$ with rational separator $t = 20023/49743 \in (0, 1/2)$,
   $$
   L_1^{49743} > U_1^{20023} H^{29720} \qquad \text{and} \qquad U_2^{49743} < L_2^{20023} H^{29720}.
   $$
   Consequently, by Theorem 1(4),
   $$
   \mu \le 2.6428 \quad \Longrightarrow \quad T\left(\log\frac{27}{10}\right) > T(\log 3) \quad \Longrightarrow \quad \exists\, t \in (0, 1/2) \text{ with } \mathcal{M}_t \text{ disconnected}.
   $$
   This improves the conditional threshold of Zhang & Cui [ZC] from $\mu \le 2.6413$ to $\mu \le 2.6428$ ($+0.0015$, closing roughly $70\%$ of the gap to the seven-point grid ceiling $2.6445$ in Theorem 3B).
2. At $(9/4, 7/2)$, the same pure-Python $N \le 20$ and $h = 10$ tools certify $R(9/4) > 3.868515$, $R(81/16) \le 6.811725$, $R(7/2) \le 5.188579$, $R(49/4) > 14.118342$, which imply
   $$
   2.6372 \le \mu \le 2.6389 \quad \Longrightarrow \quad \mathcal{M}_{48/119} \text{ is disconnected}.
   $$

*Proof.* Every bound and integer power inequality is verified in `verify_certificate.py` using exact `Fraction` and `int` arithmetic with zero floating-point operations. $\square$

---

## 5. Theorem 3: High-Field Monotonicity Tail and Restricted Inflection Barrier

### 5.1 Affine Convexity Criterion for Continuum Monotonicity of $T(g; \nu)$

Since $P(g)$ is convex on $[0, \infty)$ and $1$-Lipschitz ($0 \le H_n \le n$), its one-sided derivatives satisfy $0 < P'_-(g) \le P'_+(g) \le 1$ for all $g > 0$ and are nondecreasing. For any $\nu > 1$ with $c = \log \nu < P(g_a)$, $T(g; \nu) = \frac{P(g) - c}{P(2g) - c}$ is locally Lipschitz on $[g_a, g_b]$ and is **strictly increasing** on $[g_a, g_b]$ if its lower Dini derivative is strictly positive throughout $[g_a, g_b]$, i.e.,
$$
\Phi(g; c) := P'_-(g)(P(2g) - c) - 2 P'_+(2g)(P(g) - c) > 0 \qquad \forall g \in [g_a, g_b].
$$

**Lemma 1 (Affine Convexity Cell Test).** Fix $0 < g_a < g_b$ and $c < P(g_a)$. Suppose we have positive constants satisfying
$$
d_{1,\mathrm{lo}} \le P'_-(g_a), \quad P'_-(g_b) \le d_{1,\mathrm{up}}, \quad
d_{2,\mathrm{lo}} \le P'_+(2g_a), \quad P'_+(2g_b) \le d_{2,\mathrm{up}},
$$
together with $P(2g_a) \ge P_{2a,\mathrm{lo}} > c$, $P(g_a) \le P_{a,\mathrm{up}}$, and $2 d_{2,\mathrm{up}} \ge d_{1,\mathrm{lo}}$. Define
$$
m_0 := d_{1,\mathrm{lo}}(P_{2a,\mathrm{lo}} - c) - 2 d_{2,\mathrm{up}}(P_{a,\mathrm{up}} - c), \qquad
m_1 := m_0 + 2(d_{1,\mathrm{lo}} d_{2,\mathrm{lo}} - d_{2,\mathrm{up}} d_{1,\mathrm{up}})(g_b - g_a).
$$
If $m_0 > 0$ and $m_1 > 0$, then $T(g; \nu')$ is **strictly increasing** on $[g_a, g_b]$ for **every** $\nu'$ with
$$
e^c \le \nu' < R(e^{g_a}).
$$

*Proof.* Fix $e^c \le \nu' < R(e^{g_a})$. For any $g \in [g_a, g_b]$ and $c' = \log \nu'$, we have $c' < P(g_a) \le P(g) < P(2g)$, so $T(g; \nu')$ is defined with positive numerator and denominator. Convexity of $P$ gives:
1. $P'_-(g) \ge P'_-(g_a) \ge d_{1,\mathrm{lo}} > 0$;
2. $P(2g) - c' \ge P(2g_a) - c' + 2 P'_+(2g_a)(g - g_a) \ge P_{2a,\mathrm{lo}} - c' + 2 d_{2,\mathrm{lo}}(g - g_a)$;
3. $0 < P'_+(2g) \le P'_+(2g_b) \le d_{2,\mathrm{up}}$;
4. $0 < P(g) - c' \le P(g_a) - c' + P'_-(g_b)(g - g_a) \le P_{a,\mathrm{up}} - c' + d_{1,\mathrm{up}}(g - g_a)$.

For the first product, write $X = P(2g) - c' > 0$ and let $Y$ be its lower bound in item 2. If $Y \ge 0$, then $P'_-(g) X \ge d_{1,\mathrm{lo}} Y$. If $Y < 0$, then $P'_-(g) X > 0 > d_{1,\mathrm{lo}} Y$. The second product obeys its upper bound by items 3 and 4. Therefore,
$$
\Phi(g; c') \ge d_{1,\mathrm{lo}}\bigl(P_{2a,\mathrm{lo}} - c' + 2 d_{2,\mathrm{lo}}(g - g_a)\bigr) - 2 d_{2,\mathrm{up}}\bigl(P_{a,\mathrm{up}} - c' + d_{1,\mathrm{up}}(g - g_a)\bigr).
$$
The coefficient of $c'$ is $2 d_{2,\mathrm{up}} - d_{1,\mathrm{lo}} \ge 0$, so replacing $c'$ by $c$ only decreases the right-hand side. The resulting expression is affine in $g \in [g_a, g_b]$ with endpoint values $m_0 > 0$ and $m_1 > 0$, hence strictly positive throughout $[g_a, g_b]$. $\square$

When adjacent cells cover an interval or a ray starting at $g_*$, the single condition $\nu' < R(e^{g_*})$ suffices for every cell, because each later cell starts at $g_a \ge g_*$ and $R$ is nondecreasing. The same applies when Lemma 2 is appended to such cells.

All four slope bounds are obtained without any differentiability assumption from convexity secants: for any $h > 0$, $P'_-(g) \ge (P(g) - P(g - h))/h$ and $P'_+(g) \le \min\{1,\, (P(g + h) - P(g))/h\}$.

### 5.2 Analytic Tail Lemma ($x \ge 48$)

**Lemma 2 (Analytic High-Field Tail).** For every $12/5 = 2.4 \le \nu < R(48)$, $T(g; \nu)$ is strictly increasing on $[\log 48, \infty)$.

*Proof.* Let $x = e^g \ge 48$ and $c = \log \nu$ with $\log(12/5) \le c < \log R(48)$. By Section 3.3, $M(x) > x + 2 - 2/x$ and $N(x) < x + 2$ for all $x > 1$. Hence $P(2g) > \log(x^2) = 2g$, $P(g) < \log(x + 2) < g + 2/x$, and using the secant of step $\log 4$ (note $x/4 \ge 12 > 1$):
$$
P'_-(g) \ge \frac{P(g) - P(g - \log 4)}{\log 4} > \frac{\log(x + 2 - 2/x) - \log(x/4 + 2)}{\log 4} = 1 - \frac{\log\bigl(1 + \frac{6 + 2/x}{x + 2 - 2/x}\bigr)}{\log 4} > 1 - \frac{6 + 2/x}{(x + 2 - 2/x)\log 4}.
$$
Write $\delta(x) = \frac{6 + 2/x}{(x + 2 - 2/x)\log 4}$. For $x \ge 48$, $0 < \delta(x) < 1$, because $\log 4 > 1$, $6 + 2/x < 7$, and $x + 2 - 2/x > 48$. Also $c < \log R(48) < \log 50 < \log(48^2) \le 2g$, so $2g - c > 0$, and $0 < P(g) - c < P(2g) - c$. Since $P'_+(2g) \le 1$, we have
$$
\Phi(g; c) > \left(1 - \frac{6 + 2/x}{(x + 2 - 2/x)\log 4}\right)(2g - c) - 2\left(g + \frac{2}{x} - c\right) > c - \frac{2 \log x \cdot (6 + 2/x)}{(x + 2 - 2/x)\log 4} - \frac{4}{x}.
$$
For $x \ge 48$, $\frac{d}{dx}\bigl(\frac{\log x}{x + 2 - 2/x}\bigr) = \frac{1 + 2/x - 2/x^2 - (1 + 2/x^2)\log x}{(x + 2 - 2/x)^2} < 0$ (since $1 + 2/48 < \log 48$, certified in `verify_certificate.py`), and $6 + 2/x$ and $4/x$ are strictly decreasing. Thus the subtracted error term is strictly decreasing on $[48, \infty)$, and verifying $c > \frac{2 \log 48 \cdot (6 + 2/48)}{(48 + 2 - 2/48)\log 4} + \frac{4}{48}$ at $x = 48$ (certified in exact rational interval arithmetic in `verify_certificate.py`) establishes $\Phi(g; c) > 0$ for all $g \ge \log 48$ and all $12/5 \le \nu < R(48)$. $\square$

### 5.3 Theorem 3A (High-Field Monotonicity Tail for True $\mu$)

**Theorem 3A (High-Field Monotonicity Tail).**
1. *(Elementary, using only $\mu \ge 1 + \sqrt{2}$ and $M, N$)*: $T(g)$ is strictly increasing on $[\log(19/2), \infty)$.
2. *(Using Jensen's published lower bound $\mu > 2.625$ [Jensen, ZC])*: $T(g)$ is strictly increasing on $[\log 5, \infty)$. Moreover $R(5) \le 6.7473$. Hence, for **every** $t \in (0, 1/2)$, the part of $\mathcal{M}_t$ in $[6.75, \infty)$ has no internal hole: if $6.75 \le a_1 < a_2$ and $a_1 \in \mathcal{M}_t$, then $a_2 \in \mathcal{M}_t$.

This second conclusion does **not** exclude a hole with a member of $\mathcal{M}_t$ below $6.75$ and a nonmember at or above $6.75$. Excluding such holes would require comparing $T$ for $x \ge 5$ with $T$ for all $x < 5$. The bound $\mu > 2.625$ alone does not supply this comparison: at the trial value $\nu = 2.626 = 1313/500$,
$$
T(\log 2; \nu) \ge 0.406985 > 0.406975 \ge T\left(\log\frac{25}{4}; \nu\right),
$$
and the contact weight corresponding to $x = 25/4$ satisfies $a > 6.75$. Thus, replacing $\mu$ by this trial parameter, for any $t$ between the two values there would be a mixed window at the contact weight corresponding to $x = 2$ and none at the later contact weight corresponding to $x = 25/4$. This only shows that the broader conclusion does not follow from $\mu > 2.625$; it neither proves nor disproves such a hole for the true $\mu$.

*Proof.* Combine Lemma 2 on $[\log 48, \infty)$ with Lemma 1 certified in exact rational interval arithmetic by `verify_certificate.py` on 34 pure-$M/N$ cells covering $[19/2, 48]$ (Part 1), and on 7 $(N \le 20, h = 8)$ cells covering $[5, 7]$ plus 40 pure-$M/N$ cells covering $[7, 48]$ (Part 2), together with the $h = 8$ certificate $R(5) \le 6.7473$. The true constant satisfies the upper domain limits: $\mu = R(1) \le N(1) = 3$, whereas $R(19/2) > 19/2$ and $R(5) > 5$ by Section 3.3.

For $a \ge 6.75$, $e^{\kappa(a)} \ge a > R(5)$ implies $a > a_c$ and $g > \log 5$. If $6.75 \le a_1 < a_2$, the corresponding values satisfy $\log 5 < g_1 < g_2$ [ZC, section 3], so $a_1 \in \mathcal{M}_t$ gives $t < T(g_1) < T(g_2)$, hence $a_2 \in \mathcal{M}_t$.

The displayed trial-value inequalities are certified in `verify_certificate.py`. For the location of the second contact weight, use the bound of Lemma 3 (proved independently in Section 6.1): $\lambda(a) = a + 6/(a-2)$ decreases on $[4, 2+\sqrt{6}]$ and increases on $[2+\sqrt{6}, 6.75]$, so for $4 \le a \le 6.75$,
$$
e^{\kappa(a)} \le \max\{\lambda(4), \lambda(6.75)\} = \lambda(6.75) = \frac{609}{76};
$$
for $1 \le a < 4$, $e^{\kappa(a)} \le a+2 < 6$ [ZC, section 20]. Since $R(25/4) > 609/76$ (certified), the contact weight corresponding to $x=25/4$ is greater than $6.75$. $\square$

### 5.4 Theorem 3B (Restricted Inflection Barrier)

**Theorem 3B (Grid and Ray Barrier).**
1. *(Seven-Point Grid Ceiling)*: For every $2.6445 \le \nu < R(2)$ (in particular at Couronne's published upper bound $\nu = 2.662343$ [C]), on the 7-point grid $x_0 < \dots < x_6$ given by $\{2, 9/4, 5/2, 27/10, 29/10, 3, 7/2\}$,
   $$
   T(\log x_0; \nu) < T(\log x_1; \nu) < \dots < T(\log x_6; \nu).
   $$
   In particular, no pair $(x_i, x_j)$, $i < j$, from this grid has $T(\log x_i; \nu) > T(\log x_j; \nu)$ for any $2.6445 \le \nu < R(2)$.
2. *(Continuum Monotonicity at Couronne's Bound)*: For every $2.662343 \le \nu < R(14/5)$ [C], $T(g; \nu)$ is **strictly increasing on the ray $[\log(14/5), \infty)$**.
3. *(Restricted consequences)*: For the single fixed pair $(27/10, 3)$ of Theorem 2(1), there is a unique value $\nu_*$ with
   $$
   2.6428 < \nu_* < 2.6445
   $$
   such that, for $1 < \nu < R(27/10)$,
   $$
   T\left(\log\frac{27}{10}; \nu\right) - T(\log 3; \nu)
   \quad\text{is positive if }\nu < \nu_*,\quad\text{zero if }\nu = \nu_*,\quad\text{negative if }\nu > \nu_*.
   $$
   Substituting Couronne's published upper bound $\mu \le 2.662343$ as the trial value therefore cannot certify a drop between two points of this 7-point grid or between two points of $[\log(14/5), \infty)$. If $T(\log x_i) > T(\log x_j)$ holds for the true $\mu$ at some pair $i < j$ from the 7-point grid, then $\mu < 2.6445$.

These certificates do not bracket a single threshold for all two-point comparisons in the dip region. In particular, Part 1 says nothing directly about pairs containing a point outside the seven-point grid, and Part 2 says nothing about pairs in which the first point is below $14/5$. Whether every such pair is likewise ordered at $\nu = 2.6445$ or at Couronne's bound is left open.

*Proof.* Part 1 follows from exact rational enclosures of $T(\log x_k; 2.6445)$ using $N \le 20$ bridges and $h = 10$ (for $x_k$) / $h = 8$ (for $x_k^2$) automata, together with Theorem 1(4) (monotonicity of the cleared numerator of $T(g_1; \nu) - T(g_2; \nu)$ in $\nu$). Part 2 follows from Lemma 2 on $[\log 48, \infty)$ combined with Lemma 1 on 79 $(N \le 20, h = 10/8)$ cells covering $[14/5, 7]$ and 40 pure-$M/N$ cells covering $[7, 48]$, all certified in `verify_certificate.py`.

For Part 3, let $S(\nu)$ be the cleared numerator in Theorem 1(4) for $g_1 = \log(27/10)$ and $g_2 = \log 3$. It is continuous and strictly decreasing in $\nu > 1$. The enclosures in Theorem 2(1) give $T(\log(27/10); \nu) > T(\log 3; \nu)$ at $\nu = 2.6428$, hence $S(2.6428) > 0$; Part 1 gives $S(2.6445) < 0$. The intermediate value theorem and strict decrease give the unique $\nu_*$ with the stated signs. The Couronne value lies in both domains because $R(14/5) > R(2) \ge M(2) > 7/2$. The final implication holds by contraposition: if $\mu \ge 2.6445$, then $\mu = R(1) \le 3 < R(2)$ and Part 1 rules out a drop on the grid. $\square$

---

## 6. Theorem 4: Tightened Onset at $t = 7/16$

### 6.1 4-State Wall-Adsorption Upper Bound

**Lemma 3 (Sharp Wall-Adsorption Bound).** For every contact weight $a \ge 4$,
$$
a \le e^{\kappa(a)} \le a + \frac{6}{a - 2}.
$$

*Proof.* The lower bound uses the straight horizontal walk on the wall. For the upper bound, classify non-backtracking walks in $\mathbb{Z} \times \mathbb{Z}_{\ge 0}$ by their terminal state into four classes:
- $W$: on the wall ($y = 0$), arrived via a horizontal step (at most $1$ horizontal continuation $\to W$ of weight $a$, and $1$ upward step to $y = 1$ $\to B_U$ of weight $1$);
- $D$: on the wall ($y = 0$), arrived via a downward step from $y = 1$ (at most $2$ horizontal continuations $\to W$ of weight $a$ each; upward step forbidden by non-backtracking);
- $B_U$: at $y = 1$, arrived via an upward step from $y = 0$ (downward step forbidden by non-backtracking; all $3$ non-backtracking continuations stay off the wall with weight $1$ each, dominated by state $B_H$);
- $B_H$: any other off-wall vertex ($y \ge 1$). If $y = 1$, at most $2$ off-wall continuations ($\to B_H$, weight $1$) and $1$ downward wall arrival ($\to D$, weight $a$). If $y \ge 2$, at most $3$ off-wall continuations ($\to B_H$, weight $1$).

Let $\lambda = a + \frac{6}{a - 2}$ (note $\lambda > a \ge 4 > 3$), and assign positive weights
$$
v_W = 1, \qquad v_D = \frac{2a}{\lambda}, \qquad v_{B_H} = \frac{a v_D}{\lambda - 2} = \frac{2a^2}{\lambda(\lambda - 2)}, \qquad v_{B_U} = \frac{3 v_{B_H}}{\lambda} = \frac{6a^2}{\lambda^2(\lambda - 2)}.
$$
Then every state satisfies its weighted continuation bound by $\lambda$:
- $W$: $a v_W + v_{B_U} = a + \frac{6a^2}{\lambda^2(\lambda - 2)} < a + \frac{6a^2}{a^2(a - 2)} = a + \frac{6}{a - 2} = \lambda$;
- $D$: $2a v_W = \lambda v_D$;
- $B_U$: $3 v_{B_H} = \lambda v_{B_U}$;
- $B_H$ at $y = 1$: $2 v_{B_H} + a v_D = \lambda v_{B_H}$;
- $B_H$ at $y \ge 2$: $3 v_{B_H} < \lambda v_{B_H}$ (since $\lambda > 3$).

By induction on walk length, the $n$-step weighted walk sum is bounded by $C \lambda^n$, proving $e^{\kappa(a)} \le \lambda = a + \frac{6}{a - 2}$. $\square$

### 6.2 Tightened $t = 7/16$ Onset

**Theorem 4 (Tightened Onset at $t = 7/16$).** Using Jensen's $\mu > 2.625$ [Jensen, ZC] and Couronne's $\mu \le 2.662343$ [C], at $t = 7/16$ there is a unique mixed-window onset $a_*$ on $a \ge 4$ (equivalently $x_* = e^{g_*}$ on $x \ge 9/4$), satisfying
$$
59.3 < x_* < 64.6 \qquad \text{and} \qquad 61.1 < a_* < 66.6.
$$
This tightens the interval $58 < a_* < 67$ of Zhang & Cui [ZC, section 20] from width $9$ to width $5.5$ (a $39\%$ reduction).

*Proof.* At $t = 7/16$, $a \in \mathcal{M}_{7/16} \iff D(g) := 16 L(g) - 7 L(2g) > 0 \iff R(x)^{16} > R(x^2)^7 \mu^9$. First, `verify_certificate.py` certifies $R(9/4) \le 4$ (via $h = 8$), so $a \ge 4 \implies e^{\kappa(a)} \ge 4 \ge R(9/4) \implies x \ge 9/4$. Second, `verify_certificate.py` certifies $N(v)^{16} < M(u^2)^7 (2.625)^9$ on 88 cells covering $[9/4, 5]$, so $D(g) < 0$ on $[\log(9/4), \log 5]$. Third, by Theorem 3A(2), $T(g)$ is strictly increasing on $[\log 5, \infty)$, so $D(g) = L(2g)(16 T(g) - 7)$ can cross $0$ at most once on $[\log 5, \infty)$. Fourth, `verify_certificate.py` certifies $N(59.3)^{16} < M(59.3^2)^7 (2.625)^9$ (giving $D(\log 59.3) < 0$) and $M(64.6)^{16} > N(64.6^2)^7 (2.662343)^9$ (giving $D(\log 64.6) > 0$), establishing a unique crossing $x_* \in (59.3, 64.6)$. Finally, Lemma 3 with $a_{\mathrm{lo}} = 61.1$ and `verify_certificate.py`'s exact checks $61.1 + 6/(61.1 - 2) < M(59.3) \le R(x_*) = e^{\kappa(a_*)}$ and $a_* \le e^{\kappa(a_*)} = R(x_*) \le N(64.6) < 66.6$ yield $61.1 < a_* < 66.6$. $\square$

---

## 7. References

- **[B]** N. R. Beaton, *The critical pulling force for self-avoiding walks*, J. Phys. A 48 (2015) 16FT03, [arXiv:1407.1917v2](https://arxiv.org/abs/1407.1917v2).
- **[C]** O. Couronne, *New upper bound for the connective constant for square-lattice self-avoiding walks*, [arXiv:2211.16146v2](https://arxiv.org/abs/2211.16146v2) ($\mu \le 2.662343$).
- **[D]** C. J. Bradly, E. J. Janse van Rensburg, A. L. Owczarek, and S. G. Whittington, *Adsorbed self-avoiding walks pulled at an interior vertex*, J. Phys. A 52 (2019) 405001, [arXiv:1905.02489v3](https://arxiv.org/abs/1905.02489v3).
- **[J]** E. J. Janse van Rensburg and S. G. Whittington, *Self-avoiding walks adsorbed at a surface and subject to a force*, [arXiv:1602.01310v3](https://arxiv.org/abs/1602.01310v3).
- **[Jensen]** I. Jensen, *Improved lower bounds on the connective constants for two-dimensional self-avoiding walks*, [arXiv:cond-mat/0409381v2](https://arxiv.org/abs/cond-mat/0409381v2) (lower bound $\mu > 2.625$ as cited in [ZC, section 19]).
- **[M]** E. J. Janse van Rensburg and S. G. Whittington, *Self-avoiding walks adsorbed at a surface and pulled at their mid-point*, [arXiv:1608.05724v4](https://arxiv.org/abs/1608.05724v4).
- **[H]** Q. He, *Upper bounds on weighted connective constants for self-avoiding walks*, [arXiv:2508.01993v3](https://arxiv.org/abs/2508.01993v3).
- **[ZC]** X. Zhang and Z. Cui, *Can a mixed pulling window disappear and return?*, pinned commit `ffe7497f8349e42fae37213cae1b4dc7e219f213` of [DelicateNorman/polymer-mixed-window](https://github.com/DelicateNorman/polymer-mixed-window/tree/ffe7497f8349e42fae37213cae1b4dc7e219f213).
