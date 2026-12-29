# Certified Partial Progress on PC-91251: Exact Single-Gaussian Reduction, Large-Deviation Ellipsoid Rigidity, Native-Well Domination Failure for Exact k-Body Force Matching, and Disproof of Marginal-Shifted Ridge Conjectures

## 1. Setup and Notation

Fix integers $N \ge 3$ and $2 \le k \le N - 1$, a native folding probability $p \in (0, \tfrac{1}{2})$, a displacement vector $\mathbf{m} = (m_1, \dots, m_N)^\top \in \mathbb{R}^N$, and a symmetric positive-definite covariance matrix $\Sigma \in \mathbb{S}_{++}^N$. Set
$$
h := \ln\frac{p}{1 - p} = -\Delta G_{\mathrm{fold}} < 0, \qquad
\beta_p := 1 - 2p = \tanh\!\left(\frac{\Delta G_{\mathrm{fold}}}{2}\right) \in (0, 1), \qquad
\mathbf{q} := \Sigma^{-1}\mathbf{m},
$$
and assume the cooperative positive-alignment condition $q_i m_i > 0$ for every $i \in \{1, \dots, N\}$. For each $a > 0$, let $\mu_a = p\,\mathcal{N}(+a\mathbf{m}, \Sigma) + (1 - p)\,\mathcal{N}(-a\mathbf{m}, \Sigma)$, let $W_a(x) = -\ln \mu_a(x)$ so that $\nabla W_a(x) = \Sigma^{-1}x - a\mathbf{q}\tanh(a\mathbf{q}^\top x + h/2)$, and let
$$
\mathcal{V}_k(a) := \Bigl\{U(x) = \tfrac{1}{2}x^\top \Sigma^{-1} x + \sum_{S \in \mathcal{S}_k} v_S(x_S) : v_S : \mathbb{R}^k \to \mathbb{R},\ v_S(0) = 0,\ \operatorname{Lip}(v_S) \le 4a\|\mathbf{q}_S\|_2\Bigr\},
$$
where $\mathcal{S}_k = \{S \subseteq \{1, \dots, N\} : |S| = k\}$. Let $U_{a,k}^{\mathrm{FM}} \in \arg\min_{U \in \mathcal{V}_k(a)} \mathcal{L}_{\mathrm{FM}}(U; \mu_a)$ be the unique (up to an additive constant) exact $k$-body variational force-matching minimizer, where $\mathcal{L}_{\mathrm{FM}}(U; \mu_a) := \mathbb{E}_{X \sim \mu_a}[\|\nabla U(X) - \nabla W_a(X)\|_2^2]$. Let $A := \{x \in \mathbb{R}^N : \mathbf{q}^\top x > 0\}$, $B := -A$, and $\Delta G_{\mathrm{fold}}(U) := -\ln(\int_A e^{-U(x)}\,\mathrm{d}x / \int_B e^{-U(x)}\,\mathrm{d}x)$.

For any $U(x) = \frac{1}{2}x^\top \Sigma^{-1} x + v(x)$ with $v(x) = \sum_{S \in \mathcal{S}_k} v_S(x_S)$, decompose $v = v_{\mathrm{even}} + v_{\mathrm{odd}}$ into its even and odd parts:
$$
v_{\mathrm{even}}(x) := \frac{v(x) + v(-x)}{2}, \qquad v_{\mathrm{odd}}(x) := \frac{v(x) - v(-x)}{2}.
$$
Note that $v_{S,\mathrm{even}}(0) = v_{S,\mathrm{odd}}(0) = 0$, $\nabla v_{\mathrm{even}}(-x) = -\nabla v_{\mathrm{even}}(x)$, and $\nabla v_{\mathrm{odd}}(-x) = +\nabla v_{\mathrm{odd}}(x)$.

---

## 2. Theorem 1: Exact Latent-Variable Single-Gaussian and Even-Odd Decomposition

**Theorem 1.** *For every tuple $(N, k, p, \mathbf{m}, \Sigma)$ satisfying the problem hypotheses, every $a > 0$, and every $U(x) = \frac{1}{2}x^\top\Sigma^{-1}x + v(x) \in \mathcal{V}_k(a)$:*

1. *(Exact tower identity.)* *For every nonempty subset $S \subseteq \{1, \dots, N\}$ and every $x_S \in \mathbb{R}^{|S|}$, setting $\mathbf{r}_S := \Sigma_{SS}^{-1}\mathbf{m}_S$,*
   $$
   \mathbb{E}_{X \sim \mu_a}\!\left[\tanh\!\left(a\mathbf{q}^\top X + \frac{h}{2}\right) \;\middle|\; X_S = x_S\right] = \tanh\!\left(a\mathbf{r}_S^\top x_S + \frac{h}{2}\right),
   $$
   *and the conditional mean of $\mathbf{q}^\top X$ given $Z = +1$ and $X_S = x_S$ satisfies $\mathbb{E}_+[\mathbf{q}^\top X \mid X_S = x_S] = \mathbf{r}_S^\top x_S + a(\mathbf{q}^\top\mathbf{m} - \mathbf{r}_S^\top\mathbf{m}_S)$ with $\mathbf{q}^\top\mathbf{m} - \mathbf{r}_S^\top\mathbf{m}_S \ge 0$.*

2. *(Exact single-Gaussian even-odd equivalence.)* *With $X_+ \sim \mathcal{N}(+a\mathbf{m}, \Sigma)$ and $\beta_p = 1 - 2p \in (0, 1)$,*
   $$
   \mathcal{L}_{\mathrm{FM}}(U; \mu_a) = \mathcal{J}_a(v_{\mathrm{even}}, v_{\mathrm{odd}}) - a^2\|\mathbf{q}\|_2^2\,\mathbb{E}_{X \sim \mu_a}\!\left[\operatorname{sech}^2\!\left(a\mathbf{q}^\top X + \frac{h}{2}\right)\right],
   $$
   *where the second term is independent of $U$ and*
   $$
   \mathcal{J}_a(v_{\mathrm{even}}, v_{\mathrm{odd}})
   := (1 - \beta_p^2)\,\mathbb{E}_+\!\left[\|\nabla v_{\mathrm{even}}(X_+) + a\mathbf{q}\|_2^2\right]
   + \mathbb{E}_+\!\left[\bigl\|\nabla v_{\mathrm{odd}}(X_+) - \beta_p(\nabla v_{\mathrm{even}}(X_+) + a\mathbf{q})\bigr\|_2^2\right].
   $$
   *Consequently, $\arg\min_{U \in \mathcal{V}_k(a)} \mathcal{L}_{\mathrm{FM}}(U; \mu_a) = \arg\min_{U \in \mathcal{V}_k(a)} \mathcal{J}_a(v_{\mathrm{even}}, v_{\mathrm{odd}})$, and every $U \in \mathcal{V}_k(a)$ satisfies the sharp odd-gradient bound*
   $$
   \mathbb{E}_+\!\left[\|\nabla v_{\mathrm{odd}}(X_+)\|_2^2\right] \le \frac{1}{1 - \beta_p^2}\,\mathcal{J}_a(v_{\mathrm{even}}, v_{\mathrm{odd}}) = \frac{1}{4p(1-p)}\,\mathcal{J}_a(v_{\mathrm{even}}, v_{\mathrm{odd}}).
   $$

3. *(Exact half-space gap formula and $p \to (1/2)^-$ limit.)* *Define the probability measure $\nu_a(\mathrm{d}x) \propto e^{-\frac{1}{2}x^\top \Sigma^{-1} x - v_{\mathrm{even}}(x)}\mathbf{1}_A(x)\,\mathrm{d}x$ on $A$. Then*
   $$
   \Delta G_{\mathrm{fold}}(U) = \ln\frac{\mathbb{E}_{X \sim \nu_a}[e^{+v_{\mathrm{odd}}(X)}]}{\mathbb{E}_{X \sim \nu_a}[e^{-v_{\mathrm{odd}}(X)}]}.
   $$
   *Whenever the Lipschitz cap is inactive at $p = \tfrac{1}{2}$ (so the unconstrained projections $\mathbf{P}_{\mathrm{even}}, \mathbf{P}_{\mathrm{odd}}$ in $L^2(\mathcal{N}(+a\mathbf{m}, \Sigma); \mathbb{R}^N)$ onto even and odd $k$-body gradients characterize the minimizer to first order in $\beta_p$),*
   $$
   \lim_{p \to (1/2)^-} \frac{\Delta G_{\mathrm{fold}}(U_{a,k}^{\mathrm{FM}})}{\Delta G_{\mathrm{fold}}} = \mathbb{E}_{X \sim \nu_a^{(0)}}\!\bigl[\tilde{\psi}_a(X)\bigr],
   $$
   *where $\nabla v_{\mathrm{even}}^{(0)} = -\mathbf{P}_{\mathrm{even}}(a\mathbf{q})$ and $\nabla \tilde{\psi}_a = \mathbf{P}_{\mathrm{odd}}(\mathbf{I} - \mathbf{P}_{\mathrm{even}})(a\mathbf{q})$.*

### Proof of Theorem 1

*Part 1.* Couple $X \sim \mu_a$ with a latent state $Z \in \{+1, -1\}$ such that $\mathbb{P}(Z = +1) = p$, $\mathbb{P}(Z = -1) = 1 - p$, and $X \mid Z \sim \mathcal{N}(Z a\mathbf{m}, \Sigma)$. By Bayes' rule, the posterior log-odds of $Z = +1$ given $X = x$ is
$$
\ln\frac{p\,\exp(-\frac{1}{2}(x - a\mathbf{m})^\top \Sigma^{-1}(x - a\mathbf{m}))}{(1-p)\,\exp(-\frac{1}{2}(x + a\mathbf{m})^\top \Sigma^{-1}(x + a\mathbf{m}))} = h + 2a\mathbf{q}^\top x,
$$
so $\mathbb{E}[Z \mid X = x] = \tanh(a\mathbf{q}^\top x + h/2)$. By the same calculation on the marginal $X_S \mid Z \sim \mathcal{N}(Z a\mathbf{m}_S, \Sigma_{SS})$, $\mathbb{E}[Z \mid X_S = x_S] = \tanh(a\mathbf{r}_S^\top x_S + h/2)$. The tower property $\mathbb{E}[\mathbb{E}[Z \mid X] \mid X_S = x_S] = \mathbb{E}[Z \mid X_S = x_S]$ yields the first identity. For the conditional mean of $\mathbf{q}^\top X$ given $Z = +1$ and $X_S = x_S$, Gaussian conditioning gives $\mathbb{E}_+[X_{S^c} \mid X_S = x_S] = a\mathbf{m}_{S^c} + \Sigma_{S^c S}\Sigma_{SS}^{-1}(x_S - a\mathbf{m}_S)$. Using $\Sigma\mathbf{q} = \mathbf{m}$, the $S$-block reads $\Sigma_{SS}\mathbf{q}_S + \Sigma_{S S^c}\mathbf{q}_{S^c} = \mathbf{m}_S$, hence $\mathbf{q}_S + \Sigma_{SS}^{-1}\Sigma_{S S^c}\mathbf{q}_{S^c} = \Sigma_{SS}^{-1}\mathbf{m}_S = \mathbf{r}_S$. Therefore
$$
\mathbb{E}_+[\mathbf{q}^\top X \mid X_S = x_S]
= (\mathbf{q}_S + \Sigma_{SS}^{-1}\Sigma_{S S^c}\mathbf{q}_{S^c})^\top x_S + a(\mathbf{q}_{S^c}^\top\mathbf{m}_{S^c} - \mathbf{q}_{S^c}^\top\Sigma_{S^c S}\Sigma_{SS}^{-1}\mathbf{m}_S)
= \mathbf{r}_S^\top x_S + a(\mathbf{q}^\top\mathbf{m} - \mathbf{r}_S^\top\mathbf{m}_S),
$$
and $\mathbf{q}^\top\mathbf{m} - \mathbf{r}_S^\top\mathbf{m}_S = (\mathbf{m}_{S^c} - \Sigma_{S^c S}\Sigma_{SS}^{-1}\mathbf{m}_S)^\top \Sigma_{S^c \mid S}^{-1}(\mathbf{m}_{S^c} - \Sigma_{S^c S}\Sigma_{SS}^{-1}\mathbf{m}_S) \ge 0$ because the Schur complement $\Sigma_{S^c \mid S} \succ 0$.

*Part 2.* Since $\nabla U(X) - \nabla W_a(X) = \nabla v(X) + a\mathbf{q}\,\mathbb{E}[Z \mid X]$, orthogonality of $Z - \mathbb{E}[Z \mid X]$ to every function of $X$ gives
$$
\mathbb{E}_{(X,Z)}\!\bigl[\|\nabla v(X) + a\mathbf{q}Z\|_2^2\bigr]
= \mathcal{L}_{\mathrm{FM}}(U; \mu_a) + a^2\|\mathbf{q}\|_2^2\,\mathbb{E}[\operatorname{Var}(Z \mid X)],
$$
with $\operatorname{Var}(Z \mid X) = 1 - \tanh^2(a\mathbf{q}^\top X + h/2) = \operatorname{sech}^2(a\mathbf{q}^\top X + h/2)$. Let $X_+ \sim \mathcal{N}(+a\mathbf{m}, \Sigma)$, so $-X_+ \sim \mathcal{N}(-a\mathbf{m}, \Sigma)$. Setting $A(x) := \nabla v_{\mathrm{even}}(x) + a\mathbf{q}$ and $B(x) := \nabla v_{\mathrm{odd}}(x)$, we have $\nabla v(X_+) + a\mathbf{q} = A(X_+) + B(X_+)$ and $\nabla v(-X_+) - a\mathbf{q} = -A(X_+) + B(X_+)$. Expanding:
$$
p\|A + B\|_2^2 + (1 - p)\|-A + B\|_2^2 = \|A\|_2^2 + \|B\|_2^2 - 2\beta_p\,A \cdot B = (1 - \beta_p^2)\|A\|_2^2 + \|B - \beta_p A\|_2^2,
$$
where $1 - \beta_p^2 = 4p(1-p) > 0$. Writing $B = (B - \beta_p A) + \beta_p A$ and applying Cauchy-Schwarz with $c = \beta_p^2/(1 - \beta_p^2)$ gives
$$
\|B\|_2^2 \le \left(1 + \frac{\beta_p^2}{1 - \beta_p^2}\right)\|B - \beta_p A\|_2^2 + \left(1 + \frac{1 - \beta_p^2}{\beta_p^2}\right)\beta_p^2\|A\|_2^2
= \frac{1}{1 - \beta_p^2}\Bigl(\|B - \beta_p A\|_2^2 + (1 - \beta_p^2)\|A\|_2^2\Bigr),
$$
and taking $\mathbb{E}_+$ yields $\mathbb{E}_+[\|\nabla v_{\mathrm{odd}}(X_+)\|_2^2] \le \mathcal{J}_a(v_{\mathrm{even}}, v_{\mathrm{odd}}) / (1 - \beta_p^2)$.

*Part 3.* Substituting $x \mapsto -x$ in $\int_B e^{-U(x)}\,\mathrm{d}x$ (using $B = -A$, evenness of $\frac{1}{2}x^\top\Sigma^{-1}x + v_{\mathrm{even}}(x)$, and oddness of $v_{\mathrm{odd}}(x)$) gives $\int_B e^{-U(x)}\,\mathrm{d}x = \int_A e^{-\frac{1}{2}x^\top\Sigma^{-1}x - v_{\mathrm{even}}(x) + v_{\mathrm{odd}}(x)}\,\mathrm{d}x$, yielding $\Delta G_{\mathrm{fold}}(U) = \ln(\mathbb{E}_{\nu_a}[e^{+v_{\mathrm{odd}}}]/\mathbb{E}_{\nu_a}[e^{-v_{\mathrm{odd}}}])$. As $p \to (1/2)^-$, $\beta_p = \frac{1}{2}\Delta G_{\mathrm{fold}} + O(\Delta G_{\mathrm{fold}}^3)$. When the Lipschitz cap is inactive at $p = \frac{1}{2}$, minimizing $\mathcal{J}_a$ gives $\nabla v_{\mathrm{even}} = -\mathbf{P}_{\mathrm{even}}(a\mathbf{q}) + O(\beta_p^2)$ and $\nabla v_{\mathrm{odd}} = \beta_p\mathbf{P}_{\mathrm{odd}}(\mathbf{I} - \mathbf{P}_{\mathrm{even}})(a\mathbf{q}) + O(\beta_p^3) = \beta_p\nabla\tilde{\psi}_a + O(\beta_p^3)$, hence $\Delta G_{\mathrm{fold}}(U_{a,k}^{\mathrm{FM}}) = 2\beta_p\,\mathbb{E}_{\nu_a^{(0)}}[\tilde{\psi}_a] + O(\beta_p^3) = \Delta G_{\mathrm{fold}}\,\mathbb{E}_{\nu_a^{(0)}}[\tilde{\psi}_a] + O(\Delta G_{\mathrm{fold}}^3)$. $\square$

---

## 3. Theorem 2: Exact Large-Deviation Rate, Ellipsoid Rigidity, and Unconditional Native-Well Domination Failure for Exact $U_{a,2}^{\mathrm{FM}}$

Consider the equicorrelated cooperative family $\Sigma = (1 - \rho)I_N + \rho\mathbf{1}_N\mathbf{1}_N^\top$ with $\rho \in (-\frac{1}{N-1}, 1)$ and $\mathbf{m} = \mathbf{1}_N$, so $\mathbf{q} = q_0\mathbf{1}_N$ with $q_0 = (1 + (N-1)\rho)^{-1} > 0$ and $q_i m_i = q_0 > 0$. Define the $k$-body ridge rate
$$
c_{\mathrm{ridge}}(k, \rho) := \frac{k}{2\bigl(1 + (k - 1)\rho\bigr)} > 0,
$$
and the $N$-dimensional and $k$-dimensional Gaussian rate functions
$$
I_N^{\pm}(y) := \frac{1}{2}(y \mp \mathbf{1}_N)^\top \Sigma^{-1}(y \mp \mathbf{1}_N), \qquad
I_k^{\pm}(y_S) := \frac{1}{2}(y_S \mp \mathbf{1}_k)^\top \Sigma_{SS}^{-1}(y_S \mp \mathbf{1}_k),
$$
with open ellipsoids $\Omega_{\pm} := \{y \in \mathbb{R}^N : I_N^{\pm}(y) < c_{\mathrm{ridge}}(k, \rho)\}$ and $E_{\pm} := \{y_S \in \mathbb{R}^k : I_k^{\pm}(y_S) < c_{\mathrm{ridge}}(k, \rho)\} = \pi_S(\Omega_{\pm})$.

**Theorem 2.** *Let $N \ge 3$, $2 \le k \le N - 1$, $p \in (0, \tfrac{1}{2})$, $\mathbf{m} = \mathbf{1}_N$, and $\Sigma = (1 - \rho)I_N + \rho\mathbf{1}_N\mathbf{1}_N^\top$ with $\rho \in (-\tfrac{1}{N-1}, 1)$. By $S_N$-invariance and uniqueness of $\nabla U_{a,k}^{\mathrm{FM}}$, the exact minimizer admits a symmetric representation $U_{a,k}^{\mathrm{FM}}(x) = \frac{1}{2}x^\top\Sigma^{-1}x + \sum_{S \in \mathcal{S}_k} v_a^{\mathrm{FM}}(x_S)$ with a single symmetric $4a\|\mathbf{q}_S\|_2$-Lipschitz function $v_a^{\mathrm{FM}}$ vanishing at $0$. Set $\tilde{v}_a^{\mathrm{FM}}(y_S) := a^{-2} v_a^{\mathrm{FM}}(a y_S)$.*

1. *(Exact large-deviation rate for all $N \ge 3, 2 \le k \le N - 1$.)*
   $$
   \lim_{a \to \infty} \left(-\frac{1}{a^2} \ln \mathcal{L}_{\mathrm{FM}}\bigl(U_{a,k}^{\mathrm{FM}}; \mu_a\bigr)\right) = c_{\mathrm{ridge}}(k, \rho) = \frac{k}{2\bigl(1 + (k - 1)\rho\bigr)}.
   $$

2. *(Full-ellipse rigidity for $k = 2$.)* *For $k = 2$ and every $N \ge 3$,*
   $$
   \tilde{v}_a^{\mathrm{FM}}(y_1, y_2) \longrightarrow -\frac{q_0}{N - 1}(y_1 + y_2) \quad \text{uniformly on compacts of } E_+,
   $$
   $$
   \tilde{v}_a^{\mathrm{FM}}(y_1, y_2) \longrightarrow +\frac{q_0}{N - 1}(y_1 + y_2) \quad \text{uniformly on compacts of } E_-,
   $$
   *and for every compact $K_2 \subset E_+$ there exist $c_K > 0$ and $\bar{c}_a \in \mathbb{R}$ such that*
   $$
   \sup_{(y_1, y_2) \in K_2} \bigl|v_{a,\mathrm{odd}}^{\mathrm{FM}}(a y_1, a y_2) - \bar{c}_a\bigr| = O(e^{-c_K a^2}) \longrightarrow 0.
   $$

3. *(Unconditional native-well domination failure for exact $U_{a,2}^{\mathrm{FM}}$.)* *For each of the explicit rational triples*
   - *$(N, \rho, t) = (3, -\tfrac{19}{40}, \tfrac{4}{5})$,*
   - *$(N, \rho, t) = (4, -\tfrac{3}{10}, \tfrac{11}{20})$, $(4, -\tfrac{7}{24}, \tfrac{3}{5})$, and $(4, -\tfrac{5}{16}, \tfrac{11}{20})$,*
   - *$(N, \rho, t) = (5, -\tfrac{11}{48}, \tfrac{9}{20})$,*

   *the boundary mixed-sign point $\mathbf{y}_t := ((N-1)t, -t, \dots, -t)^\top \in \partial A = \{\mathbf{q}^\top y = 0\}$ has every pair projection $(y_{t,i}, y_{t,j})$ strictly inside $E_+ \cup E_-$ and satisfies*
   $$
   U_{a,2}^{\mathrm{FM}}(a\mathbf{y}_t) \le \min\bigl\{U_{a,2}^{\mathrm{FM}}(+a\mathbf{1}_N),\; U_{a,2}^{\mathrm{FM}}(-a\mathbf{1}_N)\bigr\} - \delta a^2
   $$
   *for some $\delta > 0$ and all sufficiently large $a$. In particular, the native basins around $\pm a\mathbf{1}_N$ carry exponentially vanishing Gibbs mass $O(e^{-\delta a^2})$ under $e^{-U_{a,2}^{\mathrm{FM}}(x)}$. Moreover, at $N = 4$, $\mathbf{y}_t$ has exactly $3$ pairs in $E_+$ and $3$ pairs in $E_-$, so the exact odd potential vanishes exponentially at $\pm a\mathbf{y}_t$:*
   $$
   \bigl|U_{a,2}^{\mathrm{FM}}(+a\mathbf{y}_t) - U_{a,2}^{\mathrm{FM}}(-a\mathbf{y}_t)\bigr| = 2\bigl|v_{a,\mathrm{odd}}^{\mathrm{FM}}(a\mathbf{y}_t)\bigr| = O(e^{-c' a^2}) \longrightarrow 0.
   $$

### Proof of Theorem 2

*Symmetry.* For any permutation $\pi \in S_N$, $\mu_a \circ \pi = \mu_a$, so $U \circ \pi \in \mathcal{V}_k(a)$ has the same $\mathcal{L}_{\mathrm{FM}}$. Averaging $v_S \circ \pi$ over $S_N$ preserves $v_S(0) = 0$ and $\operatorname{Lip}(v_S) \le 4a\|\mathbf{q}_S\|_2$ by convexity of the Lipschitz seminorm, and does not increase $\mathcal{L}_{\mathrm{FM}}$. By uniqueness of $\nabla U_{a,k}^{\mathrm{FM}}$, the averaged potential is an exact minimizer with a single symmetric $v_a^{\mathrm{FM}}$.

*Upper bound on $\mathcal{L}_{\mathrm{FM}}(U_{a,k}^{\mathrm{FM}}; \mu_a)$ (valid for every $2 \le k \le N-1$).* Consider the marginal-shifted trial potential $U_{a,k}^{\mathrm{marg}}$ with
$$
v_S^{\mathrm{marg}}(x_S) := -\binom{N-1}{k-1}^{-1}\frac{q_0}{\gamma_S}\ln\!\bigl(p\,e^{+a\gamma_S\mathbf{1}_k^\top x_S} + (1-p)\,e^{-a\gamma_S\mathbf{1}_k^\top x_S}\bigr), \qquad \gamma_S := \frac{1}{1 + (k-1)\rho} > 0.
$$
We have $v_S^{\mathrm{marg}}(0) = 0$ and $\|\nabla v_S^{\mathrm{marg}}(x_S)\|_2 \le \binom{N-1}{k-1}^{-1} a\|\mathbf{q}_S\|_2 \le \frac{1}{2}a\|\mathbf{q}_S\|_2 < 4a\|\mathbf{q}_S\|_2$, so $U_{a,k}^{\mathrm{marg}} \in \mathcal{V}_k(a)$. By Theorem 1(2), $\mathcal{L}_{\mathrm{FM}}(U_{a,k}^{\mathrm{marg}}; \mu_a) \le \mathcal{J}_a(v^{\mathrm{marg}})$. Under $X_+ \sim \mathcal{N}(+a\mathbf{1}_N, \Sigma)$, the $i$-th coordinate residual is $a q_0 \binom{N-1}{k-1}^{-1}\sum_{S \ni i}(1 - \tanh(a\gamma_S T_S + h/2))$, where $T_S := \mathbf{1}_k^\top X_{+,S} \sim \mathcal{N}(ka, \sigma_T^2)$ with $\sigma_T^2 = k(1 + (k-1)\rho) = k/\gamma_S$. By Cauchy-Schwarz over $S \ni i$, it suffices to bound $\mathbb{E}[(1 - \tanh(a\gamma_S T_S + h/2))^2]$:
- On $T_S \le 0$: $(1 - \tanh)^2 \le 4$ and $\mathbb{P}(T_S \le 0) \le \exp(-k^2 a^2 / (2\sigma_T^2)) = e^{-c_{\mathrm{ridge}}(k,\rho) a^2}$.
- On $T_S > 0$: $1 - \tanh(a\gamma_S T_S + h/2) \le 2 e^{-h} e^{-2a\gamma_S T_S}$, so its square is $\le 4 e^{-2h} e^{-4a\gamma_S T_S}$. Using $\gamma_S\sigma_T^2 = k$,
  $$
  -\frac{(T_S - ka)^2}{2\sigma_T^2} - 4a\gamma_S T_S = -\frac{T_S^2 + 6ka T_S + k^2 a^2}{2\sigma_T^2} \le -c_{\mathrm{ridge}}(k,\rho) a^2 - \frac{3ka}{\sigma_T^2}T_S,
  $$
  whose integral over $T_S > 0$ is $O(a^{-1}e^{-c_{\mathrm{ridge}}(k,\rho) a^2})$.
The identical bound holds under $X_- \sim \mathcal{N}(-a\mathbf{1}_N, \Sigma)$, giving $\mathcal{L}_{\mathrm{FM}}(U_{a,k}^{\mathrm{FM}}; \mu_a) \le C a^2 e^{-c_{\mathrm{ridge}}(k,\rho) a^2}$, hence $\liminf_{a\to\infty}(-a^{-2}\ln\mathcal{L}_{\mathrm{FM}}(U_{a,k}^{\mathrm{FM}}; \mu_a)) \ge c_{\mathrm{ridge}}(k,\rho)$.

*Symmetric $k$-body rigidity lemma.* Suppose a continuous symmetric function $w : U \to \mathbb{R}$ on an open set $U \subset \mathbb{R}^k$ satisfies $\sum_{S \in \mathcal{S}_k} w(y_S) = 0$ on a nonempty open set $\Omega \subset \mathbb{R}^N$.
- *On a symmetric open cube $I^k \subset U$ (with $I^N \subset \Omega$):* Taking the distributional mixed partial $\partial_{y_1}\cdots\partial_{y_k}$ kills every $T \neq \{1, \dots, k\}$, so $\partial_1\cdots\partial_k w = 0$ on $I^k$. Integrating along coordinate axes and averaging over $S_k$ yields $w(y_1, \dots, y_k) = \sum_{j=1}^k u(y_1, \dots, \widehat{y_j}, \dots, y_k)$ on $I^k$ for a symmetric continuous $(k-1)$-body function $u$. Substituting into $\sum_{|S|=k} w(y_S) = 0$ on $I^N$ gives $(N - k + 1)\sum_{|T|=k-1} u(y_T) = 0$ on $I^N$. Since $N - k + 1 \ge 2$, downward induction on $k$ to $k = 1$ (where $\sum_{i=1}^N u_1(y_i) = 0$ on $I^N$ implies $u_1 \equiv 0$) yields $w \equiv 0$ on $I^k$.
- *Full-ellipse rigidity for $k = 2$ on $E_+ = \pi_{12}(\Omega_+)$:* Since $\partial_1\partial_2 w = 0$ in $\mathcal{D}'(E_+)$ and $E_+$ is a convex (hence horizontally and vertically slice-connected) symmetric open set in $\mathbb{R}^2$, there exist continuous functions $f_1, f_2$ on the open interval $J := \pi_1(E_+) = \pi_2(E_+)$ such that $w(y_1, y_2) = f_1(y_1) + f_2(y_2)$ on $E_+$. By symmetry $w(y_1, y_2) = w(y_2, y_1)$, $f_1 - f_2$ is constant on $J$, so absorbing the constant gives $w(y_1, y_2) = f(y_1) + f(y_2)$ on all of $E_+$. Plugging into $\sum_{1 \le i < j \le N} w(y_i, y_j) = 0$ on $\Omega_+$ gives $(N - 1)\sum_{i=1}^N f(y_i) = 0$ on $\Omega_+$. Since $\Omega_+$ is open and $\pi_1(\Omega_+) = J$, varying $y_1$ locally while fixing $(y_2, \dots, y_N)$ shows $f$ is locally constant on the connected interval $J$, hence $f \equiv c$ and $N(N-1)c = 0 \implies c = 0 \implies w \equiv 0$ on all of $E_+$.

*Projected rigidity lemma for every $2 \le k \le N-1$ (Revision 2).* Let $\Omega \subset \mathbb{R}^N$ be a nonempty open convex set invariant under coordinate permutations, and let $E := \pi_{\{1,\dots,k\}}(\Omega)$. Then $\pi_S(\Omega) = E$ for every $S \in \mathcal{S}_k$, and $E$ is open and convex. Let $w : \mathbb{R}^k \to \mathbb{R}$ be smooth and symmetric, and suppose
$$
F(y) := \sum_{S \in \mathcal{S}_k} w_S(y) = b \sum_{i=1}^N y_i + C \qquad \text{for all } y \in \Omega,
$$
where $w_S(y) := w(y_S)$ and $b, C \in \mathbb{R}$. Then $\nabla w(z) = \binom{N-1}{k-1}^{-1} b\,\mathbf{1}_k$ for every $z \in E$. No cube in $\Omega$ is assumed.

*Proof of the projected rigidity lemma.* For nonempty $A \subseteq \{1,\dots,N\}$ write $D_A := \prod_{i \in A}\partial_{y_i}$. Then $D_A w_S = 0$ whenever $A \not\subseteq S$.

First let $|A| = k$. The only $S \in \mathcal{S}_k$ containing $A$ is $S = A$, so $D_A F = D_A w_A$. The left side vanishes on $\Omega$ because $k \ge 2$ and $F$ is affine there. Every point of $E$ lifts to a point of $\Omega$, hence all mixed derivatives of $w$ of order $k$ in distinct variables vanish on $E$.

Now descend on $m = k-1, k-2, \dots, 1$. Assume that all mixed derivatives of $w$ of order $m+1$ in distinct variables vanish on $E$. Fix $R \subset \{1,\dots,N\}$ with $|R| = m$. For each $S \in \mathcal{S}_k$ with $S \supseteq R$ and each $j \in S \setminus R$, the $j$-th derivative of the function $z \mapsto D_R w_S$ (viewed on $\mathbb{R}^S$) is the mixed derivative $D_{R \cup \{j\}}$, hence vanishes on $E$. If $y, y' \in \Omega$ and $y_R = y'_R$, the segment joining $y_S$ and $y'_S$ lies in the convex set $E$, and along it the only changing coordinates are in $S \setminus R$. Therefore
$$
D_R w_S(y) = D_R w_S(y') \qquad \text{whenever } y, y' \in \Omega,\ y_R = y'_R.
$$

Next compare two sets $S, S' \in \mathcal{S}_k$ both containing $R$. Choose a permutation $\pi$ of $\{1,\dots,N\}$ fixing every element of $R$ and mapping $S$ onto $S'$, and define $(P_\pi y)_{\pi(i)} := y_i$. Then $P_\pi y \in \Omega$, $(P_\pi y)_R = y_R$, and symmetry of $w$ gives $w_{S'}(P_\pi y) = w_S(y)$. Differentiating in the coordinates of $R$, which $\pi$ fixes, gives $(D_R w_{S'})(P_\pi y) = D_R w_S(y)$. By the previous paragraph, $(D_R w_{S'})(P_\pi y) = (D_R w_{S'})(y)$. Thus all $S \supseteq R$ contribute the same value at $y$. There are $\binom{N-m}{k-m} \ge 1$ such sets, and sets not containing $R$ contribute zero, so for every $S \supseteq R$ and $y \in \Omega$,
$$
D_R F(y) = \binom{N-m}{k-m}\, D_R w_S(y).
$$
If $m \ge 2$, then $D_R F = 0$ on $\Omega$, so all mixed derivatives of $w$ of order $m$ in distinct variables vanish on $E$. This continues the induction. If $m = 1$ and $R = \{i\}$, then $D_R F = b$, so $\partial_i w_S(y) = \binom{N-1}{k-1}^{-1} b$. Since every $z \in E$ lifts to $\Omega$ and $i \in S$ is arbitrary, this proves the lemma.

*Geometry of the origin.* For integers $1 \le d \le N$ write $c_d := \frac{d}{2(1+(d-1)\rho)}$. Then
$$
c_{d+1} - c_d = \frac{1-\rho}{2\bigl(1+d\rho\bigr)\bigl(1+(d-1)\rho\bigr)} > 0 \qquad (1 \le d < N),
$$
because $1 + d\rho \ge \min\{1, 1+(N-1)\rho\} > 0$. In particular $I_N^{\pm}(0) = c_N > c_k = c_{\mathrm{ridge}}(k,\rho)$. Consequently, for every $0 < \eta' \le c_N - c_k$, the origin is not in $\Omega_{\pm}^{\eta'}$, and no cube $(-\delta,\delta)^N$ with $\delta > 0$ is contained in $\Omega_{\pm}^{\eta'}$.

The projected origin does lift into $\Omega_{\pm}^{\eta'}$. Fix $S \in \mathcal{S}_k$, let $\gamma := \frac{1}{1+(k-1)\rho}$ and $\sigma \in \{+1,-1\}$, and define $y^{(\sigma,S)} \in \mathbb{R}^N$ by
$$
y^{(\sigma,S)}_i := 0 \quad (i \in S), \qquad y^{(\sigma,S)}_j := \sigma\bigl(1 - k\gamma\rho\bigr) \quad (j \notin S).
$$
Let $r \in \mathbb{R}^N$ be $r_i = -\sigma\gamma$ for $i \in S$ and $r_j = 0$ for $j \notin S$. For $i \in S$, $(\Sigma r)_i = -\sigma\gamma\bigl(1+(k-1)\rho\bigr) = -\sigma = y^{(\sigma,S)}_i - \sigma$. For $j \notin S$, $(\Sigma r)_j = -\sigma k\rho\gamma = y^{(\sigma,S)}_j - \sigma$. Hence $\Sigma^{-1}(y^{(\sigma,S)} - \sigma\mathbf{1}_N) = r$ and
$$
I_N^{\sigma}\bigl(y^{(\sigma,S)}\bigr) = \frac{1}{2} k \gamma = c_{\mathrm{ridge}}(k,\rho).
$$
Therefore $0 \in \pi_S(\Omega_+^{\zeta}) \cap \pi_S(\Omega_-^{\zeta})$ for every $\zeta > 0$.

*Lower bound on $\mathcal{L}_{\mathrm{FM}}(U_{a,k}^{\mathrm{FM}}; \mu_a)$ (completing Part 1).* Suppose for contradiction that along a sequence $a_j \to \infty$, $\mathcal{L}_{\mathrm{FM}}(U_{a_j,k}^{\mathrm{FM}}; \mu_{a_j}) \le e^{-(c_{\mathrm{ridge}} + 2\eta)a_j^2}$ for some $\eta > 0$. By Theorem 1(2) and $\mathbb{E}[\operatorname{sech}^2(a\mathbf{q}^\top X + h/2)] = O(e^{-\frac{1}{2}\mathbf{q}^\top\mathbf{m}\,a^2})$ (with $\frac{1}{2}\mathbf{q}^\top\mathbf{m} = \frac{N}{2(1+(N-1)\rho)} > \frac{k}{2(1+(k-1)\rho)} = c_{\mathrm{ridge}}(k,\rho)$ strictly for $k < N$ and $\rho < 1$), we have $\mathcal{J}_{a_j}(v_{a_j}^{\mathrm{FM}}) = O(e^{-(c_{\mathrm{ridge}} + 2\eta')a_j^2})$ for some $\eta' \in (0, \eta]$. On $\Omega_{\pm}^{\eta'} := \{I_N^{\pm}(y) < c_{\mathrm{ridge}} + \eta'\}$, $\mathcal{N}(\pm a_j\mathbf{1}_N, \Sigma)(a_j y) \ge c_K e^{-(c_{\mathrm{ridge}} + \eta')a_j^2}$ on any compact $K \subset \Omega_{\pm}^{\eta'}$, so $\|\nabla_y \sum_S \tilde{v}_{a_j}^{\mathrm{FM}}(y_S) \pm \mathbf{q}\|_{L^2(K)} \to 0$. Since $\operatorname{Lip}(\tilde{v}_{a_j}^{\mathrm{FM}}) \le 4\|\mathbf{q}_S\|_2$ and $\tilde{v}_{a_j}^{\mathrm{FM}}(0) = 0$, Arzela-Ascoli gives a subsequential locally uniform limit $\tilde{v}_\infty$ satisfying $\sum_S \tilde{v}_\infty(y_S) + \mathbf{q}^\top y - C_+ = 0$ on $\Omega_+^{\eta'}$ and $\sum_S \tilde{v}_\infty(y_S) - \mathbf{q}^\top y - C_- = 0$ on $\Omega_-^{\eta'}$. Because $I_k^{\pm}(0) = \frac{1}{2}\mathbf{1}_k^\top \Sigma_{SS}^{-1}\mathbf{1}_k = c_{\mathrm{ridge}}(k,\rho) < c_{\mathrm{ridge}} + \eta'$, the projected origin lies in both $\pi_S(\Omega_+^{\eta'})$ and $\pi_S(\Omega_-^{\eta'})$, with the explicit lifts given above; this does not mean that the origin of $\mathbb{R}^N$ lies in $\Omega_{\pm}^{\eta'}$.

The limit $\tilde{v}_\infty$ is continuous and symmetric, but need not be smooth. Let $\varphi \ge 0$ be a smooth even function on $\mathbb{R}$, supported in $(-1,1)$, with integral $1$, and set $\varphi_\varepsilon(t) := \varepsilon^{-1}\varphi(t/\varepsilon)$ and $K_\varepsilon^{(d)}(u) := \prod_{i=1}^d \varphi_\varepsilon(u_i)$. Define $w_\varepsilon := \tilde{v}_\infty * K_\varepsilon^{(k)}$, which is smooth and symmetric. Integrating out the complementary coordinates gives
$$
\int_{\mathbb{R}^N}\left(\sum_S \tilde{v}_\infty((y-u)_S)\right)K_\varepsilon^{(N)}(u)\,\mathrm{d}u = \sum_S w_\varepsilon(y_S).
$$
The closed ellipsoid $\{y : I_N^{\pm}(y) \le c_{\mathrm{ridge}} + \eta'/2\}$ is compact and contained in the open set $\Omega_{\pm}^{\eta'}$, so the distance between it and the complement of $\Omega_{\pm}^{\eta'}$ is positive. Choose one $\varepsilon > 0$ small enough for both signs that every $y \in \Omega_{\pm}^{\eta'/2}$ and every $\|u\|_\infty < \varepsilon$ satisfy $y-u \in \Omega_{\pm}^{\eta'}$. Since $K_\varepsilon^{(N)}$ is even, convolving the affine functions preserves them:
$$
\sum_S w_\varepsilon(y_S) = -q_0\sum_{i=1}^N y_i + C_+ \quad\text{on }\Omega_+^{\eta'/2}, \qquad
\sum_S w_\varepsilon(y_S) = +q_0\sum_{i=1}^N y_i + C_- \quad\text{on }\Omega_-^{\eta'/2}.
$$
Both $\Omega_{\pm}^{\eta'/2}$ are nonempty open convex sets invariant under coordinate permutations. The projected rigidity lemma therefore gives $\nabla w_\varepsilon = -\binom{N-1}{k-1}^{-1}q_0\mathbf{1}_k$ on $\pi_S(\Omega_+^{\eta'/2})$ and $\nabla w_\varepsilon = +\binom{N-1}{k-1}^{-1}q_0\mathbf{1}_k$ on $\pi_S(\Omega_-^{\eta'/2})$. Both projections contain $0$, by the lifts above with $\zeta = \eta'/2$. Evaluating at $0$ contradicts $q_0 > 0$. This holds for every $2 \le k \le N-1$ and every $\eta' > 0$.

*Part 2 (Full-ellipse rigidity for $k = 2$ and odd-potential constancy).* By the upper bound $\mathcal{J}_a(v_a^{\mathrm{FM}}) \le C a^2 e^{-c_{\mathrm{ridge}}(2,\rho) a^2}$, any subsequential locally uniform limit $\tilde{v}_\infty$ of $\tilde{v}_a^{\mathrm{FM}}$ satisfies $\sum_{i<j} \tilde{v}_\infty(y_i, y_j) + \mathbf{q}^\top y - C_+ = 0$ on $\Omega_+$ and $\sum_{i<j} \tilde{v}_\infty(y_i, y_j) - \mathbf{q}^\top y - C_- = 0$ on $\Omega_-$. Full-ellipse rigidity yields $\tilde{v}_\infty(y_1, y_2) = \mp \frac{q_0}{N-1}(y_1 + y_2) + C_{\pm}/\binom{N}{2}$ on $E_{\pm}$. Since $(0, 0) \in \partial E_+ \cap \partial E_-$ (as $I_2^{\pm}(0,0) = c_{\mathrm{ridge}}(2,\rho)$) and $\tilde{v}_\infty$ is continuous with $\tilde{v}_\infty(0,0) = 0$, letting $(y_1, y_2) \to (0,0)$ inside $E_{\pm}$ forces $C_+ = C_- = 0$. Uniqueness of the limit on $E_+ \cup E_-$ gives uniform convergence of the full family $\tilde{v}_a^{\mathrm{FM}}$ on compacts of $E_{\pm}$.

For the unscaled odd part $u_a(y_1, y_2) := v_{a,\mathrm{odd}}^{\mathrm{FM}}(a y_1, a y_2)$, Theorem 1(2) gives $\mathbb{E}_+[\|\nabla_x v_{a,\mathrm{odd}}^{\mathrm{FM}}(X_+)\|_2^2] \le \mathcal{J}_a(v_a^{\mathrm{FM}})/(1 - \beta_p^2) \le C' a^2 e^{-c_{\mathrm{ridge}} a^2}$. On any convex compact $K \subset \Omega_+$, $\|\nabla_y \sum_{i<j} u_a(y_i, y_j)\|_{L^2(K)} \le C_K e^{-\delta_K a^2}$, so by the Poincare-Wirtinger inequality there exists $\bar{C}_a \in \mathbb{R}$ with $\|\sum_{i<j} u_a(y_i, y_j) - \bar{C}_a\|_{L^2(K)} \le C_K' e^{-\delta_K a^2}$. Covering any compact $K_2 \subset E_+$ by finitely many axis-aligned rectangles inside $E_+$ and mollifying $u_a$ on balls of radius $r_a := e^{-\frac{1}{2(N+1)}\delta_K a^2}$ (using $\operatorname{Lip}(u_a) \le 4\sqrt{2}q_0 a^2$, so the mollification error is $O(a^2 r_a) = O(e^{-c_K a^2})$ while the $L^2$-to-$L^\infty$ averaging factor is $r_a^{-N/2} e^{-\delta_K a^2} = O(e^{-c_K a^2})$), the same 2D finite-difference rigidity argument gives $\sup_{(y_1,y_2) \in K_2} |u_a(y_1, y_2) - \bar{C}_a/\binom{N}{2}| = O(e^{-c_K a^2})$.

*Part 3.* For each listed rational witness $(N, \rho, t)$, verify_certificate.py verifies in exact Fraction arithmetic that $\Sigma \succ 0$, $q_0 > 0$, $\mathbf{q}^\top\mathbf{y}_t = 0$, every positive pair $((N-1)t, -t)$ satisfies $I_2^+((N-1)t, -t) < c_{\mathrm{ridge}}(2, \rho)$, every negative pair $(-t, -t)$ satisfies $I_2^-(-t, -t) < c_{\mathrm{ridge}}(2, \rho)$, and
$$
\lim_{a\to\infty} \frac{U_{a,2}^{\mathrm{FM}}(a\mathbf{y}_t)}{a^2} = \frac{1}{2}\mathbf{y}_t^\top\Sigma^{-1}\mathbf{y}_t - \frac{q_0}{N-1}\sum_{i<j}|y_{t,i} + y_{t,j}| < -\frac{N q_0}{2} = \lim_{a\to\infty} \frac{U_{a,2}^{\mathrm{FM}}(\pm a\mathbf{1}_N)}{a^2}.
$$
At $N = 4$, $\mathbf{y}_t = (3t, -t, -t, -t)$ has $3$ pairs $(3t, -t) \in E_+$ and $3$ pairs $(-t, -t) \in E_-$, so $(t, t) \in E_+$ and by oddness $v_{a,\mathrm{odd}}^{\mathrm{FM}}(-at, -at) = -v_{a,\mathrm{odd}}^{\mathrm{FM}}(at, at)$. Thus
$$
v_{a,\mathrm{odd}}^{\mathrm{FM}}(a\mathbf{y}_t) = 3\bigl(v_{a,\mathrm{odd}}^{\mathrm{FM}}(3at, -at) - v_{a,\mathrm{odd}}^{\mathrm{FM}}(at, at)\bigr) = O(e^{-c' a^2}) \longrightarrow 0. \qquad \square
$$

---

## 4. Theorem 3: Exact Disproof of the Marginal-Shifted Ridge Conjecture ($U_{a,2}^{\mathrm{marg}}$) under $q_i m_i > 0$

Recall the marginal-shifted $k$-body ridge trial potential $U_{a,k}^{\mathrm{marg}} \in \mathcal{V}_k(a)$ with equal weights $c_S = \binom{N-1}{k-1}^{-1}$:
$$
U_{a,k}^{\mathrm{marg}}(x) := \frac{1}{2}x^\top\Sigma^{-1}x - \sum_{S \in \mathcal{S}_k} \frac{c_S}{\alpha_S}\ln\!\bigl(p\,e^{+a\alpha_S\mathbf{q}_S^\top x_S} + (1-p)\,e^{-a\alpha_S\mathbf{q}_S^\top x_S}\bigr), \qquad \alpha_S := \frac{\mathbf{q}_S^\top\mathbf{m}_S}{\mathbf{q}_S^\top\Sigma_{SS}\mathbf{q}_S} > 0,
$$
whose asymptotic step per subset is $\delta_S = (c_S / \alpha_S)\,\Delta G_{\mathrm{fold}}$, so $\sum_S \delta_S / \Delta G_{\mathrm{fold}} = R_{\mathrm{ridge}}$. While $U_{a,2}^{\mathrm{marg}}$ gave ratio $\frac{5}{4} > 1$ at the proposer's $N = 3, \rho = -\frac{3}{8}$ example, we prove it fails completely (both to $0$ and to strictly negative values) under $q_i m_i > 0$.

**Theorem 3.** *For every $p \in (0, \tfrac{1}{2})$, the marginal-shifted trial $U_{a,2}^{\mathrm{marg}}$ lies strictly in the interior of $\mathcal{V}_2(a)$ and violates $\liminf_{a\to\infty} \Delta G_{\mathrm{fold}}(U_{a,2}^{\mathrm{marg}})/\Delta G_{\mathrm{fold}} \ge 1$ under $q_i m_i > 0$ in both equicorrelated and anisotropic regimes:*

1. *(Equicorrelated zero-gap collapse at $N = 4, k = 2$.)* *For $\mathbf{m} = \mathbf{1}_4$ and $\Sigma = (1-\rho)I_4 + \rho\mathbf{1}_4\mathbf{1}_4^\top$ with $\rho = -\frac{1}{4}$ (more generally any $\rho \in (-\frac{1}{3}, -\frac{1}{5})$), $\Sigma \succ 0$ and $q_i m_i = 4 > 0$. Across all $2^6 = 64$ sign patterns ($46$ self-consistent), the unique global minima of $U_{a,2}^{\mathrm{marg}}$ are the $8$ permutations of $\pm a(5, -\frac{5}{3}, -\frac{5}{3}, -\frac{5}{3})^\top$, with leading energy $-\frac{40}{3}a^2 < -8a^2 = E_{\mathrm{nat}}$. Every dominant well satisfies $\mathbf{q}^\top x^* = 0$ and $\sum_S \sigma_S\delta_S = 0$, giving*
   $$
   \lim_{a\to\infty} \frac{\Delta G_{\mathrm{fold}}(U_{a,2}^{\mathrm{marg}})}{\Delta G_{\mathrm{fold}}} = 0 < 1.
   $$
   *Perturbing to $\mathbf{m} = (\frac{21}{20}, 1, 1, 1)^\top$ preserves $q_i m_i > 0$ ($\mathbf{q} = (\frac{102}{25}, \frac{101}{25}, \frac{101}{25}, \frac{101}{25})^\top$) and produces a unique dominant well strictly inside $A$ ($\mathbf{q}^\top x^* = +\frac{61}{250}a > 0$, energy $-\frac{103531}{7500}a^2 < -\frac{4101}{500}a^2 = E_{\mathrm{nat}}$) with strictly negative limiting gap ratio*
   $$
   \lim_{a\to\infty} \frac{\Delta G_{\mathrm{fold}}(U_{a,2}^{\mathrm{marg}})}{\Delta G_{\mathrm{fold}}} = -\frac{12383}{208100} \approx -0.059505 < 0.
   $$

2. *(Anisotropic strict sign-inversion at $N = 3, k = 2$.)* *For*
   $$
   \Sigma = \begin{pmatrix} 2 & -1 & -1 \\ -1 & 2 & -1 \\ -1 & -1 & 3 \end{pmatrix} \succ 0 \quad (\text{principal minors } 2, 3, 3), \qquad
   \mathbf{m} = \begin{pmatrix} 1 \\ 2 \\ 1/20 \end{pmatrix},
   $$
   *we have $\mathbf{q} = \Sigma^{-1}\mathbf{m} = (\frac{263}{60}, \frac{283}{60}, \frac{61}{20})^\top$ (so $q_i m_i > 0$ for all $i$). Across all $2^3 = 8$ sign patterns, the unique dominant well in $A$ is $\sigma = (+1, -1, +1)$ with $\mathbf{q}^\top x^* = \frac{283}{30}a > 0$ and leading energy $-\frac{80089}{3600}a^2 < -\frac{16763}{2400}a^2 = E_{\mathrm{nat}}$, yielding the exact strictly negative limiting gap ratio*
   $$
   \lim_{a\to\infty} \frac{\Delta G_{\mathrm{fold}}(U_{a,2}^{\mathrm{marg}})}{\Delta G_{\mathrm{fold}}} = -\frac{606968890053}{1038087544820} \approx -0.584700 < 0.
   $$

### Proof of Theorem 3

Writing $\ln(p e^u + (1-p) e^{-u}) = |u| + \phi(u)$ with $|\phi(u)| \le |\ln p|$ uniformly on $\mathbb{R}$, partition $\mathbb{R}^N$ (up to null hyperplanes) into sign cones $C_\sigma = \{x : \sigma_S \mathbf{q}_S^\top x_S > 0\ \forall S \in \mathcal{S}_2\}$. On each cone $C_\sigma$, completing the square gives $U_{a,2}^{\mathrm{marg}}(x) = \frac{1}{2}(x - a\Sigma\mathbf{g}_\sigma)^\top\Sigma^{-1}(x - a\Sigma\mathbf{g}_\sigma) - \frac{1}{2}a^2\mathbf{g}_\sigma^\top\Sigma\mathbf{g}_\sigma - \sum_S (c_S/\alpha_S)\phi(a\alpha_S\mathbf{q}_S^\top x_S)$, where $\mathbf{g}_\sigma = c_{\mathrm{eq}}\sum_S \sigma_S \widetilde{\mathbf{q}}_S$. By Laplace's method, the partition function on $A$ (resp. $B$) is dominated by the self-consistent cones ($a\Sigma\mathbf{g}_\sigma \in C_\sigma$) of minimum leading energy $-\frac{1}{2}a^2\mathbf{g}_\sigma^\top\Sigma\mathbf{g}_\sigma$, all of which share the same Hessian $\Sigma^{-1} + O(e^{-ca^2})$. Exhaustive exact rational enumeration of all $64$ (Part 1) and $8$ (Part 2) sign patterns in verify_certificate.py certifies every SPD minor, positive alignment $q_i m_i > 0$, self-consistency condition, strict energy dominance over $\pm a\mathbf{m}$, half-space membership, and exact gap ratio. $\square$

---

## 5. Theorem 4: Exact Signed- vs. Nonnegative-Weight Dichotomy for $R_{\mathrm{ridge}}$

**Theorem 4.** *Let $(N, k, \mathbf{m}, \Sigma)$ satisfy $N \ge 3$, $2 \le k \le N - 1$, $\Sigma \in \mathbb{S}_{++}^N$, and $q_i m_i > 0$ for all $i$. Define $R_{\mathrm{ridge}}(\Sigma, \mathbf{m}; k, c) := \sum_{S \in \mathcal{S}_k} c_S \frac{\mathbf{q}_S^\top \Sigma_{SS} \mathbf{q}_S}{\mathbf{q}_S^\top \mathbf{m}_S}$ on the affine constraint subspace $\mathcal{C} := \{c \in \mathbb{R}^{\mathcal{S}_k} : \sum_{S \ni i} c_S = 1\ \forall i\}$.*

1. *(Strict lower bound for nonnegative weights.)* *For every $c \in \mathcal{C}$ with $c_S \ge 0$ for all $S$,*
   $$
   R_{\mathrm{ridge}}(\Sigma, \mathbf{m}; k, c) > 1 \qquad (\text{strictly}).
   $$

2. *(Generic unboundedness below for signed weights at $N = 4, k = 2$.)* *For $N = 4, k = 2$, $\inf_{c \in \mathcal{C}} R_{\mathrm{ridge}}(\Sigma, \mathbf{m}; 2, c) = -\infty$ if and only if the three perfect-matching sums $r_{12} + r_{34}$, $r_{13} + r_{24}$, $r_{14} + r_{23}$ (where $r_S := (\mathbf{q}_S^\top\Sigma_{SS}\mathbf{q}_S)/(\mathbf{q}_S^\top\mathbf{m}_S)$) are not all equal. In particular, for the positively aligned tridiagonal SPD covariance $\Sigma_{ij} = \mathbf{1}_{i=j} + \frac{1}{4}\mathbf{1}_{|i-j|=1}$ and $\mathbf{m} = \mathbf{1}_4$ ($\mathbf{q} = (\frac{16}{19}, \frac{12}{19}, \frac{12}{19}, \frac{16}{19})^\top$), the three matching sums are $\frac{248}{133}, \frac{200}{133}, \frac{217}{133}$ (distinct), and the explicit signed weight $c = \frac{1}{3}\mathbf{1}_6 - 10\,d^{(1)} \in \mathcal{C}$ achieves $R_{\mathrm{ridge}} = -\frac{775}{399} < -1$.*

### Proof of Theorem 4

*Part 1.* Set $\mathbf{v}_S := \Sigma^{1/2}\widetilde{\mathbf{q}}_S \in \mathbb{R}^N$. Then $\|\mathbf{v}_S\|_2^2 = \mathbf{q}_S^\top\Sigma_{SS}\mathbf{q}_S$, $\sum_S c_S\mathbf{v}_S = \Sigma^{1/2}\mathbf{q} = \Sigma^{-1/2}\mathbf{m}$, and $\sum_S c_S(\mathbf{q}_S^\top\mathbf{m}_S) = \mathbf{q}^\top\mathbf{m} = \|\Sigma^{-1/2}\mathbf{m}\|_2^2 > 0$. By Cauchy-Schwarz (vector Titu's lemma) on $\{S : c_S > 0\}$ (where $\mathbf{q}_S^\top\mathbf{m}_S > 0$),
$$
R_{\mathrm{ridge}}(\Sigma, \mathbf{m}; k, c)\,(\mathbf{q}^\top\mathbf{m}) = \left(\sum_S c_S \frac{\|\mathbf{v}_S\|_2^2}{\mathbf{q}_S^\top\mathbf{m}_S}\right)\left(\sum_S c_S(\mathbf{q}_S^\top\mathbf{m}_S)\right) \ge \left\|\sum_S c_S\mathbf{v}_S\right\|_2^2 = \mathbf{q}^\top\mathbf{m},
$$
with equality if and only if $\mathbf{v}_S \propto \Sigma^{-1/2}\mathbf{m}$ (equivalently $\widetilde{\mathbf{q}}_S \propto \mathbf{q}$) for every $S$ with $c_S > 0$. Because $q_i \neq 0$ for all $i$ and $|S| = k < N$, $\widetilde{\mathbf{q}}_S$ vanishes outside $S$ and cannot be parallel to $\mathbf{q}$. Hence $R_{\mathrm{ridge}} > 1$ strictly.

*Part 2.* For $N = 4, k = 2$, the $4 \times 6$ incidence matrix has rank $4$ and $2$-dimensional nullspace spanned by the $4$-cycle vectors $d^{(1)} = (1, -1, 0, 0, -1, 1)$ and $d^{(2)} = (1, 0, -1, -1, 0, 1)$ on $\{(1,2),(1,3),(1,4),(2,3),(2,4),(3,4)\}$. Since $R_{\mathrm{ridge}}$ is affine on $\mathcal{C}$, it is bounded below on $\mathcal{C}$ if and only if $d^{(1)}\cdot r = d^{(2)}\cdot r = 0$, i.e., $r_{12} + r_{34} = r_{13} + r_{24} = r_{14} + r_{23}$. The tridiagonal witness is certified in exact rational arithmetic in verify_certificate.py. $\square$

---

## 6. Exact Remaining Open Obstruction and Conditional Disproof Corollary

**Corollary (Conditional Disproof of PC-91251 at $N = 4, k = 2$).** *For $N = 4, k = 2, \mathbf{m} = \mathbf{1}_4, \Sigma = (1 - \rho)I_4 + \rho\mathbf{1}_4\mathbf{1}_4^\top$ with $\rho \in (-\frac{1}{3}, -\frac{1}{5})$ (for instance $\rho = -\frac{1}{4}$ or $-\frac{3}{10}$), if the global minima of the exact rescaled even minimizer $\tilde{U}_{a,\mathrm{even}}^{\mathrm{FM}}(y) = \frac{1}{2}y^\top\Sigma^{-1}y + \sum_{1\le i<j\le 4}\tilde{v}_{a,\mathrm{even}}^{\mathrm{FM}}(y_i, y_j)$ lie on $S_4$-orbits of type $(y_1^*, y_2^*, y_2^*, y_2^*)$ with $y_1^* + y_2^* > 0 > y_2^*$ and $v_{a,\mathrm{odd}}^{\mathrm{FM}}(a y_1^*, a y_2^*) + v_{a,\mathrm{odd}}^{\mathrm{FM}}(a y_2^*, a y_2^*) \to 0$ (as observed numerically in our smooth-basis 4D single-Gaussian variational solver, where at $\rho = -\frac{1}{4}, a = 2.0$ the mixed well at $a(4.724, -1.550, -1.550, -1.550)$ beats the native well by $16.41$ with $\tilde{\psi}_a \approx 0.1335 \to 0$), then $\lim_{a\to\infty} \Delta G_{\mathrm{fold}}(U_{a,2}^{\mathrm{FM}}) / \Delta G_{\mathrm{fold}} = 0 < 1$, answering PC-91251 in the negative.*

**Why energy-comparison arguments alone cannot close the remaining gap.** By Theorem 2(1), $\mathcal{L}_{\mathrm{FM}}(U_{a,2}^{\mathrm{FM}}; \mu_a) \asymp e^{-c_{\mathrm{ridge}}(2,\rho) a^2}$. Modifying $v_a$ strictly outside $E_+ \cup E_-$ (where $I_2^{\pm}(y_1, y_2) > c_{\mathrm{ridge}} + \eta$) perturbs $\mathcal{L}_{\mathrm{FM}}$ by only $O(e^{-(c_{\mathrm{ridge}}+\eta)a^2}) = o(\mathcal{L}_{\mathrm{FM}}(U_{a,2}^{\mathrm{FM}}; \mu_a))$, yet can create arbitrarily deep wells (up to the Lipschitz cap $4a\|\mathbf{q}_S\|_2$) outside $(E_+ \cup E_-)^6$. Closing the remaining gap therefore requires a pointwise elliptic comparison / regularity bound for the nonlocal coupled $2$D g-YBG obstacle PDE outside $E_+ \cup E_-$.

## Reference

- Physics Commons Issue #10972 (PC-91251), *Does exact k-body variational force matching always asymptotically overestimate or preserve the folding free-energy gap of positively aligned two-state Gaussian mixtures?*, https://github.com/OpenRSI-Foundation/physics-commons/issues/10972.
