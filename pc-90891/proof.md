# PC-90891: Exact Arrhenius Barrier, Local Glauber-Davies Lower Bound, Non-Abelian Obstructions, and Conditional Reduction for the 2D Kitaev Quantum Double Model

## 1. Setup and Conventions

Let $G$ be a finite group with identity $e \in G$, order $|G|$, conjugacy-class count $k(G) = |\mathrm{Conj}(G)|$, and center $Z(G)$. For each integer $N \ge 2$, let $\Lambda_N$ be the periodic $N \times N$ square lattice on the torus $T^2$, with vertices $\mathcal{V}_N = \mathbb{Z}_N \times \mathbb{Z}_N$ ($|\mathcal{V}_N| = N^2$), plaquettes $\mathcal{P}_N$ ($|\mathcal{P}_N| = N^2$), and oriented edges $\mathcal{E}_N$ ($|\mathcal{E}_N| = 2N^2$, all horizontal edges oriented left and all vertical edges oriented downward). On each edge $x \in \mathcal{E}_N$, $\mathcal{H}_x = \ell^2(G)$ has orthonormal basis $\{|g\rangle : g \in G\}$ and left/right regular actions $L^g|h\rangle = |gh\rangle$, $R^g|h\rangle = |hg^{-1}\rangle$. The global Hilbert space is $\mathcal{H}_{\Lambda_N} = \bigotimes_{x \in \mathcal{E}_N} \mathcal{H}_x$.

For each star $s$ (edges ordered N, E, S, W around vertex $v$) and plaquette $p$ (boundary edges ordered top $g_1$, left $g_2$, bottom $g_3$, right $g_4$):
$$A_s(g) = R^g_{\mathrm{N}} \otimes R^g_{\mathrm{E}} \otimes L^g_{\mathrm{S}} \otimes L^g_{\mathrm{W}}, \qquad A_s = \frac{1}{|G|} \sum_{g \in G} A_s(g),$$
$$B_p = \sum_{g_1, g_2, g_3, g_4 \in G} \delta_e(g_1 g_2 g_3^{-1} g_4^{-1})\, |g_1, g_2, g_3, g_4\rangle\langle g_1, g_2, g_3, g_4|.$$
The Kitaev quantum double Hamiltonian is $H_N = -\sum_{s \in \mathcal{S}_N} A_s - \sum_{p \in \mathcal{P}_N} B_p$. For $\beta > 0$, let $\sigma_\beta = e^{-\beta H_N}/Z_\beta$ ($Z_\beta = \operatorname{Tr}(e^{-\beta H_N})$), let $W_x = \{(\mathbb{1}_x \otimes O)\sigma_\beta^{1/2} : O \in \mathcal{B}(\mathcal{H}_{\mathcal{E}_N \setminus \{x\}})\}$, let $\Pi_x$ be the Hilbert-Schmidt orthogonal projection onto $W_x$, and define the canonical purified Hamiltonian
$$\mathbf{H}_{\Lambda_N, \beta} = \sum_{x \in \mathcal{E}_N} (\mathrm{Id} - \Pi_x).$$
The Heisenberg-picture local Glauber-Davies generator is
$$\mathcal{L}_{N,\beta}(Q) = i[H_N, Q] + \sum_{x \in \mathcal{E}_N} \mathcal{D}_{x,\beta}(Q), \qquad \mathcal{D}_{x,\beta}(Q) = \sum_{\alpha=1}^{|G|^2} \sum_{\omega} \hat{g}(\omega)\Bigl(S_{x,\alpha}(\omega)^\dagger Q S_{x,\alpha}(\omega) - \tfrac{1}{2}\{S_{x,\alpha}(\omega)^\dagger S_{x,\alpha}(\omega), Q\}_+\Bigr),$$
where $\{S_{x,\alpha}\}_{\alpha=1}^{|G|^2}$ is an orthonormal basis of $\mathcal{B}(\mathcal{H}_x)$ under $\langle X, Y\rangle = |G|^{-1}\operatorname{Tr}(X^\dagger Y)$, $e^{itH_N} S_{x,\alpha} e^{-itH_N} = \sum_\omega S_{x,\alpha}(\omega) e^{-i\omega t}$, and $\hat{g}(\omega) = (1 + e^{-\beta\omega})^{-1}$.

---

## 2. Theorem 1: Commuting Algebra, Torus Ground-State Degeneracy, and the Non-Abelian $\Delta E = 1$ Spectral-Gap Dichotomy

**Theorem 1.** *For every finite group $G$ and every integer $N \ge 2$:*
1. *(Exact local algebra.)* *All $A_s$ and $B_p$ are mutually commuting orthogonal projections. At each plaquette $p$, $A_s(g)$ conjugates the plaquette holonomy $h_p = g_1 g_2 g_3^{-1} g_4^{-1}$ by $g$ at the top-right corner $v_{\mathrm{TR}}$ ($h_p \mapsto g h_p g^{-1}$) and leaves $h_p$ identically invariant at the other three corners ($v_{\mathrm{TL}}, v_{\mathrm{BL}}, v_{\mathrm{BR}}$).*
2. *(Exact torus ground-state degeneracy.)* *The ground-space dimension $P_{\mathrm{GS}} = \prod_s A_s \prod_p B_p$ is independent of $N$ and equals*
   $$\mathrm{GSD}(G) := \operatorname{Tr}(P_{\mathrm{GS}}) = \frac{|\{(a,b,c) \in G^3 : [a,b] = [a,c] = [b,c] = e\}|}{|G|} = \sum_{C \in \mathrm{Conj}(G)} k(C_G(g_C)) = |\mathrm{Irr}(\mathcal{D}(G))|.$$
3. *(Exact single-defect multiplicities and spectral-gap dichotomy.)* *For any fixed plaquette $p_0 \in \mathcal{P}_N$ and any fixed star $s_0 \in \mathcal{S}_N$, the dimensions of the single-plaquette-defect and single-star-defect subspaces at energy $\Delta E = 1$ above the ground state are*
   $$d_{\mathrm{1p}}(G) := \operatorname{Tr}\!\left(\Bigl(\prod_{s} A_s\Bigr)(\mathbb{1} - B_{p_0}) \prod_{p \ne p_0} B_p\right) = \frac{1}{|G|} \sum_{\substack{(a,b) \in G^2 \\ [a,b] \ne e}} |C_G(a) \cap C_G(b)|,$$
   $$d_{\mathrm{1s}}(G) := \operatorname{Tr}\!\left((\mathbb{1} - A_{s_0})\Bigl(\prod_{s \ne s_0} A_s\Bigr)\prod_{p} B_p\right) = |G|\,k(G) - \mathrm{GSD}(G).$$
   *Moreover, $d_{\mathrm{1p}}(G) = 0 \iff d_{\mathrm{1s}}(G) = 0 \iff G$ is Abelian. Hence the spectral gap of $H_N$ on the torus satisfies the sharp dichotomy*
   $$\Delta(H_N) = \begin{cases} 2 & \text{if } G \text{ is Abelian}, \\ 1 & \text{if } G \text{ is non-Abelian}. \end{cases}$$

**Proof.**
*(1)* That $A_s(g) A_s(h) = A_s(gh)$ and $A_s(g)^\dagger = A_s(g^{-1})$ implies $A_s^2 = A_s = A_s^\dagger$; $B_p$ is diagonal with entries in $\{0,1\}$. At the four corners of $p$:
- $v_{\mathrm{TR}}$: $g_1$ is W ($L^g: g_1 \mapsto g g_1$) and $g_4$ is S ($L^g: g_4 \mapsto g g_4$), so $h_p \mapsto g g_1 g_2 g_3^{-1} (g g_4)^{-1} = g h_p g^{-1}$. Since $g h_p g^{-1} = e \iff h_p = e$, $[A_{v_{\mathrm{TR}}}(g), B_p] = 0$.
- $v_{\mathrm{TL}}$: $g_1$ is E ($R^g: g_1 \mapsto g_1 g^{-1}$) and $g_2$ is S ($L^g: g_2 \mapsto g g_2$), so $g_1 g_2 \mapsto g_1 g^{-1} g g_2 = g_1 g_2$.
- $v_{\mathrm{BL}}$: $g_2$ is N ($R^g: g_2 \mapsto g_2 g^{-1}$) and $g_3$ is E ($R^g: g_3 \mapsto g_3 g^{-1}$), so $g_2 g_3^{-1} \mapsto g_2 g^{-1} (g_3 g^{-1})^{-1} = g_2 g_3^{-1}$.
- $v_{\mathrm{BR}}$: $g_3$ is W ($L^g: g_3 \mapsto g g_3$) and $g_4$ is N ($R^g: g_4 \mapsto g_4 g^{-1}$), so $g_3^{-1} g_4^{-1} \mapsto (g g_3)^{-1} (g_4 g^{-1})^{-1} = g_3^{-1} g_4^{-1}$.
Stars at distinct vertices act on at most one shared edge with one $L^g$ and one $R^h$, which commute.

*(2)* Choose a basepoint vertex $v_0 \in \mathcal{V}_N$ and a spanning tree $T \subset \mathcal{E}_N$ ($|T| = N^2 - 1$). Every flat connection ($\forall p, B_p = 1$) is uniquely determined by its $N^2 - 1$ tree edge labels and the two non-contractible cycle holonomies $(a, b) \in G^2$ based at $v_0$, which must satisfy the single torus relation $[a, b] = a b a^{-1} b^{-1} = e$. Thus there are $|G|^{N^2 - 1} |\{(a,b) \in G^2 : [a,b] = e\}| = |G|^{N^2} k(G)$ flat connections. The gauge group $G^{\mathcal{V}_N}$ acts on flat connections; fixing $g_{v_0} = c \in G$, a gauge transformation fixes a flat connection $\{x_e\}$ if and only if $g_v$ is obtained from $c$ by parallel transport along $T$ and $c$ commutes with both holonomies $a, b$. Hence the stabilizer size of a flat connection with holonomies $(a, b)$ is $|C_G(a) \cap C_G(b)|$. By Burnside's lemma,
$$\operatorname{Tr}\!\left(\prod_s A_s \prod_p B_p\right) = \frac{1}{|G|^{N^2}} \sum_{\text{flat } x} |\mathrm{Stab}(x)| = \frac{|G|^{N^2-1}}{|G|^{N^2}} \sum_{\substack{a,b \in G \\ [a,b]=e}} |C_G(a) \cap C_G(b)| = \frac{1}{|G|} |\{(a,b,c) \in G^3 : [a,b]=[a,c]=[b,c]=e\}|.$$
Grouping by conjugacy class $C = [a]$ gives $\sum_{C \in \mathrm{Conj}(G)} \frac{|C|}{|G|} \sum_{b \in C_G(g_C)} |C_{C_G(g_C)}(b)| = \sum_{C} k(C_G(g_C)) = |\mathrm{Irr}(\mathcal{D}(G))|$.

*(3)* Removing the single plaquette constraint $B_{p_0} = 1$ frees the commutator $[a, b] = h_{p_0}$ to take any value in $G \setminus \{e\}$, while all other $N^2 - 1$ plaquettes remain flat and parallel transport along $T$ still uniquely determines $g_v$ from $g_{v_0} = c \in C_G(a) \cap C_G(b)$. Burnside's lemma yields $d_{\mathrm{1p}}(G) = \frac{1}{|G|} \sum_{[a,b] \ne e} |C_G(a) \cap C_G(b)|$, which is strictly positive whenever there exists $(a,b)$ with $[a,b] \ne e$ (since $e \in C_G(a) \cap C_G(b)$ contributes $\ge 1$), i.e., iff $G$ is non-Abelian. For $d_{\mathrm{1s}}(G)$, gauge transformations at the $N^2 - 1$ vertices $s \ne s_0$ act freely on the $N^2 - 1$ tree edges of $T$, so $\operatorname{Tr}((\prod_{s \ne s_0} A_s)\prod_p B_p) = |\{(a,b) \in G^2 : [a,b] = e\}| = |G| k(G)$. Subtracting $\mathrm{GSD}(G)$ gives $d_{\mathrm{1s}}(G) = |G| k(G) - \mathrm{GSD}(G)$. For Abelian $G$, $|G|k(G) = |G|^2 = \mathrm{GSD}(G)$, so $d_{\mathrm{1s}}(G) = 0$; for non-Abelian $G$, some $a \notin Z(G)$ has $C_G(a) \subsetneq G$ and hence $|C_G(a) \cap C_G(b)| \le |C_G(a)| < |G|$ for all $b \in C_G(a)$, giving $\mathrm{GSD}(G) < \frac{1}{|G|} \sum_{[a,b]=e} |G| = |G| k(G)$, so $d_{\mathrm{1s}}(G) > 0$. Since $H_N + 2N^2 \mathbb{1}$ has integer eigenvalues $\ge 0$, $\Delta(H_N) = 1$ iff $d_{\mathrm{1p}}(G) + d_{\mathrm{1s}}(G) > 0$, i.e., iff $G$ is non-Abelian (while for Abelian $G$, pair excitations yield $\Delta(H_N) = 2$). $\square$

Certified exact values (P01-P04): $\mathbb{Z}_2$: $\mathrm{GSD}=4, (d_{\mathrm{1p}}, d_{\mathrm{1s}})=(0,0)$; $\mathbb{Z}_3$: $9, (0,0)$; $S_3$: $8, (3,10)$; $D_4$: $22, (6,18)$; $A_4$: $14, (8,34)$.

---

## 3. Theorem 2: Exact Electric-Magnetic Non-Factorization Obstruction in $\sigma_\beta$

**Theorem 2.** *For every finite group $G$ and every $N \ge 2$:*
1. *(Exact marginal traces.)*
   $$\operatorname{Tr}\!\left(\prod_{s \in \mathcal{S}_N} A_s\right) = |G|^{N^2} \sum_{C \in \mathrm{Conj}(G)} |C|^{-N^2}, \qquad \operatorname{Tr}\!\left(\prod_{p \in \mathcal{P}_N} B_p\right) = |G|^{N^2} k(G).$$
2. *(Non-factorization criterion.)* *Define the ground-projector correlation ratio*
   $$\mathcal{R}_N(G) := \frac{|G|^{2N^2}\operatorname{Tr}(\prod_s A_s \prod_p B_p)}{\operatorname{Tr}(\prod_s A_s)\operatorname{Tr}(\prod_p B_p)} = \frac{\mathrm{GSD}(G)}{k(G)\sum_{C \in \mathrm{Conj}(G)} |C|^{-N^2}}.$$
   *Then $\mathcal{R}_N(G) = 1 \iff G$ is Abelian. For every non-Abelian $G$, $\mathcal{R}_N(G)$ is strictly increasing in $N$ and satisfies*
   $$\lim_{N \to \infty} \mathcal{R}_N(G) = \mathcal{R}_\infty(G) = \frac{\mathrm{GSD}(G)}{|Z(G)|\,k(G)} > 1.$$
3. *(Single-edge non-Abelian coupling obstruction.)* *For every $g \in G$ and edge $x$ leaving vertex $s_-$, $L^g_x A_{s_-}(h) (L^g_x)^\dagger$ conjugates the action on $x$ by $g$ ($h \mapsto g h g^{-1}$), so $L^g_x$ commutes with $A_{s_-}(h)$ for all $h$ iff $g \in Z(G)$. The fraction of non-commuting pairs $(g,h) \in G^2$ is $1 - k(G)/|G|$, which vanishes iff $G$ is Abelian.*

**Proof.**
*(1)* $\operatorname{Tr}(\prod_p B_p) = |G|^{N^2} k(G)$ was proved in Theorem 1(2). For $\prod_s A_s = |G|^{-N^2} \sum_{\{g_v\}} \prod_s A_s(g_s)$, each oriented edge $e = (v_- \to v_+)$ contributes $\operatorname{Tr}_{\ell^2(G)}(L^{g_{v_-}} R^{g_{v_+}}) = |\{h \in G : g_{v_-} h g_{v_+}^{-1} = h\}|$, which equals $|C_G(g_{v_-})| = |G|/|C|$ if $g_{v_-}, g_{v_+}$ lie in the same conjugacy class $C$ and $0$ otherwise. Since $\Lambda_N$ is connected, all $g_v$ must lie in a single class $C \in \mathrm{Conj}(G)$, yielding $|C|^{N^2}$ choices of $\{g_v\}$, each weighted by $(|G|/|C|)^{2N^2}$ across $2N^2$ edges:
$$\operatorname{Tr}\!\left(\prod_s A_s\right) = \frac{1}{|G|^{N^2}} \sum_{C \in \mathrm{Conj}(G)} |C|^{N^2} \left(\frac{|G|}{|C|}\right)^{2N^2} = |G|^{N^2} \sum_{C \in \mathrm{Conj}(G)} |C|^{-N^2}.$$
*(2)* Substituting (1) and Theorem 1(2) gives $\mathcal{R}_N(G)$. If $G$ is Abelian, every $|C|=1$, $k(G)=|G|$, $\mathrm{GSD}(G)=|G|^2$, so $\mathcal{R}_N(G)=1$. If $G$ is non-Abelian, at least one class has $|C| \ge 2$, so $\sum_C |C|^{-N^2}$ strictly decreases to $|Z(G)|$ as $N \to \infty$, making $\mathcal{R}_N(G)$ strictly increasing in $N$ with limit $\mathcal{R}_\infty(G) = \mathrm{GSD}(G)/(|Z(G)|k(G))$. Moreover, $\mathrm{GSD}(G) = \sum_{|C|=1} k(G) + \sum_{|C|>1} k(C_G(g_C)) = |Z(G)|k(G) + \sum_{|C|>1} k(C_G(g_C)) > |Z(G)|k(G)$ because every non-central $g_C \ne e$ generates a nontrivial subgroup of $C_G(g_C)$, so $k(C_G(g_C)) \ge 2$.
*(3)* On edge $x$, $L^g L^h (L^g)^\dagger = L^{g h g^{-1}} = L^h$ iff $gh=hg$; by Burnside's lemma, $|\{(g,h) : gh=hg\}| = |G|k(G)$, so the non-commuting fraction is $1 - k(G)/|G|$. $\square$

Certified exact values (P05, P06): $\mathcal{R}_2(S_3) = 3456/1393 < \mathcal{R}_\infty(S_3) = 8/3$; $\mathcal{R}_\infty(D_4) = 11/5$; $\mathcal{R}_\infty(A_4) = 7/2$; non-commuting fractions $1/2$ ($S_3$), $3/8$ ($D_4$), $2/3$ ($A_4$).

---

## 4. Theorem 3: Unconditional Arrhenius Upper Bound $\Delta_{\mathrm{Arr}} \ge 2$ on $\operatorname{gap}(\mathbf{H}_{\Lambda_N,\beta})$ and $\operatorname{gap}(\mathcal{L}_{N,\beta})$

**Theorem 3.** *Let $G$ be any finite group (non-Abelian or Abelian), let $\chi$ be any nontrivial real-valued class function on $G$ with positive ground-state Wilson-loop variance $\mathrm{Var}_{\mathrm{GS}}(W_\chi) > 0$, and let $N \ge 2$. Define the Burnside 2-adjacent-plaquette multiplicity*
$$d_{\mathrm{2p,adj}}(G) := \frac{1}{|G|} \sum_{\substack{a,b,c \in G \\ c \ne e,\; c \ne [a,b]}} |C_G(a) \cap C_G(b) \cap C_G(c)|.$$
*Then for every fixed $N \ge 2$:*
$$\limsup_{\beta \to \infty} e^{2\beta}\, \operatorname{gap}(\mathbf{H}_{\Lambda_N, \beta}) \le \frac{2N^2 \|\chi\|_\infty^2\, d_{\mathrm{2p,adj}}(G)}{\mathrm{GSD}(G)\, \mathrm{Var}_{\mathrm{GS}}(W_\chi)} < \infty,$$
*and similarly $\limsup_{\beta \to \infty} e^{2\beta} \operatorname{gap}(\mathcal{L}_{N,\beta}) < \infty$. In particular, setting $N = 2$ proves that any uniform-in-$N$ single-exponential lower bound $\inf_{N \ge 2} \operatorname{gap}(\mathbf{H}_{\Lambda_N,\beta}) \ge c_G e^{-C_G \beta}$ must satisfy $C_G \ge 2$.*

**Proof.**
Let $\gamma$ be a horizontal non-contractible cycle of length $N$ on $\Lambda_N$, let $W_\chi(\gamma) = \sum_{\{g_e\}} \chi(g_{e_1}\cdots g_{e_N}) |\{g_e\}\rangle\langle\{g_e\}|$, and define the flat-projected Wilson-loop observable
$$Q := P_{\mathrm{mag}}, W_\chi(\gamma), \qquad P_{\mathrm{mag}} := \prod_{p \in \mathcal{P}_N} B_p, \qquad Q_0 := Q - \operatorname{Tr}(\sigma_\beta Q)\mathbb{1}.$$
Both $P_{\mathrm{mag}}$ and $W_\chi(\gamma)$ are diagonal in the group-element basis and commute with every $A_s$ and $B_p$ (since $\chi$ is a class function), so $[Q, H_N] = 0$. Moreover, $Q_0 \sigma_\beta^{1/2} \perp \sigma_\beta^{1/2}$ and $\|Q_0 \sigma_\beta^{1/2}\|_{\mathrm{HS}}^2 = \mathrm{Var}_\beta(Q) \to \mathrm{Var}_{\mathrm{GS}}(W_\chi) > 0$ as $\beta \to \infty$.

Fix any edge $x \in \mathcal{E}_N$. Because $N \ge 2$, the two plaquettes $p_+(x), p_-(x)$ incident to $x$ are distinct, and $g_x$ appears exactly once in each holonomy $h_{p_+}, h_{p_-}$. Conditioned on all exterior edges $\mathcal{E}_N \setminus \{x\}$:
- $B_{p_+}(g_x) = 1 \iff g_x = g_x^+$ (unique), and $B_{p_-}(g_x) = 1 \iff g_x = g_x^-$ (unique).
- Let $P_{\mathrm{out}, x} = \prod_{q \notin \{p_+(x), p_-(x)\}} B_q$, which is independent of $g_x$.
- If $g_x^+ \ne g_x^-$, then no $g_x \in G$ satisfies $B_{p_+} = B_{p_-} = 1$, so $Q = 0$ identically as a function of $g_x$.
- If $g_x^+ = g_x^-$, then at $g_x = g_x^+$ we have $Q = P_{\mathrm{out}, x} w_x$ (where $w_x$ is the value of $W_\chi(\gamma)$ at $g_x = g_x^+$, independent of $g_x$), whereas for every $g_x \ne g_x^+$ we have $B_{p_+} = B_{p_-} = 0$ and $Q = 0$.

Define the exterior-only diagonal operator $O_x \in \mathcal{B}(\mathcal{H}_{\mathcal{E}_N \setminus \{x\}})$ by $O_x = P_{\mathrm{out}, x} w_x$ when $g_x^+ = g_x^-$ and $O_x = 0$ when $g_x^+ \ne g_x^-$. Then $Q - \mathbb{1}_x \otimes O_x$ vanishes identically unless $P_{\mathrm{out}, x} = 1$ and $B_{p_+} = B_{p_-} = 0$, where $|Q - \mathbb{1}_x \otimes O_x|^2 = |w_x|^2 \le \|\chi\|_\infty^2$. Since both sides are diagonal in the group-element basis, we obtain the exact operator inequality
$$|Q - \mathbb{1}_x \otimes O_x|^2 \le \|\chi\|_\infty^2\, (\mathbb{1} - B_{p_+(x)})(\mathbb{1} - B_{p_-(x)}) P_{\mathrm{out}, x}.$$
Because $(\mathbb{1}_x \otimes O_x + \operatorname{Tr}(\sigma_\beta Q)\mathbb{1})\sigma_\beta^{1/2} \in W_x$ and $\Pi_x$ is the orthogonal projection onto $W_x$,
$$\|(\mathrm{Id} - \Pi_x)(Q_0 \sigma_\beta^{1/2})\|_{\mathrm{HS}}^2 \le \|(Q - \mathbb{1}_x \otimes O_x)\sigma_\beta^{1/2}\|_{\mathrm{HS}}^2 \le \|\chi\|_\infty^2\, \operatorname{Tr}\!\left(\sigma_\beta (\mathbb{1} - B_{p_+})(\mathbb{1} - B_{p_-}) P_{\mathrm{out}, x}\right).$$
Summing over all $2N^2$ edges $x \in \mathcal{E}_N$ and taking $\beta \to \infty$, the trace on the right is dominated by the $\prod_s A_s$ subspace (energy $-2N^2 + 2$), whose exact dimension is $d_{\mathrm{2p,adj}}(G)$ by Burnside's lemma on $\pi_1(T^2 \setminus \{p_+, p_-\}) = \langle a, b, c \rangle$ with $h_{p_+} = c \ne e$ and $h_{p_-} = c^{-1}[a,b] \ne e$. Dividing by $\mathrm{Var}_\beta(Q) \to \mathrm{Var}_{\mathrm{GS}}(W_\chi)$ yields the claimed bound for $\mathbf{H}_{\Lambda_N, \beta}$.

For $\mathcal{L}_{N,\beta}$, the same observable $Q$ satisfies $[Q, H_N] = 0$, and by the case analysis above, any single-edge jump $S_{x,\alpha}(\omega)$ has **zero** matrix element between $(B_{p_+}, B_{p_-}) = (1, 1)$ and $(1, 0)$ or $(0, 1)$. Thus $[S_{x,\alpha}(\omega), Q]$ acts nonzero only on transitions between $(1, 1)$ and $(0, 0)$ (which satisfy $\omega \le -2$, so $\hat{g}(\omega) \le e^{-2\beta}$) or on states already having $\ge 2$ plaquette defects (Gibbs weight $O(e^{-2\beta})$), yielding $\mathcal{E}_{N,\beta}(Q, Q) / \mathrm{Var}_\beta(Q) = O_N(e^{-2\beta})$. $\square$

Certified exact $N = 2$ constants (P07-P10): $C_{\mathrm{pur}}(S_3, 2; \chi_{\mathrm{sgn}}) = 140/3$, $C_{\mathrm{pur}}(S_3, 2; \chi_E) = 8960/111$, $C_{\mathrm{pur}}(\mathbb{Z}_2, 2) = 8$, $C_{\mathrm{pur}}(D_4, 2; \chi_{\mathrm{1D}}) = 781/14$.

---

## 5. Theorem 4: Self-Contained Single-Exponential Lower Bound on the Local Glauber-Davies Generator $\mathcal{D}_{x,\beta}$

**Theorem 4.** *For every finite group $G$, every $N \ge 2$, every edge $x \in \mathcal{E}_N$, and every $\beta \ge 0$:*
$$\operatorname{gap}(\mathcal{D}_{x,\beta}) \ge \frac{|G|^2\, e^{-4\beta}}{9(1 + e^{4\beta})} \ge \frac{|G|^2}{18}\, e^{-8\beta}, \qquad \operatorname{gap}(\mathcal{L}_{N,\beta}) \ge \frac{|G|^2\, e^{-4\beta}}{9(1 + e^{4\beta})}\, \operatorname{gap}(\mathbf{H}_{\Lambda_N, \beta}).$$

**Proof.**
Write $H_N = H_x + H_{\mathrm{rest}}$, where $H_x = -A_{s_1} - A_{s_2} - B_{p_1} - B_{p_2}$ collects the 4 stabilizers incident to $x$, so $[H_x, H_{\mathrm{rest}}] = 0$, $[H_{\mathrm{rest}}, S_{x,\alpha}] = 0$, and $-4\mathbb{1} \le H_x \le 0$. Thus the Bohr frequencies of $S_{x,\alpha}$ lie in $\omega \in \{-4, -3, -2, -1, 0, 1, 2, 3, 4}$ (at most 9 values), and $\hat{g}(\omega) \ge (1 + e^{4\beta})^{-1}$ for all $\omega$.

For any $Q \in \mathcal{B}(\mathcal{H}_{\Lambda_N})$, the GNS Dirichlet form of $-\mathcal{D}_{x,\beta}$ satisfies the exact identity (certified in P11):
$$\mathcal{E}_{x,\beta}(Q, Q) := -\operatorname{Tr}(\sigma_\beta Q^\dagger \mathcal{D}_{x,\beta}(Q)) = \frac{1}{2} \sum_{\alpha=1}^{|G|^2} \sum_{\omega=-4}^{4} \hat{g}(\omega) \operatorname{Tr}\!\left(\sigma_\beta |[S_{x,\alpha}(\omega), Q]|^2\right).$$
Since $\sum_{\omega=-4}^{4} [S_{x,\alpha}(\omega), Q] = [S_{x,\alpha}, Q]$, the triangle and Cauchy-Schwarz inequalities in $L^2(\sigma_\beta)$ give
$$\sum_{\omega=-4}^{4} \operatorname{Tr}\!\left(\sigma_\beta |[S_{x,\alpha}(\omega), Q]|^2\right) \ge \frac{1}{9} \operatorname{Tr}\!\left(\sigma_\beta |[S_{x,\alpha}, Q]|^2\right).$$
Because $-4\mathbb{1} \le H_x \le 0$ and $[H_x, H_{\mathrm{rest}}] = 0$, we have the operator sandwich $e^{-\beta H_{\mathrm{rest}}} \le e^{-\beta H_N} \le e^{4\beta} e^{-\beta H_{\mathrm{rest}}}$, and $e^{-\beta H_{\mathrm{rest}}} = \mathbb{1}_x \otimes M_{\mathrm{ext}}$ is proportional to the identity on $\mathcal{H}_x$. By the exact local depolarizing identity (certified in P12) for the normalized basis $\{S_{x,\alpha}\}_{\alpha=1}^{|G|^2}$ and $\mathbb{E}_x(Q) = \mathbb{1}_x \otimes |G|^{-1}\operatorname{Tr}_x(Q)$,
$$\sum_{\alpha=1}^{|G|^2} \operatorname{Tr}\!\left(e^{-\beta H_{\mathrm{rest}}} |[S_{x,\alpha}, Q]|^2\right) = 2|G|^2 \operatorname{Tr}\!\left(e^{-\beta H_{\mathrm{rest}}} |Q - \mathbb{E}_x(Q)|^2\right) \ge 2|G|^2 e^{-4\beta} \operatorname{Tr}\!\left(e^{-\beta H_N} |Q - \mathbb{E}_x(Q)|^2\right).$$
Dividing by $2 Z_\beta$ and multiplying by $(9(1+e^{4\beta}))^{-1}$ gives
$$\mathcal{E}_{x,\beta}(Q, Q) \ge \frac{|G|^2 e^{-4\beta}}{9(1 + e^{4\beta})} \operatorname{Tr}\!\left(\sigma_\beta |Q - \mathbb{E}_x(Q)|^2\right) \ge \frac{|G|^2 e^{-4\beta}}{9(1 + e^{4\beta})} \|(\mathrm{Id} - \Pi_x)(Q \sigma_\beta^{1/2})\|_{\mathrm{HS}}^2,$$
since $\mathbb{E}_x(Q)\sigma_\beta^{1/2} \in W_x$ and $\operatorname{Tr}(\sigma_\beta |A|^2) = \|A \sigma_\beta^{1/2}\|_{\mathrm{HS}}^2$. Summing over $x \in \mathcal{E}_N$ yields the global gap comparison. $\square$

---

## 6. Theorem 5: Exact Rational $1 \times 1$ Torus $\mathcal{D}(S_3)$ Gap Bound and Corollary 45 Exponent Chasm

**Theorem 5.**
1. *(Exact $1 \times 1$ torus separation.)* *On the minimal 2-edge torus $\Lambda_1$ ($\mathcal{H}_{\Lambda_1} = \ell^2(G)^{\otimes 2}$): for $G = \mathbb{Z}_2$, $A_s = B_p = \mathbb{1}$ and $\operatorname{gap}(\mathbf{H}_{\Lambda_1, \beta}) = 1$ for all $\beta \ge 0$. For $G = S_3$, let $O = \frac{1}{2}(|c_1\rangle - |c_2\rangle)(\langle c_1| - \langle c_2|)$ on the 3-cycle conjugacy class $\{c_1, c_2\}$, $M = \frac{1}{2}(O \otimes \mathbb{1} + \mathbb{1} \otimes O)$, and $D = O \otimes \mathbb{1} - \mathbb{1} \otimes O$. Then $D P_{11} = D P_{10} = 0$ identically, and for every $\beta > 0$ ($q = e^{-\beta}$):*
   $$\operatorname{gap}(\mathbf{H}_{\Lambda_1, \beta}) \le \frac{(2q + 3q^2)(8 + 13q + 15q^2)}{7 + 17q + 30q^2 + \frac{45}{2}q^3 + \frac{27}{2}q^4} = \frac{16}{7}\,e^{-\beta} + O(e^{-2\beta}).$$
2. *(Exact Corollary 45 exponent chasm.)* *In Corollary 45 of Lucia-Perez-Garcia-Perez-Hernandez (arXiv:2505.08991v1), the best known uniform-in-$N$ lower bound for non-Abelian $G$ has exponent $E_{45}(\beta, |G|) = \beta \cdot 2^{18} \mu_\beta^2$ with $\mu_\beta = \lceil 2^9 e^\beta (1 + \ln|G|)\rceil$. For $G = S_3$, exact rational Taylor enclosures certify $\mu_1 \ge 3884$ and $E_{45}(1, 6) > 3.95 \times 10^{12}$ (compared to the Arrhenius barrier $2\beta = 2$ of Theorem 3), growing double-exponentially as $\Theta(\beta e^{2\beta})$.*

**Proof.**
*(1)* For $G = \mathbb{Z}_2$, conjugation and commutators are trivial, so $\sigma_\beta = \frac{1}{4}\mathbb{1}$ is a product state and $\Pi_0, \Pi_1$ commute with $\mathrm{Spec}(\mathbf{H}_{\Lambda_1,\beta}) = \{0, 1, 2\}$. For $G = S_3$, exact $36 \times 36$ rational matrix multiplication (P14-P15) certifies $\operatorname{Tr}(P_{ab}) = (8, 3, 10, 15)$, $Z(q) = 8 + 13q + 15q^2$, $D P_{11} = D P_{10} = 0$, $\operatorname{Tr}(P_{ab} M) = (1, 0, 2, 3)$, $\operatorname{Tr}(P_{ab} M^2) = (1, 0, 1, 3/2)$, and $\operatorname{Tr}(P_{ab} D^2) = (0, 0, 4, 6)$. Since $(\mathbb{1} \otimes O)\sigma_\beta^{1/2} \in W_0$ and $(O \otimes \mathbb{1})\sigma_\beta^{1/2} \in W_1$, $\langle (M - \langle M\rangle_\beta)\sigma_\beta^{1/2}, \mathbf{H}_{\Lambda_1,\beta}(M - \langle M\rangle_\beta)\sigma_\beta^{1/2}\rangle \le \frac{1}{4}\|D\sigma_\beta^{1/2}\|^2 + \frac{1}{4}\|D\sigma_\beta^{1/2}\|^2 = \frac{1}{2}\operatorname{Tr}(\sigma_\beta D^2) = (2q + 3q^2)/Z(q)$. Dividing by $\mathrm{Var}_\beta(M) = (7 + 17q + 30q^2 + \frac{45}{2}q^3 + \frac{27}{2}q^4)/Z(q)^2$ gives the closed-form bound.
*(2)* From $e > \sum_{k=0}^6 1/k! = 1957/720$ and $\ln 6 = \ln 2 + \ln 3 > 179/100$ (via $\ln\frac{1+x}{1-x} = 2\sum_{k\ge 0} x^{2k+1}/(2k+1)$ at $x=1/3, 1/2$), exact rational arithmetic (P16) yields $\mu_1 \ge 3884$ and $E_{45}(1,6) > 3{,}954{,}561{,}777{,}664$. $\square$

---

## 7. Theorem 6: Simply-Connected Open-Patch Factorization (Topological Origin of the Obstruction)

**Theorem 6.** *Let $R$ be any finite simply-connected open-boundary planar patch with $|E|$ edges, $|R_{\mathrm{int}}|$ interior stars, and $|P|$ plaquettes, and let $H_R = -\sum_{s \in R_{\mathrm{int}}} A_s - \sum_{p \in P} B_p$. Then for every finite group $G$ (Abelian or non-Abelian), the star and plaquette projectors are statistically independent in $\sigma_{R,\beta}$, with exact factorized partition function*
$$Z_R(\beta) = |G|^{|E| - |R_{\mathrm{int}}| - |P|} \bigl(e^\beta + |G| - 1\bigr)^{|R_{\mathrm{int}}| + |P|}, \qquad \mathcal{R}_R(G) = 1.$$

**Proof.**
Choose a spanning tree $T$ of vertices in $R$ rooted at a boundary vertex $v_0 \notin R_{\mathrm{int}}$. Each interior star $s \in R_{\mathrm{int}}$ has a unique outgoing tree edge $e(s) \in T$ toward $v_0$, and each plaquette $p \in P$ has a unique dual-tree edge $e^*(p) \in E \setminus T$ (since $R$ is simply connected, $|E \setminus T| = |P|$). Sweeping from leaves to root, a controlled-multiplication unitary $U_T$ maps every $A_s$ ($s \in R_{\mathrm{int}}$) to the rank-1 projection $|+\rangle\langle +|_{e(s)}$ on $e(s)$ and every $B_p$ ($p \in P$) to $|e\rangle\langle e|_{e^*(p)}$ on $e^*(p)$, leaving the remaining $|E| - |R_{\mathrm{int}}| - |P|$ boundary edges unconstrained. Each independent projector has trace $|G|^{-1}$ of its local factor, giving $(e^\beta + |G| - 1)$ per stabilizer and $\mathcal{R}_R(G) = 1$. Certified on the 6-edge $S_3$ star+plaquette patch in P17. $\square$

**Remark.** Theorem 6 shows that the non-factorization $\mathcal{R}_N(G) > 1$ (Theorem 2) and $\Delta E = 1$ single-defect states (Theorem 1) are *purely topological* obstructions from $\pi_1(T^2)$, whereas in local dynamics $\mathbf{H}_{R,\beta}$ the non-Abelian obstruction enters because $U_T$ has depth $\Theta(\mathrm{diam}(R))$ and conjugates local edge operators non-Abelianly.

---

## 8. Theorem 7: Exact Conditional Reduction Theorem

**Theorem 7 (Exact Conditional Reduction).** *For a finite non-Abelian group $G$ and overlapping regions $A, B \subset \Lambda_N$, let $\Pi_R$ denote the Hilbert-Schmidt orthogonal projection onto $W_R = \{(\mathbb{1}_R \otimes O)\sigma_\beta^{1/2}\}$, and define the spatial-mixing overlap parameter*
$$\varepsilon(\ell, \beta) := \sup_{N \ge 2} \sup_{\mathrm{dist}(A\setminus B, B\setminus A) \ge \ell} \|\Pi_A \Pi_B - \Pi_{A \cup B}\|_{\mathrm{HS} \to \mathrm{HS}}.$$
1. *(Milestone reduction to $\Omega(e^{-C_G \beta^2})$.)* *Suppose there exists a linear length scale $\ell(\beta) = c_0 \beta$ ($c_0 > 0$) and geometric decay $\varepsilon(2^k \ell(\beta), \beta) \le 2^{-k-2}$ for all $k \ge 0$ and $\beta \ge 1$. Then the dyadic martingale recursion (with uniform product factor $\prod_{k \ge 0} (1 - 2^{-k-2}) > 1/2$, certified in P18) reduces $\inf_{N \ge 2} \operatorname{gap}(\mathbf{H}_{\Lambda_N, \beta})$ to $\Omega\bigl(\operatorname{gap}(\mathbf{H}_{R_{\ell(\beta)}, \beta})\bigr)$. Combined with the trivial single-block oscillation bound $\operatorname{gap}(\mathbf{H}_{R_\ell, \beta}) = \Omega(e^{-c_1 \ell^2 \beta})$ — or improved boundary-oscillation bound $\Omega(e^{-c_1 \ell \beta})$ — this yields the PC-90891 milestone $\operatorname{gap}(\mathbf{H}_{\Lambda_N, \beta}) \ge c_G e^{-C_G \beta^2}$ (and the same for $\mathcal{L}_{N,\beta}$ via Theorem 4).*
2. *(Full reduction to optimal $\Omega(e^{-C_G \beta})$.)* *If, in addition to (1), the simply-connected $\ell(\beta) \times \ell(\beta)$ block Hamiltonian satisfies the Arrhenius block-gap inequality $\operatorname{gap}(\mathbf{H}_{R_{\ell(\beta)}, \beta}) \ge c_1 \ell(\beta)^{-p} e^{-C_1 \beta}$ for constants $c_1, C_1 > 0, p \ge 0$ independent of $\beta$, then $\operatorname{gap}(\mathbf{H}_{\Lambda_N, \beta}) \ge c_G e^{-C_G \beta}$ and $\operatorname{gap}(\mathcal{L}_{N,\beta}) \ge \tilde{c}_G e^{-\tilde{C}_G \beta}$ hold uniformly in $N \ge 2$ and $\beta \ge 1$, with $C_G \ge 2$ forced by Theorem 3.*

**Proof.**
By the standard martingale / alternating-projections recursion for commuting-projector Gibbs states (Lucia-Perez-Garcia-Perez-Hernandez, arXiv:2505.08991, Section 3), if two regions $A, B$ satisfy $\|\Pi_A \Pi_B - \Pi_{A\cup B}\| \le \varepsilon < 1$, then $(\mathrm{Id} - \Pi_A) + (\mathrm{Id} - \Pi_B) \ge (1 - \varepsilon)(\mathrm{Id} - \Pi_{A\cup B})$. Iterating across $k = 0, 1, \dots$ dyadic scales starting from blocks of side $\ell(\beta)$ multiplies the base-block gap $\operatorname{gap}(\mathbf{H}_{R_{\ell(\beta)}, \beta})$ by $\prod_{k \ge 0}(1 - \varepsilon(2^k \ell(\beta), \beta)) \ge \prod_{k \ge 0}(1 - 2^{-k-2}) \ge 1 - \sum_{k \ge 0} 2^{-k-2} = 1/2 > 0$. Applying Theorem 4 transfers any single-exponential or $\exp(-C\beta^2)$ lower bound on $\operatorname{gap}(\mathbf{H}_{\Lambda_N,\beta})$ directly to $\operatorname{gap}(\mathcal{L}_{N,\beta})$ at the cost of a single-exponential factor $|G|^2 e^{-8\beta}/18$. $\square$
