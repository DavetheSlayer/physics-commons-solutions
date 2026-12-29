# Partial Progress on PC-90901: Exact Spectral, Thermodynamic, and Max-Cooling Dyadic-Shell Obstructions to Quadratic Landauer Convergence in Locally Interacting $n$-Qubit Thermal Baths

**Problem:** Physics Commons **PC-90901** ([Issue #7733](https://github.com/OpenRSI-Foundation/physics-commons/issues/7733)) -- *Can a locally interacting $n$-qubit thermal bath achieve quadratic convergence to the Landauer bound?*

**Status:** **Partial progress**, revised in Revision 2 (2026-12-28) and Revision 3 (2026-12-29; point-by-point record in [REVISIONS.md](REVISIONS.md)). The package has five theorems and one max-cooling criterion (Proposition 6), checked by 26 exact rational/integer positive certificates and 18 negative controls in pure Python 3 standard-library arithmetic (no floating point in any check). We do not claim a construction or a disproof for the open translation-invariant $(D, k, r, J)$-local problem. Two kinds of results should be kept apart. (a) Results for **every** joint unitary: the known heat-capacity bound of Theorem 2(1), due to Reeb and Wolf (arXiv:1306.4352, Section 4.2, Eqs. (45)-(46)) together with the second law, and its application by Lipka-Bartosik and Perarnau-Llobet (arXiv:2411.00944, Section IV, Eq. (17) and the text after it), who already concluded that only environments close to a critical point can beat $O(1/n)$. Consequences of this bound are the exclusions of clustering (summable-correlation) phases and of the 1D periodic Ising ring at every fixed $\beta > 0$ (Theorem 2(2)-(3)), and the necessary condition $\sup_\gamma \mathcal{C}_n(\gamma) = \Omega(n^2)$ of Proposition 6(2). (b) Results for the **max-cooling unitary only**: the dyadic-shell bound of Theorem 3 with its energy-window corollaries, and the criterion of Proposition 6(1). PC-90901 allows any unitary with $q_n \le \frac{1}{2} n^{-3}$, and max-cooling is not always optimal under that constraint (negative control **N13**), so the results in (b) do not reduce or isolate the open problem. Theorem 4 is an explicit non-local rational bath with $\Sigma_{\mathrm{MC}}(n) = (20 + o(1))/n^2$ and $\Sigma_{\mathrm{MC}}(n) \le 22/n^2$ for every $n \ge 4$ at $q_n = \frac{1}{2} n^{-3}$; it is a rational variant of the construction of Lipka-Bartosik and Perarnau-Llobet (arXiv:2411.00944), who already obtain the smaller leading constant $2\pi^2$ with max-cooling.

---

## 1. Setup and Notation

Following the exact PC-90901 specification:

- **System $\mathsf{S}$:** single qubit $\mathcal{H}_{\mathsf{S}} = \mathbb{C}^2$ initialized in $\rho_{\mathsf{S}} = \mathbb{1}_{\mathsf{S}}/2$.
- **Bath $\mathsf{B}$:** $n$ qubits ($\mathcal{H}_{\mathsf{B}} = (\mathbb{C}^2)^{\otimes n}$, dimension $d = 2^n$) initialized in the Gibbs state $\tau_{\mathsf{B}}(\beta) = e^{-\beta H_{\mathsf{B}}} / Z(\beta)$ at fixed $\beta > 0$, with $Z(\beta) = \operatorname{Tr}(e^{-\beta H_{\mathsf{B}}})$.
- **Translation-invariant $(D, k, r, J)$-local reservoir:** for fixed $D, k, r \in \mathbb{N}$, $J > 0$, and an $L$-independent Hermitian operator $h = h^\dagger$ supported on the $\ell_1$-ball $B_r(0) = \{y \in \mathbb{Z}^D : \|y\|_1 \le r\}$ with $\|h\| \le J$, define on the periodic torus $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^D$ ($L > 2r$, $n = k L^D$):
  $$H_{\mathsf{B}}^{(L)} = \sum_{x \in \Lambda_L} T_x(h).$$
- **Erasure protocol:** a joint unitary $U$ on $\mathcal{H}_{\mathsf{S}} \otimes \mathcal{H}_{\mathsf{B}}$ produces $\sigma_{\mathsf{SB}} = U(\rho_{\mathsf{S}} \otimes \tau_{\mathsf{B}})U^\dagger$ with marginals $\sigma_{\mathsf{S}} = \operatorname{Tr}_{\mathsf{B}}\sigma_{\mathsf{SB}}$ and $\sigma_{\mathsf{B}} = \operatorname{Tr}_{\mathsf{S}}\sigma_{\mathsf{SB}}$, achieving final error
  $$q_n := \langle 1 | \sigma_{\mathsf{S}} | 1 \rangle \le \frac{1}{2} n^{-3}.$$
- **Entropy production (Landauer excess):**
  $$\Sigma_n(U) := \beta Q_n + \Delta S_{\mathsf{S}}^{(n)}, \qquad Q_n := \operatorname{Tr}\bigl[H_{\mathsf{B}}(\sigma_{\mathsf{B}} - \tau_{\mathsf{B}})\bigr], \qquad \Delta S_{\mathsf{S}}^{(n)} := S(\sigma_{\mathsf{S}}) - \ln 2,$$
  where $S(\rho) = -\operatorname{Tr}(\rho \ln \rho)$ uses the natural logarithm and $h_2(q) := -q\ln q - (1-q)\ln(1-q)$.

Write the sorted bath eigenvalues as $E_0 \le E_1 \le \dots \le E_{d-1}$ with Gibbs probabilities
$$p_0 \ge p_1 \ge \dots \ge p_{d-1} > 0, \qquad p_m = \frac{e^{-\beta E_m}}{Z(\beta)}, \qquad \sum_{m=0}^{d-1} p_m = 1.$$

---

## 2. Theorem 1: Exact Reeb-Wolf Decomposition, Diagonal Max-Cooling Optimality, Mixture-KL Identity, and Tail-Suppression Lemma

**Theorem 1.** *Let $\tau_{\mathsf{B}}$ be any $n$-qubit Gibbs state ($d = 2^n$) with sorted eigenvalues $p_0 \ge \dots \ge p_{d-1} > 0$.*

1. **(Exact Reeb-Wolf identity)** *For every joint unitary $U$ on $\mathcal{H}_{\mathsf{S}} \otimes \mathcal{H}_{\mathsf{B}}$,*
   $$\Sigma(U) = D\bigl(\sigma_{\mathsf{SB}} \,\big\|\, \sigma_{\mathsf{S}} \otimes \tau_{\mathsf{B}}\bigr) = I(\mathsf{S}':\mathsf{B}')_{\sigma_{\mathsf{SB}}} + D\bigl(\sigma_{\mathsf{B}} \,\big\|\, \tau_{\mathsf{B}}\bigr) \ge 0.$$

2. **(Ky Fan minimum error and max-cooling optimality)** *Every joint unitary $U$ satisfies*
   $$q(U) = \langle 1 | \sigma_{\mathsf{S}} | 1 \rangle \ge q_{\min} := \sum_{j = d/2}^{d-1} p_j.$$
   *Equality $q(U) = q_{\min}$ is achieved by the diagonal max-cooling permutation $U_{\mathrm{MC}}$, which maps the $d$ largest eigenvalues $\{p_0/2, p_0/2, \dots, p_{d/2-1}/2, p_{d/2-1}/2\}$ of $\rho_{\mathsf{S}} \otimes \tau_{\mathsf{B}}$ in non-increasing order onto $|0\rangle \otimes |0\rangle, \dots, |0\rangle \otimes |d-1\rangle$ and the $d$ smallest eigenvalues onto $|1\rangle \otimes |0\rangle, \dots, |1\rangle \otimes |d-1\rangle$. Among all joint unitaries achieving $q(U) = q_{\min}$, $U_{\mathrm{MC}}$ minimizes both $Q(U)$ and $\Sigma(U)$, with final bath eigenprobabilities*
   $$r_{2k} = r_{2k+1} = \frac{p_k + p_{k + d/2}}{2} \qquad (0 \le k \le d/2 - 1).$$

3. **(Exact Mixture-KL identity)** *Define the conditional bath distributions given $\mathsf{S}' = 0$ and $\mathsf{S}' = 1$ under $U_{\mathrm{MC}}$:*
   $$\hat{a}_m := \frac{p_{\lfloor m/2 \rfloor}}{2(1 - q_{\min})}, \qquad \hat{b}_m := \frac{p_{d/2 + \lfloor m/2 \rfloor}}{2 q_{\min}} \qquad (0 \le m \le d-1).$$
   *Then*
   $$\Sigma_{\mathrm{MC}} := \Sigma(U_{\mathrm{MC}}) = (1 - q_{\min}) D_{\mathrm{KL}}(\hat{a} \| p) + q_{\min} D_{\mathrm{KL}}(\hat{b} \| p).$$

4. **(Exact Tail-Suppression Lemma for $(D,k,r,J)$-local Hamiltonians)** *If $H_{\mathsf{B}}^{(L)} = \sum_{x \in \Lambda_L} T_x(h)$ with $\|h\| \le J$, $n = k L^D$, and $q_{\min} \le \frac{1}{2} n^{-3}$, then*
   $$0 \le q_{\min} D_{\mathrm{KL}}(\hat{b} \| p) \le \left(\frac{\beta J}{k} + \frac{\ln 2}{2}\right) \frac{1}{n^2}.$$

### Proof of Theorem 1

**Part 1.** Unitary invariance of von Neumann entropy gives $S(\sigma_{\mathsf{SB}}) = S(\rho_{\mathsf{S}}) + S(\tau_{\mathsf{B}}) = \ln 2 + S(\tau_{\mathsf{B}})$. Using $\ln \tau_{\mathsf{B}} = -\beta H_{\mathsf{B}} - (\ln Z)\mathbb{1}$,
$$D(\sigma_{\mathsf{SB}} \| \sigma_{\mathsf{S}} \otimes \tau_{\mathsf{B}}) = -S(\sigma_{\mathsf{SB}}) - \operatorname{Tr}(\sigma_{\mathsf{S}} \ln \sigma_{\mathsf{S}}) - \operatorname{Tr}(\sigma_{\mathsf{B}} \ln \tau_{\mathsf{B}}) = S(\sigma_{\mathsf{S}}) - \ln 2 - S(\tau_{\mathsf{B}}) + \beta \operatorname{Tr}(H_{\mathsf{B}} \sigma_{\mathsf{B}}) + \ln Z.$$
Since $S(\tau_{\mathsf{B}}) = \beta \operatorname{Tr}(H_{\mathsf{B}} \tau_{\mathsf{B}}) + \ln Z$, the $\ln Z$ terms cancel and yield $\Delta S_{\mathsf{S}} + \beta Q = \Sigma(U)$. Rewriting $-\operatorname{Tr}(\sigma_{\mathsf{SB}} \ln(\sigma_{\mathsf{S}} \otimes \tau_{\mathsf{B}})) = -\operatorname{Tr}(\sigma_{\mathsf{SB}} \ln(\sigma_{\mathsf{S}} \otimes \sigma_{\mathsf{B}})) + \operatorname{Tr}(\sigma_{\mathsf{B}}(\ln \sigma_{\mathsf{B}} - \ln \tau_{\mathsf{B}}))$ gives $I(\mathsf{S}':\mathsf{B}') + D(\sigma_{\mathsf{B}} \| \tau_{\mathsf{B}}) \ge 0$ by Klein's inequality and non-negativity of mutual information (Reeb and Wolf 2014).

**Part 2.** The projector $P_0 = |0\rangle\langle 0| \otimes \mathbb{1}_{\mathsf{B}}$ has rank $d$. By Ky Fan's maximum principle,
$$1 - q(U) = \operatorname{Tr}(P_0 \sigma_{\mathsf{SB}}) \le \sum_{j=0}^{d-1} \lambda_j^{\downarrow}(\rho_{\mathsf{S}} \otimes \tau_{\mathsf{B}}).$$
The $2d$ eigenvalues of $\rho_{\mathsf{S}} \otimes \tau_{\mathsf{B}}$ in non-increasing order are $p_0/2, p_0/2, p_1/2, p_1/2, \dots, p_{d-1}/2, p_{d-1}/2$. Summing the $d$ largest gives $\sum_{k=0}^{d/2-1} 2(p_k/2) = 1 - \sum_{j=d/2}^{d-1} p_j$, so $q(U) \ge q_{\min}$.

If $q(U) = q_{\min}$, then $\sigma_{\mathsf{S}}$ cannot have non-zero off-diagonal elements in the $\{|0\rangle, |1\rangle\}$ basis (otherwise its smaller eigenvalue would be strictly less than $q_{\min}$, contradicting Ky Fan's bound for the rotated rank-$d$ projector). Hence $\sigma_{\mathsf{S}} = (1-q_{\min})|0\rangle\langle 0| + q_{\min}|1\rangle\langle 1|$ is uniquely fixed, and $\Delta S_{\mathsf{S}} = h_2(q_{\min}) - \ln 2$ is fixed. Furthermore, equality in Ky Fan's principle forces $P_0 \sigma_{\mathsf{SB}} P_0$ and $(I - P_0) \sigma_{\mathsf{SB}} (I - P_0)$ to carry the top $d$ and bottom $d$ eigenvalues of $\rho_{\mathsf{S}} \otimes \tau_{\mathsf{B}}$, respectively. By the Schur-Horn theorem and Hardy-Littlewood-Polya rearrangement inequality, $\operatorname{Tr}(H_{\mathsf{B}} \sigma_{\mathsf{B}}) = \operatorname{Tr}((I_{\mathsf{S}} \otimes H_{\mathsf{B}})\sigma_{\mathsf{SB}})$ is minimized when both blocks are diagonal in the eigenbasis of $H_{\mathsf{B}}$ with their eigenvalues sorted in non-increasing order against $E_0 \le \dots \le E_{d-1}$. This is precisely $U_{\mathrm{MC}}$, giving $r_m = \frac{1}{2}(p_{\lfloor m/2 \rfloor} + p_{d/2 + \lfloor m/2 \rfloor})$.

**Part 3.** Under $U_{\mathrm{MC}}$, $\sigma_{\mathsf{SB}} = (1 - q_{\min}) |0\rangle\langle 0| \otimes \operatorname{diag}(\hat{a}) + q_{\min} |1\rangle\langle 1| \otimes \operatorname{diag}(\hat{b})$ and $\sigma_{\mathsf{S}} \otimes \tau_{\mathsf{B}} = (1 - q_{\min}) |0\rangle\langle 0| \otimes \operatorname{diag}(p) + q_{\min} |1\rangle\langle 1| \otimes \operatorname{diag}(p)$. By direct block-diagonal additivity of quantum relative entropy,
$$\Sigma_{\mathrm{MC}} = D(\sigma_{\mathsf{SB}} \| \sigma_{\mathsf{S}} \otimes \tau_{\mathsf{B}}) = (1 - q_{\min}) D_{\mathrm{KL}}(\hat{a} \| p) + q_{\min} D_{\mathrm{KL}}(\hat{b} \| p).$$

**Part 4.** Since $\hat{b}$ is a probability distribution, $\sum_m \hat{b}_m \ln \hat{b}_m \le 0$, so
$$D_{\mathrm{KL}}(\hat{b} \| p) \le \max_{0 \le m \le d-1} (-\ln p_m) = \beta E_{d-1} + \ln Z(\beta) \le \beta(E_{d-1} - E_0) + \ln d.$$
Because $\|H_{\mathsf{B}}^{(L)}\| \le |\Lambda_L| \|h\| \le \frac{J}{k} n$, we have $E_{d-1} - E_0 \le \frac{2J}{k} n$, and $\ln d = n \ln 2$. Multiplying by $q_{\min} \le \frac{1}{2} n^{-3}$ yields
$$q_{\min} D_{\mathrm{KL}}(\hat{b} \| p) \le \frac{1}{2 n^3}\left(\frac{2 \beta J}{k} n + n \ln 2\right) = \left(\frac{\beta J}{k} + \frac{\ln 2}{2}\right) \frac{1}{n^2}. \qquad \square$$

*(Certified in verify_certificate.py: **P01, P02, P03**, and negative controls **N02, N04, N05, N11**.)*

---

## 3. Theorem 2: Known Heat-Capacity Bound (Reeb-Wolf; Lipka-Bartosik-Perarnau-Llobet) and Clustering $\Omega(1/n)$ Consequences

**Attribution (Revision 3).** Part 1 is a known bound. Reeb and Wolf [arXiv:1306.4352v3, Section 4.2, Eqs. (39), (45), (46)](https://arxiv.org/abs/1306.4352v3) prove $D(\sigma_{\mathsf{B}} \| \tau_{\mathsf{B}}(\beta)) \ge Q^2/(2 V_{\max}) = (\beta Q)^2/(2\beta^2 V_{\max})$ for heat of either sign; with their equality form of Landauer's principle and the second law [Theorem 3, Eqs. (22)-(23)], $\Sigma(U) \ge D(\sigma_{\mathsf{B}} \| \tau_{\mathsf{B}}(\beta))$ and $\beta Q \ge -\Delta S_{\mathsf{S}} \ge \ln 2 - h_2(q)$, which gives Part 1. Lipka-Bartosik and Perarnau-Llobet [arXiv:2411.00944v1, Section IV, Eq. (17)](https://arxiv.org/abs/2411.00944v1) write this heat-capacity bound for any thermodynamic process, citing Reeb and Wolf, and conclude in the text after Eq. (17) that only environments at the verge of a critical point can approach Landauer's bound faster than $O(1/n)$; they also note that a phase transition is not sufficient. Both the bound and that criticality conclusion are known results. Parts 2 and 3, and Proposition 6(2), are consequences of this bound for the setting of PC-90901. (Convention: Eq. (17) of arXiv:2411.00944v1 writes $\max_{\gamma} \gamma^2 V(\gamma)$ in its denominator, whereas Part 1 uses $\beta^2 \sup_{\gamma} V(\gamma)$ as in Reeb-Wolf Eq. (46); the scalings agree when $\beta^*/\beta$ stays bounded away from zero in $(0,1]$.)

**Theorem 2.** *Let $\tau_{\mathsf{B}}(\gamma) = e^{-\gamma H_{\mathsf{B}}} / Z(\gamma)$ have mean energy $E(\gamma) = \operatorname{Tr}(H_{\mathsf{B}} \tau_{\mathsf{B}}(\gamma))$ and energy variance $V(\gamma) := \operatorname{Var}_{\tau_{\mathsf{B}}(\gamma)}(H_{\mathsf{B}}) = -E'(\gamma) \ge 0$.*

1. **(Known heat-capacity lower bound for ALL joint unitaries: Reeb and Wolf, arXiv:1306.4352, Eqs. (22), (23), (45), (46); Lipka-Bartosik and Perarnau-Llobet, arXiv:2411.00944, Section IV, Eq. (17))** *For any joint unitary $U$ achieving heat $Q > 0$ and error $q \in [0, 1/2)$, let $\beta^* < \beta$ be the unique inverse temperature with $E(\beta^*) = E(\beta) + Q$ (if $E(\beta) + Q < \frac{1}{d}\operatorname{Tr} H_{\mathsf{B}}$; otherwise take the supremum over $\gamma \le \beta$). Then*
   $$\Sigma(U) \ge D\bigl(\tau_{\mathsf{B}}(\beta^*) \,\big\|\, \tau_{\mathsf{B}}(\beta)\bigr) = \int_{\beta^*}^{\beta} (\beta - \gamma) V(\gamma)\,d\gamma \ge \frac{(\beta Q)^2}{2 \beta^2 V_{\max}} \ge \frac{\bigl(\ln 2 - h_2(q)\bigr)^2}{2 \beta^2 V_{\max}},$$
   *where $V_{\max} := \sup_{\gamma \in [\beta^*, \beta]} V(\gamma)$ (equivalently $\mathcal{C}_{\max} := \beta^2 V_{\max}$). As already concluded after Eq. (17) of arXiv:2411.00944, a bath can beat $O(1/n)$ only if its heat capacity grows faster than linearly in $n$, that is, near a critical point.*

2. **(Clustering / finite-correlation-length $\Omega(1/n)$ obstruction; consequence of Part 1)** *For a translation-invariant $(D, k, r, J)$-local Hamiltonian $H_{\mathsf{B}}^{(L)} = \sum_{x \in \Lambda_L} T_x(h)$ with $\|h\| \le J$ and $n = k L^D$,*
   $$V(\gamma) = \frac{n}{k} \sum_{z \in \Lambda_L} \operatorname{Cov}_{\tau_{\mathsf{B}}(\gamma)}\bigl(h, T_z(h)\bigr).$$
   *Consequently, if the connected-correlation susceptibility $\chi(\gamma) := J^{-2} \sum_{z \in \Lambda_L} |\operatorname{Cov}_{\tau_{\mathsf{B}}(\gamma)}(h, T_z(h))|$ satisfies $\chi(\gamma) \le \chi_{\max} < \infty$ uniformly in $L$ for $\gamma \in [\beta^*, \beta]$, then EVERY joint unitary achieving $q_n \le \frac{1}{2} n^{-3}$ obeys*
   $$\Sigma_n(U) \ge \frac{k \bigl(\ln 2 - h_2(q_n)\bigr)^2}{2 \beta^2 \chi_{\max} J^2 \, n} = \Omega\!\left(\frac{1}{n}\right).$$

3. **(1D periodic Ising obstruction via the exact transfer matrix; consequence of Part 1)** *For the 1D periodic Ising ring $H_n = -J \sum_{i=1}^n \sigma_i^z \sigma_{i+1}^z$ ($D=1, k=1, r=1$, even $n \ge 4$) at any fixed $\beta > 0$, with $u = e^{-2\gamma J} \in (0, 1]$, the exact shifted partition function and energy variance are*
   $$Z_n^{\mathrm{shift}}(u) = (1+u)^n + (1-u)^n, \qquad V_n(\gamma) = 4 J^2 \left[\frac{u (u Z_n^{\mathrm{shift}\prime})'}{Z_n^{\mathrm{shift}}} - \left(\frac{u Z_n^{\mathrm{shift}\prime}}{Z_n^{\mathrm{shift}}}\right)^2\right] = n J^2 \operatorname{sech}^2(\gamma J) + O\bigl(n^2 J^2 \tanh^{n-2}(\gamma J)\bigr) \le 2 n J^2$$
   *for all $\gamma > 0$ and all sufficiently large $n$ (and $V_n(\gamma) \le \frac{3}{2} n J^2$ at $u = 1/3$ for $n = 4, 6, 8$). Hence the 1D periodic Ising bath obeys $\Sigma_n(U) = \Omega(1/n)$ at every fixed $\beta > 0$ under EVERY joint unitary.*

### Proof of Theorem 2

**Part 1.** This part restates the derivation of Reeb and Wolf (arXiv:1306.4352v3, Section 4.2); the write-up below is retained only so that the package can be read on its own. By Theorem 1, which is their Theorem 3, Eq. (22), $\Sigma(U) \ge D(\sigma_{\mathsf{B}} \| \tau_{\mathsf{B}}(\beta)) = \beta Q - (S(\sigma_{\mathsf{B}}) - S(\tau_{\mathsf{B}}(\beta)))$. By the Gibbs maximum-entropy principle, among all states $\sigma$ with $\operatorname{Tr}(H_{\mathsf{B}} \sigma) = E(\beta) + Q = E(\beta^*)$, the unique entropy maximizer is $\tau_{\mathsf{B}}(\beta^*)$, so $S(\sigma_{\mathsf{B}}) \le S(\tau_{\mathsf{B}}(\beta^*))$, yielding $\Sigma(U) \ge D(\tau_{\mathsf{B}}(\beta^*) \| \tau_{\mathsf{B}}(\beta))$.

Differentiating $f(\gamma) := D(\tau_{\mathsf{B}}(\gamma) \| \tau_{\mathsf{B}}(\beta)) = (\beta - \gamma) E(\gamma) + \ln Z(\beta) - \ln Z(\gamma)$ with respect to $\gamma$ gives $f'(\gamma) = -(\beta - \gamma) V(\gamma)$, so integrating from $\beta^*$ to $\beta$ yields
$$D(\tau_{\mathsf{B}}(\beta^*) \| \tau_{\mathsf{B}}(\beta)) = \int_{\beta^*}^{\beta} (\beta - \gamma) V(\gamma)\,d\gamma, \qquad Q = E(\beta^*) - E(\beta) = \int_{\beta^*}^{\beta} V(\gamma)\,d\gamma.$$
Define $u(\gamma) := \int_{\gamma}^{\beta} V(s)\,ds \in [0, Q]$. Since $0 \le V(s) \le V_{\max}$, we have $u(\gamma) \le (\beta - \gamma) V_{\max}$, i.e. $\beta - \gamma \ge u(\gamma) / V_{\max}$ for every $\gamma \in [\beta^*, \beta]$. Substituting $du = -V(\gamma)\,d\gamma$:
$$D(\tau_{\mathsf{B}}(\beta^*) \| \tau_{\mathsf{B}}(\beta)) \ge \int_0^Q \frac{u}{V_{\max}}\,du = \frac{Q^2}{2 V_{\max}} = \frac{(\beta Q)^2}{2 \beta^2 V_{\max}}.$$
The bounds $\Sigma(U) \ge D(\tau_{\mathsf{B}}(\beta^*) \| \tau_{\mathsf{B}}(\beta))$ and $D(\sigma_{\mathsf{B}} \| \tau_{\mathsf{B}}(\beta)) \ge (\beta Q)^2/(2\beta^2 V_{\max})$ are Reeb-Wolf Eqs. (39), (45) and (46), combined with Eq. (22). Finally, $\Sigma(U) = \beta Q + \Delta S_{\mathsf{S}} \ge 0$ (Reeb-Wolf Eq. (23)) implies $\beta Q \ge -\Delta S_{\mathsf{S}} = \ln 2 - S(\sigma_{\mathsf{S}}) \ge \ln 2 - h_2(q)$ (using $S(\sigma_{\mathsf{S}}) \le h_2(q)$ since the diagonal of $\sigma_{\mathsf{S}}$ majorizes its eigenvalues).

**Part 2 (consequence of the known Part 1).** Translation invariance gives $V(\gamma) = \sum_{x, y \in \Lambda_L} \operatorname{Cov}(T_x(h), T_y(h)) = |\Lambda_L| \sum_{z \in \Lambda_L} \operatorname{Cov}(h, T_z(h)) \le \frac{n}{k} \chi_{\max} J^2$. Inserting $V_{\max} \le \frac{\chi_{\max} J^2}{k} n$ into Part 1 gives the stated $\Omega(1/n)$ lower bound. This is the criticality conclusion of Lipka-Bartosik and Perarnau-Llobet (text after their Eq. (17)), written with an explicit constant for the local Hamiltonians of PC-90901.

**Part 3 (consequence of the known Part 1).** The $2 \times 2$ transfer matrix $T = \begin{pmatrix} e^{\gamma J} & e^{-\gamma J} \\ e^{-\gamma J} & e^{\gamma J} \end{pmatrix}$ has eigenvalues $\lambda_{\pm} = e^{\gamma J}(1 \pm u)$ with $u = e^{-2\gamma J}$. Thus $Z_n(\gamma) = \lambda_+^n + \lambda_-^n = e^{n\gamma J} Z_n^{\mathrm{shift}}(u)$. Differentiating $\ln Z_n(\gamma)$ twice with respect to $\gamma$ yields the exact rational formula in $u$, whose leading term is $n J^2 \cdot \frac{4u}{(1+u)^2} = n J^2 \operatorname{sech}^2(\gamma J) \le n J^2$ and whose finite-size correction decays exponentially as $O(n^2 J^2 ((1-u)/(1+u))^{n-2})$ for every fixed $\gamma > 0$. (At $\gamma = 0$, $u = 1$ gives $V_n(0) = n J^2$ exactly for all $n \ge 3$.) $\square$

**What this section adds.** Beyond the known bound and the known criticality conclusion, we write out explicit constants for the translation-invariant local baths of PC-90901 under a summable-correlation hypothesis (Part 2), and we compute from the transfer matrix the variance bound $V_n(\gamma) \le 2nJ^2$, which extends the known bound to the 1D periodic Ising ring for all sufficiently large even $n$ (Part 3).

*(Certified in verify_certificate.py: **P04, P05, P06, P24, P25, P26**, and negative controls **N09, N16, N17, N18**.)*

---

## 4. Theorem 3: Exact Dyadic-Shell Hellinger Bound for Max-Cooling (Interval, Energy-Window and Bimodal Corollaries)

**Scope (Revision 2).** Every statement in this section concerns the max-cooling unitary $U_{\mathrm{MC}}$ only. PC-90901 allows any joint unitary with $q_n \le \frac{1}{2} n^{-3}$, and max-cooling need not minimise $\Sigma$ under that constraint: negative control **N13** gives an $n = 2$ bath and a permutation $U'$ with $q(U') = 21/341 \le 1/16$ and $\Sigma(U') < \Sigma_{\mathrm{MC}}$. The lower bounds below are therefore obstructions for max-cooling, not for PC-90901 itself.

**Theorem 3.** *For ANY $n$-qubit bath with sorted Gibbs probabilities $p_0 \ge p_1 \ge \dots \ge p_{2^n - 1} > 0$, define the $n+1$ dyadic shells $\mathcal{I}_0 = \{0\}$, $\mathcal{I}_i = \{2^{i-1}, \dots, 2^i - 1\}$ ($1 \le i \le n$), the dyadic shell distribution*
$$P_0 := p_0, \qquad P_i := \sum_{m = 2^{i-1}}^{2^i - 1} p_m \quad (1 \le i \le n), \qquad P_n = q_{\min},$$
*and the shifted shell distribution $S(P)$ on $\{0, \dots, n\}$:*
$$S(P)_0 = S(P)_1 := \frac{P_0}{2(1 - P_n)}, \qquad S(P)_i := \frac{P_{i-1}}{1 - P_n} \quad (2 \le i \le n).$$

1. **(Exact dyadic-shell data-processing and Hellinger lower bound)**
   $$\Sigma_{\mathrm{MC}} \ge (1 - P_n) D_{\mathrm{KL}}\bigl(S(P) \,\big\|\, P\bigr) \ge \sum_{i=2}^n \bigl(\sqrt{P_{i-1}} - \sqrt{P_i}\bigr)^2 - P_n^2.$$

2. **(Corollary 3a -- interval bound and energy concentration)**
   - (i) *For any interval $[a, b] \subseteq \{1, \dots, n\}$ of width $W = b - a \ge 1$ with total shell mass $M = \sum_{i=a}^b P_i$ and boundary floor $\min(P_a, P_b) \le \delta$,*
     $$\Sigma_{\mathrm{MC}} \ge \frac{1}{W} \left(\sqrt{\frac{M}{W+1}} - \sqrt{\delta}\right)_+^2 - P_n^2.$$
   - (ii) *(Proved from energy concentration; Revision 2.) Let $\tau_{\mathsf{B}} = e^{-\beta H_{\mathsf{B}}}/Z$ with $\beta > 0$ and suppose $\tau_{\mathsf{B}}(|H_{\mathsf{B}} - \bar{E}| > \Delta) \le \varepsilon$ for some $\bar{E}$, $\Delta \ge 0$ and $\varepsilon \in (0, 1/4]$ (the Gibbs weight of eigenstates with $|E_m - \bar{E}| > \Delta$). Put $W_0 := 1 + (2\beta\Delta + \ln(2/\varepsilon))/\ln 2$. Then for every integer $K \ge 1$ with $n \ge W_0 + 2K + 1$,*
     $$\Sigma_{\mathrm{MC}} \ge \frac{1}{W_0 + K}\left(\sqrt{\frac{1 - 2\varepsilon}{W_0 + K + 1}} - \sqrt{\frac{2\varepsilon}{K}}\right)_+^2 - P_n^2.$$
   - (iii) *(Temperature range.) If $V(\beta) = \operatorname{Var}_{\tau_{\mathsf{B}}}(H_{\mathsf{B}}) \le v\, n$ at the given $\beta$, then Chebyshev's inequality gives (ii) with $\bar{E} = E(\beta)$, $\Delta = \sqrt{32 v n}$, $\varepsilon = 1/32$. Taking $K = \lceil W_0 \rceil$, for every $n \ge 3 W_0 + 3$,*
     $$\Sigma_{\mathrm{MC}} \ge \frac{19 - 4\sqrt{15}}{192\, W_0^2} - P_n^2 \ge \frac{0.018}{W_0^2} - P_n^2, \qquad W_0 = 1 + \frac{2\beta\sqrt{32 v n} + \ln 64}{\ln 2},$$
     *so $\Sigma_{\mathrm{MC}} = \Omega(1/(\beta^2 v n))$.* No restriction on $\beta$ is used beyond $V(\beta) \le v n$. For translation-invariant local baths, $V(\beta) \le v n$ is the summable-correlation hypothesis of Theorem 2(2), under which the known bound underlying Theorem 2(2) (Reeb-Wolf; Lipka-Bartosik and Perarnau-Llobet, arXiv:2411.00944, Section IV, Eq. (17)) already gives $\Sigma_n(U) = \Omega(1/n)$ for every unitary, so (iii) is not a new obstruction for such baths. Gaussian concentration bounds (Kuwahara and Saito 2020 prove one for Gibbs states above a model-dependent threshold temperature) would make $\varepsilon$ exponentially small in $\Delta^2/n$; we do not use them.

3. **(Corollary 3b -- two energy windows; narrowed in Revision 2)** *Suppose two disjoint energy windows $[E_j - \Delta, E_j + \Delta]$ ($j = 1, 2$) carry Gibbs masses $\mu_1, \mu_2$, the Gibbs mass outside both windows is at most $\varepsilon$, and $\varepsilon < \mu := \min(\mu_1, \mu_2)$. With $W_0$ as in Corollary 3a(ii), for every integer $K \ge 1$ with $n \ge 2W_0 + 3K + 1$,*
   $$\Sigma_{\mathrm{MC}} \ge \frac{1}{2W_0 + 2K}\left(\sqrt{\frac{\mu - \varepsilon}{2W_0 + 2K + 1}} - \sqrt{\frac{3\varepsilon}{K}}\right)_+^2 - P_n^2.$$
   *In particular, if $\Delta = O(\sqrt{n})$, $\mu \ge \mu_* > 0$ and $\varepsilon \le \mu_*/100$, then $\Sigma_{\mathrm{MC}} = \Omega(1/n)$, even though such a bath can have heat capacity $\mathcal{C} = \Theta(n^2)$ when $|E_1 - E_2| = \Theta(n)$.* This replaces Revision 1's claim about "all bimodal first-order baths". We do not prove the two-window hypothesis (with $\Delta = O(\sqrt{n})$ and small $\varepsilon$) for any translation-invariant local Hamiltonian at a first-order transition, and even where it holds the conclusion concerns max-cooling only. The explicit $n = 32$ bimodal shell profile of **P09** is a non-local example.

4. **(Corollary 3c -- Exact Two-Level Maximal-Heat-Capacity Obstruction)** *For the two-level spectrum ($\Omega_0 = 1$, $\Omega_1 = 2^n - 1$): (a) at maximal heat capacity ($P_0 = P_1 = 1/2$, $\mathcal{C} = \frac{1}{4}\beta^2 E_1^2 \sim \frac{\ln^2 2}{4} n^2$), one has $q_{\min} = \frac{2^{n-1}}{2(2^n - 1)} > \frac{1}{4}$, violating $q_n \le \frac{1}{2} n^{-3}$ for all $n \ge 2$; (b) enforcing $q_{\min} = \frac{1}{2} n^{-3}$ forces $P_0 = 1 - \frac{2^n - 1}{2^n} n^{-3}$ and $\beta E_1 = n \ln 2 + 3 \ln n + O(1)$, whence $\Sigma_{\mathrm{MC}} > \frac{\ln 2}{4} n \to +\infty$.* Lipka-Bartosik and Perarnau-Llobet (arXiv:2411.00944, Section IV, text after Eq. (17), and their Appendix C) already noted that a phase transition is not sufficient and that the spectrum maximising the heat capacity does not enable approaching Landauer's bound.

5. **(Lemma 3d -- state counting; Revision 2)** *Let $\tau_{\mathsf{B}} = e^{-\beta H_{\mathsf{B}}}/Z$ with $\beta > 0$ on $d = 2^n$ states, with ranks $m = 0, \dots, d-1$ ordered by non-decreasing energy (so $p_m$ is non-increasing). For a window $\mathcal{W} = \{m : |E_m - E_c| \le \Delta\}$ and any $\eta \in (0, 1]$ there are shells $1 \le a_0 \le b_0 \le n$ with*
   $$b_0 - a_0 \le 1 + \frac{2\beta\Delta + \ln(2/\eta)}{\ln 2}$$
   *such that the states of $\mathcal{W}$ whose rank lies outside $\mathcal{I}_{a_0} \cup \dots \cup \mathcal{I}_{b_0}$ have total Gibbs probability at most $\eta$.*

### Proof of Theorem 3

**Part 1.** Let $a_m := p_{\lfloor m/2 \rfloor}/2$ and $b_m := p_{d/2 + \lfloor m/2 \rfloor}/2$. On the dyadic partition $\{\mathcal{I}_0, \dots, \mathcal{I}_n\}$, $p(\mathcal{I}_i) = P_i$, $a(\mathcal{I}_0) = a(\mathcal{I}_1) = P_0/2$, and for every $2 \le i \le n$,
$$a(\mathcal{I}_i) = \sum_{m = 2^{i-1}}^{2^i - 1} \frac{p_{\lfloor m/2 \rfloor}}{2} = \sum_{k = 2^{i-2}}^{2^{i-1} - 1} p_k = P_{i-1},$$
so $\hat{a}(\mathcal{I}_i) = a(\mathcal{I}_i)/(1 - P_n) = S(P)_i$. By Theorem 1 (Part 3) and the data-processing (log-sum) inequality for KL divergence,
$$\Sigma_{\mathrm{MC}} \ge (1 - P_n) D_{\mathrm{KL}}(\hat{a} \| p) \ge (1 - P_n) D_{\mathrm{KL}}\bigl(S(P) \,\big\|\, P\bigr).$$
Set $x_i := a(\mathcal{I}_i)$ ($\sum x_i = 1 - P_n$) and $y_i := P_i$ ($\sum y_i = 1$). Using $\ln u \le 2(\sqrt{u} - 1)$ for $u > 0$, we have $x_i \ln(x_i/y_i) \ge 2(x_i - \sqrt{x_i y_i}) = (\sqrt{x_i} - \sqrt{y_i})^2 + (x_i - y_i)$. Summing over $i = 0, \dots, n$ yields
$$\sum_{i=0}^n x_i \ln\frac{x_i}{y_i} \ge \sum_{i=0}^n (\sqrt{x_i} - \sqrt{y_i})^2 - P_n.$$
Meanwhile, $(1 - P_n) D_{\mathrm{KL}}(S(P) \| P) = \sum_{i=0}^n x_i \ln(x_i/y_i) - (1 - P_n)\ln(1 - P_n)$. For $t \in [0, 1/2]$, $-(1 - t)\ln(1 - t) = (1 - t)(t + t^2/2 + \dots) = t - t^2/2 - t^3/6 - \dots \ge t - t^2$. Adding the two bounds cancels $-P_n$ and $+P_n$ identically:
$$\Sigma_{\mathrm{MC}} \ge (1 - P_n) D_{\mathrm{KL}}\bigl(S(P) \,\big\|\, P\bigr) \ge \sum_{i=0}^n (\sqrt{x_i} - \sqrt{y_i})^2 - P_n^2 \ge \sum_{i=2}^n \bigl(\sqrt{P_{i-1}} - \sqrt{P_i}\bigr)^2 - P_n^2.$$

**Corollary 3a(i).** On any interval $[a, b] \subseteq \{1, \dots, n\}$ of width $W = b - a$, let $m \in [a, b]$ maximize $P_m$, so $P_m \ge M/(W+1)$ and $\sqrt{P_m} \ge \sqrt{M/(W+1)}$. Assuming without loss of generality $P_b \le \delta$ (if $P_a \le \delta$ reverse the direction), Cauchy-Schwarz gives
$$\sum_{i=a+1}^b (\sqrt{P_{i-1}} - \sqrt{P_i})^2 \ge \sum_{i=m+1}^b (\sqrt{P_{i-1}} - \sqrt{P_i})^2 \ge \frac{(\sqrt{P_m} - \sqrt{P_b})^2}{b - m} \ge \frac{\bigl(\sqrt{M/(W+1)} - \sqrt{\delta}\bigr)_+^2}{W}.$$
The right-hand side of (i) decreases in $W$ and $\delta$ and increases in $M$, so upper bounds on $W, \delta$ and lower bounds on $M$ may be substituted.

**Lemma 3d.** Let $r_2 := \#\{m : E_m \le E_c + \Delta\}$; these are the ranks $0, \dots, r_2 - 1$. Each of them has $p_m \ge e^{-\beta(E_c + \Delta)}/Z$, so $r_2 \le Z e^{\beta(E_c + \Delta)}$. Each state of $\mathcal{W}$ has $p_m \le e^{-\beta(E_c - \Delta)}/Z$. Put $R := \max\bigl(1, \lfloor \eta Z e^{\beta(E_c - \Delta)} \rfloor\bigr)$. The states of $\mathcal{W}$ with rank $< R$ have total probability at most $R e^{-\beta(E_c - \Delta)}/Z \le \eta$ (if $R = 1$ because $\eta Z e^{\beta(E_c - \Delta)} < 1$, the single state of rank $0$ has probability $< \eta$). Let $a_0 := \lfloor \log_2 R \rfloor + 1 \ge 1$, so every rank in shells below $a_0$ is $< 2^{a_0 - 1} \le R$, and $b_0 := \max(a_0, \lfloor \log_2 (r_2 - 1) \rfloor + 1)$ (or $b_0 := a_0$ if $r_2 \le 1$), so every rank in shells above $b_0$ is $\ge r_2$ and lies outside $\mathcal{W}$; $b_0 \le n$ because $r_2 \le 2^n$. Hence the states of $\mathcal{W}$ outside shells $a_0, \dots, b_0$ carry probability at most $\eta$. If $b_0 > a_0$, then $b_0 - a_0 \le \log_2(r_2/R) + 1$. If $\eta Z e^{\beta(E_c - \Delta)} \ge 1$, then $R \ge \eta Z e^{\beta(E_c - \Delta)}/2$ and $r_2/R \le 2 e^{2\beta\Delta}/\eta$; otherwise $R = 1$ and $r_2/R = r_2 \le Z e^{\beta(E_c + \Delta)} < e^{2\beta\Delta}/\eta$. In both cases $b_0 - a_0 \le 1 + (2\beta\Delta + \ln(2/\eta))/\ln 2$.

**Corollary 3a(ii).** Apply Lemma 3d to $\mathcal{W} = \{|E_m - \bar{E}| \le \Delta\}$ with $\eta = \varepsilon$. The band $\mathcal{B} = \{a_0, \dots, b_0\}$ has $b_0 - a_0 \le W_0$ and shell mass at least $\tau(\mathcal{W}) - \varepsilon \ge 1 - 2\varepsilon$, so the shells outside $\mathcal{B}$ carry total mass at most $2\varepsilon$. The numbers of shells in $\{1, \dots, n\}$ below and above $\mathcal{B}$ add up to $n - (b_0 - a_0 + 1) \ge n - W_0 - 1 \ge 2K$, so one side has at least $K$ shells. Among the $K$ shells adjacent to $\mathcal{B}$ on that side, some shell $s$ has $P_s \le 2\varepsilon/K$ (pigeonhole). The interval from $s$ to the far end of $\mathcal{B}$ has width at most $W_0 + K$, mass at least $1 - 2\varepsilon$ and an endpoint with $P_s \le 2\varepsilon/K$; Corollary 3a(i) gives the bound.

**Corollary 3a(iii).** Chebyshev gives $\tau(|H - E(\beta)| > \Delta) \le V/\Delta^2 \le 1/32$. With $K = \lceil W_0 \rceil$ and $W_0 \ge 7$: $W_0 + K \le 3W_0$, $W_0 + K + 1 \le 4W_0$, $2\varepsilon/K \le 1/(16 W_0)$, so the bracket in (ii) is at least $(\sqrt{15}/8 - 1/4)/\sqrt{W_0} = (\sqrt{15} - 2)/(8\sqrt{W_0})$, whose square is $(19 - 4\sqrt{15})/(64 W_0)$; dividing by $W_0 + K \le 3 W_0$ gives the stated constant. The room condition $n \ge W_0 + 2K + 1$ holds when $n \ge 3W_0 + 3$.

**Corollary 3b.** Apply Lemma 3d to both windows with $\eta = \varepsilon$, obtaining bands $\mathcal{B}_j = \{a_j, \dots, b_j\}$, $a_1 \le a_2$. A state lies outside $\mathcal{B}_1 \cup \mathcal{B}_2$ only if it is outside both windows (mass $\le \varepsilon$) or lies in window $j$ but outside $\mathcal{B}_j$ (mass $\le \varepsilon$ each), so the shells outside $\mathcal{B}_1 \cup \mathcal{B}_2$ carry mass at most $3\varepsilon$. If at least $K$ shells lie strictly between $b_1$ and $a_2$, pick among the first $K$ of them a shell $s$ with $P_s \le 3\varepsilon/K$; the interval $[a_1, s]$ has width $\le W_0 + K$ and mass $\ge \mu_1 - \varepsilon$. Otherwise $\mathcal{B}_1 \cup \mathcal{B}_2$ lies in an interval of width $\le 2W_0 + K$ with mass $\ge \mu_1 + \mu_2 - 2\varepsilon$; since $n \ge 2W_0 + 3K + 1$ one side of it has $K$ free shells in $\{1, \dots, n\}$, one of which has $P_s \le 3\varepsilon/K$, giving an interval of width $\le 2W_0 + 2K$. In both cases Corollary 3a(i) applies with $W \le 2W_0 + 2K$, $M \ge \mu - \varepsilon$, $\delta \le 3\varepsilon/K$. For the "in particular": take $K = \lceil W_0 \rceil$; then $2W_0 + 2K + 1 \le 5W_0$ and $3\varepsilon/K \le 0.03\mu/W_0$, so the bracket is at least $(\sqrt{0.198} - \sqrt{0.03})\sqrt{\mu/W_0} > 0.27\sqrt{\mu/W_0}$, which gives $\Sigma_{\mathrm{MC}} \ge 0.014\,\mu/W_0^2 - P_n^2$ with $W_0 = O(\sqrt{n})$, for $n \ge 5W_0 + 4$.

**Corollary 3c.** Direct evaluation of $q_{\min} = \frac{2^{n-1}}{2^n - 1} P_1$ gives $q_{\min} = \frac{2^{n-2}}{2^n - 1} > \frac{1}{4}$ when $P_1 = 1/2$. When $q_{\min} = \frac{1}{2} n^{-3}$, $P_1 = \frac{2^n - 1}{2^n} n^{-3}$, $P_0 = 1 - P_1$, and max-cooling transfers weight $\Delta R_1 = \frac{P_0}{2} - \frac{P_1}{2(2^n - 1)} = \frac{1}{2} - O(n^{-3})$ across the gap $\beta E_1 = \ln\bigl((2^n - 1) P_0 / P_1\bigr) = n \ln 2 + 3 \ln n + O(1)$, yielding $\Sigma_{\mathrm{MC}} = \Delta R_1 \beta E_1 + h_2(q_{\min}) - \ln 2 > \frac{\ln 2}{4} n$ for all $n \ge 4$. $\square$

*(Certified in verify_certificate.py: **P07, P08, P09, P10, P22, P23**, and negative controls **N03, N06, N07, N13, N14**.)*

---

## 5. Theorem 4: Explicit Purely Rational Dyadic Bath with $\Sigma_{\mathrm{MC}}(n) = (20 + o(1))/n^2$ and $\Sigma_{\mathrm{MC}}(n) \le 22/n^2$ at $q_n = \frac{1}{2}n^{-3}$

**Prior work (credit, Revision 2).** This construction is a variant of the one by Lipka-Bartosik and Perarnau-Llobet, arXiv:2411.00944 (Phys. Rev. Lett. **135**, 170404 (2025)). Their Eq. (14) uses the same dyadic degeneracy ladder ($\Omega_0 = 1$, $\Omega_i = 2^{i-1}$), their Eq. (15) gives the shell energies, they use the max-cooling unitary with $q = \frac{1}{2} n^{-\alpha}$, and their Eq. (3), Eq. (16) and Appendix B (Eqs. (B43)-(B46)) give entropy production $2\pi^2/n^2$ to leading order. Their leading constant $2\pi^2 \approx 19.74$ is smaller than our $20$. What Theorem 4 adds is limited: shell weights that are rational polynomials, so that monotonicity and finite-$n$ values can be checked in exact arithmetic, and an explicit bound valid for every $n \ge 4$ (Part 4). Like theirs, this bath is not a translation-invariant local Hamiltonian.

**Theorem 4.** *For every integer $n \ge 4$, consider the $n$-qubit bath ($d = 2^n$) on the dyadic degeneracy ladder $\Omega_0 = 1$, $\Omega_i = 2^{i-1}$ ($1 \le i \le n$) with purely rational shell probabilities:*
$$P_n := \frac{1}{2 n^3}, \qquad P_0 = P_1 := \frac{1 - P_n}{S_n} \cdot 9(n - 1)^2, \qquad P_i := \frac{1 - P_n}{S_n} (i + 2)^2 (n - i)^2 \quad (1 \le i \le n - 1),$$
*where $S_n := 9(n-1)^2 + \sum_{i=1}^{n-1} (i+2)^2 (n-i)^2$. Then:*
1. *(Exact closed form)* $S_n = \dfrac{n^5 + 10 n^4 + 40 n^3 + 200 n^2 - 521 n + 270}{30} \in \mathbb{Z}_{>0}$.
2. *(Exact monotonicity)* The per-state Gibbs probabilities $\tilde{p}_i := P_i / \Omega_i$ satisfy $\tilde{p}_0 = \tilde{p}_1 > \tilde{p}_2 > \dots > \tilde{p}_n > 0$ for every $n \ge 4$.
3. *(Leading constant)* Under max-cooling, $q_{\min} = P_n = \frac{1}{2} n^{-3}$ and
   $$\frac{20}{n^2} - O\!\left(\frac{\ln n}{n^3}\right) \le \Sigma_{\mathrm{MC}}(n) \le \frac{20}{n^2} + \frac{528 + 121.5 \ln n}{n^3}, \qquad\text{so}\qquad \Sigma_{\mathrm{MC}}(n) = \frac{20 + o(1)}{n^2}.$$
4. *(Bound for every $n$)* $\Sigma_{\mathrm{MC}}(n) \le 22/n^2$ for every $n \ge 4$.
5. *(Withdrawn in Revision 2: $\Sigma_n \le 20/n^2$ for all $n$.)* Revision 1 stated $\Sigma_n \le 20/n^2$ in this heading, in the status paragraph and in the issue. That claim is withdrawn. The tail term satisfies $0 \le P_n D_{\mathrm{KL}}(\hat{b} \| p) \le 3 \ln n/(2n^3)$, and exact brackets give $n^3 P_n D_{\mathrm{KL}}(\hat{b} \| p) - \frac{3}{2}\ln n \in [-1.7, -1]$ at $n = 16, 64, 256$ (**P19**; $-1.614\ldots$ at $n = 256$), consistent with the maintainer's expansion $P_n D_{\mathrm{KL}}(\hat{b} \| p) = \frac{3}{2} \ln n/n^3 + O(n^{-3})$ with a positive leading sign; a 60-digit evaluation up to $n = 8192$ shows the remaining term behaving like $20/n^2 - 115.2/n^3$. Together these indicate $n^2 \Sigma_{\mathrm{MC}}(n) > 20$ once $\ln n \gtrsim 78$, as the maintainer pointed out. We do not prove the $n^{-3}$ coefficients; only Parts 3 and 4 are claimed. The finite-range values $n^2 \Sigma_{\mathrm{MC}}(n) < 20$ for $n = 4, 8, 12, 16, 32, 64$ (**P12**, reaching $n^2 \Sigma_{\mathrm{MC}}(64) \in [18.348144, 18.348145]$) remain correct.

### Proof of Theorem 4

**Part 1.** Substituting $j = n - i$ into $\sum_{i=1}^{n-1} (i+2)^2(n-i)^2 = \sum_{j=1}^{n-1} (n + 2 - j)^2 j^2$ and applying Faulhaber's formulas for $\sum_{j=1}^{n-1} j^2, j^3, j^4$ plus $9(n-1)^2$ yields $30 S_n = n^5 + 10 n^4 + 40 n^3 + 200 n^2 - 521 n + 270$.

**Part 2.** Since $\Omega_0 = \Omega_1 = 1$, $\tilde{p}_0 = \tilde{p}_1$. For $1 \le i \le n - 2$, $\Omega_{i+1} = 2 \Omega_i$, so
$$\frac{\tilde{p}_{i+1}}{\tilde{p}_i} = \frac{P_{i+1}}{2 P_i} = \frac{1}{2} \left(\frac{i+3}{i+2}\right)^2 \left(\frac{n-i-1}{n-i}\right)^2 < \frac{1}{2} \left(\frac{4}{3}\right)^2 = \frac{8}{9} < 1.$$
For $i = n - 1$, $P_{n-1} = \frac{1 - P_n}{S_n} (n+1)^2 > \frac{1}{2 n^3} = P_n$ for all $n \ge 4$ (since $S_n < 2 n^5$), so $\tilde{p}_n / \tilde{p}_{n-1} = P_n / (2 P_{n-1}) < 1/2 < 1$.

**Part 3 (rewritten in Revision 2).** Because $p$ is constant on each dyadic shell and $\hat{a}$ is constant on each shell ($\hat{a}_m = p_{\lfloor m/2 \rfloor}/(2(1 - P_n))$, and $\lfloor m/2 \rfloor$ runs over shell $i-1$ when $m$ runs over shell $i \ge 2$), the intra-shell term of the chain rule vanishes and $D_{\mathrm{KL}}(\hat{a} \| p) = D_{\mathrm{KL}}(S(P) \| P)$. Also $\hat{b}$ is uniform on all $2^n$ states. By Theorem 1 (Part 3),
$$\Sigma_{\mathrm{MC}} = (1 - P_n) D_{\mathrm{KL}}(S(P) \| P) + P_n D_{\mathrm{KL}}(\hat{b} \| p).$$
*Tail.* $D_{\mathrm{KL}}(\hat{b} \| p) \le \max_m \ln(\hat{b}_m/p_m) = \ln(1/(d \tilde{p}_n)) = \ln n^3$, because $\tilde{p}_n$ is the smallest per-state probability (Part 2) and $d \tilde{p}_n = 2 P_n = n^{-3}$. So $0 \le P_n D_{\mathrm{KL}}(\hat{b} \| p) \le 3 \ln n/(2 n^3)$.

*Main term.* Write $x_i := a(\mathcal{I}_i)$ ($x_0 = x_1 = P_0/2$, $x_i = P_{i-1}$ for $i \ge 2$) and $\varphi(x, y) := x \ln(x/y) - x + y = \int_y^x (x - s)/s \, ds \ge 0$, so that
$$\frac{(x - y)^2}{2 \max(x, y)} \le \varphi(x, y) \le \frac{(x - y)^2}{2 \min(x, y)}.$$
Since $\sum_i (x_i - P_i) = -P_n$, $(1 - P_n) D_{\mathrm{KL}}(S(P) \| P) = \sum_{i=0}^n \varphi(x_i, P_i) - P_n - (1 - P_n)\ln(1 - P_n)$, and $P_n - P_n^2 \le -(1 - P_n)\ln(1 - P_n) \le P_n$ gives
$$\sum_{i=0}^n \varphi(x_i, P_i) - P_n^2 \le (1 - P_n) D_{\mathrm{KL}}(S(P) \| P) \le \sum_{i=0}^n \varphi(x_i, P_i).$$
Let $c := (1 - P_n)/S_n$ and $g(i) := (i+2)^2(n-i)^2$, so $P_i = c\, g(i)$ for $1 \le i \le n-1$. Since $30 S_n - n^5 = 10n^4 + 40n^3 + 200n^2 - 521n + 270 > 0$ for $n \ge 3$, $c < 30/n^5$.
- $i = 0, 1$: $\varphi \le P_0/4$ each, total $P_0/2 = 9c(n-1)^2/2 < 135/n^3$.
- $i = n$: $x = P_{n-1} = c(n+1)^2 > y = P_n$, so $\varphi \le x \ln(x/y)$ with $x/y = 2n^3 c (n+1)^2 < 60(n+1)^2/n^2 \le 375/4$; hence $\varphi < 30 \cdot \frac{25}{16} \ln\frac{375}{4} \cdot n^{-3} < 213/n^3$.
- $2 \le i \le n-1$: with $A = i + 2$, $B = n - i$, $g(i-1) - g(i) = (A - B - 1)(2AB + A - B - 1)$ and $A - B - 1 = 2i + 1 - n$. If $2i + 1 \ge n$, then $\min = g(i) = A^2B^2$ with $(2AB + A - B - 1)/(AB) = 2 + (A - B - 1)/(AB) \le 2 + 1/B$, and $\max = g(i-1) = (A-1)^2(B+1)^2$ with $(2AB + A - B - 1)/((A-1)(B+1)) = 2 - (A - B - 1)/((A-1)(B+1)) \ge 2 - 1/(B+1)$. If $2i + 1 < n$, then $\min = g(i-1)$ with ratio $2 + (B + 1 - A)/((A-1)(B+1)) \le 2 + 1/(A-1)$, and $\max = g(i)$ with ratio $2 - (B + 1 - A)/(AB) \ge 2 - 2/A$. With $m_i := n - i$ if $2i + 1 \ge n$ and $m_i := i + 1$ otherwise, this gives
  $$\frac{c}{2}(2i + 1 - n)^2 \Bigl(4 - \frac{8}{m_i}\Bigr) \le \varphi(x_i, P_i) \le \frac{c}{2}(2i + 1 - n)^2 \Bigl(2 + \frac{1}{m_i}\Bigr)^2$$
  (checked exactly for $4 \le n \le 120$ in **P20(b)**). Each value of $m_i \ge 1$ occurs at most twice, $\sum_{i=0}^{n-1}(2i + 1 - n)^2 = (n^3 - n)/3$, $|2i + 1 - n| \le n$, $H_n \le 1 + \ln n$ and $\sum_m m^{-2} < 2$. Summing,
  $$\sum_{i=2}^{n-1} \varphi(x_i, P_i) \le \frac{2c(n^3 - n)}{3} + c\, n^2 (4H_n + 2) < \frac{20}{n^2} + \frac{180 + 120 \ln n}{n^3},$$
  $$\sum_{i=2}^{n-1} \varphi(x_i, P_i) \ge 2c\Bigl[\frac{n^3 - n}{3} - (n-1)^2 - (n-3)^2\Bigr] - 8 c\, n^2 H_n = \frac{20}{n^2} - O\!\left(\frac{\ln n}{n^3}\right),$$
  the last step because $c\, n^5 = 30 + O(1/n)$.

Adding the pieces, $\Sigma_{\mathrm{MC}}(n) \le 20/n^2 + (135 + 213 + 180 + 120 \ln n + 1.5 \ln n)/n^3 = 20/n^2 + (528 + 121.5 \ln n)/n^3$, and dropping the nonnegative terms $i = 0, 1, n$ and the tail, $\Sigma_{\mathrm{MC}}(n) \ge 20/n^2 - O(\ln n/n^3)$. Hence $n^2 \Sigma_{\mathrm{MC}}(n) \to 20$.

**Part 4.** For $n \ge 700$, $(528 + 121.5 \ln n)/n$ is decreasing and is below $1.9$ at $n = 700$, so $n^2 \Sigma_{\mathrm{MC}}(n) < 21.9$. For $4 \le n \le 699$, the verifier evaluates the upper bound $U(n)$ of Part 3 term by term (the exact interior sum of $(x_i - P_i)^2/(2\min(x_i, P_i))$ rounded up, $P_0/2$, the $i = n$ term $x \ln(x/y) - x + y$ and $3 \ln n/(2n^3)$ with upper ends of exact logarithm brackets) and checks $n^2 U(n) \le 22$ exactly; the maximum is $n^2 U(67) \approx 21.84$ (**P20(a)**).

*Heat capacity.* The dimensionless heat capacity of this bath is $\mathcal{C}_n = \operatorname{Var}_{P}(-\ln \tilde{p}_i) = (\ln 2)^2 n^2 \operatorname{Var}_f(t) + O(n)$ with $f(t) = 30t^2(1-t)^2$, i.e. $\mathcal{C}_n = \frac{(\ln 2)^2}{28} n^2 + O(n) \approx 0.01716\, n^2 = \Theta(n^2)$ (certified at $n = 8, 16, 32$ in **P18**). $\square$

*(Certified in verify_certificate.py: **P11, P12, P13, P18, P19, P20, P21**, and negative controls **N01, N14, N15**.)*

---

## 6. Theorem 5: Exact Finite-$n$ Local Lattice Certificates (Product Bath, 1D Ising Ring, and 2D $3 \times 3$ Periodic Ising Torus)

**Theorem 5.** *The following exact integer spectra and rational erasure bounds hold unconditionally:*

1. **(Homogeneous product bath, $r = 0$)** *For $H_n = \sum_{j=1}^n \frac{\omega}{2}\sigma_j^z$ with rational Boltzmann step $x = e^{-\beta\omega} = 1/3$ ($\beta\omega = \ln 3 > \ln 2$), max-cooling obeys an $\Omega(1)$ discrete-energy quantization floor $\lim_{n \to \infty} \Sigma_{\mathrm{MC}}(n) = \frac{3}{4}\ln 3 - \ln 2 \in [0.130812, 0.130813] > 0$, with $\Sigma_{\mathrm{MC}}(n) > 0.130813$ certified at $n = 4, 6, 8$.*

2. **(1D periodic Ising ring, $D = 1, k = 1, r = 1$)** *For $H_n = -J \sum_{i=1}^n \sigma_i^z \sigma_{i+1}^z$ at $u = e^{-2\beta J} = 1/3$, the exact transfer-matrix variance matches brute-force $2^n$-state enumeration identically for $n = 4, 6, 8$ (e.g., $\operatorname{Var}(H_8) = \frac{425448}{66049} J^2 \approx 6.441 J^2 < 8 J^2$), confirming linear variance and Theorem 2's $\Omega(1/n)$ barrier.*

3. **(2D $3 \times 3$ periodic Ising torus, $D = 2, k = 1, r = 1, L = 3, n = 9$)** *Exact enumeration over all $2^9 = 512$ spin configurations of $H_9 = -J \sum_{\langle i,j \rangle} \sigma_i^z \sigma_j^z$ on $(\mathbb{Z}/3\mathbb{Z})^2$ yields the exact integer degeneracy spectrum*
   $$\{(E/J, \deg)\} = \{(-18, 2),\; (-10, 18),\; (-6, 48),\; (-2, 198),\; (+2, 144),\; (+6, 102)\},$$
   *with $\sum \deg = 512$, $\sum E \cdot \deg = 0$, and even degeneracies by $\mathbb{Z}_2$ spin-flip symmetry. At rational bond weight $x = e^{-2\beta J} = 1/4$ ($\beta J = \ln 2$), the bath satisfies the PC-90901 erasure threshold $q_{\min} < \frac{1}{2} \cdot 9^{-3} = \frac{1}{1458}$ with exact rational bracket $\Sigma_{\mathrm{MC}} \in [2.033430, 2.033431]$ ($n^2 \Sigma_{\mathrm{MC}} > 164$).*

*(Certified in verify_certificate.py: **P14, P15, P16**, and negative controls **N08, N10**.)*

---

## 7. Proposition 6: Max-Cooling Dyadic-Shell Criterion (Revision 1's "Exact Conditional Reduction Theorem", narrowed)

**Scope change (Revision 2).** Revision 1 presented this result as an "Exact Conditional Reduction Theorem" that isolates the remaining open problem. That claim is withdrawn. Part 1 is an exact criterion for the max-cooling unitary only. PC-90901 allows any unitary with $q_n \le \frac{1}{2} n^{-3}$, and we have not proved that restricting to max-cooling loses nothing at order $n^{-2}$. Theorem 1(2) shows that max-cooling is optimal only among unitaries with $q = q_{\min}$, and negative control **N13** gives an $n = 2$ bath where a permutation with $q_{\min} < q' = 21/341 \le 1/16$ has $\Sigma(U') < \Sigma_{\mathrm{MC}}$. So failure of Condition I or II below does not exclude a solution of PC-90901. Theorem 3's obstruction has the same max-cooling scope.

**Proposition 6.** *Let $H_{\mathsf{B}}^{(L_m)} = \sum_{x \in \Lambda_{L_m}} T_x(h)$ be any translation-invariant $(D, k, r, J)$-local bath sequence ($\|h\| \le J$, $L_m \to \infty$, $n_m = k L_m^D$) at fixed $\beta > 0$ achieving $q_{\min}(n_m) \le \frac{1}{2} n_m^{-3}$.*

1. **(Exact criterion for max-cooling only)** *By Theorem 1 (Parts 3-4) and the exact chain rule of KL divergence on the dyadic shell partition $\{\mathcal{I}_0, \dots, \mathcal{I}_{n_m}\}$,*
   $$(1 - q_{\min}) \left[D_{\mathrm{KL}}\bigl(S(P^{(m)}) \,\big\|\, P^{(m)}\bigr) + \sum_{i=0}^{n_m} S(P^{(m)})_i \, D_{\mathrm{KL}}\bigl(\hat{a}^{(m)}(\cdot \mid \mathcal{I}_i) \,\big\|\, p^{(m)}(\cdot \mid \mathcal{I}_i)\bigr)\right] \le \Sigma_{\mathrm{MC}}(n_m) \le \text{LHS} + \left(\frac{\beta J}{k} + \frac{\ln 2}{2}\right)\frac{1}{n_m^2}.$$
   *Therefore $\Sigma_{\mathrm{MC}}(n_m) = O(1/n_m^2)$ for the max-cooling unitary holds **if and only if** both:*
   - **(Condition I -- Macroscopic Dyadic-Shell Smoothness):** $D_{\mathrm{KL}}(S(P^{(m)}) \| P^{(m)}) = O(1/n_m^2)$ (which by Theorem 3 requires $\sum_{i=2}^{n_m} (\sqrt{P^{(m)}_{i-1}} - \sqrt{P^{(m)}_i})^2 = O(1/n_m^2)$, and so fails under the energy-window hypotheses of Corollaries 3a(ii) and 3b); **and**
   - **(Condition II -- Intra-Shell Alignment):** $\sum_{i=0}^{n_m} S(P^{(m)})_i \, D_{\mathrm{KL}}(\hat{a}^{(m)}(\cdot \mid \mathcal{I}_i) \| p^{(m)}(\cdot \mid \mathcal{I}_i)) = O(1/n_m^2)$.

2. **(Necessary condition for ALL joint unitaries, a consequence of the known Theorem 2(1))** *If ANY sequence of joint unitaries $U_{L_m}$ (not restricted to max-cooling) achieves $q_{n_m} \le \frac{1}{2} n_m^{-3}$ and $\Sigma_{n_m}(U_{L_m}) \le C / n_m^2$, then by Theorem 2(1), the known bound of Reeb and Wolf (arXiv:1306.4352, Eqs. (22), (23), (45), (46)) and Lipka-Bartosik and Perarnau-Llobet (arXiv:2411.00944, Section IV, Eq. (17)),*
   $$\sup_{\gamma \in [\beta_m^*, \beta]} \mathcal{C}_{n_m}(\gamma) \ge \frac{\bigl(\ln 2 - h_2(q_{n_m})\bigr)^2}{2 C} n_m^2 = \Omega(n_m^2).$$
   *Here $\mathcal{C}_{n_m}$ is normalised as in Theorem 2, so that this supremum denotes $\beta^2 V_{\max}$. The qualitative statement, that only environments near a critical point can beat $O(1/n)$, is already the conclusion drawn after Eq. (17) in Section IV of arXiv:2411.00944; this part only rearranges the known bound to give the explicit constant required by $\Sigma_{n_m} \le C/n_m^2$. In particular, any affirmative solution to PC-90901 must exhibit $\Omega(n^2)$ heat capacity somewhere on $[\beta_m^*, \beta]$. This excludes summable-correlation (finite-correlation-length) phases on that interval and the 1D periodic Ising ring. It also excludes critical points whose finite-size heat capacity is $o(n^2)$ on $[\beta_m^*, \beta]$; this is expected for 2D and 3D Ising criticality ($\alpha < 1$), but we do not prove those finite-size bounds here.*

### Proof of Proposition 6

Part 1 follows directly from Theorem 1 (Parts 3 and 4) together with the exact chain rule of KL divergence: for any partition $\{\mathcal{I}_i\}$, $D_{\mathrm{KL}}(\hat{a} \| p) = D_{\mathrm{KL}}(\hat{a}(\mathcal{I}_\cdot) \| p(\mathcal{I}_\cdot)) + \sum_i \hat{a}(\mathcal{I}_i) D_{\mathrm{KL}}(\hat{a}(\cdot \mid \mathcal{I}_i) \| p(\cdot \mid \mathcal{I}_i))$, where $\hat{a}(\mathcal{I}_i) = S(P)_i$ and $p(\mathcal{I}_i) = P_i$. Part 2 is an immediate rearrangement of the known bound recorded as Theorem 2 (Part 1) using $h_2(q_{n_m}) = O(n_m^{-3} \ln n_m) \to 0$. $\square$

*(Certified in verify_certificate.py: **P17, P18, P26**, and negative controls **N13, N16, N18**.)*

---

## 8. Verified References

1. P. Lipka-Bartosik and M. Perarnau-Llobet, *Minimizing Dissipation via Interacting Environments: Quadratic Convergence to Landauer Bound*, Phys. Rev. Lett. **135**, 170404 (2025), https://doi.org/10.1103/5w1r-1nzs / https://arxiv.org/abs/2411.00944. (Opened in Revision 3: Section IV, Eq. (17) and the following text, v1. Opened in Revision 2: Eq. (3), Eqs. (14)-(16) and Appendix B, Eqs. (B43)-(B46); dyadic degeneracy $\Omega_i = 2^{i-1}$, max-cooling, leading constant $2\pi^2$.)
2. D. Reeb and M. M. Wolf, *An improved Landauer principle with finite-size corrections*, New J. Phys. **16**, 103011 (2014), https://doi.org/10.1088/1367-2630/16/10/103011 / https://arxiv.org/abs/1306.4352. (Opened in Revision 3: v3, Theorem 3, Eqs. (22)-(23), and Section 4.2, Eqs. (39), (45), (46); Eq. (49) is a different bound, stated only for $\beta\Delta Q \le 0$.)
3. T. Kuwahara and K. Saito, *Gaussian concentration bound and Ensemble equivalence in generic quantum many-body systems including long-range interactions*, Annals of Physics **421**, 168278 (2020), https://doi.org/10.1016/j.aop.2020.168278 / https://arxiv.org/abs/1906.10872. (Mentioned only as an alternative to Chebyshev in Corollary 3a(iii); not used in any proof.)
4. P. Taranto, F. Bakhshinezhad, A. Bluhm, R. Silva, N. Friis, M. P. E. Lock, G. Vitagliano, F. C. Binder, T. Debarba, E. Schwarzhans, F. Clivaz, and M. Huber, *Landauer Versus Nernst: What is the True Cost of Cooling a Quantum System?*, PRX Quantum **4**, 010332 (2023), https://doi.org/10.1103/prxquantum.4.010332.
