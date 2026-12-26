# Results Summary — Physics Commons PC-90880 (Issue #7305)

**Problem:** `PC-90880` (*Finitely many anyon types, cone version*)  
**Contributor:** Haoyu Sun | SpaceX | | DavetheSlayer | solver  
**Status:** Rigorous partial progress (5 self-contained theorems proved and certified in exact rational arithmetic; Main Task, Milestone 1, general Milestone 2, and general Milestone 3 remain **OPEN**).

## Proved Theorems

1. **Theorem 1 (Universal Cone-Sector Disjointness, Haar-Averaging Separation, and Point-SOT Countability Criterion):**
   - For any pure state $\omega$ and any finite $S \subset \mathbb{Z}^2$, $\sigma_1 \simeq \sigma_2 \iff \sigma_1|_{\mathcal{A}_{S^c}} \simeq \sigma_2|_{\mathcal{A}_{S^c}}$, and disjointness gives exact norm separation $\|(\psi_1 - \psi_2)|_{\mathcal{A}_{S^c}}\| = 2$.
   - For any two inequivalent irreducible representations $\sigma_1 \not\simeq \sigma_2$ on $\mathcal{H}_\omega$ localized in the same open cone $\Lambda$, UHF Haar-averaging proves $\sup_{u \in U(\mathcal{A}_{\Lambda \cap B_R(0)^c})} \|\sigma_1(u) - \sigma_2(u)\| \ge 1$ for every $R \ge 0$.
   - Because $\operatorname{Rep}(\mathcal{A}_\Lambda, \mathcal{H}_\omega)$ is second-countable in the point-SOT topology, any point-SOT discrete family of cone-localised sectors is **at most countable** (partial progress on **Milestone 2**).

2. **Theorem 2 (Exact Annulus / Finite-Region Detection Packing & Holevo–Fano Bounds):**
   - Uniform $\delta$-distinguishability on a fixed finite region $F \subset \mathbb{Z}^2$ (e.g. an annulus $B_{\kappa L}(0) \setminus B_L(0)$) implies $p'(\omega) \le (1 + 4(1 - N_F^{-1})/\delta)^{N_F^2 - 1}$ ($N_F = d^{|F|}$), and $(1 + 4(1 - r^{-1})/\delta)^{r^2 - 1}$ when supported on an $r$-dimensional subspace $W \subseteq \mathcal{H}_F$, with zero Haag-duality or area-law assumptions.
   - Exact Holevo–Fano bound: $(1 - \eta)\log K - h_2(\eta) \le S(\bar{\rho}_F) \le \log(\operatorname{rank}\bar{\rho}_F) \le |F|\log d$, giving $K \le \operatorname{rank}(\bar{\rho}_F) \le d^{|F|}$ at $\eta = 0$ and pinpointing sector-independent scale ratio $\kappa$ as the exact threshold for missing step (1) of `PC-90880`.

3. **Theorem 3 (Half-Plane Decay, Automatic Wide-Cone Superselection Criterion, and FDQC Resolution of $E_{\rm unif}(\omega)$ — Partial Progress on Milestone 3):**
   - Every $\psi \in E_{\rm unif}(\omega)$ satisfies exact half-plane super-polynomial decay $\|(\psi - \omega)|_{\mathcal{A}_{H_{e, L}}}\| \le C_N (1 + L)^{-N}$ for all $e \in S^1$, $L \ge 0$, $N > 0$.
   - Every $\psi \in E_{\rm unif}(\omega)$ automatically satisfies the cone superselection criterion $\pi_\psi|_{\mathcal{A}_{\Lambda^c}} \simeq \pi_\omega|_{\mathcal{A}_{\Lambda^c}}$ for **every wide open cone** $\Lambda$ of opening angle $\theta \in (\pi, 2\pi)$.
   - For every pure product state and every FDQC image $\omega = \omega_{\rm prod} \circ \alpha$ (including the 2D cluster state, where strict Haag duality fails [17]), $E_{\rm unif}(\omega)$ has **exactly one GNS equivalence class** ($\pi_\psi \simeq \pi_\omega$).
   - Proves maximal violation ($\sup = 2$) for 1D ray excitations and quantitative divergence of the `#6843` family against $E_{\rm unif}(\omega)$ for every $N > 3$.

4. **Theorem 4 (Refined Jones–Naaijkens Bounds, Exact Burnside Formula, and Sharp $\frac{11}{32}|G|^2$ Gap for Quantum Doubles $D(G)$):**
   - Refines Naaijkens' bound [18, Thm. 3.6] via Jones' subfactor index gap ($d_a^2 \ge 2$ for $d_a > 1$): $p' \le \lfloor(\mathcal{D}^2 + p_{\rm ab})/2\rfloor$ (sharp at Ising MTC: $3 = \lfloor(4+2)/2\rfloor$), and $p' \le \lfloor(\mathcal{D}^2 + 3p_{\rm ab})/4\rfloor$ for integral quantum dimensions.
   - Proves the exact Burnside commuting-triple identity $p'(D(G)) = \sum_{[g]} |\operatorname{Conj}(Z_G(g))| = \frac{1}{|G|}|\{(g,h,k) \in G^3 : [g,h]=[g,k]=[h,k]=e\}|$ and $p_{\rm ab}(D(G)) = |Z(G)|\cdot|G^{\rm ab}|$.
   - Proves the **sharp universal non-abelian gap**: $G$ abelian $\iff p'(D(G)) = |G|^2$, whereas $G$ non-abelian $\implies p'(D(G)) \le \frac{11}{32}|G|^2$, with **exact equality if and only if $[G : Z(G)] = 4$** (attained by $D_4$, $Q_8$, and $D_4 \times A$, $Q_8 \times A$).

5. **Theorem 5 (Pure-Cut Triviality Criterion for 2D Decoupled Chains and 3D Decoupled-Layer Stacks):**
   - Proves the inductive Factorization Lemma for pure tensor-product cuts $\omega = \bigotimes_{j=1}^m \omega|_{S_j}$ and deduces $p'(\omega) = 1$ (and $p'(\omega \circ \alpha) = 1$ for any FDQC $\alpha$) whenever each infinite $S_j$ lies in some cone complement $\Lambda_j^c$.
   - Immediately proves $p'(\omega) = 1$ for **every** 2D product-of-rows state (including `#6843`) and **$p'_{3{\rm D}}(\omega) = 1$** for **every** 3D product-of-layers state (including the 3D stack of toric codes discussed in `PC-90880`).

## Exact Verification

- Script: `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, `sys`, `time`; zero floats, zero `math`; refuses `-O` with exit code `2`).
- Command: `python3 -I -B verify_certificate.py > check_output.txt`
- Verdict: `ALL_CHECKS_PASSED` — **55 exact positive checks + 10/10 negative controls** in `0.0097s`.
- `-O` guard: `python3 -O -I -B verify_certificate.py` exits with code `2`.
