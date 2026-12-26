# RMPR 4.0.0-alpha.5 Research Log — PC-90885

## Startup Receipt
- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project directory:** `/workspace/yang-mills/rmpr4/pc90885/`
- **Source policy:** `literature_enabled` (all cited primary sources opened directly and verified).

## Primary Sources Opened and Verified
1. Cancès, Duez, van Gog, Lauritsen, Lewin, Oldenburg, Toulouse (2026), `arXiv:2611.21431v1` (confirmed full 7-author list and open-problem status).
2. Fournais, Hoffmann-Ostenhof, Hoffmann-Ostenhof, Østergaard Sørensen (2008), `arXiv:math-ph/0608022` / Math. Z. 259, 123–130 (verified Section 2 proof of Theorem 1.2 and Remark 1.3(i)).
3. Fournais, Hoffmann-Ostenhof, Hoffmann-Ostenhof, Østergaard Sørensen (2004), `arXiv:math-ph/0211075` / Ark. Mat. 42, 87–106 (verified Theorem 1.1 and Remark 1.2 real-analyticity of $\rho_\Psi$ on $\mathbb{R}^3 \setminus \{\mathbf{R}_A\}$).
4. Fournais, Hoffmann-Ostenhof, Hoffmann-Ostenhof, Østergaard Sørensen (2006), `arXiv:math-ph/0603019` (non-isotropic cusp conditions at nuclei).
5. Garrigue (2018) `arXiv:1804.07564` and (2020) Doc. Math. 25, 869–898 (`doi:10.4171/DM/765`).
6. Aizenman & Simon (1982) `doi:10.1002/cpa.3160350206`, Kato (1957) `doi:10.1002/cpa.3160100201`, Hoffmann-Ostenhof & Hoffmann-Ostenhof (1977) `doi:10.1103/PhysRevA.16.1782`, Reed & Simon Vol. IV, Zhislin (1960).

## Key Pivots, Refuted Dead Ends, and Hostile Audit Catches
1. **Refuted dead end — localized vector field at a single heteronuclear nucleus:** Applying $D_\eta = \sum_j \eta(\mathbf{r}_j)\partial_{j,k}$ with a compactly supported cutoff $\eta$ around a single nucleus $\mathbf{R}_A$ breaks translation invariance of $V_{\mathrm{ee}} = \sum_{i<j} |\mathbf{r}_i - \mathbf{r}_j|^{-1}$ because $\eta(\mathbf{r}_i) \neq \eta(\mathbf{r}_j)$. Abandoned localized cutoff; instead proved the exact global molecular nuclear-density lower bound $\sum_{A=1}^M Z_A \rho_\Psi(\mathbf{R}_A) \ge \frac{P^4}{3\pi N}$ (Theorem 2) and eliminated all regularization hand-waving via Newton's shell theorem on finite translations $\tau_{h\omega}$.
2. **Hostile audit catch — atomic units vs. Fournais et al.:** Fournais et al. (2008) use $-\Delta$ (giving $\frac{2 P^4}{3\pi Z N}$), whereas PC-90885 specifies atomic units $-\frac{1}{2}\Delta$ (giving $\frac{P^4}{3\pi N}$ for $\sum Z_A \rho_\Psi(\mathbf{R}_A)$). Audited and locked in `P02`–`P06` and `N02`.
3. **Hostile audit catch — non-separating 2D real-analytic varieties:** Refrained from overclaiming that global non-separation of $\mathbb{R}^3 \setminus \mathcal{Z}_\Psi$ automatically rules out every 2D real-analytic piece of $\mathcal{Z}_\Psi$. Instead proved the exact sharp statements: (i) $\mathbb{R}^3 \setminus \mathcal{Z}_\Psi$ is connected (ruling out every hyperplane, sphere, closed surface, cylinder, and boundary $\partial U$), and (ii) no non-empty relatively open patch of any connected-complement separating real-analytic 2-manifold can lie in $\mathcal{Z}_\Psi$ (Theorem 3(4)), with an explicit non-separation guard in `N08`.
4. **Hostile audit catch — Slater-determinant total momentum cross-term:** In the Ne-like $1s^2 2s^2 2p^6$ benchmark, $P^2 = \|\sum_j \nabla_j \Psi\|^2$ is strictly smaller than $\sum_a \|\nabla \varphi_a\|^2$ due to the exact hypervirial exchange term $\langle 1s|\partial_x|2p_x\rangle^2 = 512 Z^2 / 6561$, whereas $\langle 2s|\partial_x|2p_x\rangle = 0$ by degeneracy $E_{2s} = E_{2p}$. Certified exactly in `P06` and `N11`.
5. **Hostile audit catch — Hoffmann-Ostenhof inequality direction:** The Hoffmann-Ostenhof (1977) inequality $(-\frac{1}{2}\Delta + V_{\mathrm{nuc}} + I_0)\sqrt{\rho_\Psi} \le 0$ makes $\sqrt{\rho_\Psi}$ a *subsolution* (yielding upper bounds, not Harnack lower bounds). Isolating the exact Pauli kinetic potential $v_P(\mathbf{r}) = \frac{1}{2}\|\nabla_{\mathbf{r}}\Phi\|_{\hat{\mathbf{r}}}^2$ and its exact $c/r^2$ and $c/r_\perp^2$ blow-up at off-nuclear zeros yielded Theorems 5 and 6.
6. **Honest status classification:** Full conjecture remains open for $N \ge 3$ in Regimes I and II; classified honestly as **Partial progress**.
