# PC-90891 RMPR4-Alpha Research and Hostile Self-Audit Log

## 1. Startup Receipt
- **Runtime:** `rmpr4-alpha` version `4.0.0-alpha.5`
- **Manifest SHA-256:** `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`
- **Project path:** `/workspace/yang-mills/rmpr4/pc90891/`
- **Source policy:** `literature_enabled` (all cited primary sources directly opened and verified via arXiv).

## 2. Primary Sources Verified Directly
1. A. Lucia, D. Perez-Garcia, and A. Perez-Hernandez, *Spectral Gap Bounds for Quantum Markov Semigroups via Correlation Decay*, arXiv:2505.08991v1 (13 May 2025) — verified abstract, Proposition 13, Corollary 43, Corollary 45, and Section 6 open-question locator.
2. A. Lucia, D. Perez-Garcia, and A. Perez-Hernandez, *Thermalization in Kitaev's quantum double models via Tensor Network techniques*, Forum Math. Sigma **11**, e107 (2023), arXiv:2107.01628v3 — verified abstract and metadata.
3. R. Alicki, M. Fannes, and M. Horodecki, *On thermalization in Kitaev's 2D model*, J. Phys. A **42**, 065303 (2009), arXiv:0810.4584v1 — verified 2D paper (caught and rejected initial confusion with 4D paper arXiv:0811.0033v1!).
4. A. Komar, O. Landon-Cardinal, and K. Temme, *Necessity of an energy barrier for self-correction of Abelian quantum doubles*, Phys. Rev. A **93**, 052337 (2016), arXiv:1601.01324 — verified abstract and metadata.
5. S. Stengele et al., *Modified logarithmic Sobolev inequalities for Abelian quantum double models*, arXiv:2605.19640v1 (19 May 2026) — verified abstract and metadata.
6. A. Yu. Kitaev, *Fault-tolerant quantum computation by anyons*, Ann. Phys. **303**, 2-30 (2003), arXiv:quant-ph/9707021v1 — verified abstract and metadata.

## 3. Hostile Self-Audit & Errors Caught During Research
1. **Naive commuting-pair GSD trap caught immediately:** The naive formula $|\{(a,b) \in G^2 : ab=ba\}|/|G|$ gives $3$ for $S_3$, NOT $8 = |\mathrm{Irr}(\mathcal{D}(S_3))|$. Re-deriving via Burnside's lemma on simultaneous conjugation of commuting pairs yielded the exact commuting-triple formula $\mathrm{GSD}(G) = |\{(a,b,c)\in G^3 : [a,b]=[a,c]=[b,c]=e\}|/|G| = \sum_C k(C_G(g_C))$, verified to give $8$ ($S_3$), $22$ ($D_4$), $14$ ($A_4$) and corroborated by brute-force enumeration over all $6^4 = 1296$ states of the $1 \times 2$ torus (P02, P04, N02).
2. **Non-Abelian $\Delta E = 1$ single-defect sector discovery:** While checking the torus Wilson-loop upper bound, we discovered that unlike Abelian quantum doubles (where $\Delta(H_N) = 2$ and single defects are forbidden), every non-Abelian $G$ has strictly positive single-plaquette ($d_{\mathrm{1p}}(G) > 0$) and single-star ($d_{\mathrm{1s}}(G) > 0$) multiplicities on the torus at $\Delta E = 1$. This initially degraded a bare Wilson-loop bound to $O(e^{-\beta})$.
3. **Upgrade from $O(e^{-\beta})$ to exact $O(e^{-2\beta})$ Arrhenius upper bound:** Projecting onto the flat-plaquette subspace $Q = P_{\mathrm{mag}} W_\chi(\gamma)$ completely eliminates the 1-plaquette-defect sector: on every edge $x$ ($N \ge 2$), the exterior-only operator $O_x$ satisfies the pointwise operator inequality $|Q - \mathbb{1}_x \otimes O_x|^2 \le \|\chi\|_\infty^2 (\mathbb{1}-B_{p_+})(\mathbb{1}-B_{p_-}) P_{\mathrm{out},x}$, and single-edge jumps have zero matrix element between 0-defect and 1-defect sectors. This upgraded Theorem 3 to an unconditional $O(e^{-2\beta})$ upper bound for both $\mathbf{H}_{\Lambda_N,\beta}$ and $\mathcal{L}_{N,\beta}$, forcing $C_G \ge 2$ (P07-P10, N06-N08).
4. **Denominator algebra and P16 threshold audit:** During exact rational verification of the $1 \times 1$ $S_3$ 3-cycle operator $O = \frac{1}{2}(|c_1\rangle-|c_2\rangle)(\langle c_1|-\langle c_2|)$, exact polynomial verification caught a hand-computed $q^2$ coefficient ($26 \to 30$) and $q^3$ coefficient ($39/2 \to 45/2$), both fixed and certified identically in P15. In P16, the exact lower bound $E_{45}(1,6) > 3{,}954{,}561{,}777{,}664$ fell just under a rough $4 \times 10^{12}$ estimate and was tightened to the exact integer enclosure $> 3.9 \times 10^{12}$.
5. **Scope discipline:** We do not claim a proof of the open uniform-in-$N$ lower bound $\operatorname{gap}(\mathbf{H}_{\Lambda_N,\beta}) \ge c_G e^{-C_G \beta}$ or the $\Omega(e^{-C_G \beta^2})$ milestone; Theorem 7 isolates the exact missing spatial-mixing and block-gap hypotheses cleanly.

## 4. Final Cleanliness & Verification Audit
- All 6 deliverables reside in `/workspace/yang-mills/rmpr4/pc90891/` with no scratch files and no `__pycache__`.
- `python3 -I -B verify_certificate.py`: `18/18` positive certificates passed, `12/12` negative controls rejected, exit code `0`.
- `python3 -I -B -O verify_certificate.py`: exit code `2`.
