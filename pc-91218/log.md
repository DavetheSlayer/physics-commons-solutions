# Research and Verification Log for PC-91218

## Chronological Summary of Work

1. **Problem Ingestion and Literature Audit:**
   - Read the problem specification for Physics Commons PC-91218 (four mutually unbiased qutrit bases under general noise, $H_4^g(3) \stackrel{?}{=} (3+\sqrt{5})/8$).
   - Downloaded and inspected primary references: Designolle (*New J. Phys.* 28, 064509, 2026; arXiv:2509.10381), Designolle & Farkas (arXiv:2609.20728v1, Sep 2026), Designolle et al. (*PRL* 122, 050402, 2019; arXiv:1805.09609v3), Ganz (Dec 2026, abstract on $\chi_3^g(4) = (1+\cos(\pi/9))/3$), and the proposer's exact $\mathbb{Q}(\omega, \sqrt{5})$ MUB verifier (`verify_proposal.py`).

2. **Counterexample Search (No Counterexample Found):**
   - Ran seesaw SDP optimization on 8 random 3-outcome and 5 random 4-outcome qutrit POVM quadruples; every trial converged to $(3+\sqrt{5})/8 \approx 0.65450850$ within $10^{-8}$.
   - Tested nonprojective Hesse and random SIC-POVM mixtures (3 MUB + 1 SIC gave $\eta \approx 0.7036$–$0.7097$; 2 MUB + 2 SIC gave $\eta \approx 0.7504$; 4 SICs gave $\max\|T\|_\infty \ge 3.68 > (3+\sqrt{5})/2$).

3. **Spectral and Universal SOS Exploration:**
   - A 7-operator $d=3$ Cayley–Hamilton spectral polynomial improved Designolle's $\frac{5+\sqrt{7}}{12} \approx 0.637146$ to $\eta \approx 0.639928$.
   - Built an $S_4/S_3$ block-diagonalized universal SOS hierarchy with marginal slack $H(Q) = v(Q)^\dagger G_3 v(Q) \succeq 0$.
   - Observed progression across word bases:
     - $N = 23$ (deg 2): $\eta \approx 0.641360$.
     - $N = 53$ (deg 3, pure word-by-word, zero $d=3$ identities): $\eta = (1+\cos(\pi/9))/3 \approx 0.646564207$.
     - $N = 65$ (multilinear deg $\le 4$, $d=3$): $\eta \approx 0.64696717$ (first break of dimension-free barrier).
     - $N = 77$ ($N=53$ + 24 multilinear deg-4 words, $d=3$): $\eta \approx 0.64836561$ (verified to fail on $d=6$ rank-2 PVMs, confirming genuine $d=3$ mechanism).
     - $N = 125$: $\eta \approx 0.65045079$; full deg 4 ($N = 161$): $\eta \approx 0.65314236$ (92.1% gap closure); partial deg 5 ($N = 209$): $\eta \approx 0.65377852$ (95.8% gap closure).

4. **Exact Algebraic Mechanism and Rational Certification:**
   - Constructed exact integer $S_4$ and $S_3$ irreducible representation bases $U_{\rho,a}$ and integer SPD intertwiner Gram matrices $K_\rho$ (zero square roots).
   - **Track 1 ($N = 53$, dimension-free):** Solved strictly interior SDP at $\eta = \frac{161641}{250000} = 0.646564$ and applied exact rational Euclidean orthogonal projection onto the 40 independent word equations; all 8 irrep blocks passed exact rational $LDL^T$ SPD and all $157 + 257 = 414$ word equations vanished identically over $\mathbb{Q}$.
   - **Track 2 ($N = 77$, $d = 3$ barrier-breaking):** Formulated 100 explicit $d=3$ zero-identities from polarized $3 \times 3$ Cayley–Hamilton $\mathrm{CH}(Q_0, Q_1, Q_2)$, $\mathrm{CH}(Q_0, Q_1, Q_2 Q_3)$ and the $4 \times 4$ Gram determinant $\det(G_{0123}) = 0$. Caught and fixed a double-factor-of-3 bug in `expect_reduce` when a trace cycle emptied, then verified all 100 raw identities to $1.94 \times 10^{-16}$ on random $d=3$ rank-1 projections (and identically $0$ over $\mathbb{Q}$ on rational projections).
   - The exact symbolic $N=77$ CH+det4 SDP reached $\eta_{\max} \approx 0.648239$. Solved a strictly interior point at $\eta = \frac{81}{125} = 0.648$ ($t_{\text{margin}} = 4.33 \times 10^{-6}$), rounded free coordinates to denominator $10^6$, and solved the sparse $175 \times 175$ well-conditioned pivot system over $\mathbb{Q}$ via SymPy `DomainMatrix` LU. All 8 irrep blocks passed exact rational $LDL^T$ SPD ($\min\text{pivot} = 3.08 \times 10^{-6}$), and all $733$ norm and $1013$ marginal trace-word monomials vanished identically over $\mathbb{Q}$.
   - Independently audited the reconstructed $N=77$ exact rational matrices on 3 random quadruples of 4-outcome non-projective qutrit POVMs (errors $4.4 \times 10^{-16}$ to $1.3 \times 10^{-15}$, strictly positive parent/slack eigenvalues).

5. **Standalone Verifier Assembly and Verification:**
   - Built `verify_certificate.py` (100% pure Python stdlib `int`/`Fraction`, zero floats, zero third-party deps) embedding both compressed exact certificates.
   - Ran `python3 -I -B verify_certificate.py > check_output.txt`: **20/20 positive certificates PASSED, 12/12 adversarial negative controls PASSED** in 90.37 s.
   - Ran `python3 -I -B -O verify_certificate.py`: exited with status code **2** (fail-closed confirmed).
   - Removed all temporary exploration scripts, `_refs/`, and `__pycache__/` so only the 6 clean UTF-8 deliverables remain.
