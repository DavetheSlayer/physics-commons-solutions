# PC-90899 Results Summary

**Problem:** PC-90899 (Quantum LMN Conjecture for $\mathsf{QAC}^0$, [OpenRSI-Foundation/physics-commons#7735](https://github.com/OpenRSI-Foundation/physics-commons/issues/7735))
**Result type:** Partial progress (5 unconditional theorems + Exact Conditional Reduction Theorem)
**Verification:** `verify_certificate.py` passes `18/18` positive certificates and `12/12` adversarial negative controls (`30/30` total) in `838.903 ms` with exact rational/integer arithmetic (zero floating-point arithmetic in any check; `-O` guard exits with code `2`).

## Summary of Certified Theorems

| Theorem | Main Unconditional / Conditional Result | Key Exact Formula / Bound | Certs |
| :--- | :--- | :--- | :--- |
| **Theorem 1** | Exact Pauli-Fourier spectrum, degree distribution, influence & single-layer degree jump of $\mathrm{CZ}_k$ | $\mathbf{W}^{=m}[\mathrm{CZ}_k P \mathrm{CZ}_k] = 2^{t+3-2k}\binom{k-t}{m-t} + (1-2^{3-k})\delta_{m,|P|}$ ($t\ge 1$); $\mathbf{I}[\mathrm{CZ}_k P \mathrm{CZ}_k] = |P| + 2^{2-k}(k-t-2z)$; $\|\mathrm{CZ}_k P \mathrm{CZ}_k - P\|_{2,\mathrm{norm}}^2 = 2^{3-k}$; $\Delta\deg \le w(k_{\max}-1)$ | POS-01..04, NEG-01..02 |
| **Theorem 2** | Exact Choi-Heisenberg identity & **full resolution of quantum LMN at depth $d=1$ for arbitrary ancillas $a \ge 0$** | $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] = \frac{1}{4}\sum_{Q\in\{X,Y,Z\}} \mathbf{W}^{>k-1}[\mathcal{E}^\dagger(Q)]$; for all depth-$1$ $\mathsf{QAC}^0$ ($\forall a \ge 0$), $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le 2^{2-k}$ (exact closed forms in Subcases 1a & 1b) | POS-05..07, NEG-03..04 |
| **Theorem 3** | Exact ancilla-projection norm amplification & **explicit-constant bounded-ancilla quantum LMN bound** at all $d \ge 1$ | $\|\langle 0^a|M|0^a\rangle\|_{2,\mathrm{norm}}^2 \le 2^a\|M\|_{2,\mathrm{norm}}^2$ (sharp); $\mathbf{W}^{>k}[\Phi_{\mathcal{E}}] \le 6 G^2 \cdot 2^{a - \lfloor (k-1)^{1/d}\rfloor}$ for all $k \ge 2$ | POS-08..10, NEG-05..06 |
| **Theorem 4** | Exact Parity & GHZ/Cat-state obstructions + Pauli Markov & noise-stability tail bounds | $\mathbf{W}^{>n}[\Phi_{\mathcal{E}}] \ge \varepsilon^2/4$; $2^n\mathbf{W}^{=n}[|\mathrm{GHZ}_n\rangle\langle\mathrm{GHZ}_n|] = \frac{1}{2} + \frac{\mathbf{1}_{n\text{ even}}}{2^n}$; $2^n\mathbf{W}^{=n}[\rho] \ge (2F-1)^2/2$ ($F \ge 1/2$); $\mathbf{W}^{>k}[M] \le \mathbf{I}[M]/(k+1)$ | POS-11..13, NEG-07..10 |
| **Theorem 5** | Exact depth-$2$ clean-ancilla spectrum of $\mathrm{AND}_a \circ \mathrm{OR}_r$ & **exponential failure of full-space $L^2$ truncation** | $\mathbf{I}[f_{a,r}] = a r \cdot 2^{-(r-1)}(1-2^{-r})^{a-1}$; amplification ratio $R(a,r) = 2^{a+1}(1-2^{-r})^a > 2^{a-1}$ at $a = 2^r$, yet actual $\mathbf{W}^{>32}[\Phi_{\mathcal{E}_{16,4}}] < 10^{-3}$ | POS-14..16, NEG-11 |
| **Theorem 6** | **Exact Conditional Reduction Theorem** isolating the minimal ancilla-independent lemma $\mathsf{AP}(d, c)$ | Quantum LMN at $(d, c)$ $\iff$ existence of degree-$\le c_1 w^d$ operator $M_Q^{(w)}$ with $\|\mathcal{E}^\dagger(Q) - M_Q^{(w)}\|_{2,\mathrm{norm}}^2 \le K_0(G+1)^{\alpha_0} 2^{-\beta_0 w}$ (sharp factor-$4$ converse) | POS-17..18, NEG-12 |
