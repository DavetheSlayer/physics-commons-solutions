# PC-90892: Executive Summary of Results

**Problem:** *Does the binary-polyhedral family of two-mode bosonic loss codes exist at photon number $n_d = \lceil(3d^2+1)/4\rceil$ for every distance $d \ge 2$?* (OpenRSI Physics Commons PC-90892; Conjecture 4 of Giannisis Manes, Subramanian, and Jiang, arXiv:2610.00561.)

**Verdict:** **Partial progress** -- **6 unconditional theorems** + **1 Exact Conditional Reduction Theorem**, machine-verified by `verify_certificate.py` (`18/18` positive certificates, `12/12` adversarial negative controls, zero floating-point arithmetic, `-O` guard exit code `2`).

## Summary of Theorems

| Theorem | Scope | Exact Result | Certificates |
|---|---|---|---|
| **Theorem 1** | All $d \ge 2$ | Exact character-theoretic proof of $m_r = r(r+1)/2 + 1$ ($d=2r+1$), $m_r = \lfloor r^2/4 \rfloor + 1$ ($d=2r$), and formal KL balance $K_d = 2m_r - 2$. | `P1`-`P4` |
| **Theorem 2** | All $d \ge 2$ | **Universal $\Theta$-Parity Splitting Theorem:** $\Theta_{\mathcal{H}}^2 \nu_2(C_d) = +1$ induces a canonical real structure $\theta_M$ on $M_{C_d}$ splitting $\mathcal{B}_d = \mathcal{B}_d^+ \oplus i\,\mathcal{B}_d^-$ with exact dimensions: $K_{2r+1}^+ = K_{2r+1}^- = m_r - 1$ (odd $d$: exact square real complete intersection on $\mathbb{RP}^{m_r-1}$); $K_{4q}^+ = q(q+1) = (m_{2q}-1)+q$ and $K_{4q+2}^+ = q^2+q+\lfloor(2q+2)/3\rfloor > m_{2q+1}-1$ (even $d \ge 4$: $\theta_M$-real slice strictly overdetermined). | `P5`-`P8`, `N11` |
| **Theorem 3** | $d = 2, 3, 4$ | **Exact algebraic Bargmann-Fock polynomial constructions** with full photon-loss KL certification: $d=2$ ($n=4$, over $\mathbb{Z}$, $5$ pairs), $d=3$ ($n=7$, $\Theta$-real over $\mathbb{Q}(\sqrt{5})$, $14$ pairs), $d=4$ ($n=13$, complex over $\mathbb{Q}(i,\sqrt{7})$, $30$ pairs), plus exact distance saturation at $k = d$. | `P9`-`P13`, `N1`-`N6`, `N12` |
| **Theorem 4** | $d = 4$ ($n=13$) | **Unconditional time-reversal obstruction:** exact reduced integer forms $q_1, q_3$ on $\mathbb{RP}^1$ have nonzero resultant $\operatorname{Res}(q_1, q_3) = -9{,}676{,}466{,}800 \ne 0$, proving no $\theta_M$-real $2O$-code exists at $d=4$; exact unique $\Theta$-conjugate solution pair $s = (1, \pm \frac{13}{\sqrt{7}} i)$. | `P14`, `N6` |
| **Theorem 5** | All odd $d \ge 3$ | **Exact $2I$-enhancement classification mod $10$:** $2I \supset 2T$ attains exact balance $K_{2I} = 2m_{2I}-2$ for $d \equiv 1, 9 \pmod{10}$ (irrep $2$) and $d \equiv 3, 7 \pmod{10}$ (irrep $2'$), while **both** $2$ and $2'$ are strictly overdetermined by $+1$ equation at every $d \equiv 5 \pmod{10}$ ($d = 5, 15, 25, \dots$). | `P15`-`P16`, `N10` |
| **Theorem 6** | All $d \ge 2$ | **Exact sub-threshold minimality:** $n_d = \lceil(3d^2+1)/4\rceil$ is the exact minimal matching-parity photon number satisfying $2m(n, C_d)-2 \ge K_d$; every smaller matching-parity $n < n_d$ is strictly overdetermined. | `P17`, `N7`-`N9` |
| **Theorem 7** | All $d \ge 2$ | **Exact Conditional Reduction Theorem:** equivalence to $0 \in \mu_d(\mathbb{CP}^{m_r-1})$ (rank-one feasibility of the spectraplex slice $\mathcal{S}_d$), and exact odd-$d$ reduction to non-emptiness of the real projective complete intersection $V_{\mathbb{R}}(\mathcal{B}_{2r+1}^+) \subset \mathbb{RP}^{m_r-1}$. | `P18` |

## Exact Certified Witnesses

- **$d = 2$ ($n_2 = 4$, $2O, \rho_3$):** $f_0 = x^4 + y^4$, $f_1 = x^2 y^2$.
- **$d = 3$ ($n_3 = 7$, $2T, \rho_4$):** $f_0 = 7(x^6 y - x^2 y^5) + \sqrt{5}(7x^4 y^3 + y^7)$, $f_1 = -\Theta(f_0)$ (Bargmann norm $107{,}520$).
- **$d = 4$ ($n_4 = 13$, $2O, \rho_5$):** $f_0 = \sqrt{7}(x^{13} - 26 x^9 y^4 - 39 x^5 y^8) + 13 i(7 x^9 y^4 - 6 x^5 y^8 - x y^{12})$, $f_1 = L(f_0)$ (Bargmann norm $318{,}823{,}464{,}960$; resultant $\operatorname{Res}(q_1, q_3) = -9{,}676{,}466{,}800 \ne 0$).
