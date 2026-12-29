# PC-90892: Executive Summary of Results

**Problem:** *Does the binary-polyhedral family of two-mode bosonic loss codes exist at photon number $n_d = \lceil(3d^2+1)/4\rceil$ for every distance $d \ge 2$?* (OpenRSI Physics Commons PC-90892; Conjecture 4 of Giannisis Manes, Subramanian, and Jiang, arXiv:2610.00561, cited as [1].)

**Verdict:** **Partial progress.** The package contains structural formal-count theorems for all $d \ge 2$, an exact rank certificate for small $d$, exact certificates for the known $d = 2, 3, 4$ codes, the $d = 4$ time-reversal obstruction, and a reformulation. All of it is machine-checked by `verify_certificate.py`: `22/22` positive certificates, `15/15` negative controls, exact integer/rational/algebraic arithmetic with no floats, and `-O` guard exit code `2`.

**Revision 2 (2026-12-28):** This revision answers the maintainer review on OpenRSI-Foundation/physics-commons#8536; see `REVISIONS.md`.
- Theorem 2 is now stated as a formal equation count, with an exact rank certificate for $2 \le d \le 8$ (Proposition 2.1).
- Known results are credited to [1], Chuang-Leung-Yamamoto, and Gross.
- The statement that exact algebraic existence for $d \ge 5$ is open is corrected: [1], Sec. VII.3, gives a symbolically verified exact $d = 6$ ($n = 28$) code.

## Summary of Theorems

| Theorem | Scope | Result | Status / credit | Certificates |
|---|---|---|---|---|
| **Theorem 1** | All $d \ge 2$ | $m_r = r(r+1)/2 + 1$ ($d=2r+1$), $m_r = \lfloor r^2/4 \rfloor + 1$ ($d=2r$), and the formal KL count $K_d = 2m_r - 2$. | Propositions 2 and 3 of [1]; here only a self-contained character proof. | `P1`-`P4` |
| **Theorem 2** | All $d \ge 2$ | $\Theta$-parity splitting $\mathcal{B}_d = \mathcal{B}_d^+ \oplus i\,\mathcal{B}_d^-$ with **formal counts** $K^\pm_d$ (upper bounds on $\dim \mathcal{B}_d^\pm$): $K_{2r+1}^\pm = m_r - 1$; $K_{4q}^+ = q(q+1)$, $K_{4q}^- = q(q-1)$; $K_{4q+2}^\pm = q^2+q \pm \lfloor(2q+2)/3\rfloor$. For even $d \ge 4$, the real slice carries more formal equations than its dimension. | Counts only; linear independence for all $d$ is not proved. | `P5`-`P8`, `N11`, `N13` |
| **Proposition 2.1** | $2 \le d \le 8$ ($\le 10$ with `--extended`) | Exact rank $\dim \mathcal{B}_d = 2m_r - 2$, so the reduced matrices are linearly independent and $K_d^\pm$ are exact dimensions there. | New in Revision 2. | `P19`, `N14` |
| **Theorem 3** | $d = 2, 3, 4$ | Exact zero-float certificates of all photon-loss KL pairs up to order $d-1$ and failure at order $d$. | The codes are known: CLY ($d=2$); Gross's $n=7$ binary-icosahedral and $n=13$ octahedral codes ($d = 3, 4$), as identified in [1]. Our $d=4$ codeword is exactly [1], Sec. VII.3, with $\cos\phi = -3/(4\sqrt{22})$. | `P9`-`P13`, `P20`, `P22`, `N1`-`N6`, `N12`, `N15` |
| **Theorem 4** | $d = 4$ ($n=13$) | No $\theta_M$-real code at $d = 4$; the solutions are the $\Theta$-conjugate pair $s = (1, \pm \frac{13}{\sqrt{7}} i)$. | Follows directly from [1], Eq. (S279), which is re-derived exactly. The resultant $\operatorname{Res}(q_1, q_3) = -9{,}676{,}466{,}800$ gives an independent re-derivation. | `P14`, `P21`, `N6` |
| **Theorem 5** | All odd $d \ge 3$ | $2I$ formal-count classification mod $10$: balanced counts for $d \equiv 1, 9$ (irrep $2$) and $d \equiv 3, 7$ (irrep $2'$); one excess formal equation for both irreps at $d \equiv 5 \pmod{10}$. | Formal counts only. | `P15`-`P16`, `N10` |
| **Theorem 6** | All $d \ge 2$ | $n_d$ is the minimal matching-parity photon number with $2m(n, C_d)-2 \ge K_d$. | Formal count only. | `P17`, `N7`-`N9` |
| **Theorem 7** | All $d \ge 2$ | Reformulation: a $C_d$-sector code exists iff $0 \in \mu_d(\mathbb{CP}^{m_r-1})$, i.e. the spectraplex slice $\mathcal{S}_d$ has a rank-one point. For odd $d$, $\theta_M$-real codes correspond to the real variety $V_{\mathbb{R}}(\mathcal{B}^+_{2r+1})$. | Restatement of Theorem 1 of [1]; no complete-intersection claim. | `P18` |

## Known constructions and open cases

- **Exact constructions:** $d = 2, 3, 4$ (certified here; all known codes). [1], Sec. VII.3, also gives a symbolically verified exact $d = 6$ ($n = 28$) $2O$ code.
- **Numerical constructions only:** $d = 5$ and $7 \le d \le 10$, reported in [1], Table S1.
- **Open:** exact algebraic existence at $d = 5$ and $d \ge 7$ is not established here, and Conjecture 4 is open in general.

## Exact Certified Witnesses (all known codes)

- **$d = 2$ ($n_2 = 4$, $2O, \rho_3$):** $f_0 = x^4 + y^4$, $f_1 = x^2 y^2$. This is the Chuang-Leung-Yamamoto code.
- **$d = 3$ ($n_3 = 7$, $2T, \rho_4$):** $f_0 = 7(x^6 y - x^2 y^5) + \sqrt{5}(7x^4 y^3 + y^7)$, $f_1 = -\Theta(f_0)$, with Bargmann norm $107{,}520$. It is $2I$-invariant with irrep $2'$, consistent with Gross's $n=7$ binary-icosahedral code.
- **$d = 4$ ($n_4 = 13$, $2O, \rho_5$):** $f_0 = \sqrt{7}(x^{13} - 26 x^9 y^4 - 39 x^5 y^8) + 13 i(7 x^9 y^4 - 6 x^5 y^8 - x y^{12})$, $f_1 = L(f_0)$, with Bargmann norm $318{,}823{,}464{,}960$. This equals Gross's $n=13$ code with the phase of [1], Sec. VII.3.
