# PC-90892: RMPR4-Alpha Research and Hostile Self-Audit Log

- **Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- **Workspace:** `/workspace/yang-mills/rmpr4/pc90892/`.
- **Target:** Physics Commons PC-90892 (Conjecture 4 of Giannisis Manes, Subramanian, and Jiang, arXiv:2610.00561).

## 1. Primary Source Verification

All primary sources cited in `issue_draft.md` were directly opened and verified via `WebFetch` / `httpFetch`:
- `arXiv:2610.00561` (Giannisis Manes, Subramanian, Jiang, 30 Sep 2026) -- abstract, HTML body, Theorem 1, Theorem 2, Theorem 3, and Conjecture 4 verified.
- `arXiv:2603.10981` (Bond, Minar, Ozols, Safavi-Naini, Visnevskyi, 11 Mar 2026) -- abstract verified.
- `Quantum 8, 1321 (2024)` (Aydin, Alekseyev, Barg, arXiv:2310.05358) -- journal page verified.
- `Phys. Rev. Lett. 127, 010504 (2021)` / `arXiv:2005.10910` (Gross, 2020/2021) -- abstract verified.
- `Phys. Rev. A 90, 062317 (2014)` / `arXiv:1302.3247` (Ouyang, 2014) -- abstract verified.

## 2. Research Trajectory and Key Discoveries

1. **Character-theoretic audit (Theorem 1 & Theorem 6):** Verified the exact multiplicities $m_r$ and formal KL constraint counts $K_d = 2m_r - 2$ for all $d \ge 2$, and proved that $n_d = \lceil(3d^2+1)/4\rceil$ is the exact minimal matching-parity photon number satisfying $2m(n, C_d) - 2 \ge K_d$ (every smaller matching-parity $n < n_d$ is strictly overdetermined).
2. **Discovery of Universal $\Theta$-Parity Splitting (Theorem 2):** Observed that the $\mathrm{SU}(2)$-commuting time-reversal anti-unitary $\Theta$ satisfies $\Theta^2 = (-1)^{n_d} = \nu_2(C_d)$ across all three branches ($\rho_3$ at even $n_d$; $\rho_4, \rho_5$ at odd $n_d$), inducing a canonical real structure $\theta_M$ on $M_{C_d}$ for every $d \ge 2$. Proved the exact splitting $\mathcal{B}_d = \mathcal{B}_d^+ \oplus i\,\mathcal{B}_d^-$ into real symmetric and purely imaginary skew-symmetric constraint matrices, uncovering a sharp odd/even dichotomy: every odd $d = 2r+1$ has an exact square real projective complete intersection $K^+ = K^- = m_r - 1$ on $\mathbb{RP}^{m_r-1}$, whereas every even $d \ge 4$ has a strictly overdetermined real slice ($K^+ > m_r - 1$).
3. **Exact Bargmann-Fock algebraic witnesses and time-reversal obstruction (Theorems 3 & 4):** Derived explicit low-degree polynomials for $d = 2$ (over $\mathbb{Z}$), $d = 3$ ($\Theta$-real over $\mathbb{Q}(\sqrt{5})$), and $d = 4$ (strictly complex over $\mathbb{Q}(i, \sqrt{7})$ with exact nonzero resultant $\operatorname{Res}(q_1, q_3) = -9{,}676{,}466{,}800 \ne 0$ proving non-existence of any $\Theta$-real $d=4$ code).
4. **Discovery of modulo-10 $2I$-enhancement classification (Theorem 5):** Evaluated exact $\mathbb{Q}(\sqrt{5})$ Chebyshev characters of $2I \supset 2T$ at $n_d = 3r(r+1)+1$, proving exact formal balance $K_{2I} = 2m_{2I} - 2$ for $4/5$ of all odd distances ($d \equiv 1, 9 \pmod{10}$ via irrep $2$; $d \equiv 3, 7 \pmod{10}$ via irrep $2'$) and an exact $+1$ overdetermination obstruction for both $2$ and $2'$ at every $d \equiv 5 \pmod{10}$.

## 3. Hostile Self-Audit and Corrections Caught

- **Audit catch 1 (Sign of $\Theta$ on spin-$1/2$ partner at $d=3$):** Initial draft of `verify_certificate.py` set $f_1 = +\Theta(f_0)$ instead of $-\Theta(f_0)$; `P10` immediately caught the $2T$-equivariance sign error and was corrected.
- **Audit catch 2 (Anti-linearity vs. $\mathbb{C}$-linearity of spin-$1/2$ partner at $d=4$):** For the strictly complex $d = 4$ code $f_0 = \sqrt{7} u_0 + 13 i u_1$, applying anti-unitary $\Theta$ conjugated $13 i \mapsto -13 i$, producing the partner of $\theta_M(f_0)$ instead of $f_0$. `P12` caught this immediately; replacing $\Theta$ by the $\mathbb{C}$-linear spin-flip map $L$ passed both $2O$-equivariance (`P12`) and all 30 exact photon-loss KL pairs (`P13`).
- **Audit catch 3 (No overclaiming on $2I$ at $d \ge 9$ or on Conjecture 4):** Exploratory numerical tests for $2I$ at $d = 9, 11$ were not algebraically certified and showed numerical rank issues in the exploratory script; accordingly, Theorem 5 is stated strictly as an **exact character-theoretic classification** (formal balance vs. overdetermination), with zero uncertified existence claims for $d \ge 5$.
- **Final verifier audit:** `python3 -I -B verify_certificate.py` passed `18/18` positive certificates and `12/12` negative controls in `18470.581 ms` with zero floating-point arithmetic; `python3 -I -B -O verify_certificate.py` exited with code `2` as required.


## 4. Revision 2 (2026-12-28): response to the maintainer review on OpenRSI-Foundation/physics-commons#8536

- **Runtime:** `rmpr4-alpha` `4.0.0-alpha.5` (manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`), used as a hostile verification pass on the existing package. Working folder: `/workspace/yang-mills/rmpr4/revisions/pc-90892/`.
- **Sources re-opened:** the full arXiv:2610.00561v1 HTML. Checked in it: Propositions 2 and 3 (Supplementary Sec. VI.3-VI.4), Table S1 and Sec. VII.1-VII.2, Sec. VII.3 (the $n = 13$ and $n = 28$ exact constructions, Eqs. (S273)-(S279)), and the novelty paragraph naming the CLY code ($n=4$) and the Gross codes ($n = 7, 13$). In the supplement's bibliography, [5] is Chuang-Leung-Yamamoto (PRA 56, 1114, 1997) and [14] is Gross (PRL 127, 010504, 2021).
- **Point 1 (linear independence):** The general proof is not available, so Theorem 2 is restated as a formal equation count, and the dependent wording in Theorems 2, 5, 6 and 7 is adjusted ("complete intersection", "overdetermined", "basis"). New exact rank certificate (P19): for $2 \le d \le 8$, the reduced constraint span has dimension exactly $2m_r - 2$. It is computed from all photon-loss pairs on exact equivariant bases of $M_{C_d} \otimes C_d$. An exploratory run of the same routine, and `--extended`, also give equality at $d = 9, 10$ (ranks 20 and 12). New negative controls:
  - N13: the count is only an upper bound in general (count 6, rank 4 at $n = 7$ with $k \le 4$).
  - N14: dropping the top loss order lowers the rank.
- **Point 2 (credit):**
  - Theorem 1 is credited to Propositions 2 and 3 of [1].
  - The $d = 2$ code is credited as the CLY code.
  - The $d = 3, 4$ codes are credited as Gross's codes, as identified in [1].
  - The $d = 4$ codeword equals [1]'s Sec. VII.3 solution exactly (P20).
  - Theorem 4 is re-derived from [1]'s Eq. (S279). The verifier reproduces the matrix elements $330/7$, $104/7$ and $20\sqrt{4290}/7$ (P21).
  - New check: the $d = 3$ code is $2I$-invariant with irrep $2'$ (P22).
- **Point 3 ($d \ge 5$ statement):** The statement is corrected in proof.md, RESULTS.md and the issue body. [1] Sec. VII.3 gives a symbolically verified exact $d = 6$ ($n = 28$) code. $d = 5$ and $7 \le d \le 10$ are numerical constructions in [1].
- **Self-found corrections:**
  - Theorem 7(1) previously claimed equivalence with Conjecture 4 itself. Conjecture 4 does not fix the irrep, so the statement now gives equivalence in the $C_d$ sector, which is sufficient for Conjecture 4.
  - "Strictly sufficient" in Theorem 7(2) is softened to "sufficient".
  - The verifier imported `math` and `time` and printed a floating-point timing. Both imports are removed, `comb`/`factorial` are now local integer functions, and no timing is printed.
- **Verifier:** `GOMAXPROCS=1 python3 verify_certificate.py` exits 0 with 22/22 positive and 15/15 negative. A rerun is byte-identical to `check_output.txt`, and `python3 -O` exits 2.
