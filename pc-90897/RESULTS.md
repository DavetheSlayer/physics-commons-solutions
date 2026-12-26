# PC-90897 Executive Summary of Certified Results

**Problem:** [PC-90897](https://github.com/OpenRSI-Foundation/physics-commons/issues/7785) — *How much does the ring exchange of La$_2$CuO$_4$ reduce the spin-wave velocity and the spin stiffness of the square-lattice antiferromagnet?*

**Claim type:** Rigorous **Partial progress** (5 unconditional mathematical-physics theorems + 1 Exact Conditional Reduction Theorem, independently certified by `verify_certificate.py` with `18/18` positive certificates and `12/12` adversarial negative controls in `104.769 ms`, zero floats in any pass/fail check).

## Exact Certified Values and Bounds Across Benchmark Sets

| Quantity | NN | Set A | Set B | Set C | Source |
|---|---:|---:|---:|---:|---|
| $b_0 = J - \frac{1}{2}J_c$ | $1$ | $89/100$ | $79/100$ | $159/200$ | Thm 1, `P04` |
| $D = J - 2J' - 4J''$ ($J_c$-independent) | $1$ | $467/500$ | $437/500$ | $16/25$ | Thm 1, `P04` |
| Classical $\rho_{s,\mathrm{cl}} = D/4$ | $1/4$ ($0.25$) | $467/2000$ ($0.2335$) | $437/2000$ ($0.2185$) | $4/25$ ($0.16$) | Thm 1, `P04` |
| Classical / LSWT $c_{\mathrm{LSWT}}^2 = 2 b_0 D$ | $2$ | $41563/25000$ | $34523/25000$ | $636/625$ | Thm 1–2, `P04` |
| LSWT ZB ratio $\omega_{(0,\pi)}/\omega_{(\pi/2,\pi/2)}$ | $1$ | $163/152$ ($1.0724$) | $479/416$ ($1.1514$) | $320/287$ ($1.1150$) | Thm 2, `P05` |
| Global BZ stability coeff $\min(D, b_0)$ | $1$ | $89/100$ | $79/100$ | $16/25$ | Thm 2, `P06` |
| QMC-rescaled $\rho_{s,\mathrm{lin}} = \rho_{s,\mathrm{NN}} D$ | $113/625$ ($0.1808$) | $52771/312500$ ($0.1689$) | $49381/312500$ ($0.1580$) | $1808/15625$ ($0.1157$) | Thm 2, `P07` |
| QMC-rescaled $c_{\mathrm{lin}}$ ($10^{-11}$ enclosure) | $1.6585$ | $1.5121116067$ | $1.3781131433$ | $1.1830117615$ | Thm 2, `P07` |
| Anderson plaquette GS sector ($J_c \lessgtr \frac{2}{5}J$) | Singlet $(0,(1,1))$ | Singlet $(0,(1,1))$ | **Triplet $(1,(1,1))$** | **Triplet $(1,(1,1))$** | Thm 3, `P08` |
| Optimized Anderson LB on $e_0$ ($\alpha^* = 2J''/J$) | $-1$ | $-3241/4000$ ($-0.81025$) | $-547/800$ ($-0.68375$) | $-1039/1600$ ($-0.649375$) | Thm 3, `P10` |
| Product Néel UB on $e_0$ | $-1/2$ ($-0.500$) | $-1901/4000$ ($-0.47525$) | $-1811/4000$ ($-0.45275$) | $-647/1600$ ($-0.404375$) | Thm 3, `P11` |
| Tiled $2\times 2$ singlet UB on $e_0$ | $-1/2$ ($-0.500$) | $-6823/16000$ ($-0.42644$) | $-5753/16000$ ($-0.35956$) | $-2259/6400$ ($-0.35297$) | Thm 3, `P11` |
| Unconditional diamagnetic UB on $\rho_s$ | $\le 1/2$ ($0.500$) | $\le 577/1000$ ($0.577$) | $\le 647/1000$ ($0.647$) | $\le 273/400$ ($0.6825$) | Thm 4, `P15` |
| Non-stoquastic 3-cycle $M_{ab}M_{bc}M_{ca}$ | $0$ (stoquastic) | $> 0$ (obstructed) | $> 0$ (obstructed) | $> 0$ (obstructed) | Thm 5, `P17` |

## Key Structural Insights Proved

1. **Exact classical decoupling:** $\mathcal{R}_\square(\theta) \equiv S^4$ under any uniform planar spin twist, so pure ring exchange $J_c$ leaves $\rho_{s,\mathrm{cl}} = \frac{1}{4}D$ invariant and reduces $c_{\mathrm{cl}}$ purely through $\chi_{\perp,\mathrm{cl}}^{-1} = 8(J - \frac{1}{2}J_c)$.
2. **Exact quantum stiffness-reduction operator:** On $\mathcal{H}_\square$, $\mathcal{R}_\square''(0)$ has exact minimal polynomial $x(x^2 - 1/16)(x^2 - 1/8) = 0$, spectrum $\{\pm \frac{1}{2\sqrt{2}}, \pm \frac{1}{4}, 0\}$ with multiplicities $(1, 2, 10, 2, 1)$, vanishes in the quantum Néel state ($\langle \mathcal{R}_\square''(0)\rangle_{\text{Néel}} = 0$), and is **strictly negative** ($-1/4$) in the plaquette Néel singlet $|0,(1,1)\rangle$.
3. **Exact Anderson singlet–triplet crossing at $J_c = \frac{2}{5}J$:** Separates Set A ($J_c = 0.22 J$, singlet plaquette ground state) from Sets B ($0.42 J$) and C ($0.41 J$, triplet plaquette ground states).
4. **Exact necessary-and-sufficient global BZ stability:** For all $J'' \ge 0$, $\omega_{\mathbf{k}}^2 > 0$ on $[-\pi,\pi]^2 \setminus \{(0,0),(\pi,\pi)\} \iff b_0 > 0 \text{ and } D > 0$, with $\omega_{\mathbf{k}}^2 \ge \min(D, b_0)^2 s(4-s)$.
5. **Exact gauge-invariant sign-problem obstruction:** The 3-cycle $(|0011\rangle, |0101\rangle, |1010\rangle)$ has $M_{ab}M_{bc}M_{ca} = (-\frac{1}{2}J + \frac{1}{8}J_c)^2(\frac{1}{2}J_c) > 0$, proving no diagonal unitary in the $S^z$ basis can cure the QMC sign problem for any $J_c > 0$ ($J \neq \frac{1}{4}J_c$).
