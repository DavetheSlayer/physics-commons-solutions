# Research and Verification Log — PC-91240

## Chronological Summary of Investigation

1. **Problem Audit & MUB Benchmark (Theorem 5):**
   - Verified the exact PC-91240 formulation from `pc-91240_problem.md` and Farkas-Miklin-Tavakoli (*Quantum* **9**, 1643, 2025).
   - Built an exact $\mathbb{Q}(\omega)$ algebraic verification of the 3 Weyl-Heisenberg MUBs: 9 degenerate $S_x$ with $\det(S_x) = 0$ ($\lambda_{\max} = 2$) and 18 irreducible $S_x$ with $\det(S_x) = 1/3$ ($\lambda_{\max} = 1 + r$, $3r^3 - 3r - 1 = 0$), yielding $p_{\mathrm{MUB}} = (4 + 2r)/9 \approx 0.69714623169$.

2. **Discovery of the 7 Exact Degree-$\le 3$ General-POVM Spectral-Sum Identities (Theorem 1):**
   - Proved that all 7 global spectral sums of degree $\le 3$ ($\sum 1$, $\sum e_1$, $\sum e_1^2$, $\sum e_2$, $\sum e_1^3$, $\sum p_3$, $\sum e_3$) decouple completely into sums over single-effect spectra, with zero cross-basis dependence.
   - Formulated the homogeneous degree-3 Pólya-SOS relaxation over the ordered eigenvalue simplices of $S_x$ ($R = 3$) and $M_{a|y}$ ($R = 1$).
   - Resolved a boundary-face subtlety: at the rank-1 point $m = (1, 0, 0)$ ($w = 1, u = v = z = 0$), the single-effect defect vanishes identically, so $Q^{(M)}_2$ has a structural zero row/column at index 2 and $r^{(M)}_{(0,0,3,0)} = 0$. Projecting strict interiority onto the $3 \times 3$ subblock $(0, 1, 3)$ and certifying PSD via exact rational $LDL^T$ yielded the exact general-POVM upper bound $p \le 629160673/900000000 \approx 0.699067414444$ (closing 90.9% of the gap from FMT Corollary 1 to $p_{\mathrm{MUB}}$).

3. **Extremal POVM Classification & Ruling Out Non-$(1,1,1)$ Projective Types (Theorem 4):**
   - Classified all extremal 3-outcome POVMs on $\mathbb{C}^3$ into rank types $(1,1,1)$, $(2,1,0)$, $(3,0,0)$, and $(2,1,1)$.
   - Evaluated the exact Theorem 1 defect on type $(2,1,0)$, immediately giving $p \le 156002191/225000000 \approx 0.6933430711 < p_{\mathrm{MUB}}$.
   - Ruled out type $(3,0,0)$ via exact reduction to the 2-to-1 qutrit QRAC bound $p \le (4 + \sqrt{3})/9 < 287/450 \approx 0.63777778 < p_{\mathrm{MUB}}$.

4. **Breaking the Uniform-Triple-Product (UTP) Barrier $0.69888279$ & FMT Table 1 ($0.69853$):**
   - Identified why any degree-$\le 3$ projective relaxation stalls at the UTP ceiling $L_0/3 \approx 0.69888279$ (where all 27 strings hypothetically have $q_x = 5$, $d_x = 2/9$).
   - Discovered the Exact Zero-Sum Identity $\sum_x (6(q_x - 5)d_x + (q_x - 5)^2) = 0$ and the quartic cyclic-triple-product invariant $F(P, Q, R) = \sum_x (d_x + \frac{1}{2}(q_x - 5))^2 = \sum_{a,b,c} (2\operatorname{Re}\mathrm{Tr}(P_a Q_b R_c))^2$, together with its exact $\mathfrak{su}(3)$ Cartan-subalgebra representation.
   - Constructed a purely symbolic, zero-sampling Level-4 ($N = 511$) quotient-space SDP under $G = (S_3^3 \rtimes S_3) \times \mathbb{Z}_2$ (1015 Unified Type I relations over 398 closed orbits, quotient dimension 14, 17 symmetry blocks of max size $8 \times 8$), obtaining $F \ge 20/13 \approx 1.5384615$.
   - Extracted a compact exact rational dual certificate for $F \ge 769/500 = 1.538$ consisting of only 13 integer SOS vectors in $\mathbb{Z}^{511}$ with strictly positive exact rational weights and 184 exact rational Type I multipliers, verified with 0 / 398 orbit mismatches in pure `Fraction` arithmetic.
   - Combined $F \ge 769/500$ with the Exact Zero-Sum Identity in an exact rational 2D-simplex degree-6 SOS certificate ($Q_0$ $10\times 10$, $Q_{xy}, Q_{yz}, Q_{zx}$ $6\times 6$, 28 remainders), proving $p \le 56577444049273/81000000000000 \approx 0.698486963571$, strictly beating both the UTP ceiling ($0.69888279$) and FMT Table 1's best numerical projective SDP ($0.69853$).

5. **Final Standalone Certification & Cleanup:**
   - Packaged all five theorems and 4 adversarial negative controls into standalone `verify_certificate.py` (pure Python stdlib, zero floats, fail-closed `-O` exit code `2`).
   - Verified `python3 -I -B verify_certificate.py > check_output.txt` (all checks pass in ~4s CPU) and `python3 -I -B -O verify_certificate.py` (exits with code `2`).
   - Removed all scratch scripts and temporary files so only the 6 required files remain.
