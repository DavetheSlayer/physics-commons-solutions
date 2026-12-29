# REVISIONS — PC-90852 (issue #8180)

## Revision 2 (2026-12-28)
Response to the review by @Schuture on #8180 (2026-12-26). Reference numbers [n] follow the source list of the problem statement #7057.

### Point 1 — converse in Theorem 4(4): **fixed** (corrected)
- *Review:* an open set of failing data inside an arbitrary open set $\mathcal{U}$ does not disprove the Task; a disproof needs one choice of parameters for which the failing data are non-meagre in every open neighbourhood of $D_{M,a}$.
- *Check:* correct. The Revision-1 converse fixed one $\mathcal{U}$. Toy counterexample in the Baire space $\mathbb{R}$: $\mathcal{F} = (1/2, 1) \subset \mathcal{U} = (-1,1)$ is open and non-empty, but $\mathcal{U}' = (-1/4, 1/4)$ meets $\mathcal{F}$ in the empty set.
- *Change:* Theorem 4(4) now states (a) closed nowhere-dense sets cannot disprove the Task; (b) the Task fails for a parameter choice iff $\mathcal{F} \cap \mathcal{U}$ is non-meagre for every open neighbourhood $\mathcal{U}$ of $D_{M,a}$; (c) $D_{M,a} \in \overline{\operatorname{int}\mathcal{F}}$ is a sufficient condition, with proof; (d) the old converse is withdrawn. Verifier: P18 (sufficient condition, toy model), N13 (rejects the old converse).

### Point 2 — Theorem 6 as a reduction: **withdrawn**
- *Review:* (H2) already assumes generic data settle to a hole with $\Omega_H = 0$ (Schwarzschild, i.e. the Task); (H1) plays no role there; Part 2 assumes the meagreness that Milestone 2 asks to prove.
- *Check:* correct. By Theorem 1(2), $\Omega_H = x/(2M) = 0 \iff a_f = 0$, so (H2) contains the conclusion of Part 1 except for the mass bound, which is Theorem 1(3); (H1) is not used in Part 1; Part 2 assumes Milestone 2.
- *Change:* Theorem 6 is removed as a theorem; Section 7 of `proof.md` records the withdrawal. P16 is relabelled as the mass-floor margin of Theorem 1(3). N14 rejects Theorem 6(1) as a reduction. Summary, RESULTS.md, issue text and title no longer mention a reduction.

### Point 3 — credit known results and add a new result: **credit fixed; new result not achieved (claims narrowed)**
- *Known results, now credited* (Section 1.1 of `proof.md`, the issue text and RESULTS.md):
  - #7057 (read via the GitHub API): the exceptional sets and that both are closed, the axisymmetric obstruction, the mass floor (about $0.7M$), and in its heuristic picture the superradiance condition, the threshold $\Omega_H \approx \mu/m$, the $16\,\mu M \ln\ln(t/M)/\ln(t/M)$ spin-down law and that every truncation in $m$ stops at a rotating hole; also the non-stationary stress tensor of a single real field.
  - arXiv:1906.11257 v4 (opened): Eqs. (6a)–(6b) give $\mathrm{Re}(\omega M)$ and $\mathrm{Im}(\omega M)$ at large $\ell = m$; the text after (6b) states the $e^{-4\ell\log\ell}$ scaling and the threshold $\ell_\star = \lceil\mu/\Omega_K\rceil$. Our $m_{\mathrm{crit}}$ is this threshold.
  - arXiv:1302.3448 (opened): Theorem 1.3(1) is our Theorem 2(2) (real modes with $|\omega| < \mu$ sit at $\omega = m\Omega_H$).
- *Theorem 3(4) narrowed:* it is the asymptotics of a barrier integral at the real frequency $\omega = \mu$ and gives no mode and no growth rate (Remark 3.5; N15). "Matching Milestone 1" and "opacity law" are removed. Also in Theorem 3(3): "explicit" threshold replaced by an explicit barrier condition $m^2 > 20M^2\mu^2$ (proof added; P17, N16), the well part $m_w$ is stated as non-explicit, and the claim $V_{\mathrm{eff}} < \mu^2$ on all of $(r_2, \infty)$ is dropped.
- *Theorem 5 narrowed:* part 2 is labelled as the algebraic form of the #7057 truncation remark, and part 3 as an inversion lemma for an assumed cascade (it no longer says the rates come from Theorem 3).
- *New result: not achieved.* We tried to prove that the wells carry growing modes for all large $m$: (i) threshold-mode continuation as in arXiv:1302.3448 (Theorems 1.2–1.3) needs a mass $\mu(0) > m\Omega_H$ tied to $m\Omega_H$, while for fixed $\mu$ and $m \ge m_{\mathrm{crit}}$ we have $m\Omega_H > \mu$; (ii) a variational/Sturm argument on a Dirichlet-truncated well gives at best quasimodes, and the quasimode-to-mode step with $\operatorname{Im}\omega > 0$ for this non-self-adjoint, $\omega$-dependent problem could not be established. No new result on an open part is claimed (Remark 3.6).

### Other changes
- Overclaims softened: "five completely unconditional, self-contained theorems", "rigorously justifying", "Rigorous Asymptotics", "Unconditional Existence", "universal ... threshold" in the summary.
- Verifier: timing line and the `time` import removed (deterministic output); P17, P18, N13–N16 added; P16 and N12 relabelled. Result: 18/18 positive checks, 16/16 negative controls; a rerun is byte-identical; `python3 -O` exits 2.

### Open
- Milestone 1 (growing modes for every mass and all large $m$, rate exponent $-4$), Milestone 2 and the Task remain open.
- The error terms in Theorem 3(4) near the outer turning point are not written out in full.

## Revision 3 (2026-12-28)
Response to the second review by @Schuture on #8180 (2026-12-29 05:06 UTC). The Revision 2 changes above stay in force.

### Point 1 — new result on an open part: **not achieved** (no claim made)
- *Review:* the earlier request for a new result that advances the Task, Milestone 1 or Milestone 2 is still open, for example growing modes for all large $m$ in a clearly stated parameter range. Known facts and a barrier integral that gives no mode or rate are not enough.
- *Check:* the review is right that the submission contains no such result.
- *Attempt:* we reconsidered the two routes of Remark 3.6.
  - Threshold-mode continuation is unavailable at fixed $\mu$ for $m \ge m_{\mathrm{crit}}$. There the real threshold frequency $m\Omega_H \ge \mu$, so it carries no bound state (N15).
  - The quasimode route still lacks a quasimode-to-mode theorem for the non-self-adjoint, $\omega$-dependent problem, sign control of $\operatorname{Im}\omega$, and a written Agmon estimate through the barrier at complex $\omega$.
- *Change:* we did not succeed, so **no new result on an open part is claimed** (Remark 3.6, Revision 3 paragraph; Revision 3 note at the top of `proof.md`; RESULTS.md). We understand that the submission may therefore not meet the bar for partial progress.

### Point 2 — Theorem 5(2), its proof and "exact residual spin": **fixed** (corrected)
- *Review:* at $\Omega_H = \mu/m_{\max}$ a bound mode with $m = m_{\max}$ has $\operatorname{Re}\omega < \mu = m_{\max}\Omega_H$ and is still superradiant. It stops only at $\Omega_H = \operatorname{Re}\omega/m_{\max}$, a lower spin.
- *Check:* correct. The Revision 2 proof asserted $\omega \ge m\Omega_H$ "at the threshold", which fails for $m = m_{\max}$ and every $\omega < \mu$. Example: $M = 1$, $\mu = 1/2$, $m_{\max} = 10$, $\omega = \frac{999}{1000}\mu$ gives $\omega < m_{\max}\Omega_H = \mu$ (N17).
- *Change:*
  - Theorem 5(2) is restated with explicit heuristic assumptions (A1)–(A2): retained bound modes have $0 < \omega_- \le \operatorname{Re}\omega < \mu$, and an $m_{\max}$ mode with $\operatorname{Re}\omega \le \omega_+ < \mu$ exists. Under these assumptions:
    - (a) the truncation has not stopped at any $\Omega_H > \omega_+/m_{\max}$, in particular not at $\mu/m_{\max}$;
    - (b) nothing extracts for $\Omega_H \le \omega_-/m_{\max}$;
    - (c) $0 < \chi(\omega_-/m_{\max}) \le \chi_{\mathrm{stop}} \le \chi(\omega_+/m_{\max}) < \chi_{m_{\max}}$, with $\chi(\Omega) = 4M\Omega/(1 + 4M^2\Omega^2)$.
  - A single $m_{\max}$ mode with fixed frequency stops exactly at $\Omega_H = \operatorname{Re}\omega/m_{\max}$. $\chi_{m_{\max}}$ is the stopping spin only in the idealisation $\omega = \mu$, and otherwise only an upper bound.
  - The proof is rewritten. Theorem 5(1) now says that $\chi_m$ is the idealised threshold.
  - New Remark 6.1: Theorem 5(3) carries over to the actual thresholds only under the additional, unproved assumption $\operatorname{Re}\omega_m/\mu \to 1$, because $\chi(\operatorname{Re}\omega_m/m)/\chi_m \in [\operatorname{Re}\omega_m/\mu, 1)$.
  - "Exact residual spin" is replaced in the summary of `proof.md`, in RESULTS.md and in the issue text.
- *Verifier:* P19 (the corrected statement over 416 exact rational cases), P20 (the ratio in Remark 6.1), N17 (rejects the Revision-2 claim at $\Omega_H = \mu/m_{\max}$), N18 (rejects $\chi_{m_{\max}}$ as the exact stopping spin). P15 and N7 are relabelled.

### Verifier (Revision 3)
20/20 positive checks, 18/18 negative controls, `ALL_CHECKS_PASSED`. A rerun is byte-identical, and `python3 -O` exits 2.

### Open (Revision 3)
- The Task, Milestone 1 and Milestone 2 remain open. This submission contains no new result on any of them.
- Assumptions (A1)–(A2) of Theorem 5(2) and $\operatorname{Re}\omega_m/\mu \to 1$ in Remark 6.1 are heuristic and are not proved.
