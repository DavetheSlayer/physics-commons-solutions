# PC-90836 Revision 2: point-by-point record (2026-12-28)

This revision answers the needs-changes review by @Schuture on issue #8382 (2026-12-26). Each point was re-derived independently before changing anything.

## Point 1: the kinetic bound $\kappa \le \frac{\sqrt{6}}{4}$ needs $D_4$ and $U(1)$ symmetry. Verdict: fixed (hypotheses added; thin-torus bound replaced)

**What was wrong.** The 32x32 star certificate (Check `P8`) is an operator inequality for $Q_{\mathrm{star}}(\alpha)$, the sum of the four bond operators at a site. For a translation-invariant state it gives $2(t_1 + t_2) \le \frac{\sqrt{6}}{2}$ and $2(t_1 + t_2) + 2(d_1 + d_2) \le \frac{3}{2}$, with $t_j = \omega(S_0^x S_{e_j}^x + S_0^y S_{e_j}^y)$ and $d_j = -\omega(S_0^z S_{e_j}^z)$. Reading these as $8a \le \frac{\sqrt{6}}{2}$ and $8a + 4d \le \frac{3}{2}$ needs $t_1 = t_2$, $d_1 = d_2$ ($D_4$) and $\omega(S^xS^x) = \omega(S^yS^y)$ ($U(1)$). The maintainer's counterexample is correct. Independent $XX$ chains on the rows have $t_1 = 1/\pi$, $t_2 = 0$ and $d_1 = 1/\pi^2$ (Jordan-Wigner), so $8a = 4/\pi \approx 1.273 > \frac{\sqrt{6}}{2} \approx 1.225$ and $8a + 4d = 4/\pi + 4/\pi^2 \approx 1.678 > \frac{3}{2}$. Check `N13` certifies this with $\pi < 22/7$. It also certifies it for a finite product state, the 12-ring trial state on every row of a $12 \times M$ torus ($8a \ge 1.2878$).

For Theorem 5(3), the maintainer's second counterexample is also correct. For $M = 1$, $V = 0$, $L = 12$, $N = 6$, the ring ground-state energy is $-2(\sqrt{6} + \sqrt{2})$ (free fermions with antiperiodic boundary condition). So $\kappa_{12,1} = (\sqrt{6} + \sqrt{2})/6 \approx 0.644 > \frac{\sqrt{6}}{4}$, and the twisted-state energy is $(1 - \cos\frac{\pi}{6}) \cdot 2(\sqrt{6} + \sqrt{2}) = \sqrt{6} - \sqrt{2} \approx 1.0353$, above the claimed $\frac{\pi^2\sqrt{6}}{24} \approx 1.0073$. Checks `N14` and `N15` certify this without Jordan-Wigner. Integer power iteration in the 924-dimensional sector gives an exact Rayleigh quotient $R = 7.7273...$, a lower bound for the top eigenvalue, and $(1 - \frac{1733}{2000}) R > (\frac{355}{113})^2 \cdot \frac{245}{100} / 24$.

**Changes.**
- Theorem 3(2) (proof.md Section 4) states the symmetry-free bounds for $t_j, d_j$ and gives $8a \le \frac{\sqrt{6}}{2}$, $8a + 4d \le \frac{3}{2}$ only for $D_4$- and $U(1)$-invariant states. It notes that the torus Gibbs states used in Theorem 3(3) and Theorem 4 have these symmetries, so those results are unaffected.
- Theorem 5(2) now reads: $|\kappa_j| \le 1$ for every state; $\kappa_1 + \kappa_2 \ge 0$ for translation-invariant ground states; and $0 \le \kappa \le \frac{\sqrt{6}}{4}$ under $D_4$ invariance. The Revision 1 step "$2\kappa \ge 0$" from Bratteli-Robinson positivity also silently used $D_4$, and this is now stated.
- Theorem 5(3) now uses $\kappa \le 1$, as the maintainer suggested: $\Delta E_{L,M} \le 2\pi^2 M/L$, so gaplessness still follows as $L \to \infty$ at fixed $M$. The sharper bound on rectangular tori was not attempted. "Exact excitation energy" was changed to "twisted-state energy", and the orthogonality condition $N/L \notin \mathbb{Z}$ is now stated.
- Checks: `P17` (positive: $|\kappa| \le 1$, decomposition of $Q_{\mathrm{star}}(0)$ into bond operators, $\sqrt{6} - \sqrt{2} \le 2\pi^2/12$, identity $(2 - \sqrt{3})(\sqrt{6} + \sqrt{2}) = \sqrt{6} - \sqrt{2}$ in $\mathbb{Q}(\sqrt{2}, \sqrt{3})$); `N13`, `N14`, `N15` (reject the Revision 1 statements).

## Point 2: the 'only if' $C^1$ claim in Theorem 5(1). Verdict: weakened (claim withdrawn, statement corrected)

The maintainer is right. $f(V, \cdot)$ is concave and $-f = e_V^*$. Differentiability of $f$ at $\mu$ means that $e_V$ has no affine segment of slope $\mu$ (no density jump). Differentiability of $e_V$ at $\rho_0$ means that $f$ has no affine piece of slope $-\rho_0$ (no density plateau). Condition 1 controls only the first. Theorem 5(1) now states the correct equivalence: Condition 1 holds iff, on each slice, $e_V$ has no affine segment with slope in $O_V$ and $\rho$ is non-constant. It says explicitly that $C^1$ regularity of $e_V$ (zero charge gap) is an extra property that Condition 1 does not imply. Check `P18` verifies two exact toy Legendre pairs: a differentiable $f$ with a plateau whose conjugate has a kink, and a flat piece of $e$ producing a kink of $f$. Check `N16` rejects the Revision 1 implication. The toy pairs illustrate the logic only and are not claimed to come from a particular $V$. Nothing else in the package used the $C^1$ claim.

## Point 3: credit the earlier nearest-neighbour theorems. Verdict: fixed (citations and "what is new" added)

At half filling with nearest-neighbour $K$, the sublattice rotation gives the spin-$1/2$ antiferromagnetic $XXZ$ model with $\Delta = K/2$, as the maintainer says. Check `P19` verifies the bond identity exactly, and `N17` rejects $\Delta = K$. We opened the published abstracts and confirmed:
- Kennedy-Lieb-Shastry, Phys. Rev. Lett. 61, 2582 (1988): $XY$ ground-state LRO for all spins and $d \ge 2$ ($V = 0$).
- Kubo-Kishi, Phys. Rev. Lett. 61, 2585 (1988): $S = 1/2$ square lattice, $0 \le \Delta < 0.13$ ($K < 0.26$).
- Ozeki-Nishimori-Tomita, J. Phys. Soc. Jpn. 58, 82 (1989): $0 \le \Delta < 0.20$ ($K < 0.40$) or $\Delta > 1.72$ ($K > 3.44$).
- Nishimori-Ozeki, J. Phys. Soc. Jpn. 58, 1027 (1989): Neel order for $\Delta > 1.67$ ($K > 3.34$).


## Other fixes found during this pass
- `verify_certificate.py`: Check `P15` set its LSM-twist flag to `True` without computing anything. It now checks the twist identity exactly with the rational unit phase $z = (3 + 4i)/5$.
- The `math` and `time` imports, all float formatting and the timing line were removed. Printed bounds are now exact decimal floors or ceilings, so $m_0^2(\frac{3}{50}, \frac{3}{100})$ is now quoted as $\ge 0.000167$ (floor) instead of the rounded $0.000168$.
- An assert-guard makes `python3 -O` exit 2. The old text claiming "zero assert statements, identical under -O" was removed.
- Counts: `19/19` positive checks, `17/17` negative controls.

# PC-90836 Revision 3: point-by-point record (2026-12-28)

Response to the round-2 review by @Schuture (2026-12-29 05:28 UTC). The Revision 2 record above is kept as history.

## Point 1: the last claim of Theorem 1(4). Verdict: weakened (claim withdrawn and limited as suggested, plus one small consequence)

The maintainer is right. The Revision 2 proof showed that $f(V, \mu) = \min(0, \frac{1}{2}V_{\mathrm{tot}} - \mu)$ on $\mathcal{C}_{\mathrm{FM}}(R)$, so the density is $0$ or $1$ at every point of $O$ inside $\mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R}$. It then concluded that $O$ cannot meet the cone, but constant density on that part of $O$ does not violate Condition 1, which only requires non-constant density on all of $O$.

Counterexample to the proof step (Check `N18`): for $R = 1$ ($V_{\mathrm{tot}} = 4K$), $O' = \{\mu < \min(-4, 2K)\} \cup \{K > -2,\ \mu < -3\}$ is open and connected (two convex sets sharing $(-1, -5)$). It meets the cone only where $\mu < 2K$, so $\rho = 0$ there and the kink is avoided, while $0 < \rho < 1$ at $(K, \mu) = (-1, -\frac{7}{2})$ by Theorem 1(3) (coherent-state bound $f \le -\frac{1}{32} < 0 = \min(0, 2K - \mu)$). We do not claim $O'$ is a Bose metal phase.

Corrected Theorem 1(4) (proof.md Section 2; Check `P20`). If $(R, O)$ is a Bose metal phase:
- (a) $O$ contains no point of the kink $\mu = \frac{1}{2}V_{\mathrm{tot}}$ inside the cone (the one-sided derivatives there are $0$ and $-1$), and $\rho \in \{0, 1\}$ at every point of $O \cap (\mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R})$. So no irrational-density point of a Bose metal phase lies in $\mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R}$. This is the limitation the maintainer suggested.
- (b) $O \not\subset \mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R}$: otherwise $O$ splits into the disjoint open sets $\{\mu < \frac{1}{2}V_{\mathrm{tot}}\}$ ($\rho = 0$) and $\{\mu > \frac{1}{2}V_{\mathrm{tot}}\}$ ($\rho = 1$), so connectedness makes $\rho$ constant, contradicting Condition 1. This follows directly from (a).

We could not prove more: whether a Bose metal phase can meet $\mathcal{C}_{\mathrm{FM}}(R) \times \mathbb{R}$ is left open. The matching wording is corrected in `proof.md` (Theorem 1 heading, statement and proof), `RESULTS.md`, the issue text and `issue_draft.md`. The proposed new title drops "Exact phase-separation exclusion".

## Verifier
- New: `P20` (exact one-sided derivatives $0$ and $-1$ at the kink for three cone interactions, $\rho \in \{0, 1\}$ off the kink, and $\rho = 0$ on sample points of the maintainer's $R = 1$ region) and `N18` (rejects the withdrawn claim's proof step with $O'$).
- Counts: `20/20` positive checks, `18/18` negative controls. Exit 0, rerun byte-identical, `python3 -O` exits 2.
