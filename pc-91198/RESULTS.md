# PC-91198 Results Summary: Leading Bending Cost of a Nearly Shortest Möbius Band

**Status:** `Partial progress` (strictly sharpens both endpoints of the proposers' baseline $41.37 < \liminf_{\delta\downarrow 0} \delta B(\delta) \le \limsup_{\delta\downarrow 0} \delta B(\delta) < 141.225$, reducing the uncertainty interval width by $55.09\%$ from $99.855$ to $< 44.844$).

**Revision 2 (2026-12-28):** Theorem 2 is restated as a sufficient condition only, and the former Theorem 6 (exact $K < 1/3$ barrier, $\approx 85.59$ embedded infimum, conditional reduction, Route A / Route B) is withdrawn. The main enclosure is unchanged. See `REVISIONS.md`.

## Main Unconditional Enclosure

$$
41.5817 < \liminf_{\delta\downarrow 0} \delta B(\delta) \le \limsup_{\delta\downarrow 0} \delta B(\delta) \le C_{\cos}(2/3) := 8\pi^2 \sum_{k=0}^\infty \frac{\binom{2k}{k}}{(2k+1)\,9^k} < 86.4255.
$$

## Summary of Proved Theorems

| Theorem | Result | Certified Rational Enclosure / Value |
|---|---|---|
| **Prop. 1** | Exact skew-symmetric Darboux ODE $T'=\kappa N$, $U'=-m\kappa N$, $N'=-\kappa T+m\kappa U$ gives exact $C^\infty$ developable isometry $F(s+ym(s),y)=\gamma(s)+yW(s)$ and exact bending integral $\int (1+m^2)^2\kappa^2 G(|m'|/2)\,ds$ | Exact algebraic identity (`P16`) |
| **Thm. 1** | First-order 3D Möbius closure IFT for 3-turn tilted-panel conical bands: $6 \times 6$ Jacobian determinant $\det J = 27/8 \ne 0$, unique smooth exact 3D branch with $\delta/w = 3(1-K) + 3g_0 - 2K\varepsilon + O(w)$ | $\det J = 27/8$ exact (`P03`--`P05`) |
| **Thm. 2** | Sufficient global $C^\infty$ embeddedness criterion $K_{\Phi,\zeta} < 1/3$ for the choice $g_0 = (1+K)\varepsilon$ (not claimed necessary; Remark 2.1): strict panel separation ($\min(z_0-z_2, z_1-z_0) = h M_\Phi\varepsilon w + O(w^2)$), Turn 2 vs Panel 0 clearance $\le -\frac{1-3K}{2}hw$, and separating hyperplanes $s_i = m/2 + \frac{1}{2}g_i w$ between all turns | Verified for all $K < 1/3$ (`P06`--`P09`); the argument does not cover $K \ge 1/3$ at this $g_0$ (`N03`--`N05`, no piercing claimed); free-$g_0$ Step 5 bound (`P23`--`P25`) |
| **Thm. 3** | Tilted-panel cylindrical upper bound ($\zeta \equiv 0$, $K = 0$): $O(\delta)$ panel tilt removes horizontal height-ratio bottleneck ($141.225 \to 12\pi^2$) | $12\pi^2 \in [118.43525281, 118.43525282] < 118.436$ (`P10`) |
| **Thm. 4** | Conical cosine-turn upper bound ($\zeta_c(t) = c\cos(\pi t)$, $c \uparrow 2/3$, $K \uparrow 1/3$) and constant-$\zeta=1/2$ benchmark $12\pi(\pi-1)\ln 3$ | $C_{\cos}(2/3) \in [86.425479449, 86.425479450] < 86.426$; $C_{1/2} \in [88.697716, 88.697717]$ (`P11`--`P13`) |
| **Thm. 5** | Pure-rational certified lower bound via Schwartz's T-pattern, 2,880-bin non-uniform $z$-partition, dyadic range reduction for $G(z)$, and 1,024-cell alternating Taylor $\cos$ bounds | $\liminf \delta B(\delta) > 41.581734 > 41.58$ (`P14`, `P15`, `P17`, `P18`) |
| **Thm. 6 (withdrawn)** | Withdrawn in Revision 2: the former claims that $K < 1/3$ is the exact embedded/immersed barrier, that $\approx 85.59$ is the embedded 3-turn conical infimum, the conditional reduction and the Route A / Route B dichotomy (proof.md Section 7) | `N15`, `N16`; maintainer band cost certified in `P26` |

## Open Obstructions

1. **Existence of the limit:** Neither existence nor nonexistence of $\lim_{\delta\downarrow 0} \delta B(\delta)$ is settled.
2. **Lower-bound barrier:** The local single-T-pattern method has an exact continuum ceiling of $\approx 41.6792$ because it does not encode global 3D non-self-intersection.
3. **Upper-bound side:** Theorem 2 is only a sufficient condition ($K < 1/3$ with $g_0 = (1+K)\varepsilon$). Whether 3-turn flat-panel conical bands with $K \ge 1/3$ are embedded is open. The maintainer reports that the $K = 3/8$ cosine band is embedded at small $w$; if proved, it would lower the upper bound to about $84.93$ at $\varepsilon = 0.01$ (and about $83.70$ as $\varepsilon \downarrow 0$). No such bound is claimed here.

## Verification Status

- `python3 -I -B verify_certificate.py`: **42/42 checks PASSED** (`26/26` positive certificates + `16/16` negative controls, exact `int`/`Fraction` arithmetic only; imports only `sys` and `fractions`).
- `python3 -I -B -O verify_certificate.py`: fails closed with exit code `2`.
