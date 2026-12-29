# Revision 2 (2026-12-28): response to maintainer review on physics-commons #7973

Package: PC-90881. Reviewer: @Schuture. Each point was re-derived independently before changing anything.

| Point | Verdict | Where |
|---|---|---|
| 1. Theorem 1(2) Ward–Kubo signs | **Fixed** (maintainer correct) | proof.md Thm 1(2) and its proof; RESULTS.md; issue body; verifier #18, NC11 |
| 2. Theorem 3(3) resonance coefficient | **Fixed** (maintainer correct on the sign and the missing transitions); nonzero for the example certified | proof.md Thm 3(3) and its proof; RESULTS.md; issue body; verifier #20, #21, NC14 |
| 3a. Theorem 2(4) tied-limit step | **Fixed** (maintainer correct; re-proved via bound–bulk transitions and completeness) | proof.md proof of Thm 2(4); verifier #19, NC12, NC13 |
| 3b. Theorem 4(3) bulk–bulk/edge–bulk bounds | **Weakened** (maintainer correct; remainder not proved to vanish) | proof.md Thm 4(3), its proof, Open Problem 5; RESULTS.md; issue body |

## Point 1: Theorem 1(2)

Integrating by parts, $\eta G = -i\langle[\hat n^{\le a}_p, j^{\le a_1}_{1,0}]\rangle + i\int_{-\infty}^0 e^{\eta t}\langle[\tfrac{d}{dt}\hat n^{\le a}_p(t), j^{\le a_1}_{1,0}]\rangle$. With $\tfrac{d}{dt}\hat n^{\le a}_p = -(1-e^{-ip})\hat j^{\le a}_{1,p} - \hat j_{2,(p,a)}$ the corrected identity is
$$\eta G = (1-e^{-ip})\langle T^{\le a_1}_{1,0}\rangle - i(1-e^{-ip})\int_{-\infty}^0 e^{\eta t}\langle[\hat j^{\le a}_{1,p}(t), j^{\le a_1}_{1,0}]\rangle - i\int_{-\infty}^0 e^{\eta t}\langle[\hat j_{2,(p,a)}(t), j^{\le a_1}_{1,0}]\rangle.$$
Parts (3) and (4) use only absolute values and are unchanged. New check #18 verifies the identity exactly for a quasi-free state on a $4 \times 4$ cylinder (generic complex and diagonal hoppings, row-dependent edge terms, $p = \pi/2$, $\eta = 1/3$, $a_1 = 1$, $a = 2$). The time integrals are computed as exact solutions of $\eta X + i[h, X] = A$ over $\mathbb{Q}[i]$, and both integrals are nonzero. NC11 rejects the published signs.

## Point 2: Theorem 3(3)

From the quasi-free Kubo formula, with $f(E_1) = \frac12$:
- flat at $k$ to dispersive at $k+p$: occupation difference $+\frac12\operatorname{sgn}(v_F u)$, denominator $v_F u + i\eta$;
- dispersive at $k$ to flat at $k+p$: occupation difference $-\frac12\operatorname{sgn}(v_F u)$, denominator $-v_F u + i\eta$.

Each gives $+\frac{M(0)}{2\pi|v_F|}\ln(1/\eta)$. The corrected limit is
$$S(p,a_1,a) = \sum_\pm \frac{1}{2\pi|v_F^\pm|}\Bigl[\langle\psi_1(k_F-p),P_{\le a}\psi_2(k_F)\rangle\langle\psi_2(k_F),j^{\le a_1}_1\psi_1(k_F-p)\rangle + \langle\psi_2(k_F),P_{\le a}\psi_1(k_F+p)\rangle\langle\psi_1(k_F+p),j^{\le a_1}_1\psi_2(k_F)\rangle\Bigr].$$
For the example $(p, a_1, a) = (\frac{3}{10}, 1, 2)$ the verifier certifies:
- $k_F^\pm$ bracketed to width $2^{-40}$;
- $v_F^- \in (-0.2655, -0.2654)$ and $v_F^+ \in (0.2995, 0.2996)$, by Feynman–Hellmann;
- $\operatorname{Re}(2\pi S) < -\frac{11}{1000}$ and $\operatorname{Im}(2\pi S) > \frac{6}{1000}$ (floating point: $2\pi S \approx -0.01166 + 0.00603i$).

It uses outward-rounded rational interval arithmetic, the closed-form $\psi_2$ and direct bond sums for the current matrix elements, which are independent of the telescoping formula. As consistency checks, the closed-form residual and the difference from the telescoping monomial ($a_1 = 0..3$) are below $10^{-9}$. The published formula, $-\sum_\pm$ of the first family only, has certified real part $> 0$ (NC14). Tied-limit suppression holds for both families, since each matrix element is a single monomial $\propto \rho^{a_1}(-\alpha)^{a_1+1}$.

## Point 3a: Theorem 2(4), tied limit

The old step cancelled only the bound–bound integral by shifting $k \mapsto k - p$. That is invalid because the overlap moves too; NC13 shows $|\langle\psi(\frac{\pi}{2}),\psi(\pi)\rangle|^2 \ne |\langle\psi(0),\psi(\frac{\pi}{2})\rangle|^2$ exactly.

New proof:
- Summing Theorem 1(1) over a column gives the exact fibre identity $(1-e^{ip})J^{\mathrm{full}}(k+p,k) = -i(h(k+p)-h(k))$ (check #19; NC12 rejects the factor $1-e^{-ip}$).
- So the full-current part of the Kubo formula is $\frac{-i}{1-e^{ip}}\int\frac{dk}{2\pi}[\mathbf{1}_{E(k)<0}\langle\psi(k),Q(k+p)g_\eta(\cdot)\psi(k)\rangle - (k \leftrightarrow k+p)]$.
- As $\eta \to 0$ this tends to $\frac{-i}{1-e^{ip}}\int\frac{dk}{2\pi}(\mathbf{1}_{E(k)<0}-\mathbf{1}_{E(k+p)<0}) = 0$, by completeness of each fibre: only the bound state is occupied, and the bound–bulk transitions are included.
- The tail $j^{>a_1}$ is bounded by $C(\frac37)^{a_1}/\eta$ by Cauchy–Schwarz.

## Point 3b: Theorem 4(3), tied limit (weakened)

The bounds $O(a_1\eta|p|)$ (bulk–bulk) and $O(|p|+\eta)$ (edge–bulk) are withdrawn. Theorem 4(3) now claims:
- Milestone 1 (unchanged);
- the edge–edge part tends to $2\pi\sigma_{12}^{\mathrm{bulk}} + O(|p|)$;
- the tied-limit Task for QWZ holds if and only if the gapped remainder $R(p) \to 0$ as $p \to 0$.

$R(p) \to 0$ is **not proved** and is listed as Open Problem 5. Floating-point evidence ($m = 1$, 60-row half-line, $a = 30$, $a_1 = 8, 16$):

| $p$ | $2\pi G_{\mathrm{bb}}$ | $2\pi G_{\mathrm{eb}}$ | $R(p)$ |
|---|---|---|---|
| 0.4 | -0.0147 | -0.0193 | -0.0340 |
| 0.2 | -0.0038 | -0.0053 | -0.0091 |
| 0.1 | -0.0011 | -0.0012 | -0.0023 |

This reproduces the maintainer's estimate of about $-0.015$ for the bulk–bulk part at $p = 0.4$, and the remainder behaves like $R(p) \approx -0.22p^2$.

## Other changes

- Removed overclaims ("rigorous", "complete, self-contained", "proved from first principles") from changed or weakened statements in proof.md, RESULTS.md and the issue body.
- Verifier: wall-clock timing removed (deterministic output). Now 21 exact positive checks + 14/14 negative controls; `python3 -O` exits 2.
- Issue body: corrected identity and coefficient, weakened Theorem 4 wording, updated checker counts, commit links to the revised package, link to this file.
