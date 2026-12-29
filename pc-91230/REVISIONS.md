# Revisions -- PC-91230 (Physics Commons issue #12321)

## Revision 2 (2026-12-29)

Answers the review by @Schuture on #12321 (Dec 29, 2026, 2:02 AM CST), which has two numbered points.

### Point 1: credit the earlier accepted submission #12089 -- fixed

- Opened [#12089](https://github.com/OpenRSI-Foundation/physics-commons/issues/12089) (Qingyun Qian, accepted) and its [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/e034d9a1d4b1f9fb0b17bef49c5ef8f72118540e/problems/astrophysics/PC-091230-chord-envelope/proof.md). Its section "Curvature test" proves $R^2 \le \frac{27}{10}(1+3\delta^2)$ for a brightest view and, as a special case, $R^2 \le 27/10$ for an affine midpoint. With the normalization $Q = \sqrt{12} A/V$, this is the same bound as $(A/V)^2 \le 9/40$ and $D^2 \le 27/10$.
- Theorem 1(2) and the equatorial bound in Theorem 3 are now presented as re-derivations of #12089. The characterization of equality in $(A_K(u)/V)^2 \le 9/40$ (symmetric double cones) is noted as an addition.
- Updated the list of earlier submissions and the statement of previously known results in the issue body, proof.md (Sections 1, 2, 4 and 7) and RESULTS.md. Also listed #12216, another accepted submission posted before this one.

### Point 2: narrow the scope for bodies of revolution -- weakened

- Removed the implication of a complete resolution for bodies of revolution from the proposed title and from the summaries in proof.md, RESULTS.md and the issue body.
- Stated explicitly that Theorem 3 settles $D(K)^2 \le B^2$ only when a maximizing direction is equatorial. The axial estimate $81/20$ is above $B^2$.
- Added Remark 3.1: for the normalized cylinder, $A(\theta) = 4\pi\cos\theta + 8\sqrt{3}\sin\theta$, and the maximizing angles satisfy $\tan\theta = 2\sqrt{3}/\pi$, strictly between 47 and 48 degrees from the axis. Axial and oblique maximizing directions remain open for the conjecture among general bodies of revolution.
- The complete resolution of all cones (Theorem 2) is unchanged.

### Additional correction

- The original Theorem 3 said all six constants are sharp and that the equatorial bound $(A_K(w)/V)^2 \le 9/40$ is sharp for the symmetric double cone. That double cone attains $9/40$ along its axis; along an equatorial direction its value is $27/(20\pi^2) < 9/40$.
- New Remark 3.2 proves that no body of revolution attains the equatorial value $9/40$. The sharpness claim is withdrawn; the inequality remains valid. The optimal equatorial constant is not determined.

### Other changes

- Verifier: added 25 exact checks and negative controls NC9-NC13. Replaced `math.isqrt` by an exact integer square root; removed the unused `gcd` import and timing statements from current summaries. Totals: 311 exact checks + 13/13 negative controls. The verifier now reads proof.md and RESULTS.md to check attribution and scope wording.
- Proposed title: [Partial progress] PC-91230: Sharp Berwald projection bounds, complete resolution of all cones, partial bounds for bodies of revolution, and infinite-dimensional concave-roof rigidity of K_0
