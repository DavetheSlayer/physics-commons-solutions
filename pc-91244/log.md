# Research, Verification, and Audit Log -- PC-91244

## Runtime and Setup
- RMPR runtime: `rmpr4-alpha` `4.0.0-alpha.5` (`manifest_sha256: daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`).
- Project scratch workspace: `/workspace/yang-mills/rmpr4/pc91244_work/`.
- Final deliverable folder: `/workspace/yang-mills/rmpr4/pc91244/` (6 files only).

## Literature and Proposer Baseline Inspection
- Inspected Physics Commons Issue #11131 problem statement and pinned proposer repository `DelicateNorman/diffusion-persistence-concavity` at commit `e602c02f577bfed67da510098709b4f6724c6d4f` (`README.md`, `proof.md`, `bounds.py`, `log.md`).
- Opened and verified bibliographic records/abstracts for Dembo--Mukherjee (arXiv:1208.2382), Hilhorst (arXiv:cond-mat/9911138), Bray--Majumdar--Schehr (arXiv:1304.1195), Poplavskyi--Schehr (arXiv:1806.11275), Matuzas (Zenodo 25109913 & 25131036), Sinai (1992, doi:10.1007/BF01036528), Burkhardt (1993, doi:10.1088/0305-4470/26/22/005), and Slepian (1962, doi:10.1002/j.1538-7305.1962.tb02419.x).

## Key Exploration Steps and Audit Catches
1. **Universal $r_1^d$ obstruction test:** Verified that 2- and 3-point orthant probabilities are log-convex for every $r_d(t) = r_1(t)^d$ via $\frac{d}{du}(\arcsin u - u\sqrt{1-u^2}) = 2u^2/\sqrt{1-u^2} > 0$, while $r_d(t) = e^{-d|t|^\alpha}$ ($0 < \alpha < 1$) yields strictly convex $\theta_\alpha(d) = c_\alpha d^{1/\alpha}$. This ruled out generic infinite-divisibility proofs of concavity (recorded as Theorem 4).
2. **Random-acceleration Slepian discovery:** Compared $r_d(t) = \operatorname{sech}^{d/2}(t/2)$ with the Sinai--Burkhardt random-acceleration covariance $r_{\mathrm{RA}}(ct) = \frac{3}{2}e^{-c|t|/2} - \frac{1}{2}e^{-3c|t|/2}$ ($\theta_{\mathrm{RA}}(c) = c/4$). Discovered that both $d \le 2/3$ and $d \ge 2/3$ lower comparisons reduce to the single algebraic identity $(3-y)^3(1+y^3) - 16 = (1-y)^3(12+3(1-y)-3(1-y)^2-(1-y)^3) \ge 0$ (Theorem 1), and reverse comparisons at $d = 1/2, 2/3, 1$ reduce to low-degree polynomial inequalities certified by exact rational Sturm's theorem (Theorem 2).
3. **Adversarial benchmark catch on non-stationary Rice formula:** An initial exploratory script (`explore3.py`) omitted the positive conditional mean $\mu(u) = \mathbb{E}[Z'(u)\mid Z(u)=a]$ in Rice's formula for the non-stationary conditioned process $\Delta(u)$, producing an invalid upper bound $0.1844 < 3/16 = \theta(2)$. Caught immediately by the exact benchmark $\theta(2) = 3/16$; corrected in `explore3b.py` ($c_\infty \le 0.2811$, $\theta(2) \le 0.3709$) and replaced in the final proof by the completely elementary stationary Rice + Fekete bound $c_\infty \le \frac{3\log 6}{4\pi\sqrt{2}} < 0.3025$ (Theorem 3(b)), which requires no conditioning and is trivially verifiable in pure rational arithmetic.
4. **Unconditional non-asymptotic concavity triples:** Combined Theorem 1 with Dembo--Mukherjee and Poplavskyi--Schehr to certify strict equally-spaced concavity on an explicit 2D continuum of triples around $d_2 \in (9/16, 32/27)$ (Theorem 3(a)).
5. **Small-$d$ valley constant $C$ sharpening:** Derived the exact closed-form $\operatorname{BES}(3)$ covariance and the 3-line exponential-tilt identity $k_\beta(r) = 4\sqrt{2/\pi}(1+\beta)^{-3/2}(1 - \sqrt{1 - \beta r^2/(1+\beta)})$. Using exact rational interval arithmetic with monotone cosine bounds and exponential tail bounds, certified both $M \in [0.877743, 0.880700]$ and $C - M/(\sqrt{2}\pi) \le -0.000292 < 0$ in pure `fractions.Fraction` arithmetic (Theorem 5).

## Final Verification and Hygiene Audit
- `python3 -I -B verify_certificate.py > check_output.txt`: exit code `0`, **38/38** main exact rational checks passed, **9/9** negative controls rejected, zero floats.
- `python3 -I -B -O verify_certificate.py`: exit code `2` (fail-closed confirmed).
- Verified zero tab characters (`\t`), zero guillemets, and exact 6-file directory hygiene in `/workspace/yang-mills/rmpr4/pc91244/`.
