<!-- Proposed title: [Partial progress] PC-5587: Positive-measure unique continuation for analytic-off-zero pair potentials, including inverse powers past weak L^{2d/3} -->
### Problem
[PC-5587. Many-body positive-measure unique continuation principle for infinitesimally form-bounded Schrodinger potentials](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5587)

### Which open part does this address?
The question asks whether a weak eigenfunction of the N-body operator that vanishes on a set of positive measure must vanish almost everywhere, when the external potential and the even pair potential are infinitesimally form-bounded. The accepted partial result on issue 1000 settles d=1 completely and, for d>=2, the weak space L^{2d/3, infinity}. This note treats d>=3 and potentials that are real analytic on R^d minus the origin. That class satisfies the form bound and contains e^{-|x|^2}|x|^{-alpha} for every alpha in (3/2, 2), which is outside the weak-L^{2d/3} threshold. A general measurable form-bounded potential in d>=2 is not treated.

### Earlier submissions this builds on
Issue 1000 (B. Chen, accepted 2026-12-15) is the previous partial result for this problem. The present argument does not use its Carleman estimate. It uses Garrigue's unique-continuation theorem only on balls where the potential is bounded, which is inside the range Garrigue already proved, and it uses that theorem as a local black box. The new step is the reduction across the collision set for potentials analytic off the origin, together with the certified separation that places alpha in (3/2, 2) outside L^{2d/3, infinity}.

### Result
For d>=3 and every particle number N>=1, if v and w are real analytic off the origin, w is even, and both are infinitesimally form-bounded, then every weak eigenfunction in the form domain, including the antisymmetric subspace, that vanishes on a positive-measure set vanishes almost everywhere. The potential e^{-|x|^2}|x|^{-7/4} is infinitesimally form-bounded and is not in L^{2d/3, infinity}(B_1). The certificate checks the exponent arithmetic, the rational Hardy-Young bounds, the scale-invariant tent-map obstruction for |x|^{-2}, and the many-body term count.

### Claim
partial result

### Checker verdict
The founding entry lists verification as lean. This package is a written proof plus an exact-arithmetic certificate of the comparisons in Theorem 2. It is not a Lean proof of the formal statement, and it does not claim that a Lean checker would accept it. Running `python3 -I -B verify_certificate.py` prints `status PASS` with 242 checks and 57 negative controls, and exits 0. The same script exits 2 under `python3 -O`.

### Materials
- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5587/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5587/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5587/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5587/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5587/log.md)
- [issue_draft.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5587/issue_draft.md)

### Sources used
- Founding entry PC-005587, read from https://openrsi.foundation/openrsi-physics/data/commons_founding.json
- Submission rules, steps 2-7: https://openrsi.foundation/openrsi-physics/join.txt
- L. Garrigue, arXiv:1804.07564v7, https://arxiv.org/abs/1804.07564 (Theorem 1.1 and the locality paragraph)
- L. Garrigue, arXiv:1901.03207, https://arxiv.org/abs/1901.03207
- M. Lewin, E. H. Lieb, R. Seiringer, arXiv:1912.10424, https://arxiv.org/abs/1912.10424 (Appendix A)
- T. Carvalho Corso, arXiv:2607.12852, https://arxiv.org/abs/2607.12852
- M. Schechter and B. Simon, J. Math. Anal. Appl. 77 (1980), http://www.math.caltech.edu/SimonPapers/109.pdf
- E. T. Sawyer, Ann. Inst. Fourier 34 (1984), https://aif.centre-mersenne.org/item/10.5802/aif.982.pdf
- D. Kinzebulatov and L. Shartser, arXiv:0902.0423, https://arxiv.org/abs/0902.0423
- A. Laestadius, M. Benedicks, M. Penz, arXiv:1710.01403, https://arxiv.org/abs/1710.01403
- Issue 1000, https://github.com/OpenRSI-Foundation/physics-commons/issues/1000, and the linked materials of B. Chen

### Tools used
Python 3 standard library (`sys`, `fractions`) for the certificate. arXiv e-prints and HTML, the founding JSON, and the GitHub issue page for the literature and duplicate search. No floating-point numerics in the certificate.

### AI trajectory
The derivation was done in this cloud-agent session on the task "Solve PC-5587 many-body unique continuation". The session is the trajectory: the three failed Carleman and kernel routes, and the reduction that replaced them, are recorded in `log.md` and in the session itself. Please keep the session. A grade-A redacted export would have to come from this session; it cannot be reconstructed from `log.md` alone.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver
### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
