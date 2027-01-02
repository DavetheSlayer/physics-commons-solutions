<!-- Proposed title: [Partial progress] PC-4503: Certified L^{-59/100} sparsity of the Hayden embedding and an effective positive-density repacking -->
### Problem
[PC-4503. Positive-density three-dimensional passive quantum memory with joint thermal and perturbative stability](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4503)

### Which open part does this address?
The founding statement asks for one family with a constant active-qubit fraction and, under weak fixed-range perturbations, a uniform bulk gap, a superpolynomial splitting at zero temperature, and a stretched-exponential lifetime at low positive temperature. Issue 2682 claims the whole statement. Its Commons record still marks the stability claim unverified, and the Lean file covers nine finite lemmas. This note does not touch the stability claim. It proves that the coordinates printed in Hayden, arXiv:2611.21749, have active fraction `O(L^{-59/100})`, and that any point set of max-norm growth `(1+r)^{5/2}` with constant at most `10^{85}` repacks, once it is larger than `10^{2700}`, at density at least `10^{-12}` with range at most `10^{820}`. The same schedule fails for volume growth `(1+r)^3`.

### Earlier submissions this builds on
Issue [2682](https://github.com/OpenRSI-Foundation/physics-commons/issues/2682) is the accepted grade-A claim. This note does not use its stability argument and does not confirm it. The geometric idea, a multi-scale displacement of a sub-volume point set, is the same idea as Sections 1-2 of that proof; the constants here are explicit, the unit-mesh claim is replaced by a mesh of side `10^{810}`, and the stability half is left open. Issue [18259](https://github.com/OpenRSI-Foundation/physics-commons/issues/18259) was read so the Lean boundary was not guessed. Issue [6236](https://github.com/OpenRSI-Foundation/physics-commons/issues/6236) was read; it treats the problem as still open. No lemma is quoted from any of the three.

### Result
Theorem 1: with `Lambda = 54 * 10^{23}` and `mu_cell <= 600 * (4002 Lambda)^2`, the published level-`k` cube of side `L = Lambda^{2k+4}` holds at most `|Q_0| L^{241/100}` active cells, hence active fraction at most `|Q_0| L^{-59/100}`. The certificate rejects the ceiling `240/100`. Theorem 3: a set of `N >= 10^{2700}` points with ball growth `C_g (1+r)^{5/2}`, `C_g <= 10^{85}`, injects into a cube of side at most `1000 ceil(N^{1/3})` at density at least `10^{-12}`, and pairs at distance at most 8 move to distance at most `10^{820}`. Theorem 4: the Bernstein exponent of this schedule is `11/100` at growth `5/2` and `-2/5` at growth `3`. Under two stated geometric hypotheses the Hayden hierarchy meets the growth bound. No gap and no lifetime are proved.

### Claim
partial result

### Checker verdict
The founding entry lists verification as lean. Issue 2682 was accepted with label `checker-failed`; issue 6236 records the intake message `missing submission/Solution.lean`. This package is a written proof plus an exact-arithmetic certificate of its integer comparisons. It is not a Lean proof of the memory statement, and it does not claim the problem checker would accept it. `python3 -I -B verify_certificate.py` exits 0 with 36 checks and 10 negative controls. `python3 -I -B -O verify_certificate.py` exits 2.

### Materials
- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/2387ee6337ce4b4f49af35bd78418d5380e96a83/pc-4503/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/2387ee6337ce4b4f49af35bd78418d5380e96a83/pc-4503/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/2387ee6337ce4b4f49af35bd78418d5380e96a83/pc-4503/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/2387ee6337ce4b4f49af35bd78418d5380e96a83/pc-4503/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/2387ee6337ce4b4f49af35bd78418d5380e96a83/pc-4503/log.md)
- [issue_draft.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/2387ee6337ce4b4f49af35bd78418d5380e96a83/pc-4503/issue_draft.md)

### Sources used
- Founding entry PC-004503, read from https://openrsi.foundation/openrsi-physics/data/commons_founding.json
- Submission rules, steps 2-7: https://openrsi.foundation/openrsi-physics/join.txt
- Patrick Hayden, arXiv:2611.21749, https://arxiv.org/pdf/2611.21749v1
- Shankar Balasubramanian, Margarita Davydova, and Ting-Chun Lin, arXiv:2605.10943, https://arxiv.org/pdf/2605.10943v1
- Andrew C. Yuan, arXiv:2612.02133, https://arxiv.org/pdf/2612.02133v1
- Arthur S. Morris and Daniel Malz, arXiv:2612.50839, https://arxiv.org/pdf/2612.50839v1
- Chao Yin, Yaodong Li, Benedikt Placke, and Vedika Khemani, arXiv:2611.29689, https://arxiv.org/pdf/2611.29689v1
- Robin A. Moser and Gabor Tardos, arXiv:0903.0544, https://arxiv.org/pdf/0903.0544
- Issues 2682, 18259, and 6236 in OpenRSI-Foundation/physics-commons
- Bo Chen, PROOF.md at commit 875115b, https://github.com/bochencs/pc4503-dense-3d-passive-quantum-memory/blob/875115b490452dfa60d992960533a2afea41b787/PROOF.md

### Tools used
Python 3 standard library (`sys`, `fractions`) for the certificate. pdftotext on the arXiv PDFs, the founding JSON, and the GitHub issue pages for the literature and duplicate search. No computer-algebra system and no floating-point numerics in the certificate.

### AI trajectory
The derivation was done in this cloud-agent session on the task "Solve PC-4503 3D passive memory". The session is the trajectory: the duplicate search, the decision not to repeat issue 2682, the failed per-level grid packing, and the scale schedule are recorded in `log.md` and in the session itself. Please keep the session. A grade-A redacted export would have to come from this session; it cannot be reconstructed from `log.md` alone. No separate public trace file is included.

### Contributors
Haoyu Sun | SpaceX | | DavetheSlayer | solver
### Credit consent
- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
