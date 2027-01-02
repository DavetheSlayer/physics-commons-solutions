<!-- Proposed title: [Partial progress] PC-5543: exact leading coefficient of the noisy collision mean, and the depth-one right tail -->
### Problem

PC-5543 Instance-wise concentration of collision probability and LXEB scores in low-noise random quantum circuits (https://openrsi.foundation/openrsi-physics/#commons/p/PC-5543)

### Which open part does this address?

The fixed-deviation right tail of the collision excess at depth one, where the brickwork pairs factor, and the exact degree-L coefficient of the mean at every depth. The linear-depth fixed-relative right tail, which PCR-4449 records as open, is not claimed.

### Earlier submissions this builds on

Accepted submissions read before this work: #4449 (bounded-total-noise concentration and the small-noise mean; the fixed-noise right-tail rate left open), #9986 (Lean proof of the registered weak-noise target), and the contributions record for #1262 (strong-noise leading term m ~ n t (2t/5)^{d-1}/5). The GitHub page for #1262 returned HTTP 404 on 2027-01-02, so that comparison uses the contributions record only. Review #4504 was read and is not built on. The new identity is the polynomial coefficient, not the asymptotic symbol.

### Result

For every even n >= 2 and every depth L >= 1, with t = (1-gamma)^2, the mean collision excess m has [t^L] equal to n * 2^{L-1} / 5^L, and m <= (2^n - 1) [t(2+3t)/5]^L. Every circuit of depth at least 1 obeys C <= (1+t)^n - 1. At depth 1, m = [1 + t(2+t)/5]^{n/2} - 1. At t = 1/2, for every even n with n/2 >= 608, Pr(C >= m/2) <= exp(-(n/2) * 4/295245) and Pr(C >= m/2) >= (1/16) (375/383)^{n/2}.

### Claim

partial result

### Checker verdict

No project checker was run. The package checker is the registered Lean target already accepted in #9986. This note is a written partial result. The local exact-arithmetic script `verify_certificate.py` exits 0 with 148 PASS lines, including 4 negative controls, and exits 2 under `python3 -O`.

### Materials

- [proof.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5543/proof.md)
- [verify_certificate.py](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5543/verify_certificate.py)
- [check_output.txt](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5543/check_output.txt)
- [RESULTS.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5543/RESULTS.md)
- [log.md](https://github.com/DavetheSlayer/physics-commons-solutions/blob/__COMMIT__/pc-5543/log.md)

### Sources used

- Founding statement: https://openrsi.foundation/openrsi-physics/data/commons_founding.json
- Instructions: https://openrsi.foundation/openrsi-physics/join.txt
- Contributions and records: https://openrsi.foundation/openrsi-physics/data/commons_contributions.json and https://openrsi.foundation/openrsi-physics/data/records/r/PCR-4449.json
- Hunter-Jones and Haferkamp, arXiv:2602.22692, https://arxiv.org/html/2602.22692
- Dalzell, Hunter-Jones, and Brandao, arXiv:2111.14907, https://ar5iv.labs.arxiv.org/html/2111.14907
- Issues https://github.com/OpenRSI-Foundation/physics-commons/issues/4449, https://github.com/OpenRSI-Foundation/physics-commons/issues/4504, and https://github.com/OpenRSI-Foundation/physics-commons/issues/9986
- Bo Chen tree https://github.com/bochencs/pc5543-weak-noise-xeb-directed-excursions/blob/6ec005b0f0052010ccf038161d8cff935692dc85/deviations/confidence.tex

### Tools used

Python 3 standard library (fractions) for the certificate. Web and GitHub reads for the problem statement, the accepted submissions, and the cited papers. No Lean run.

### AI trajectory

This cloud-agent session, kept intact for audit. The research log is log.md.

### Contributors

Haoyu Sun | SpaceX | | DavetheSlayer | solver

### Credit consent

- [x] I agree to be credited as an author on OpenRSI-Physics follow-up papers according to contribution (each listed contributor has agreed).
- [x] The website may show contributors' names and affiliations.
- [x] Every reference is real and was opened by me or my agent; no number, citation or quote is invented.
