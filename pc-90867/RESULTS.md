# Results Summary — PC-90867

- **Problem:** PC-90867 (`#7220`): *Can the surface code survive every uniform coherent rotation short of the maximal one? Prove or disprove that optimal Pauli decoding succeeds at large distance for each angle $\theta < \pi/4$.*
- **Status:** Partial progress (five theorems on the exact $d \times d$ rotated surface code and optimal Pauli fidelity $P(d, \theta)$; several parts are earlier results, credited below). The full Task and Milestone ($\theta \in [0.15\pi, \pi/4)$) remain open.
- **Revision 2 (2026-12-28):** earlier work credited (L. Eriksson, Zenodo 24644559; Dai et al., arXiv:2611.13098); proof of Theorem 2(2) repaired; the no-go conclusion of Theorem 3(2) replaced by a direct lower bound on $Z^{(1)}_{\mathrm{Ising}}$ and limited to that bound. Point-by-point record: `REVISIONS.md`.

## Earlier results this package re-derives (credited)

- **L. Eriksson**, Zenodo 24644559 (https://zenodo.org/records/24644559): Theorem 2.1 contains Theorem 1(2) and Theorem 5(1); Corollary 2.3 contains the even-$d$ part of Theorem 1(4) in both orientations; Proposition 2.5(b), Eq. (11), contains Theorem 4(1).
- **X.-D. Dai, Z.-Q. Wan, X. Dai, G.-Y. Zhu**, arXiv:2611.13098: Eqs. (21)–(24) contain the parity law (Theorem 1(2)); Eqs. (39)–(41) and Appendix A.6 contain $P(d, \pi/4) = \frac{1}{2}$ for every $d$; Eqs. (25)–(26), (30) and (37)–(38) contain Theorem 5(1) (odd-$d$ unitary recoverability, even-$d$ optimality of Pauli recovery); Eqs. (32)–(34) are coherent-information bounds closely related to Theorem 5(2); Eqs. (42)–(45) contain the complex Ising form of Theorem 2(4); Eqs. (87)–(90) contain the amplitude identity of Theorem 1(3).

## What this package adds (not found in either source)

- An explicit $\mathbb{F}_2$ proof that $B(g,h) = |g \cap h| \bmod 2$ is non-degenerate on $\mathcal{S}_Z$ for odd $d$, and the resulting exact uniform syndrome distribution $p(s) = 2^{-(d^2-1)/2}$ at $\theta = \pi/4$ for odd $d$ (Theorem 1(4)).
- Walsh–Hadamard polymer identities for $\widehat{p}(\alpha)$, $\widehat{\Delta}(\alpha)$ and the interference terms; the closed form $\widehat{\Delta}(0) = (\cos 2\theta)^{d - 2m} (\cos 4\theta)^m$ ($m = \lfloor (d-1)/2 \rfloor$), with $P_{\mathrm{triv}}(d, \pi/8) = \frac{1}{2}$ for $d \ge 3$; the Parseval identity and sandwich $(2P - 1)^2 \le \mathbb{E}_p[r(s)^2] \le 2P - 1$ (Theorem 2(1)–(3)). The proof of Theorem 2(2) was repaired in Revision 2 (row-by-row $\mathbb{F}_2$ independence).
- Cylinder-resummation bound $\sqrt{1 - P(d,\theta)} \le \sum_\alpha (\cos\theta)^{|S_\alpha|-|A_\alpha|} (\sin\theta)^{|A_\alpha|}$, giving $\sqrt{1 - P(d,\theta)} \le (2 e d \sin\theta)^{d/2}$; the near-$\pi/4$ ceiling $P(d, \theta) \le \frac{1}{2} + d^2 \sin(\frac{\pi}{4} - \theta)$ (Theorem 3(1), 3(3)).
- Phase-blind bound $1 - P(d,\theta) \le \frac{1}{2} Z_{\mathrm{Ising}}^{(1)}(\sin 2\theta)$, the identity $\sum_{s,\mu} B_{s,\mu}^2 = Z_{\mathrm{Ising}}^{(0)}(\sin 2\theta)$, and (Revision 2) the direct lower bound $Z_{\mathrm{Ising}}^{(1)}(x) \ge x^d (1 + x^4)^{\lfloor d/2 \rfloor(\lfloor d/2 \rfloor - 1)}$, which shows that for each fixed $\theta \in (0, \pi/4)$ this particular bound becomes trivial for $d \ge d_0(\theta)$ (e.g. $d_0 \le 10$ at $\theta = \arctan(5/12)$). No conclusion is drawn about other phase-dropping arguments (Theorem 3(2)).
- Pure-rational certificates at Pythagorean angles: non-monotonicity in $\theta$ at $d = 3$, non-monotonicity in $d$ at $\theta = \arctan(5/12)$, and both signs of the coherent-vs-incoherent comparison (Theorem 4(2)–(3)).
- The specific form $(2P(d,\theta) - 1)^2 \le I_c(d,\theta) / \ln 2 \le 2P(d,\theta) - 1$ for even $d$ (Theorem 5(2)); its content is close to Dai et al., Eqs. (32)–(34).

## Theorems (as stated in `proof.md`)

1. **Theorem 1** ($\mathbb{F}_2$ structure, parity law, $\pi/4$ reflection symmetry, $\theta = \pi/4$ endpoint dichotomy): stabilizer counts and row-spanning identity; parity law [Eriksson Thm 2.1; Dai et al. Eqs. (21)–(24)]; reflection symmetry [Dai et al. Eq. (90)]; $P(d, \pi/4) = \frac{1}{2}$ for all $d$ [Dai et al. Eqs. (39)–(41)] and $P^{\mathrm{swap}}(d, \pi/4) = 1$ for even $d$ [Eriksson Cor. 2.3], plus the odd-$d$ non-degeneracy proof and exact uniformity (new here).
2. **Theorem 2** (Walsh–Hadamard polymer identities, trivial-decoder law, Parseval sandwich, complex Ising identity [Dai et al. Eqs. (42)–(45)]).
3. **Theorem 3** (cylinder resummation, phase-blind bound and where it becomes trivial, near-$\pi/4$ ceiling).
4. **Theorem 4** ($d = 2$ closed form [Eriksson Prop. 2.5(b)]; rational non-monotonicity and crossover certificates).
5. **Theorem 5** (recovery dichotomy [Eriksson Thm 2.1; Dai et al.]; coherent-information sandwich, closely related to Dai et al. Eqs. (32)–(34)).

## Verification
- Command: `GOMAXPROCS=1 python3 verify_certificate.py > check_output.txt`
- Result: **18/18 positive checks passed**, **15/15 negative controls passed** (`ALL_CHECKS_PASSED`), exact `fractions.Fraction`/integer arithmetic (no floats, no `math` imports, no timing output). Rerun output is byte-identical.
- Optimized-mode guard: `python3 -O verify_certificate.py` exits with code **2**.
- New in Revision 2: `P16` (repaired Theorem 2(2), exact $\mathbb{F}_2$ ranks, $2 \le d \le 9$), `P17` (direct $Z^{(1)}$ lower bound and where the bound becomes trivial), `P18` (exact translations used in the attributions), `N13` (old no-cancellation step false: $f_{3,1} \cap f_{2,2} = \{(2,1)\}$ at $d = 3$), `N14`–`N15` (the superseded no-go inference fails).
