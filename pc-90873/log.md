# Research & Verification Log — Physics Commons PC-90873 (Issue #7236)

- **Date:** 2026-12-25 (America/Chicago, UTC-6)
- **Workflow / Runtime:** `rmpr4-alpha` (`4.0.0-alpha.5`, manifest SHA-256 `daafd06fbc9c2e38e8cfe054d60d728158f5157ac1e3eaf255bfaa9e15e1f627`)
- **Project Directory:** `/workspace/yang-mills/rmpr4/pc90873/`
- **Target Problem:** `PC-90873` (Issue `#7236`): *Do smooth magnetic surfaces survive a generic change of shape?*

## Stage 1 — Problem Intake & RMPR Initialization
- Read full problem specification at `/workspace/yang-mills/rmpr4/pc-90873_problem.md` (114 lines, including all 16 literature references, exact definitions of $\mathcal{D}$, $\mathcal{A}(\Omega)$, $\iota(c)$, $\mathcal{E}$, $\mathcal{E}(P_0, \iota_0)$, Main Task, and Milestones 1–2).
- Verified `rmpr4-alpha` runtime binding (`4.0.0-alpha.5`) and initialized project at `/workspace/yang-mills/rmpr4/pc90873/`.

## Stage 2 — Symbolic & Algebraic Derivation Probes
- **Solov'ev Grad–Shafranov family:** Derived exact closed-form volume $V(c) = \frac{4\pi^2 c}{R_0\sqrt{a_1 a_2}}$, exact squared rotational transform $\iota(c)^2 = \frac{a_1 a_2 R_0^2(R_0^4 - 8c/a_1)}{F_0^2 - 2 a_2 R_0^2 c}$, and exact global shear trichotomy $a_1 a_2 R_0^6 \gtreqless 4 F_0^2$. Identified exact pure-rational sheared benchmarks $(R_0, a_1, a_2, F_0, \delta) = (2, 1, 4, \frac{29}{2}, \frac{7}{8})$ (negative shear, $\iota(0) = \frac{32}{29}$, $\iota(\frac{7}{8}) = \frac{8}{9}$, exact $\iota = 1$ surface at $c_* = \frac{61}{128}$) and $(2, 1, 4, \frac{11}{2}, \frac{7}{8})$ (positive shear, $\iota(0) = \frac{32}{11}$, $\iota(\frac{7}{8}) = 8$), plus zero-shear bifurcation $(2, 1, 4, 8, \frac{7}{8})$ ($\iota \equiv 2$).
- **Cylindrical Newcomb–Suydam linearized MHD ODE:** Derived exact self-adjoint form $(f_+ \xi')' - g_+ \xi = 0$ with $f_+(r) = \frac{r^3 F_{m,n}^2}{k^2 r^2 + m^2}$ and $g_+(r_*) = \frac{2 k^2 r_*^2 p_0'(r_*)}{k^2 r_*^2 + m^2} < 0$. Verified the exact Liouville transformation $W(x) = e^{-x/2}\sqrt{1+h_1(x)}\,\xi(r_* + e^{-x})$ and $Z(x) = e^x W(x)$ yielding $Z'' - 2Z' + (\frac{3}{4} + D_S - q(x))Z = 0$ and the unified monotone energy identity $\frac{d}{dx}(\exp(-C_2 e^{-x})((Z')^2 + (\frac{3}{4} + D_S)Z^2)) \ge 0$, proving $\xi \equiv 0$ for all $C^2$ solutions and all $D_S > 0$ (both Suydam-stable and Suydam-unstable) with zero analyticity assumption.
- **Boozer Pfirsch–Schlüter & Shafranov virial identities:** Verified exact algebraic Boozer energy identity $\int_{T_c} |B|^2\omega_c = 2\pi \Phi'(c)(G(c) + \iota(c)I(c)) > 0$, exact Boozer Pfirsch–Schlüter Fourier identity, and exact Shafranov virial identity $\int_{\Omega_c}(3(p - P(c)) + \frac{1}{2}|B|^2)\,dV = \frac{1}{2}\int_{T_c}|B|^2(x\cdot n)\,dS$ on all three Solov'ev branches with zero residual.

## Stage 3 — Exact Pure-Rational Verification
- Authored `verify_certificate.py` (pure Python 3 stdlib `fractions.Fraction`, zero floats, zero `math` imports, refuses `-O` with exit code `2`).
- Caught and corrected two exact-check issues during development:
  1. Removed `assert "math" not in sys.modules` (since Python 3's `fractions` module imports `math` internally); our script itself imports only `sys`, `time`, and `fractions.Fraction`.
  2. Corrected exact Farey count of coprime resonant pairs $(m, n)$ with $1 \le m \le 20$ and $n/m \in (\frac{1}{5}, 1)$ to `102`, and replaced out-of-range test target $\frac{10}{9} > \frac{32}{29}$ with $\frac{21}{20} \in (1, \frac{11}{10})$.
- Final run: `python3 -I -B verify_certificate.py > check_output.txt` returned `ALL_CHECKS_PASSED` (**29 exact positive checks + 10/10 negative controls**, runtime `0.0016s`); `python3 -O -I -B verify_certificate.py` exited with code `2`.

## Stage 4 — Deliverable Assembly & Audit
- Wrote `proof.md`, `RESULTS.md`, `log.md`, and `issue_draft.md` with full attribution to prior works [1]–[16] and explicit demarcation of open targets (Main Task, Milestone 1, nonlinear Milestone 2).
- Verified clean workspace (no `_scratch/`, temporary `/tmp/probe*.py` removed).

## 2026-12-28 Revision 2 (maintainer review, physics-commons #7985)

- Checked both points independently; both are correct.
- Theorem 2: $\mathcal{R}$ restricted to $n \neq 0$; added the explicit sheared example $B_\theta = r(r - 1/2)$, $B_z = 1 + r^2$ with $\iota_0(1/2) = 0$, $p_0' < 0$, where the rigid shift gives $\xi_{\pm 1, 0} = 1/2$ (verifier T2.7, NC11).
- Theorem 4: separate pressure-interval index $j$ in the slices; example $P = (1-c)^3$ missed by the old family for every $M$ (NC12) and contained in the new one with $j = 4$ (T4.3).
- Removed timing from the verifier; regenerated `check_output.txt` (byte-identical rerun, `-O` exits 2): 31 exact positive checks + 12/12 negative controls.
- Softened "100% rigorous" / "rigorous partial progress" wording in the summaries and issue text.

