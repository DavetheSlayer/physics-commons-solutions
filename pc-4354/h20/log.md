# H20 Work Log (Dec 25, 2026)

1. **Step 1 — Lean Reference Audit (`Solution.lean`, `Hubbard.lean`, `NOTES.md`):**
   - Downloaded `OpenRSI-Foundation/hubbard-2d-lean/H20-pseudospin/Solution.lean` (14,416 lines) to `/tmp/Solution_h20.lean`.
   - Verified `structure Stable`, `exists_stable` (lines 1530–1581), `minimal_of_no_stable` (line 1583), `no_stable` (line 13742), and `hubbard_minimal_pseudospin_from` (line 14414: `U >= 6293/1000, L >= 32`).
   - Key structural finding: in both cases of `exists_stable`, the stable state `v` has `a + b in {7V/8 - 2, 7V/8 - 1}` and satisfies `E' - (U/2)(a+b) <= E_GS(7V/16, 7V/16) - (U/2)(7V/8)`, giving a valid variational grand-canonical energy upper bound `f(v) <= f_var(7/8; U)`.

2. **Step 2 — Systematic Lever Benchmarks (under 880 MiB free RAM, 0 swap):**
   - **Pure $k$-space $2 \times 2$ stability SOCP (`test_kspace_clean.py`, `diag_weak_and_ref.py`):**
     - Immediately proved `min_n > 7/8` for $0 < U \le 0.16205$ ($L = 16$), $0 < U \le 0.36354$ ($L = 32$), $0 < U \le 0.38848$ ($L = 64$).
     - Inspected dual multipliers (`diag_dual_and_wln1.py`): dual multipliers on the sum rules $\mathbb{E}[m_k] = D$ and $\mathbb{E}[q_k] = D$ are identically $0$!
     - Derived the **exact closed-form pointwise bound** $\Phi_{U_0}(\varepsilon_k) = (U_0/16 - \varepsilon_k)^2 / ((U_0/16 - \varepsilon_k)^2 + \frac{63}{256} U_0^2)$, reproducing the Clarabel SOCP optimum to 5+ decimal places with zero SDP and proving monotonicity in $0 < U \le U_0$.
   - **Strong-$U$ $D_4$-blocked SDP tests (`test_d4_fast.py`, `test_d4_scs.py`, `diag_dual_and_wln1.py`):**
     - Implemented 8x faster $D_4$-orbit pair caching on top of `fast_fermion.py`: built `B_A(106) + B_N(446)` (6,504 vars) in 13.15s.
     - Clarabel OOM-killed on blocks $> 45 \times 45$ (confirmed 880 MiB RAM ceiling); SCS solved `B_A(106) + B_N(446)` cleanly to 5-digit primal-dual agreement (`min_n = 0.72740` at $U=4$, `0.76511` at $U=5$).
     - Tested `WLAm(38) + WLN1m(82)` with and without `f(v) <= f_AFHF(7/8; U)` via SCS at $U = 6.0, 6.293, 8.0$: `f_AFHF` did not tighten `min_n` (`0.71228` at $U = 6.293$) because 3-site 5-letter operators from `[H_T, B_A]` remain unconstrained without `|B_N| >= 414+`.

3. **Step 3 — Exact-Rational Certificate & Standalone Verifier:**
   - Proved the 2D monotone trapezoidal lower bound $2 S_L(U_0) \ge I(U_0) - 4/L$ for all even $L \ge 2$.
   - Built `cert_h20.json` and `verify_h20.py` (Python 3 stdlib only, zero floating-point arithmetic, Machin $\pi$ bounds + alternating Taylor bounds on $\cos(j\pi/M)$ + exact integer floor arithmetic).
   - Ran `python3 /workspace/pc4354-h20/verify_h20.py`: verified all 3 regimes ($U \le 0.16, L \ge 16$; $U \le 0.32, L \ge 24$; $U \le 0.36, L \ge 32$) in **5.00 seconds** -> `VERDICT: PROVED`.
