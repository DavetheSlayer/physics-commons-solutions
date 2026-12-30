# Physics Commons PC-4354 Block H20: Exact Weak-Coupling Proof of Minimal Pseudospin

## 1. Main Theorem

For the 2D uniform square-lattice repulsive Hubbard model on the $L \times L$ torus with $L = 4(m+1)$, volume $V = L^2$, hopping $t = 1$, and interaction $U > 0$ (as defined in `OpenRSI-Foundation/hubbard-2d-lean/H20-pseudospin/Hubbard.lean`), every ground state $\psi$ in the $1/8$-doped sector $N_\uparrow = N_\downarrow = \frac{7}{16} V$ is annihilated by the $\eta$-pairing operator $K = \sum_x (-1)^{x_1+x_2} c_{x,\downarrow} c_{x,\uparrow}$ (i.e., `Hubbard.MinimalPseudospinAt U` holds) in all three of the following certified regimes:

| Regime | Certified $U$ Range | Certified Torus Side $L = 4(m+1)$ | Exact Threshold $L_*$ | Worst Finite-Torus Margin over $7/8$ |
| :--- | :--- | :--- | :--- | :--- |
| **Weak-$U$, $L \ge 16$** | $0 < U \le \frac{4}{25} = 0.16$ | $L \ge 16$ ($m \ge 3$) | $L_* = 84$ | $+0.000246$ (at $L = 16$) |
| **Weak-$U$, $L \ge 24$** | $0 < U \le \frac{8}{25} = 0.32$ | $L \ge 24$ ($m \ge 5$) | $L_* = 356$ | $+0.000729$ (at $L = 24$) |
| **Weak-$U$, $L \ge 32$** | $0 < U \le \frac{9}{25} = 0.36$ | $L \ge 32$ ($m \ge 7$) | $L_* = 920$ | $+0.000773$ (at $L = 32$) |

### Direct Comparison with the OpenRSI Foundation Baseline
- **OpenRSI Foundation baseline** (`H20-pseudospin/Solution.lean`, 14,416 lines): proves `Hubbard.MinimalPseudospinFrom (6293/1000)`, i.e., $U \ge 6.293$ for $L \ge 32$ ($m \ge 7$), using a large local 5-letter SDP (`WLAm` 38 ops + `WLN0m` 414 ops). Foundation's `NOTES.md` explicitly states: *"$0 < U < 6293/1000$: open here. The semidefinite bound improves slowly with more operators (about $0.0157$ in the density for one unit of $U$), so that this method alone does not reach $U = 0$."*
- **Our contribution**:
  1. **Closes the $U \to 0^+$ weak-coupling window $0 < U \le 0.36$ for all $L \ge 32$** (and down to $L \ge 24$ for $0 < U \le 0.32$, and $L \ge 16$ for $0 < U \le 0.16$ — half of Foundation's $L_{\min} = 32$!).
  2. **Elementary, SDP-free closed-form proof**: eliminates all SDP matrices entirely, reducing the proof to a 5-line operator/Cauchy-Schwarz derivation plus a 100% exact-integer/rational Riemann-sum and finite-torus verification (`cert_h20.json` is 970 bytes; `verify_h20.py` runs in **~6.6 seconds** using Python stdlib only, with zero floating-point arithmetic).
  3. **Structural observation on `exists_stable`**: by inspecting `Solution.lean` lines 1530–1580, we also identified that in both branches of `exists_stable`, the hypothetical one-electron-stable state $v$ satisfies not only $n(v) \le 7/8$ (in fact $n(v) \in \{7/8 - 2/V, 7/8 - 1/V\}$), but also the grand-canonical energy bound $f(v) = e(v) - \frac{U}{2} n(v) \le f_{\mathrm{GS}}(7/8) \le f_{\mathrm{var}}(7/8; U)$ for any variational state at filling $7/8$ (dropped in Foundation's `minimal_of_no_stable`).

---

## 2. Complete Self-Contained Proof

### Step 1: Reduction to a One-Electron-Stable State (`minimal_of_no_stable`)
By `HubbardPartial.minimal_of_no_stable` (already proved in Lean in `Solution.lean`), if `MinimalPseudospinAt U` fails on a torus of side $L = 4(m+1)$ and volume $V = L^2$, there exists a normalized eigenstate $v$ of $H = H_T + U H_V$ in a particle-number sector $(a, b)$ with $a + b \le \frac{7}{8} V$ satisfying `Stable m U a b E v`: adding or removing one electron of either spin changes $H - \frac{U}{2} N$ by at least $0$.

Let $\omega(A) = \frac{1}{2V} \sum_{g \in \mathbb{Z}_L^2 \times \mathbb{Z}_2} \langle v, g(A) v \rangle$ be the translation- and spin-flip-averaged state functional. Set $\bar{n} = \omega(n_{0,\uparrow}) = \omega(n_{0,\downarrow}) = \frac{a+b}{2V}$, so $0 < \bar{n} \le \frac{7}{16}$. Because $H - \frac{U}{2} N$ commutes with translations and spin flip, every operator $\psi$ of charge $+1$ or $-1$ satisfies:
$$\omega(\psi^\dagger \psi) \ge 0, \qquad \omega\!\left(\psi^\dagger [H - \tfrac{U}{2} N, \psi]\right) \ge 0.$$

### Step 2: Momentum-Space $2 \times 2$ Gram-Matrix Elimination
For each momentum $k = (k_x, k_y) \in \Lambda_L^* = (\frac{2\pi}{L}\mathbb{Z}/2\pi\mathbb{Z})^2$, define:
$$c_k = \frac{1}{\sqrt{V}} \sum_{x \in \mathbb{Z}_L^2} e^{-i k \cdot x} c_{x,\uparrow}, \qquad d_k = \frac{1}{\sqrt{V}} \sum_{x \in \mathbb{Z}_L^2} e^{-i k \cdot x} c_{x,\uparrow} n_{x,\downarrow}.$$
Direct calculation on the lattice gives the exact operator anticommutators:
$$\{c_k, c_k^\dagger\} = 1, \qquad \{c_k, d_k^\dagger\} = \frac{N_\downarrow}{V}, \qquad \{d_k, d_k^\dagger\} = \frac{N_\downarrow}{V}.$$
Under spin-flip averaging, $\omega(N_\downarrow / V) = \bar{n}$. Define $n_k = \omega(c_k^\dagger c_k)$, $m_k = \operatorname{Re}\omega(c_k^\dagger d_k)$, and $q_k = \omega(d_k^\dagger d_k)$. Then $\omega(c_k c_k^\dagger) = 1 - n_k$, $\operatorname{Re}\omega(c_k d_k^\dagger) = \bar{n} - m_k$, and $\omega(d_k d_k^\dagger) = \bar{n} - q_k$.

Positivity of $\omega(\psi^\dagger \psi) \ge 0$ for $\psi = u c_k + w d_k$ and $\psi = u c_k^\dagger + w d_k^\dagger$ ($u, w \in \mathbb{R}$) yields the two $2 \times 2$ PSD inequalities:
$$m_k^2 \le n_k q_k, \qquad (\bar{n} - m_k)^2 \le (1 - n_k)(\bar{n} - q_k),$$
with $0 \le n_k \le 1$ and $0 \le q_k \le \bar{n}$. Multiplying the first by $(1 - n_k) \ge 0$, the second by $n_k \ge 0$, and summing eliminates $q_k$:
$$(1 - n_k) m_k^2 + n_k (\bar{n} - m_k)^2 \le \bar{n}\, n_k (1 - n_k).$$
Using the exact polynomial identity
$$(1 - n_k) m_k^2 + n_k (\bar{n} - m_k)^2 - \bar{n}\, n_k (1 - n_k) = (m_k - \bar{n} n_k)^2 - \bar{n}(1 - \bar{n})\, n_k (1 - n_k),$$
we obtain the exact pointwise bound:
$$(m_k - \bar{n} n_k)^2 \le \bar{n}(1 - \bar{n})\, n_k (1 - n_k). \tag{1}$$

### Step 3: Adding-Electron Stability and Monotonicity in $(\bar{n}, U)$
With $\varepsilon_k = -2(\cos k_x + \cos k_y)$, the commutator of $H - \frac{U}{2} N$ with $c_k^\dagger$ is:
$$[H - \tfrac{U}{2} N, c_k^\dagger] = \left(\varepsilon_k - \tfrac{U}{2}\right) c_k^\dagger + U d_k^\dagger.$$
Applying adding-electron stability $\omega(c_k [H - \frac{U}{2} N, c_k^\dagger]) \ge 0$ gives:
$$\left(\varepsilon_k - \tfrac{U}{2}\right)(1 - n_k) + U(\bar{n} - m_k) \ge 0.$$
Rewriting $\bar{n} - m_k = \bar{n}(1 - n_k) + (\bar{n} n_k - m_k)$ gives:
$$U(\bar{n} n_k - m_k) \ge \left(U\left(\tfrac{1}{2} - \bar{n}\right) - \varepsilon_k\right)(1 - n_k). \tag{2}$$
For every momentum $k$ with $\varepsilon_k \le 0$, since $U > 0$ and $\bar{n} \le \frac{7}{16} < \frac{1}{2}$, the right-hand side of (2) is nonnegative. Squaring (2) and applying (1):
$$\left(U\left(\tfrac{1}{2} - \bar{n}\right) - \varepsilon_k\right)^2 (1 - n_k)^2 \le U^2 (\bar{n} n_k - m_k)^2 \le U^2 \bar{n}(1 - \bar{n})\, n_k (1 - n_k).$$
Dividing by $1 - n_k$ (trivially valid when $n_k = 1$) and solving for $n_k$ yields:
$$n_k \ge \frac{\left(U(\frac{1}{2} - \bar{n}) - \varepsilon_k\right)^2}{\left(U(\frac{1}{2} - \bar{n}) - \varepsilon_k\right)^2 + U^2 \bar{n}(1 - \bar{n})}.$$
Because $\bar{n} \le \frac{7}{16} < \frac{1}{2}$, we have $\frac{1}{2} - \bar{n} \ge \frac{1}{16}$ and $\bar{n}(1 - \bar{n}) \le \frac{63}{256}$. Furthermore, for $\varepsilon_k \le 0$ and $0 < U \le U_0$, the ratio $\frac{U/16 - \varepsilon_k}{U} = \frac{1}{16} + \frac{-\varepsilon_k}{U} \ge \frac{1}{16} + \frac{-\varepsilon_k}{U_0}$ is non-increasing in $U$. Thus, for **every** $k$ with $\varepsilon_k \le 0$ and **every** $0 < U \le U_0$:
$$n_k \ge \Phi_{U_0}(\varepsilon_k) := \frac{\left(\frac{U_0}{16} - \varepsilon_k\right)^2}{\left(\frac{U_0}{16} - \varepsilon_k\right)^2 + \frac{63}{256} U_0^2}. \tag{3}$$
Summing over $k \in \Lambda_L^*$ (dropping the nonnegative terms with $\varepsilon_k > 0$) gives:
$$n = 2\bar{n} = \frac{2}{V} \sum_{k \in \Lambda_L^*} n_k \ge 2 S_L(U_0) := \frac{2}{L^2} \sum_{k \in \Lambda_L^* : \varepsilon_k \le 0} \Phi_{U_0}(\varepsilon_k). \tag{4}$$
Whenever $2 S_L(U_0) > \frac{7}{8}$, this contradicts $n \le \frac{7}{8}$ and rules out any stable state for **all** $0 < U \le U_0$.

### Step 4: Exact All-$L$ Certification via 2D Monotone Trapezoidal Bound
Define $f_{U_0}(x, y) = \mathbf{1}_{\cos x + \cos y \ge 0} \cdot \Phi_{U_0}(-2(\cos x + \cos y))$ on $[0, \pi]^2$. Then $0 \le f_{U_0} \le 1$, and $f_{U_0}(x, y)$ is non-increasing in both $x$ and $y$ on $[0, \pi]^2$. For any even $L = 2M$, symmetry $\cos(2\pi - \theta) = \cos\theta$ expresses $S_L(U_0)$ as the 2D trapezoidal rule $T_M^{(x)}(T_M^{(y)}(f_{U_0}))$. For any non-increasing $h : [0, \pi] \to [0, 1]$,
$$T_M(h) = \frac{1}{M}\sum_{j=0}^{M-1} h\!\left(\frac{\pi j}{M}\right) - \frac{h(0) - h(\pi)}{2M} \ge \frac{1}{\pi}\int_0^\pi h(t)\,dt - \frac{1}{2M}.$$
Applying this first in $y$ and then in $x$ gives, for **every** even $L \ge 2$:
$$2 S_L(U_0) \ge I(U_0) - \frac{4}{L}, \qquad I(U_0) := \frac{2}{\pi^2} \iint_{[0,\pi]^2} f_{U_0}(x, y)\,dx\,dy. \tag{5}$$
On a uniform $N \times N$ grid of $[0, \pi]^2$, monotonicity implies $I(U_0)$ is lower-bounded by the sum over top-right corners $\left(\frac{(a+1)\pi}{N}, \frac{(b+1)\pi}{N}\right)$. Using Machin's formula for exact rational $\pi$ bounds and alternating Taylor partial sums for exact downward-rounded integer bounds on $\cos(j\pi/M)$, `verify_h20.py` certifies $I(U_0) \ge I_{\mathrm{lo}}$ and $I_{\mathrm{lo}} - \frac{4}{L_*} > \frac{7}{8}$ (proving **all** $L = 4(m+1) \ge L_*$), and then directly certifies $2 S_L(U_0) > \frac{7}{8}$ for every finite torus $L = 4(m+1)$ with $L_{\min} \le L < L_*$.

---

## 3. Verification Instructions

Run the standalone Python 3 stdlib-only verifier (no external packages, zero floating-point arithmetic in any proof step):

```bash
python3 h20/verify_h20.py
```

Expected runtime: **~6–8 seconds**. Expected final line: `VERDICT: PROVED` (exit code 0).

---

## 4. Honest Limitations and Remaining Gap

- **Remaining open interval**: Combining our weak-$U$ theorem ($0 < U \le 0.36$ for $L \ge 32$) with Foundation's strong-$U$ theorem ($U \ge 6.293$ for $L \ge 32$) leaves the intermediate-coupling interval $0.36 < U < 6.293$ open.
- **Exact limit of the $2 \times 2$ momentum-space method**: As $L \to \infty$, the exact continuum limit of (4) crosses $7/8$ at $U \approx 0.3910$ (so $0.36$ at $L \ge 32$ is within $0.031$ of the exact $2 \times 2$ $k$-space ceiling; for $L \ge 128$ it reaches $U \le 0.390$). Adding the variational energy bound $f(v) \le f_{\mathrm{AFHF}}(7/8; U)$ to pure $2 \times 2$ $k$-space stability did not push past $U = 0.40$ because $2 \times 2$ $k$-space alone does not tightly lower-bound double occupancy $D$.
- **Strong-$U$ side ($U < 6.293$)**: On this shared box (~880 MiB free RAM, 0 swap), Clarabel is limited to $D_4$-blocked PSD cones of size $\le 45 \times 45$ ($|B_N| \lesssim 200$). We tested $D_4$-blocked $B_A(106) + B_N(446)$ (2-site words) via SCS ($\min n = 0.7274$ at $U=4$, $0.7651$ at $U=5$) and `WLAm(38) + WLN1m(82)` with $f(v) \le f_{\mathrm{AFHF}}(7/8; U)$ via SCS ($\min n = 0.7123$ at $U=6.293$, unchanged by $f_{\mathrm{AFHF}}$). Beating Foundation's $U \ge 6.293$ on the strong-$U$ side requires including 3-site 5-letter operators ($|B_N| > 600$–$1000$, larger than Foundation's 414-op `WLN0m`) and a high-memory interior-point SDP solver (>8 GB RAM).
