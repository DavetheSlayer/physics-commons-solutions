# RESULTS: PC-91263 (Issue #11300), Partial progress

**Question:** Can an equally spaced Newtonian choreography carry positive masses that are not all equal?
**Verdict:** Partial progress. The question is not decided. We prove four exact theorems, unconditional and valid in every dimension.

1. **Theorem 1 (admissible mass space).** The admissible masses form a cyclic-shift-invariant affine space $A\ni m,\bar m\mathbf 1$. Its difference space $D\ne0$ has zero sum, carries an identically vanishing force field ($F_i[\delta]\equiv0$), and is spanned by real characters over a nonempty symmetric spectrum $S\not\ni0$.
2. **Theorem 2 (pointwise isotropy).** $\sum_{i<j}(\delta_i\delta'_j+\delta_j\delta'_i)/r_{ij}\equiv0$ on $D\times D$. For every $k\in S$: $\sum_{i<j}\cos(2\pi k(j-i)/n)/r_{ij}\equiv0$ and $\sum_{i<j}\omega^{k(i+j)}/r_{ij}\equiv0$. As a consequence, $C_k=\sum_s\cos(2\pi ks/n)/\rho_s$ has zero mean.
3. **Theorem 3 (spectral obstruction, exact characterization).** For every prime $p\mid n$, $\hat\mu$ must vanish at some frequency $k$ with $p\nmid k$. The witness is $\delta_p=\mathbf 1_{H_p\setminus0}-(p-1)e_0$, with $\hat\delta_p(k)=-p[p\nmid k]$. Conversely, $D$ meets the cone $\{\delta_j\ge0,\ j\ne0\}$ exactly when such a $p$ exists, so this is the full strength of the single-extreme-body argument.
   - $n=2,3$ are excluded.
   - $n=4$ is forced to the alternating mode $S=\{2\}$.
   - $n=5$ is forced to a single class.
   - $n=6$ is forced to $S\in\{\{1,5\},\{2,4\},\{3\},\{2,3,4\}\}$.
   - For prime $q$, $2^{(q-1)/2}-2$ of the $2^{(q-1)/2}-1$ classes survive.
   - A full-spectrum mass deviation is impossible for every $n$.
4. **Theorem 4 (conservation-law Fourier gaps).** For $k\in S$ and $m\equiv\pm k\pmod n$, the coefficients $\hat p_m$, $\widehat{(p\wedge\dot p)}_m$, $\widehat{(\tfrac12|\dot p|^2-\bar mV)}_m$ and $\widehat{(\langle p,\ddot p\rangle+\bar mV)}_m$ all vanish. In addition, $\hat C_{k,m}=0$ for $n\mid m$ and $\hat R_{k,m}=0$ for $m\equiv-2k$.

**Certificate:** the standalone stdlib verifier uses exact integers, Fractions and $\mathbb Z[x]/\Phi_n$ cyclotomic arithmetic, with no approximate numbers. It runs **23,692 exact checks** plus **10/10 adversarial negative controls** in about 4 s. Exit codes: `python3 -I -B verify_certificate.py` gives 0, and with `-O` it gives 2 (fail-closed).

**Open:** the surviving spectra for every $n\ge4$, which means the full question. Theorems 1, 2 and the $p$-gap overlap with known observations of Chenciner, Celli, and Bang, Chenciner and Simó, and are restated exactly. Theorem 3 (with its sharpness) and the $L,h,w,C_k,R_k$ gaps are the new contributions offered here.
