# REVISIONS -- PC-91229

## Revision 2 (2026-12-29)

Response to the maintainer review on [issue #12342](https://github.com/OpenRSI-Foundation/physics-commons/issues/12342#issuecomment-8178854654).

1. **Framing and earlier work: weakened.** Credited [Nataliya Polikarpova, #12096](https://github.com/OpenRSI-Foundation/physics-commons/issues/12096), the earlier accepted submission proving $M - 1 \le \ell_{\max}^{\mathrm{crit}}(M) \le 17M$ at order $M$, and [Qingyun Qian, #12075](https://github.com/OpenRSI-Foundation/physics-commons/issues/12075), the earlier submission reporting $36M$. Removed the statements that the general linear-versus-superlinear question remains open and that the Theorem 4 bound is sharp. Theorem 4 is presented as smaller than $17M$ at $M = 4, 5, 6$ (31, 57, 92 versus 68, 85, 102) and weaker for every $M \ge 7$; Theorem 1 settles $M = 3$. The introduction, RESULTS.md and issue body now lead with results not contained in #12096. Theorem 2(2) notes that #12096 uses the same collision factor. The proposed title drops "Sharp" and changes "exact M=3,4 classification" to "exact M=3 classification", because $\ell_{\max}^{\mathrm{crit}}(4)$ is not determined.
2. **Common rotation in Theorem 3(2): fixed.** Added Lemma 3.1. Along the divisor chain, $d_j b_j \equiv \sum_{i<j} z_{j,i} b_i \pmod a$ with centred $|z_{j,i}| \le \lfloor d_i/2 \rfloor$. The corresponding invariant has degree at most $S_j M/a \le M$, where $S_j = d_j + \sum_{i<j}|z_{j,i}| \le a$. Induction along the chain then gives a unique common $k \in \mathbb{Z}/a\mathbb{Z}$. The statement of Theorem 3 is unchanged.

Verification: 15,772 theorem checks + 36 adversarial negative controls = 15,808 exact checks (formerly 15,340 + 30 = 15,370).

## Revision 3 (2026-01-02)

Response to the maintainer review on [issue #12342](https://github.com/OpenRSI-Foundation/physics-commons/issues/12342#issuecomment-8189124604).

1. **Shell partition $(2,1)$: fixed.** The statement that every such configuration is achiral is withdrawn. Reflection through the plane spanned by $v$ and $\hat{u}_1+\hat{u}_2$ swaps $\hat{u}_1$ and $\hat{u}_2$ only when $\hat{u}_1\cdot v=\hat{u}_2\cdot v$. The maintainer's example $\hat{u}_1=(1,0,0)$, $\hat{u}_2=(3/5,4/5,0)$, $v=(2/7,3/7,6/7)$ is a unit triple with $\hat{u}_1\cdot v=2/7\neq 18/35=\hat{u}_2\cdot v$ and $\det=24/35\neq 0$. It agrees with the mirror image $v_3\mapsto -v_3$ on $\hat{u}_1\cdot\hat{u}_2$, $s_1$ and $s_2$, and the two orientations are distinct under $\mathrm{SO}(3)\times S_2$.
2. **Orientation invariant: added.** $\chi=\det(\mu_{1,1}, T^{(2)}(\widehat{U}_1)v, v)=((\hat{u}_2-\hat{u}_1)\cdot v)\det(\hat{u}_1,\hat{u}_2,v)$. The summand $\Psi(x,y,v)=\det(x,(y\cdot v)y,v)$ has separate degrees $1,2,2$, so $\chi$ has correlation order $3$ and cutoff $2$. It vanishes exactly on the achiral configurations, and with the three previous invariants it separates the $\mathrm{SO}(3)\times S_2$-orbits. The conclusion $\ell_{\max}^{\mathrm{crit}}(3)=4$ is unchanged. No title change.

Verification: 15,814 theorem checks + 40 adversarial negative controls = 15,854 exact checks (formerly 15,772 + 36 = 15,808).
