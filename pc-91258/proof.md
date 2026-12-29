# PC-91258: Exact Support-Function Curvature Rigidity and Pure-Rational Finite-Amplitude Certificates for Coexisting $1/4$ and $3/4$ Magnetic Billiard Families on Centrally Symmetric Tables

**Revision 2 (2026-12-29).** This revision answers the review of issue #12178. (i) Central symmetry is now an explicit hypothesis (CS) of every theorem and of the issue claim; we do not claim that coexistence forces it. (ii) The angle argument is now written out in Section 1 (definition of $z$, perpendicular pairing, equality contacts, $D \ge ab$, the radial step rule and the monotonicity lemma), with each ingredient either proved here or cited to the section of Zhang and Cui's analysis linked from issue #11259 where it appears. (iii) The former Theorem 2(b) (near-threshold exclusion $a \to 1^-$), the former Theorem 3 (flat-table exclusion $b/a \to 0$) and the former Corollary (all-field uniform near-disk rigidity) are **withdrawn**; they are kept in Sections 4 and 5 only as clearly labelled unproved sketches. See `REVISIONS.md`.

## 1. Problem Setup, Hypotheses and the Angle Argument

Following M. Bialy (arXiv:2610.33782v2, Section 14, Question 1) and the statement of PC-91258 (issue #11259), let $\gamma \subset \mathbb{R}^2$ be a smooth ($C^\infty$) strictly convex closed curve, **centrally symmetric about a point $O$** (we place $O$ at the origin), in a uniform magnetic field with Larmor radius normalized to $R = 1$, satisfying the weak-field condition $0 < \rho(\alpha) < 1$ for its radius of curvature. We ask whether $\gamma$ can simultaneously admit essential invariant circles of $4$-periodic magnetic billiard states of rotation numbers $1/4$ and $3/4$ without being a circle.

**Standing hypotheses.** Throughout, "coexisting table" means a table with all of the following properties: (CS) $\gamma$ is centrally symmetric about $O$; (W) $\gamma$ is $C^\infty$, strictly convex, with $0 < \rho < 1$; (Co) both invariant circles exist at the same field. Hypothesis (CS) is part of the PC-91258 statement. We do **not** prove that coexistence forces central symmetry: the antipodal structure below (Lemma 1.1) is derived from (CS), and without (CS) none of the results of this package is claimed.

**Sources for the ingredients.** Lemmas 1.1-1.4, the admissibility condition (1.3) and the near-disk theorem quoted in Remark 1.9 are due to X. Zhang and Z. Cui, *Can both magnetic fours coexist?*, the analysis linked from issue #11259, text version at the pinned commit [proof.md @ 62808fe](https://github.com/DelicateNorman/opposite-magnetic-fours/blob/62808fe93499d533763b2603ecbd2ea0f34c9a86/proof.md). That document is organized by section headings without numbers; we cite it by its section headings, in quotation marks. Lemmas 1.5-1.7 are also stated there; we give complete proofs of them here.

### 1.1. Polar notation and the angle variable $z$

Write $r(\theta)$ for the polar radius of $\gamma$ about $O$, $a := \max_\theta r(\theta)$, $b := \min_\theta r(\theta)$, so $0 < b \le a$; a circle is $a = b$. Let
$$H(u) := \arcsin\!\left(\frac{\sqrt{u}}{2}\right) + \frac{1}{4}\sqrt{u(4 - u)} \quad (0 \le u \le 4), \qquad H'(u) = \frac{\sqrt{4 - u}}{4\sqrt{u}} > 0 .$$

**Definition of $z$** (Zhang and Cui, section "Two envelopes of the same shape"). Take two boundary points $A$ and $B$ at polar angles $\theta$ and $\theta + \pi/2 + z$ with $|z| < \pi/2$; thus $z$ is the signed deviation of the angle $\angle AOB$ from a right angle. Put $x = |A| = r(\theta)$, $y = |B| = r(\theta + \pi/2 + z)$ and
$$s = x^2 + y^2, \qquad w = 2xy\sin z, \qquad D = xy\cos z, \qquad S = H(s + w) + H(s - w), \qquad F_\pm(x, y, z) := S \pm D .$$
Since $A \cdot B = -xy\sin z$ and $A \times B := (JA)\cdot B = xy\cos z$ ($J$ = rotation by $+\pi/2$), we have $|A - B|^2 = s + w$, $|A + B|^2 = s - w$. Both $F_\pm$ are even in $z$, so from Lemma 1.6 on (and in `verify_certificate.py`) $z$ denotes the **absolute** deviation $|z| \in [0, \pi/2)$, exactly as in the verifier, which compares the points at polar angles $\theta$ and $\theta + \pi/2 \pm z$.

**Four-step competitors.** With the magnetic chord action $L(A, B) = H(|B - A|^2) - \frac{1}{2}A \times B$ (Zhang and Cui, section "The magnetic action"), a direct computation gives
$$L(A,B) + L(B,-A) + L(-A,-B) + L(-B,A) = 2H(s+w) + 2H(s-w) - 2D = 2F_-(x,y,z),$$
$$L(A,-B) + L(-B,-A) + L(-A,B) + L(B,A) = 2F_+(x,y,z),$$
and the closed polygons $A, B, -A, -B$ and $A, -B, -A, B$ have lift increments of one and three perimeters respectively (same section "Two envelopes of the same shape"). The two polygons are closed because of (CS).

### 1.2. Envelope inequalities, contacts and constants (cited)

**Lemma 1.1 (antipodal itinerary; uses (CS)).** On each of the two invariant circles, the orbit through a boundary point $A$ is $A, Q, -A, -Q$ for some $Q$ (depending on the circle). *Source:* Zhang and Cui, section "Why antipodes must occur": every orbit on a four-periodic invariant graph maximizes the four-step action (section "Global comparison from one circle", based on Birkhoff's graph theorem for the monotone twist map established in sections "Orientation and twist" and "The magnetic action"), which makes the four-periodic graph with given turn number unique; the half-turn commutes with the magnetic billiard map **because of (CS)**, so it preserves each graph, and the resulting increasing involution $f^2(s) - jP_0/2$ is the identity.

**Lemma 1.2 (envelope inequalities and equality contacts).** For a coexisting table there are constants $C_+$ and $C_-$ such that $F_\pm(x, y, z) \le C_\pm$ for every pair $A, B$ as in Section 1.1. For every boundary point $A$ there is a point $B$ with $F_-(x, y, z) = C_-$ (a *minus contact*) and a possibly different point $B$ with $F_+(x, y, z) = C_+$ (a *plus contact*). *Source:* Zhang and Cui, section "Two envelopes of the same shape", from the four-step action inequality of section "Global comparison from one circle" applied to the competitors of Section 1.1. Equality holds on the graph orbits: by Lemma 1.1, $B = Q$ on the $1/4$ circle gives the minus contact, and $B = -Q$ (the negative of the actual next vertex) on the $3/4$ circle gives the plus contact. No relation between the two contact maps is asserted.

**Lemma 1.3 (perpendicular pairing at extrema).** If $r'(\theta) = 0$ at $A$, then on both circles the next vertex $Q$ lies on a ray perpendicular to $OA$ and is itself a critical point of $r$; in particular the partners of $A$ in both contacts of Lemma 1.2 have $z = 0$. *Source:* Zhang and Cui, section "Perpendicular partners at extrema". Outline: with outgoing angles $d, e$ at $A, Q$, the flight centres at $A$ are $A - \cos d\,n_A \pm \sin d\,v_A$; the following centre at $A$ is the preceding centre at $Q$, and by Lemma 1.1 the preceding centre at $A$ is the negative of the following centre at $Q$; adding and subtracting gives
$$A - \cos d\, n_A = \sin e\, v_Q, \qquad Q - \cos e\, n_Q = -\sin d\, v_A .$$
If $r'(\theta) = 0$ then $A \parallel n_A$, and $\sin e > 0$ forces $n_A \perp n_Q$; the second relation then gives $Q \parallel n_Q$.

**Lemma 1.4 (the constants).** For a noncircular coexisting table, both $a$ and $b$ are critical radii, they are paired perpendicularly, there are no other critical values, and
$$C_\pm = 2H(a^2 + b^2) \pm ab .$$
*Source:* Zhang and Cui, section "Fixing the two constants". Proof: at a critical radius $x$ with perpendicular partner $y$ (Lemma 1.3), both contacts are attained at $z = 0$, so $C_\pm = 2H(x^2 + y^2) \pm xy$; since $H$ is strictly increasing these two numbers determine $x^2 + y^2$ and $xy$, hence the unordered pair $\{x, y\}$, which must be $\{a, b\}$ when $a \ne b$. Consequently a minimum of $r$ is followed, after polar angle exactly $\pi/2$, by a maximum.

**(1.3) Admissibility.** A noncircular coexisting table satisfies $a^2 + (1 - b)^2 < 1$, i.e. $a^2 + b^2 < 2b$. *Source:* Zhang and Cui, sections "The short arc is the flight" (the unit disk internally tangent at any boundary point contains the table, strictly away from the contact point) and "Fixing the two constants" (apply it at the minimum, whose perpendicular maximum lies at distance $\sqrt{a^2 + (1-b)^2}$ from the centre of that disk). This is a necessary condition; we do not claim it is sharp.

### 1.3. The step ingredients (proved here)

**Lemma 1.5 ($D \ge ab$ at plus contacts).** At every plus contact, $D = xy\cos z \ge ab$ and $S \le 2H(a^2 + b^2)$. (Stated in Zhang and Cui, section "Fixing the two constants".)

*Proof.* At a plus contact $F_+ = C_+$, and $F_- \le C_-$ by Lemma 1.2. Subtracting, $2D = F_+ - F_- \ge C_+ - C_- = 2ab$ by Lemma 1.4. Adding, $2S = F_+ + F_- \le C_+ + C_- = 4H(a^2 + b^2)$. $\square$

**Lemma 1.6 (radial step rule).** Let $x(t) := \sqrt{(1 - t)b^2 + t a^2}$ for $t \in [0, 1]$ and fix $0 = t_0 < t_1 < \dots < t_K = 1$ and costs $d_0, \dots, d_{K-1} > 0$. Suppose that for each $k$, with $x = x(t_k)$ and $v = x(t_{k+1})$, every $(y, z)$ with
$$y \in [b, a], \quad 0 \le z < \pi/2, \quad xy\cos z \ge ab, \quad F_+(x, y, z) = C_+$$
(for $k = 0$ only $(y, z) = (a, 0)$) satisfies $z + d_k < \pi/2$ and $F_-(v, y, u) > C_-$ for all $u \in [0, z + d_k]$. If $\sum_k d_k > \pi/2$, then no noncircular coexisting table has these values of $a, b$. (Stated in Zhang and Cui, section "A test away from the disk".)

*Proof.* Rotate so that $r(0) = b$; by Lemma 1.4, $r(\pi/2) = a$. Let $\theta_k$ be the first angle in $[0, \pi/2]$ with $r(\theta_k) = x(t_k)$; by continuity these exist and $0 = \theta_0 < \theta_1 < \dots < \theta_K \le \pi/2$ (no monotonicity of $r$ is needed). Fix $k$, let $A$ be the point at angle $\theta_k$ (radius $x = x(t_k)$) and let $B$ be a plus-contact partner of $A$ (Lemma 1.2), at angle $\theta_k + \pi/2 + z_s$ with $|z_s| < \pi/2$, radius $y \in [b, a]$; put $z = |z_s|$. By Lemma 1.5, $xy\cos z \ge ab$; for $k = 0$, Lemma 1.3 gives $(y, z) = (a, 0)$. Suppose $\theta_{k+1} - \theta_k \le d_k$. The point $A'$ at angle $\theta_{k+1}$ has radius $v = x(t_{k+1})$, and the angle from $A'$ to $B$ is $\pi/2 + z'$ with $z' = z_s - (\theta_{k+1} - \theta_k)$, so $u := |z'| \le z + d_k < \pi/2$. Lemma 1.2 applied to the pair $(A', B)$ gives $F_-(v, y, u) \le C_-$, contradicting the hypothesis. Hence $\theta_{k+1} - \theta_k > d_k$ for every $k$, and $\pi/2 \ge \theta_K > \sum_k d_k > \pi/2$, a contradiction. $\square$

**Lemma 1.7 (monotonicity lemma).** Fix $x, y > 0$ and $0 \le U < \pi/2$ with $s = x^2 + y^2 < 4$ and $s + 2xy \le 4$. If
$$4(2 - s)^2 (xy\cos U)^2 > s(4 - s)(x^2 - y^2)^2,$$
then $u \mapsto F_-(x, y, u)$ is strictly decreasing on $[0, U]$. (Stated in Zhang and Cui, section "One endpoint can suffice".)

*Proof.* Write $q_\pm = s \pm w$ with $w = 2xy\sin u$, $N = \sqrt{q_- q_+}$ and $M = \sqrt{(4 - q_-)q_+} + \sqrt{(4 - q_+)q_-}$. Since $(4 - q_-)q_+ - (4 - q_+)q_- = 4(q_+ - q_-) = 8w$, rationalizing gives $H'(q_-) - H'(q_+) = \frac{\sqrt{(4-q_-)q_+} - \sqrt{(4-q_+)q_-}}{4N} = \frac{2w}{MN}$. With $dq_\pm/du = \pm 2xy\cos u$ and $dD/du = -xy\sin u = -w/2$,
$$\frac{d}{du}F_-(x, y, u) = -2xy\cos u\,\bigl(H'(q_-) - H'(q_+)\bigr) + \frac{w}{2} = \frac{w}{2}\Bigl(1 - \frac{8xy\cos u}{MN}\Bigr).$$
For $u \in (0, U]$ we have $w > 0$, so it suffices that $8xy\cos u > MN$. By Cauchy-Schwarz (equivalently $(\alpha\delta - \gamma\beta)^2 \ge 0$ with $\alpha = 4 - q_-$, $\beta = q_+$, $\gamma = 4 - q_+$, $\delta = q_-$), $M^2 \le (8 - 2s)(2s) = 4s(4 - s)$, and $N^2 = s^2 - w^2 = (x^2 - y^2)^2 + 4c^2$ with $c := xy\cos u$. Hence $M^2N^2 \le 4s(4 - s)\bigl((x^2 - y^2)^2 + 4c^2\bigr)$, and $64c^2 > M^2N^2$ follows from $16c^2 - 4s(4-s)c^2 = 4(2 - s)^2 c^2 > s(4-s)(x^2 - y^2)^2$, which holds because $c \ge xy\cos U$ for $u \le U$. $\square$

**Lemma 1.8 (corner monotonicity of $C_\pm$).** On the admissible region $a^2 + b^2 < 2b$, $C_\pm(a, b) = 2H(a^2 + b^2) \pm ab$ is strictly increasing in $a$ and in $b$.

*Proof.* With $u = a^2 + b^2$, $\partial_b C_- = b\sqrt{(4 - u)/u} - a > 0 \iff 4b^2 > u^2 \iff 2b > a^2 + b^2$, and $\partial_a C_- = a\sqrt{(4-u)/u} - b > 0 \iff 2a > a^2 + b^2$, which follows since $a \ge b$; the $C_+$ derivatives are positive termwise. $\square$

**Remark 1.9 (the near-disk theorem is Zhang and Cui's).** For every $0 < a_0 < 1$ there is $\eta > 0$ such that a coexisting table with $a \le a_0$ and $a/b < 1 + \eta$ is a disk. This theorem and its proof are due to Zhang and Cui (sections "Relative roundness" through "The angular contradiction"); it is not a result of this package. Their constants are not uniform as $a_0 \to 1$: the coefficient $1 - \tau$, with $\tau \le \tau_0 = a_0/\sqrt{2 - a_0^2}$, degenerates (their section "Limits of the argument"). The uniform version that this package previously claimed as a Corollary needed the withdrawn former Theorem 2(b); see Section 4.

---

## 2. Theorem 1: Exact Support-Function System, Elimination of Flat Extrema, Field-Independent Curvature Rigidity, and Third-Order Symmetry

**Theorem 1.** *Let $\gamma$ be any $C^\infty$ ($C^2$ for parts (a)-(c), $C^3$ for part (d)) strictly convex noncircular magnetic billiard table, centrally symmetric about $O$ (hypothesis (CS)), with $0 < \rho < 1$, admitting both $1/4$ and $3/4$ invariant four-impact families, with $\pi$-periodic support function $h(\alpha)$ and extrema $0 < b < a < 1$. Then:*

*(a) **(Exact support-function system and branch-common elimination identity).** Write $A(\alpha) = h(\alpha)n(\alpha) + h'(\alpha)v(\alpha)$ with outward unit normal $n(\alpha) = (\cos\alpha, \sin\alpha)$ and unit tangent $v(\alpha) = (-\sin\alpha, \cos\alpha)$. For the $1/4$ branch with consecutive impact angle $\beta_+(\alpha)$ ($\phi_+ = \beta_+ - \alpha \in (0, \pi)$) and half-flight angles $(d_+, e_+)$, and for the $3/4$ branch with reflected impact angle $\tilde\beta_-(\alpha) = \beta_-(\alpha) - \pi$ ($\tilde\phi_- = \tilde\beta_- - \alpha \in (0, \pi)$) and half-flight angles $(d_-, e_-)$:*
$$h(\alpha) = \cos d_+ - \sin e_+\sin\phi_+, \quad h'(\alpha) = \sin e_+\cos\phi_+, \quad h(\beta_+) = \cos e_+ - \sin d_+\sin\phi_+, \quad h'(\beta_+) = -\sin d_+\cos\phi_+,$$
$$h(\alpha) = \cos d_- + \sin e_-\sin\tilde\phi_-, \quad h'(\alpha) = -\sin e_-\cos\tilde\phi_-, \quad h(\tilde\beta_-) = \cos e_- + \sin d_-\sin\tilde\phi_-, \quad h'(\tilde\beta_-) = \sin d_-\cos\tilde\phi_-.$$
*Eliminating $(d, e)$ from either branch yields the exact branch-common algebraic identity*
$$\bigl(h(\alpha)^2 - h'(\alpha)^2 - h(\beta)^2 + h'(\beta)^2\bigr)\cos\phi + 2\bigl(h(\alpha)h'(\alpha) + h(\beta)h'(\beta)\bigr)\sin\phi = 0,$$
*holding simultaneously for $(\beta, \phi) = (\beta_+, \phi_+)$ and $(\beta, \phi) = (\tilde\beta_-, \tilde\phi_-)$.*

*(b) **(Exact critical-point duality and elimination of flat extrema).** At every critical point $\alpha_0$ where $h(\alpha_0) = b$ and $h(\alpha_0 + \pi/2) = a$, set $Q := \sqrt{\frac{4 - a^2 - b^2}{a^2 + b^2}} > 0$. Then*
$$\sin d_+ = \frac{bQ - a}{2}, \quad \cos d_+ = \frac{aQ + b}{2}, \quad \sin e_+ = \frac{aQ - b}{2}, \quad \cos e_+ = \frac{bQ + a}{2},$$
*and the $3/4$ branch satisfies the exact duality $\sin d_- = \cos e_+$, $\cos d_- = -\sin e_+$, $\sin e_- = \cos d_+$, $\cos e_- = -\sin d_+$. Moreover, $h''(\alpha_0) \neq 0$ and $h''(\alpha_0 + \pi/2) \neq 0$ for every $C^2$ table of this class (no real-analyticity assumption is used).*

*(c) **(Field-independent critical-point curvature rigidity).** At every critical point $\alpha_0$ with $h(\alpha_0) = b$ and $h(\alpha_0 + \pi/2) = a$, the magnetic field parameter $Q$ cancels identically:*
$$h''(\alpha_0) = \frac{a^2 - b^2}{2b}, \qquad h''(\alpha_0 + \pi/2) = -\frac{a^2 - b^2}{2a}, \qquad \rho(\alpha_0) = \frac{a^2 + b^2}{2b}, \qquad \rho(\alpha_0 + \pi/2) = \frac{a^2 + b^2}{2a},$$
*and in polar coordinates $r''(\theta_0) = b\frac{a^2 - b^2}{a^2 + b^2}$, $r''(\theta_0 + \pi/2) = -a\frac{a^2 - b^2}{a^2 + b^2}$. Furthermore, $0 < \beta_+'(\alpha_0) = 1 - \frac{a^2 - b^2}{2b\sin e_+} < 1 < \tilde\beta_-'(\alpha_0) = 1 + \frac{a^2 - b^2}{2b\cos d_+}$, with $\beta_+'(\alpha_0) > 0 \iff \rho(\alpha_0) < 1 \iff a^2 + (1 - b)^2 < 1$.*

*(d) **(Third-order symmetry and finiteness of extrema).** At every critical point $\alpha_0$, $h^{(3)}(\alpha_0) = h^{(3)}(\alpha_0 + \pi/2) = 0$ and $\beta_+''(\alpha_0) = \tilde\beta_-''(\alpha_0) = 0$. Hence every extremum is isolated and nondegenerate, and $\gamma$ has exactly $4m$ extrema for some odd integer $m \ge 1$.*

*Attribution.* The two flight-center relations behind part (a), the perpendicular pairing used in parts (b)-(d), and the constants $C_\pm$ are due to Zhang and Cui (Lemmas 1.1-1.4 below). What this package adds in Theorem 1 is the branch-common elimination identity, the explicit critical-point formulas and duality in (b), the exclusion of flat extrema, the field-independent curvature formulas (c), and the third-order statements (d).

### Proof of Theorem 1

**Part (a).** Projecting the antipodal flight-center equations of Lemma 1.3 (Zhang and Cui, section "Perpendicular partners at extrema"; these use (CS) through Lemma 1.1) $A - \cos d_+ n_A = \sin e_+ v_Q$ and $Q - \cos e_+ n_Q = -\sin d_+ v_A$ onto $(n_A, v_A)$ and $(n_Q, v_Q)$ yields the four $1/4$ equations; replacing $\beta_+$ by $\tilde\beta_- = \beta_- - \pi$ reverses $(n_Q, v_Q)$ and arc orientation to yield the four $3/4$ equations. For $\cos\phi_+ \neq 0$, solving for $\sin e_+ = h'(\alpha)/\cos\phi_+$, $\sin d_+ = -h'(\beta_+)/\cos\phi_+$, $\cos d_+ = h(\alpha) + h'(\alpha)\tan\phi_+$, $\cos e_+ = h(\beta_+) - h'(\beta_+)\tan\phi_+$, subtracting $\cos^2 d_+ + \sin^2 d_+ = 1$ and $\cos^2 e_+ + \sin^2 e_+ = 1$, multiplying by $\cos^2\phi_+$, and using $\sin^2\phi_+ - 1 = -\cos^2\phi_+$ factors out $\cos\phi_+$ identically to give the stated elimination identity. The $3/4$ branch follows by the same algebra.

**Part (b).** Evaluating at $\alpha_0$ ($\phi_+ = \tilde\phi_- = \pi/2$, $h'(\alpha_0) = h'(\alpha_0 + \pi/2) = 0$) and solving $a^2 + b^2 = 2 - 2\sin(d_+ + e_+)$ yields the exact $Q$-formulas and branch duality. If $h''(\alpha_0) = 0$, let $[\alpha_0, \alpha_*]$ be the maximal interval on which $h \equiv b$; since $\gamma$ is noncircular, $\alpha_*$ is finite, $h''(\alpha_*) = h''(\alpha_* + \pi/2) = 0$, and there exists $\alpha_n \downarrow \alpha_*$ with $h'(\alpha_n) > 0$. The $h'$ equations give
$$\frac{h'(\beta_+(\alpha_n)) - h'(\tilde\beta_-(\alpha_n))}{h'(\alpha_n)} \to \frac{\sin d_-}{\sin e_-} - \frac{\sin d_+}{\sin e_+} = \frac{2Q(a^2 - b^2)}{a^2 Q^2 - b^2} > 0,$$
since $a^2 Q^2 - b^2 = \frac{4a^2 - (a^2 + b^2)^2}{a^2 + b^2} > 0$. Yet $|\beta_+(\alpha_n) - \tilde\beta_-(\alpha_n)| = O(h'(\alpha_n))$, so the Mean Value Theorem gives $|h'(\beta_+(\alpha_n)) - h'(\tilde\beta_-(\alpha_n))| = o(h'(\alpha_n))$, a contradiction. Thus $h''(\alpha_0) \neq 0$.

**Part (c).** Differentiating the $h'$ equations at $\alpha_0$ with $K := h''(\alpha_0) > 0$ gives $\beta_+'(\alpha_0) = 1 - K/\sin e_+$ and $\tilde\beta_-'(\alpha_0) = 1 + K/\sin e_-$. Equating the two expressions for $h''(\alpha_0 + \pi/2)$ and dividing by $-K \neq 0$ (Part (b)) yields
$$K = \frac{\sin d_-\sin e_+ - \sin d_+\sin e_-}{\sin d_+ + \sin d_-} = \frac{\frac{1}{2}Q(a^2 - b^2)}{bQ} = \frac{a^2 - b^2}{2b},$$
with $Q$ canceling identically. Substituting back gives $h''(\alpha_0 + \pi/2) = -\frac{a^2 - b^2}{2a}$, $\rho(\alpha_0) = \frac{a^2 + b^2}{2b}$, $\rho(\alpha_0 + \pi/2) = \frac{a^2 + b^2}{2a}$, and $r'' = r - r^2/\rho$ yields the polar formulas. Also $\beta_+'(\alpha_0) > 0 \iff \sin e_+ > K \iff a^2 + b^2 < 2b \iff \rho(\alpha_0) < 1$.

**Part (d).** Shifting $\alpha_0 = 0$ and expanding the branch-common elimination identity to order $t^2$ with $\beta(t) = \frac{\pi}{2} + s_1 t + \frac{1}{2}s_2 t^2 + O(t^3)$, the coefficient of $s_2$ is $(a^2 - b^2) + 2a h''(\pi/2) = 0$ identically, leaving $b h^{(3)}(0) + a s_1^2 h^{(3)}(\pi/2) = 0$ for both $s_1 = \beta_+'(0)$ and $s_1 = \tilde\beta_-'(0)$. Since $\tilde\beta_-'(0)^2 - \beta_+'(0)^2 > 0$, we obtain $h^{(3)}(0) = h^{(3)}(\pi/2) = 0$, and differentiating the $h'$ equations twice gives $\beta_+''(0) = \tilde\beta_-''(0) = 0$. Isolation and nondegeneracy of all extrema with central symmetry and $\pi/2$-pairing imply $4m$ extrema ($m \ge 1$ odd). $\square$

---

---

## 3. Theorem 2(a): Exact Collapse Identities at $a = 1$

**Theorem 2(a)** (exact collapse identities at $a = 1$). *This is a statement about the function $F_-$ alone; in this package it is applied only to centrally symmetric tables (hypothesis (CS)). For every $u \in [0, \pi/2)$ and $\xi, \eta \in \mathbb{R}$,*
$$F_-(1, 1, u) \equiv \frac{\pi}{2}, \qquad \partial_\lambda\Big|_{\lambda=0} F_-(1 - \lambda\xi, 1 - \lambda\eta, u) \equiv 0, \qquad \frac{1}{2}\partial_\lambda^2\Big|_{\lambda=0} F_- = -\frac{2\xi\eta}{\cos u},$$
$$\frac{1}{6}\partial_\lambda^3\Big|_{\lambda=0} F_- = \frac{(\xi + \eta)\bigl((\xi + \eta)^2 - 3\cos^2 u\,\xi\eta\bigr)}{3\cos^3 u} > 0 \qquad (\xi, \eta > 0).$$

### Proof of Theorem 2(a)

**Part (a).** At $(x, y) = (1, 1)$, $s \pm w = 2(1 \pm \sin u)$, so $\sqrt{s+w}/2 = \cos(\frac{\pi}{4} - \frac{u}{2})$ and $\sqrt{s-w}/2 = \sin(\frac{\pi}{4} - \frac{u}{2})$, giving $H(s+w) + H(s-w) = \frac{\pi}{2} + \cos u$ and $F_-(1, 1, u) \equiv \frac{\pi}{2}$. Differentiating up to order 3 at $\lambda = 0$ via $H'(u) = \frac{1}{4}\sqrt{(4-u)/u}$ gives the stated exact derivatives (verified algebraically in `verify_certificate.py`). Positivity follows from $(\xi + \eta)^2 - 3\cos^2 u\,\xi\eta \ge \xi^2 - \xi\eta + \eta^2 > 0$.

---

## 4. Withdrawn: Former Theorem 2(b) and the Former Corollary (unproved sketch)

**Status: withdrawn; not proved.** The following two claims of the first version are withdrawn as results:

- *Former claim W2 (former Theorem 2(b)):* there is $\varepsilon_0 > 0$ such that no noncircular coexisting table has $a \in (1 - \varepsilon_0, 1)$, for any admissible $b$.
- *Former claim WC (former Corollary):* there is a single $\eta > 0$ such that $a/b < 1 + \eta$ forces a disk for all $a \in (0, 1)$. This would follow from W2 together with Zhang and Cui's near-disk theorem (Remark 1.9); without W2 it is not established.

**What is missing.** (i) For $\lambda_* = \infty$, the inequality $g(1/2; x) \ge 1 - \sigma_*/3$ was asserted, not derived from the envelope inequalities. (ii) For $\lambda_* \in (1, \infty)$, the limiting inequality $\cos(\theta_2 - \theta_1) \le \Xi(\theta_2)(1 + \lambda_* - \Xi(\theta_1))/\lambda_*$ and the reduction to the Chebyshev-node sums were not derived; the verifier only evaluates those sums. (iii) For $\lambda_* = 1$, the uniform $O(\varepsilon\mu_n^2)$ remainder estimates and the passage to the limit inequality $|X_*'|^2 \le 2(1 - X_*^2)$ were not proved; the verifier only checks $1/2 > 1/4$. This limit argument parallels Zhang and Cui's near-disk proof, whose coefficient $1 - \tau$ degenerates exactly in this regime (Remark 1.9). (iv) In all three subcases, the use of the step rule (Lemma 1.6) with explicit contacts was not written out. The arithmetic checks that remain in `verify_certificate.py` under "Sketch S2" are auxiliary and do not prove W2.

The original text is kept below for the record.

Sketch (unproved). Suppose noncircular coexisting tables exist with $a_n = 1 - \varepsilon_n \to 1^-$ and admissible $b_n = 1 - \beta_n$ ($\varepsilon_n < \beta_n < \sqrt{2\varepsilon_n - \varepsilon_n^2}$). Define $\lambda_n := \beta_n / \varepsilon_n \in (1, \infty)$ and $\sigma_n := \beta_n^2 / (2\varepsilon_n) \in (0, 1)$. Passing to a subsequence, $(\lambda_n, \sigma_n) \to (\lambda_*, \sigma_*) \in [1, \infty] \times [0, 1]$ with $\sigma_* > 0 \implies \lambda_* = \infty$. Write $\xi_n(\theta) := 1 - r_n(\theta) \in [\varepsilon_n, \beta_n]$ with $\xi_n(0) = \beta_n$, $\xi_n(\pi/2) = \varepsilon_n$.

- **Subcase 2(i) ($\lambda_* = \infty$, any $\sigma_* \in [0, 1]$):** At $\xi_n(\theta_*) = \beta_n / 2$, both steps force $g(1/2; x) := \frac{1}{2}x - \frac{\sigma_*}{24}x^3 \ge 1 - \frac{\sigma_*}{3}$ with $x = 1/\cos u$. On $x \in [1, \sqrt{2}]$, $g_x > 0$, while at $x = \sqrt{2}$ we have $\frac{\sqrt{2}}{2}(1 - \frac{\sigma_*}{6}) < 1 - \frac{\sigma_*}{3}$ for all $\sigma_* \in [0, 1]$ (exact rational endpoint checks: $1/2 < 1$ at $\sigma_* = 0$, $50/144 < 64/144$ at $\sigma_* = 1$). Hence $\theta_* > \pi/4$ and $\frac{\pi}{2} - \theta_* > \pi/4$, contradiction.
- **Subcase 2(ii) ($\lambda_* \in (1, \infty)$, $\sigma_* = 0$):** Rescaling $\Xi_n = \xi_n / \varepsilon_n \in [1, \lambda_n]$ yields the limiting inequality $\cos(\theta_2 - \theta_1) \le \frac{\Xi(\theta_2)(1 + \lambda_* - \Xi(\theta_1))}{\lambda_*}$. This is ruled out for $\lambda_* \ge 2.42 > \sqrt{2} + 1$ by the 2-step bound $\cos^2\theta_* + \sin^2\theta_* \le \frac{(\lambda_* + 1)^2}{2\lambda_*^2} < 1$; for $\lambda_* \in [1.10, 2.45]$ by 8 exact rational Chebyshev-node intervals ($y_k = \cos^2(k\pi/(2N))$ with $\arccos(1 - t) \ge \sqrt{2t}$, all certified $> \pi/2$ in `verify_certificate.py`); and for $\lambda_* \in (1, 1.10]$ by $N = \lceil\pi/(\lambda_* - 1)\rceil \ge 32$ using concavity of $\sqrt{\sin t}$ and an exact 40-point rational trapezoidal lower bound on $\frac{1}{2}\int_0^\pi \sqrt{\sin t}\,dt$.
- **Subcase 2(iii) ($\lambda_* = 1$, $\mu_n = \frac{\beta_n - \varepsilon_n}{2\varepsilon_n} \to 0^+$):** Setting $\xi_n = \varepsilon_n(1 + \mu_n(1 + X_n))$ and $G_\varepsilon(\tilde\xi, \tilde\eta, u) := \varepsilon^{-2}[F_-(1 - \varepsilon(1+\tilde\xi), 1 - \varepsilon(1+\tilde\eta), u) - F_-(1 - \varepsilon, 1 - \varepsilon(1+\tilde\xi+\tilde\eta), 0)]$, exact symmetry $G_\varepsilon(\tilde\xi, 0, 0) \equiv G_\varepsilon(0, \tilde\eta, 0) \equiv 0$ for all $\varepsilon \in (0, 1)$ forces uniform $O(\varepsilon\mu_n^2)$ scaling of all higher-order $\varepsilon$ terms. Dividing by $\mu_n^2$ gives $|X_*'|^2 \le 2(1 - X_*^2)$ in the limit, forcing angular span $\ge \int_{-1}^1 \frac{dX}{\sqrt{2(1 - X^2)}} = \frac{\pi}{\sqrt{2}} > \frac{\pi}{2}$, contradiction. (End of the unproved sketch.)

---

## 5. Withdrawn: Former Theorem 3, Flat-Table Exclusion $b/a \to 0$ (unproved sketch)

**Status: withdrawn; not proved.** *Former claim W3:* There exists an absolute constant $\kappa_0 > 0$ such that no $C^\infty$ noncircular strictly convex magnetic billiard table with $0 < \rho < 1$ and $b/a \le \kappa_0$ admits both $1/4$ and $3/4$ invariant four-impact families.

**What is missing.** The step costs $d_1, d_2$ were never made explicit, the two step exclusions (Lemma 1.6) were not shown for all small $b/a$ and all contacts, and the passage from the asymptotic "magnetic dominance" inequality to a uniform constant $\kappa_0$ was not justified. The 41 checks that remain in `verify_certificate.py` under "Sketch S3" are sample-point identities and do not prove W3. The original text is kept below for the record.

Sketch (unproved). Let $\kappa := b/a \in (0, 1)$. Admissibility $a^2 + (1 - b)^2 < 1$ is equivalent to $0 < a < \frac{2\kappa}{1 + \kappa^2}$, so $\kappa \to 0^+$ forces $a = \gamma\kappa \to 0^+$ with $\gamma \in (0, 2)$.
1. Integrating $H'(u) - \frac{1}{2\sqrt{u}} = \frac{-\sqrt{u}}{4(\sqrt{4-u}+2)}$ over $[0, u]$ gives the exact global two-sided bound $-\frac{u^{3/2}}{12} \le H(u) - \sqrt{u} \le -\frac{u^{3/2}}{24}$ for all $u \in [0, 4]$.
2. Scaling $x = ca, y = \hat y a$, squaring twice yields the exact chord-sum equivalence $\hat S(c, \hat y, z) \le 2\sqrt{1 + \kappa^2} \iff c^2\hat y^2\cos^2 z \le (1 + \kappa^2 - c^2)(1 + \kappa^2 - \hat y^2)$.
3. Dividing $F_-(ca, \hat y a, z) - C_-$ by $a = \gamma\kappa$, the combined $O(a\kappa) + O(a^2)$ magnetic-plus-curvature term satisfies $\kappa^2(\gamma - c^2\gamma^2/4) > \frac{\gamma}{2}\kappa^2 > 0$, strictly tightening both steps. Choosing $r_* = \frac{4}{5}a$ yields $d_1 + d_2 > \pi/2$ for all $\kappa \le \kappa_0$ (41 exact rational checks in `verify_certificate.py`). (End of the unproved sketch.)

---

## 6. Theorem 4: Pure-Python Exact Rational Finite-Amplitude Exclusion Certificates

**Theorem 4.** *No $C^\infty$ noncircular strictly convex magnetic billiard table, centrally symmetric about $O$ (hypothesis (CS)), with $0 < \rho < 1$, admitting both $1/4$ and $3/4$ invariant four-impact families, has $(a, b)$ in any of the following three parameter boxes:*
1. ***Near-threshold Box 1:*** $a \in [19/20, 4751/5000] = [0.9500, 0.9502]$, $b \in [3/4, 3751/5000] = [0.7500, 0.7502]$ (2 steps, $\sum d = 8/5 = 1.60 > \pi/2$, 331 interval leaves).
2. ***Upper-intermediate Box 2:*** $a \in [4/5, 1601/2000] = [0.8000, 0.8005]$, $b \in [9/20, 901/2000] = [0.4500, 0.4505]$ (2 steps, $\sum d = 81/50 = 1.62 > \pi/2$, 142 interval leaves).
3. ***Mid-field Box 3:*** $a \in [3/5, 1201/2000] = [0.6000, 0.6005]$, $b \in [1/4, 501/2000] = [0.2500, 0.2505]$ (2 steps, $\sum d = 8/5 = 1.60 > \pi/2$, 105 interval leaves).

*Attribution.* The method is Zhang and Cui's angle test (sections "A test away from the disk", "One endpoint can suffice" and "Covering all candidate pairs"), with which they excluded $0.58 \le a \le 0.62$, $0.38 \le b \le 0.42$ by seven steps in Arb ball arithmetic. What this package adds is the three boxes above, each closed with two steps ($t = 0, 1/2, 1$; costs $(23/25, 17/25)$, $(11/10, 13/25)$ and $(23/20, 9/20)$ in radians), certified by a standalone verifier that uses only exact rational arithmetic.

### Proof of Theorem 4

Fix a box. The verifier checks $a_{\text{hi}}^2 + (1 - b_{\text{lo}})^2 < 1$; since $2b - b^2$ increases for $b < 1$, the whole box satisfies (1.3), and $b_{\text{hi}} < a_{\text{lo}}$. By Lemma 1.8, $C_\pm$ over the box are enclosed by their values at the two corners $(a_{\text{lo}}, b_{\text{lo}})$ and $(a_{\text{hi}}, b_{\text{hi}})$. We apply Lemma 1.6 with the partition and costs listed above, whose sum exceeds $\pi/2$ (checked against a rational upper bound for $\pi$). For the first step the contact is $(y, z) = (a, 0)$ and the verifier certifies $F_-(v, a, u) > C_-$ for all $u \in [0, d_0]$, $d_0 < \pi/2$, either through Lemma 1.7 plus the endpoint value or by subdividing $[0, d_0]$. For the second step it covers $(y, z) \in [b_{\text{lo}}, a_{\text{hi}}] \times [0, z_{\text{top}}]$, $z_{\text{top}} = \pi_{\text{lo}}/2 - 1/1000$, by an adaptive grid of rational cells; on each cell it verifies one of: (i) $xy\cos z < ab$ on the cell (impossible at a plus contact by Lemma 1.5); (ii) $F_+(x, y, z) - C_+$ has constant sign on the cell (no plus contact); (iii) $z_{\text{hi}} + d_1 < \pi/2$ and $F_-(v, y, u) > C_-$ for all $u \in [0, z_{\text{hi}} + d_1]$, via Lemma 1.7 and the endpoint value or via subdivision in $u$. For $z \in [z_{\text{top}}, \pi/2)$ we use $\cos z = \sin(\pi/2 - z) \le \pi/2 - z \le \pi_{\text{hi}}/2 - z_{\text{top}}$, and the verifier checks $a_{\text{hi}}^2(\pi_{\text{hi}}/2 - z_{\text{top}}) < a_{\text{lo}}b_{\text{lo}}$, so (i) holds there. In all cells $a$, $b$ and $y$ enter as independent intervals, which only enlarges the set of cases. All arithmetic is `fractions.Fraction` interval arithmetic (Machin enclosure of $\pi$, rational square-root bounds, alternating Taylor enclosures of $\sin$, $\cos$, $\arcsin$); no floating point is used. $\square$

---

## 7. Remaining Open Part

Within the centrally symmetric class of PC-91258, a negative answer to Bialy's Question 1 for all admissible $(a, b)$ with $0 < b < a < 1$, $a^2 + (1 - b)^2 < 1$ remains open. In particular, after this revision the near-threshold regime $a \to 1^-$, the flat regime $b/a \to 0$ and a near-disk statement uniform in $a$ are open as far as this package is concerned; the near-disk statement for $a \le a_0 < 1$ is Zhang and Cui's (Remark 1.9). We make no claim about tables that are not centrally symmetric.

## References

- M. Bialy, *Magnetic billiards: duality and Radon property*, arXiv:2610.33782v2 (abstract page opened 2026-12-29), Section 6 (magnetic Radon property, centrally symmetric tables), Section 7, and Section 14 (Open questions), Question 1.
- X. Zhang and Z. Cui, *Can both magnetic fours coexist?*, analysis linked from Physics Commons issue #11259 (PC-91258), [proof.md at commit 62808fe](https://github.com/DelicateNorman/opposite-magnetic-fours/blob/62808fe93499d533763b2603ecbd2ea0f34c9a86/proof.md); cited by section heading.
