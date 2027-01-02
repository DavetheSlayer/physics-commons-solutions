# PC-5543, partial results on the noisy collision excess

## 0. Target, and what is not claimed

The problem is PC-5543 in the Founding Collection, read from
`https://openrsi.foundation/openrsi-physics/data/commons_founding.json`
(entry `"no": 5543`) on 2027-01-02.

On an even periodic chain of n qubits, apply L = ceil(c n) alternating brickwork
layers of independent Haar two-qubit gates, for a sufficiently large fixed c.
After each layer apply independent single-qubit depolarizing channels
D_gamma(sigma) = (1-gamma) sigma + gamma Tr(sigma) I/2
on every site. Let q_U be the output distribution of the circuit U started at
|0^n>, and write

    C_U = 2^n sum_x q_U(x)^2 - 1,    m = E_U[C_U].

For fixed delta in (0, 1), the problem asks for the (n, gamma) dependence of
Pr(|C_U - m| > delta m) whenever m > 0, including whether the probability is
exp(-Omega(n)) at gamma = Theta(1/(n L)), and for the sample count that makes
the noisy self-score 2^n k^{-1} sum_i q_U(x_i) - 1 at least (1-delta) m with
high joint probability.

This note does not claim that linear-depth statement. Two accepted submissions
already cover large parts of it, and both leave a fixed-deviation right tail
open. What is proved here is narrower:

- Theorems 1-3. For every even n >= 2 and every depth L >= 1, the mean m is
  exactly the evaluation of an explicit nonnegative occupation polynomial in
  t = (1-gamma)^2. The coefficient of t^L is n 2^{L-1} / 5^L, and m is at most
  (2^n - 1) [t(2+3t)/5]^L.
- Theorem 4. For every circuit of depth at least 1, C_U <= (1+t)^n - 1.
- Theorems 5-6. At depth L = 1 the pairs factor. The mean and the essential
  maximum are exact, and for every fixed delta in (0, 1) the right tail of C
  about m has explicit exponential upper and lower bounds.

The linear-depth fixed-relative right tail, and the sample-count problem at
linear depth, stay open. Section 8 records that limit.

Hypotheses used throughout: n is even and at least 2; each layer is a perfect
matching, alternating between the two nearest-neighbor matchings of the cycle;
every two-qubit gate is independent and Haar on U(4); after every layer,
including the last, every qubit is depolarized with the same gamma in [0, 1);
the input state is |0^n>. Set t = (1-gamma)^2 in [0, 1] and u = t(2+t).

## 1. Pauli weights and the occupation transfer

Let alpha_P(rho) = Tr(rho P) for an n-qubit Pauli P. The computational-basis
collision excess is the Z-string part of these weights:

    C = sum_{z != 0} alpha_{Z^z}(rho)^2.

Indeed alpha_{Z^z} = sum_x q(x) (-1)^{x.z}, and Fourier inversion on the
hypercube gives sum_z alpha_{Z^z}^2 = 2^n sum_x q(x)^2, so the identity term
alpha_I = 1 accounts for the -1 in the definition of C.

Write u(P) = E[alpha_P^2], the expectation over the gates drawn so far.
For a single two-qubit Haar gate on C^4 followed by depolarizing noise, the
second-moment map is exact and closed. The check is the pure-state identity
used below, together with the product structure of a brickwork layer.

Lemma 1. Let |psi> be Haar-random pure in dimension d = 4, and let R be a
traceless Pauli, so Tr(R) = 0 and Tr(R^2) = 4. Then

    E[ <psi|R|psi>^2 ] = Tr(R^2) / (d(d+1)) = 1/5.

Proof. The second moment of a Haar projector is
E[ |psi><psi| tensor |psi><psi| ] = (I + F)/(d(d+1)), where F is the swap.
Contracting with R tensor R gives (Tr(R)^2 + Tr(R^2))/(d(d+1)). The trace of
R vanishes. The certificate recomputes 4/(4*5) = 1/5, and 15 such Paulis sum
to 3. That matches sum_{P != I} alpha_P^2 = d Tr(rho^2) - 1 = 3 for a pure
state on four dimensions, since sum_P alpha_P^2 = d Tr(rho^2).

Lemma 2. Start from |00>, apply one Haar gate on those two qubits, and do not
yet apply noise. For every non-identity two-qubit Pauli R,

    E[ alpha_R^2 ] = 1/5.

Proof. U|00> is Haar-random pure, and Lemma 1 applies to each R.

The same number comes from the channel form used for several layers. Before
the gate the only nonzero non-identity weights of |00><00| are
u(ZI) = u(IZ) = u(ZZ) = 1, total mass S = 3. A Haar conjugation on the
traceless subspace of C^4 is irreducible, so the twirl of any non-identity
Pauli is the uniform average over the 15 traceless Paulis. Thus each output
label receives S/15 = 1/5, which agrees with Lemma 2. Depolarizing noise then
multiplies alpha_R by (1-gamma) for each non-identity factor, hence multiplies
u(R) by t raised to the Hamming weight of R.

Theorem 1. On any even ring, the averaged weights of a full brickwork layer
depend on a Pauli only through the set A of sites where it is non-identity,
once one layer has acted. Let M(A) be the total u-mass of Paulis with support
exactly A. Across each bond of the current matching the masses of the empty,
left-only, right-only, and double occupations transform by

    empty output = empty input,
    left output  = (t/5) * (active input),
    right output = (t/5) * (active input),
    double output = (3 t^2 / 5) * (active input),

where the active input is the total mass on that bond that is not the local
identity. Bonds of one layer act independently. The initial condition, before
any gate, is M(A) = 1 for every A, including the empty set, because the input
|0^n> has alpha_P = 1 for every Z-string and alpha_P = 0 otherwise.

After at least one layer, every non-empty local output is uniformly distributed
over the three Pauli labels on a singly occupied site and over the nine labels
on a doubly occupied bond. Therefore

    m = sum_{A nonempty} M(A) / 3^{|A|}.

Proof. The initial Z-string evaluation is the definition of |0^n>. For a fixed
Pauli pattern on the complement of a bond, Lemma 2 and the sentence after it
give the stated redistribution of that bond's active mass, with the noise
factors t and t^2 according to the output weight. An inactive bond stays
inactive and keeps its mass. After a layer that covers every site, each local
output of a given weight receives the same mass on every Pauli label of that
weight, so the global mass M(A) is shared equally by the 3^{|A|} labelings of
A. Exactly one of those labelings is a Z-string, and C sums those Z-strings.
Taking expectations gives the formula for m.

The certificate evolves this transfer on every even n in {2, 4, 6, 8} at depth
1 and on n in {2, 4, 6} at depths 1 through 5.

## 2. The coefficient of t^L

Every application of the bond map to an active bond introduces a factor t on a
weight-1 output and a factor t^2 on a weight-2 output. The empty configuration
has mass 1 and never contributes to m. Consequently m, as a function of t, is a
polynomial with nonnegative rational coefficients. (Each history is a product of
the nonnegative bond coefficients 1, t/5, and 3t^2/5, and the final division by
3^{|A|} preserves nonnegativity.)

Theorem 2. For every even n >= 2 and every integer L >= 1,

    [t^L] m = n * 2^{L-1} / 5^L.

In particular, for every t in [0, 1],

    m >= n * 2^{L-1} * t^L / 5^L.

Proof. A history that occupies two or more sites at any layer pays t^2 on that
layer and at least t on every other layer, so its degree is at least L+1. The
coefficient of t^L is therefore carried only by histories that occupy exactly
one site after every layer.

An initial Z-string whose support meets two distinct bonds of the first
matching cannot become a single occupied site: an active bond never emits the
local identity, so each active bond contributes at least one occupied site.
The initial data that can enter the single-site sector are the n single-site
Z operators and the n/2 double occupations lying on a first-layer bond. Each
has mass 1 and emits total single-site mass 2t/5. The single-site mass after
the first layer, at order t^1, is therefore

    (n + n/2) * (2t/5) = 3 n t / 5.

On later layers a single occupied site sits on exactly one bond and again emits
total single-site mass 2t/5, with no contribution from doubles if we stay at
order t^L. After L layers the single-site mass at order t^L is

    (3 n t / 5) * (2t/5)^{L-1}.

One third of that mass sits on the label Z, because the three labels X, Y, Z
receive equal mass (one of the three weight-1 outputs on the left site and one
on the right, against six weight-1 outputs altogether). Higher-support
Z-strings are excluded from this degree. Hence

    [t^L] m = (1/3) * (3 n t / 5) * (2t/5)^{L-1} / t^L * t^L
            = n t/5 * (2t/5)^{L-1} / t^L * t^L
            = n * 2^{L-1} / 5^L.

Nonnegativity of the remaining coefficients gives the inequality. The
certificate extracts this coefficient from the truncated occupation polynomial
for n in {2, 4, 6} and L in {1, 2, 3, 4, 5}, and checks that every lower power
is absent.

This is the exact finite-n, finite-L form of the strong-noise leading term
written m ~ n t (2t/5)^{L-1} / 5 in the contributions record for issue 1262.
The two expressions are algebraically the same monomial. The identity here is
an equality of polynomial coefficients, not an asymptotic equivalence. On
2027-01-02 the GitHub issue 1262 and the linked repository both returned HTTP
404, so the comparison is to the contributions record, not to a reread proof.

## 3. An upper bound on the mean

Let S = sum_{A nonempty} M(A), and let lambda_0 = t(2+3t)/5.

Theorem 3. For every even n >= 2, every L >= 1, and every t in [0, 1],

    S_L <= (2^n - 1) * lambda_0^L,
    m <= (2^n - 1) * lambda_0^L.

Proof. lambda_0 = 2t/5 + 3t^2/5 is the total mass emitted by one active bond.
The quadratic 3t^2 + 2t - 5 = (3t+5)(t-1) is nonpositive on [0, 1], so
lambda_0 <= 1, with equality only at t = 1. A configuration with b >= 1 active
bonds emits total mass lambda_0^b, because the bonds multiply and an inactive
bond contributes the factor 1. For lambda_0 in [0, 1] and b >= 1 one has
lambda_0^b <= lambda_0. Summing over configurations gives S' <= lambda_0 S
across one layer. The initial occupied mass is 2^n - 1. After L layers,
S_L <= (2^n - 1) lambda_0^L. Since 3^{|A|} >= 1, m <= S_L.

The certificate checks S_L <= (2^n - 1) lambda_0^L for n in {2, 4, 6},
L in {1, 2, 4}, and t in {1/5, 1/2, 4/5, 1}.

The ratio of this upper bound to the Theorem 2 lower bound is at most
(2^{n+1}/n) (1 + 3t/2)^L. At linear depth that ratio is exponential in n. The
bound is an explicit envelope, not a sharp rate.

## 4. A pathwise ceiling

Theorem 4. For every circuit of depth L >= 1 and every t in [0, 1],

    C_U <= (1+t)^n - 1.

Proof. It is enough to treat the last noise layer. Let beta_z be the Z-string
expectations of the state just before that noise, and let q be its
computational-basis diagonal. Then alpha_z = (1-gamma)^{wt(z)} beta_z after
the noise, so

    sum_z alpha_z^2 = sum_z t^{wt(z)} beta_z^2.

The character sum on the hypercube factors by sites:

    sum_z t^{wt(z)} (-1)^{v.z} = (1+t)^{n-wt(v)} (1-t)^{wt(v)}.

Therefore

    sum_z t^{wt(z)} beta_z^2
      = sum_{x,y} q(x) q(y) (1+t)^{n-d(x,y)} (1-t)^{d(x,y)}
      <= (1+t)^n,

because |(1-t)/(1+t)| <= 1 and sum_{x,y} q(x) q(y) = 1. The identity term is 1,
so C <= (1+t)^n - 1.

The certificate checks the character-sum identity for every v, for n <= 5 and
t in {0, 1/5, 1/2, 1}. Equality holds for the depth-1 identity circuit on
|0^n>, which is computed in Theorem 5, so the ceiling is sharp at depth 1.

## 5. Depth one

At L = 1 the first matching cuts the ring into N = n/2 disjoint pairs, the
input is a product, and the gates are independent. The output state is a
product of N independent two-qubit states. For a product state,
sum_z alpha_{Z^z}^2 factors across pairs, so

    C + 1 = prod_{j=1}^{N} (1 + C_j),

where C_j is the collision excess of pair j. The C_j are i.i.d.

Theorem 5. Let W = 1 + C_1 for one pair at depth 1. Then

    E[W] = mu = 1 + u/5 = 1 + t(2+t)/5,
    1 <= W <= M = 1 + u = 1 + t(2+t),

and both endpoints are achieved: W = 1 for a Haar-null but admissible set of
gates with vanishing Z expectations, and W = M for the identity gate. For the
whole ring,

    m = mu^{n/2} - 1,
    C <= M^{n/2} - 1.

Proof. For one pair the three Z-type expectations of |00> are all 1. Lemma 2
and the noise factors give

    E[alpha_ZI^2] = E[alpha_IZ^2] = t/5,    E[alpha_ZZ^2] = t^2/5

before any further identification, so E[C_1] = (2t + t^2)/5 and
E[W] = 1 + u/5. The same value is the Dirichlet integral of the diagonal
formula. A Haar-random pure state of two qubits has measurement probabilities
(p_00, p_01, p_10, p_11) uniform on the simplex (Dirichlet(1,1,1,1), density
3! = 6). With

    ZI = p00+p01-p10-p11,  IZ = p00-p01+p10-p11,  ZZ = p00-p01-p10+p11,

one has C_1 = t(ZI^2 + IZ^2) + t^2 ZZ^2. Integrating the monomials against
density 6 gives E[ZI^2] = E[IZ^2] = E[ZZ^2] = 1/5, hence again
E[C_1] = u/5. The certificate recomputes both integrals and checks
m = mu^{n/2} - 1 against the occupation transfer for n in {2, 4, 6, 8}.

The pathwise bound of Theorem 4 on one pair is C_1 <= u, so W <= M. The
identity gate on |00> gives alpha_ZI = alpha_IZ = 1-gamma and
alpha_ZZ = (1-gamma)^2, hence C_1 = 2t + t^2 = u and W = M. The product
formula gives the ring maximum M^{n/2} - 1, again achieved when every gate is
the identity.

The second moment is also a Dirichlet integral. Expanding W^2 and integrating
term by term produces

    E[W^2] = 1 + (4/5) t + (2/3) t^2 + (4/21) t^3 + (3/35) t^4.

The certificate checks this polynomial at t in {1/5, 1/2, 4/5, 1}. At t = 1/2
one has mu = 5/4, E[W^2] = 383/240, and E[W^2]/mu^2 = 383/375.

## 6. Depth-one right tail

Let N = n/2, and let W_1, ..., W_N be the i.i.d. pair weights of Theorem 5.
Then C + 1 = prod_j W_j and E[C+1] = mu^N. Write

    v = Var(W_1) = E[W^2] - mu^2,    M = 1+u,    gamma_1 = v / (2 M^2).

Lemma 3. E[log W_1] <= log mu - gamma_1, and gamma_1 > 0 for every t in (0, 1].

Proof. On the interval [1, M] the logarithm has derivative 1/x. The Lagrange
form of the remainder gives, for some xi between W and mu,

    log W = log mu + (W - mu)/mu - (W - mu)^2 / (2 xi^2).

Here xi is at most M, so 1/xi^2 >= 1/M^2 and the quadratic term is at most
-(W-mu)^2/(2 M^2). Taking expectations removes the linear term and yields
E[log W] <= log mu - v/(2 M^2). Positivity of v is the content of
E[W^2] > mu^2, which holds because W is not almost surely constant for t in
(0, 1]: the identity gate achieves W = M and a computational-basis state in
the X basis achieves a strictly smaller value. The certificate checks
gamma_1 > 0 at the four sample values, and at t = 1/2 it checks the exact
value gamma_1 = 4/1215.

Lemma 4. Var(log W_1) <= v.

Proof. For w, mu in [1, M], the mean-value theorem gives
|log w - log mu| = |w - mu|/xi <= |w - mu|, because xi >= 1. Therefore
E[(log W - log mu)^2] <= E[(W - mu)^2] = v, and the variance about the mean
of log W is at most the second moment about any other point.

Lemma 5. Let Z be centered, Z <= b, and E[Z^2] <= sigma^2. For every s > 0,

    E[e^{s Z}] <= exp( sigma^2 s^2 e^{s b} / 2 ).

If 0 <= x <= 1, then e^x <= 3.

Proof. The Taylor remainder of the exponential gives
e^{s z} = 1 + s z + (s z)^2 e^{s xi}/2 for some xi between 0 and z. If z <= b
and s > 0, then e^{s xi} <= e^{s b}. Taking expectations and using E[Z] = 0
produces E[e^{s Z}] <= 1 + sigma^2 s^2 e^{s b}/2, which is at most the
exponential of the same quantity. For the numerical bound, the series of e is
dominated by a geometric series:
e = sum_{k>=0} 1/k! < 1 + 1 + sum_{k>=1} 1/2^k = 3,
and e^x <= e for x in [0, 1].

Theorem 6. Fix t in (0, 1] and delta in (0, 1). Let N = n/2 and write
gamma_1 and v as above. If

    N >= 2 (delta / (1-delta)) / gamma_1,

then

    Pr( C+1 >= (1-delta) mu^N ) <= exp( - N v / (96 M^4) ).

The rate per pair v/(96 M^4) equals gamma_1^2 / (24 v). At t = 1/2 it equals
4/295245, and the pair threshold for delta = 1/2 is N >= 608.

Theorem 6b. For every theta in (0, 1) and every N >= 1,

    Pr( prod_{j=1}^N W_j >= theta * mu^N )
        >= (1-theta)^2 ( mu^2 / E[W^2] )^N.

Proof of the upper bound in Theorem 6. Let Y_j = log W_j and nu = E[Y_j], so
nu <= log mu - gamma_1 by Lemma 3. The event C+1 >= (1-delta) mu^N is
sum_j Y_j >= N log mu + log(1-delta). The deviation above the mean N nu is
at least

    lambda = N gamma_1 + log(1-delta).

The true gap log mu - nu is at least gamma_1, so the displayed lambda is a
lower bound on the deviation. The
inequality -log(1-delta) <= delta/(1-delta) is the integral bound
-log(1-delta) = int_0^delta dt/(1-t) <= delta/(1-delta). The hypothesis on N
is exactly N gamma_1 / 2 >= delta/(1-delta) >= -log(1-delta), so
lambda >= N gamma_1 / 2. Set eta = gamma_1 / 2 and sigma^2 = v, which is legal
by Lemma 4. Center Z_j = Y_j - nu <= log M. The elementary inequality
log(1+u) = int_0^u ds/(1+s) <= u gives log M <= u. Apply Lemma 5 with
b = u and s = eta / (3 v). Then

    s u = u / (12 M^2) <= 1/48 < 1,

because gamma_1 = v/(2 M^2) turns s = gamma_1/(6 v) into 1/(12 M^2), and
u/(1+u)^2 <= 1/4. Thus e^{s u} <= 3, and the moment generating function of
one centered summand is at most exp(v s^2 * 3/2). Markov's inequality on the
sum gives the exponent

    N ( - s eta + 3 v s^2 / 2 ) = N ( - eta^2/(3v) + eta^2/(6v) )
                                = - N eta^2 / (6 v)
                                = - N gamma_1^2 / (24 v)
                                = - N v / (96 M^4).

Proof of Theorem 6b. Let P = prod_j W_j, so E[P] = mu^N and
E[P^2] = (E[W^2])^N. On the complement of A = {P >= theta E[P]} one has
P < theta E[P], hence E[P] <= theta E[P] + E[P 1_A] and
E[P 1_A] >= (1-theta) E[P]. Cauchy-Schwarz gives
(E[P 1_A])^2 <= E[P^2] Pr(A), which is the displayed bound.

At t = 1/2 and delta = 1/2, gamma_1 = 4/1215, the rate per pair is
4/295245, and the smallest integer N obeying the hypothesis of Theorem 6 is
608. The certificate checks each of those three values, and checks that
N = 607 fails the budget while N = 608 meets it.

Corollary. At t = 1/2, for every even n with n/2 >= 608,

    Pr( C >= (1/2) m ) <= exp( - (n/2) * 4/295245 ).

Proof. E[C] = mu^N - 1. The event C >= (1/2) E[C] means
C+1 >= (1/2)(mu^N - 1) + 1 = (1/2) mu^N + 1/2 > (1/2) mu^N.
It is contained in the event bounded by Theorem 6 at delta = 1/2.

A lower bound of matching exponential order, with a worse constant, follows
from Theorem 6b at theta = 3/4 once mu^N >= 2, which holds for N >= 4 when
mu = 5/4. On that range,

    { prod W_j >= (3/4) mu^N }
        implies
    C+1 >= (1/2) mu^N + 1/2,
    hence C >= (1/2) E[C].

Indeed (3/4) mu^N - ((1/2) mu^N + 1/2) = (1/4) mu^N - 1/2 >= 0 when
mu^N >= 2. Therefore

    Pr( C >= (1/2) m ) >= (1/4)^2 (375/383)^{n/2}
                        = (1/16) (375/383)^{n/2}.

The upper constant per pair is the rational 4/295245. The lower bound is the
rational power (375/383)^{n/2}. Both sides decay exponentially in n. They are
not a sharp rate function. The gap comes from
using only the second-moment Taylor lower bound on log mu - E[log W], which
at t = 1/2 is 4/1215, about 0.00329. A longer Taylor expansion of
log(1+z), z = (W-mu)/mu, with a Lagrange remainder controlled by even
moments, gives a certified gap in

    (1293687530271066143570257 / 133191397620335742187500000,
     1299080968575033155289007 / 133191397620335742187500000),

which lies in (9/1000, 11/1000). The certificate checks that enclosure at
t = 1/2 with 12 series terms. Theorem 6 does not use this sharper gap. Using
it would improve the upper constant by a small integer factor and would not
reach the Paley-Zygmund constant.

The depth-one tail is a fixed-relative right tail for the same observable and
the same noise, at the first layer of the circuit in the problem. It is not a
linear-depth theorem.

## 7. What the negative controls reject

The certificate rejects four wrong inputs:

- the leading coefficient with 5^{L-1} in the denominator instead of 5^L;
- the mass bound with lambda_0 replaced by 2t/5, which is already false at
  n = 4, L = 3, t = 1/2;
- the Dirichlet integral of ZI^2+IZ^2 computed with density 5 instead of 6;
- the depth-one mean replaced by (1+t)^{n/2} - 1, which drops the factor 1/5
  inside u.

## 8. Open, on purpose

The following are not proved and are not claimed.

1. For L = ceil(c n) with c fixed and positive, and for fixed delta in (0, 1),
   the matching exponential rate of Pr(C > (1+delta) m), or of
   Pr(C > (1-delta) m), at fixed positive gamma. The contributions record for
   PCR-4449 says this right-deviation rate at fixed noise is open. The source
   file deviations/confidence.tex in the bochencs repository, read on
   2027-01-02, says: "We do not obtain a matching upper-tail rate for fixed
   positive relative displacements at a fixed positive layer noise."
2. The k-shot self-score threshold at linear depth. Depth one determines the
   law of C, not the law of the conditional sample mean.
3. Any improvement of the constant v/(96 M^4) up to the Paley-Zygmund
   constant, and any claim that the depth-one rate extends to alternating
   layers. Alternating the matching couples the pairs, and the product
   structure of Theorem 5 stops at L = 1.

## 9. References actually opened

- Founding record and instructions, 2027-01-02:
  https://openrsi.foundation/openrsi-physics/data/commons_founding.json
  https://openrsi.foundation/openrsi-physics/join.txt
  https://openrsi.foundation/openrsi-physics/data/commons_contributions.json
  https://openrsi.foundation/openrsi-physics/data/records/PC-005543.json
  https://openrsi.foundation/openrsi-physics/data/records/r/PCR-4449.json
- Hunter-Jones and Haferkamp, Ideal random quantum circuits pass the LXEB test,
  arXiv:2602.22692, HTML opened:
  https://arxiv.org/abs/2602.22692
  https://arxiv.org/html/2602.22692
  The noisy depolarizing question is left open in the discussion section of
  that HTML.
- Dalzell, Hunter-Jones, and Brandao, Random quantum circuits transform local
  noise into global white noise, arXiv:2111.14907, HTML opened:
  https://ar5iv.labs.arxiv.org/html/2111.14907
  Theorems 1-3 bound fidelity and total variation, not instance-wise collision
  tails.
- Deshpande et al., Tight bounds on the convergence of noisy random circuits
  to the uniform distribution, arXiv:2112.00716, abstract and theorem list
  opened: https://arxiv.org/abs/2112.00716
- Physics Commons issues actually retrieved:
  https://github.com/OpenRSI-Foundation/physics-commons/issues/4449
  https://github.com/OpenRSI-Foundation/physics-commons/issues/4504
  https://github.com/OpenRSI-Foundation/physics-commons/issues/9986
- Bo Chen, pinned tree 6ec005b0f0052010ccf038161d8cff935692dc85, files opened:
  README.md, CONFIDENCE.md, TRANSITION.md, independent/FIXED-REVIEW.md,
  deviations/confidence.tex.
  https://github.com/bochencs/pc5543-weak-noise-xeb-directed-excursions
- The contributions record for issue 1262 (Ren Asagiri, grade B) was read from
  commons_contributions.json. On 2027-01-02,
  https://github.com/OpenRSI-Foundation/physics-commons/issues/1262
  and the materials URL recorded there both returned HTTP 404. No theorem from
  that manuscript is quoted.
