# A drop in the gcd of the minors at width four

Let $P$ be uniform among primes $X<P\le2X$ with $P\equiv3\bmod4$.
Use $d=P-1$, $a_n=\varphi(n)/2$ and the notation of
[the projection index](height-product.md#2-the-exact-index-for-every-width).
In particular put
$$
 m_1=\binom{a_P}{a_{2P-1}},\qquad
 m_2=\binom{a_{P+1}}{a_P},\qquad
 m_3=\binom{a_{P+2}}{a_{2P+1}},\qquad
 D_{ij}=\det(m_i,m_j).
$$
Then $\Delta=D_{12}$ is odd and
$$
 \delta_3=|\Delta|,\qquad
 \delta_4=\gcd(D_{12},D_{13},D_{23}).
$$
The primitive generator of the relations on $m_1,m_2,m_3$ is
$$
 (c_1,c_2,c_3)=\pm(D_{23},-D_{13},D_{12})/\delta_4,
 \quad c_3=\delta_3/\delta_4>0,
 \tag{1}
$$
with sign fixed by the last condition. It gives the generator
$k=(-2c_1,c_1-2c_2,c_2-2c_3,c_3)$ of the projection kernel
in [the experiment](experiments/three.md#1-why-the-fourth-column-helps-both-minima-together).
Write $\ln$ for natural logarithms.

**Theorem.**

* For every $H=H(X)\ge1$ with $\ln H=o(\ln X)$, with probability
  tending to one, $\delta_3/\delta_4>H$ and $\delta_4<X^2/H$.
* With probability bounded below by a positive absolute constant,
  $$
   \delta_3/\delta_4>X^{0.138}.
   \tag{2}
  $$
  On the same event $\|k\|_\infty>X^{0.138}$ and
  $\delta_4\ll X^{2-0.138}$.

In particular the latter upper bound holds there for
$g_4=\gcd(V_0,V_1,V_2,V_3)$ since $g_4\mid\delta_4$.
The projection indices $I_h=\delta_h/g_h$ have ratio
$I_3/I_4=(\delta_3/\delta_4)(g_4/g_3)$. The theorem does not
bound the compensating factor $g_3/g_4$, so it gives no such
lower bound on the ratio of the two indices.

## 1. Almost all primes

We prove a small-relation estimate with just the first row.
For $H$ as in the first assertion,
$$
 \Pr\left(\exists\, (u_1,u_2,u_3)\in\mathbb Z^3:
 \ \max |u_i|\le H,\ u_3\ne0,\
 u_1 a_P+u_2a_{P+1}+u_3a_{P+2}=0\right)
 \ll\sqrt{\frac{\ln(H+1)+\ln\ln X}{\ln X}} .
 \tag{3}
$$

Take $z=(H+1)^3(\ln X)^8$ and
$y=\exp(\sqrt{\ln z\ln X})$. For large $X$ we have
$z<y^{1/4}$ and $y\le X^{1/8}$. Record the primes $\ell\le y$
dividing $(P+1)(P+2)$, labeling each by which argument it divides.
Let $R$ be their squarefree product. By the
[Brun–Titchmarsh bound](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
each such prime occurs with probability $O(1/\ell)$, allowing
the prime 2 separately. Hence $\mathbb E\ln R\ll\ln y$ by the
prime number theorem and partial summation, giving
$\Pr(R>X)\ll(\ln y)/\ln X$.

Except with probability $O((\ln z)/\ln y)$ some prime
$z<q\le y^{1/4}$ divides $P+2$. Indeed sift $P$ by all odd primes
up to $X^\alpha$ for a sufficiently small absolute $\alpha>0$,
forbidding also $P\equiv-2\bmod q$ in this band. The
[Selberg upper bound](odd-valuations.md#11-a-sieve-in-one-progression)
applies unchanged with one or two forbidden classes according
to the prime. In that proof take local densities $r_\ell/\ell$
with $r_\ell\le2$ both in the sieve weights and in the estimate
of the mean logarithm. Its main term is bounded by a constant times
$$
 X\prod_{2<\ell\le X^\alpha}(1-1/\ell)
 \prod_{z<q\le y^{1/4}}\left(1-\frac1{q-1}\right)
 \ll \frac X{\ln X}\frac{\ln z}{\ln y}
$$
by Mertens' estimates, and the $O(X^{6/100})$ error is negligible.
Divide by the sample size $\asymp X/\ln X$ from the
[prime number theorem in progressions](https://kskedlaya.org/ant/chapter-11.html).

Retain $R\le X$ and remove one such $q$ from the record. Write
$R_0=R/q$ and $f_i$ for the remaining product of $1-1/\ell$ at
argument $P+i$, $i=1,2$. After dividing the relation by $P/2$,
$$
 \left|u_1+u_2 f_1+u_3 f_2(1-1/q)\right|
 \ll H(\ln X)/y .
 \tag{4}
$$
This uses $\varphi(m)/m=\prod_{\ell\mid m}(1-1/\ell)$, at most
$O(\ln X)$ prime factors above $y$ and $P\asymp X$. For fixed
residual record and $u_2,u_3$ there is at most one possible
$u_1$ even before specifying $q$, since $H/z+H(\ln X)/y=o(1)$.
For these coefficients distinct $q$ give values separated by
at least $f_2 y^{-1/2}\gg y^{-1/2}/\ln y$, using the
[prime product bound](carry-density.md#2-an-exponential-sum-over-primes).
This exceeds twice the error in (4), so at most one $q$ works.

A completed record gives one residue for $P\bmod R_0q$, hence
at most $2X/(R_0q)$ integers in the interval since $R_0q\le X$.
This is an upper bound even without enforcing absence of omitted
hits. Therefore (4) accounts for at most
$$
 \ll XH^2 z^{-1}\prod_{\ell\le y}(1+2/\ell)
 \ll XH^2 z^{-1}(\ln y)^2
$$
integers. We sum over all residual records by allowing each prime
either label or neither. This bound divided by the prime sample
size, together with the two discarded proportions, proves (3).

Since $|D_{ij}|\ll X^2$, (3) applied to (1) with cutoff $C H$
gives $\delta_4<X^2/H$ with high probability for a large absolute
$C$. Also $\Delta\gg X^2/\ln X$ with high probability. Indeed
$P+1$ has an odd prime divisor $r\le\ln X$ with high probability.
For each fixed cutoff the limiting proportion avoiding all such
primes up to it is the product of $1-1/(r-1)$ over those primes,
by the prime number theorem in fixed progressions. The products
tend to zero. With such a divisor present,
$a_{P+1}\le(P+1)(1-1/r)/4$ and $a_{2P-1}\le P-1$, yielding
$$
 \Delta\ge\frac{P-1}{4}\left(\frac{P+1}r-2\right).
$$
Consequently $\delta_3/\delta_4\le H$ would give a relation in
(3) of height $O(H\ln X)$ on this event. This proves the first
assertion.

## 2. Four simultaneous records on a positive proportion of primes

For (2) restrict to $P\equiv11\bmod12$, a positive proportion
of the original sample. All probabilities in this section use
that subsample. The four arguments to be recorded are
$$
 P+1,\quad P+2,\quad 2P-1,\quad 2P+1.
$$
The first is divisible by 12, so
$a_{P+1}\le(P+1)/6$ and $\Delta\gg X^2$ on this subsample.
Use the following fixed exponents, written as exact decimals,
$$
 c=0.138,\qquad u=0.104,\qquad v=0.10425,\qquad
 a=0.2085,\qquad r=0.041.
$$
Write $\log_X m=(\ln m)/\ln X$. At each prime
$5<\ell\le y=X^a$ the four divisibility conditions prescribe
distinct nonzero residues for $P\bmod\ell$. Record the argument
hit, if any. For smaller primes keep the residue of $P\bmod60$.
Let $R$ be the product of the hitting primes **above 5** and set
$$
 D=\log_X R,\qquad
 Z=\sum_{\substack{5<\ell\le X^r\\\ell\text{ hits}}}\log_X\ell .
$$
In the band $X^u<q\le X^v$, let $J,J'$ count primes hitting
$P+2,2P+1$, respectively.

**Claim.** With probability bounded below by a positive constant,
$J J'>0$ and $D\le1$.

Use the model in which the residues for primes above 5 are
independent and uniform on the nonzero classes. In the two
expectations
$$
 \mathbb E W,\quad\mathbb E(WD),\qquad
 W=JJ'(6-Z/r)^2 ,
 \tag{5}
$$
replacing the actual law by the model costs $o(1)$.
Indeed every term of the expansion specifies hit classes at
primes of product at most
$$
 X^{2v+2r+a}=X^{0.499}.
$$
For repeated primes discard inconsistent classes and impose each
remaining class only once. Together with $P\equiv11\bmod12$ the
specified classes give a single reduced class for the combined
modulus. Each modulus has bounded multiplicity since at most five
prime slots and four labels are used and all coefficients are
bounded. Thus
[Bombieri–Vinogradov in the prime-counting form, Maynard, Theorem 13](https://ems.press/content/book-chapter-files/33121?nt=1#page=13)
at $X$ and $2X$ gives the assertion, as in the
[prime comparison, equation (6)](prime-poisson.md#2-replacing-the-retained-prime-records).
The extra factor 12 still leaves the moduli below $X^{0.4995}$
for large $X$. The congruence modulo 5 plays no role in (5).

In the model $\mathbb E JJ'\to(\ln(v/u))^2>0$, since the
reciprocal sum with weights $1/(q-1)$ tends to $\ln(v/u)$
and the possible diagonal costs $o(1)$. The small-prime variable
$Z$ is independent of $J,J'$. Its mean, variance and centered
third moment are respectively
$$
 4r+o(1),\qquad 2r^2+o(1),\qquad 4r^3/3+o(1).
$$
Indeed for $j=1,2,3$, the prime number theorem gives
$\sum_{5<\ell\le X^r}4(\log_X\ell)^j/(\ell-1)\to4r^j/j$.
Higher powers of the Bernoulli probabilities in the moments
cost $o(1)$ by convergence of $\sum_\ell(\ln\ell)^j/\ell^2$.
Cross terms in the second and third centered moments vanish by
independence. Hence
$$
 \mathbb E(6-Z/r)^2=6+o(1),\qquad
 \frac{\mathbb E[Z(6-Z/r)^2]}{\mathbb E(6-Z/r)^2}
 =4r-\frac{10r}9+o(1).
$$
For the second identity expand with $(Z-4r)/r$ of limiting mean
zero, variance two and third moment $4/3$.

Conditional on any specified pair of distinct hits counted by
$JJ'$, all other primes above $X^r$ remain independent. Thus
$D-Z$ has conditional mean at most $4(a-r)+2v+o(1)$, counting
the two specified primes at their maximum log size. Summing over
the specified pairs and using the small-prime computation gives,
in the model and therefore in the actual sample,
$$
 \mathbb E W\longrightarrow6(\ln(v/u))^2,\qquad
 \frac{\mathbb E(WD)}{\mathbb E W}
 \le 4a+2v-\frac{10r}9+o(1)<0.998
 \tag{6}
$$
for all sufficiently large $X$. Here $4a+2v=1.0425$. On actual
integers $W$ is bounded by an absolute constant since the product
of the four arguments is $O(X^4)$ and $q>X^u$ for each counted
prime. By (6), $\mathbb E[W\mathbf1_{D\le1}]\ge\mathbb E[W(1-D)]$
is bounded away from zero. This proves the claim.

## 3. Recovering the coefficients and the two prime labels

Retain the event in the claim and remove one hitting prime $q$
from $P+2$ and one $q'$ from $2P+1$ in the band. They are distinct.
Write $R_0=R/(qq')$. Denote by $f_1,f_2,f_3,f_4$ the remaining
products of $1-1/\ell$ for the four arguments in the displayed
order, including $2,3,5$ when appropriate. In particular
$f_1\le1/3$ and every $f_i\gg1/\ln y$.

Suppose (1) has $1\le c_3\le H=X^c$. The determinant bound on
this sample implies $|c_1|+|c_2|\ll c_3$, since
$(c_1,c_2)^{\mathsf T}=-c_3 M^{-1}m_3$ for $M=(m_1,m_2)$.
Normalize the two equations by dividing by $P/2$. Truncating the
totient products at $y$ as in (4) gives
$$
 \begin{aligned}
 |c_1+f_1 c_2+f_2(1-1/q)c_3|&\ll c_3(\ln X)/y,\\
 |2f_3 c_1+c_2+2f_4(1-1/q')c_3|&\ll c_3(\ln X)/y .
 \end{aligned}
 \tag{7}
$$
For clarity $a_{2P}=a_P$, so the coefficient of $c_2$ on the
second line comes from the prime $P$. All errors from replacing
linear arguments divided by $P$ with their limiting constants
are $O(c_3/X)$.

Fix a residual record and an integer $c_3$ in this range. The
matrix with rows $(1,f_1)$ and $(2f_3,1)$ has determinant at
least $1/3$ and bounded inverse. Replacing $1/q$ and $1/q'$ by
zero in (7) therefore places $(c_1,c_2)$ within
$O(c_3 X^{-u})$ of a fixed point. There are
$O((1+c_3 X^{-u})^2)$ possible integer pairs.

For each such triple the first line of (7) confines $1/q$ to an
interval of length $O((\ln X)^2/y)$. The second gives the same
bound for $1/q'$ independently. In either interval the sum of
reciprocals of the allowed primes is
$$
 \ll X^{-u}+X^v(\ln X)^2/y\ll X^{-u},
 \tag{8}
$$
since $a-v>u$. Indeed if $q_0,q_1$ are the smallest and largest
allowed primes, their number is at most
$1+q_0q_1|1/q_0-1/q_1|$, and each reciprocal is at most $1/q_0$.

The completed record with $R=R_0qq'\le X$ contributes at most
$2X/(R_0qq')$ integers $P$ by the Chinese remainder theorem,
using just its positive labels above 5. Sum over all allowed
reinsertions via (8), and all residual records using
$\sum 1/R_0\ll\prod_{5<\ell\le y}(1+4/\ell)\ll(\ln y)^4$,
with the choices modulo 60 absorbed in a constant. Multiple
ways to remove a hit can only increase the upper bound.
After dividing by the sample size the probability of the event
in the claim together with $c_3\le H$ is at most
$$
 \ll (\ln X)^5 H(1+H X^{-u})^2 X^{-2u}
 \ll (\ln X)^5 X^{3c-4u}=o(1),
$$
since $3c-4u=-0.002$. This proves (2).

The quadratic weight in (5) increases the range of this argument.
Without it the direct first-moment estimate needs $4a+2v<1$.
With $a$ just above $2u$, $v$ just above $u$, the additional
condition $3c<4u$ then gives every $c<2/15$. The weight allows
the explicit choice above. A stronger weight alone cannot push
this particular calculation to $c=1/4$. Even before the weight
is inserted, transferring the first moment of the record size
with both hits by this use of Bombieri–Vinogradov requires
$2v+a<1/2$. With $a-v>u$, this implies $4u<1/2$ and so
$3c<4u$ requires $c<1/6$.
