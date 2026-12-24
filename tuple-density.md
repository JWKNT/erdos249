# A joint density at the target for every possible prime pair

Use the notation of [the extra bit construction](extra-bits.md).
There are $k$ prime candidates $(t+h_i)/d_i$, with $k$ fixed,
and $r=\binom k2$ possible pairs $e=(i,j)$, $i<j$. For a pair
write $g_e=h_j-h_i$ and $n_e=(t+h_i)/g_e$. The real variable
at its higher bit is
$$
 \frac{2s_{n_e+1}}{n_e+1}
  =\sum_{l\ge1}2^{-l}f(n_e+1+l)+O(1/n_e),
 \qquad f(a)=\varphi(a)/a.
$$
When the later candidate is prime, $f(n_e+1)$ is close to
$b_e=f(d_j/g_e)$. We want the sum on the right near $b_e$.
The difficulty is that we do not know which pair of candidates
will be prime. We prove simultaneous concentration estimates in
the independent residue model for **all** the pairs. We include
multiplicative characters for use in the prime count.

## 1. Model and result

Let $T\to\infty$, $J=\lceil 10T\rceil$, $Y=\exp(10T)$ and
$\Delta=e^{-T}$. We can increase $J,Y$ subject to
$J=O(T),\ \ln Y=O(T)$. Use a class $t=t_0\bmod W$ containing
the divisibility conditions on the multipliers and one extra
power at their primes, as in [the class construction](extra-bits.md#6-preserving-prime-candidates-and-adjusting-the-forward-sums).
In particular each $g_e$ divides $W$ and all its prime factors
divide $W/g_e$. For primes $p\le Y$ dividing $W$ use the fixed
divisibility tests on the forward arguments from the class.
These primes are called fixed. All primes through a sufficiently
large constant $P>2k$ are fixed.

For each other prime $p\le Y$ choose $t\bmod p$ independently
and uniformly avoiding the $k$ distinct vertex residues $-h_i$.
Such a prime is called free. Use the resulting products
$$
 F_{e,l}=\prod_{\substack{p\le Y\\p\mid n_e+1+l}}(1-1/p),
 \qquad Z_e=\sum_{l=1}^J2^{-l}F_{e,l}.
$$
At free primes the test for a hit is
$t\equiv-(h_j+l g_e)\bmod p$. Only one residue of $t$ is
used across all pairs at each prime.

Here are the hypotheses. Section 4 explains how to arrange them.

1. For a sufficiently large fixed $D=D(k)$ call $p>P$ bad if
   it is fixed, or there is any coincidence modulo $p$ among
   the $k$ vertices and the forward offsets
   $h_j+l g_e$ with $1\le l\le\min(J,D\ln p)$. We require
   $$
                 \sum_{\substack{P<p\le Y\\p\ {\rm bad}}}
                                      p^{-1/2}\le 1 .             \tag{1}
   $$
2. Let $b_e$ stay bounded below by a positive constant $b_*$
   and let $z_e=S b_e$ with fixed $3/4\le S\le5/4$. Write
   $F^{(P)}_{e,l}$ for the products using only primes through
   $P$. We require
   $$
     1.15z_e<\tfrac12 F^{(P)}_{e,1}<1.4 z_e,\qquad
              \sum_{l=2}^J2^{-l}F^{(P)}_{e,l}<0.1 z_e.           \tag{2}
   $$
   Take $P$ sufficiently large depending on $k,b_*$.

Let $\psi$ be nonnegative, smooth, compactly supported on
$\mathbb R^r$ and of positive integral. We may take it supported
in any prescribed open orthant. Then
$$
            \mu=\mathbb E\psi((Z-z)/\Delta)\asymp\Delta^r .      \tag{3}
$$
For each free prime we may take a multiplicative character of
any nonconstant affine function of $t\bmod p$ whose root is a
vertex. For a product $\chi$ of these characters, let $q$ be
the largest prime with a nonprincipal character, if one exists.
Uniformly in all such choices,
$$
     |\mathbb E\chi\,\psi((Z-z)/\Delta)|\ll \Delta^r q^{-1/2}.   \tag{4}
$$
We allow any fixed constants in the bounds for $J/T,\ln Y/T$.
The constants in (3)–(4) can depend on the fixed model parameters.

## 2. Uniform decay

Use $e(w)=\exp(2\pi i w)$ in phases. Take $A=10r+20$ and
$u=\|\theta\|_\infty$. We prove
$$
  |\mathbb E\chi\,e(\theta\cdot Z)|\ll (1+u)^{-A}
                       \qquad (u\le e^{2T}),                    \tag{5}
$$
including the trivial twist. For that twist we also allow
multiplying each first term by an arbitrary constant in $[1/4,1]$,
and conditioning the free **nonbad** primes in at most $r$
intervals of total reciprocal sum at most $4r$ on prescribed
allowed residues. The sum bound on the intervals need only
count the nonbad primes.

Assume $u$ sufficiently large. Shorten the lists to
$J_u=\min(J,\lceil (A+4)\log_2 u\rceil)$. The phase error
is $O(u^{-A-2})$. Choose $\alpha\in(0,1/4)$ so small that
the band $u^\alpha<p\le u^{1/2}$ has reciprocal sum exceeding
$20(A+r+2)$ by Mertens' theorem for large $u$. We use
$D>2(A+5)/(\alpha\ln 2)$ in (1). Thus at all nonbad band
primes, the truncated lists have distinct hit residues,
all avoiding the vertices.

Suppose first the twist has at least $s$ nonprincipal factors
at primes $p>u^\alpha$, with $s$ fixed sufficiently large that
$s\alpha>A+3$. Fix everything except $s$ such residues.
At each, keep the record of which shifts were hit, including
the no-hit value. Summing the character against each possible
record and adding the absolute values gives at most
$$
                      \frac{2rJ_u+k}{p-k}.
$$
Indeed there are at most $rJ_u$ hit residues, and the no-hit
sum is bounded by taking the complement in the full field.
Multiply these bounds since the truncated phase is a function
of the records. This gives (5), even with collisions.

Otherwise remove the fewer than $s$ such factors from the
band, together with the bad primes and conditioning intervals.
The bad primes here have reciprocal sum at most $u^{-\alpha/2}$
by (1). Outside the band drop random prime factors above
$u^{A+4}$ from the Euler products only, keeping all fixed or
conditioned factors. The expected phase cost is
$O_r(u\sum_{p>u^{A+4}}1/(p(p-k)))=O(u^{-A-2})$. All factors
of the twist are retained. Fix the residues outside the
remaining band, which fixes the twist.

Use the [marked prime calculation](carry-density.md#3-rapid-decay-in-the-independent-residue-model)
on the coordinate attaining the largest frequency. We spell
out the uniformity needed here. Each band prime can hit just
one of the $r J_u$ shifts, with weight $w_p=1/(p-k-rJ_u)$
for each individual shift relative to no hit. Of the early
shifts $2\le l\le\lfloor(\log_2 u)/4\rfloor$ of our coordinate,
at least any fixed number $a$ are occupied except with
probability $O_a(u^{-A-1})$. Indeed the probability of avoiding
a set of $N$ such shifts is at most
$\exp(-N\sum 1/p)$ over the remaining band. Take a union bound
over $O_a((\ln u)^a)$ possible sets of exceptions, using the
reciprocal sum lower bound. These shifts lie within $J_u$
since $\ln u\le2T$. Also the total hit count is $O(\ln u)$
up to the same probability error by the factorial moment
estimate (8) in the linked proof.

Mark a uniform hitting prime at each of the first $a$ occupied
early shifts of this coordinate. Given the shifts and the
remaining assignment with the marked labels forgotten, restoring
a prime at shift $l$ contributes
$$
          w_p e(-v_l/p),\qquad v_l=\theta_e 2^{-l}F_{e,l}^{\rm rest}.
$$
The probability from choosing the marks is at most one and
independent of the labels being restored. The remaining product
is $\gg1/\ln u$ by Mertens since the retained fixed and
conditioned primes beyond $u^{A+4}$ have bounded reciprocal sum.
Thus $u^{3/4}/(C\ln u)\le |v_l|\le u$.
The [reciprocal exponential sum over primes](carry-density.md#2-an-exponential-sum-over-primes)
with partial summation gives
$$
            \left|\sum_p w_p e(-v_l/p)\right|\ll u^{-\delta}
$$
for some $0<\delta<\alpha/2$ over the available labels.
The conditioning intervals split the band into at most $r+1$
pieces. Deleting bad primes, nonprincipal factors and previously
occupied labels costs $O(u^{-\alpha/2}+u^{-\alpha}\ln u)$.
To impose distinctness of restored primes use inclusion-exclusion.
Every group of $b\ge2$ equal labels costs
$\sum_p w_p^b\ll_b u^{-\alpha(b-1)}$. Thus the saving for
the list is $O_a(u^{-\delta a})$. The remaining assignments
have total probability at most one per list. Choose $a$ with
$\delta a>A+2$ and sum over $O_a((\ln u)^a)$ lists. This proves (5).

For a nonprincipal twist there is also a bound at low frequencies.
For $u\le q^{1/(4r)}$, truncate at
$\min(J,\lceil 4\log_2 q\rceil)$ and use just the single-prime
character estimate at $q$. The result is $O((1+\ln q)/q)$,
including the phase error. Its integral on this cube is
$O(q^{-1/2})$. The integral of (5) above this cutoff is
$O(q^{-1/2})$ as well. In Fourier inversion we have
$$
 \Delta^{-r}\mathbb E\chi\,\psi((Z-z)/\Delta)=
 \int_{\mathbb R^r}\widehat\psi(\Delta\theta)e(-\theta\cdot z)
               \mathbb E\chi\, e(\theta\cdot Z)\,d\theta .
$$
Beyond $u=e^{2T}$ the integral is $O_N(e^{-NT})$ for any fixed
$N$ by rapid decay, sufficient since $q\le Y$. This proves (4)
and the upper bound in (3).

## 3. Positive density at the simultaneous target

Along any sequence pass to a subsequence where $z$ converges to
$z^*$ and at every fixed prime the local data stabilize, including
which primes are bad and the hit residues of each fixed list.
The limiting independent law has (1) for all primes by finite
truncation. It gives a weak limit for $Z$. Indeed the loss from
fixed primes above $M>P$ is at most $M^{-1/2}$ by (1), and
the expected loss from free ones is at most
$\sum_{p>M}1/(p(p-k))$. The shifts have summable weights.
The same proof of (5) works in the limit for every frequency,
including the modifications allowed there. Therefore all these
laws have uniformly bounded continuous densities.

In this limit write the coordinates as $U_e+V_e$ with $U_e$
the first summand and $V_e$ all later terms. With positive
probability simultaneously
$$
             U_e>1.05z_e^*,\qquad U_e\le1.4 z_e^*,
                     \qquad 0\le V_e\le0.1 z_e^* .
$$
Indeed (2) gives the upper bounds, and the preceding estimates
with $M=P$ give the lower bound by Markov's inequality for
large enough $P$. Now replace $U_e$ by $w_e U_e$ independently
for each $w_e\in[1/4,1]$. For each outcome in this event, the
map from $w$ to the modified vector crosses $z^*$ in the
interior with Jacobian $\prod_e U_e>0$. Integrate the
probability of a cube about $z^*$ divided by its volume over
$w$. Fatou's lemma applied first to the outcomes gives a
strictly positive lower limit. On the other hand the uniform
density bound permits dominated convergence in $w$. Hence
some interior $w$ gives a strictly positive density at $z^*$.

Realize this change by taking $r$ successive disjoint intervals
of primes starting arbitrarily far out. For coordinate $e$ use
nonbad primes in its interval until the product of $1-1/p$
first drops below $w_e$. This is possible by (1) and divergence
of the prime reciprocal sum. The total reciprocal sum used
is below $4r$ with the initial cutoff large. At these primes
force the first shift of coordinate $e$ to be hit. In any
fixed finite list of shifts no other term is affected for
large enough cutoff by the noncollision rule. The removed
random factors tend to one in mean. This proves weak convergence
of the conditioned laws to the modified one as the intervals
move to infinity. The uniform integrable bound (5) gives
convergence of the densities at $z^*$. Consequently some fixed
finite conditioning of positive probability gives a positive
density there. The original density dominates that conditional
density times its probability, by continuity.

Finally (5) and Fourier inversion show that along the chosen
subsequence $\Delta^{-r}\mu$ tends to the original limiting
density at $z^*$ times $\int\psi$, strictly positive. The
subsequence argument gives the lower bound in (3).

## 4. Arranging the hypotheses

We give the adjustments for the
[square-root logarithmic gain](gain-scale.md#3-choosing-the-core-progression).
Take its $G\asymp T$. All constants in these comparisons can be
fixed arbitrarily before taking $X$ sufficiently large.
We can use the targets $x_0,x_1$ from that proof and put
$S=1+2x_1$.

**Fixed data.** In the
[initial adjustment of the forward sums](extra-bits.md#6-preserving-prime-candidates-and-adjusting-the-forward-sums)
use a slightly higher first term. Denote by $b_e^0$ the initial
$f(d_j/g_e)$ before changing the gain. For each pair give its
first forward product the target $2.5 S b_e^0$, to relative accuracy
$0.01$. There is room to lower it to this level, since the
initial $\beta$ can be made arbitrarily small in Section 4 of
that proof. Suppress the remaining terms up to a fixed cutoff
so that, even adding the full geometric tail, they contribute
less than $0.05 S b_e^0$ to the weighted sum. This uses exactly
the disjointness of the first offsets in that proof. The cutoff
can be chosen after $b_e^0$ are fixed. As before take $P$
larger than all primes used and enlarge it if necessary by
avoiding the finite lists.

For the new offsets retain the old classes through $P$ as in
[the change of gain](growing-extra-bits.md#2-keep-the-real-conditions-at-fixed-primes).
The products through $P$ at every fixed forward term are
unchanged. For the new $b_e$ we have $1-\xi\le b_e/b_e^0\le1$,
where $\xi<0.01$ is the reciprocal sum allowance in that proof.
This gives (2), with $b_*=\min_e b_e^0/2$. In fact we can use
separate varying targets $z_e$ satisfying
$$
              |z_e/(S b_e)-1|\le 0.02                           \tag{6}
$$
by the same calculation. The proof of (3)–(4) uses only (2)
and a fixed positive lower bound for the $z_e$, so it applies
uniformly to (6).

**Collisions.** In the notation of Section 3 of the
[prime construction](gain-scale.md#3-choosing-the-core-progression)
there are $T_0=M_0^2$ choices in each class with
$U=M_0^3$ and $\ln M_0\asymp_k G$. For any prime above $P$
outside $M_0$ and any two distinct offset expressions from
(1), some variable $h_i$ has a nonzero coefficient in the
difference. Indeed the forward expressions
$(l+1)h_j-l h_i$ are all formally distinct and distinct from
the vertices. The coefficients of the differences are at most
$2D\ln p+2<p$ after enlarging $P$. Conditional on all other
offsets, the collision probability is at most $1/p+1/T_0$
by the independent choices.

The probability of any exact integer coincidence on the whole
list through $J$ is $O_k((J+1)^2/T_0)=o(1)$ by the same argument
over the integers. In its absence all colliding primes are at
most $C_k U(J+1)$. Hence away from this exceptional event the
expected contribution to (1) from coincidences outside $M_0$
is bounded by
$$
 O_{k,D}\left(
    \sum_{a>P}\frac{(\ln a)^2}{a^{3/2}}
     +\frac{\sqrt{U(J+1)}\,(\ln(U(J+1)))^2}{T_0}\right).
$$
The second term tends to zero and the first can be made
arbitrarily small at the outset. All new prime factors of the
gaps outside $M_0$ already occur among the coincidences of
vertices. The other fixed primes above $P$, including the new
reserved primes of $M_0$, the individual multiplier primes
and the primes forcing the preceding block, number $O_k(G)$
and exceed $\exp(c_k G)$ for a constant $c_k>0$.
They contribute $o(1)$. Thus (1) can be imposed by Markov's
inequality along with the existing positive-probability
requirements. The conditions avoiding a possible exceptional
conductor cost only $o(1)$ as before.
