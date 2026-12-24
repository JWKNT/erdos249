# Forced midpoint predictions in the prime lift test

We give a version of the [prime lift test](chen-prime-lifts.md)
in which the predicted residue of the surviving sum is **always
the nonzero midpoint** of a growing dyadic modulus. An initial
calculation on just the base row and the smallest prime row
selects the offset and modulus. This calculation uses no term in
the omitted blocks.

We use two gaps, each a sum of a bounded number of original
strict gaps. The original pairs retain the two drops on every
prime row. The summed gaps give two new unit comparisons, for
which we do not assert strict returns. The argument uses the
density of these sums and a sieve for a shared endpoint.

## 1. The test

Write $L=\ln X$, $B=\ln L$, $a_i=\varphi(i)/2$ for $i\ge3$,
$P_2=0$, $P_i=2P_{i-1}+a_i$, and
$T_i=\sum_{j\ge0}2^{-j-1}a_{i+j}$. Use the parameters and
[interpolation weights](chen-prime-lifts.md#3-choosing-the-rows-and-the-weights)
of the prime lift test,
$$
 B^{C+2}\le Q\le\sqrt{\log_2 X}/100,\quad
 r=\lfloor Q/(10\ln Q)\rfloor,\quad
 D=\lceil\log_2 X\rceil+40Q^2,\quad k=\lfloor D/2\rfloor ,
$$
where $C$ is a sufficiently large absolute constant. Let
$M_*=\lceil2.8X\rceil$. At every sufficiently large $X$ we can
choose $M\in[M_*,M_*+2Q]$, a list of original pairs with the
[prime row drops](chen-prime-lifts.md#2-two-drops-on-each-prime-row),
and two distinct sums $h>h'$ of equally many of their gaps
such that
$$
 1\le d=h-h'\le B^{C_0},\qquad X/Y^2\ll h',h\ll X/Y ,
 \qquad Y=B^a,                                                 \tag{1}
$$
where $a,C_0$ are fixed before $C$. Each sum uses each gap at
most once. The two sums may share terms. There are two links
with the **same upper endpoint** $y=M+h$, and lower endpoints
$x=M,M+d$. Use a common set $\mathcal Q$ of rows, one and
$r$ primes $3\bmod4$ in $(Q,2Q]$. For $0\le s\le r$ put
$$
  n_q(z,t)=q(z+s)-k+t,\qquad
  G_x(s,t)=\sum_{q\in\mathcal Q} c_q
            (T_{n_q(y,t)}-T_{n_q(x,t)}).
$$
Each link in row $q$ uses two unit signs with odd current
pairing. As in the prime lift test the $c_q$ combine the rows.

For **each** $x,s$ there is a shift and a bit count
$$
  0\le t\le Q^{.9},\qquad c\sqrt{\ln Q}\le u\le 2B+1
$$
with $c>0$ absolute, for which
$$
  \sum_{q\in\mathcal Q} c_q
      (P_{n_q(y,t)-1}-P_{n_q(x,t)-1})\equiv 2^{u-1}\pmod{2^u}.
                                                                  \tag{2}
$$
To find them one needs only the last $\lceil2B+2\rceil$ terms
of the prefixes on the first two rows for each trial. Replace
each tail by its first $D$ terms in $G_x$ to get $\widehat G_x$.
Test for
$$
       \operatorname{dist}(\widehat G_x(s,t),\,
                 2^{u-1}+2^u\mathbb Z)>2^{-20Q^2}.             \tag{3}
$$
There are $2(r+1)$ such comparisons after selecting the shifts.
At each endpoint $z=x,y$ the entire block $z+s,\ldots,z+s+r-1$
and all its multiples are omitted in that comparison, including
in its prefix calculation.

A hit on unbounded scales implies irrationality of
$S=\sum_{i\ge1}\varphi(i)2^{-i}$. Conversely for any allowed
$Q=Q_X$ with $Q_{X+1}/Q_X\to1$, irrationality implies unbounded
scales at which **every** selection as above gives a hit.
One may take the upper end rounded down, with
$r\asymp\sqrt{\ln X}/\ln\ln X$. We prove the residue (2)
unconditionally. We do not prove that the surviving terms
violate its prediction in (3).

## 2. Selecting a shift against a fixed lower endpoint

Fix the smallest prime $p\equiv3\bmod4$ in $(Q,1.1Q]$,
which exists by the prime number theorem in a fixed progression.
We will take the other prime rows above $1.4Q$. Then
$2\Vert c_1$, $c_p$ is odd, and all remaining weights vanish
modulo $2^{\lceil 3B\rceil}$ by the
[weight valuation formula](chen-prime-lifts.md#3-choosing-the-rows-and-the-weights).
The argument below is uniform in **every** such choice of weights.

Fix $M$ in the indicated range and any $x=M+w$,
$0\le w\le B^{C_0}$. For now let $y=M+h$ with $h$ uniform
on the integers $[1,X]$. We show that outside probability
$O(Q^{-.09})$, (2) is possible for this $x$ at **all**
$s\in[0,r]$ and all weights just described. The constants allow
$C$ sufficiently large. In the next section we will use this
estimate for the actual sums.

Fix one $s$. Set
$$
 m=\lfloor c_*\sqrt{\ln Q}\rfloor,\quad
 V=\sqrt{B\ln Q},\quad H=\lfloor2B-.08V\rfloor,
 \qquad J=\lceil Q^{.75}\rceil
$$
with $c_*>0$ sufficiently small. First find $J$ distinct trials
$t\in[1,Q^{.9}-1]$ at which
$$
    2^m\mid a_{n_q(x,t-i)}
                    \qquad(q=1,p,\quad 0\le i\le m).           \tag{4}
$$
Use one distinct prime $1\bmod 2^{m+1}$ of size $\exp(O(m))$
per condition, requiring it to divide the argument. These primes
exist by [Linnik's theorem](https://arxiv.org/abs/0906.2749)
applied to distinct lifts of that class modulo $2^{2m+2}$.
The conditions prescribe a single class of $t$ by CRT, of
modulus at most $\exp(O(m^2))\le Q^{.1}$. This supplies the
trials independently of $y$.

For the upper endpoint, retain the primes
$$
             L^{20}<l\le Z=X^{1/B^5}
$$
and give each divisor $l$ of an argument weight $v_2(l-1)$.
Denote the sum of the retained weights at $n_q(y,t)$ by
$Z_q(t)$. The following estimates are used below.

* For any at most 24 distinct trials the joint law of the two
  sums per trial differs by $O(L^{-19})$ in total variation
  from independent copies of
  $Z^*=\sum_{j\ge1}jN_j$, with independent Poisson counts of means
  $\lambda_j=\sum_{L^{20}<l\le Z,\ v_2(l-1)=j}1/l$ over primes.
* Uniformly in the range of $Q$,
  $$
   \Pr(Z^*\ge 2B-.04V)=1-o(1),\qquad
   \Pr(Z^*\le 2B-1.8V)\ge Q^{-.44}.                          \tag{5}
  $$
* On the **base row** the part of $v_2(\varphi(n_1(y,t)))$
  omitted by $Z_1(t)$ exceeds $1.68V$ with probability
  $\ll Q^{-1.60}$. On either row, for any one argument with
  $0\le i\le m$, the probability that
  $2^m\nmid a_{n_q(y,t-i)}$ is at most $\exp(-(1-o(1))B)$.

Here and in the proof of these estimates all probabilities for
$y$ concern the uniform auxiliary choice, with no primality
requirement. First we deduce (2). By the last bound, (4) holds
on the upper side too for all trials and all $s$, except with
probability $O(Q^{1.75} (m+1)\exp(-(1-o(1))B))=O(Q^{-.2})$.

Write $A_z(t)=c_1a_{n_1(z,t)}+c_p a_{n_p(z,t)}$.
For a fixed choice of weights at least half the trials have the
same answer to $2^H\mid A_x(t)$. In fact the number of possible
patterns of answers is at most $J+1$. For each trial the test
is a linear congruence in $c_1/c_p$ modulo $2^H$, hence empty,
universal or a single class modulo a power of two. These classes
are nested or disjoint. A membership pattern is determined by
the smallest containing class, or by membership in none.

On the chosen half of the trials require the following events
in the retained sums.

* If $2^H\nmid A_x(t)$, require both sums to be at least
  $2B-.04V$. This ensures $2^H\mid A_y(t)$.
* If $2^H\mid A_x(t)$, require $Z_p(t)\ge 2B-.04V$ and
  $Z_1(t)\le 2B-1.8V$. Provided the omitted base weight is
  at most $1.68V$, this ensures $2^H\nmid A_y(t)$, since
  $v_2(c_1a_{n_1(y,t)})=v_2(\varphi(n_1(y,t)))$ and the
  other summand has valuation at least $H$.

For either event its probability in the independent model is
at least $Q^{-.45}$. If $W$ counts successes on this half and
$\mu$ is the model mean, then $\mu\gg Q^{.30}$ and
$$
      \Pr(W<\mu/2)\ll \mu^{-12}+(J/\mu)^{24}L^{-19}.
$$
Indeed the model's centered 24th moment is $O(\mu^{12})$
by independence, since every index in a surviving product
occurs at least twice and each centered power has absolute
expectation at most twice the success probability. The first
estimate above transfers the moment with error $O(J^{24}L^{-19})$.
The displayed probability summed over $J+1$ patterns and all
$s$ is $O(Q^{-1})$. For each $s$ the expected number of trials
with excessive omitted base weight is $O(J Q^{-1.60})$.
Markov's inequality shows that fewer than $JQ^{-.45}/8$ such
trials occur simultaneously at each $s$, except with probability
$O(Q^{-.15})$ over all $s$. This last deletion is independent
of the weights.

Thus for every $s$ and choice of weights some trial has
$A_y(t)-A_x(t)$ nonzero modulo $2^H$. Let $U(t)$ denote the
left side of (2). By (4) on both sides, $U(t)$ and $U(t+1)$
are multiples of $2^m$. Their recurrence gives
$$
             U(t+1)-2U(t)\equiv A_y(t)-A_x(t)\pmod{2^H}.
$$
One of these two prefixes therefore has valuation in $[m,H)$.
Use its offset and take $u$ one more than that valuation.
This proves the claimed shift selection, with room in the
exceptional probability.

### Proof of the probability estimates

At each retained prime the at most 48 affine forms have
distinct roots in $h$. Within a row this follows from the
distinct shifts. A cross-row equality would require
$p(k-t)=k-t'$ modulo $l$, impossible since the difference
is nonzero with absolute value $O(QL)<L^{20}$. Here
$k\asymp L$ and the trials are $o(Q)$. Use the
[record comparison](midpoint-law.md#the-retained-primes)
with truncation $\lceil B^2\rceil$ and boundedly many forms.
The Bonferroni tails are $\exp(-\Omega(B^2\ln B))$ and
CRT rounding costs $X^{-1+o(1)}$. Replacing each independent
categorical record by independent Poisson arrivals costs in
total $O(\sum_{l>L^{20}} l^{-2})=O(L^{-20})$. This proves
the first estimate. For one shifted argument the unweighted
retained count likewise compares to a Poisson count of mean
$B+O(\ln B)$. The probability of at most $m=O(\sqrt B)$
divisors is $\exp(-(1-o(1))B)$, giving the last divisibility
bound since each divisor supplies a factor two.

By the [weighted prime sums](prime-poisson.md#1-weighted-prime-sums)
we have $\lambda_j=(B+O(\ln B))2^{-j}+O(2^{-j/2})$.
Consequently $Z^*$ has mean $2B+O(\ln B)$ and variance $O(B)$,
proving the upper-side estimate of (5) by Chebyshev.
Here are details of the lower-side bound to keep the constants
uniform. Write
$$
  K(z)=\frac{e^z}{2-e^z}-1,\quad
  I(x)=x z-K(z),\qquad K'(z)=x\le2.
$$
On $-1\le z\le0$ the log moment generating function of $Z^*$
is $BK(z)+O(|z|\ln B)$, with errors $O(\ln B)$ on the first
two derivatives. Put $x=2-1.8\sqrt{\ln Q/B}$.
Then
$$
                  B I(x)\le .42\ln Q .
$$
Indeed $I(2-d)/d^2$ is increasing in $d>0$ for $d<2$,
by $I(2)=I'(2)=0$ and $I''(x)=1/K''(z)$ decreasing in $x$.
Here $\ln Q/B\le1/2$, and at $d=1.8/\sqrt 2$ direct
substitution gives $I(2-d)<.207$ using
$e^z=(4x+2-\sqrt{16x+4})/(2x)$.

Tilt by the parameter $z$ with $K'(z)=x-C_1/\sqrt B$ for a
large absolute $C_1$. Then $-1<z<0$, $|z|\ll\sqrt{\ln Q/B}$,
and the tilted mean is $Bx-C_1\sqrt B+O(\ln B)$ with variance
$O(B)$. By Chebyshev at least half the tilted mass is in
$[Bx-2C_1\sqrt B,Bx]$. Undoing the tilt costs at most
$\exp(BI(x)+O(|z|(\sqrt B+\ln B)))$ there. The error in the
exponent is $o(\ln Q)$, proving (5).

Finally put $z_*=1.99$. For the omitted odd primes one has
$$
  \sum_{l\le 6X,\ l\notin (L^{20},Z]}
                      \frac{z_*^{v_2(l-1)}}l\ll\ln B
$$
with the sum over odd primes. For $l\le L^{20}$ use the
bound $O(2^{-j}(1+\ln\ln(L^{20})))$ for the reciprocal sum
at $l\equiv1\bmod 2^j$. For $Z<l\le 6X$ and $2^j\le\sqrt Z$ use
$O(2^{-j}(1+\ln(\ln(6X)/\ln Z)))$. Both follow by
Brun–Titchmarsh on dyadic intervals, counting the first
interval starting at $2^j$ trivially. In the second bound
$\ln(u/2^j)\ge (\ln u)/2$ for $u\ge Z$. When $2^j>\sqrt Z$
use the first bound through $6X$ and sum its exponentially
small tail in $j$.
The moment at two from $(v_2(n)-1)_+$ is bounded since $z_*<2$.
On the base row the argument ranges over consecutive integers
in $[1,6X]$. Expanding the moment by nonnegative divisors
and summing first over this whole interval gives expectation
$\ll B^{O(1)}$ by the Euler product, since multiples of $d$
number at most $6X/d$. Thus Markov gives
$B^{O(1)}z_*^{-1.68V}\ll Q^{-1.60}$, since
$1.68\sqrt2\ln(1.99)>1.63$ and $C$ can be taken sufficiently
large. No upper estimate for the omitted marks of the prime
row is used.

## 3. Producing the common upper endpoint

Take the uniform gap distribution $\mu$ on the
[original edges after the prime-row deletions](chen-prime-lifts.md#2-two-drops-on-each-prime-row),
before extracting any signed sum. By the
[gap moment bound](chen-gap-walk.md#4-a-moment-bound-for-gaps)
and its nonnegative majorant, there are fixed $k_0,C_2$ with
$$
               \sum_h \mu^{*k_0}(h)^2\ll B^{C_2}/X .
$$
Indeed $\mu\ll B\nu$ for the same majorant $\nu$ there, so
positivity of convolution and Parseval give this estimate.
The constants are independent of $C,Q$. We choose $C_0>C_2+4$
and only then choose $C$ sufficiently large.

Put $k'=k_0+40$. Let $h$ be the sum of $k'$ independent draws
and let $M$
be independent and uniform on the allowed integers. The draws
are site-disjoint except with probability $O(X^{-.2})$ by
the incidence bound for original edges. Their sum lies in
$[1,X]$ eventually. For fixed $M$, by Section 2 the number
of integers $h$ failing its conclusions at even one
$0\le w\le B^{C_0}$ is $O(X B^{C_0}Q^{-.09})$.
Convolution by a probability measure does not increase the
squared norm, so Cauchy–Schwarz gives probability
$O(B^{(C_0+C_2)/2} Q^{-.045})=o(1)$ under the sum law.
This is why we use sums of a fixed number of gaps.

For a prime $p'$ in $(Q,2Q]$ require that it divide none of
$$
          M+i,\quad M+h+i\qquad
              (0\le i\le 2r+\lceil B^{C_0}\rceil).
$$
At fixed $h$ the loss over $M$ is $O(r/Q)=o(1)$, uniformly.
Consequently with probability $1-o(1)$ the smallest prime
$p$ passes and at most an $o(1)$ fraction of the primes
$3\bmod4$ in $(1.4Q,2Q]$ fail, by Markov.

We also need the
[multiple separation](chen-prime-lifts.md#3-choosing-the-rows-and-the-weights)
for both links, initially for the mandatory prime $p$.
Exclude $h$ if for some $0\le w\le B^{C_0}$ and some integer
$1\le f\le 4Q$ one has
$$
 |p z-f z'|\le 20QD,\qquad
            (z,z')=(M+h,M+w)\ \text{in either order}.
$$
At fixed $M,w,f$ this excludes $O(QD)$ integers by linearity
in $h$. Their total over all choices is $X^{o(1)}$, hence
the cost is negligible by the same collision estimate.

Fix an $M$ with at least half the probability mass of the
draws surviving all these requirements. Draw
$\lceil X^{.05}\rceil$ independent original edges at this fixed
$M$. With probability $1-o(1)$ their sites are all different.
The expected fraction of good $k'$-subsets is at least one half.
The expected collision probability of two independent uniform
$k'$-subsets conditional on the draw is $O(B^{C_2}/X)$.
More than 40 shared slots have probability $O(X^{-2.05})$.
Otherwise cancel the common slots and use the same squared
norm bound on the unmatched sums. Thus with positive probability
all sites are distinct, at least a quarter of the subsets
are good and the collision probability is $O(B^{C_2}/X)$,
by Markov with a sufficiently large fixed constant. Apply
Cauchy–Schwarz to obtain $\gg X/B^{C_2}$ distinct good sums
in $[1,X]$. Take the two consecutive sums of smallest distance,
giving (1). The list consists of the original edges in their
union, counted just once each.

Use the conditions for the **larger** sum $h$, so the lower
endpoints $M,M+d$ are both covered. For either link and
either ordering, a violation $|p' z-fz'|\le20QD$ at any
$p'\in(1.4Q,2Q]$ has $|p'-f|\ll Q/Y+1$ by (1).
For each difference $p'-f$ at most one prime can violate
the bound since the slope in $p'$ has magnitude $\gg X/Y^2$.
The loss $O(Q/Y+1)$ is negligible compared to $Q/\ln Q$.
On row one separation holds automatically. We can now choose
the other $r-1$ primes satisfying both requirements, since
there were $(.3+o(1))Q/\ln Q$ prime candidates in this range.
Section 2 applies to the resulting weights.

Choose a common positive position on each row $q$ at a prime
$3\bmod4$ in $[1.46qX,1.48qX]$. Require the half-totients
at the positions to its left at distances $qh,qh'$ and
at the scaled original gaps to be even. This is possible by
the [translated-prime bound](pair-split.md#4-obtaining-the-odd-pairing)
on the bounded list of nonzero gaps. With the larger center
over the positive position, the new depths lie between
$(1.32-o(1))qX$ and $(1.34+o(1))qX$. All positions are legal
and the original depths still have the stated properties.

## 4. Omissions and the criterion

At either endpoint the omitted row terms lie at offsets
$k-t+qi$ from the shifted start for $0\le i<r$. They are
inside the tail window since $t\le Q^{.9}=o(k)$ and
$k+2Qr<D$. Their combined coefficients vanish by
[the interpolation identities](chen-prime-lifts.md#3-choosing-the-rows-and-the-weights),
as the shift multiplies every coefficient by the same power
$2^t$. The prefix trials end well before the omissions.
No other multiple of a base argument being omitted can occur
in the prefix trials or tail windows. At the same endpoint
the only possible multiplier is the row number. At the
opposite endpoint a possible multiplier would be at most $4Q$
and would violate the separation in Section 3. The $O(B)$
extra prefix length is covered by the $20QD$ margin.

Suppose $S$ is rational. The odd denominator part of $S-3/4$
divides $2^g-1$ for every original gap $g$ eventually, by
[the initial rounding argument](chen-prime-lifts.md#5-why-a-hit-suffices-and-what-is-open).
Thus it also divides $2^{qh}-1$ and $2^{qh'}-1$.
The identity $P_{i-1}+T_i=2^{i-2}(S-3/4)$ now gives
$G_x(s,t)+U(t)\in 2^u\mathbb Z$ for large $X$, uniformly
since the least argument is of order at least $X$ and
$u=O(B)$. Hence (2) puts the true measurement at precisely
the midpoint residue. The [truncation bound](chen-prime-lifts.md#4-the-finite-test)
is still $<2^{-20Q^2-2}$, since the starts change by $o(X)$.
There is no hit eventually.

Conversely suppose all the tests fail, and set
$R=\lceil Q^{.9}\rceil$. Each $G_x(s,t)$ is within
$2^{1-20Q^2}$ of an integer. The tail recurrence gives
$G_x(s,t)\equiv 2^t G_x(s,0)\pmod1$, so
$$
                \|2^R G_x(s,0)\|\le 2^{R+1-20Q^2}
$$
for every $x,s$, regardless of the chosen offsets. Use
$F(z)=\prod_{q\in\mathcal Q\setminus\{1\}}(z-2^q)$
on the shifts $0\le s\le r$ as in the
[elimination argument](chen-prime-lifts.md#5-why-a-hit-suffices-and-what-is-open).
Its coefficient norm is at most $2^{Q^2}$. Subtract the two
results so that the common upper endpoint cancels. We obtain
$$
 \|m_X2^{M-k-2}(S-3/4)\|\le 2^{-18Q^2},\qquad
     m_X=2^R |c_1F(2)|(2^d-1)\in[1,2^{8Q^2}]\cap\mathbb Z .
$$
Here $|c_1|\le 2^{6Q^2}$, $|F(2)|\le 2^{2Qr}$ and
$d\le B^{C_0}=o(Q)$. The moving exponent uses $M$ alone,
which is why the endpoints were aligned on the larger side.
Consecutive scales have exponent drift $o(Q_X^2)$ if
$Q_{X+1}/Q_X\to1$. The same two-approximant argument as in
the linked proof forces rationality if there is a failing
choice at every sufficiently large scale.
