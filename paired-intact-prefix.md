# A one-sided comparison at exactly frequency one

Use the [intact disjoint trial](paired-disjoint.md#1-the-statistic)
at full length $m$ with the original strict odd pair. We compare
the actual and true omitted cosines, on **all $N$ rows together**
and both references, without a frequency shift. There is no
additive error in the one-sided estimate. Equality remains
possible. All assertions below are unconditional except where
a hypothesis is stated explicitly.

Fix the gap $G$ and step $h=3H$ at any sufficiently large scale.
Write $B=\ln m$, $R=2N-1$ and $e(x)=\exp(2\pi i x)$. Use the
consecutive scan of $t=3n-3+j$ from the original test. Put
$$
 \begin{aligned}
 A_{r,i}(t)&=D_m^t(2r)-D_m^t(i),\\
 U_{r,i}(t)&=A_{r,i}(t)-D_\infty^t(2r)+D_\infty^t(i),\\
 x_{r,i}(t)&=\operatorname{ctr}(A_{r,i}(t)-U_{r,i}(t)),\\
 d_{r,i}(t)&=1-\cos(2\pi x_{r,i}(t)).
 \end{aligned}
$$
For any left endpoint $a$ in the scan, define the two unnormalized sums
through $z$ by
$$
 \begin{aligned}
 C_i(z)&=\sum_{r=N}^{R}\sum_{t=a}^z
    \left(\cos(2\pi U_{r,i}(t))-\cos(2\pi A_{r,i}(t))\right),\\
 D_i(z)&=\sum_{r=N}^{R}\sum_{t=a}^z d_{r,i}(t).
 \end{aligned}
$$

**Theorem.** Take any consecutive interval of $T$ possible
endpoints $z$ in the scan with
$$
             z-a\ge 4Nh,\qquad \ln T/\ln m\longrightarrow\infty .
$$
For example one may take the last $\lceil\sqrt X\rceil$
starts with $a$ at the beginning of the scan. The inequalities
$$
                 \boxed{C_i(z)\ \ge\ (1-O(1/B))D_i(z)}            \tag{1}
$$
hold for both references simultaneously on at least a
$3/10-o(1)$ fraction of these endpoints. For either reference
separately the fraction is at least $1/2-o(1)$. These are
unweighted prefixes with all the original slots. In addition
for **every** $z$ with $z-a\ge4Nh$ we have
$$
         |C_i(z)-D_i(z)|\ll B^{-1}(D_i(z)+1).                  \tag{2}
$$
If any one row of reference $i$ has reached distance at least
$1/4$ by $z$ within the prefix, (1) holds at that $z$ for this
reference, with $D_i(z)\ge1$.

The endpoint term in (2) is independent of the number of rows.
In normalized means it is $O(1/(BN(z-a+1)))$. At endpoints
satisfying (1), equality $C_i(z)=0$ requires the actual phases
to match their omissions **in every row at every time** in
the prefix. Rationality would force that equality eventually.
We do not prove strictness on an unbounded sequence of scales.

## 1. The endpoint identity

Suppress the row and reference index for a moment. Put
$$
    I(t)=\sin(2\pi x(t)),\quad s(t)=\sin(2\pi U(t)),\quad
    S(z)=\sum_{t=a}^z 2^{t-z}s(t).
$$
The [infinite phase formula](paired-disjoint.md#2-disjointness-and-exact-cancellation)
implies $x(t+1)=2x(t)\bmod1$. Hence
$I(t)=I(t+1)/2+d(t)I(t)$. Expanding the cosine and summing
the latter identity against $S(t)$ gives exactly
$$
 \begin{aligned}
 &\sum_{t=a}^z\left(\cos(2\pi U(t))-\cos(2\pi A(t))\right)\\
 &\qquad=\sum_{t=a}^z d(t)\cos(2\pi U(t))
             +\sum_{t=a}^{z-1} S(t)d(t)I(t)+S(z)I(z).
 \end{aligned}
$$
The uniform bound $|U(t)|\ll1/B$ follows from the
[proper-divisor tail estimate](paired-disjoint.md#2-disjointness-and-exact-cancellation),
so $|S(t)|\ll1/B$ as well. After summing all rows this gives
$$
        C_i(z)=(1+O(1/B))D_i(z)
                 +\sum_{r=N}^R S_{r,i}(z) I_{r,i}(z).         \tag{3}
$$
A separate absolute estimate per row would cost $O(N/B)$
at the boundary. We can control the entire sum instead.

## 2. How the rows constrain each other

Call $(r,i)$ good at $z$ if $|x_{r,i}(u)|<1/4$ throughout
$[a,z]$. By the infinite phase formula, $x_{r,i}$ equals
$(E^{2rh}-E^{ih})$ applied to a common phase modulo one, where
$E$ is the unit shift. For good $(r,i),(s,j)$ with $r\le s$,
apply the commuting operators at $z-2sh$. All four arguments
are in $[a,z]$, so the difference of the two differences has
absolute value strictly below one and the congruence is exact.
Using $x(u+1)=2x(u)$ as a real identity throughout each good history gives
$$
 (2^{2sh}-2^{jh})x_{r,i}(z)
       =(2^{2rh}-2^{ih})x_{s,j}(z).                            \tag{4}
$$
Thus all good rows have one sign or all vanish. For each reference
the absolute sum of the good endpoints is $O(1)$, and all with
indices below the largest good index contribute at most
$O(2^{-2h})$ times its absolute value.

Each remaining row costs $O(1/B)$ in the endpoint term
and contributes at least one to $D_i(z)$. This proves (2).
If even one row has left the good set for this reference,
the entire boundary term is absorbed into $O(D_i(z)/B)$.
Thus (1) holds at every such endpoint.

If all rows of reference $i$ are good, the last row $R$
determines the sign of its endpoint sum in (3) whenever
$|S_{R,i}(z)|\ge m^{-2}$ and $x_{R,i}(z)\ne0$. Indeed
$|\sin(2\pi x)|\ge4|x|$ for $|x|\le1/4$, and the sum of
the earlier terms is $O(B^{-1}2^{-2h}|x_{R,i}(z)|)$.
If the last angle is zero, every good angle vanishes.

Choose the sign of the good angles at the first endpoint
of the interval under consideration, using either sign if
they all vanish or there are none. Good sets can only
shrink, and along any surviving history the sign is constant.
Thus it suffices to count endpoints where both $S_{R,i}(z)$
have this prescribed sign and magnitude at least $m^{-2}$.

## 3. The first prime in the two-sided sum

Use the ten distinct column offsets
$$
 \mathcal C=\{bh+vG:b=0,1,2,2R,2R+1,\quad v=0,1\}.
$$
The two sums $S_{R,i}$ use eight each. Write $\sigma_{c,i}$ for the
coefficient at $x^c$ in $(x^G-1)(x^h-1)(x^{2Rh}-x^{ih})$. For $|d|\le m$
put $n_{c,d}=z+m+1+c+d$ and
$W_{c,d}=2^{-m-|d|}V(n_{c,d})\ge0$. Direct summation gives
$$
 S_{R,i}(z)=-\tfrac{4\pi}{3}\sum_{c,d}\sigma_{c,i}W_{c,d}
        +O\left(B^{-2}\sum_{c,d}|\sigma_{c,i}|W_{c,d}
                                    +X^{-1}\right).             \tag{5}
$$
Indeed for backward index $l\ge0$ and tail index $j\ge1$,
$d=j-l-1$ and $\sum 2^{-l-j}=(2/3)2^{-|d|}$ at fixed $d$.
Truncate first to $l,j\le m$ at cost $O(2^{-m})$, using
$V(y)\le y$, and complete the geometric coefficients at the
same cost. The cubic Taylor error uses the uniform $O(1/B)$
bound on the real omissions.

Give each prime $p>P=m/10$ dividing $n_{c,d}$ the cost
$$
       w(p,d)=(\ln(p/P)+|d|\ln2)/\sqrt B .
$$
For a uniform endpoint in the interval the ten point processes
of costs converge on bounded intervals to independent Poisson
processes, each with cumulative intensity $u^2/\ln2$ on $[0,u]$.
Here are details for the possible coincidences. At fixed upper
cost $C$, only $O_C(\sqrt B)$ translates per column matter.
Every nonzero difference has size $O(X)$, and the differences
are nonzero by disjointness through these offsets. All primes
above $P$ dividing some difference form a set of $O_C(m)$ primes
since there are $O_C(B)$ pairs and each difference has at most
$O(m/B)$ such prime divisors. Their reciprocal sum is $O_C(\ln B/B)$,
by splitting at $mB^2$ and using the prime counting upper bound.
Their occurrence probability over the $O_C(\sqrt B)$ sites
is $O_C(\ln B/\sqrt B)+o(1)$, including
rounding $O_C(m\sqrt B/T)$.

On remaining primes a single prime cannot hit two sites. For each
fixed factorial moment order $l$, distinct-prime CRT counts have
total rounding error $m^{l+o(1)}/T=o(1)$. In the product of the
means, the repeated-prime diagonals are negligible because
$\sum_{p>P}O_C(B)/p^2=o(1)$. The one-column mean follows from
$$
 \sum_{|d|\ln2\le u\sqrt B}
 \sum_{P<p\le P\exp(u\sqrt B-|d|\ln2)}1/p
                      \longrightarrow u^2/\ln2
$$
by the reciprocal prime estimate with $O(1/\ln P)$ error.
Indeed the inner sum is $(u\sqrt B-|d|\ln 2)/B+O_C(1/B)$,
and summing the triangular profile gives the limit.
This proves joint convergence by factorial moments, also on
disjoint cost subintervals.

With probability arbitrarily close to one, taking $C$ large then
$\gamma>0$ small, each filter has a least cost below $C-1$ and
all the hits through $C$ have pairwise costs separated by
at least $\gamma$.
The winning term dominates (5). Indeed a hit at cost $u$ in
this range gives
$$
 W_{c,d}\gg e^{-u\sqrt B}/(Bm)
$$
since the complementary divisor $p$ alone gives
$V(n)\ge\varphi(n/p)\gg n/(Bp)$, using Mertens' product
bound through $P$ and $\sum_{l>P,\ l\mid n}1/l\ll1/B$
over the other prime factors.
Other terms are bounded above by a constant times the sum of
$2^{-|d|}/p$ over their hits. For any fixed $v\ge0$, the expected
sum over costs $>v$ is
$$
 \ll_C \frac{(1+\sqrt B)e^{-v\sqrt B}}{m}+\frac{B}{T}
                        \qquad(0\le v\le C).                   \tag{6}
$$
Use $1/p+O(1/T)$ for each divisibility, sum $1/p^2$ above
$P\max(1,\exp(v\sqrt B-|d|\ln2))$, and sum the remaining
geometric tail. Apply Markov on a finite mesh of step $\gamma/4$
to place $v$ between the winner and the runner-up. The resulting
relative error tends to zero and both filter magnitudes exceed
$m^{-2}$ off probability $o(1)$ by letting the exceptional
probability decrease.

## 4. Simultaneous signs

The winning labels are determined by the order of the ten
independent, identically distributed continuous first costs.
Four remote labels give the same sign for both filters, two
common reference labels at $b=1$ give opposite signs, and
four labels are exclusive to one reference. In each group
the signs are balanced. If the earliest is exclusive then the
other filter's earliest is uniform on its eight labels. Thus
$$
 \Pr(++),\Pr(--)\ \longrightarrow\ 3/10,\qquad
 \Pr(+-),\Pr(-+)\ \longrightarrow\ 1/5 .
$$
This proves (1). The same result holds for a common run of
$o(\sqrt B)$ successive favorable endpoints, losing $o(T)$
choices for the boundaries. Indeed on moving the endpoint by
$l$ each score for the same physical input moves by at most
$|l|\ln2/\sqrt B$, so order is stable at a fixed positive gap.
To control the whole remainder simultaneously, the weights in
(5) grow by at most $2^{|l|}$ and the winner shrinks by at most
the same factor. The Markov bound in (6) with a fixed gap gains
$\exp(-c\gamma\sqrt B)$, enough to absorb both. New inputs at
the outer boundary contribute $O(2^{-m+o(\sqrt B)})$.

There is also a fixed positive proportion, depending on no
parameters, when $T\ge m^{2+\epsilon}$ with fixed $\epsilon>0$.
Use just the first two factorial moments at a sufficiently small
constant cost cutoff $C$. Require one favorable common remote hit
below $C/2$ and no other hit below $C$. The mean targeted count is
$\asymp C^2$ and the second factorial moment after removing the primes
that divide a difference as above is
$O(C^4)+o(1)$, giving the lower bound. Use (6) at, say, $3C/4$.
This proves simultaneous success for either prescribed common sign.

## 5. Sharpness during an all-good run

If both references are good in every row through the interval
and the top phase is nonzero, the four joint sign proportions
above also describe the **signs of the two actual bias gaps**
in (1), in the displayed order. Discard the last
$\lceil 5\log_2 m\rceil$ endpoints. Exact doubling gives
$|x_{R,i}(z)|\le m^{-5}$ on the rest. The accumulated energy
is $O(|x_{R,i}(z)|^2)$ by backwards geometric decay in time
and (4) in the row variable. Outside the $o(T)$ filter exceptions
the endpoint term of (3) therefore dominates, with top-row sign
multiplied by the common sign of the phases. Thus $3/10$ cannot
be improved in this dynamical regime without ruling it out.

## 6. Proximity and the full scan

For any $W/\sqrt B\to\infty$, all but $o(T)$ endpoints in
the theorem have a simultaneous success within distance $W$
in the given interval. Fix $k$ and $A>1$. Test $k$ endpoints
beginning at $z$ with spacing $\lceil(2A/\ln2+2)\sqrt B\rceil$.
Through cost $A$ their marked inputs are distinct since the
offset ranges are disjoint in each column and different columns
are separated by more than $3m$. Section 3 therefore gives
independent limiting counts through cost $A$ on all $10k$
columns. The probability of no success has upper limit at most
$$
        (7/10)^k+10k\exp(-(A-1)^2/\ln 2)
$$
using the full limiting orders and discarding any column whose
least cost exceeds $A-1$. The tail and spacing estimates apply
as before. For fixed $A,k$ these endpoints fit within distance
$W$, and stay in the interval except at $o(T)$ positions.
Take $A$ and then $k$ to infinity.

There are also unbounded integer scales at which (1) holds on
the **entire scan for every legal gap and step at once**, even
on every prefix through $z\ge a+.076X$ with $a$ the first
scan start. This assertion permits equality. More precisely,
the following alternatives suffice.

* If $S$ is rational, then $D_i(z)=C_i(z)=0$ at every
  sufficiently large scale by the fixed divisors in $G$.
* If $S$ is irrational, then at unbounded integer scales
  **every trial** has a point with $|x_{r,i}|\ge1/4$ by
  $v=a+\lfloor .076X\rfloor$. Hence $D_i(z)\ge N$ and (1)
  holds for the stated prefixes by Section 2.

To prove the second assertion, suppose it fails. Then at every
sufficiently large integer $X$ choose a trial remaining good
through $v$ and put
$$
 Q=(2^G-1)(2^h-1)(2^{2rh}-2^{ih}).
$$
The full angle is $-2^tQS$ modulo one. Exact doubling gives
an integer $p$ with
$|S-p/(2^a Q)|\le 1/(4\cdot 2^v Q)$. At the next scale
use primes for the analogous data. Multiplying the difference
of the approximants by $2^{\max(a,a')}QQ'$ gives an integer
of magnitude at most
$$
       \frac14\left(2^{\max(a,a')-v}Q'
                   +2^{\max(a,a')-v'}Q\right)=o(1),
$$
because $a'-a=O(1)$ and $\log_2 Q\le.075X+o(X)$.
The approximants eventually coincide and tend to $S$, a
contradiction.
