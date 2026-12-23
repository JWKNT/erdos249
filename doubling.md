# Adjacent unit pairs at successive doublings of a prime

Write
$$
 a_n=\varphi(n)/2,\qquad s_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad
 A_d(n)=\sum_{j=0}^{d-1}2^j a_{n-j}\pmod {2^d}.
$$
For an adjacent pair the real error is particularly simple,
$$
                  2(s_n-s_{n-1})=s_n-a_n.                       \tag{1}
$$
At a prime $p$ the right side is negative of order $p$ by
[the prime endpoint bound](gap-two.md). At $n=2p$, however,
$a_{2p}=a_p=(p-1)/2$ is close to $n/4$. This puts the target
inside the range of the normalized tail. We can keep the gap at
one, with unit coefficients and odd current pairing.

**Theorem.** Fix a positive integer $h$ and an odd positive integer
$b$ in either of these ranges.

* $b=1$ and $1\le h\le8192$.
* $h$ arbitrary and $b$ divisible by every odd prime through
  $\max(3,h+1)$.

Put $L=\varphi(b)$, $\nu=v_2(L)$, $n_k=2^k b p$ for $1\le k\le h$.
There is a constant $c=c(b,h)>0$ such that for every sufficiently
large $X$, with $d=\lfloor c\sqrt{\ln X}\rfloor$ and
$D_*=d+h+\nu$, the following holds. For **each** residue $v\bmod 2^d$
and any list of $h$ signs there are at least $X^{0.99}$ primes
$p\in[2.45X,2.65X]$ satisfying simultaneously
$$
 \begin{aligned}
  A_{D_*}(n_k-1)&=0,\\
  A_{d+k-1+\nu}(n_k)&=2^{k-1}L v\bmod 2^{d+k-1+\nu},\\
  0<|s_{n_k}-s_{n_k-1}|&\le n_k 2^{-d},
 \end{aligned}                                                   \tag{2}
$$
where each difference has its specified sign. The case $b=h=1$
has a proof without any numerical certificate.

For $1\le m\le d$, take $v=2^{m-1}$. At level $k$ this gives the
**exact midpoint** at $m_k=m+k-1+\nu$ bits with coefficients
$+1,-1$. Indeed $L/2^\nu$ is odd. With $X_k=2^k bX$, take
$K\in[X_k,1.05X_k]$ such that $r=n_k-K$ is prime $11\bmod20$.
There are $\gg X_k/\ln X_k$ choices by the prime number theorem
in this fixed progression. The positions $r,r-1$ lie in
$[K+3,2K+2]$. The entry $a_r$ is odd and $a_{r-1}$ even since
$5\mid r-1$. Thus the **current pairing** $a_r-a_{r-1}$ is odd.
The columns $W_K(u)=\sum_{j=1}^K 2^{K-j}a_{u+j}$ at those positions
reduce to the stated labels at precision $m_k$. Depths are
selected separately at each level.

For $S=\sum_{n\ge1}\varphi(n)2^{-n}$ rational with odd denominator
part $q$, eventually $q s_n$ is integral and
$q s_n\equiv-qA_m(n)\bmod 2^m$ whenever $n-m$ is sufficiently
large. This follows by iterating $s_n=2s_{n-1}-a_n$ and using
$s_n\equiv2^{n-1}S\bmod1$ for $n\ge2$. Hence the midpoint would
give $|s_{n_k}-s_{n_k-1}|\ge 2^{m_k-1}/q$. The bound in (2)
is still much larger. Doubling also doubles the modulus and the
scale together. This does not resolve irrationality.

## 1. Forcing the labels

We use the [choice of auxiliary primes](gap-two-labels.md#1-choosing-auxiliary-primes-with-small-total-character-sums)
and [prime transfer estimate](prime-transfer.md) with smooth
weight supported inside $(2.45,2.65)$. All implied constants may
depend on $b,h$. Put $A=h+5$, $B=10A$, $Q=X^{1/100}$.
For every $1\le k\le h$, $1\le j\le D_*$ take a distinct prime
$r_{k,j}\in[2^{4Bd},2^{4Bd+1}]$ congruent to $1\bmod 2^{D_*+1}$
with $B_{r_{k,j}}\le 2^{-Bd}$. Here $B_r$ is the sum of absolute
primitive prime twists through $Q$ with conductor divisible by $r$,
as in the linked argument. The same power-of-two progression bound
gives $\gg 2^{(4B-1)d}/d$ choices before losing
$O(2^{Bd}\ln X)$ from the weight cutoff.

Prescribe the single reduced class
$$
 p\equiv1+2v\bmod 2^{d+1},\qquad
 2^k b p\equiv j\bmod r_{k,j}.
$$
Its modulus $D=2^{d+1}\prod r_{k,j}$ is at most $X^{1/400}$
for small enough $c$. Every $a_{n_k-j}$ is divisible by $2^{D_*}$
because $r_{k,j}-1$ divides $\varphi(n_k-j)$. Multiplicativity
also gives $a_{n_k}=2^{k-1}L a_p$. These prove the label claims.

## 2. The vector of tails

Let $U_r$ be independent uniform nonzero residues at the primes $r$.
Define
$$
 F_{k,j}=\prod_{r:\ 2^k b U_r=-j\bmod r}(1-1/r),\qquad
 Z_k=\sum_{j\ge1}2^{-j}F_{k,j},\qquad
 \rho=\frac{L}{2b}.
$$
These products are almost surely positive for each fixed $k,j$,
by summability of $1/(r(r-1))$ away from the primes dividing $2b$.
Write $Z=(Z_k)_{k=1}^h$ and
$$
                    V_p=(2s_{n_k}/n_k)_{k=1}^h.
$$
Under the normalized smooth prime weights in the class from
Section 1, $V_p$ converges weakly to $Z$, uniformly in $v$.

Here and below the [conditional prime argument](gap-two-labels.md#2-the-conditional-law-is-unchanged-in-the-limit)
applies with base modulus $2^{d+1}$ and no restriction at 101.
Multiplying the class indicator by $\varphi(D)$ gives weighted
mass tending to $\int w$ and uniform limiting residues at every
fixed list of odd primes. Indeed all characters with conductor
divisible by any auxiliary prime cost $O(hD_*2^{-Bd})$, and the
remaining progression moduli are a power of two times a fixed
integer. The [same prime number theorem](gap-two-labels.md#2-the-conditional-law-is-unchanged-in-the-limit)
therefore applies. For a cutoff $Y>2b$ and $j=O(\ln X)$ the mean
error from discarding primes above $Y$ at one shift is
$$
      O(1/Y+hD_*2^{-4Bd}+(\ln X)X^{-1/200}).
$$
In fact at $r\nmid 2bD$ through $X^{1/200}$ a hit requires at
most one reduced class and has probability $O(1/(r-1))$.
For larger primes count the factors of the integer directly.
Replacing $(n_k+j)/n_k$ by one costs $O(1/X)$ in the weighted
sum. This proves the convergence by truncation.

Two different shifts $(k,j),(\ell,i)$ can be affected by the same
large prime precisely when $j/2^k=i/2^\ell$, once the prime exceeds
$2^h$ times the largest shift considered and does not divide $2b$.
Call the common ratio $x$ and write $x_0(k)=1/2^k$.
In particular, for odd $j$ and $u\ge1$ with $k+u\le h$,
$$
                   F_{k+u,2^u j}=\tfrac12 F_{k,j}.                \tag{3}
$$
All odd-prime factors agree, and the doubled argument is even.
The identity also holds for products truncated at any cutoff
including two.

## 3. A joint density with uniform bounds

Write $e(z)=\exp(2\pi i z)$ and $t=\|\xi\|_\infty$ for
$\xi\in\mathbb R^h$. We claim
$$
     |\mathbb E e(\xi\cdot V_p)|\ll(1+t)^{-A}
                       \qquad (t\le 2^{2d}),                      \tag{4}
$$
with the conditional prime expectation above. For the model $Z$
the same bound holds for all $t$, uniformly under the following
two changes, separately or together.

* Multiply the products at each of finitely many specified ratios
  $j/2^k$ by a number in $[0,1]$ common to that ratio.
* Fix the residues at primes in a bounded number of intervals
  with total reciprocal sum bounded by a constant.

The model constants may depend on those fixed bounds and the
finite list of ratios. We give details because the coordinates
are dependent.

For large $t$ truncate at $J=\lceil B\log_2 t\rceil$, $Y=t^B$,
retaining any forced primes even beyond $Y$. The expected phase
error is $O(t^{-A-2})$ by Section 2 and its model analogue.
For the prime sample use [the record comparison](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
with length parameter $hJ$ and exponent $2$, since there are
at most $hJ$ hit residues at each prime. Omit two from the
record group. The other primes through $Y\le 2^{2Bd}$ are
coprime to $D$. As in [the conditional comparison](gap-two-labels.md#3-a-growing-frequency-range),
$D\exp(C hJ\ln Y)\le Q$ for small enough $c$, and multiplying
by the normalized class indicator preserves the maximum
Fourier coefficient. It therefore suffices to bound the truncated
model characteristic function with any character twist whose
conductor $f$ satisfies $\ln f=O((\ln t)^2)$.

Choose a coordinate $k$ with $|\xi_k|=t$. Mark primes only at
odd $j\le(\log_2 t)/4$ in this coordinate, skipping the finitely
many modified ratios. Such a shift has no other occurrence at
the same or a lower level. On restoring one marked prime $r$
the factor in the phase is $e(-v_j/r)$ with
$$
 v_j= F^{\rm rest}_{k,j}
       \left(\xi_k2^{-j}+
          \tfrac12\sum_{\substack{1\le u\le h-k\\2^u j\le J}}
                          \xi_{k+u}2^{-2^u j}\right)
$$
by (3). The absolute sum of the later terms is at most
$t2^{-j}/2$ since $\sum_{u\ge1}2^{-(2^u-1)}<1$.
Mertens' product bound and the bounded reciprocal sum of
conditioned primes now give
$$
                 t^{3/4}/(C\ln t)\le |v_j|\le 2t .
$$
The marked ratios are distinct, so each $v_j$ is independent
of all the restored labels.

For clarity, use the [marked-prime sum](gap-two.md#2-fourier-decay)
on $t^\alpha<r\le t^{1/2}$ after removing the conditioned intervals
and the primes of $f$. Make the remaining reciprocal sum larger
than $100(A+5)$ by choosing $\alpha$ sufficiently small.
Each prime hits at most one distinct ratio for large $t$.
If $N$ is the number of distinct ratios among the $hJ$ shifts,
the weight of a specified hit relative to no hit is
$1/(r-1-N)$. There are $(\log_2 t)/8+O(1)$ eligible odd shifts.
For any fixed $l$, the probability of fewer than $l$ occupied
eligible shifts is $O_l(t^{-A-2})$ by the union bound over
at most $l$ exceptions. The total number of hits is $O(\ln t)$
outside probability $O(t^{-A-2})$ by the factorial moment bound.

Mark one prime uniformly at each of the first $l$ occupied
eligible shifts. As in the linked calculation, after deleting
the marked primes the remaining marking weights are at most
one and depend only on the hit counts. Reinstating each label
gives a saving $O(t^{-\beta})$ for some $0<\beta<\alpha/2$
by the [reciprocal prime estimate](carry-density.md#2-an-exponential-sum-over-primes).
The intervals remove a bounded number of parts of the band.
Omitting conductor primes and occupied labels and replacing the
hit weight by $1/r$ cost $O(t^{-\alpha}(\ln t)^2)$.
Inclusion-exclusion for distinctness costs $O_m(t^{-\alpha(m-1)})$
for a block of $m\ge2$ coinciding labels, enough for the same
saving per label. Thus the total after summing the remaining
probabilities is $O_l((\ln t)^l t^{-\beta l})$ plus the exceptional
probabilities. Take $\beta l>A+2$. This proves (4) and the two
uniform model assertions. Since $A>h$, the model laws have
uniformly bounded continuous densities by Fourier inversion.

## 4. Making the density positive

Here is a sufficient condition for positive density at
$\rho\mathbf1$. Permit fixed multipliers in $[0,1]$ at finitely
many ratios other than the $x_0(k)$. Let $Z^*$ denote the result.
Recursively compute the required decreases in the first terms,
$$
    d_k'= Z_k^*-\rho-\sum_{u=1}^{k-1} 2^{-2^u}d_{k-u}' .
                                                                    \tag{5}
$$
Suppose that with positive probability
$$
                 0< d_k' < F_{k,1}/2\qquad(1\le k\le h).        \tag{6}
$$
Indeed, decreasing the first term at level $k$ by $d_k'$ decreases
coordinate $k+u$ by $2^{-2^u}d_k'$ by (3). Thus on this event
there is an interior choice of multipliers $z_k=1-2d_k'/F_{k,1}$
at the ratios $x_0(k)$ realizing the desired vector.

To infer positivity, average the probabilities of a cube of
radius $\epsilon$ about the target over $z\in[0,1]^h$ and divide by
$(2\epsilon)^h$. For each outcome in (6) the normalized average
converges to $\prod_k (F_{k,1}/2)^{-1}$ since the affine map
from $z$ is triangular with these diagonal derivatives $F_{k,1}/2$.
Fatou's lemma, and bounded convergence on the density side by
Section 3, show that some fixed $z\in(0,1)^h$ gives positive
density at the target.

Finally remove **all** multipliers. For each multiplier strictly
between zero and one choose a separate consecutive interval of
large primes with product of $(1-1/r)$ tending to that multiplier.
For ratio $x$ prescribe $U_r=-x/b\bmod r$ in its interval.
The intervals can be disjoint with their lower endpoints tending
to infinity and bounded total reciprocal sum. The conditional
laws converge weakly to the multiplied model since the old factors
removed have negligible mean effect at each fixed shift, and
each forced interval eventually hits exactly its specified ratio
among any fixed finite list. Section 3 gives convergence of
densities at the target by dominated convergence. For some fixed
intervals the conditional density is positive there. Each of
these finite prescriptions has positive probability, so continuity
gives positivity of the unconditioned density, as in
[the scalar argument](gap-two.md#3-strict-positivity-at-zero).
If there are zero multipliers, first replace them by sufficiently
small positive ones using the same uniform decay and continuity.

### Arbitrary length with an odd factor

Assume $b$ is divisible by the odd primes through $\max(3,h+1)$.
Then $\rho\le1/3$. Prescribe residues up to a large fixed cutoff
to avoid every first shift. This is automatic at primes dividing
$2b$ and possible elsewhere since $r-1>h$. The mean loss from
larger primes tends to zero, so all $F_{k,1}>9/10$ simultaneously
with positive probability.

Set the multiplier to zero at all ratios other than $x_0(1),\ldots,
x_0(h)$ occurring through a fixed $J_0$ with $2^{-J_0}<\rho/10$.
The untuned remainder from outside these ratios is then between
zero and $\rho/10$. Solve for the retained first terms
$y_k=F_{k,1}/2-d_k'$. Equation (5) gives $y_k$ as $\rho$ minus
that remainder and $\sum_{u<k,\ u\ge1}2^{-2^u}y_{k-u}$.
Since $\sum_{u\ge1}2^{-2^u}<1/3$, induction gives
$0<y_k\le\rho<F_{k,1}/2$. This proves (6).

### A single doubled prime

For $b=h=1$ the target is $1/2$. The part of $Z_1$ after its
first term is at most $3/8$, since $F_{1,2}\le1/2$.
Prescribe $U_r=1$ through a large fixed cutoff. The first two
products up to this cutoff are $2/3$ and $1/2$, since the
corresponding integers are 3 and 4. Their weighted sum is
$11/24$. The third adds $(4/5)/8=1/10$, putting the sum
strictly above $1/2$. The remaining primes have arbitrarily
small expected cost. Thus (6) holds with positive probability
without preliminary multipliers.

### A certificate for 8192 levels with no odd factor

For $b=1$ we can use (5) directly without preliminary multipliers.
Take $H=8192$, $J_0=12$, $Y_0=HJ_0+1$. Set $U_r=1$ for
$r\le Y_0$. The [integer certificate](experiments/adjacent/doubling.py)
computes the products through $Y_0$ at each of the first 12
shifts for $1\le k\le H$. It uses $r\mid2^k+j$ as the hit test.
At primes $r>Y_0$ up to a sufficiently large fixed cutoff, choose
residues avoiding these $HJ_0$ shifts, possible since $r-1>HJ_0$.
With positive probability the loss in each of the products from
all larger primes is less than $10^{-5}$ by a union bound and
the tail of $\sum_r1/(r(r-1))$.

In units of $2^{-40}$ the program rounds products down at every
prime factor and again after each dyadic weight. It applies (5)
to the resulting truncated sums with $u$ through five, rounding
each inherited term down. It verifies, in real units, that every
computed decrease lies in $(1/256,1)$, with minimum
$4421181352/2^{40}$ at $k=3465$. The residual on substituting the
computed decreases in the true (5) is bounded by
$$
    2^{-12}+10^{-5}+(Y_0+12+5)2^{-40}+2^{-63}<0.00026 .
$$
The last term bounds $\sum_{u\ge6}2^{-2^u}$, and every factor
in the product computation is at most one. Hence the maximum
error in the decreases is below $0.00026/(1-1/3)$ by (5).
All the true decreases are positive. The upper bound in (6)
follows since $Z_k-F_{k,1}/2\le3/8$ and the inherited decreases
are positive. This proves (6) at all these levels and every
prefix. The certificate tests the limiting law, without sampling
primes $p$ or estimating an effective starting scale.

## 5. Shrinking the box

Put $\delta=2^{-d}$. Use a smooth nonnegative nonzero function
$\psi$ on $\mathbb R^h$ compactly supported in the product of
the signed open intervals $(0,1)$ or $(-1,0)$ specified in
the theorem. By Fourier inversion,
$$
 \delta^{-h}\mathbb E\psi((V_p-\rho\mathbf1)/\delta)
   =\int_{\mathbb R^h}\widehat\psi(\delta\xi)
          \mathbb E e(\xi\cdot(V_p-\rho\mathbf1))\,d\xi
   \longrightarrow g(\rho\mathbf1)\int\psi>0 ,
$$
where $g$ is the model density. Up to $\|\xi\|_\infty=\delta^{-2}$
use (4) and weak convergence. Above that cutoff rapid decay of
$\widehat\psi$ gives $O_N(\delta^{-h}\delta^N)$ for any fixed
$N$. Each prime has probability $O(D\ln X/X)$, so the count
is $\gg \delta^h X/(D\ln X)\ge X^{0.99}$ for large $X$.
Finally
$$
       \frac{4(s_{n_k}-s_{n_k-1})}{n_k}
                  =(V_p)_k-\rho+\rho/p .
$$
The last term is $o(\delta)$ and the support of $\psi$ avoids
every coordinate hyperplane, so the signs and bounds in (2)
follow. This completes the proof.

## 6. Testing actual adjacent pairs

The [scan](experiments/adjacent/twice_prime.py) and
[results](experiments/adjacent/twice_prime.tsv) concern $b=h=1$.
Here the scale $Y=2^j$ refers to $n=2p$ itself, so $X=Y/2$ in
the theorem. For $11\le j\le25$ use $2.45Y\le2p\le2.65Y$,
$a_{2p-1}$ even, and select $K$ as above for every winner.
This tests the midpoint directly without requiring the auxiliary
prime conditions used in the proof.

* For the one-bit midpoint $p\equiv3\bmod4$, the smallest absolute
  error among 199,619 candidates was between $56.03147$ and
  $56.03148$ at $p=84787$, $K=65583$.
* For either odd prime class, take the first differing bit $m$
  through $j$ and minimize $|s_{2p}-s_{2p-1}|/2^m$. Among
  398,960 candidates the minimum was between $0.1591268$ and
  $0.1591269$ at $p=42737$, $m=14$, $K=32783$.
  Only $j=13,15$ gave values below one.

The program uses a segmented totient sieve. For
$Z_n^{(96)}=\sum_{u=1}^{96}2^{96-u}a_{n+u}$ the exact remainder
$2^{96}s_n-Z_n^{(96)}=s_{n+96}$ is positive and at most
$(n+98)/2$. Equation (1) then bounds the absolute error with
denominator $2^{97}$. The program verifies that every winner's
upper bound falls below all competing lower bounds and checks
its labels, tails and current entries by trial division.

Reproduce from the repository root with Python 3.10 or newer.

~~~sh
python3 -B experiments/adjacent/doubling.py
python3 -B experiments/adjacent/twice_prime.py > /tmp/twice_prime.tsv
cmp /tmp/twice_prime.tsv experiments/adjacent/twice_prime.tsv
~~~
