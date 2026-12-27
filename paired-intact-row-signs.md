# Both original row comparisons on a common set of rows

Use the [disjoint test](paired-disjoint.md#1-the-statistic)
at frequency one. Keep the entire two lists, both references,
the original positions and odd pairing, the gap $G$, step $h$
and all cutoffs unchanged. We compare actual and true omitted
cosines **on the same individual rows**. At every sufficiently
large scale and every legal step, every $2h+2$ consecutive
physical starts contain a start with simultaneous comparisons
on at least $10^{-7}N/\sqrt{\ln m}$ rows.

The gain on each such row controls the circular discrepancy on
that row, separately for both references. This still permits
exact equality. Moreover, other rows may carry negative gains,
so the result gives no sign for the two full averages.

## 1. Statement

Use the usual bit length $m$, $B=\ln m$, $P=m/10$,
$\Pi=\prod_{p\le P}p$, $h=2p_*\Pi$ with the legal step prime
$p_*$, $N=\lfloor X^{.8}\rfloor$ and
$L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor$.
Here and below products indexed by $p$ use primes.
The physical starts $t=3n-3+j_0$ are consecutive through
the scan, $4\mid n$, $.852X\le n\le.878X$, $0\le j_0\le11$.
For $\Delta_a F(x)=F(x+a)-F(x)$ put
$$
 V(x)=\sum_{\substack{1<d<x,\ d\mid x\\ (x/d,\Pi)=1}}\varphi(d),
 \qquad
 D_k(x)=\Delta_h\Delta_G\sum_{j=1}^k 2^{-j}V(x+j),\qquad
 f(x)=D_\infty(x).
$$

For each $N\le r<2N$ and $i=0,1$, use the real turns
$$
 \begin{aligned}
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=f(t+2rh)-f(t+ih),\\
 U_i(t,r)&=A_i(t,r)-Y_i(t,r).
 \end{aligned}
$$
Let $\operatorname{ctr}$ take representatives in $[-1/2,1/2)$
and $\|x\|=|\operatorname{ctr}(x)|$.

**Theorem.** In every interval of $2h+2$ starts in the scan
there is a common start $s$ at which at least
$10^{-7}N/\sqrt B$ rows satisfy
$$
 \boxed{\displaystyle
  \cos(2\pi U_i(s,r))-\cos(2\pi A_i(s,r))
               \ \ge\ .28\,\|Y_i(s,r)\|\qquad (i=0,1).}         \tag{1}
$$
The statement holds uniformly for all legal gaps and steps.
In particular there are $\gg X/h$ such starts per step on
the full scan.

By [the complete phase identity](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$Y_i$ modulo one is $S=\sum_{n\ge1}\varphi(n)2^{-n}$ times
the nonzero integer $-2^s(2^G-1)(2^h-1)(2^{2rh}-2^{ih})$.
Thus (1) is strict on the left against zero if $S$ is
irrational. Under rationality the two sides in (1) eventually
vanish at every start and row.

## 2. Opposite signs at two consecutive times

We first prove a uniform statement about the **remote**
omission $W(x)=D_L(x)-f(x)$, with $x=t+2rh$.
For every $t,t+1$ in the scan, at least $5\cdot10^{-7}N/\sqrt B$
rows have
$$
 \operatorname{ctr}(W(x))\in[.013,.027],\qquad
 \operatorname{ctr}(W(x+1))\in[-.027,-.013].                     \tag{2}
$$
This uses an incoming prime at the first omitted position.
Since that position disappears from the next omission,
the two signs can be prescribed separately.

### Prime records

Take
$$
   K=\lceil .5\sqrt B\rceil,\qquad Z=m\exp(.35\sqrt B),\qquad
   z_{juv}=x+L+j+uh+vG\quad(1\le j\le K,\ u,v=0,1).
$$
Put $z^*_{juv}=z_{juv}|_{r=N}$ and
$F_P(y)=\prod_{p\le P,\ p\mid y}(1-1/p)$.
In both $W$'s keep just these physical positions, with $j=1$
used only in the first. Use the identity
$$
 V(z)=zF_P(z)\left(1-\prod_{p>P,\ p\mid z}(1-1/p)\right)
                      -\mathbf1_{(z,\Pi)=1}.
$$
Freeze the prefactor $z$ at $z^*$ and keep primes through $Z$
in the product. Both small-prime factors are independent of
$r$ and the indicator cancels in the $h$ difference.

For these replacements the two mean absolute errors sum to
$o(1/\sqrt B)$. Indeed, as in
[the tail estimate](paired-poisson.md#2-reduction-to-individual-large-primes),
writing $z_0=X2^{-L}\asymp m\exp(\sqrt B/4)$, the cost is
$$
 \ll z_0\left(
     \frac{2^{-K}}{P\ln P}+\frac1{Z\ln Z}+\frac B N+
     \frac1{p_*}+\frac{Nh}X+2^{-3m}\right)=o(1/\sqrt B).
$$
For the discarded tail up to $3m$ use
$V(z)\le z\sum_{p>P,\ p\mid z}1/p$ and count rows for
each prime, allowing the full cost at $p_*$. For larger
indices use $V(z)\le z$. Here $.5\ln2>1/4$.

For each $P<p\le Z$ record the class of $r$ if it hits
one of the $4K$ addresses, or a miss, merging coincident
classes. We may compute any event in this record using
independent uniform residues with additive error
$o(1/\sqrt B)$. For example in
[Neighbors (5)](paired-intact-neighbors.md#3-a-comparison-of-residue-records)
the expected log hit product in either model is
$O(K\ln Z)$ by prime summation, including negligible rounding
in the actual law. Thus Markov bounds the product tail by
$O(K\ln Z/m)$ and the CRT rounding error there is
$X^{-.002+o(1)}$. Alternatively the stopped expansion in
[the omission proof](paired-poisson.md) applies.

### Two selected incidences

In the independent model insist on exactly two hits in
the whole record, at distinct primes and each hitting just
one address. Choose any of the four corners at $j=1$ and
any of the four at $2\le j\le\lfloor.10\sqrt B\rfloor$.
Both primes must be in
$$
        \mathcal P=(m\exp(.01\sqrt B),m\exp(.15\sqrt B)] .
$$
For a hit $p$ at an address define
$$
    R_{juv}(p)=(-1)^{u+v}\frac{2^{-L-j}z_{juv}^* F_P(z_{juv})}p.
$$
Require the first value modulo one in $[-.033,-.027]$
and the second in $[.007,.013]$.
If the two values are $R_1,R_2$, our approximations to
the two omissions are precisely $-R_1-R_2$ and $-2R_2$.
They meet (2) with margin $.001$.

For each prescribed address and target interval the allowed
primes have reciprocal mass
$$
                (.006\cdot .14+o(1))/\sqrt B .                 \tag{3}
$$
Here are details of uniformity. Mertens' theorem gives total
mass $(.14+o(1))/\sqrt B$ on $\mathcal P$. For any fixed
nonzero Fourier multiplier, write the phase as $e(T/p)$
where $e(v)=\exp(2\pi i v)$. Throughout the band
$$
           e^{.02\sqrt B}<|T|/p<e^{.26\sqrt B}
$$
for large scales, using $F_P\gg1/B$ and
$.25-.10\ln 2-.15>.02$. As in
[the prime sum in the omission law](paired-poisson.md#4-the-poisson-exponent-and-cancellation),
the [Korobov–Vinogradov prime number theorem](https://teorth.github.io/expdb/blueprint/chap-prime_counting_function.html)
and partial summation replace the reciprocal-weighted
Fourier sum by the integral with measure $dy/(y\ln y)$
at a cost $O(\exp(-B^{.55}/2))$.
After substituting $v=|T|/y$, the density
$1/(v\ln(|T|/v))$ is decreasing and
$O(e^{-.02\sqrt B}/B)$. Thus the integral is $o(1/\sqrt B)$.
Approximation above and below by trigonometric polynomials
proves (3).

For (3) discard primes in the band dividing a difference
of distinct addresses. All such differences are nonzero,
by the legal step condition, and $O(X)$. This loses at
most $O(K^2m/(m\exp(.01\sqrt B)))=o(1/\sqrt B)$ mass.
Thus choosing a prime for a specified address costs exactly
the probability $1/p$ at that prime. Requiring distinct
primes changes the reciprocal pair mass by $o(1/B)$.
On the other primes require no hits. The probability of this
last restriction is bounded below by
$$
 \prod_{P<p\le Z}(1-4K/p)=\exp(-.70+o(1)),
$$
using $\sum_{P<p\le Z}1/p=.35/\sqrt B+O(1/B)$.
All prescribed outcomes are disjoint, giving a probability
at least
$$
       \frac{16\cdot .10\cdot(.006\cdot .14)^2 e^{-.70}
                              +o(1)}{\sqrt B}
                       > \frac{5.5\cdot10^{-7}}{\sqrt B}.
$$
Transferring back and discarding rows where the combined
turn error exceeds $.001$ proves the claimed count for (2).

## 3. The signs of the complete discrepancies

Both references have uniform tail error
$|D_m(t+ih)-f(t+ih)|=O(1/B)$ by
[the disjoint truncation bound](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Thus on the rows in (2), for both $i$,
$$
  \operatorname{ctr}(U_i(t,r))\in[.012,.028],\qquad
  \operatorname{ctr}(U_i(t+1,r))\in[-.028,-.012] .              \tag{4}
$$

For $.012\le u\le.028$ and $y\in[-1/2,1/2]$,
$$
  \cos(2\pi u)-\cos(2\pi(u+y))
       =2\sin(\pi y)\sin(\pi(y+2u))\ge .28|y|
                             \quad\text{unless }-.08<y<0 .
$$
Indeed outside that open interval the two sines have the
same weak sign, $|\sin(\pi y)|\ge 2|y|$ and the other sine
has magnitude at least $\sin(.024\pi)>.07$. For the negative
$u$ range reverse the exceptional sign.

Call a row successful at a start if (1) holds for both
references. If a row in (2) fails at $t$, one complete
discrepancy in centered turns belongs to $(-.08,0)$.
At $t+1$ this same discrepancy belongs to $(-.16,0)$
since $f(x+1)\equiv2f(x)\pmod1$ by integrality of the
entering term. Thus if the row fails again, the **other**
discrepancy must belong to $(0,.08)$. Crucially both
discrepancies have now been located at the **second**
time, so there is no ambiguity from halving modulo one.

Write
$$
                  d(v)=\operatorname{ctr}(f(v+h)-f(v)).
$$
The two failures imply
$$
      0<|d(t+1)|<.24,\qquad
      f(x+1)\bmod1\text{ is strictly between }
      f(t+1),\,f(t+1+h)\text{ on the shorter arc}.             \tag{5}
$$
Here $x=t+2rh$ as in (2).

## 4. Two disjoint arcs for the same remote point

Suppose every start in $[t,t+2h+1]$ has fewer than
$10^{-7}N/\sqrt B$ successful rows. Apply (2) on every
consecutive pair in the interval. Some row of that pair
fails at both times, so (5) gives
$$
                0<|d(v)|<.24\qquad(t+1\le v\le t+2h+1).
$$
Throughout this range $d$ doubles **as a real number** at
each advance since $2\cdot.24<1/2$. In particular
$d(t+1),d(t+h+1),d(t+2h+1)$ have the same nonzero sign.
The four points $f(t+1+jh)\bmod1$, $0\le j\le3$, therefore
have strictly monotone lifts with total span less than $.72$.
The short arc for the first two points and that for the last
two points are disjoint.

Use (2) at the first pair $t,t+1$. Discard $r=N$.
Each remaining row also satisfies (2) at $t+2h,t+2h+1$
with row index $r-1$, since its remote argument is unchanged.
At most $4\cdot10^{-7}N/\sqrt B$ of the original rows can
succeed at any of these four starts, using the indicated
row indices. Thus there is a row failing at all four.
By (5) the single point $f(x+1)\bmod1$ lies on both disjoint
arcs, a contradiction. This proves (1).
