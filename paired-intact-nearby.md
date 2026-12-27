# Joint mask differences at nearby starts

The [signed-band argument](paired-intact-cross.md#4-cancellation-after-differencing)
can be used even when the first $20J$ slots of several columns
overlap and the highest active band varies from column to column.
It suffices for distinct starting points to differ by at least
$(\ln m)^4$. The proof keeps the coefficient at the earliest
column nonzero with a small enough power of two dividing it.
All contributions from later columns to the same input then
preserve that power.

## 1. Conditional Haar law

Use the notation $X,m,P,\Pi,L,V$ of
[the disjoint trial](paired-disjoint.md#1-the-statistic), with
$e(x)=\exp(2\pi i x)$ and $J=\lfloor c\sqrt m\rfloor$.
Index the bands by $J-1\le l\le 2J$, taking
$$
   I_{J-1}=(1,2^{J-1}],\qquad I_l=(2^{l-1},2^l]\quad(l\ge J).
$$
For a mask $S$ remove from $V$ all eligible divisors lying
in its bands, leaving $V_S$. Put
$$
   Y_{S,k}(t)=\sum_{n=1}^k 2^{-n}V_S(t+n),\qquad
   Y_S=Y_{S,\infty}.
$$
The empty mask retains the original table.

Fix a bounded number of distinct integer offsets $b$ separated
by at least $(\ln m)^4$. Choose a fixed number $d\ge2$ of
affinely independent masks $S_1,\ldots,S_d$, viewed as binary
vectors on the bands. In particular any two or three distinct
masks work, since a line through two different binary vectors
contains no third binary vector. Consider the turns
$$
      \theta_{s,b}(t)=Y_{S_1,L}(t+b)-Y_{S_s,L}(t+b),
                                \qquad 2\le s\le d.          \tag{1}
$$
The same assertions hold with the complete length in both
terms. All offsets and masks can vary with the scale. One may
even choose the affinely independent list separately at each
offset.

Take $t$ uniform on an ordinary interval of $\asymp X$
integers with $t+b\asymp X$ for every offset. Let $\mathcal R$
record all prime valuations through $2^{.9J}$ at the first
$20J$ inputs of each column, capped at
$1+\lfloor\log_p 2^{2J}\rfloor$ for prime $p$.
Include also the inputs at slots $L+1$ through
$L+\lceil5\log_2 m\rceil+2$. One may include these records
at any additional bounded number of offsets $z$ with
$t+z\asymp X$, with no separation condition on these extra
offsets. Repeated physical labels are identified. One may
also give $\lfloor t/X^{1/2}\rfloor$.

**Theorem.** For $c>0$ sufficiently small depending on the fixed
bounds on the numbers of columns and masks, the turns (1) have
asymptotically product Haar law conditionally in mean. Precisely,
for each fixed nonzero integral Fourier vector $k$,
$$
   \mathbb E\left|\mathbb E\left[
          e\left(\sum_{s,b}k_{s,b}\theta_{s,b}(t)\right)
                                    \mid\mathcal R\right]\right|=o(1).
                                                               \tag{2}
$$
This is uniform in the indicated choices. The cutoff constant
$c$ need not depend on the fixed Fourier vector.

There is also a translated version with
$$
    t=y+Rr,\qquad 0\le r<\lfloor X^{.2}\rfloor,\qquad
    R=1\quad\text{or}\quad R=4\Pi\prod_{p\in\mathcal P}p,
$$
where $r$ is uniform and $\mathcal P$ is any bounded set of
primes in $[m^3,2m^3]$. Give $y$ instead of the coarse start.
Writing $\mathcal R_y$ for the record at this base and $F(t)$
for the Fourier character in (2), the conclusion is
$$
       \frac1X\sum_y\mathbb E_r
             |\mathbb E_r[F(y+Rr)\mid\mathcal R_y]|=o(1).
$$
The sum may run over any fixed set of $O(X)$ integers with
$y+b,y+z\asymp X$. The offsets are fixed in this sum. This
form allows averaging over a scan on which only a subset of
a fixed finite family is used at each $y$, by splitting into
the finitely many patterns.

One can include the **actual omitted phases** at the indicated
offsets in joint weak-limit tests, as explained in §6.
In particular identical or nearly coincident incoming labels
do not require any further separation from the early labels.

## 2. Coupling and the earliest column

Prove the translated version first. By duality we can insert
any multiplier of modulus at most one depending on $y$ and the
supplied record. At fixed $y$ couple the full capped records
through $T_0=2^{2J}$ in $r$ to independent uniform residues at
the different primes, using
[the record estimate §§2 and 5](paired-intact-information.md).
There are $O(J)$ labels. For $p\mid R$, after the fixed part
of a valuation each further level $a$ tests at most one residue
of $r$ modulo $p^a$ per label. Thus the same prime-block
truncation applies with modulus and term-count bounds
$\exp(O(J^2))$, and the total variation error is
$\exp(-\Omega(J))$ for sufficiently small $c$.
This coupling is used once for the whole test.

In the Fourier turn truncate each column difference after
$20J$ slots. The discarded tail is $O_k(2^{-16J})$ since
the sum of all available low weights at a slot is $O(T_0^2)$.
All divisors through $T_0$ are proper at these early inputs,
and the capped valuations determine their eligibility, including
the requirement to contain the entire part supported on primes
through $P$. Write
$$
     \lambda_{b,l}=\sum_{s=2}^d k_{s,b}
                (\mathbf1_{l\in S_s}-\mathbf1_{l\in S_1}).
$$
These bounded integers multiply the band contributions at
column $b$. Affine independence gives a nonzero coefficient.
In fact the proof works for any nonzero bounded integral
coefficient array. Take the least $b_*$ with a nonzero row,
let $j$ be the largest active index there and put $D=2^j$.
The case $j=J-1$ is included throughout.

Use the slots $.25j\le n\le .4j$ at $b_*$. Write $a_n$ for the
full part of $t+b_*+n$ supported on primes through $P$.
Except on a set of mass $o(1)$ in the stated average, at least
$.05j$ slots have $a_n\le D^{.01}$ and avoid the step primes
dividing $R$ above $P$. Indeed the first test is determined by
the capped valuations. Undo the coupling for this test alone.
At each fixed $r$, summing $\ln a_n$ over $y$ with weight $1/X$
gives $O(\ln m)$ per slot by counting multiples of prime powers
through $O(X)$ and summing their prime logarithms. Markov's
inequality gives the assertion after coupling back. Each
step prime rules out at most one slot. Expose the primes
through $P$ and the step primes, and keep the indicated slots.

## 3. Many isolated primes at those slots

For each
$$
            A=4^v(\ln m)^2\le (\ln m)^3,\qquad v=0,1,2,\ldots,
$$
call a kept slot good for $A$ if the following hold.

* Among the prime divisors with binary logarithm in
  $[A/100,4A]$ there is exactly one, denoted $u$. It occurs
  to the first power and $A\le\log_2 u\le2A$.
* The entire part $s_0$ at primes $\ell>P$ with
  $\log_2\ell<A/100$ is at most $2^{A/2}$.

There are $\gg j\ln\ln m$ good slot and bin pairs except on
a set of mass $o(1)$. To prove this, consider the primes above
$P$ through $2^{4(\ln m)^3}$ other than the step primes.
For each such prime $\ell$ the kept slots are distinct modulo
$\ell$, so hits are mutually exclusive. For this count alone
we may replace the valuations by independent ones across the
kept slots at total variation cost
$$
          O\left(j^2\sum_{\ell>P}\ell^{-2}\right)
                         =O(1/\ln m).
$$
Indeed for each prime the independent law gives two or more
hits with probability $O(j^2/\ell^2)$, and the discrepancies
for zero or one hit total the same order. Higher valuations
given a hit have the same geometric law. The cost is paid
once over all the bins.

In this comparison law the probability of the first requirement
at a slot is
$$
      \prod_{A/100\le\log_2\ell\le4A}(1-1/\ell)
           \sum_{A\le\log_2u\le2A}1/u
                       \sim (\ln2)/400
$$
by Mertens' theorem, uniformly in $A$. All primes in the
display exceed the step primes eventually. Independently,
the expected $\log_2 s_0$ is bounded by
$\sum_{\ell<2^{A/100}}(\log_2\ell)/(\ell-1)\le A/100+O(1)$
over primes. Markov gives a positive constant probability
for the second requirement. For each $A$ a Chernoff bound thus
gives $\gg j$ good slots with error $\exp(-\Omega(j))$.
Sum the errors over the $\asymp\ln\ln m$ choices. Only the
central ranges $[A,2A]$ need to be disjoint. No independence
between bins at a slot is required.

## 4. A change at one physical input

Leave unexposed the primes $D^{.97}<q\le D$ except those
dividing nonzero differences of physical labels. Only $m^{O(1)}$
primes are excluded by the sizes and number of the differences.
The unexposed primes exceed $2^{.9J}$ even when $j=J-1$.
The supplied multiplier and all the slot and bin tests are
therefore exposed.

At these large primes replace the hits by independent Bernoulli
variables of probability $1/q$ for each **distinct physical input**,
omitting higher powers. As in §3 the total variation error,
including the squares, is $O(J^2\sum_{q>D^{.97}}q^{-2})=o(1)$.
We now have independence across inputs conditional on the exposed
data. In particular the exponential factors by physical input
even if a higher band elsewhere allows divisors with two such
large primes.

At a good pair $(n,A)$ compare no unexposed hit at this input
with just one, at a prime $q$ in
$$
                  D/(2a_n u)<q\le D/(a_n u).                 \tag{3}
$$
At each slot these intervals are disjoint across good bins.
All are inside $(D^{.97},D]$ for large scales. The no-hit
probability is bounded below by a positive constant by Mertens'
theorem, and a specified single hit has probability $\gg1/q$.

Put $a=a_n$. Since $q$ occurs only once, the change in the
truncated Fourier turn is
$$
  2^{-n}(q-1)\varphi(a)
   \left(W_{b_*}(q)+\sum_{b>b_*}2^{b-b_*}W_b(q)\right),       \tag{4}
$$
where only columns with $1\le n-(b-b_*)\le20J$ are included.
Here $W_b(q)$ sums $\lambda_{b,l}\varphi(s)$ over divisors
$s$ supported on exposed primes above $P$ at this input
with $aqs\in I_l$. Indeed every new eligible divisor has
the form $aqs$, and eligibility of the old ones is unchanged
because $q>P$.

At $b_*$ the choice $s=u$ contributes
$\lambda_{b_*,j}(u-1)$ since $D/2<aqu\le D$, also inside
the initial band when $j=J-1$. Any other contributing $s$
is less than $2u$ and divides $s_0$ by the two requirements
in §3. Hence the absolute sum of the other terms is at most
$$
             \max_{b,l}|\lambda_{b,l}|\sum_{s\mid s_0}\varphi(s)
                       \ll_k 2^{A/2}.
$$
Thus $W_{b_*}(q)\ne0$ and its absolute value is $O_k(2^{2A})$.
Its two-adic valuation is less than $(\ln m)^4$ eventually.
All the other terms in parentheses in (4) are divisible by
$2^{\lceil(\ln m)^4\rceil}$. They can involve larger bands,
but the valuation of the parentheses is unchanged. Since
$\varphi(a)\le D^{.01}$, the reduced denominator $Q$ of the
coefficient of $q-1$ lies in $[D^{.22},D^{.4}]$.

## 5. Prime counts and cancellation

With probability $1-o(1)$ there are at most $J^4$ possible
exposed divisors $s\le T_0$ at each kept slot in §4. Indeed
at a kept slot all primes of such an $s$ are coprime to $R$,
and the model probability of the required divisibilities
is $1/s$. Sum over $s\le T_0$ to get $O(J)$ in expectation
and apply Markov over the $O(J)$ slots. This estimate is
taken before restricting to good bins.

Split (3) at all thresholds $2^l/(as)$ from these divisors
and bands. There are $O(J^5)$ pieces. On each piece the
parentheses in (4) are constant. At most $2\eta Q+2$ residue
classes of $q$ modulo $Q$ put (4) within $\eta$ of an integer.
On a piece of length $H$, each such class contains
$$
                    O\left(\frac{H}{Q\ln D}+D^{.2}\right)
$$
primes by [the elementary sieve in §2 of the full-progression
proof](paired-intact-gram.md#2-a-bound-for-all-separations-between-cutoffs).
Indeed $Q$ is a power of two, and the odd squarefree sieve
through $D^{.05}$ there gives the displayed rounding error
even for a short piece.

Writing $V_0=D/(au)$, the total number of bad primes is
therefore
$$
       \ll (\eta+D^{-.22})V_0/\ln D+J^5D^{.6}.
$$
As $V_0\ge D^{.97}$, the prime number theorem on $(V_0/2,V_0]$
leaves $\gg1/j$ reciprocal mass of good primes after taking
$\eta$ sufficiently small and deleting the polynomially many
exclusions.

For the conditional turn $T$ at one input use
$1-|\mathbb E e(T)|^2=\mathbb E(1-\cos(2\pi(T-T')))$
with an independent copy $T'$. Retain just the comparisons
between no hit and a single good hit. The costs add over
disjoint intervals (3), giving $\gg1/j$ per good bin.
Multiplying over the independent inputs gives a conditional
modulus at most $\exp(-\Omega(\ln\ln m))=o(1)$.
Adding back the exceptional sets, couplings and tail proves
the translated estimate by duality.

For ordinary $t$ insert an independent translate with $R=1$,
$y$ uniform on the original interval. The boundary cost for
a bounded test is $O(X^{.2}/X)$. Replacing the coarse start
by $\lfloor y/X^{1/2}\rfloor$ also costs $o(1)$ since only
an $o(1)$ fraction straddle a boundary. Apply the translated
estimate to conclude (2).

## 6. Extra omissions

For any of the original or additional offsets $z$, put
$$
     O_z=e\big((Y_{\varnothing,L}-Y_{\varnothing})(t+z)\big).
$$
Replacing the empty mask here by any allowed mask changes
the unit by $O(2^{4J-L})$. These finitely many units can be
approximated to uniform error $o(1)$ from the supplied data.
Use the incoming slots in §1. With $x=t+z+n$, replace $V(x)$
by
$$
   (t_0+z)(F_P(x)-F_{m^4}(x))-\mathbf1_{(x,\Pi)=1},\qquad
   F_v(x)=\prod_{p\le v,\ p\mid x}(1-1/p),
$$
where $t_0$ is the lower endpoint of the coarse start cell
or the untranslated $y$. Indeed $|t-t_0|=O(X^{1/2})$ in
both versions. By the [exact formula for $V$](paired-disjoint.md#2-disjointness-and-exact-cancellation)
and the geometric tail, the total cost in turns is
$$
 O\left(2^{-L}(X^{1/2}+m+Xm/m^4+Xm^{-5})\right)=o(1).
$$
Thus (2) remains true with any fixed continuous test of the
omission units multiplying the Fourier character inside the
conditional mean. This also allows using $L$ or $\infty$
separately in each term of (1), since each change multiplies
the character by a fixed power of an omission unit up to $o(1)$.
For ordinary starts, or the translated version averaged over
$\asymp X$ bases, (1) is independent of these units in any joint
weak limit. This assertion concerns bounded continuous tests,
without conditioning on exact finite-scale omission values.

If the distinct omission offsets themselves are separated
by at least $(\ln m)^4$, their limiting law is a product with
one-coordinate law
$$
     \rho^{1/4}\delta_1+(1-\rho^{1/4})\mathrm{Haar},
                 \qquad \rho=\exp(-1/(8\ln2)).
$$
Indeed [the omitted-prime calculation §§2–4](paired-poisson.md)
applies to each fixed Fourier vector with one label per active
offset per slot. For the progression with $\Pi\mid R$ the
small-prime products are fixed, and the extra step primes
exceed the active range. For ordinary starts or stride one
insert a uniform shift along $2\Pi$ of length
$\lfloor X^{.02}\rfloor$. Even on the shorter interval of
$\lfloor X^{.2}\rfloor$ choices its boundary cost is $o(1)$.
The numerical prefactor drift is negligible after weighting,
and the indicator terms cost $O(2^{-L})$ individually. For
$K=O(\sqrt{\ln m})$ active slots the labels are distinct,
with only $O(K)$ nonzero differences of size $O(X)$.
Each active offset therefore supplies one quarter of the
four-label exponent, proving the stated law. The legal gaps
and steps in the disjoint trial are multiples of the product
of primes through $\sqrt{\ln\ln X}$, which eventually exceeds
$(\ln m)^4$. Thus any distinct integer combinations of them
satisfy the spacing used here.
