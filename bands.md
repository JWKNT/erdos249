# Cancellation on dyadic frequency bands above the joint-record range

Let $X=2^s$, write $e(t)=\exp(2\pi i t)$ and take any real trajectory
$$
                   C_{n+1}=2C_n-\varphi(n+1) \qquad(n\ge X).
$$
In particular we can take the tail, or the **negative** of the finite
weighted prefix, given by
$$
 T_n=\sum_{j\ge1}2^{-j}\varphi(n+j),\qquad
 A_n=\sum_{j=1}^n2^{n-j}\varphi(j),\qquad
 C_n=T_n\quad\text{or}\quad C_n=-A_n.
$$
The estimates are unconditional and uniform in the initial value.
Expectations use uniform integer $X\le n<2X$. Logarithms are natural
unless indicated, and Shannon entropy $\mathcal H$ is in bits.

## 1. Statements

For any fixed $0<u_0<u_1$, uniformly for $u_0\le |u|\le u_1$ and
integers $l\ge (\ln\ln X)^2$,
$$
 \boxed{
   \sum_{k=l}^{2l}\sup_{\beta\in\mathbb R}
   \left|\mathbb E_n e\left(\frac{u 2^k C_n}{X}+\beta n\right)\right|^2
                 \ll 1+\frac{l^2}{\ln X}.}                   \tag{1}
$$
The same bound holds for the positive prefix $A_n$ by conjugation.
Thus throughout any such band with $l=o(\ln X)$, all but a vanishing
fraction of the dyadic frequencies have cancellation, even against
every linear twist. The mean square over the band is
$O(1/l+l/\ln X)$. For $l=\lfloor\epsilon\ln X\rfloor$, its upper
limit is $O(\epsilon)$ with constant independent of $\epsilon$.
Integrating in $1\le u\le2$ also gives the corresponding estimate
over $2^l\le t\le 2^{2l}$ with logarithmic measure $dt/t$.

There is a related statement at **each** $l$ in the range
$(\ln\ln X)^2\le l=o(\ln X)$. Put
$$
        Q=2^l,\qquad
        J=\left\lfloor c\min(l,(\ln X)/l)\right\rfloor,
        \qquad B_n=\lfloor u Q^2 C_n/X\rfloor\bmod Q          \tag{2}
$$
with a sufficiently small absolute $c>0$. This reads $l$ bits
at positions $s-2l,\ldots,s-l-1$ of $\lfloor u C_n\rfloor$.
We have
$$
             \mathcal H(B_n)\ge l-O\left(1+\frac{l\ln J}J\right).
                                                                  \tag{3}
$$
The same holds for conditional entropy given a finite label $D_n$
if the paths $(D_n,\ldots,D_{n+J})$ take at most $2^{O(l)}$
values, allowing the constant in (3) to depend on this bound.
For instance $D_n$ may record the first $l$ binary places of
$\{2^n\alpha\}$ for any real $\alpha$. A path then costs at most
$l+J$ bits. For the prefix, the choice $\alpha=u\,2^{l-s} S$
allows conditioning on the part of the doubling orbit involved in
the same observation of $T_n=2^n S-A_n$.

The estimates complement [the tail Fourier bound](carry-density.md)
and [the joint high words](high-words.md). Those give stronger
conclusions about $T_n$ in their pointwise range
$t\le\exp(c'\sqrt{\ln X})$. Here we can for instance take
$l=\lfloor(\ln X)^{9/10}\rfloor$ for both $A_n$ and $T_n$.
We use only $J$ new totients, paying $\exp(O(Jl))$ in residue
comparison. For larger $l$, $J$ is much shorter than the number
of shifts needed to evaluate $T_n/X$ to precision $2^{-l}$.
We eliminate the initial value exactly in (1) and account for its
entropy just once in (3).

## 2. A comparison for short blocks at large frequency

For this section and the next, take an integer $l$ satisfying
$(\ln\ln X)^2\le l\le c\ln X$, and use $Q,J$ from (2).
Set $Y=Q^{12}$. We will decrease $c$ as necessary.
Given a progression sample of $M$ consecutive members of a class
$a\bmod q$, introduce independent uniform prime residues $U_p$ for
$p\nmid q$ and set $U_p=a\bmod p$ at primes dividing $q$. For
$1\le j\le J$ use
$$
                       f_j=\prod_{p\le Y,\ U_p=-j\bmod p}(1-1/p).
$$
For integers use the same expression with $n\bmod p$. Record full
residues through $2J$ and at each larger prime through $Y$ the hit
shift among $1,\ldots,J$, or a blank if there is none. The total
variation distance of these records in the two models is
$$
              \ll e^{-c_1 J}+\exp(C_1 J l)/M                  \tag{4}
$$
for absolute constants $c_1,C_1>0$. In particular the exponent
in the second error uses $Jl$ even when $J\ll l$.

Here are details of the change to [the finite record comparison](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers).
Omit the deterministic primes. Divide the large primes into blocks
$(Y^{2^{-i-1}},Y^{2^{-i}}]\cap(2J,Y]$ for $i\ge0$. The mean
hit count per block in the independent model is $O(J)$ by the
prime reciprocal estimate, and each individual hit probability
is less than $1/2$. Use the least even integer
$b_i\ge C(J+i+1)$ for the cutoff in block $i$. With $C$ large
enough the expected factorial moment
$\mathbb E\binom{V_i}{b_i+1}$ of its hit count is at most
$\exp(-C'(J+i+1))$ with $C'$ any sufficiently large fixed constant.
This follows by bounding it by $(O(J))^{b_i+1}/(b_i+1)!$.

For the retained patterns of at most $b_i$ hits per block impose
the specified hits and small residues directly. Exclude extra
hits in that block by the upper Bonferroni polynomial of degree
$b_i$. The error is bounded by the next binomial coefficient.
For any set of remaining primes in the block the independent no-hit
probability is at least $\exp(-O(J))$, so the error is at most
$\exp(-2(J+i+1))$ times that probability. Independence and the
product inequality (11) in the linked comparison give total error
$O(e^{-J})$ after summing over the retained patterns. The same
factorial moments bound the tail outside the patterns.

Every monomial in the expansions, including the factorial moments
and the Bonferroni error bounds, transfers with error at most $1/M$
per prescription of residues by the Chinese remainder theorem.
The expansion for any one block uses at most $2b_i+1$ primes,
each with at most $J$ hit choices. Counting both specified hits
and extra hits, the logarithm of the number of lists is
$O((J+i+1)2^{-i}\ln Y)$ on any nonempty block, since
$Y^{2^{-i}}>2J$. For example the list count is at most
$(b_i+2)^2(J Y^{2^{-i}})^{2b_i+1}$. The small residue records
cost at most $(2J)^{2J}$, and the choice of one exceptional block
in the product error costs at most $O(1+\ln\ln Y)$. Thus the
total number of monomials with multiplicities is at most
$\exp(C_1 J l)$. This proves (4).

Whenever $q\le X^{1/3}$ and $M\ge X^{1/4}$, choose $c$ so small
that the second error in (4) is at most $X^{-1/8}$. On an interval
contained in $[X,2X)$ of length at most $X Q^{-8}$, write $v$ for
its left endpoint divided by $X$. At matching records we have
$$
          \max_{1\le j\le J}
          |\varphi(n+j)/X-v f_j|\ll Q^{-8}.                 \tag{5}
$$
Indeed each argument has $O(\ln X)$ prime factors, so omitted
factors cost $O((\ln X)/Y)$, and the change of the linear
numerator costs at most $Q^{-8}+O(J/X)$. Both are admissible in
the stated range.

## 3. A short exponential sum and the band estimate

Uniformly in $0\le i<i'\le J$ and $\beta\in\mathbb R$,
$$
 \left|\mathbb E_n e\left(
    uQ\sum_{j=i+1}^{i'}2^{-j}\varphi(n+j)/X+\beta n\right)\right|
                          \ll e^{-c_2(i'-i)}                  \tag{6}
$$
for an absolute $c_2>0$, with the implied constant allowed to depend
on $u_0,u_1$. Choose a reduced rational $a/q$ with $q\le X^{1/3}$
and $|\beta-a/q|\le 2/(q X^{1/3})$ by Dirichlet approximation.
Split each residue class modulo $q$ into consecutive samples of
$\lfloor X^{1/3}Q^{-8}\rfloor$ points and a leftover.
These lengths are at least $X^{1/4}$ for sufficiently small $c$,
and leftovers have total relative size $O(X^{-1/3})$.
On each full sample $\beta n$ is constant modulo one to within
$O(Q^{-8})$. The sample fits in an interval as in (5).
Thus by (4) and (5) it suffices to estimate the model phase
$$
                  e\left(uvQ\sum_{j=i+1}^{i'}2^{-j}f_j\right).
$$

In the band $Q^{1/4}<p\le Q^{1/2}$ omit primes dividing $q$.
Their total reciprocal sum is $O((\ln X)Q^{-1/4})=o(1)$.
The remaining reciprocal sum is $\ln 2+o(1)$ by the prime
number theorem and partial summation. By independence the probability
of no hit in the designated $i'-i$ shifts from this band is
$O(e^{-c_3(i'-i)})$. We may also discard configurations with
more than $C_2 J$ hits in the band at cost $O(e^{-J})$ by the
factorial moment estimate.

Conditional on hit counts per shift, mark one prime uniformly
at the first designated shift with a hit. Reveal the labels
of all the other hitting primes, and the residues outside the
band. The conditional weight of a possible mark is proportional
to $1/(p-J)$ over unused primes in the band. Indeed a specified
hit instead of a blank multiplies its probability by this factor.
The normalizing sum is bounded below by a fixed positive constant
since $O(J)$ unavailable labels have negligible weight. The
multiplier in the phase on reinserting the mark is $e(-w/p)$ with
$$
         w=uvQ2^{-j}f_j^*,\qquad Q^{2/3}\le |w|\le Q^2,
$$
where the product before reinsertion satisfies
$f_j^*\gg1/\ln Y$. The frequency bound uses $J\le c l$.
By [the prime exponential sum estimate](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation on dyadic intervals,
$$
            \left|\sum_p \frac{e(-w/p)}{p-J}\right|
                                   \ll Q^{-\delta}             \tag{7}
$$
for some fixed $\delta>0$. This holds even in the enlarged range
$Q^{2/3}\le |w|\le Q^8$ used below. Removing $O(J+\ln X)$ labels
costs $O((J+\ln X)Q^{-1/4})$, still a power saving. This proves
(6), including the record comparison and freezing errors.

For $0\le i<J$ put
$$
    V_i(n)=e(uQ2^{-i} C_{n+i}/X+\beta_i(n+i))
$$
with arbitrary real $\beta_i$. By the recurrence
$$
            2^{-i}C_{n+i}=C_n-\sum_{j=1}^i2^{-j}\varphi(n+j).
$$
Thus (6) bounds the absolute values of the off-diagonal entries
of the Gram matrix $\mathbb E V_i\overline{V_{i'}}$ by
$O(e^{-c_2|i-i'|})$. Its row sums of absolute values are bounded,
so Bessel's inequality gives $\sum_i|\mathbb E V_i|^2\ll1$.
Explicitly, apply Cauchy–Schwarz to a linear combination with
coefficients $\overline{\mathbb E V_i}$ and use the row sum bound.
Shifting the sample back by $i$ changes each average by at most
$2J/X$. Consequently
$$
     \sum_{i=0}^{J-1}\sup_{\beta}
        |\mathbb E_n e(uQ2^{-i}C_n/X+\beta n)|^2\ll1.       \tag{8}
$$
For $2l\le c\ln X$ partition the exponents in $[l,2l]$ from
the top down into blocks of this type, using $J$ for the top
exponent of the current block, shortening the final block if
needed. There are $O(1+l^2/\ln X)$ blocks. When $2l>c\ln X$
the trivial bound $l+1$ suffices for (1).


## 4. Entropy of one word at a prescribed exponent

Take (2) with $l=o(\ln X)$, so $J\to\infty$ and $J\le c l$.
Put $D=\lceil C_3\ln J\rceil$, $R=\lfloor J/D\rfloor$, and
$i_a=aD$ for $1\le a\le R$. We first show that the words obtained
from the **increments**
$$
 P_a(n)=\frac{uQ}{X}\sum_{j=1}^{i_a}2^{i_a-j}\varphi(n+j),
             \qquad B'_a=\lfloor Q\{P_a(n)\}\rfloor
$$
have joint distribution at distance $O(J^{-2})$ in total variation
from $R$ independent uniform $l$-bit words. This does not assert
independence between the increments and $C_n$.

Use the partition of $[X,2X)$ into $Q^8$ equal intervals
and (4) with $q=1$. Their lengths are at least $X^{1/4}$.
In each model use the corresponding $v$ from (5) and define
$$
                   Z_a=uvQ\sum_{j=1}^{i_a}2^{i_a-j} f_j .
$$
The joint coupling has
$\max_a|P_a(n)-Z_a|\ll Q^{-7}2^J\le Q^{-6}$ outside a set of
probability $O(e^{-c_1J}+X^{-1/8})$ for large $X$.

We give the Fourier details, as these are forward finite sums in
place of [the infinite-tail words](high-words.md).
Reveal the counts of hits per shift in $Q^{1/4}<p\le Q^{1/2}$
and all residues outside this band. Let $b$ be a fixed positive
integer to be chosen. Except on a set of probability $O(J^{-3})$,
there are at most $C_2 J$ hitting primes and **each** block
$i_{a-1}<j\le i_a$ (with $i_0=0$) contains at least $b$ distinct
hit shifts. In fact the probability of fewer than $b$ in one
block is at most
$$
    \binom{D}{b-1}\exp\left(-(D-b+1)\sum_{Q^{1/4}<p\le Q^{1/2}}1/p\right).
$$
Choose $C_3$ sufficiently large and use the union bound.

For integers $|k_a|\le Q^5$ put
$$
              w_a=k_a+\sum_{v'>a}2^{i_{v'}-i_a} k_{v'}.
$$
Call a block active if $w_a\ne0$. Working from right to left,
each inactive block permits at most one choice of $k_a$
given the later frequencies. Thus the number of vectors with
$h$ active blocks is at most $\binom Rh(2Q^5+1)^h$.
For each active block mark one prime at each of its first $b$
hit shifts, choosing uniformly among the hitting primes at
that shift. Reveal the remaining prime labels. The $bh$ marks
are distributed with weights proportional to
$$
          \mathbf1_{\mathrm{distinct}}\prod_\nu\frac1{p_\nu-J}
$$
over the unused labels. The normalizing sum is at least
$c_4^{bh}$ for a fixed $c_4>0$ by assigning them in order.
A mark at $j$ in block $a$ contributes $e(-w/p)$ to the
joint phase $e(\sum_v k_v Z_v)$, with
$$
             w=uvQ 2^{i_a-j} w_a f_j^* .
$$
The lower bound $|w|\ge Q^{2/3}$ follows from $|w_a|\ge1$,
and the upper bound $|w|\le Q^8$ follows from $J\le c l$
and $|k_a|\le Q^5$. Each mark changes just one product.

Use (7) with $\delta$ decreased to be at most $1/8$. To enforce
distinctness in the numerator use the identity summing over
permutations of the $bh$ slots with their signs, requiring equality
of the labels on each cycle. A given tuple contributes zero if
any labels coincide, since the permutations preserving its labels
include equally many even and odd permutations. A singleton cycle
costs $O(Q^{-\delta})$ by (7), and a cycle of length $a'\ge2$
costs at most
$$
                  \sum_p(p-J)^{-a'}\ll 2^{a'}Q^{-(a'-1)/4}
                                      \ll 2^{a'}Q^{-\delta a'} .
$$
Thus the conditional Fourier coefficient is at most
$(bh)! C_4^{bh}Q^{-\delta bh}\le Q^{-\delta bh/2}$,
since $bh\le J$. The bound holds after averaging over the
unmarked labels. Take $b$ with $\delta b/2>10$.
Summing over the nonzero frequencies in the box costs
$O(RQ^{-5})$.

Add independent circle noise of Fejér kernel density of order $Q^5$
to each coordinate. The smoothed joint law has density
$1+O(RQ^{-5})$ uniformly by Fourier inversion. The probability
that any noise has magnitude exceeding $Q^{-3}$ on the circle
is $O(RQ^{-2})$, by integrating the geometric sum bound.
The same estimate holds for any smoothed coordinate to be
within $2Q^{-3}$ of a word boundary, by the density bound.
Therefore the smoothed words and the actual increment words
can be coupled to agree except with probability $O(J^{-2})$,
including all comparison errors. This proves the claim.

It follows that
$$
               \mathcal H((B'_a)_a)\ge lR-1-O(lR/J^2).
$$
Indeed under a coupling the uniform vector can be recovered
from the increment words using the error indicator plus $lR$
further bits on error. On the other hand, the recurrence gives
$$
       P_a(n)=2^{i_a} uQ C_n/X-uQ C_{n+i_a}/X .
$$
The vector of words $(B_{n+i_a})_a$ and the first $l+J$
fractional bits of $uQ C_n/X$ therefore determine the
increment words with at most one extra borrow bit per entry.
Use terminating binary expansions for dyadic rationals.
Consequently
$$
   \mathcal H((B_{n+i_a})_a)
           \ge lR-1-O(lR/J^2)-(l+J)-R .
$$
Condition on the label path in Section 1, if desired, losing
at most $O(l)$ further bits. By subadditivity the sum of
$\mathcal H(B_{n+i_a}\mid D_{n+i_a})$ dominates this last
lower bound. Each term differs from
$\mathcal H(B_n\mid D_n)$ by $O(1+lJ/X)$: the samples before
and after translating by $i_a$ have a common component of
mass at least $1-J/X$, and revealing its indicator costs at
most one bit. Dividing by $R$ proves (3).

In particular, for any integer $1\le b=o(J/\ln J)$, at all
but $o(l)$ starting positions of a $b$-bit subword of $B_n$,
the subword is asymptotically uniform in total variation and
asymptotically independent of $D_n$. Indeed split the possible
starts by their residue modulo $b$. Within each such family
the subwords are disjoint, so the sum of their conditional
entropy deficits is at most the deficit in (3). After summing
over the $b$ families the average deficit is
$O(b/l+b\ln J/J)=o(1)$. Apply Pinsker's inequality to each
joint law against a uniform subword independent of $D_n$.

## 5. What remains for irrationality

For $S=\sum_{j\ge1}2^{-j}\varphi(j)$ rational with odd denominator
part $q$, one would have $qT_n\in\mathbb Z$ for all large $n$.
Thus a strict loss from one for
$|\mathbb E_n e(q T_n)|$ at unbounded scales for every fixed
positive odd $q$ would suffice for irrationality. In (1) this
is $u=q$, $\beta=0$ and the single exponent $k=s$. Our estimate
does not control that term. The common-phase argument cancels
the entire initial value from every inner product. In particular
it gives the same inequalities for the trajectory $C_n=-A_n$
whose integer-frequency phases are identically one. The new
frequency range and entropy estimates therefore cannot by
themselves distinguish these two initial values.

In fact a pointwise extension uniform in the initial value is
impossible even deep inside the band. Fix **any** one frequency
$\lambda\ne0$ and put $f_n=\lambda\varphi(n)\bmod1$. There is
an initial value (allowed to depend on $X,\lambda$) such that
$$
               |\mathbb E_n e(\lambda C_n)|\gg 1 .
$$
To see this, choose $t$ on the circle so that at most $12\rho$
of the indices $X<n<2X$, as a proportion, have $f_n$ within
$3\rho$ of either $t+1/4$ or $t-1/4$. This follows by averaging,
with $\rho=1/48$. Solve $x_{n+1}=2x_n-f_{n+1}$ backwards on
the circle, always choosing $x_n$ in the closed semicircle
$[t-1/4,t+1/4]$, possible because its image is the whole circle.
Start with $x_{2X-1}=t$ and set $\lambda C_X=x_X\bmod1$.
If both $x_n$ and $x_{n+1}$ are within $\rho$ of the endpoints,
then $f_{n+1}$ is within $3\rho$ of one of the same endpoints.
Hence at least a fixed positive proportion of the $x_n$ have
$\Re e(x_n-t)\ge\sin(2\pi\rho)$, and all the others have
nonnegative real part after rotation. This obstruction uses no
property of the forcing sequence.
