# The exact first nonzero bit of a backward totient label

Let
$$
 a_i=\varphi(i)/2,\qquad P_i=\sum_{j=3}^i2^{i-j}a_j,\qquad
 A_m(i)=P_i\bmod 2^m,\qquad s_i=\sum_{v\ge1}2^{-v}a_{i+v}.
$$
For $i\ge3$ write $V_i=1+v_2(P_i)$. Thus $V_i=k+1$ means
**exactly** $A_{k+1}(i)=2^k$. We give a local limit law, including
the sharp maximum density over all choices of the bit. The main
point is to count a level by the transitions across it. A small
error in each valuation need not preserve the exact level.

## 1. Statement and the two-position test

Let $X$ tend to infinity, put $L=\ln X$, $B=\ln L$, and use
the location and scale of the
[penalized Poisson minimum](poisson-extremes.md) given by
$$
 b=\sqrt{6B/\ln B},\qquad
 a=2B-b\left(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)\right),
 \qquad x_k=(k+1-a)/b .
$$
Take $i$ uniformly in **any** interval $I$ of $H\ge\sqrt X$
consecutive integers in $[X,5X]$. Uniformly in $I$ and all integers
$k\ge0$,
$$
     b\Pr(A_{k+1}(i)=2^k)=\exp(x_k-e^{x_k})+o(1).              \tag{1}
$$
In particular the maximum proportion is $(1+o(1))/(\mathrm e b)$.
For $x_k$ in a fixed compact interval we also have
$$
 \begin{aligned}
 \Pr(A_{k+1}(i)=0)&=\exp(-e^{x_k})+o(1),\\
 b\Pr(V_{i+j}=k+1+j\text{ for }0\le j\le\lfloor tb\rfloor)
                &=\exp(x_k-e^{x_k+t})+o(1)
 \end{aligned}                                                \tag{2}
$$
for each fixed $t\ge0$. The conditional probability of this run,
given the exact first bit at $i$, tends to
$\exp(-e^{x_k}(e^t-1))$ in the sense of an additive $o(1)$.
The compact-range assertions include $k=\lfloor a+bx\rfloor$
for fixed $x$. The estimate concerns the window around the
typical minimum. At $k=\lfloor2B\rfloor$ it does not give a
relative estimate like the lower bound in
[the rare prescribed-bit construction](fixed-odd.md).

For instance take $I=[2.4X,2.7X]\cap\mathbb Z$ and $k+1$ nearest
to $a$. The two labels $0,2^k$ together have density $1/\mathrm e+o(1)$,
and the smaller class has $(1+o(1))|I|/(\mathrm e b)$ members.
This supplies many more tests of the bit than the prime sample in
[the single-bin test](prime-bin.md), at a different offset in the
binary expansion. Keep the indices with $A_k(i)=0$, and bin their
first $\lceil\log_2(32X/E)\rceil$ forward terms of $s_i$ in intervals
of length $E/2$, where $E=2^k/B$. The omitted positive part is
less than $E/8$. There are $O(XB/2^k)=o(X/b)$ bins. Thus even the
smaller class loses only a negligible fraction on discarding
the first two indices in each bin.

If both labels occur in a bin, the two endpoints $i,j$ give
$$
 A_{k+1}(i)-A_{k+1}(j)\equiv 2^k\pmod{2^{k+1}},\qquad
                    |s_i-s_j|/2^{k+1}<1/(2B).
$$
The [pairing sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing with weights $+1,-1$ at $\gg X/L$
depths $K\in[X,1.05X]$. Mixed bins at unbounded scales would
prove irrationality of $S=\sum_{n\ge1}2^{-n}\varphi(n)$. Indeed if
$S$ is rational with odd denominator part $q$, then eventually
$q s_i$ is integral and $q s_i\equiv-qP_i\pmod{2^{k+1}}$ on $I$,
by $P_i+s_i=2^{i-1}S-3\cdot2^{i-3}$ and $k+1=o(X)$.
The required difference would have magnitude at least $2^k/q$.
The marginal counts above do not establish mixing.

There is an unconditional adjacent consequence with **no small
real-error requirement**. Keep $I=[2.4X,2.7X]\cap\mathbb Z$.
For fixed $t>0$ take any run in (2) starting in $I$.
For $0\le j<\lfloor tb\rfloor$ the labels of $i+j,i+1+j$
at precision $k+1+j$ are $2^{k+j},0$. Thus the same two
columns $i-K,i+1-K$ work at the successive depths $K+j$
with those precisions, for each of $\gg X/L$ starting depths
giving odd pairing. Both columns lie in $[K+j+3,2(K+j)+2]$
since $i\in I$, $K\in[X,1.05X]$ and $tb=o(X)$.
This uses only the recurrence
for the labels and the same pairing sieve. Explicitly, the
weighted column $W_D(n)=\sum_{r=1}^D2^{D-r}a_{n+r}$ agrees with
$P_{n+D}$ modulo $2^D$, and here $k+1+j\le K+j$.

## 2. A simultaneous approximation on intervals

Put $Y_j=v_2(\varphi(i+j))$. For all integers $j$ with $|j|\le 4B+4$
there is a joint coupling to independent $Z_j$, each a sum of
a Poisson($B$) number of independent marks with probabilities
$\Pr(w=l)=2^{-l}$ for $l\ge1$, such that
$$
   \Pr\left(\max_j |Y_j-Z_j|>R\right)\ll B^{-4},
                      \qquad R=\lceil C\ln B\rceil             \tag{3}
$$
for some absolute $C$. We give details to handle both the number
of shifts and the interval length. Independence here is only
for the model variables.

### The retained primes

For odd primes $p$ write $w_p=v_2(p-1)$. By the
[weighted prime estimate](prime-poisson.md#1-weighted-prime-sums),
uniformly in $l\ge1$ and $y\ge3$,
$$
   \sum_{2<p\le y,\ w_p=l}\frac1p
       =2^{-l}\ln\ln y+O(2^{-l/2}).
$$
Replacing $1/(p-1)$ there by $1/p$ costs $O(2^{-2l})$ by summing
over all $1+m2^l$ with $m\ge1$. Use
$$
          y_0=B^8,\qquad y_1=X^{1/B^5},\qquad
          \lambda_l=\sum_{y_0<p\le y_1,\ w_p=l}\frac1p .
$$
With $z=2^{1/4}$ we obtain
$$
 \sum_l z^l|\lambda_l-B2^{-l}|\ll\ln B,\qquad
 \sum_{\substack{2<p\le6X\\p\notin(y_0,y_1]}}\frac{z^{w_p}}p
                                                   \ll\ln B.  \tag{4}
$$
Indeed $\ln\ln y_1=B-5\ln B$ and $\ln\ln y_0=O(\ln B)$.

At each retained prime record the shift it divides, or a blank.
The $r=O(B)$ shifts have distinct residues since $p>y_0$.
Compare with independent uniform residues at these primes.
The total variation error is $o(B^{-5})$. For clarity, let
$N$ be the hit count in the model, of mean $\mu\ll B^2$, and
$D=\lceil B^3\rceil$. The sum over prescriptions of $D$ hits
of their model probabilities is
$\mathbb E\binom ND\le\mu^D/D!$. Each compatible prescription
has actual probability within $1/H$ of its model value by the
Chinese remainder theorem, and incompatible ones are impossible.
As in the [whole-record comparison](rare-pairs.md#11-comparing-all-the-small-prime-records),
for each exact hit set of size below $D$ use inclusion-exclusion
through total order $D-1$, bounding the remainder by its supersets
of size $D$. Each term appears at most $2^D$ times. Including
the tails of both hit counts, the error is at most
$$
 O\left((2\mathrm e\mu/D)^D+
             2^D(D+1)(r y_1)^D/H\right)=o(B^{-5}),
$$
since $D\ln y_1=O(L/B^2)$. Match the common probability mass
of the two record laws.

Change each prime's categorical record to independent Poisson
counts of mean $1/p$ at the $r$ shifts. Their total is Poisson
of mean $r/p$, and conditional on one hit the shift is uniform.
Comparing probabilities of zero, one and at least two costs
$O((r/p)^2)$ per prime, totaling $O(r^2/y_0)=O(B^{-6})$.
The resulting independent counts grouped by shift and mark
have means $\lambda_l$. Match to counts of means $B2^{-l}$ by
sharing the Poisson variable of the smaller mean and adding
independent Poisson increments for the difference, independently
at each coordinate. These couplings can be joined by conditioning
on the shared marginal at each step. At any one shift the total
weight $W$ of unmatched marks satisfies
$$
      \mathbb E z^W=\exp\left(\sum_l(z^l-1)
                         |\lambda_l-B2^{-l}|\right)\le B^{O(1)}
$$
by (4). Markov's inequality and a union bound over shifts show
that the changes are all $O(\ln B)$ except with probability
$O(B^{-5})$.

### The omitted prime divisors

At an argument $n=i+j$ the exact valuation is
$(v_2(n)-1)_++\sum_{p\mid n,\ p>2}w_p$. The power of two
contributes $O(\ln B)$ outside probability $O(B^{-6})$ by
counting one progression. For the omitted odd primes $p\le X^{1/5}$
dividing $n$, greedily pack their product into groups of product
at most $X^{2/5}$. Each completed group except the last has
product above $X^{1/5}$, so there are at most seven groups
since $n\le6X$. If the weight in any group exceeds $u$, then
$$
 \sum_{\substack{d\mid n,\ d\le X^{2/5}\\
 d\text{ squarefree on these omitted primes}}}
               \prod_{p\mid d}(z^{w_p}-1)>z^u
$$
by expansion on that group. For each such $d$ the probability
of divisibility is at most $1/d+1/H\le2/d$. Thus (4) bounds the
expectation by $2\prod_p(1+(z^{w_p}-1)/p)\le B^{O(1)}$ on the
indicated prime range. Taking $u$ a large constant times $\ln B$
costs probability $O(B^{-6})$.

There are at most six prime factors above $X^{1/5}$. It suffices
to exclude any such $p\mid n$ with $p\equiv1\pmod q$, where
$q=2^{\lceil 12\log_2 B\rceil}$. For $p\le H$ use $2/p$ again
and sum the weight-$l$ estimate for $l\ge\log_2 q$. Thus
the proportion is $O(B/q+q^{-1/2})=O(B^{-6})$.
For $H<p\le H B^{30}$ each prime occurs at most once. Even
counting all primes in that range costs $O(HB^{30}/L)$ indices
by the prime number theorem, negligible after division by $H$.

For $p>H B^{30}$ write $n=vp$. Then $v\le6X/(HB^{30})\le6H/B^{30}$.
For fixed $v$ the possible integers $l$ in $p=1+ql$ lie in an
interval of length at most $U=H/(vq)\gg B^{18}$. The count
giving primes is $O(U/\ln U)$ uniformly. Indeed apply the
[Selberg upper bound](odd-valuations.md#11-a-sieve-in-one-progression)
to $l$ with one forbidden class at every odd prime through
$U^\epsilon$ for a sufficiently small fixed $\epsilon>0$.
The same proof works on any translated interval of length at
most $U$ by enlarging to $\lceil U\rceil+1$ integers. It uses
$\sum_{p'\le U^\epsilon}(\ln p')/p'\ll \epsilon\ln U+O(1)$
for the mean logarithm, and Mertens' product over all odd
primes gives $O(1/\ln U)$. The counted prime exceeds the sieve
cutoff. Summing over $v$ gives a proportion
$$
  \ll \frac1q\sum_{v\le6H/B^{30}}\frac1{v\ln(H/(vq))}
          \ll \frac{1+\ln\ln H}{q}\ll B^{-11}
$$
by integral comparison. These bounds are per shift. Taking the
union over all shifts proves (3).

## 3. Locating the minimum and isolating a bad past

Use $K=k+1$ for the valuation level from here on, and put
$x(v)=(v-a)/b$, so $x(K)=x_k$. Write
$p(v)=\Pr(Z_0=v)$ and $F(v)=\Pr(Z_0\le v)$. The
[single-tilt estimates](poisson-extremes.md#1-a-single-exponential-tilt)
with parameter $B$ give
$$
 p(v)\ll b^{-2}e^{x(v)},\qquad
 F(v)\ll b^{-1}e^{x(v)},\qquad
 \sup_v p(v)\ll B^{-1/2}.                                    \tag{5}
$$
The first two hold with asymptotic equality uniformly for
$|x(v)|\le 2\ln\ln B+O(1)$. To check this slightly enlarged
range, let $\sigma=\sqrt{6B}$, $\theta=-1/b$ and
$\kappa(z)=B(e^z/(2-e^z)-1)$. Then
$$
 \kappa'(\theta)=2B-6B/b+O(B/b^2),\qquad
 e^{\kappa(\theta)+a/b}\sim\sqrt{2\pi}\,\sigma/b^2 .
$$
The enlarged range still has
$|v-\kappa'(\theta)|=O(b\ln\ln B+\ln B)=o(\sigma)$.
Thus the centered Fourier inversion there still gives tilted
mass $(1+o(1))/(\sqrt{2\pi}\sigma)$ uniformly. The extra phase
tends uniformly to one at each fixed rescaled frequency and the
same Gaussian dominates. Undoing the tilt gives the stated
constant for $p$. For $F$ sum first over the last $\lfloor Ab\rfloor+1$
integers and use the geometric upper bound for the rest, then
let $A\to\infty$. The last bound in (5) follows directly from
the untilted characteristic function, of absolute value at most
$\exp((B/2)(\cos u-1))$ for $|u|\le\pi$ by the mark of size one.

Define the model past for $i-1$ by
$$
       N=\lfloor3B\rfloor,\qquad
       T_s=Z_{-1-s}+s\quad(0\le s\le N),\qquad M=\min_s T_s .
$$
The same geometric summation gives, in the enlarged range,
$$
 \sum_{s=0}^N F(v-s)=(1+o(1))e^{x(v)},\qquad
 \Pr(M>v)=\prod_{s=0}^{N}(1-F(v-s))
          =\exp\left(-(1+o(1))e^{x(v)}\right).                 \tag{6}
$$
Here $N/b\to\infty$ and $\max_s F(v-s)=o(1)$. Put
$$
   u=\lfloor a+b\ln(20\ln B)\rfloor,\qquad
   d=\lceil(\ln B)^6\rceil .
$$
We have $\Pr(M>u)\le B^{-10}$ eventually. From (5), uniformly
for $v\le u+O(d+R)$,
$$
 \begin{aligned}
 p(v)&\ll (\ln B)/b^2,\qquad F(v)\ll(\ln B)/b,\\
 \sum_{s=0}^N p(v-s)&\ll(\ln B)/b,\qquad
 \sum_{s=0}^N F(v-s)\ll\ln B .
 \end{aligned}                                                \tag{7}
$$
In particular the sum over $s$ of the probabilities that $T_s$
is within $2R$ of such a $v$ is $O(R(\ln B)/b)$.

Call the **model past** bad, an event $\mathcal D$, if $M>u$ or
if two distinct $T_s$ are at most $u+2R$ and within $2R$ of
each other. Conditioning on the first score of the pair, then
summing over the second by independence and (7), gives
$$
 \Pr(\mathcal D)\ll B^{-10}
       +\left(\sum_s F(u+2R-s)\right)R(\ln B)/b
       \ll (\ln B)^3/b.                                      \tag{8}
$$
This event uses none of $Z_0,Z_1,\ldots$.

Let $\mathcal E$ denote the failure event in (3). Off
$\mathcal D\cup\mathcal E$, the least of $Y_{-1-s}+s$ is
unique. Indeed the model minimum is at most $u$ and every other
score exceeds it by more than $2R$. In
$$
 2P_{i-1}=\sum_{s=0}^N 2^s\varphi(i-1-s)+2^{N+1}(2P_{i-2-N})
$$
the last term has valuation at least $N+1>u+R$. The unique
least valuation therefore gives
$$
                      |V_{i-1}-M|\le R .                      \tag{9}
$$
Combining (6), (8), (9) and $R=o(b)$ gives
$\Pr(V_{i-1}>K)=\exp(-e^{x_k})+o(1)$ for compact $x_k$.
Replacing $i-1$ by $i$ changes this probability by at most
$1/H$ because $I$ is an interval. This proves the zero-label
assertion in (2).

## 4. Counting crossings of an exact level

The recurrence $2P_i=2(2P_{i-1})+\varphi(i)$ implies
$$
   V_i=\min(V_{i-1}+1,Y_0)
$$
when these two numbers differ. In a tie $V_i$ is strictly
greater than their common value. Since the proportion of
$V_i\ge K$ differs from that of $V_{i-1}\ge K$ by at most
$1/H$, subtraction of the proportion of $V_i\ge K+1$ gives
$$
 \begin{aligned}
 \Pr(V_i=K)
    &=\Pr(V_{i-1}\ge K,\ Y_0\le K)\\
    &\quad-\Pr(V_{i-1}<K,\ V_i\ge K+1)+O(1/H).
 \end{aligned}                                                \tag{10}
$$
In fact, on $V_{i-1}\ge K$ we have $V_i\ge K+1$ exactly
when $Y_0>K$.

First suppose $K\le u+R+d+3$. The subtracted event in (10)
requires $Y_0=V_{i-1}+1\le K$. Its intersection with the bad
past, outside $\mathcal E$, has probability at most
$$
                 \Pr(\mathcal D)F(K+R)=o(1/b)                 \tag{11}
$$
by (7), (8) and independence of the **model** entries. On the
good past outside $\mathcal E$ a tie requires
$|Z_0-(M+1)|\le2R$ and $Z_0\le K+R$. Conditioning on the
model past, this costs $O(R(\ln B)/b^2)=o(1/b)$ by (7).
These estimates do not condition on successful coupling.

For the first event in (10), replacing $Y_0\le K$ by $Z_0\le K$
costs $O(B^{-4}+R(\ln B)/b^2)$ by (3) and (7). Replacing
$V_{i-1}\ge K$ by $M\ge K$ with this new constraint costs at most
$$
    \Pr(\mathcal E)
     +F(K)\left(\Pr(\mathcal D)+\Pr(|M-K|\le R)\right)=o(1/b)
$$
by (9), independence and the window bound after (7). In
particular the bad-past probability, which by itself could
exceed the desired error, is always multiplied by a low incoming
probability here. We conclude that uniformly in this range,
$$
       \Pr(V_i=K)=\Pr(M\ge K)F(K)+o(1/b).                     \tag{12}
$$
For compact $x_k$ use (6) at $K-1$ and (5) at $K$ to get (1).
For $x_k\to-\infty$ use $bF(K)\ll e^{x_k}$, and for $x_k\to+\infty$
still in this range use also $\Pr(M\ge K)\le\exp(-e^{x_k}/2)$
from (6). This proves (1) through $u+R+d+3$.

## 5. High levels, including arbitrary cancellation

Take $K>u+R+d+3$. We show that the probability of this single
level is $o(1/b)$ uniformly, even if a tie could cause an
arbitrarily large increase. Count occurrences in a short block,
$$
          C_K=\#\{1\le r\le d:V_{i-1+r}=K\}.
$$
Averaging shifts of $I$ gives
$\Pr(V_i=K)=\mathbb E C_K/d+O(d/H)$. All entries used still
lie within (3). Write $U_j=Z_{j-1}-j$ for $1\le j\le d$.

Off $\mathcal D\cup\mathcal E$, if an occurrence happens at $r$,
the minimum of
$$
          V_{i-1},\qquad Y_{j-1}-j\quad(1\le j\le r)
$$
must be tied. Otherwise $V_{i-1+r}$ would be the minimum plus
$r$ by the recurrence expanded for $r$ steps, hence at most
$u+R+d$. By (9) a tie requires either some $U_j$ within $2R$
of $M$, with $M\le u$, or two distinct $U_j$ at most $u+2R$
within $2R$ of one another. For the first possibility condition
on the model past, and for the second condition on one future
score. In either case a remaining independent $Z_{j-1}$ must
lie in a window of $O(R)$ integers no larger than $u+d+O(R)$.
By (7) the total probability is
$$
                  O(d^2 R(\ln B)/b^2)=o(1/b).                \tag{13}
$$

On $\mathcal D$ allow one occurrence for free. Two occurrences
$r<s$ imply
$$
   v_2\left(\sum_{j=r+1}^s 2^{s-j}\varphi(i-1+j)\right)=K ,
$$
since the other term $2^{s-r}(2P_{i-1+r})$ has valuation
$K+s-r>K$. Off $\mathcal E$ there are only two possibilities.
If the minimum in this sum is unique, some $U_j$ lies within
$R$ of $K-s$. Otherwise two distinct $U_j$ are within $2R$
of one another. Taking a union over $(j,s)$ or over pairs of
indices, (5) bounds this **future model** event by
$O(d^2 R/\sqrt B)$ independently of $\mathcal D$. Thus (13) gives
$$
 \frac{\mathbb E C_K}{d}
 \le o(1/b)+\Pr(\mathcal E)+
      \Pr(\mathcal D)\left(\frac1d+O(d^2R/\sqrt B)\right)
 =o(1/b)
$$
by (8) and the choice of $d$. This proves (1) for every level.
The limiting profile $e^{x-e^x}$ has unique maximum $1/\mathrm e$
at $x=0$, and rounding $a$ to the nearest integer changes the
scaled argument by at most $1/(2b)$. This proves the sharp
maximum claim.

## 6. Consecutive exact levels

Let $x_k$ stay in a fixed compact interval and $h=\lfloor tb\rfloor$.
It suffices to take fixed $t>0$. Starting with $V_i=K$, the
recurrence gives $V_{i+j}=K+j$ for $1\le j\le h$ exactly when
$Y_j>K+j$ for every such $j$. Equality at any step would
overshoot.

First replace $K+j$ by integers $c_j$ between $K$ and $K+h$,
constant on a bounded number of consecutive pieces. Write
$$
 G_i=\mathbf1_{\{Y_j>c_j,\ 1\le j\le h\}},\qquad
 G_{i-1}=\mathbf1_{\{Y_{j-1}>c_j,\ 1\le j\le h\}}.
$$
As in (10), translate the count with $V_i\ge K$ and weight $G_i$
by one place, then subtract the count with $V_i\ge K+1$ and
the same weight. The error is bounded by $1/H$ plus the
unweighted upward tie probability from Section 4. Hence
$$
 \Pr(V_i=K,\ G_i=1)
   =\mathbb E\left[
       \mathbf1_{\{V_{i-1}\ge K\}}
       \big(G_{i-1}-\mathbf1_{\{Y_0>K\}}G_i\big)
             \right]+o(1/b).                                 \tag{14}
$$
Replacing both weights separately by model weights could lose
too much precision. We replace their **difference**.

Take the boundary indices to be $0,h$ and the $1\le j<h$
where $c_j\ne c_{j+1}$. All other indices in $[0,h]$ have
identical constraints in the two products. The difference
therefore factors into their common interior indicator and a
difference on the bounded set of boundary indices. Outside
$\mathcal E$, for either the actual or the model difference to
be nonzero, some model boundary value must be at most $K+h+R$.
This costs $O(1/b)$ by (5). A change in a boundary comparison
costs $O(R/b^2)=o(1/b)$ altogether, since each index has at most
two thresholds and all have bounded scaled arguments.
A change in an interior comparison requires a model interior
value within $R$ of its threshold, costing $O(hR/b^2)=o(1)$.
This latter model event is independent of the low boundary event.
Likewise the model past event
$\mathcal D\cup\{|M-K|\le R\}$ has probability $o(1)$ and is
independent of the boundary. Together with (3) and (9), this
proves that in (14) one may replace $V_{i-1}$ by $M$ and every
$Y_j$ by $Z_j$ at total cost $o(1/b)$. The resulting expectation
is exactly
$$
              \Pr(M\ge K)F(K)\prod_{j=1}^h(1-F(c_j)).          \tag{15}
$$
Indeed the two model weights have identical expectations before
the extra condition $Z_0>K$, which is independent of the second
weight.

Finally sandwich $K+j$ between two such staircases by dividing
$[0,t]$ into a fixed number of equal subintervals and using the
smallest and largest $j$ in each nonempty group of $j/b$.
By (5) the logarithm of the product in (15) is
$$
              -\frac{e^{x_k}}b\sum_{j=1}^h e^{(c_j-K)/b}
                 +o(1).
$$
For each fixed subdivision the limiting sums after division by
$b$ are the lower and upper sums of $e^v$ on $[0,t]$. Refine
the subdivision after taking the limit in $X$. The product for
the desired thresholds is thus represented in (14)–(15) by
$\exp(-e^{x_k}(e^t-1))+o(1)$, uniformly for compact $x_k$.
Combining with (12) proves the run law in (2).
