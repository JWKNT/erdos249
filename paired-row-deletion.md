# Nearly all the bits available from a deterministic deletion

At a prescribed interior slot we can choose one summand by a
formula in the start and the row. Deleting it gives cancellation
on the original progression, in mean absolute value over starts,
and on the consecutive scan, in mean absolute value over rows.
The choice needs only a list of divisors. More generally one
can use distinct subsets of terms and read nearly as many fair
bits as the choice of subset can supply.

## 1. Allowed lists and the deterministic rule

Use [the original trial](paired-disjoint.md) with $T=6H$,
$t$ on the consecutive scan $I$ and $r$ uniform on any fixed interval
$J\subseteq[N,2N)$ of size at least $X^\alpha$, for any fixed
$0<\alpha<.8$. Write
$A=A(t,r)=B_*(t+Tr)-C_*(t)$ for either finite comparison.
Here $B_*(t+Tr)$ is $D_L(2r)$ or $D_m(2r)$ and $C_*(t)=D_m(i)$.
Keep the original step, gap, odd pairing and signs. Fix a
reference column and any prescribed interior slot $\epsilon m\le j\le(1-\epsilon)m$ for fixed
$\epsilon>0$, with
input $n=t+c+j$ and sign $\sigma$. Take
$$
 b_0=\prod_{P<p\le Z',\ p\mid n}p,\qquad
 \mathcal I=\{d>1:d\mid b_0\},\qquad M_0=2^{\omega(b_0)}-1,
 \qquad Z'=X^{1/(\ln m)^{24}} .
$$
Use the record $D=D(t)$ of
[the divisor-family theorem, Section 4](paired-divisor-family.md#4-all-subset-deletions-down-to-the-original-cutoff).
It includes $b_0$, the valuation and any prescribed $o(m)$ leading
bits of $2^{-j}V(n)$. All translates in this record are fixed
independently of the varying row. Here $K$ counts masks and is
unrelated to either list length.

For each $D$ choose an ordered list of $K=K(D)$ distinct nonempty
subsets $S_1,\ldots,S_K$ of $\mathcal I$. Allow $K$ and the output
length $s=s(D)$ to vary with the data. Assume
$$
                     2^s/K\longrightarrow0
                        \quad\text{in probability}.            \tag{1}
$$
Use defaults on failure events of probability $o(1)$. We can
restrict to $M_0\le m^{.8}$, so both $K$ and $2^s$ are at most
$X^{o(1)}$ after discarding failures. Take the least prime
$q>2N$. Delete the terms of the **single prescribed mask**
$$
 k=1+\left\lfloor K\left\{\frac{\lfloor t/T\rfloor^2 r}q\right\}\right\rfloor,
 \qquad
 A'=A-\sigma2^{-j}\sum_{d\in S_k}\varphi(n/d).                  \tag{2}
$$
Here $W_s(A')=\lfloor 2^s\{A'\}\rfloor$ is uniform to $o(1)$ in
mean conditional TV given the following data together.

* Any **one** of $t$, $t+Tr$ and $r$ in full, together with $K,s$.
* Arbitrary separate records of $t,t+Tr,r$ with $X^{o(1)}$ values each.
* Any prescribed $o(m)$ leading fractional bits of each of the four
  finite intact comparisons and of their omitted counterparts,
  for both lengths and both references.

The same holds for $W_s(A'-U)$, where $U$ denotes the unchanged
omitted comparison. One may also use a remote column with the two endpoints interchanged,
replacing $t$ by $t+Tr$ in the rank and the site record. In
particular, these conclusions give ordinary cancellation averaged
in absolute value over either starts or rows for any fixed nonzero
harmonic when $s\to\infty$. For a reference column one may even choose an interval $J(t)$
of at least $X^{.4+\alpha}$ rows separately at every start
when $0<\alpha<.4$, sampling $t$ first. This allows the worst
such interval at each start. A single prescribed row and the
intact harmonic remain open.

## 2. Uniform empirical estimate

By the linked Section 4 take $d_*=o(m)$ tending to infinity with
$d_*\ge 4m^{.8}$, also larger than the site word length, and
$\Pr(b_0>2^{d_*/2})=o(1)$. This is possible since
$\mathbb E\ln b_0=o(m)$. Conditional on $D$, couple
$R=2^{-j}\varphi(n/b_0)$ to a Haar angle $x$ with
$\|R-x\|\le2^{-d_*}$ except on a set of mean probability $o(1)$.
Off the same size of exceptional set the multipliers
$$
 c_u=\sum_{d\in S_u}\varphi(b_0/d)
$$
are distinct integers bounded by $b_0\le2^{d_*/2}$, and the
corresponding actual deletion angles are $c_u R$. Indeed the
no-relation statement with height one rules out every collision
after division by $\varphi(b_0)$. Distinctness depends only on $D$.
Thus the empirical points differ from $c_u x$ by at most
$\rho=2^{-d_*/2}$ each.

Put $U=2^s$ and $F=UL$ for an integer $L\ge1$ to be chosen.
On each retained record, independently of $x$ take $y$ Haar and
partition the circle into $F$ equal cells with origin $y$.
The grid indices of $c_u x$ are pairwise independent uniforms.
Indeed $(x,y)\mapsto(c_u x-y,c_v x-y)$ preserves Haar measure
for $u\ne v$ by its nonzero integer determinant. The expected TV
of the empirical cell frequencies from the uniform $F$-grid is
therefore at most $\tfrac12\sqrt{F/K}$ by the variance bound.
This calculation uses the entire conditional Haar law, before
discarding any failed couplings.

For **every** translation, reflection and set of accepted $s$-bit
words, its preimage is a union of at most $U$ arcs of the prescribed
total length. Enlarge by $\rho$ and take all intersecting fine cells.
The extra length is at most $2U\rho+2/L$. Hence the positive
excess of the perturbed empirical distribution on this test set
is bounded by the fine-grid TV plus this error. The bound works
simultaneously for all these tests, with the same origin $y$.
Taking $L=\lceil(K/U)^{1/3}\rceil$ bounds the expected supremum
of the coarse TV by
$$
             O\left(\mathbb E\min(1,(U/K)^{1/3})\right)+o(1).
                                                               \tag{3}
$$
Indeed $U\rho=o(1)$ under the caps, and TV is at most one on
all failures. This proves uniformity for an independent choice
of index in $[1,K]$ even given both $t,r$, by allowing rotation
by the entire actual comparison. The order in (1) is close to
the counting limit for this empirical statement, since its
support contains at most $K$ words.

## 3. Separating the two endpoints and the row

Write $R=|J|$, $L=|I|$ locally for fixed $J$, $\ell(t)=\lfloor t/T\rfloor$,
$e(z)=\exp(2\pi i z)$. For this calculation let $s$ denote the
second endpoint, and fix the number $K$ of masks.
For every $h\not\equiv0\pmod q$ and arbitrary endpoint and row
weights $a,b_*,c_0$ of modulus at most one,
$$
 \left|\mathbb E_{t\in I,r\in J}
     a(t)b_*(t+Tr)c_0(r)e(h\ell(t)^2 r/q)\right|^2
          \ll R^{-1/2}.                                        \tag{4}
$$
Indeed apply Cauchy in $s=t+Tr$ to remove $b_*$, using
$L+TN\ll L$. Expand the square and set the second row equal
to $r+v$, so its first endpoint is $t-Tv$, with
$\ell(t-Tv)=\ell(t)-v$. The square in (4) is bounded by a
constant times
$$
 \frac1{R^2}\sum_{|v|<R}
 \frac1L\sum_{t\in I}
 \left|\sum_{r\in J\cap(J-v)}
 c_v(r)e\left(\frac{h(2v\ell(t)-v^2)r}q\right)\right|,
$$
where $c_v(r)=c_0(r)\overline{c_0(r+v)}$ is extended by zero.
Here we dropped first-endpoint weights and restrictions independent
of $r$ after taking absolute values. The zero shift costs $1/R$.
For $v\ne0$ the functions of $\ell(t)$ indexed by distinct $r$
are orthogonal on the field modulo $q$, as $q>2N$. Each residue
appears at most $L/q+O(T)\ll L/q$ times since $Tq=o(L)$.
Thus the inner average is $O(\sqrt R)$ by Cauchy. This proves (4).

For the variable intervals split the starts by dyadic size
$R\le |J(t)|<2R$, beginning at $R_0=\lceil X^{.4+\alpha}\rceil$.
Restrict $a(t)$ accordingly and absorb $R/|J(t)|$. The same
square bound uses $|v|<2R$ and interval $J(t)\cap(J(t-Tv)-v)$
on the contributing starts. For $v=0$ use the actual length
$O(R)$. For $v\ne0$ bound the inner sum by its maximum over
all intervals in $[N,2N)$. Its mean square on the field is
$O(N\ln^2(2N))$. Indeed pad to a power of two, decompose each
interval into at most two dyadic blocks of each size and use
Cauchy across sizes. For each size the sum of the expected
squared block sums is at most $N$ by orthogonality. Thus the
bound for the original average on this size class is
$O((\sqrt N\ln(2N)/R)^{1/2})$. Summing geometrically gives
$O(X^{-\alpha/2}\ln^{1/2} X)$.

The indicator of any given rank in (2) is an interval on
$\mathbb Z/q$, of mean $1/K+O(1/q)$ and Fourier coefficient
absolute sum $O(\ln q)$ by the geometric sum. Consequently for
**any** bounded table $F_t(u)$, $1\le u\le K=X^{o(1)}$,
$$
 \left|
 \mathbb E_{t,r} a(t)b_*(t+Tr)c_0(r)
 \left(F_t(k(t,r))-\frac1K\sum_{u\le K}F_t(u)\right)
 \right|\le X^{-\alpha/4+o(1)}.                                  \tag{5}
$$
Indeed apply (4) to each nonzero Fourier mode of the indicator,
absorbing the table entry into the first endpoint weight. Sum over
$K$ ranks. Here and below bounded tables have modulus at most one. The same
estimate for fixed intervals holds with tables indexed by the other endpoint by
interchanging $s,t$ and using $-T$ for the translation in the proof,
when (2) uses $\ell(s)$. For this apply (4) on the enlarged
interval $I+TJ$ of length $L+O(TR)$ for $s$, inserting
$\mathbf1_I(s-Tr)$ in the other endpoint weight. Distribution
estimates on $s$ may use the original $I$ at total cost
$O(TN/L)=o(1)$ paid once.

## 4. Transfer to (2)

Fix $K,s$, the short labels, the intact words and an output word.
Each word condition tests a sum of two real endpoint functions
modulo one against an interval. For the output, the contribution of
the deleted terms belongs to the endpoint carrying the table,
with the index $k$ free. Such a test has an exact expansion
in separated weights of total absolute coefficient sum $O(m)$.
Indeed reduce both real functions to $[0,1)$. Membership is the
sum of at most two ordinary interval tests on their sum, each a
difference of two comparisons of the form $f<g$. Rank the union
of the two finite value sets in order with ties equal. There are
$O(XK)$ ranks, since the endpoints take $O(X)$ values. A strict
comparison tests the rank difference in an interval modulo twice
the number of ranks. Fourier expansion on that cyclic group has
absolute sum $O(\ln(2XK))=O(m)$ by the geometric sum, and each
character splits exactly. This treats even the real omitted sums
without rounding near word boundaries.

Multiply these expansions. Each term gives the weights of (5),
including a table at the marked endpoint with the entire
$D$-dependent mask list. An arbitrary test of any one of $t,t+Tr,r$ in full is one of
the separate weights. Fixing $K,s$ uses a weight at the endpoint
carrying the table. Summing the Fourier costs, short labels,
words and possible $K,s$ costs only $X^{o(1)}$. Thus the joint
law of the observations and output changes by $o(1)$ in TV.
For the remote version the mixing estimate uses the enlarged
interval $I+TJ$ and the other endpoint indicator. The empirical
estimate may replace the translated scan by $I$ at cost
$O(TN/|I|)=o(1)$ once. The independent-index conclusion now
gives the asserted mean conditional TV.

## 5. Sizes, including sparse subsets

Write $B=\ln m$. The two divisibility moments give
$\omega(b_0)=B+O(B^{2/3})$ with probability $1-o(1)$, with
deviation at most $B^{2/3}$ eventually off that exceptional set.

* For all singletons in increasing divisor order take $K=M_0$.
  One gets $s=\lfloor\log_2 M_0-a_m\rfloor$ for any slowly
  growing $a_m\to\infty$, or fixed $s=\lfloor B-2B^{2/3}\rfloor$.
* For all nonempty subsets in binary order take $K=2^{M_0}-1$.
  This gives $s=M_0-\lceil a_m\rceil$, or fixed
  $s=\lfloor m^\beta\rfloor$ for every $0<\beta<\ln2$.
* At this fixed polynomial depth one can require **exactly**
  $$
   w=\left\lceil\frac{(1+\delta)m^\beta}
                     {(\ln2-\beta)\log_2 m}\right\rceil
  $$
  deleted terms for any fixed $\delta>0$. Use all $w$-element
  subsets in lexicographic order. Since
  $\log_2\binom{M_0}w\ge w\log_2(M_0/w)
      =(1+\delta+o(1))m^\beta$ in probability, (1) holds.
  Even allowing all masks of size at most $w$, replacing
  $1+\delta$ by $1-\delta$ for $0<\delta<1$ would give fewer
  than $2^s$ choices by an exponential factor, by the upper
  bound $(w+1)(e M_0/w)^w$.

In these examples neither selecting the list nor computing the
rank uses a totient or any comparison measurement.

## 6. Selection among all significant terms

The [two-part argument](paired-active-divisors.md#9-every-proper-partition-gives-two-long-words)
lets us use **every active term** in this result. In particular
the one-deletion list may consist of the last $K$ complementary
divisors in increasing order for any $K\to\infty$ present with
high probability. These are the smallest active indices $n/d$. The
complements may use primes outside the range of Section 1.

Use $\mathcal I,Y_d,Y_0,\mathcal D$ from
[the active site](paired-active-divisors.md#1-statements), with the same fixed
interior slot $j$, $P=m/10$ and scan of $t$. Put
$D=(\mathcal D,[Y_0]_q)$, where $q=o(m)$ now denotes the
word length of the site total, independent of the prime in (2). Choose from $D$ an
ordered list of $K=K(D)$ distinct subsets
$S_1,\ldots,S_K$ of $\mathcal I$. Allow all subsets, even the empty one.
Assume $s=s(D)$ satisfies
$2^s/K\to0$ in probability. Use defaults on failures of total
probability $o(1)$.

For $Z_u=\sum_{d\in S_u}Y_d$, we have
$$
 \boxed{\quad
 \mathbb E_t\sup_{\theta\in\mathbb R}
 d_{\rm TV}\left(
    \frac1K\sum_{u\le K}\delta_{[\theta-Z_u]_s},
           {\rm Unif}_{2^s}\right)=o(1).
 \quad}                                                        \tag{6}
$$
The rotation may use **all** the observations. The conclusion is
uniform in the choice rule. One may also let the rule depend
on $w=o(m)$ arbitrary additional bits of $t$ under the stronger
hypothesis $2^{s+w}/K\to0$ in probability.

The conclusions for the selector in (2) hold on this
larger family. For example, with $M=|\mathcal I|$, choosing
all singletons gives $\lfloor\log_2 M-a_m\rfloor$ bits and
all nonempty subsets give $M-\lceil a_m\rceil$ bits for any
sufficiently slowly diverging $a_m$. Here
$M=m^{\ln2+o(1)}$ in probability. Masks can involve large
complementary primes and the rank can use their recorded order.

### The coefficient test

If $q>0$ and the list contains both the empty and full masks,
omit the empty one **in the empirical estimate**. This changes
TV by at most $1/K=o(1)$ in probability. For $u\ne v$ and
$0<|l|\le X^{o(1)}$, every phase
$$
                 c_0Y_0+l(Z_u-Z_v),\qquad |c_0|\le X^{o(1)}
$$
with integer frequencies has some nonzero active coefficient on
the retained boxes of
[Section 9 of the active proof](paired-active-divisors.md#9-every-proper-partition-gives-two-long-words).
Use $c_0=0$ when $q=0$. Indeed for $q>0$ the mask difference
is nonconstant by construction.
In particular the power saving of [the monomial estimate](paired-active-divisors.md#3-the-maximal-surviving-monomial) holds for every such
off-diagonal on the retained boxes. **Without** the site word
one can immediately divide by $l$ at $c_0=0$, dispensing with
the coprimality argument. The proof also works for coefficient
vectors of height $H=P^{o(1)}$ in place of binary masks using
height $4H$ in the no-relation condition. For $q>0$ require
distinct vectors modulo constant vectors.

### A positive bound for the empirical energy

Discard failures of $|\mathcal I|\le m^{.75}$ once, and
restrict to $2^{s+w}/K\le\alpha_m$ with $\alpha_m\downarrow0$
slowly. In the binary case $K\le 2^{m^{.75}}$. For the signed vectors the number of possibilities also has
a deterministic cap $X^{o(1)}$ on the retained set, since
$(2H+1)^{m^{.75}}=X^{o(1)}$.
Put
$$
 U=2^s,\qquad L=\lceil\alpha_m^{-1/3}\rceil,\qquad F=UL,
 \qquad \mu=K^{-1}\sum_{u\le K}\delta_{Z_u\bmod1}.
$$
Take a deterministic $F_{\max}=X^{o(1)}$ dominating $F$ and let
$H_*=\lceil m F_{\max}^2\rceil$. On the retained inputs the
energy of interest is
$$
 \mathcal E=\sum_{0<|l|\le H_*}
    \left|\frac{\sin(\pi l/F)}{\pi l/F}\right|^2
                           |\widehat\mu(l)|^2 .
$$
We claim that its expectation **with the retained indicators**
is $O(\alpha_m L)+o_\rho(1)$. A separate qualitative error
per mode would be insufficient.

Use positive upper bounds for exact records as follows.
Keep the cell and input residue separate. For each group of
hits of the prime record use its usual order $d_i$, discarding
actual counts above $d_i$ once. For a prescribed pattern with
at most $d_i$ hits require its hits and majorize absence of
further hits by the even Bonferroni sum through $2d_i$.
These products are nonnegative. If there are $N$ true hits
in a group, the sum of its majorants over prescribed patterns
is at most
$$
 1+\sum_{h=0}^{d_i}\binom Nh\binom{N-h}{2d_i+1}
 \le 1+\sum_{b=2d_i+1}^{3d_i+1}2^b\binom Nb .
$$
The product of these bounds has mean at most $1+o(1)$ by the
[record factorial estimates](paired-odd-resampling.md#2-finding-both-primes-after-selection).
Tripling the orders still costs $X^{o(1)}$ in all CRT rounding
and formal terms.

For each digit of $Y_0$ use a nonnegative majorant obtained
by enlarging its interval by $2^{-q}/10$ on both sides and
convolving with a Fejér kernel of order $\lceil m^2 2^q\rceil$,
dividing by the kernel mass inside that radius. Their pointwise
sum is bounded by three by overlap. Omit this step if $q=0$.
For arbitrary extra messages sum over their at most $2^w$
possible labels, ignoring the actual message indicator.
The box data in $\mathcal D$ are held fixed. On each formal
record use its prescribed energy, or zero for invalid lists and
parameters. This majorizes the true retained energy by positivity.

Expand the squares and the record majorants. Every off-diagonal
has a nonzero active coefficient by the preceding coefficient test. The signed expansion
has $X^{o_\rho(1)}$ terms including all masks, frequencies, digit
labels and residue splits, so the box saving makes their total
$o_\rho(1)$. For the diagonal keep the original positive
majorants. By Parseval on an interval of length $1/F$, the
sum of the squared sinc weights over all integers is $F$.
Thus the diagonal is at most $F/K\le\alpha_m L/2^w$ per
formal choice. The preceding mean bounds prove the claim.
All exceptional exposures were discarded before this calculation.

### Rotation and transfer

Convolve $\mu$ with uniform measure on an interval of length
$1/F$ centered at zero. By Parseval the squared $L^2$ distance
of its density from one is at most $\mathcal E+O(1/m)$, using
the squared sinc tail beyond $H_*$. For every rotation and every
set of accepted words, the preimage is a union of at most $U$
arcs. Enlarge it by $1/(2F)$ at each end. Its smoothed mass
dominates its original mass and its Haar mass increases by at
most $1/L$. Thus the empirical TV is at most
$1/L+\tfrac12\sqrt{\mathcal E+O(1/m)}$. Apply the retained
expectation bound and charge excluded inputs at unit cost.
First $X\to\infty$, then $\rho\downarrow0$ proves (6), restoring the omitted mask if necessary.

At the reference endpoint these mask lists give exactly the
tables in [the selector transfer](#4-transfer-to-2).
The table is a function of the marked endpoint and its rank, even though the
actual values of exposed primes enter the deleted terms.
For the remote endpoint interchange the endpoints as there.
For the variant deleting indices everywhere, restrict to fixed
row intervals. Isolation is then required
for a random pair $(t,r)$. Its failure probability is
$X^{-\varepsilon+o(1)}$ uniformly at each fixed row by Section 2 of
the active proof. Averaging this error costs $o(1)$ directly,
without summing over rows. Any tail change past $2m$ on
the isolation event is $O(X^{-1})$, negligible at these word
depths by applying (6) with one more slowly growing block of
bits within the slack in $2^{s+w}/K$. Keep the observations of
the original intact phases throughout. For start-dependent intervals we
use just the indicated occurrences, as in (2).
