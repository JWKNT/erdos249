# Gaussian transition of the Fourier and singular energies of a suffix

The true omission multiplied by a negative four-column suffix
has an explicit rank distribution. At any earlier cut a distance
$\omega(\sqrt{\ln m})$ slots from the end, in the range
below, the transition is Gaussian in log rank. The same law
holds for the suffix by itself and for arbitrary bounded
nonzero integer changes of its signs and coefficients.
A discrepancy in **either direction** for the genuine earlier
prefix gives a test of the original intact signed gains.

In particular, one can compare any fixed number of bins of
the observed and predicted spectral energies. A fixed positive
discrepancy in scan mean gives a fixed positive signed gain
in the weighted mean at frequency one. We have not proved
such a discrepancy for the actual prefixes.

## 1. The test on an uninterrupted actual prefix

Use [Prefix Spectrum §1](paired-intact-prefix-spectrum.md)
and [Hankel](paired-intact-hankel.md) at the original
cutoffs, with every row of the odd pairing and both references.
In particular $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$,
$P=m/10$, $\Pi=\prod_{p\le P}p$, $h=2p_*\Pi$ for a legal
step prime $p_*\in[m^3,2m^3]$, and $G$ is a legal strict
gap. Write
$$
  x=t+2hr,\qquad N=\lfloor X^{.8}\rfloor,\qquad N\le r<2N,
     \qquad L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor .
$$

With $e(y)=\exp(2\pi\mathrm i y)$ and
$\Delta_c V(n)=V(n+c)-V(n)$ put
$$
 \begin{aligned}
  V(n)&=\sum_{\substack{1<b<n,\ b\mid n\\(n/b,\Pi)=1}}\varphi(b),
    &D_j(x)&=\sum_{a=1}^j2^{-a}\Delta_h\Delta_G V(x+a),\\
  A_i&=D_L(x)-D_m(t+ih),
    &Y_i&=D_\infty(x)-D_\infty(t+ih),\\
  O_i&=A_i-Y_i, &g_i&=\Re\mathbb E_r(e(O_i)-e(A_i)),
       \qquad i=0,1 .
 \end{aligned}
$$
The row mean is uniform. The quantity
$\mu_i=\mathbb E_r e(Y_i)$ has modulus independent of $i$.
By [Poisson](paired-poisson.md) and [Disjoint (5)](paired-disjoint.md)
the omitted mean $\mathbb E_r e(O_i)$ is $\rho+o(1)$,
$\rho=\exp(-1/(8\ln2))$.

For a unit-valued row function $F$ consider either of the
following top-$K$ energies $p_K(F)^2$, starting at zero
for $K=0$.

* For $p_K=\mathcal L_K$, sum the $K$ largest squared absolute
  Fourier coefficients $|\mathbb E_r F(r)e(-nr/N)|^2$ over
  frequencies $n\bmod N$.
* For $p_K=s_K$, sum the $K$ largest squared singular values
  of the matrix
  $$
    \frac{F(N+u+z)}{\sqrt{M D'}},\qquad
    M=\lfloor N/m\rfloor,\quad D'=N-M+1,\quad
                  0\le u<M,\quad 0\le z<D',
  $$
  padding the singular list by zeros up to length $N$.

Both total energies equal one.

Take $j_0<L$, $L-j_0=\omega(\sqrt B)$, and set
$$
 \begin{aligned}
   a_0&=\ln(X2^{-j_0})-\ln P,\qquad
   R_*=\frac8{\ln2}a_0^2,\qquad
   v^2=\frac4{\ln2}\left((\ln P)a_0^2+a_0^3/3\right),\\
   F&=e(D_{j_0}(x)-D_m(t+ih)),\qquad
   W=e(O_i-D_L(x)+D_{j_0}(x)).
 \end{aligned}
$$
The reference in $F$ is only a constant rotation. In particular
both of its spectra use just the **actual prefix**. For any
fixed $\eta>0$ require $R_*\le(.8-\eta)\ln X$.
With $\Phi$ the standard normal distribution function put
$$
      \mathcal Z(K)=\Phi\left(\frac{\ln K-R_*}{2v}\right)
                  \quad(0<K<N),\qquad \mathcal Z(0)=0,\quad \mathcal Z(N)=1.
$$

**Theorem.** For either choice of norm, uniformly in rank,
start, gap and step,
$$
     \boxed{\displaystyle p_K(W)^2=\mathcal Z(K)+o(1).}                    \tag{1}
$$
Under exact agreement the same law is necessary for $F$.
Indeed $F\overline W=e(Y_i)$ exactly. The related Fourier results
at bounded $(L-j_0)/\sqrt B$ and at $R_*$ crossing
$\ln N$ are given in [Critical Spectrum](paired-intact-critical-spectrum.md)
and [Rank Saturation](paired-intact-rank-saturation.md) respectively.
The latter uses a prescribed suffix and allows a vanishing
proportion of exceptional starts.

### Signed gains

Take any fixed number of bins $0=K_0<\cdots<K_b=N$,
allowing all interior ranks to vary with the trial. Define
$$
  A_j^*=p_{K_j}(F)^2-p_{K_{j-1}}(F)^2,\qquad
  B_j^*=\mathcal Z(K_j)-\mathcal Z(K_{j-1}),\qquad
  U=\sum_{j=1}^b\sqrt{A_j^*B_j^*}.
$$
Then
$$
 \boxed{\displaystyle
           |\mu_i|\le U+o(1),\qquad g_i\ge\rho-U-o(1).}         \tag{2}
$$
Indeed in the Fourier case apply rearrangement to the
absolute values of the two transformed vectors, then
Cauchy on each bin and (1). For the matrices the inner
product differs from $\mu_i$ by $O(M/N)$ since only the
distribution of the row indices changes, with that error
in total variation. Apply von Neumann's trace inequality
on the ordered singular values, then Cauchy as before.
For the last inequality use $g_i=\Re\mathbb E_r e(O_i)
-\Re\mathbb E_r e(A_i)$ **with the untwisted comparison**
$W'=e(-D_L(x)+D_{j_0}(x))$. Its spectrum satisfies
the same law by §2, and $F\overline{W'}=e(A_i)$.

At each $t$ take $\mathcal C(t)$ to be the maximum of
$1-U^2$ over either norm, the allowed partitions, and
any family of cuts with uniform parameters as above.
Include zero for an empty family. The choices can be made
using only the finite lists, and are independent of the
reference. Use the normalized $\lambda$ and $\lambda\omega$
averages of Hankel §1. Then

$$
 \boxed{\displaystyle
   \left\langle \frac{g_0+g_1}{2}\right\rangle_\omega
       \ge\frac{1.6708}{4.5}
          \left(1-\sqrt{1-\langle\mathcal C\rangle}\right)-o(1).}   \tag{3}
$$
In fact (2) gives $|\mu_i|^2\le1-\mathcal C+o(1)$, so
Hankel §4 applies directly. The two-bin case allows
$\mathcal C$ to be replaced by the maximum of
$|p_K(F)^2-\mathcal Z(K)|^2$ since the total variation distance
of two discrete probability laws with affinity $U$
is at most $\sqrt{1-U^2}$ by Cauchy. No positive threshold
on this mean discrepancy is needed in (3).

For example an interval of log ranks of length $2v$
carries at most $2\Phi(1/2)-1+o(1)<.383$ energy of $W$,
by symmetry and unimodality. If the same interval carries
at least $.92$ energy of the actual prefix, grouping the
interval and its complement in (2) gives
$$
       g_i\ge\rho-\sqrt{.92\cdot .383}-\sqrt{.08\cdot .617}
                           -o(1)>.018 .
$$
Here the affinity increases in the comparison mass up to
the observed mass and decreases in the observed mass above
the comparison mass. For (3) any fixed excess over $.383$
on a positive fraction of the plateau suffices instead.

## 2. Signed words in four columns

More generally allow simultaneous changes at both ends.
At the remote positions let $E$ be any integer linear
combination of complete terms $2^{-j}V(x+c+j)$ with
$c=0,h,G,G+h$ at depths $1\le j\le (2-\delta)B$
for fixed $\delta>0$. Section 7 gives longer initial
blocks on certain residue classes of starts.

Use $k$ distinct late physical inputs in the same four
columns with $1\le j_l\le L$ and nonzero signed integers
$q_l$ bounded in absolute value by a fixed constant. Put
$$
 \begin{aligned}
  Z&=\sum_l q_l 2^{-j_l}V(x+c_l+j_l),\qquad
       d_l=\ln(X2^{-j_l}),\quad d=\max_l d_l,\\
  R&=4\sum_l d_l,\qquad
       R_*=4\sum_l(d_l-\ln P),\qquad v^2=\sum_l(d_l^2-(\ln P)^2),\\
  F&=e(A_i-E-Z),\qquad
       W=e(O_i-E-Z),\qquad W'=e(-E-Z).
 \end{aligned}
$$
Allow either range below.
$$
 \begin{array}{ll}
 \text{I.}& k\to\infty,\quad B=o(d),\quad k=O(d),\quad
       \sum_l d_l\asymp kd,\quad R\le(.8-\eta)\ln X.\\
 \text{II.}& d=O(B),\qquad R_*/B\to\infty .
 \end{array}                                                    \tag{4}
$$
Then (1) holds for both $W,W'$ with these $R_*,v$.
The signed tests (2) and (3) therefore hold for this
whole family, including any allowed choices at each trial
and start with uniform parameters.

For the original uninterrupted prefix take $E=0$ and
$Z=D_L(x)-D_{j_0}(x)$. Summing the progressions down to
$\ln(X2^{-L})-\ln P=O(\sqrt B)$ gives
$$
     R_*=\frac8{\ln2}a_0^2+O(a_0+B),\qquad
     v^2\sim\frac4{\ln2}\left((\ln P)a_0^2+a_0^3/3\right).
$$

The first error is $o(v)$. The §1 theorem follows by
passing to subsequences with $d/B$ bounded or tending
to infinity, decreasing $\eta$ slightly if necessary.
For a cut with $R_*\sim\lambda\ln X$, $0<\lambda<.8$,
one has $v\asymp m^{3/4}$. At $B=o(d)$ and $d=o(B^2)$
the correction $4k\ln P$ in the center of this complete
suffix is larger than the width.

### Early inputs

Simultaneously at all early inputs the totient is divisible
by $2^j$ outside $o(1)$ of the rows, uniformly at every
physical start. Indeed count factors $m^{10}<p\le X^{.01}$
of each input with weights $\min(v_2(p-1),A)$, $A$ a fixed
integer with $2^{1-A}<\delta/3$. The independent reciprocal
mean is $(2-2^{1-A})B+O_{A}(\ln B)$ by Mertens in the
finitely many reduced classes $1\bmod 2^a$, $a\le A$.
The fourth centered moment on the rows is $O_A(B^2)$. To see this,
expand the product and compare each set of at most four
distinct primes by CRT with the independent Bernoulli model,
costing $O_A(B^4 X^{.04}/N)$ in total. In that model terms
with singly occurring primes vanish and the two-pair and
fourfold terms give the stated bound. The probability of
not reaching $(2-\delta)B$ is $O_\delta(B^{-2})$ at each
site. Sum over $O(B)$ sites. By the exact affine formula for
$V$, $e(-E)$ therefore equals a single real exponential up
to $o(1)$ in row $L^2$, uniformly even in the coefficients.

## 3. Prime reports and the denominator law

Apply [Prefix Spectrum §§3–4](paired-intact-prefix-spectrum.md).
Remove the early twist for now. The $l$-th late label
$n_l=x+c_l+j_l$ reports its prime divisibilities through
$Y_l=m^4 e^{d_l}$. Use the frozen approximation to
$2^{-j_l} V(n_l)$ given there,
$$
       2^{-j_l} n_l^0(F_P(n_l)-F_{Y_l}(n_l)),\qquad
       F_Y(n)=\prod_{p\le Y,\ p\mid n}(1-1/p),
$$
with $n_l^0$ the first-row value. The omission, if used,
adds $O(\sqrt B)$ labels with cutoff $Y_0=m e^{\sqrt B}$
and a reference rotation. The errors in row $L^2$ are $o(1)$
by the estimates there, unchanged up to a constant from the
bounded multipliers $q_l$. Primes dividing $2h$ are fixed.
The independent model samples one uniform row residue per
other reporting prime. Its law on the reports differs in
total variation by $o(1)$ from the actual row law. For
range I this is Prefix Spectrum §3 directly. For range II
its proof still applies since $k=O(B)$ by four labels
per depth, all log cutoffs are $O(B)$, and total expected
hit log is $O(B^2)=o(\ln X)$. The CRT estimates there
can then use any sufficiently small fixed positive exponent.

Write $f$ for the frozen unit in this model. In its orthogonal
expansion the component $f_D$ at each squarefree product of
random primes $D$ is obtained by applying $1-\mathbb E_p$ on
primes dividing $D$ and $\mathbb E_p$ at all others, where
$\mathbb E_p$ averages only that coordinate. Regard $D$ as
random with probability mass $\|f_D\|_2^2$. For a squarefree $b$,
Prefix Spectrum (10) gives
$$
        C_b=\Pr(b\mid D)\le\prod_{p\mid b}4a_p,
$$
with $a_p$ the probability of any hit at $p$. We prove
$$
     \boxed{\displaystyle
         \Pr(\ln D\le z)=\Phi((z-R_*/2)/v)+o(1)}                \tag{5}
$$
uniformly in $z$. This model statement also holds in range I
if the upper bound on $R$ is relaxed to $R\le.81\ln X$,
since the proof of (5) uses only the growth bounds in (4)
and $R=O(\ln X)$.

### Conditioning away shared classes

Put $U=md^4$. Call a random prime bad if it is at most $U$
or divides a nonzero difference between any two labels,
including omission labels. The differences are all nonzero
by disjointness. For the set $\mathcal B$ of primes above
$U$ dividing such a difference,
$$
          \sum_{p\in\mathcal B}\frac{\ln p}p
            \ll\frac{(k+\sqrt B)^2\ln X}{U}\ll d^{-2}.           \tag{6}
$$
In the orthogonal support law of Prefix Spectrum §4 the
expected contribution of bad primes to $\ln D$ is
$$
                  O(k\ln d+B)=o(v).
$$
In range I, $v\asymp d\sqrt k$ and $k=O(d)$.
In range II, $v^2\asymp BR_*$ and $R_*\gg k^2$ by at
most four labels per depth, so $B+k\ln B=o(v)$.
The inclusion estimate gives the bound by summing over all
labels, using $\sum_{P<p\le U}(\ln p)/p=O(\ln d)$ and
$\sum_{P<p\le Y_0}(\ln p)/p=O(\sqrt B)$ by Mertens.
Thus by Markov we can ignore the bad prime part of $\ln D$
at the desired scale.

To take the marginal support law on the good primes condition
on the bad prime data and average afterwards, by Parseval in
the bad coordinates. The good prime classes are all disjoint.
Couple their hits to independent Bernoulli variables, one per
label and prime, of means $1/p$. By Prefix Spectrum §5 this
costs $O((k^2+B)/U)=o(1)$ in total variation of the reports,
thus $o(1)$ in total variation of the prime support law by
the joint-coordinate argument there. In separate coordinates
the supports are independent across labels. Their union gives
the prime support, and the chance of any duplicate in the
supports is $O((k^2+B)/U)=o(1)$ by Prefix Spectrum (10).
Omission labels contribute $O(B)=o(v)$ in expectation to the
logarithm and may therefore be dropped at this scale.
Consequently it suffices to prove a central limit theorem for
the sum of the independent individual late-label support logs
$T_l$, uniformly in every assignment of the fixed tests.

## 4. The center and variance in range I

Locally write $t=d_l$, $Y=Y_l$. We prove
$$
       \boxed{\displaystyle
         \mathbb E T_l=2(t-\ln P)
                     +O\left(\ln d+t^{1/3}(\ln t)^{2/3}\right).}   \tag{7}
$$
Write $\gamma=|q_l|2^{-j_l}n_l^0 F_Y(n_l)$ in the independent
model including all fixed data. By Mertens and $t\ge B$,
$$
                  e^t/t\ll\gamma\ll e^t .
$$
Changing a good prime $p$ from a miss to a hit multiplies
the product factor by $1-1/p$. Thus the variance formula
Prefix Spectrum (11) at degree one gives

$$
 \begin{aligned}
     \mathbb E T_l
       &=2\sum_{\substack{p\le Y\\p\ {\rm good}}}
           \frac{\ln p}{p}\,
             \mathbb E[\mathbf1_{p\ \mathrm{miss}}
                   (1-\Re e(\gamma/p))]\\
       &=2(t-\ln P)-2\Re
           \sum_{U<p\le e^t}\frac{\ln p}{p}\mathbb E e(\gamma/p)
                  + O(\ln d).
 \end{aligned}                                                    \tag{8}
$$
Indeed dropping the miss indicator costs $O(\sum_p(\ln p)/p^2)$,
and $p>e^t$ costs $O(1)$ by the quadratic cosine estimate
and dyadic summation. Fill the holes above $U$ using (6)
and allowing for the single fixed step prime. Mertens'
formula gives the constant part, since $\ln U-\ln P=O(\ln d)$,
even if $e^t<U$.

We use [Y. Suzuki, Lemma 7](https://arxiv.org/pdf/1811.02556v2#page=14)
as in [Harmonics §6](paired-intact-harmonics.md). Put
$$
       T=A t^{2/3}(\ln t)^{1/3}
$$
with $A$ a sufficiently large fixed constant. If
$e^{.8t}\le Q\le e^{1.1t}$ and
$e^T\le H\le Q/t^{40}$, then for $H<H'\le2H$,
$$
              \sum_{H<p\le H'} e(Q/p)\ll H t^{-13}.             \tag{9}
$$
This follows with parameter $18$, since the second term in
the parentheses of Suzuki's estimate is $(H/Q)^{1/2}$.

For $p>\max(U,e^T)$ in (8) first discard $p>e^t/t^{43}$
at $O(\ln t)$ cost by Mertens' formula. Freeze the whole
baseline $\gamma$, now common to every term of the sum.
Apply (9) with $Q=\gamma$ on successive dyadic intervals
starting at $\max(U,e^T)$, and use partial summation for
the weight $(\ln p)/p$. The bound is $O(t^{-12})$ per
interval, hence $o(1)$ in all.

For the remaining probes $U<p\le e^T$ we may assume
$U<e^T$. Here a second prime in the baseline gives the saving.
In the independent hits of the label use the good primes
$q$ in all complete dyadic intervals contained in
$$
                      [e^{2T},e^{t/2}].
$$
The probability that none hits is $O(T/t)$ by Mertens'
product theorem. In fact the excluded primes above $e^{2T}$
from the nonzero differences number $O(d^2m)$, and there
is at most one further exclusion for the step. The unavailable
reciprocal mass is negligible since $e^T>md^4$. The probability
of more than $t$ hits in those intervals is $O(t^{-10})$
by factorial moments since the mean is $O(\ln t)$.

Otherwise expose the counts in all intervals, choose a hit
uniformly in the highest occupied interval, and reveal all
other hits of the label. The chosen prime $q$ has weights
proportional to $1/(q-1)$ over the available primes there by
Bernoulli odds. With $\gamma'$ the product including the other
hits only, the probe phase is
$$
              e(\gamma/p)=e(\gamma'/p)e(-\gamma'/(p q)).
$$
Apply (9) with $Q=\gamma'/p$, since $p\le e^T$ and the
same product bounds hold for $\gamma'$. Partial summation
against $1/(q-1)$ gives $O(t^{-13})$. Excluding the
$O(d^2m+t)$ unavailable primes costs
$O((d^2m+t)e^{-2T})=o(t^{-13})$ by $md^4<e^T$.
The denominator of the conditional average is $\gg1/t$
by the prime number theorem, hence the conditional mean
has modulus $O(t^{-12})$. This argument is uniform over
all the bad prime data, which may include arbitrarily many
fixed hits.

Averaging, $|\mathbb E e(\gamma/p)|\ll T/t$ for each such
probe. Their total weight is $O(T)$, so the cost is
$O(T^2/t)=O(t^{1/3}(\ln t)^{2/3})$. This proves (7).
The use of the second prime is needed here because $O(T)$
per label alone can exceed the required aggregate error.

### Variance and aggregation

All individual moments through order three are
$O_s(t^s)$ by Prefix Spectrum (10). The exponential moment at
parameter $1/\ln Y$
is bounded by $\prod_{p\le Y}(1+4(p^{1/\ln Y}-1)/p)=O(1)$
by the inclusion estimate and Mertens. For each fixed $\xi>0$ and $t\ge\xi d$
we have
$$
                         \operatorname{Var}(T_l)=t^2+o(t^2)
$$
uniformly. Indeed Prefix Spectrum §4 applies with the good
primes. Its proof uses the lower cutoff only to ensure
that every prime in the central range
$Y^\epsilon<p\le Y^{1-\epsilon}$ is available for each fixed
$\epsilon>0$, and $\ln U=O(B)=o(t)$. The extra holes from
(6) and the single fixed step have reciprocal mass $o(1)$.
They may be filled in the prime summation of that proof at
any fixed degree for cost $o(1)$, since the baseline and
all other primes are frozen before the oscillatory sum.
The uniform exponential majorant is unchanged.

By (7) and $k=O(d)$, the sum of means is
$$
        R_*/2+O\left(k(\ln d+d^{1/3}(\ln d)^{2/3})\right)
             =R_*/2+o(v).
$$
The sum of variances is $(1+o(1))v^2$ by the second-moment
bound on $t<\xi d$ and then sending $\xi$ to zero.
The sum of third absolute central moments is $O(kd^3)=o(v^3)$.
Lyapunov's central limit theorem applies uniformly by
taking any sequence of fixed data. The reduction of §3
therefore gives (5) in range I.

## 5. The range closer to the original cutoff

In range II use the same conditioning as in §3.
Put $t=d_l$, $a=t-\ln P$ at a given label, so
$$
            c\sqrt B\le a\ll B,\qquad t\asymp B.
$$
Let $T_l$ be its good-prime log support after conditioning on
the bad prime data. Uniformly in that data we claim
$$
       \mathbb E T_l=2a+O(\ln B),\qquad
       \operatorname{Var}(T_l)
               =(1+o(1))(t^2-(\ln P)^2),\qquad
       \mathbb E T_l^3\ll B^2 a.                                  \tag{10}
$$

For the proof use the variance quantities $C_D$ of
[Prefix Spectrum](paired-intact-prefix-spectrum.md)
§4 in the one-label model. For any set of up to three
distinct good reporting primes with product $D$,
$$
       C_D\ll \frac1D\min\left(1,
                   \left(\frac{e^t}{\max_{p\mid D}p}\right)^2\right).
$$
Indeed in the difference formula (11) there, perform the
difference in the largest prime first. The turn changes
by $O(e^t/p)$ at this prime, uniformly over all tests.

The reciprocal sum below $e^t$ is $O(a/B)$ by Mertens'
formula for $\sum(\ln p)/p$. Above $e^t$ with the displayed
quadratic weight it is $O(1/B)$ by dyadic summation,
whereas through $Y_l=e^t m^4$ without the weight it is
$O(1)$. Thus on expanding the third moment, grouping
repeated primes and applying the weight to the largest,
the estimate in (10) follows since $\ln Y_l=O(B)$.

Keep for now only the support at good primes in
$\mathcal P=(U,e^t/t^{43}]$ and call its log $T'$.
The discarded part has first moment $O(\ln B)$
and second moment $O(B\ln B)$ by the same argument,
using the reciprocal sum $O((\ln B)/B)$ from $e^t/t^{43}$
through $e^t$. Let
$$
       M_j=\sum_{p\in\mathcal P}\frac{(\ln p)^j}p
                  \qquad (j=1,2),
$$
summing only good primes. Then
$$
       M_1=a+O(\ln B),\qquad
       2 M_2=t^2-(\ln P)^2+O(B\ln B)
$$
by Mertens' formula, partial summation and (6) for the missing primes.

We show
$$
 \begin{aligned}
   \sum_{p\in\mathcal P} (\ln p)^j C_p &= 2 M_j+o(1)
                                                        \quad(j=1,2),\\
   \sum_{p,q\in\mathcal P,\ p\ne q}
                   (\ln p)(\ln q) C_{pq} &= 4 M_1^2+o(1).
 \end{aligned}                                                    \tag{11}
$$

In Prefix Spectrum (11) drop the required misses for cost
$o(1)$ by $\sum_{p>U}p^{-2}\ll1/U$, then freeze the baseline.
The diagonal in the squared absolute value gives $2$ or $4$
respectively, with repeated prime indices costing $o(1)$.
For any off-diagonal term choose a prime in the symmetric
difference and hold the other prime, if any, fixed.
The chosen prime occurs only as $e(\pm Q/p)$ in the
oscillatory factor, with $e^t/t\ll Q\ll e^t$. The allowed
dyads all meet (9) since $\ln U\asymp
t\gg t^{2/3}(\ln t)^{1/3}$. Summing the weighted estimate by
partial summation over the dyads gives $O(B^{j+1}B^{-13})$
for weight $(\ln p)^j/p$ before removing holes. Excluding
the other prime and the step prime costs $o(B^{-2})$,
and holes of (6) cost $O(B^{j-3})$.
In the second line of (11) we have $j=1$ in this summation,
with remaining weight $O(B)$. This proves (11).

It follows that $\mathbb E T'=2M_1+o(1)$ and
$\operatorname{Var}(T')=2M_2+o(B)$. Since
$t^2-(\ln P)^2\asymp Ba\gg B\ln B$ with diverging ratio,
the discarded $L^2$ error does not alter the leading
variance. This proves (10).

### Aggregate

We have $v^2\asymp B R_*$ and $R_*\gg k^2$ by the four
labels per depth. Hence
$$
            B+k\ln B=o(v).
$$
Thus the conditional means in (10) sum to $R_*/2+o(v)$
and their variances to $(1+o(1))v^2$. The Lyapunov ratio
is $O(B^2 R_*/v^3)=O(\sqrt{B/R_*})=o(1)$.
As in §4 the conditional central limit
theorem is uniform. Bad primes and omission labels cost
$O(B+k\ln B)=o(v)$ in expected support log, and the
good-prime coupling costs $o(1)$ in total variation.
This proves the normal approximation for the support
log in the original model, proving (5).

## 6. Passing the critical width to ranks

Use Prefix Spectrum §6 with $D_{\max}=X^{2a+\delta}$,
$a=R/(4\ln X)$ and $4a+4\delta<.8$ uniformly. By (5) the
discarded model norm is $o(1)$. In (14) there the loss in log
coefficient relative to $1/D$ is at most
$\omega(D)\ln(C_1(k+B))$.

Its expectation is $O((k+1)\ln^2 d)=o(v)$ since
$\mathbb E\omega(D)\ll k\ln\ln(\max_l Y_l)+1$ by (10)
there, using $\sqrt B\sum_{P<p\le Y_0}1/p=O(1)$ for
the omission labels. In range I use $k=O(d)$ and $v\asymp d\sqrt k$.
In range II use $k=O(B)$ and $v\gg k\sqrt B$.
Choose $B=o(w)$, $w=o(v)$ so the loss exceeds $w$ only
on mass $o(1)$, by Markov. Discard those supports as well.

By Prefix Spectrum §6 the resulting exponential polynomial
approximates $W$ to $o(1)$ row $L^2$ error after the common
real twist. Its coefficients obey $|c_{b,D}|\le e^w/D$,
and their squared sums over any denominator range agree
with that range's model mass up to $o(1)$. Frequencies have
circular spacing $\Delta=D_{\max}^{-2}$. In both row and
Hankel spaces, all partial sums on disjoint frequency sets
are orthogonal up to $o(1)$, with squared norms given by
their coefficient energies up to $o(1)$. In fact the absolute
off-diagonal row sums of the normalized exponential Gram
matrix are $O(\ln(2N)/(N\Delta))=o(1)$ by geometric summation
in increasing distance, using the longer side of the
rectangle in the Hankel case. The Hankel error of approximating
$W$ is also $o(1)$, since its squared Frobenius error is bounded by
$N/D'$ times the squared row error.

Put $t_\pm=\tfrac12\ln K\pm2w$. The portion with $\ln D\le t_-$
has rank at most $e^{2t_-}\le K$, by counting fractions.
Its discrete Fourier cost is $\ll m e^{t_-}$ by Cauchy on
the coefficients and geometric summation. Keeping its $K$
largest Fourier coordinates therefore incurs $o(1)$ error
in row $L^2$. Projecting onto the resulting test in either
space gives
$$
             p_K(W)^2\ge\Pr(\ln D\le t_-)-o(1)
$$
by the preceding norm and orthogonality estimates. If the
test norm tends to zero the lower bound is trivial.

For the upper bound, the portion with $\ln D>t_+$ has all
discrete row Fourier coefficients $\ll e^{w-t_+}$ by
the spacing estimate of Prefix Spectrum §7 on the full
retained set. Every rank-$K$ test costs $O(\sqrt{mK})$ by
[Hankel §2](paired-intact-hankel.md) with these dimensions,
so this portion pairs to $o(1)$ with it.
The same holds for the Fourier tests. Consequently
$$
             p_K(W)^2\le\Pr(\ln D\le t_+)+o(1).
$$
Apply (5) at the two endpoints and $w=o(v)$ to conclude (1).

## 7. Longer initial blocks on arithmetic progressions of starts

There is a version of §2 with much longer simultaneous
early changes. For any fixed $c_0<\sqrt{.2}$ with $c_0>0$, put
$$
           J_0=\left\lfloor c_0\sqrt{m/B}\right\rfloor .
$$
There exists a class of starts modulo a divisor of $\Pi$
on which one may take $E$ to be an arbitrary integer signed
combination of **all first $J_0$ inputs in all four columns**.
Every estimate above with early cutoff $(2-\delta)B$ then
holds at every start in this class with the same constants,
including (1) and (2).
The class can depend on $G$ but is common to every legal
step prime. It supplies at least $X^{1-.1/\ln2-o(1)}$ starts
in every fixed positive fraction of the scan. To use (3)
as stated for a menu involving this extension, keep the
extended alternatives only on their corresponding classes,
with the original shorter choices elsewhere. This does not
give a positive density of the enlarged classes.

Indeed for each $v=0,1$ and $1\le j\le J_0$ require
$$
               \sum_{\substack{3\le q\le P\\q\mid t+vG+j}}
                       v_2(q-1)\ge\max(0,j-\lfloor B/20\rfloor).
$$
The left uses primes only. Assign disjoint primes greedily,
imposing $t\equiv-vG-j\bmod q$ on each assigned prime.
Truncate available weight at a fixed $A$ per prime.
By the prime number theorem in the finitely many progressions
$1\bmod 2^a$ for $1\le a\le A$, the supply is
$$
         \big(.1(2-2^{1-A})+o(1)\big)m/B.
$$
Choose $A$ large enough since even allowing overshoots
$O(AJ_0)$ the demand is $(c_0^2+o(1))m/B$.
CRT gives the claimed class without any need to avoid primes
that force extra labels. Divisibility persists at every row
and both step endpoints since $\Pi\mid h$.

For any one input let $S'$ count its distinct prime
divisors in $(m^{10},X^{1/B^5}]$. Uniformly in the
fixed start,
$$
 \Pr(S'<B/20)\le e^{B/10}\mathbb E e^{-2S'}
                           \le m^{-.76+o(1)}.
$$
In fact expand the product with local factor
$1-(1-e^{-2})\mathbf1_{q\mid z}$ through the first
even order at least $20B$, giving an upper bound
by Bonferroni. Compared with independent Bernoulli hits
the rounding error is $X^{o(1)}/N$ by CRT. The independent
mean is at most
$\exp(-(1-e^{-2})(B-O(\ln B)))$, and the omitted tail
is at most $\sum_{k\ge20B} (B+O(\ln B))^k/k!$, negligible
by the factorial bound. This proves the display.
Consequently the required valuation from large prime
factors is present at **every** early address simultaneously
apart from $o(1)$ row mass. Together with the forced small
factors this gives $v_2(\varphi(z))\ge j$.
The early unit is thus a common real exponential up to
$o(1)$ in $L^2$, as required. The affine terms themselves
are retained, including any dependence on the pattern of
sign changes. With the original four signs at one depth
their dependence on the row cancels.

This construction also allows testing a finite uninterrupted
middle after deleting both contiguous ends. The early end
can have length $c_0\sqrt{m/B}$, while the late end can set
any fixed rank exponent in $(0,.8)$. This does not bound
the singular mass of that middle from below on the small
side or from above on the large side.
