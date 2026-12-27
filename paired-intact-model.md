# Pointwise remote means from two other prime steps

Use [the many-prime theorem through §8](paired-intact-many.md).
Keep a single legal strict gap $G$ and a family $\mathcal P$ of
at least $cM/\ln M$ admissible steps $p h_0$, $M=m^3$, $M\le p\le2M$ prime,
$h_0=2\Pi$, for any fixed $c>0$. Suppose throughout an interval $I$ of length
$\omega(NMh_0)$ we have the pointwise bound
$$
                \max_i C_i^p(t)\ge\rho-o(1)                 \tag{1}
$$
uniformly for all these primes. In particular this is forced
if there is no simultaneous exact comparison. Let $I'$ be the
middle half of $I$, or any fixed concentric fraction of length
$\gamma |I|$ with $0<\gamma<1$. Write $Q=2^{h_0}$,
$z(t)=e(Z_\infty(t))$, $f_d(t)=z(t+dh_0)\overline{z(t)}$
as in §1 there. The complex remote mean $M^p(t)$ is $M_p(0)$
with base $t$, over all $N$ original rows.

**Conclusion.** There is a single integer $K$ modulo $Q^2-1$.
Put
$$
 Z^*(t)=e\left(\frac{2^t K}{(Q-1)(Q^2-1)}\right),\qquad
 F_d(t)=Z^*(t+dh_0)\overline{Z^*(t)},\qquad
 \Xi(t)=e\left(\frac{2^t K}{Q+1}\right).
$$
Then for **every** $t\in I'$ and every legal $p$,
$$
                 M^p(t)=\rho F_p(t)+o(1)                     \tag{2}
$$
with a uniform error. In particular both actual real means are
at most their respective true omitted means plus $o(1)$
pointwise. For any fixed $\delta>0$, for $p\in\mathcal P$ wherever
$|1-\Xi(t)|\ge\delta$ one also has uniformly
$$
              f_p(t)=F_p(t)+o(1),\qquad
    C_0^p(t)=\rho+o(1),\qquad
    C_1^p(t)=\rho\Re\Xi(t)+o(1).                              \tag{3}
$$
Thus in the absence of simultaneous exact comparisons every
$p\in\mathcal P$ satisfies $C_0^p>C_0^{o,p}$ and
$C_1^p\le C_1^{o,p}-\rho\delta^2/4$ at **every** such point.
If $Q+1\nmid K$, there are such residue classes modulo $h_0$
with $\delta=1$ by doubling. The model is unchanged in all
conclusions by the choice of representative for $K$.

We use the following elementary inverse assertion.
$$
       \mathbb E_{q\in\mathcal P}|e(q\alpha)-1|^2=o(1)
                 \quad\Longrightarrow\quad M\|\alpha\|=o(1). \tag{A}
$$
Indeed for a slowly decreasing $\epsilon\to0$, the differences $v=q_1-q_2$ satisfy $\|v\alpha\|\le\epsilon$ with probability $1-o(1)$. By the prime collision estimate in §3 below, at least $c' M$ distinct integers $|v|\le M$ satisfy this, for some fixed $c'>0$. Thus for a bounded positive integer $k$ one has $\|k\alpha\|\ll1/M$. For details, sum the Fejér kernel of sufficiently large fixed order $K$ at $v\alpha$ over $|v|\le M$. Its value is at least $K/2$ near zero, and choosing $K>8/c'$ makes the contribution of the indicated $v$ alone exceed $4M$. The constant Fourier term gives $2M+1$, so some nonzero frequency of order below $K$ has a geometric sum of size $\gg M$. This proves the claim. On a subsequence write $\alpha=a/k+\theta/M\bmod1$ with $a,k$ fixed and $\theta$ convergent. A nonzero limit would leave just $o(M)$ qualifying integers in each class modulo $k$, by linear variation in $v/M$. Thus $\theta\to0$. Since all the primes $q$ exceed $k$, the original convergence forces $a/k$ integral. This proves (A).

In particular
$$
   \mathbb E_{q\in\mathcal P}|e(q\alpha)-1|^2
          \gg_c\min(1,M^2\|\alpha\|^2).
$$
For $M\|\alpha\|\le1/4$ this follows termwise, and on the
complement it follows by contradiction from (A).

## 1. Local shift invariance and a genuine periodic model

All intermediate estimates hold on a fixed slightly larger
interior interval. We can shrink by fixed fractions of $|I|$
as often as needed to accommodate shifts of $O(NMh_0)$.
Write $T=NM$, and $t_j=t+jh_0$. For each fixed $A>0$,
each $t$ in such an interval and any even $|v|\le AT$,
the localized version of (18) from §8 of the limiting proof
and its difference argument give
$$
       \mathbb E_{|j|\le AT,p}|f_p(t_{j+v})-f_p(t_j)|^2=o(1).
                                                               \tag{4}
$$
Indeed in the exponentially weighted version every $j$ in this
range has weight $\gg_A1/T$. The translations in the difference
argument have bounded density ratios, and a bounded number of
shifts suffices for this range. The narrow-bin proof implies
the average on $\mathcal P$ since any failure would persist on some
bin containing $M^{1-o(1)}$ primes. All $o(1)$ assertions are
uniform, as one could choose a failing sequence of roots and
shifts in that argument.

Since $|z|=1$, commuting the two differences in (4) gives
$$
    \mathbb E_{|j|\le AT,p}|f_v(t_{j+p})-f_v(t_j)|^2=o(1).
$$
Work cyclically on this interval of $j$, at cost $O_A(M/T)$.
By Parseval the spectral weights of $f_v$ sum to one and
their integral of the multiplier in (A) tends to zero. On
frequencies where that multiplier is at most a slowly vanishing
threshold, (A) gives $|e(d\alpha)-1|=o(1)$ uniformly for
$|d|\le AM$. The other frequencies have mass $o(1)$ by
Markov. Return from the cyclic interval and commute back to get
$$
  \sup_{|d|\le AM,\ v\ \mathrm{even},\ |v|\le AT}
       \mathbb E_{|j|\le AT}|f_d(t_{j+v})-f_d(t_j)|^2=o(1).
                                                               \tag{5}
$$
In particular on the even indices $|j|\le T$ the pairwise mean
square difference is $o(1)$, by enlarging $A$ and averaging
over differences. Denote the normalized direction of the mean
on these indices by $u_d(t)$. Then for every fixed $A$ and
$0\le d\le 20M$,
$$
        \mathbb E_{|j|\le AT,\ j\ \mathrm{even}}
                    |f_d(t_j)-u_d(t)|^2=o(1).                 \tag{6}
$$
The same estimate for odd $j$ uses $u_d(t+h_0)$. Consequently
$$
 u_d(t+2h_0)=u_d(t)+o(1),\qquad
 u_d(t+1)=u_d(t)^2+o(1),\qquad
 u_{d+1}(t)=u_d(t)u_1(t+dh_0)+o(1) .
$$
The first follows by translation of the sampling interval,
the second and third by applying the exact identities on
$f_d$ at the same even indices. The third applies up to
$d+1\le20M$.

For clarity, these three approximate identities can be made
**exact** with a uniform $o(1)$ change in each $u_d$. First
shadow the doubling identity on the whole interval, including
its endpoints, by a true orbit $U_d(t)$ within $o(1)$.
Take the exact final value and proceed backwards by choosing
the nearer square root at each step. Angular errors are bounded
by a geometric sum. The ratios
$$
         U_d(t+2h_0)/U_d(t),\qquad
         U_{d+1}(t)/(U_d(t)U_1(t+dh_0))
$$
are themselves doubling orbits uniformly $o(1)$ from one.
Their angular lifts therefore double exactly for as long as
the estimates apply. In particular throughout a slightly smaller
interior interval they are $O(2^{-c|I|})$ from one for a
fixed $c>0$. The first ratio is $U_d(t)^{Q^2-1}$. Round
$U_d(t)$ there to the nearest $(Q^2-1)$st root. The angular
error is $O(2^{-c|I|}/(Q^2-1))$. Doubling and both ratios
are now exact by spacing since $|I|\gg h_0$. The rounded orbit
for $d=1$ is $e(2^tK/(Q^2-1))$ for a single $K$, since two is
invertible modulo $Q^2-1$. The exact third identity and $u_0=1$
after rounding give the formula $F_d$ above. Thus (6) holds
with $F_d(t)$ in place of $u_d(t)$. For every odd $p$ we have
$$
        F_p(t+h_0)/F_p(t)=\Xi(t),\qquad
        \Xi(t+h_0)=\overline{\Xi(t)}.                          \tag{7}
$$
These identities use $Q\equiv-1\bmod Q+1$ and the exact
geometric sum for $F_p$.

## 2. Most classes modulo each step

Put $U_j=z(t_j)/Z^*(t_j)$. For $0\le d\le20M$ we have
$$
          \mathbb E_{|j|\le AT}|U_{j+d}-U_j|^2=o(1)            \tag{8}
$$
uniformly, by (6) on both parities. The same holds for negative
$d$ by translation. For every legal prime $q$ individually,
$$
     \mathbb E_{|j|\le AT}|M^q(t_j)-\rho F_q(t_j)|^2=o(1).
                                                               \tag{9}
$$
Indeed each summand in the remote mean is $f_q(t_{j+2rq})$
times the corresponding unit omission. Replace this factor by
$F_q(t_j)$ using (8) on a larger interval and period $2h_0$.
Then apply the uniform omitted mean.

For all but $o(q)$ residue classes modulo $q$, uniformly on
the whole segment $|j|\le AT$ in the class, the difference
in (9) is $o(1)$. To see this, the remote mean changes by at
most $2/N$ per $2q$ steps and the model is unchanged. A fixed
excursion costs a positive multiple of $N$ sites on a slightly
larger segment. Count these by (9) and decrease the tolerance
slowly. Use both parities. The constants and exceptional
fractions are uniform over the individual primes.

It follows that for all but $o(q)$ classes modulo $q$,
$$
      \min(|U_j-U_{j-q}|,\,|U_j-U_{j+q}|)=o(1)
                  \qquad (|j|\le AT) .                       \tag{10}
$$
To verify this uniformly it suffices to pass to any subsequence
on which $|1-\Xi(t)|$ has a limit. Here and in (10) we take $q\in\mathcal P$.
If the limit is zero, both
parity targets agree to $o(1)$. Apply (1) at the start $t_{j-q}$
on each good class, using the reference bound and (9). Either
$f_q(t_{j-q})$ or $f_q(t_j)$ is within $o(1)$ of $F_q(t_{j-q})$,
which proves (10).

If the limit is positive, we use (1) repeatedly.
At each index of a good class either $f_q(t_j)$ or $f_q(t_{j+q})$
is within $o(1)$ of $F_q(t_j)$. Once the first membership fails,
the next index in that class must also fail it, by the positive
separation of the two parity targets from (7). This continues
to the right boundary. Work first on $|j|\le (A+10)T$.
Any failure on the smaller segment costs $\gg N$ indices
where $|U_{j+q}-U_j|$ is bounded below. By (8) at most $o(q)$
classes have such failures. This gives (10) in both cases.

## 3. Filling every omitted class using two other primes

Fix a legal $p$ and **any** class modulo $p$ on $|j|\le AT$.
The next claim is uniform even for this potentially exceptional
class.
$$
       \mathbb E_{j\ \mathrm{in\ this\ class}}
                         |U_j-U_{j+p}|^2=o(1).                 \tag{11}
$$

First, on $B_j=[j-6M,j+6M]\cap\mathbb Z$ the pairwise mean
square oscillation is $o(1)$ for all but a vanishing fraction
of these $j$. Indeed average over the class and both points
in $B_j$. Each pair is counted $O(1)$ times since $p\ge M$,
and for each difference $|d|\le12M$ use (8) with slightly
larger $A$. The total is $o(TM)$ before normalizing by
$\asymp NM^2$.

Next sample two other primes $q,r$ independently and uniformly
from $\mathcal P$ excluding $p$. For all but a vanishing
fraction of $j$ in the class, for a proportion $1-o(1)$ of
the pairs, (10) applies at $j$ with prime $q$, and at both
$j\pm q$ with prime $r$. It also applies with $j+p$ in place
of $j$ throughout. Indeed for fixed $q,r$ the progression of
$j$ modulo $p$ is equidistributed modulo either other prime
with total variation error $O(M/N)$, also after any fixed
translation. Apply the union bound and Markov. We use (10)
on enlarged segments. No independence of the exceptional sets
is required.

Consequently for each remaining $j$ and most pairs there are
signs, chosen separately for each pair, with
$$
             |U_{j\pm q\pm r}-U_j|=o(1).
$$
Similarly one can start from $j+p$. In each case the resulting
points occupy $\gg M$ distinct positions in $B_j$. To see this,
if $n$ is the size of the pool, each of the four signed sums
of two uniform primes has squared probability sum $O(1/M)$.
By the [prime pair sieve](seven.md#1-prime-endpoints-with-even-current-entries),
the number of representations of a nonzero integer $k$ is
$$
    \ll M(\ln M)^{-2}
             \prod_{\ell\mid k,\ \ell>2}(1-2/\ell)^{-1}
            +M^{.06}.
$$
The sieve is the same for sums and differences, with forms
$x,k-x$ or $x,x-k$. The squared product sums to $O(M)$ over
$0<|k|\le4M$ by expansion since the local increment is
$O(1/\ell)$. The zero count is at most $n$, with
$n\asymp M/\ln M$. This proves the collision bound after
dividing by $n^4$. Even a sign choice depending on the pair
is dominated by the sum of the four distributions. Cauchy now
gives the required number of distinct points.

Thus a positive fraction of $B_j$ is within $o(1)$ of $U_j$,
and a positive fraction within $o(1)$ of $U_{j+p}$. The small
pairwise oscillation forces $|U_j-U_{j+p}|=o(1)$, proving (11).

Apply (11) to the actual $N$ remote indices for the chosen
step, which are a positive fraction of one such class on a
sufficiently large segment. As in (9) the uniform omitted mean
now proves (2) at the root itself. All bounds are uniform in
the root and prime.

Finally, for $p\in\mathcal P$ if $|1-\Xi(t)|\ge\delta$, repeat the propagation
argument of §2 on the single class modulo $p$ containing the
root. The uniform (2) applies on its whole enlarged segment.
Equation (11) rules out any chain of $\gg N$ failures.
This proves $f_p(t)=F_p(t)+o(1)$ there, also one step later.
The mean assertions in (3) follow from (7) and the reference
bounds.
