# Covariance of the intact odd difference and its reference

We compare the **entire odd difference** at a remote row with its
original finite reference, at frequency one. For typical strict
gaps, small discrepancies in a second trial with a smaller sieve
force both marginal first harmonics to be small. Consequently
either the intact score has a gain or there is large signed
covariance between the remote and reference units. The
corresponding omission covariance tends to zero.

This uses the same positions, gap and legal step prime in both
trials. The original score subtracts the reference on the same
start. Large covariance allows that score to agree with its
omission. The result does not prove irrationality.

## 1. Statement

Use [Disjoint](paired-disjoint.md) at one integer scale $X$, with
fixed strict gap $G$, uniform legal step prime $q$ in
$[m^3,2m^3]$, the consecutive scan of starts $t$ with central
taper as in [Raw Covariance](paired-intact-raw-covariance.md), and
independent uniform rows $N\le r<2N$. Put
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
 N=\lfloor X^{.8}\rfloor,\quad
 L=\left\lfloor\log_2\frac X{m e^{\sqrt B/4}}\right\rfloor,\\
 P_+=m/10,\qquad P_-=a m,\qquad 0<a<.1,\qquad
 \Pi_s=\prod_{\ell\le P_s}\ell,\quad h_s=2q\Pi_s .
 \end{gathered}
$$
Products use primes. The upper cutoff is the original trial. Use
the smaller sieve and its step only in an auxiliary trial. Write
$\Delta_b f(t)=f(t+b)-f(t)$, $e(x)=\exp(2\pi\mathrm i x)$ and set
$$
 \begin{aligned}
 V_s(y)&=\sum_{\substack{1<d<y,\ d\mid y\\(y/d,\Pi_s)=1}}\varphi(d),
 & Z_{s,k}(t)&=\sum_{n=1}^k2^{-n}\Delta_G V_s(t+n),
 & D_{s,k}&=\Delta_{h_s} Z_{s,k}.
 \end{aligned}
$$

For $i=0,1$ define
$$
 \begin{aligned}
 T_i&=D_{+,m}(t+i h_+), & A&=D_{+,L}(t+2rh_+),\\
 U_i^*&=T_i-D_{+,\infty}(t+i h_+), & U&=A-D_{+,\infty}(t+2rh_+),\\
 g_i&=\mathbb E_r\Re\big(e(U-U_i^*)-e(A-T_i)\big),\\
 H_{s,i}&=\mathbb E_r\|D_{s,\infty}(t+2rh_s)-D_{s,\infty}(t+i h_s)\|,
 & \eta&=\mathbb E_q\min_i\mathbb E_t H_{-,i}.
 \end{aligned}
$$
Here $\|\cdot\|$ is distance to the nearest integer.

Give a report $\mathcal R$ consisting of $q,r$, $t\bmod\Pi_-$,
$\lfloor t/X^{.2}\rfloor$ and all divisibilities by primes in
$(P_+,m^6]$ at the four remote columns of $A$ in slots
$L+1,\ldots,L+\lceil\sqrt B\rceil$. For angles $V,W$ put
$$
 K(V,W)=\mathbb E(e(V-W)\mid\mathcal R)-
       \mathbb E(e(V)\mid\mathcal R)\overline{\mathbb E(e(W)\mid\mathcal R)} .
$$
For a fixed integer $d\ge2$ let
$$
 \lambda=\frac{B^2}2\sum_{\substack{a m<z\le m/10\\z\nmid G}}\frac1z,
 \qquad b_d=d^{-1}+(1-d^{-1})e^{-\lambda}
                   +16\pi\frac{\lfloor d^2/4\rfloor}{d}\eta ,
$$
where $z$ runs through primes. Write $\rho=\exp(-1/(8\ln2))$.

**Theorem.** For each fixed $a,d$, uniformly in the legal strict
gap and both original references,
$$
 \boxed{\begin{aligned}
  \max_{V=A,T_i}\mathbb E|\mathbb E(e(V)\mid\mathcal R)|^2
            &\le b_d+o(1),\\
  \mathbb E\Re K(A,T_i)
            &\ge\rho-b_d-\min(\mathbb E g_i,2\pi\mathbb E H_{+,i})-o(1),\\
  \mathbb E|K(A,T_i)|
            &\ge1-b_d-2\pi\mathbb E H_{+,i}-o(1),\\
  \mathbb E|K(U,U_i^*)|&=O(1/B).
 \end{aligned}}                                                 \tag{1}
$$
The first bound holds even at any prescribed row $r=r(q)$. The
signed bound and marginal bounds also hold after dropping any
fields of the report by the same proof or conditional Jensen.

For all but a vanishing proportion of pairs in a family satisfying
the sumset assertion of
[Fixed Linear §1](paired-intact-fixed-linear.md),
$$
              \lambda=\big(\tfrac12\ln(.1/a)+o(1)\big)B.
$$
Indeed no prime $z$ in this range divides the gaps of a fixed
positive proportion of pairs, as their bounded signed sums would
contain a positive integer $m^{o(1)}$. Apply Markov after summing
these uniform proportions with weights $1/z$, using partial
summation of the prime number theorem.

For example take $a=.05$, $d=4$ on these pairs. If $\eta\le .004$,
then $b_d<.452$ for large $m$. Each original reference then has
either ordinary tapered gain above $.05$ or mean signed covariance
above $.33$. If $\eta$ and both upper discrepancies vanish in
mean, the signed and absolute covariances tend to $\rho$ and one
respectively, by taking $d$ arbitrarily large after the scale
limit.

## 2. The transition between sieve cutoffs

Introduce
$$
 F_s(y)=\prod_{\ell\le P_s,\,\ell\mid y}(1-1/\ell),\qquad
 C(t)=2\Pi_+\sum_{n\ge1}2^{-n}\Delta_G(F_+-F_-)(t+n).
$$
By [Disjoint (2)](paired-disjoint.md),
$$
          D_{+,\infty}(t)=\Delta_{h_+}Z_{-,\infty}(t)+q C(t).  \tag{2}
$$
Indeed $h_+$ preserves both prime supports and both coprimality
indicators. This prime transition respects the step **inside** the
upper difference.

Let $\mathcal C$ give $q$, $t\bmod\Pi_-$ and
$\lfloor t/X^{.2}\rfloor$. For any fixed nonzero integer $k$ and
distinct integers $j,j'$ the main unconditional estimate is
$$
 \left|\mathbb E\left[
          e\big(k q(C(t+2jh_-)-C(t+2j'h_-))\big)
                       \mid\mathcal C\right]\right|
      \le e^{-\lambda}+o_{L^1}(1).                 \tag{3}
$$
The error is for fixed $a$, with no need to make $a$ small. Here
the positive part of the excess has mean $o(1)$.

### Selecting a prime

In (3) truncate the series at $m$, with negligible error. For each
coarse start cell the truncated phase depends only on the prime
$q$ and $t\bmod\Pi_+$. Use the independent uniform prime residues
of $t$ at total variation cost $o(1)$, since
$\Pi_+=X^{.1/\ln2+o(1)}$ and each full cell has length
$X^{.2}+O(1)$. Partial end cells and the replacement of the taper
by uniform measure on its central plateau cost $o(1)$ in total
variation. We use this replacement throughout.

Fix a new prime $z\in(am,.1m]$ with $z\nmid G$. Given the class of
$q\bmod z$, the labels divisible by $z$ among
$$
         y=t+2i h_-+\epsilon G+n,\qquad
         i=j,j',\qquad\epsilon=0,1,\qquad 1\le n\le m           \tag{4}
$$
are selected by giving $t\bmod z$. We will force one target label
on a chosen side and coordinate at the index
$$
    n\in J_z=\log_2(2\Pi_+/z)+[-B^2,0],
$$
with integer $n$ of the parity making the target argument odd,
given $t$ modulo two. Use $J_z$ for this restricted set. These
$|J_z|=B^2/2+O(1)$ choices specify distinct residues. We call this
set of residues a trigger for $z$.

Here is the choice of side and coordinate, made before $n$. Across
all possible choices of $t\bmod z$, differences of indices within
a list of divisible labels lie in a fixed set of $O_a(1)$ integers
because for each pair of coordinates and sides the residue
difference is prescribed modulo $z$. On a single side the indices
are distinct since $z\nmid2(j-j')h_-$. Among old primes
$$
                         e^{B^{.95}}<w<m^{.1}
$$
discard divisors of nonzero differences and their nonzero pairwise
differences, at cost $o(1)$ reciprocal mass. These primes divide
$h_-$. Any collision of the labels divisible by $z$ modulo $w$ is
now across sides, with $w\mid G+e$ for at most one of the possible
differences $e=n_1-n_0$.

As these old primes have diverging reciprocal mass by Mertens, one
class indexed by $e$ or by absence of collisions has diverging
mass, uniformly for fixed $a$. Use a deterministic maximal class.
With no collisions take any target. For $e\ne0$ choose the earlier
side, so any companion affected by a prime hit at the target is
later by $|e|$. For $e=0$ the congruence
$$
                2(i_1-i_0)h_-\equiv-G\bmod z
$$
forces a nonzero coordinate difference. Take the extreme
coordinate on side zero for which no companion exists. Thus all
choices in the trigger depend only on $z,q\bmod z$, the parity and
the fixed problem data.

The triggers are independent over $z$ given $q$ and this parity.
By shortening at the end by at most two entries take a common
cardinality at each $z$ independent of $q$ and parity, so their
probabilities $|J_z|/z$ are fixed. Their sum is $\lambda+o(1)$ by
the prime counting bound, and their squared sum is
$O_a(B^4/m)=o(1)$. Hence no trigger occurs with probability
$e^{-\lambda}+o(1)$, also given $\mathcal C$. Charge this event
trivially.

## 3. Changing the triggered residue

Condition on the first triggered prime $z$ in increasing order.
The law of $q$ is unchanged. Given $q$ and parity, other new
residues are independent, with earlier triggers forbidden, while
the odd old prime residues stay independent and uniform. The
residue at $z$ is parametrized by uniform $n\in J_z$.

With this first trigger fixed, average the modulus of the
conditional mean in (3) over $\mathcal C$. By conditioning also on
the other new residues, then applying Cauchy, its square is
bounded by the mean character obtained from two independent
$n,n'\in J_z$, subtracting their phases. Only the slots divisible
by $z$ in one of the two configurations matter. With probability
$1-o(1)$ none of these $O_a(1)$ selected labels has any other new
prime factor in its corresponding configuration. Indeed each other
new prime $z'$ hits with probability at most $2/z'$, and their
reciprocal sum is $O_a(1/B)$. We may ignore all such factors in
this phase difference and pay $o(1)$ uniformly in $z$.

The resulting character is $e(q\alpha)$ with
$$
          \alpha=k\frac{2\Pi_+}z
                   \sum_{v}\pm2^{-n_v}F_-(y_v).
                                                                  \tag{5}
$$
Here $v$ runs over the two lists of $z$-selected labels in (4),
with the signs from (3) and the subtraction. The factor $-1/z$
arises from changing one prime in the Euler product. For $q$ in a
fixed nonzero class modulo $z$, the function $\alpha$ of the old
residues and $n,n'$ is independent of $q$ since the lists are
unchanged and $h_-$ vanishes modulo every old prime.

Retain the maximal class of old primes $w$ from §2. We may require
its primes to admit no collision between the two lists and still
have diverging reciprocal mass except with probability $o(1)$ over
$n,n'$. In fact for a given $w$ every selected index in the first
list has the form $n+c$ with $c$ from the bounded set of §2, and
likewise $n'+c'$ for the second list. Hence the probability of any
such collision is $O_a(1/B^2)$ by $w>B^3$. Their expected total
reciprocal cost is $O_a((\ln B)/B^2)=o(1)$. This also disposes of
$n=n'$.

Consider the smooth factors of the first-list target and its
possible same-list companion. Write
$$
                 J=F_-(y)-2^{-|e|}F_-(y')
$$
if the companion contributes with opposite sign, and take a sum or
the lone target factor otherwise. Uniformly over the retained
patterns, outside an event of probability $o(1)$ over old
residues,
$$
                         |J|\ge m^{-.2}.                        \tag{6}
$$
It suffices to consider the difference and $1\le |e|\le B$ by the
Mertens lower bound $F_-\gg 1/B$.

To prove (6), take any subsequence with convergent local collision
pattern at each fixed odd prime (by diagonal extraction), fixed
parities and fixed $|e|$ or $|e|\to\infty$. The two smooth factors
converge jointly in law to positive products, since on either
label the expected log loss from primes above $V$ is uniformly
$O(\sum_{v>V}v^{-2})$. At an odd prime $v$ with no collision the
factors are updated on disjoint events of probabilities $1/v$
each, independently between primes.

If the noncollision primes have finite reciprocal sum, only
finitely many such updates occur almost surely. The odd factors
cannot then give a nontrivial power of two in their ratio, by the
largest prime occurring on exactly one side. The factor at two
cannot produce $2^{-|e|}$ either, since the target argument is
odd.

If the noncollision primes have infinite reciprocal sum, the ratio
has no atom. Indeed fix the other primes and erase the least
target hit among noncollision primes in $[V,W]$ by setting it to a
miss on both labels. At any output, the possible incoming ratios
differ by distinct factors $1-1/v$, so the mass leading to any one
prescribed value is $\le 2/V$ relative to the output mass for $V$
large. The probability of no hit tends to zero as $W\to\infty$,
after which let $V$ grow. Thus the limiting difference is almost
surely nonzero, including the case $|e|\to\infty$. This proves
(6).

## 4. A short large sieve in each class

Outside another event of probability $o(1)$ the target has a hit
among the retained $w$, by independence and their diverging
reciprocal mass. Erase the least such hit, replacing the residue
uniformly by one missing all labels in both lists. At a fixed
output the possible incoming values of (5) are
$$
              \alpha_*+\frac{C_*}w,\qquad
         |C_*|=|k|(2\Pi_+/z)2^{-n}|J_*|,
$$
where $J_*$ denotes the output version of $J$. By construction
these data are fixed across candidate erased primes. The input $J$
was $(1-1/w)J_*$, so by (6) and the choice of $n$,
$$
               m^{-.2}\ll |C_*|\ll_k 2^{B^2}.
$$

The incoming masses $a_w$ relative to uniform output mass satisfy
$a_w\le 2/w$ since a specified erased prime has only one possible
original hit residue. Thus
$$
       \sum_w a_w\ll \ln B,\qquad
       \sum_w a_w^2\ll e^{-B^{.95}}\ln B .
$$
Discard primes $w$ in any nearly resonant pair, meaning distinct
$w,w'$ with
$$
              \|z C_*(1/w-1/w')\|\le 1/m.
$$
Indeed such a pair gives an integer $v$ with
$$
       \left|z C_*-\frac{vww'}{w'-w}\right|\le m^{-.8}.
$$
These rationals have denominators at most $m^{.1}$, so all are
equal. Their common value is nonzero by $|z C_*|\gg_a m^{.8}$. In
lowest terms its numerator is divisible by both $w$ and $w'$,
since neither divides their difference. This numerator has log
magnitude $O_k(B^2)$ by the upper bound for $|C_*|$. Thus only
$O_k(B^2)$ primes have to be discarded, with total incoming mass
$\ll_k B^2 e^{-B^{.95}}=o(1)$.

By expanding a square and geometric summation, in the class
$q\equiv q_0\bmod z$ of interest,
$$
 \sum_{\substack{m^3\le Q\le 2m^3\\Q\equiv q_0\bmod z}}
     \left|\sum_w a_w e\big(Q(\alpha_*+C_*/w)\big)\right|^2
 \ll_{a,k} m^2 e^{-B^{.95}}\ln B +m(\ln B)^2 .
$$
There are $O_a(m^2)$ integers in this sum. By Cauchy the
corresponding absolute sum over the legal primes in this class is
$o_a(m^2/B)$, uniformly. Every construction used to obtain this
bound, including the conditional probabilities after the two
independent $n,n'$, was fixed within the class. Average the bound
over outputs, $n,n'$ and parity, then sum over $q_0$ and divide by
the $\gg m^3/B$ legal primes. This shows that the conditional
character mean after the Cauchy step of §3 tends to zero uniformly
over the first trigger. All discarded exceptional probabilities
were already uniform in the class, hence incur no additional
prime-density loss. Averaging over triggers proves (3).

## 5. The terminal report

Fix $r=r(q)$. First $e(U)$ is determined by $\mathcal R$ up to
$o(1)$ in mean over starts, uniformly at fixed row. Indeed by
Disjoint (2), freeze sizes at the coarse cell, discard the bounded
coprimality term, and ignore primes above $m^6$ as in Raw
Covariance. In the recorded slots one may replace $F_+$ by the
known $F_-$, since any hit of a prime in $(a m,P_+]$ costs total
probability $O_a(\sqrt B/B)=o(1)$. Later terms cost $o(1)$ in mean
absolute value. To see this, (4) of Disjoint gives
$\mathbb E_t V_+(t+b)\ll X/(m B)$ by summing $(1/p+O(1/X))/p$ over
primes $p>P_+$ up to $4X$ for all these inputs through slot $3m$.
Thus the tail through $3m$ costs
$\ll e^{\sqrt B/4}2^{-\sqrt B}/B=o(1)$, with the rest negligible.
The same applies to all fixed translates used in §6 below.

Give all the reports simultaneously at starts $t+2j h_-$ for
$j=0,\ldots,d-1$, writing $\mathcal R^+$ for the joint report.
These translates preserve $t\bmod\Pi_-$ and change the coarse cell
on only $o(1)$ of the starts. At fixed $q$, row and coarse cell,
conditional on $t\bmod\Pi_+$ the law of the extra reports is
within $o(1)$ total variation of a law independent of this
residue, uniformly for all full cells. In fact there are
$O_d(\sqrt B)$ labels. For each prime above $P_+$ through $m^6$
test $t$ in the corresponding set of residues. These sets are
fixed by the shifts, without using any information at primes
through $P_+$. On the progression of $t$ in this cell at the given
residue mod $\Pi_+$ use inclusion-exclusion in distinct primes
through degree $\lceil B^3\rceil$ for arbitrary bounded tests, as
in Raw Covariance §3. The total expected number of hitting primes
in the independent residue model is $O_d(\sqrt B)$ by Mertens. The
factorial remainder tends to zero, and the $\exp(O_d(B^4))$
retained terms and majorant terms have negligible CRT rounding
since the progression length is $X^{.2-.1/\ln2+o(1)}$.

By this comparison, (3) holds also given $\mathcal R^+$. Indeed
the positive part of the conditional excess averaged over the
report changes by $o(1)$ under total variation, by writing it as
$$
 \sup_{|f|\le1}\mathbb E\left(\Re(f(\mathcal R^+)Z)
                                      -e^{-\lambda}|f(\mathcal R^+)|\right)
$$
for the character $Z$ in (3). In the independent model the extra
data give no information about the truncated phase.

## 6. Projection onto the two intact readings

Put $R=h_+/h_-=\Pi_+/\Pi_-$. This is odd, with $R=o(N)$ and
$Nh_+=o(X)$. For any integer $|u|\le R+1$,
$$
 \mathbb E_t\|\Delta_{2u h_-}D_{-,\infty}(t)\|
                         \le 2\min_i \mathbb E_t H_{-,i}+o(1).
$$
Indeed compare two lower remote rows distance $u$ apart to the
same minimizing lower reference. Average over the overlap of the
row ranges and translate the start. This costs $O(R/N)$ for
overlap and $o(1)$ for translation. Since
$$
 \begin{aligned}
   \Delta_{2h_-}\Delta_{h_+}Z_{-,\infty}(t)
      &=D_{-,\infty}(t+R h_-)-D_{-,\infty}(t+h_-)\\
      &\quad +D_{-,\infty}(t+(R+1)h_-)-D_{-,\infty}(t),
 \end{aligned}
$$
the left side has mean norm at most $4\eta+o(1)$ after averaging
over $q$. This still holds after any prescribed translations of
size $O(Nh_+)$ depending on $q$, since the taper is within $o(1)$
total variation of uniform on its plateau.

At $t_j=t+2j h_-$ use $z_j=e(q C(t_j))$ when testing $T_i$. When
testing $A$ multiply $z_j$ also by the omission unit
$e(U(t_j,r))$. By (3) and §5, for each $j\ne j'$,
$$
       |\mathbb E(z_j\overline{z_{j'}}\mid\mathcal R^+)|
                         \le e^{-\lambda}+o_{L^1}(1).
$$
For any unit variable $W$, the squared norm of the vector of
conditional means of $Wz_j$ is bounded by the largest eigenvalue
of this conditional Gram matrix by Cauchy. Its mean is thus at
most $1+(d-1)e^{-\lambda}+o(1)$ by the maximum absolute row sum.

Take $j_0=\lfloor d/2\rfloor$ and
$$
           W=e(\Delta_{h_+}Z_{-,\infty}(t_{j_0}+b))
$$
with $b=i h_+$ or $2r h_+$ respectively. By (2) and telescoping
the preceding discrepancy bound, the unit of the translated
reading differs from $Wz_j$ in mean chord by at most
$8\pi|j-j_0|\eta+o(1)$. Here $C(t_j+b)=C(t_j)$, and the finite
reference error is $O(1/B)$ by Disjoint (5). Returning to the
translated readings costs at most twice this bound for each
squared conditional modulus. Drop extra conditioning for each
translated reading by Jensen, then translate back, at $o(1)$ total
variation cost. The conditional squared moduli in expectation are
stable under this error by the variational formula in Raw
Covariance §4. Average over $j$, using
$\sum_{j<d}|j-j_0|=\lfloor d^2/4\rfloor$. This proves the first
line of (1).

Finally restore the original uniform row law. The product of the
two marginal means costs at most $b_d+o(1)$ in mean modulus by
Cauchy. By [Poisson](paired-poisson.md),
$$
   \mathbb E\Re e(A-T_i)=\rho-\mathbb E g_i+o(1),
                  \qquad |g_i|\le2\pi H_{+,i}.
$$
Also $e(A-T_i)$ differs from the reported approximation to $e(U)$
in mean chord by at most $2\pi\mathbb E H_{+,i}+o(1)$ since
$U_i^*=O(1/B)$ uniformly. This gives both lower bounds in (1). The
same reference error immediately gives the last line.
