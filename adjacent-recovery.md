# A strict drop and recovery of the level on two adjacent positions

On **two positions with signs $+1,-1$** we can make the middle
level drop by order $(\ln X)^{1/4}$ and restore the level to
exactly where two doublings would have put it. The two increments
have opposite signs. Their weighted sum is exponentially smaller
than either increment on this scale and vanishes modulo many
more bits than needed for the recovery.

Here the weighted sum is nonzero. The signed normalized errors at
the ends agree to relative error tending to zero. The separate
[exact integer cancellation](exact-returns.md) gives identical
errors but does not guarantee the strict drop.

## 1. Result

Write $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$.
Use centers $n,n-1$ and the conventions
$$
 \Delta f_j=f_{n+j}-f_{n-1+j},\qquad
 M_j=1+v_2(\Delta P_j),\qquad e_j=\Delta s_j/2^{M_j}.
$$
At every sufficiently large scale $X$ put
$$
 L=\ln X,\quad G=\lfloor L^{1/4}\rfloor,\quad
 x_0=e^{-G/2},\quad y=e^{-G}.
$$
For either $\sigma=\pm1$, there exist common integers
$m\asymp G$ and $d=G/2+O((\ln L)^2)$ such that at each of
$\gg X/\ln X$ common depths $K\asymp X$ we have $X^{1-o(1)}$
disjoint pairs $n,n-1$ with $n\asymp X$ and
$$
 \begin{gathered}
  \Delta a_{-1-K}\text{ odd},\qquad
      (M_{-1},M_0,M_1)=(m+d,m,m+d+2),\\
  H=2\Delta a_0+\Delta a_1=a_n+a_{n+1}-2a_{n-1},\qquad
                        v_2(H)=m+G-1,\\
  b=a_{n+1}\asymp X,\qquad
  H/b=\sigma e^{-2G}+O(e^{-3G}),\qquad
  \Delta a_0/b=-x_0+O(y),\quad \Delta a_1/b=2x_0+O(y),\\
  \Delta s_0/b=x_0+O(e^{-3G}),\qquad
  \Delta s_1/b=y+O(e^{-3G}),\qquad
  \frac{e_1}{e_{-1}}=1-\sigma e^{-G}+O(e^{-2G}).
 \end{gathered}                                                   \tag{1}
$$
The positions $n-1-K,n-2-K$ stay legal at the three depths
$K,K+1,K+2$ and give actual midpoints with odd current pairing.
We can approach equality of the two positive normalized errors
from either side. Indeed
$$
 \Delta P_1=4\Delta P_{-1}+H,\qquad
 \Delta s_1=4\Delta s_{-1}-H .                                  \tag{2}
$$
Thus $H$ vanishes modulo $2^{M_1}$ with $G-d-3$ bits to spare.
Both endpoint errors still have order $X\exp(-\Theta(G))$.
Neither exact integer cancellation nor irrationality follows.

## 2. Three neighboring real targets

Put $f(i)=\varphi(i)/i$ and
$$
           R=1-2x_0+y,\quad S_0=1+2y,\quad
           A=(1+R-\sigma e^{-2G})/2 .
$$
Use the [simultaneous ratio construction](both-sides.md#3-initial-data-and-uniformity)
through its Section 4 with odd centers, the above $G$ and
targets $x_0,y$. Write $k$ for a sufficiently large fixed
tuple size, $h_i,d_i$ for the offsets and multipliers, and
$$
 p_i=(t+h_i)/d_i,\quad g_e=h_j-h_i,\quad
 n_e=(t+h_i)/g_e,\quad b_e=f(d_j/g_e)\qquad(e=(i,j),\ i<j).
$$
There are $U\le g_e\le3kU$, with offsets, multipliers and
core modulus $Q_0$ of log size $O_k(G)$. All $g_e$ divide
$Q_0$, and $Q_0/d_i$ and $Q_0/g_e$ have the full prime
support of $Q_0$. Lift to units at the multiplier primes
as in [the fixed construction](extra-bits.md#6-preserving-prime-candidates-and-adjusting-the-forward-sums).
All $b_e$ are bounded below by a fixed positive constant.
For $t\ge X$ at any pair of prime hits, $n=n_e$ has
$$
 \begin{aligned}
  a_n/a_{n+1}&=R+O(e^{-3G}),&
  f(n+1)&=b_e(1-1/p_j),\\
  v_2(a_n)=v_2(a_{n+1})&=m_e-1,&
  v_2(a_n+a_{n+1})&=m_e+G-1,\qquad G\le m_e\le C_kG .           \tag{3}
 \end{aligned}
$$
These are the multiplicativity identities
[at the end of the ratio adjustment](both-sides.md#4-tuning-the-ratios-and-preserving-the-gain).
Through that point only the growth $G\gg(\ln L)^2$ and the
upper bound $G\ll\sqrt L$ are needed. In particular the reserve
of exceptional conductor primes still costs $o(1)$ in the
offset sampling. We replace the subsequent prime selection.

We also require
$$
 f(n_e-1)=A b_e+O(e^{-3G}),\qquad
 \frac{2s_{n_e+1}}{n_e+1}=S_0 b_e+O(e^{-3G}).                  \tag{4}
$$
A forward argument is $n_e+1+l$ for $1\le l\le J=\lceil8G\rceil$.
We first leave room to decrease the products at $n_e-1$ and
the first forward term. Choose $\delta>0$ so small that
$20\delta<\ln(.61/.56)/(2\binom k2)$ and $\delta<.001$.
Choose the tolerance $\tau$ in the ratio construction
sufficiently small in terms of $\delta,k$. A single reference
point $R^*=S^*=1$ suffices since the targets converge.

Use the [fixed forward assignment](extra-bits.md#6-preserving-prime-candidates-and-adjusting-the-forward-sums)
also at the first backward argument. Both offsets $2h_i-h_j$
and $2h_j-h_i$ are absent from every other edge's whole
list by the same reserved-prime proof. In the individual
factor step take the private primes larger than the differences
with both offsets. The lower bound $c_*$ for available Euler
products and the choice of small $\beta$ in
[the balancing step](extra-bits.md#4-equalizing-the-factors-at-the-individual-indices)
then leave room to decrease both products.

With the fixed values $b_e^0$ of $b_e$, make the product at
$n_e-1$ and **half** the product at $n_e+2$ each between
$(1+3\delta)b_e^0$ and $(1+4\delta)b_e^0$. Make the sum of later
weighted products less than $\delta b_e^0$ by suppressing a
fixed finite list and bounding the geometric remainder. Use
fresh primes as in the fixed assignment. Avoid both first
arguments at all further unassigned primes through the fixed
cutoff. Preserve these local data when growing the gaps.
Above that cutoff the reciprocal cost of new multiplier primes
in [the ratio construction](both-sides.md#4-tuning-the-ratios-and-preserving-the-gain)
is $O_k(\tau)+o(1)$, which we make smaller than $\delta/10$.
This also bounds the relative change of $b_e$.

Put $M=\max_e m_e+G+10$. To separate the backward arguments,
at one of the new pair primes $q$ of size $2^{D_0 G}$ per edge
take the other vertex residues distinct in
$(q/4,q/4+q/G^2)$, inside the permitted interval.
Then the offset of any different edge at an integer shift of
magnitude $O_k(G)$ is nonzero modulo $q$, except possibly
at a shared vertex. With neither vertex shared it stays
within $O_k(q/G)$ of $q/4$. With one shared it is a nonzero
small integer multiple of a nonzero residue unless it is the
shared vertex. This separates all nonvertex offsets used
below over the integers, even for shifts through $M$.
These primes are in the prescribed offset modulus, so the
subsequent random-gap argument is unaffected.

## 3. Leaving one earlier argument at an intermediate valuation

Write $N_{e,l}=n_e-l$. For each $e$ we choose one even
$j_e\in[2,G/8]$ so that the contribution of primes of $Q_0$
to $v_2(\varphi(N_{e,j_e}))$ is $O_k(\ln G)$.
Indeed $N_{e,j_e}$ is odd. Each odd $p\mid Q_0$ divides
$N_{e,l}$ for at most $O(G/p+1)$ even $l$ in this range,
with divisibility fixed by the core class. Sum the potential
cost $\log_2 p$ per hit, using
$\sum_{p\le G}(\ln p)/p=O(\ln G)$ and $\ln Q_0=O_k(G)$.
This costs $O_k(G\ln G)$ over the list, proving the assertion.
Write $N_e=N_{e,j_e}$. Later we will give all preceding
arguments except $N_e$ much higher valuations.

First complete the real adjustments. Use the conductor list
$\mathcal D$ and possible exceptional conductor $d_*$ of
[the progression estimate](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid).
Extend $Q_0$ to contain all primes through $Z_1=L^{.56}$.
Write $J_0$ for the fixed list parameter of the relative sieve.
If $d_*$ exists, choose between two cases.

* If the product of its distinct prime factors above $Z_1$
  outside $Q_0$ exceeds $L^{J_0}$, reserve a minimal initial
  segment crossing that bound. It has $O_{J_0}(1)$ primes.
  Omit this segment from every new prime choice. No prime
  in the segment will divide the final modulus.
* Otherwise include $d_*$ in the modulus. There are just
  $O_{J_0}(1)$ further odd primes to add, with product
  $\le L^{J_0}$. The odd part of a primitive real conductor
  is squarefree. Ensure $d_*\mid Q/d_i$ for all $i$ in the
  final modulus $Q$ by keeping one lift at each multiplier
  prime and at least three extra powers at two.

At unassigned primes through $Z_1$ avoid every vertex,
$n_e-1,n_e+2$ and $N_e$. There are only $O_k(1)$ classes to
avoid and these primes are beyond a sufficiently large fixed
cutoff. At larger unassigned conductor primes being included
also avoid all forward and backward arguments. For the sign
choice on an included conductor use a prime $p_*$ from the
[original reserve](both-sides.md#3-initial-data-and-uniformity)
remaining after the core construction. It exceeds $\ln L$ and
divides no gap or multiplier. Choose this residue last among
conductor primes to make all candidate signs $-1$, as in
[the character argument](bounded-return.md#4-prescribing-the-tails-after-the-return).
The vertex roots are distinct there and the additional exclusions
number $o(p_*)$, even when $p_*>Z_1$ and they number $O_k(G)$.

Compute the products and truncated forward sums
$\sum_{l=1}^J 2^{-l} f(n_e+1+l)$ using just the prescribed primes.
By Section 2 the products at $n_e-1$ and the forward sums
are between $1+2\delta$ and $1+6\delta$ times their respective
targets in (4). The first forward term already exceeds its
sum target. Decrease just the products at $n_e-1,n_e+2$
to reach the two targets with errors $O(e^{-3G})$.

For clarity, use the [fine adjustment](bounded-return.md#fine-adjustment)
with $2\binom k2$ disjoint cyclic lists of primes above $Z_1$.
At each target omit assigned primes and prime divisors of its
nonzero offset differences with any vertex or other argument
through the indicated cutoffs. There are $O_k(G)$ differences
of log size $O_k(G)$, so this excludes $O_k(G^2)=O_k(L^{.5})$
primes, plus at most $O_k(G+1)$ from the core and conductor
choices above $Z_1$. At $G=\lfloor L^{1/4}\rfloor$ the
deletion count is $o(Z_1^{.95}/\ln Z_1)$. The portion through
$L^{.61}$ retains reciprocal mass
$\ln(.61/.56)/(2\binom k2)+o(1)$, enough for the logarithmic
targets, each below $10\delta$. After the first overshoot the
prime choice in $[w+w^{.95},w+2w^{.95}]$ for reciprocal
remainder $w$ still has $\gg_k w^{.95}/\ln w$ candidates
since $w\gg L^{.56}$. The iteration therefore reaches the
required accuracy at log cost $O_k(L^{.61}+G)$, with primes
below $\exp(4G)$. Their prescribed roots affect only the
intended arguments. Call the resulting modulus $Q_1$.
We have $\ln Q_1=O_k(L^{.61})$ with the split above.

## 4. Fixing the backward block

All backward prime choices in this section are fresh, avoid
all conductors in $\mathcal D$, and are in a dyadic interval
above $\exp(C G)$ for a sufficiently large constant $C=C(k)$.
They exceed all nonzero differences between the offsets being
used, and do not change the real estimates beyond $O(e^{-3G})$.
The [large prime progression estimate](gain-scale.md#4-the-large-prime-factors-and-maynards-theorem)
supplies exponentially many choices in any specified odd class
modulo $2^a$ with $a\le M+2$, taking $C$ sufficiently large.
The conductor list costs only $L^{O_k(1)}$ primes.

For each $e$ and $1\le l\le M$ except $l=j_e$ force
a prime $1\bmod 2^{M+1}$ to divide $N_{e,l}$.
At $N_e$ force instead a prime $q_e$ with
$$
             v_2(q_e-1)=m_e+\lfloor G/2\rfloor-j_e .
$$
Use one further prime $q'_e\equiv3\bmod4$ dividing $N_e$
to control its cofactor. Put $B=\ln L$ and
$b_0=\lceil C_0 B\rceil$ for sufficiently large fixed $C_0$.
Let $Q$ be the final modulus, adjoining these primes once
each. With $t=t_0+Qz$ in the final class write
$$
 N_e=a z+c_e,\quad a=Q/g_e,\qquad g=(a,c_e).
$$
We can ensure that the least nonnegative residue of $N_e/g$
modulo $2^{b_0}$ is at least $2^{b_0-1}$. Indeed $N_e$ is odd
and fixed modulo $2^{b_0}$ by the core, taking sufficiently
many powers of two in the balancing congruence. The odd $g$
is the product of $(Q_1/g_e,N_e)$, $q_e$ and $q'_e$, since
the other new primes miss $N_e$. The first gcd is fixed by the
class modulo $Q_1$, and $q'_e$ can be chosen in any class
$3\bmod4$ modulo $2^{b_0}$. As that class varies, $N_e/g$
runs over all odd classes in one class modulo four.
This proves the claim and adds just one to the totient valuation.

The extra log cost is $O_k(G^2)$, so $\ln Q=O_k(L^{.61})$.
For any $d'\in\mathcal D$ and slope $\alpha_i=Q/d_i$,
$d'/(d',\alpha_i)\le L^{J_0}$ would imply
$d'\le QL^{J_0}<\exp(L^{2/3})$. This forces the unique
exceptional conductor. The reserved case excludes this by
its omitted product, and the included case has the required
signs. All forms are units on the primes of $Q$.

## 5. Prime hits and the unassigned factors

Use $x=\lceil 3kUX/Q\rceil$, $x\le z<1.05x$. We have
$x=X^{1-o(1)}$ and $X\le n_e\le8kX$. Set $T=c\sqrt L$
for sufficiently small fixed $c>0$ and $Y=\exp(8T)$.
For $p\le Y$ outside $Q$ exclude all vertex roots and
the roots at $n_e-1$ and all forward arguments.
The number $j_p$ of distinct additional roots is $O_k(G)$.
By [the relative sieve through Section 4](avoidance-transfer.md#1-setting-and-conclusion)
with $r=2$ there are $\gg\mathcal N$ parameters giving at least two prime
hits and all exclusions, with
$$
 \mathcal N=\mu (Q/\varphi(Q))^k x/L^k,\qquad
 \mu=\prod_{p\le Y,\ p\nmid Q}\left(1-\frac{j_p}{p-k}\right)
                         =X^{-o(1)} .
$$
We spell out applicability because the slopes are now variable.
The forms are $\alpha_i z+(t_0+h_i)/d_i$ with $0<t_0\le Q$.
The slopes have common prime support equal to that of $Q$,
are $X^{o(1)}$, and the positive intercepts are
$\le\alpha_i X^{.01}$. All nonzero gaps divide $Q$ so the
roots outside $Q$ are distinct. The progression and twist
bounds in Section 2 of the sieve hold by the conductor check
above, with $d_*\mid\alpha_i$ for every $i$ in the sign case.
The singular series is $\asymp (Q/\varphi(Q))^k$. The band
estimates and the character expansion in Sections 3–4 use
only these bounds, the unit classes and the disjoint prime
supports of the slope, sieve divisors and model primes.
Here $Q$ contains all primes through $T\ln L$ and
$j_p=O_k(T)$. We use the lower bound before Section 5 of
that proof, so no bounded valuation of the slopes at two
is required. Restoring primes above $Y$ costs $O(L/Y)$
per product. The tail replacements cost $O(2^{-J}+1/X)$.
This proves (4) on the retained sample.

For each $N_e$ the contribution to $v_2(\varphi(N_e))$
from primes outside $Q$ is $O_k(B^2)$ except on
$o(\mathcal N)$ parameters. We verify in particular the case
of large prime factors when the slope has a large power of two.
The [upper progression estimate](bounded-return.md#6-controlling-the-other-factors-in-the-predecessors)
gives, on any class of step $d'\le X^{.6}$, a count at most
$$
 \ll_k x\mu C(d')/d',\quad
 C(d')=\prod_{\substack{p\mid d',\ p\le Y\\p\nmid Q}}
                (1-(k+j_p)/p)^{-1},\qquad
 \sum_{w\le X} C(w)/w\ll_k L .
$$
It uses only the band polynomials for the exclusions.
Here $C(p)=1+O_k(G/p)$ at tested primes above $Z_1$.
As in that estimate, if $N_e$ has at least $4h$ distinct
prime factors outside $Q$ with $h=\lceil C_1 B\rceil$, the
smallest $h$ have product at most $X^{.3}$. Summing over
those products costs $\ll_k x\mu (B+O_k(1))^h/h!=o(\mathcal N)$
for sufficiently large $C_1$.

For a prime $p\nmid Q$ with $p\equiv1\bmod2^{b_0}$ and
$p\le\sqrt X$, summing the single-class bound costs
$O_k(x\mu L 2^{-b_0})$. If $p>\sqrt X$ write $N_e=p g w$,
where $g$ is from Section 4. We have $(w,a/g)=1$ since
$(N_e/g,a/g)=1$, and $w\ll_k\sqrt X$. Necessarily
$$
          w\equiv N_e/g\bmod 2^{b_0},\qquad w\ge2^{b_0-1}.
$$
Also $w\mid N_e/g$ gives one class for $z$ modulo $w$.
For these possible $w$ we claim
$$
                \sum_w C(w)/w\ll_k L 2^{-b_0}+2^{-b_0/2}.
$$
Expand $C(w)=\sum_{d'\mid w} c(d')$ with nonnegative
squarefree weights.

All $d'$ with positive weight are odd. On putting $w=d'v$,
$v$ is in one residue class modulo $2^{b_0}$ and
$v\ge2^{b_0-1}/d'$. Thus
$$
 \sum_{v}1/v\ll L2^{-b_0}+\min(1,2d'2^{-b_0}).
$$
Use $\min(1,t)\le\sqrt t$ and
$$
 \sum_{d'}c(d')/\sqrt{d'}
 \le \exp\left(O_k(G)\sum_{p>Z_1}p^{-3/2}\right)=O_k(1)
$$
since $G/\sqrt{Z_1}=o(1)$. Summing the preceding estimate with
weights $c(d')/d'$ proves the claim. Multiplication by $x\mu$
gives $o(\mathcal N)$ on taking $C_0$ sufficiently large.
The remaining $O_k(B)$ primes contribute $O_k(B)$ each,
as needed. A union bound over the fixed list of edges suffices.

## 6. Reading the three levels

Use a successful prime pair and write $n=n_e$, $j=j_e$, $m=m_e$.
The prescribed factors and the preceding upper bound give
$$
         v_2(\varphi(n-j))=m+\lfloor G/2\rfloor-j+O_k(B^2).
$$
All other $a_{n-l}$ for $1\le l\le M$ vanish modulo $2^M$.
Since $\Delta P_{-1}=P_{n-2}+a_{n-1}$, its determining term
is $2^{j-2}a_{n-j}$. The omitted prefix is a multiple of
$2^{M-1}$. Thus $M_{-1}=m+\lfloor G/2\rfloor-2+O_k(B^2)$.
By (3), $\Delta a_0$ has valuation $m-1$ and $H$ has valuation
$m+G-1$. Now $\Delta P_0=2\Delta P_{-1}+\Delta a_0$ and
(2) give the stated drop and recovery.

In the reals (3) and (4) give $a_{n-1}/b=A+O(e^{-3G})$
and $a_n/b=R+O(e^{-3G})$. This yields both increment estimates
and $H/b$. From $2\Delta s_1=s_{n+1}-a_{n+1}$ we get
$\Delta s_1/b=y+O(e^{-3G})$. Then
$2\Delta s_0=\Delta s_1+\Delta a_1$ gives the middle estimate,
and (2) gives $e_1/e_{-1}=\Delta s_1/(\Delta s_1+H)$.
This proves (1).

Keep one prime pair and one starting level, losing a factor
$O_k(G)$ at most. This leaves $X^{1-o(1)}$ distinct odd
centers and hence disjoint adjacent pairs. For each one
use $.38n\le K\le.40n$ with $q=n-1-K$ prime $11\bmod20$.
Then $a_q$ is odd and $a_{q-1}$ even since $10\mid q-1$
and $4\mid\varphi(10)$. The positions are legal throughout
and the levels are below $K$. The prime number theorem in this
fixed progression and the [common-depth count](both-sides.md#1-result)
give the claimed depths.

## 7. Direct checks on the totients

The [checker](experiments/adjacent/returns/check.py) verifies
the following finite examples of level recovery. It uses the
two adjacent positions above and bounds the last column by
summing 80 terms and enclosing the remainder. The first row
has the increment signs in (1). The last two illustrate
closer agreement of endpoint errors with reversed increments.
These checks do not require the asymptotic prime construction.

| $n$ | $K$ | Levels | $\Delta a_0$ | $\Delta a_1$ | $H$ | $e_1/e_{-1}$ lies in |
|---:|---:|---|---:|---:|---:|---|
| 1781175 | 694663 | 8, 2, 10 | −18486 | 42092 | 5120 | (0.956180, 0.956181) |
| 4898289 | 1910377 | 7, 4, 9 | 253128 | −507280 | −1024 | (1.002309, 1.002310) |
| 5769365 | 2250053 | 6, 3, 8 | 535716 | −1069896 | 1536 | (0.997621, 0.997622) |
