# Odd pairing at one of two nearby depths for almost every start

This strengthens the depth conclusion of the
[two-neighbor construction](double-fiber.md). It uses the
distribution of the **whole** family before choosing any
particular pair of totient values. Its density in the interval
can be much smaller than every inverse power of a logarithm.

## 1. Result

Let $\lambda=1/64$ using [partial smoothness](partial-smooth.md),
or $\lambda=5/8$ assuming [the smooth-predecessor input](double-fiber-count.md).
For every sufficiently large $X$ and all but $o(X)$ integers
$K\in[X,1.05X]$, there exists
$$
                          K'\in\{K,K+2\}
$$
with $X^{1-o(1)}$ disjoint pairs of positions $i,j$ giving
$a_i$ odd, $a_j$ even and the following conclusions. Here
$a_e=\varphi(e)/2$, $P_e=2P_{e-1}+a_e$ from $P_2=0$,
$s_e=\sum_{t\ge1}2^{-t}a_{e+t}$, and
$\Delta F_d=F_{i+K'+d}-F_{j+K'+d}$.
One common $m\to\infty$ at that depth gives
$$
 \begin{aligned}
 \Delta a_1&=0, & v_2(\Delta P_0)&=m-1,& \Delta P_1&=2\Delta P_0,\\
 |\Delta s_1|&\le X^{1-\lambda/2+o(1)},&
 \Delta s_1&=2\Delta s_0,&m&\le\lceil\log_2(16X)\rceil .
 \end{aligned}
$$
Thus the two signed positions are unchanged at depths
$K',K'+1$. As in the original construction we can take
$m>b_0\log_2 X$ and $|\Delta s_1|\le X^{1-r_0}$ for any fixed
$b_0,r_0>0$ with $b_0+r_0<\lambda/2$. Both depths admit
the full-order condition. The bound on normalized error still
grows. The possible two-step delay comes from the choice of
side of the middle totient.

## 2. The counting measure before thinning

Fix $b_0,r_0$ as above. Use Sections 1–3 of
[the product count](double-fiber-count.md) with its notation
$u,t,\epsilon,\delta,A,y=(\ln X)^A$, four disjoint prime pools,
variables $q,a,b,c,v$ and $n=abcv-1$. For the partial version
use instead the prime pools of [the alternative count](partial-smooth.md).
Choose $u$ small and, in the latter case, $\sigma$ close enough
to $5/8$ that the number of ordered neighbor values is at most
$X^{1-2r_0-2b_0-\zeta}$ for some fixed $\zeta>0$.
Make the following two choices in forming each product set.

* Do not restrict to a single totient. In the smooth-predecessor
  case this costs at most $X^{o(1)}$ in the upper bound on
  the number of neighbor values, already absorbed in $\zeta$.
* Keep a most populated interval of ratio $1.01$, retaining at
  least a constant times $1/\ln X$ of the full product set.

Write $L_0=\ln X$ to distinguish it from the third convolution
length. Choose $\kappa>0$ smaller than
$\min(\delta,t,\zeta,\epsilon,1/10)/1000$. Then take $A$ sufficiently
large, at least $100$, so that $(1-t+r)/A<\kappa/10$ in
the notation of that count. Let $\mu(n)$ count **all** tuples
in (4) there with this middle $n$. By the same calculation,
$$
 \sum_n\mu(n)\sim Z,\qquad Z\ge X^{1-\kappa/9},\qquad
 \max_n\mu(n)\le X^{o(1)}.                                      \tag{1}
$$
In particular the multiplicity bound follows from the divisors
of $n-1,n+1$. The weighted mean of $\omega(n)$ is
$O(\ln\ln X)$ by the same small-prime estimates. Discarding
$\omega(n)>(\ln\ln X)^2$ therefore loses $o(Z)$ mass.
On the remainder each middle totient occurs with mass
$X^{o(1)}$ by the ordered divisor bound of Section 3 there,
which still works with $(\ln\ln X)^2$ factors. We will make
this deletion **after** counting prime translates.

## 3. The spectrum near small denominators

Write $e(z)=\exp(2\pi iz)$ and
$\widehat F(\alpha)=\sum_n F(n)e(\alpha n)$.
Put $w=abc$ and introduce the interval average
$$
 G(n)=\sum_{q,a,b,c}\frac{1}{qw}
             \mathbf1_{wT<n+1\le1.01wT}.
$$
The sum uses the four independent product sets, with the
progression condition removed. We have
$\sum_n G(n)\sim Z$, $\max G\ll Z/X$ since $wT\asymp X$.
For $d\ge1$ let $\pi_d$ be the probability of $d\mid qw$
when the four sets are sampled with weights proportional to
$1/q$. In particular $\pi_1=1$. We claim that with
$D=X^\kappa$, $1\le d\le D$, $(h,d)=1$, $|\theta|\le 2D/X$,
$$
 \begin{aligned}
 \widehat\mu(\theta)-\widehat G(\theta)&\ll ZD^{-3},\\
 |\widehat\mu(h/d+\theta)|
     &\ll Z\left(\frac{\pi_d}{1+X|\theta|}+D^{-3}\right)
                                                        &&(d>1).
 \end{aligned}                                                   \tag{2}
$$

To check this use [the triple convolution formula (3)](double-fiber-count.md#1-parameters-for-the-triple-convolution)
on $m=av,b,c$, first separating their residue classes modulo
$d$ and partitioning each size interval into $O(D^5)$ equal
parts. In each box and residue triple freeze $e(\theta(mbc-1))$
at a point of the box with error $O(D^{-4})$. This costs
$O(ZD^{-4})$ on the actual tuples. The rational phase is
constant there. We use the formula separately on each box
and triple with these fixed scalars. The total error is
$O(D^{18}X^{1-\delta+o(1)})=o(ZD^{-3})$ by the parameter
choices. The absolute values outside the inner sum permit
restriction to the chosen $q$.

In the main terms first recombine the residues, keeping the
rational phase. For fixed $q,a,b,c$ the remaining conditions
on $v$ in a box restrict it to a subinterval of $(T,1.01T]$.
Average the periodic weight
$$
 \frac{q}{\varphi(q)}\mathbf1_{(v,q)=1}
 e(h(wv-1)/d)
 \sum_{\substack{f\mid q\\ f\le x^\epsilon}}
             \sum_{\chi\bmod f}^{*}\chi(wv\overline 2)            \tag{3}
$$
over a full period, denoting its mean by $C_d(q,w;h)$.
Here $x=MNL\asymp X$ and $\overline 2$ is taken modulo $q$.
The error in replacing its sum over any subinterval by
length times mean is at most $D X^{2\epsilon+o(1)}$.
Indeed inclusion-exclusion for coprimality reduces each
character to at most $\tau(q)$ sums of period at most $df$
in the new parameter. There are at most $x^\epsilon\tau(q)$
characters. Summing over the $O(D^5)$ intervals for fixed
$q,a,b,c$, restoring the coefficient $1/q$ and summing these
tuples costs $O(ZD^6 X^{2\epsilon-t+o(1)})=o(ZD^{-3})$.

For $d=1$ the mean is one. Otherwise it vanishes unless
$d\mid qw$, by the period $q$ of the non-additive weight.
For $d\mid qw$ the additive character in $v$ has squarefree
denominator $d'=d/(d,w)\mid q$. The factor $q/\varphi(q)$
means we average on units modulo $q$. At primes of $q$
outside $d'$ only principal local characters contribute.
Since $d'\le D<x^\epsilon$, every conductor dividing $d'$
occurs. The remaining characters therefore give exactly the
full character sum on units modulo $d'$. By orthogonality
this averages the phase over $wv\equiv2\bmod d'$ and
$|C_d(q,w;h)|=1$.

Unfreeze the slow phase in the main integrals at cost
$O(ZD^{-4})$. This leaves
$$
       \sum_{q,a,b,c}\frac{C_d(q,w;h)}{q}
                  \int_T^{1.01T} e(\theta(wv-1))\,dv .
$$
Each integral is $O(T/(1+X|\theta|))$. For $d=1$ changing
variables and replacing the integral by the unit mesh sum
defining $\widehat G$ costs $O(Z(1+D)/X)$ by total variation.
This gives (2).

Only squarefree products of primes in $(2y,5y]$ have
$\pi_d>0$. Before restricting sizes, a random product of
at most $L_0$ distinct primes from one pool contains any
specified $j$ of its $y^{1-o(1)}$ primes with probability
at most $(L_0/y^{1-o(1)})^j$. The four size restrictions
cost $O(L_0^4)$ in total, and $1/q$ varies by a bounded
factor. Consequently
$$
 \begin{aligned}
 \sum_{1<d\le D}\pi_d^2
  &\ll L_0^8\left[\prod_{2y<p\le5y}
             \left(1+\frac{L_0^2}{y^{2-o(1)}}\right)-1\right]\\
  &\ll L_0^{10}y^{-1+o(1)}=o(L_0^{-10}).
 \end{aligned}                                                    \tag{4}
$$

## 4. Prime translates

Define $g(p)=\ln p$ for primes $p\equiv3\bmod4$ in
$[X,2X]$, zero otherwise. We show
$$
        \sum_n\mu(n)g(n-2-K)=(1/2+o(1))Z                         \tag{5}
$$
for all but $o(X)$ choices of $K\in[X,1.05X]$. With $G$
in place of $\mu$ this holds uniformly by the prime number
theorem modulo four applied to each interval in $G$. Those
translated intervals lie in $[X,2X]$ and have length comparable
to $X$. By Parseval it suffices to show
$$
     \int_0^1|\widehat\mu-\widehat G|^2|\widehat g|^2
                                                  =o(XZ^2).
$$

Use arcs $|\theta|\le2D/X$ about reduced fractions $h/d$
with $1\le d\le D$. Off the arcs we have
$|\widehat g|\ll XL_0^4 D^{-1/2}$. Indeed expand the
restriction modulo four into four additive characters.
For each translated frequency take a Dirichlet approximant
with denominator at most $\lfloor X/D\rfloor$. Its denominator
is greater than $D/4$ since otherwise undoing the translation
would put us on an arc. Apply
[Vaughan's estimate, Lemma 3.1](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=11)
at both endpoints. Prime powers cost $O(\sqrt X L_0^2)$.
Thus the integral off these arcs is
$O(X^{2+o(1)}Z/D)=o(XZ^2)$ by (1) and Parseval.

On the arc at zero use (2) and $|\widehat g|\ll X$.
On an arc with $d>1$, the geometric sum gives
$|\widehat G|\ll Zd/X$, and
$|\widehat g|\ll XL_0^4/\sqrt d$ by the same Vaughan estimate.
Indeed the denominator after a translation by a quarter
is between $d/4$ and $4d$, and $2D/X\le(4d)^{-2}$.
The uniform $O(ZD^{-3})$ errors contribute $o(XZ^2)$
since the total arc length is $O(D^3/X)$. For the rest,
using at most $d$ arcs per denominator and
$\int_{\mathbb R}(1+X|\theta|)^{-2}d\theta=2/X$, we get
$$
           \ll XZ^2 L_0^8\sum_{1<d\le D}\pi_d^2
               =o(XZ^2)
$$
by (4). This proves (5).

## 5. Matching without losing the prime positions

Make the deletion by $\omega(n)$ from Section 2. On the remaining
**distinct centers** take the [maximal matching](double-fiber.md#2-the-two-possible-splits),
at $b_0,r_0$, separately in every spacing class modulo
$\lceil L_0^3\rceil$. The count of groups including this extra
partition is $\le X^{1-\zeta+o(1)}$. In each group at most
$O(L_0^4)$ pairs of labels can remain unmatched, since we use
both coordinates and both order conditions. Each pair of labels
fixes the middle totient and so has total weight $X^{o(1)}$.
The additional loss in mass is $o(Z)$ by (1). Write $n'$ for
the designated partner of each matched $n$.

For each deleted or unmatched center $n$, summing $g(n-2-K)$
over the depths costs $O(X)$. Hence these centers contribute
$o(Z)$ to (5) outside $o(X)$ depths, by Markov's inequality.
For each matched center with $g(n-2-K)>0$ we still require
$a_{n'-2-K}$ even. For its fixed nonzero shift $n'-n$ the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
bounds the exceptional count by $o(X/L_0)$ uniformly. This
again costs $o(XZ)$ after weighting by $O(L_0)\mu(n)$ and
summing over $n$. Thus outside $o(X)$ depths we have at
least $\gg Z/L_0$ mass of qualifying anchors. At most one end
of each pair qualifies, since the other has even half-totient.

Keep one most frequent spacing class, side and split level,
using at most $O(L_0^4)$ choices. There are at least
$ZX^{-o(1)}$ distinct pairs left. For the left side take
$K'=K$ and for the right side take $K'=K+2$. In both cases
the current positions are $n-2-K,n'-2-K$, giving exactly
the parity just counted. Both are legal throughout the two
depths. We may omit the last three possible $K$ to stay in the
stated interval. The level and error statements follow from
the matching. Taking $A$ sufficiently large at each fixed set
of parameters, and then diagonalizing with $A\to\infty$, gives
$X^{1-o(1)}$ pairs by the bound $Z\ge X^{1-(1-t+r)/A-o(1)}$.
For the first claim also let $r_0$ increase to $\lambda/2$
and $b_0$ decrease to zero sufficiently slowly.
