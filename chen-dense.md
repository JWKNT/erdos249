# Many more strict pairs by grouping the actual common divisors

The earlier [two-unit construction](two-unit-return.md) gives
$X/(\ln X)^{34/7+o(1)}$ disjoint strict pairs. We can replace
the denominator by **the second logarithm**. Let both multipliers vary in a harmonic sum.
Partition them by the actual gcd of their totients only after
they have been chosen. Even though there are many possible
gcds, their reciprocal sum is tiny because almost all contain
a large common factor.

## 1. Statement

Put $L=\ln X$, $B=\ln L$, $b=\sqrt{6B/\ln B}$ and
$$
   a=2B-b\left(\ln B-\ln\ln B+\tfrac12\ln(3/\pi)\right).
$$
Use $a_i=\varphi(i)/2$ for $i\ge3$,
$P_2=0$, $P_i=2P_{i-1}+a_i$ and $T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$.
On a pair $n>v$ use the differences
$$
 P=P_{n-1}-P_{v-1},\quad A=a_n-a_v,\quad T=T_n-T_v,\quad
 m=1+v_2(P),\quad r=1+v_2(A).
$$
Fix any $0<\kappa<1$ and $D,\alpha,\beta,\gamma>0$.
Set $R=\lfloor\kappa B\ln B/\ln 2\rfloor$ and $h=\lfloor\alpha b\rfloor$.
At every sufficiently large scale there are
$$
                  \gg \frac{X}{B}                     \tag{1}
$$
disjoint pairs in $[2.4X,2.7X]$ satisfying
$$
 \begin{gathered}
  2A+a_{n+1}-a_{v+1}=0,\qquad A\ne0,\qquad 4\mid n-v,\\
  v_2(P_{n-1})=v_2(P_{v-1})=a+O(b),\qquad
      m>R,\quad r\le R-\gamma b,\quad
      \max(m+2,n-v,|A|)\le X2^{-Db},\\
  \tfrac14 Xe^{-B^2}<|T|\le X2^{-Db},\qquad
  |T-J|\le 2^{-\beta b},\quad J\in2^h\mathbb Z\setminus\{0\}.
                                                                    \tag{2}
 \end{gathered}
$$
The levels are $m,r,m+2$ with the same unit signs throughout.
Each pair admits odd pairing at $\gg X/L$ legal depths.
The normalized endpoint error is $O(X\exp(-\kappa B\ln B))$.
Rationality would force $T=J$ and $v_2(J)=m-1$ eventually.
We have not proved a failure for these pairs.

We can keep (1) while requiring each gap used to occur
at least $2^{Db}$ times. Thus one can fix two physical positions
with odd pairing and see many strict returns at different
depths. The gain here over [the repeated-gap result](chen-repeated.md)
is the total number of disjoint pairs. That result gives
much larger multiplicity and shorter gaps.

## 2. Sampling the multipliers

Take the hierarchy of constants in
[the large slot proof](chen-short.md#1-a-larger-pool-of-primes),
with $\epsilon_3$ small, each earlier $\epsilon_i$ sufficiently
small compared to the next, and an additional small fixed
$\epsilon'>0$ below $\epsilon_0$. Take $C_0>D+30$ fixed.
Use the primes
$$
                    B^{C_0}<p\le X^{\epsilon'}
$$
with the following exclusions from
[the Chen estimate there](chen-short.md#2-large-primes-in-the-chen-multipliers).
Omit its one possible exceptional prime and the $L^{O(1)}$
primes **above** its smoothness cutoff $X^{\Theta(1/B)}$
dividing bad conductors. Their total reciprocal mass is $o(1)$.
All uses of these exclusions are at the same scale $2X$.

Sample a squarefree product $c$ with probability proportional
to $1/c$ over this pool, including the empty product. This
selects each prime independently with probability $1/(p+1)$.
The normalizing product is $\asymp L/\ln B$ by Mertens.
Let $s(c)=v_2(\varphi(c))$. For any fixed $C>0$,
$$
      \Pr(a-(C+1)b\le s(c)\le a-Cb)\asymp_C 1/b .              \tag{3}
$$
In fact the sum of the marks $v_2(p-1)$ can be coupled to
the compound Poisson model of parameter $B$ and mark masses
$2^{-j}$ with error $O((\ln B)^2)$ outside probability $o(1/b)$.
Replace the Bernoulli variables by independent Poisson variables
of the same means at cost $O(\sum_{p>B^{C_0}}p^{-2})$. By the
[weighted prime sums](prime-poisson.md#1-weighted-prime-sums)
the sum of absolute mean discrepancies at marks $j$, weighted
by $2^{j/4}$, is $O(\ln B)$. The change from $1/(p-1)$ to
$1/(p+1)$ costs $O(1)$ even with the weights. The small omitted
range costs $O(1+\ln\ln(B^{C_0}))$ and deleting the possible
exceptional prime costs $O(1)$. For omitted large primes use
$2^{v_2(p-1)/4}\le p^{1/4}$. Couple by common Poisson parts
and use the exponential moment of the remaining marks.
Now (3) and the upper bound $O_C(1/b)$ for the whole lower
tail through $a-Cb$ follow from
[the distribution function at the minimum scale](poisson-extremes.md#1-a-single-exponential-tilt).

We may add $c\le X^{\epsilon_0}$ and keep the lower bound in
(3). Indeed
$$
    \mathbb E[(\ln c)\mathbf1_{s(c)\le a-Cb}]
                \ll_C b^{-1}\sum_{p\le X^{\epsilon'}}\ln(p)/p
                \ll_C \epsilon' L/b .
$$
Conditioning on inclusion of a particular prime can only
decrease the probability of this lower tail. Take $\epsilon'$
small enough relative to $C,\epsilon_0$ and use Markov's
inequality. The constants in (3) for large $X$ are independent
of fixed $\epsilon'$ by the coupling.

### A factor shared across the sample

Put $y=B/(\ln B)^4$ and let $M$ be the product over odd primes
$\ell\le y$ of
$$
             \ell^{\lfloor(1-1/\sqrt{\ln B})B/(\ell-1)\rfloor}.
$$
Then $\ln M=(1+o(1))B\ln B$ by Mertens and $M\mid\varphi(c)$
except with probability $o(B^{-3})$. Indeed, for each $\ell$
the count of selected primes $p=1\bmod\ell$ is a sum of independent
indicators with mean at least
$(B-O(\ln B))/(\ell-1)-o(1)$. Sum only above $\exp(B^2)$
and up to $X^{\epsilon'}$, using the
[progression estimate for the common divisor](prime-collisions.md#1-a-common-divisor-on-a-short-block)
by partial summation and then removing the exceptional primes.
The one possible exceptional prime in this range costs
$O(e^{-B^2})$. The ordinary Chernoff lower tail costs at most
$\exp(-\Omega((\ln B)^3))$ per $\ell$.

Take a second independent product $d/2$ from the same pool.
Use (3) and the size bound on each. Keep $s=s(c)\le s'=s(d)$,
which costs at most half by symmetry. Keep $M$ on both sides.
We can require
$$
 (c,d)=1,\quad (c,\varphi(c))=(d/2,\varphi(d))=1,\qquad
           \omega(\varphi(c)),\omega(\varphi(d))\le B^5 ,
$$
where $\omega$ counts distinct prime divisors. Common factors of
$c,d$ cost $O(B^{-C_0})$ in the original product distribution.
For any prime $\ell$ in the pool, the sum of reciprocals of primes
$p\le X^{\epsilon'}$ with $p\equiv1\bmod\ell$ is $O(B/\ell)$
by [Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
on dyadic intervals starting at $2\ell$, plus the first interval.
Thus an internal pair $\ell,p$ with $\ell\mid p-1$ costs in
total $O(B\sum_{\ell>B^{C_0}}\ell^{-2})$. The expected number
of prime divisors of either totient is
$\ll\sum_{\ell\le X^{\epsilon'}}B/\ell\ll B^2$ by the same
bound, so the last deletion costs $O(B^{-3})$. These losses are
$o(1/b^2)$. The retained pairs therefore have
$$
             \sum_{c,d}\frac1{cd}\gg
                 \frac{L^2}{b^2(\ln B)^2}.                     \tag{4}
$$
Each product has at most $3B$ odd factors since each contributes
at least one to its mark sum.


### Assigning small primes after the large ones

We now recover a factor $\ln B$ of harmonic mass without
losing the coprimalities needed for the line calculation.
Start with an unordered pair of the two odd products from
Section 2 (this loses at most a factor two). Independently
choose a squarefree number $l$ supported on primes
$P_0<p\le B^{C_0}$, excluding the possible exceptional prime.
Here $P_0$ is sufficiently large and fixed. We can require
$$
   \sum_{p\mid l}1/p\le \varepsilon,\qquad
      v_2(\varphi(l))\le b/4
$$
for any sufficiently small fixed $\varepsilon>0$, while
keeping $\sum_l1/l\gg\ln B$. Indeed the unrestricted product
has this size by Mertens. The expected reciprocal sum is at
most $\sum_{m>P_0}m^{-2}$, and the expected mark sum is
$O(\ln\ln B)$ by the weighted prime sums. Use Markov for both.

Process the primes dividing $l$ in **decreasing** order.
For each prime $p$, multiply by $p$ the current product whose
totient has the smaller $p$-adic valuation, breaking ties
deterministically. At this step its totient gains a factor
$p-1$. This does not change either valuation at $p$, and
later primes cannot change them either. At any prime of the
original large products the valuations are likewise unchanged.
Consequently, ordering the final products as $c,d/2$ with
$s=v_2(\varphi(c))\le s'=v_2(\varphi(d))$, and putting
$$
    G=(\varphi(c),\varphi(d)),\qquad
    C_c=\varphi(c)/G,\qquad D_d=\varphi(d)/G,
$$
we have
$$
 (c,d)=(C_c,c)=(D_d,d/2)=(C_c,D_d)=1,\quad
  a-(C+1)b\le s\le s'\le a-(C-1)b.                              \tag{5}
$$
The original products and $l$ are recovered from the small
and large parts, so there is no growing multiplicity. The new
factors have product $\le\exp(O(B^{C_0}))=X^{o(1)}$. We still
have $M\mid G$, $\omega(C_c)\le 2B^5$ for large $X$ (use
$v_2(\varphi(l))\ge\omega(l)$ and $\ln l=O(b\ln B)$), and
$$
        \sum_{c,d}\frac1{cd}\gg\frac{L^2}{b^2\ln B}
                                 \gg\frac{L^2}{B}.             \tag{6}
$$
All subsequent estimates use $c,d\le X^{2\epsilon_0}$.

## 3. Grouping by the gcd

Partition (6) by $s,s'$ and $G$ as in (5). We have $2^s\Vert G$,
$C_c$ odd, and $v_2(D_d)=s'-s\le2b$. Within a group write
$\mathcal P$ for its sum of $1/(cd)$.
Fix $\kappa<\kappa'<1$. Discard groups with
$$
             G\mathcal P/L^2<\exp(\kappa' B\ln B).
$$
Their total mass is bounded by
$$
 O(B^2)L^2\exp(\kappa' B\ln B)
       \sum_{\substack{G\le X\\M\mid G}}\frac1G
 \ll B^2 L^3\exp(\kappa' B\ln B)/M
       =o\left(\frac{L^2}{b^2(\ln B)^2}\right).                \tag{7}
$$
Here the sum is over distinct integers, without weighting
by the number of representations of $G$. This step allows
both multipliers to range quite freely.

### The three auxiliary primes

For each retained $c,d$ append, successively, primes
$z_i\in[Z_i,Z_i^2]$, $Z_i=X^{\epsilon_i}$, $1\le i\le3$.
Take $z_i\equiv9\bmod16$ and make the same conductor exclusions
as in Section 2. Forbid $z_i\equiv1\bmod\ell$ for odd primes
dividing $d\prod_{j<i}z_j$. Their reciprocal sum is
$\le\varepsilon+o(1)$ and all are below $Z_i^{1/2}$.
By Brun–Titchmarsh this costs $O(\varepsilon)+o(1)$ in the
prime reciprocal sum, which is initially asymptotic to
$(\ln 2)/8$ by the fixed progression prime number theorem.
Choose $\varepsilon$ sufficiently small.

Instead of avoiding all odd factors of $C_c$, require
$$
                 (z_i-1,C_c)\le B^{C_2}.
$$
A sufficiently large absolute $C_2$ leaves a reciprocal sum
$\gg1$ at each step. In fact the sum of $\ln\gcd(z_i-1,C_c)$
with weights $1/z_i$ is
$$
 \ll \sum_{\ell^j\mid C_c,\, j\ge1}\frac{\ln\ell}{\varphi(\ell^j)}
 \ll \sum_{\ell\mid C_c}\frac{\ln\ell}{\ell}\ll \ln B
$$
where $\ell$ is prime. Use Brun–Titchmarsh again, since all
prime powers here are $\le X^{2\epsilon_0}<Z_i^{1/2}$. For
the last estimate split at $B^{10}$ and use $\omega(C_c)\le2B^5$.
Thus the excluded mass is $O(1/C_2)$.

### The individual centers

Use [Chen with large prime factors in the multipliers](chen-short.md#2-large-primes-in-the-chen-multipliers)
at $c,d_*=dz_1z_2z_3$. We obtain $\gg X/(cd_*L^2)$ centers
$$
                n=cp,\qquad n+1=d_*w
$$
in the stated interval with $p$ prime and $w$ prime or a product
of two distinct primes above $X^{.09}$, the smaller at most
$X^{1/2-\delta}$ for some fixed $\delta>0$ in the latter case.
That proof only requires the size, coprimality, parity and
conductor exclusions on the two multipliers, and bounded prime
reciprocal sum for the last deletion. Here all hold, since
$\sum_{\ell\mid cd_*,\,\ell>2}1/\ell\le \varepsilon+o(1)$.
Factor sizes recover every representation uniquely.

Uniformly in these multipliers we may require
$$
               a-C_1 b\le v_2(P_{n-1})\le a+C_1 b             \tag{8}
$$
with $C_1$ sufficiently large and independent of the constant
$C$ in (3). Indeed apply the
[penalized minimum argument](chen-rounding.md#2-the-two-individual-valuations).
We spell out the uniformity for $cd_*\le X^\eta$ with $\eta$
as small as needed, in particular $\eta<.001$.
On the progression of step $cd_*$ the parameter length is
$\gg X^{1-\eta}$, so the conditional record comparison still
holds with a fixed power saving in its rounding. For marks
in $(\exp((\ln B)^2),X^{1/B^6}]$, omit the prime factors of
$cd_*$. The coupling error in the linked argument still
applies since $\ln(cd_*)=O(L)$. Odd primes of $cd_*$ dividing
$n-i$ divide $i(i+1)$, so their total contribution to the
valuation from the factors $p-1$ is $O(\ln B)$. For the other omitted primes through $X^{.1}$
the same upper sieve after fixing a squarefree subproduct
through $X^{.3}$ has parameter length $\gg X^{.699}$.
For a larger prime $p_0\mid n-i$ put $n-i=m_0p_0$.
Then $(m_0,cd_*)\mid i(i+1)$, and the progression for $p_0$
after prescribing $p_0=1\bmod 2^{\lfloor(\ln B)^2/50\rfloor}$
still has available length $\gg X^{.09}$. These are the only
lengths needed in [the omitted-prime estimates](chen-typical.md#1-a-typical-set-for-individual-centers).
Thus the actual valuations of $\varphi(n-i)$ through
$i=1+\lfloor3B\rfloor$ have errors $O((\ln B)^2)=o(b)$ in
the comparison with the independent model, outside negligible
relative mass. The minimum with linear penalty is unique with
probability tending to one, and is in $a+O(b)$ except for
arbitrarily small probability by [the minimum theorem](poisson-extremes.md).
This gives (8) after allowing for the factor two in $a_i$.

## 4. The two collision estimates

Within each group keep the more numerous of the prime and
semiprime types. There are
$$
       \gg N_0=\frac{X\mathcal P}{L^2}
$$
centers in the group. For the prime type take $j=2,t=z_3,q=w$,
and otherwise $j=3,w=tq$ with $t<q$. Now subdivide by the odd number
$$
        l_0=\left(C_c,\prod_{i\le j}(z_i-1)\right)\le B^{3C_2}.
$$
Discard subclasses with fewer than $N_0 B^{-3C_2-1}$ centers,
losing only $O(N_0/B)$ per group. The purpose of using just
the first $j$ primes in $l_0$ is that $t$ is still a free
variable in the determinant estimate. Write
$$
  G_*=Gl_0,\quad C_*=C_c/l_0,\quad
  Z_*=\prod_{i\le j}z_i,\qquad
  f=(D_d/l_0)\prod_{i\le j}(z_i-1).
$$
Both $C_*,f$ are integers and $(C_*,f)=1$ by the definition
of $l_0$ and $(C_c,D_d)=1$.

Work inside one subclass. Write $W(n)=2a_n+a_{n+1}$.
Among distinct centers
with $W(n)=W(v)$ put $v=c'p'$ in the second representation.
For $0\le k\le R$ integral the count with
$2^k\mid C_*(p-1)-C_*'(p'-1)$ is
$$
      \ll \frac{XG_*\mathcal P^2}{L^4}
               B^{O(1)}2^{s'-s-k}+O(X^{1-\delta_1})            \tag{9}
$$
for some fixed $\delta_1>0$. Separately the count with
$4|T|\le Xe^{-B^2}$ is
$$
     \ll\frac{XG_*\mathcal P^2}{L^4}
                       \exp(-B^2+O(B))+O(X^{1-\delta_1}).      \tag{10}
$$
The implicit constants are uniform over the groups.

We detail the changes in [the progression proof](chen-short.md#3-the-length-and-determinant-estimates).
Put
$$
  u=dZ_*,\qquad A_0=2C_*u+cf,\quad H=A_0t-cf.
$$
Here $f$ replaces the local letter $b$ of that proof.
We have $(C_*,c)=(C_*,f)=1$, $(u,c)=1$ and $(u,f)=2$
by the gcd partition, the internal coprimality and the
exclusions on the auxiliary primes. In particular
$(A_0,cf)=4$, $4\Vert A_0,H$, and $v_2(f)=3j+s'-s$.
These are exactly the coprimalities in
[the root and determinant calculations](chen-variable.md#2-a-uniform-collision-bound).
In particular the reduced denominator in Section 3 of that
proof is still $cA_0/4$ because $A_0/4$ is odd and coprime
to $C_* ucf$. The Laurent polynomial argument still identifies
all fixed factors in the zero determinant case. It only needs
the hierarchy $c,d\ll X^{2\epsilon_0}$ and the later prime
scales, with the earlier scales small enough relative to the
later ones. In that polynomial calculation $D_d/l_0$
is allowed to be rational when stripping auxiliary factors.
It has height at most $X^{O(\epsilon_0)}$ and is fixed before
the stripped variables. Clearing its denominator has the same
height cost as the other early inputs. All initial integral
steps and reduced denominators use the full integer $f$.
At the end, equality of $c,d$ recovers $C_c,D_d$ since $G$
is fixed. The factors $c,d$ may have varying sizes below
the indicated bound.

For clarity, on one line the common parameter $2W/G_*$ has
step $HH'/g$ where $g=(H,H')$ and primes on symbols denote
the other representation. The extra congruence multiplies
this step by $2^k/J_0$ with
$$
   J_0=(2^k,E/g),\quad
   E=C_* ut\,c'f'(t'-1)-C_*' u't'\,cf(t-1).
$$
The length bound is
$$
         \ll \frac{XG_*}{cd c'd' 2^k}
                      \frac{gJ_0}{Z_* Z_*' tt'} .              \tag{11}
$$
This follows from $H\asymp cdZ_*t/G_*$ since both totient
ratios are bounded below. All four prime roots are distinct
on a contributing line as in the linked proof. The deletion
of short lines and of identical fixed tuples, and the case
$t=t'$ on the other lines, cost $O(X^{1-\delta_1})$ after
decreasing $\delta_1$. Indeed the total line count is
$\le X^{1-2\delta+O(\epsilon_3)}$. The identical-tuple
estimate saves $1/Z_1$ before logarithmic factors, while
for $t=t'$ the saving is a fixed power of the lower endpoint
of the $t$ range. Here $\mathcal P\ll L^2$ and $G_*\le X^{3\epsilon_0}$,
so both savings absorb the prefactors after choosing $\epsilon_0$
small. For instance one can discard all lines with fewer
than $X^{\delta/2}$ parameters.

For the other lines the only change in
[the sum of the progression weights](chen-variable.md#4-summing-the-progression-weights)
is at two. After fixing $t'$, the requirement
$2^{i+2}\mid E$ now prescribes $t$ modulo
$2^{\max(0,i+1-3j-(s'-s))}$ if consistent, by dividing $E$
by the odd $tt'$. The loss is at most $O(2^{s'-s})$ over the
old bound. Thus
$$
    \sum_{t,t'}gJ_0/(tt')\ll
       2^{s'-s}(k+1)\sum_{l\mid |D_0|}l/\varphi(l)^2
             \ll 2^{s'-s}B^{O(1)} .
$$
Here $D_0\ne0$ is the fixed determinant in that proof, with
$|D_0|\le T_{\min}^{1/10}$ for the lower endpoint $T_{\min}$
of $t,t'$. This is true by the same fixed degree bound.
The moduli for Brun–Titchmarsh are still $\le T_{\min}^{1/5}$.
The final estimate follows by splitting prime factors at $L^2$.
The four prime forms save $L^{-4} B^{O(1)}$ by
[the upper sieve](chen-collision.md#2-the-one-dimensional-sieve),
since the logarithm of the nonzero slope and determinant
product is $O(L)$. Summing (11) proves (9), using just $O(1)$
for the sum of reciprocals at each auxiliary scale.
For (10) take $k=0$ and use instead the
[real estimate on arbitrary lines](chen-edges.md#2-a-real-window-on-a-prime-line)
at width $e^{-B^2}$, well inside its range. The two distinct
centers are positive-slope affine forms. The four prime tests
are their values and successors divided by the fixed factors.
The identity $T_{n+2}-T_{v+2}=4T$ gives exactly that window.
This proves (10) without any regularity assumption on the small
prime factors in the two residual totients.

## 5. Matching and size

Put $R_0=\lfloor a-C_1b\rfloor$. Choose $C$ in (3) larger
than $C_1+\alpha+\beta+\gamma+6D+4$, then choose $\epsilon'$
as in Section 2. Use the keys
$$
 \left(n\bmod 4,\ W(n),\ P_{n-1}\bmod 2^R,\
                 \left\lfloor 2^{h+\beta b}\{T_n/2^h\}\right\rfloor\right).
$$
Also include $\lfloor n/Y\rfloor,\lfloor a_n/Y\rfloor,
\lfloor T_n/Y\rfloor$ with $Y=X2^{-2Db}$.
There are $O(N)$ keys with
$$
             N=(X/G_*)2^{R-R_0+h+\beta b+6Db}.
$$
Indeed $G_*\mid 2W(n)$ and $2^{R_0}\mid P_{n-1}$. Let $N_1$ denote the size of the subclass. Since
$N_1\ge N_0 B^{-3C_2-1}$, we have
$N_1/N\to\infty$ uniformly by (7) and $\kappa'>\kappa$.
Any fixed positive fraction of the sample therefore provides
$\gg N_1^2/N$ off-diagonal matches. This lower bound absorbs
the power errors of (9) and (10) uniformly. In fact
$\mathcal P\ge L^2\exp(\kappa' B\ln B)/G$ on each retained
group, so $N_1^2/N\ge X^{1-2\epsilon_0-o(1)}$ with $\epsilon_0$
arbitrarily small relative to $\delta_1$.

Set $k=\lfloor R-\gamma b-s\rfloor$. The ratio of (9) to
this lower bound, apart from power errors, is
$$
   \ll B^{O(1)} 2^{R-R_0+h+\beta b+6Db+s'-s-k}
   \le B^{O(1)}2^{(C_1+\alpha+\beta+\gamma+6D+1-C)b+O(1)}=o(1).
$$
The ratio for (10) is $\exp(-B^2+O(B\ln B))=o(1)$.
Delete both kinds of matches. Since $2A=G_*(C_*(p-1)-C_*'(p'-1))$,
we have $A\ne0$ and $r\le s+k\le R-\gamma b$. The fractional key
coordinate gives the rounded condition, with nonzero integer
by (10). Also $|T|\le X$ by the identity for $4T$.
A maximal matching gives $\gg N_1$ pairs in each subclass.
The individual valuations coincide since $R>a+C_1b$ for
large $X$. Adding over the subclasses and groups, (6) and (7) give
$$
            \gg\frac{X}{b^2\ln B}\asymp\frac{X}{B}.
$$

### Repetitions and visibility

Put $Y=X2^{-2Db}$. The three size bins included above
give $n-v,|A|,|T|\le Y$. First remove pairs with $m>6Y$ by [the two-approximant argument](chen-precision.md#4-visibility-and-odd-pairing).
Indeed in an interval of length $Y$ for the larger center
the paired centers lie within a common interval of length $2Y$.
Two such large levels imply the absolute tails increase at
least by $2^{n'-n-1}$ as the larger centers go from $n$ to $n'$.
Their ratio from (2) is $O(e^{B^2})$, so only $O(B^2)$ disjoint
pairs are lost per interval. This costs $O(B^2 2^{2Db})=X^{o(1)}$
overall. Then remove gaps with fewer than $2^{Db}$ copies.
This costs at most $Y2^{Db}=o(X/B)$ pairs.
We have $6Y+2\le X2^{-Db}$ eventually.
The [translated-prime bound](two-unit-return.md#6-returning-to-the-two-columns)
gives the asserted odd pairing. At depth $K$ for the earliest copy
of a fixed gap, the positions $n-1-K,v-1-K$ stay legal through
the three levels of every later copy at $K+d$, with $d$ the
translation between copies. Indeed $X\le K\le1.03X$,
$0\le d\le .3X$, and both current positions are at least
$1.37X-O(1)$ and at most $1.7X$. The pairing is unchanged.
This proves (1)–(2).

In view of [the rational prediction](chen-rounding.md#4-what-the-rounded-integer-must-predict),
one difference of two rounded values at a shared gap that is
nonzero modulo $2^R$ at unbounded scales would suffice. The
argument supplies many possible comparisons but gives no such
nonvanishing.
