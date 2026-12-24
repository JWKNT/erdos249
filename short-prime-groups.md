# Matching screened primes in short intervals at several offsets

Write $a_j=\varphi(j)/2$ for $j\ge3$ and put
$$
 s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 P_i=\sum_{j=3}^i2^{i-j}a_j,\qquad A_m(i)=P_i\bmod 2^m.
$$
Let $L=\ln X$, $B=\ln L$ and
$$
 b=\lfloor 2B-20\sqrt{2B\ln B}\rfloor-1,\qquad q=2^{b+1}.
$$
We strengthen the [prime-class comparison](prime-classes.md) by
keeping the small prime factors on a whole block and using short
intervals of centers. Keeping those factors lets us use the same pairs
at many offsets. In particular the comparison includes **both**
classes modulo four even though we retain a growing block of records.

[Section 5](#5-all-odd-classes-at-once) gives a simultaneous version.
At almost every prime we get simultaneous representatives of every odd residue
class at this coarse real resolution. It also underlies the
[change of level across a prime](across-prime.md).
The real error bound is still much larger than the midpoint
moduli below.

## 1. Result

Fix $7/12<\gamma<1$. Let $I$ be any interval of $H$ consecutive
integers in $[2.4X,2.7X]$ with $X^\gamma\le H\le 2X^\gamma$.
Use primes $p\in I$ satisfying the following screen from
[the one-bin test](prime-bin.md#1-the-test-with-no-correction-terms).

* They are farther than $2b$ from the ends and from every other prime.
* For $1\le |j|\le b$ we have $2^b\mid a_{p+j}$.

For each odd class $u\bmod q$ the screened count is
$(1+o(1))H/(\varphi(q)L)$ uniformly. At every precision $1\le m\le b$
the class determines the labels in the following ranges
$$
 A_m(p+j)=
 \begin{cases}
 0&(-b\le j<0\text{ and }m\le b+1+j),\\
 2^j(u-1)/2\bmod 2^m &(0\le j\le b).
 \end{cases}                                                   \tag{1}
$$
In particular the three labels at $p-1,p,p+1$ have the law of
$(0,V,2V)$ modulo $2^m$, up to $o(1)$ in total variation, with $V$
uniform. The middle label is asymptotically uniform and the last
one asymptotically uniform on even residues. This is a statement
about screened primes, with no
prime condition on $(p+1)/2$.

There is $c>0$ depending on $\gamma$ with the following property.
Between **any two distinct odd classes** $u,u'\bmod q$ one can
match all but an $o(1)$ fraction of the screened primes in each class
disjointly. Every matched pair $p,p'$ has
$$
       0<|p-p'|\le H,\qquad
       \max_{-b\le j\le b}|s_{p+j}-s_{p'+j}|
                          \le X\exp(-c\sqrt L).                \tag{2}
$$
All estimates are uniform in the classes and $I$.
For $d=v_2(u-u')\in[1,b]$, the first differing level at $p+j,p'+j$
is exactly $d+j$ for $0\le j\le b-d$. In particular one can
pair the classes by flipping the bit $2^d$ of their representatives,
for **any one prescribed $d$**. This yields disjoint pairs covering
$(1-o(1))$ of all primes in $I$, at once with each of these splits.
The [pairing sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ legal starting depths $X\le K\le1.05X$ with
$a_{p-K}-a_{p'-K}$ odd for each pair. The same columns at depth
$K+j$ have the split at $d+j$. All columns remain legal because
$b=o(X)$ and the endpoints have a fixed relative margin.

Section 5 gives the stronger option of a common grouping with
one prime of **each** odd class in every group. The real bound
in (2) is far above the required $o(2^{d+j})$.
The result does not give small normalized error. Nor does it apply
directly to [the two-prime family](experiments/adjacent/affine_matches.md)
$p=2q'-1$ with $q'$ prime. In that family $p+1=2q'$ supplies
another exceptional half-totient. Here the hypothesis on $a_{p+1}$
forces the special last coordinate of (1).

### The screen

Formula (1) follows by expanding $P_i\bmod 2^m$ and using the
screen. Before screening, the count in each class follows from
Section 2 below. We verify that the removals are negligible uniformly
in the short interval and residue class.

For each nonzero shift use the
[prime-center lower-tail argument](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
with its $L$ replaced by our $B$ and the prime being tested for
divisibility equal to two. More explicitly, use odd sieving primes
through $X^{1/(4D)}$ with $D$ the least even integer at least $100B$.
Require $p\equiv u\bmod q$ throughout. In each term for the product
of sieving primes $D'$ the progression count is $H/(qD')+O(1)$
per prescribed tuple of residues. Omission of the sieving prime
two costs a constant. The total rounding cost is $X^{1/4+o(1)}$
even after the exponential multiplier in that argument. Hence the
number failing at a given shift is
$$
        \ll H B^{-39}/(qL)+X^{1/4+o(1)}.
$$
Here the lower-tail cutoff for $v_2(\varphi(p+j))$ is $b+1$,
as in the cited estimate. Summing over shifts still gives
$o(H/(qL))$. For isolation apply the same upper Bonferroni
truncation to the two forbidden classes at odd primes for
$p,p+j$ prime, $1\le |j|\le2b$. When $\ell\mid j$ only one
class is forbidden. The product estimate gives
$$
       \ll\frac{H B^2}{qL^2}
          \prod_{\substack{\ell\mid j\\ \ell>2\ {\rm prime}}}
                           (1-2/\ell)^{-1}+X^{1/4+o(1)}
$$
per shift, since the independent-model Bonferroni remainder is
$O(e^{-10B})$. Even bounding the product by $3^{\log_2(2b)}$
suffices. The ends cost $O(b)$ terms. This proves the claimed
screen estimate.

## 2. Short-interval prime averages

Let $I=[x,x+H)\cap\mathbb Z$ with integer $x$, let $\psi$ be a
fixed nonnegative smooth function supported in $(-1,2)$, and put
$$
  \mathcal P(G)=H^{-1}\sum_{p\ {\rm prime}}(\ln p)
                 \psi((p-x)/H)G(p),\qquad
  \mathcal P_u(G)=\varphi(q)\mathcal P(\mathbf1_{p\equiv u\bmod q}G).
$$
The same argument works for every power of two $q\le L^2$.
For primitive $\chi$ write
$B_\chi=|\mathcal P(\chi)-\mathbf1_{\chi=1}\int\psi|$.
For some $\eta>0$ depending only on $\gamma$, and every fixed
$D,A>0$, uniformly in these intervals,
$$
 \sum_{f\le X^\eta}\ \sum_{\chi\bmod f}^* B_\chi\ll_\psi 1,
 \qquad
 \sum_{f\le L^D}\ \sum_{\chi\bmod f}^* B_\chi
                               \ll_{\psi,D,A} L^{-A}.         \tag{3}
$$
The star specifies primitive characters.

For the first assertion use
[the short-interval explicit formula](fixed-unit.md#7-shorter-intervals-of-centers)
with scale $X$, length ratio $\tau=H/X$ and $\lambda=1-\gamma$.
Choose $\eta,\epsilon>0$ small with
$\alpha=(12/5+\epsilon)(\lambda+3\eta)<1$.
The proof is unchanged for our fixed support in $(-1,2)$
in the local coordinate, since $x/X$ stays in a fixed compact
subinterval of $(0,\infty)$ and $\tau=o(1)$. In particular, through
height $X^{\lambda+\eta}$ the
[log-free estimate of Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
bounds the total normalized contribution from zeros in
$i\le(1-\Re\rho)L<i+1$, $\Re\rho\ge1/2$, by
$O_\psi(e^{-(1-\alpha)i})$. The other errors in that proof save
a power of $X$. For the second assertion only $i\gg_D L^{1/4}$
are possible for large $X$ by
[Thorner and Zaman (2.4)](https://arxiv.org/pdf/2108.10878v2#page=5).
For a possible real exceptional zero use
[Siegel's bound](https://kskedlaya.org/ant/chapter-11.html)
with exponent $1/(2D)$ on its conductor, so
$1-\Re\rho\gg_D L^{-1/2}$. This proves (3) with possibly ineffective
constants.

By orthogonality $\mathcal P_u(1)=\int\psi+O_{\psi,A}(L^{-A})$.
Taking smooth majorants and minorants of $\mathbf1_{[0,1)}$
with integrals arbitrarily close to one and using
$\ln p=L+O(1)$ proves the unweighted count before screening.
Also for any odd prime $\ell$ with $q\ell\le X^\eta$, the first
bound of (3) gives
$$
              \mathcal P_u(\mathbf1_{p\equiv v\bmod\ell})
                       \ll_\psi 1/(\ell-1)                    \tag{4}
$$
for unit classes $v$, by expansion on units modulo $q\ell$.
Only one character there is induced by any given primitive one.
Nonunit classes contain no sampled prime.

## 3. The joint records and the Fourier goal

Let $T_*=\exp(c_1\sqrt L)$, $Y=T_*^{64}$ for a sufficiently
small fixed $c_1>0$. The record $\mathcal R$ at a prime $p$ keeps
the divisibility of every $p+j$ for $1\le |j|\le b$ by every
odd prime $\ell\le Y$. It records no other residues. The factor
at two is already determined. Put $Z_p=2s_{p+b}/p$.

In the comparison model use independent uniform nonzero residues
$U_\ell$ at all primes, including $U_2=1$. Write
$$
 F_i=\prod_{\ell:\ U_\ell\equiv-i\bmod\ell}(1-1/\ell),
 \qquad Z=\sum_{j\ge1}2^{-j}F_{b+j}.
$$
The products exist almost surely by the convergent expected sum of
reciprocal hits. Use the same records $\mathcal R$ defined by the
model residues. We show that the joint law
$$
       (\mathcal R,\ \text{bin of }Z_p)
                  \quad\text{and the model law of}\quad
       (\mathcal R,\ \text{bin of }Z)                          \tag{5}
$$
differ by $o(1)$ in total variation for each prime class, with bins
of width $\delta=T_*^{-1/2}$ and arbitrary common origin. In (5)
one can use uniform screened primes of that class.

First take $\int\psi=1$ and any complex function $G$ of the records
with $|G|\le1$. Put $e(t)=\exp(2\pi\mathrm i t)$ and $R=B^C$, where
$C$ is a sufficiently large absolute constant. We prove, uniformly
over $G,u,I$, that
$$
 \begin{aligned}
 \left|\mathcal P_u(G e(t Z_p))-\mathbb E(G e(t Z))\right|
       &\ll_\psi R^{-10} &&(|t|\le R),\\
 \left|\mathcal P_u(G e(t Z_p))\right|+
        \left|\mathbb E(G e(t Z))\right|
       &\ll_\psi |t|^{-4} &&(R\le |t|\le T_*).
 \end{aligned}                                                \tag{6}
$$
The uniformity in $G$ is important because the number of possible
records is large.

### Transfer to unit residues

Take $T=\max(R,|t|)$, $J=\lceil64\log_2 T\rceil$, $Y_0=T^{64}$.
Replace $Z$ by its truncation $Z'$ through $j\le J$ and
$\ell\le Y_0$, and use this same function of the prime residues
for $Z_p$. The cost in (6) is $O_\psi(T^{-40})$.
Indeed replacing $(p+b+j)/p$ by one and cutting the forward sum
costs $O((b+1)/X+2^{-J})$ before multiplying by $|t|$. For
$\ell>Y_0$ up to $X^{\eta/2}$, (4) bounds the expected cost of
a factor by $O_\psi(1/(\ell(\ell-1)))$. Still larger factors
cost $O(L X^{-\eta/2})$ per argument by their number. The model
has the same reciprocal-sum estimate.

Write $\mathcal F=G e(t Z')$ as a function on the product of
odd-prime unit groups through $Y$. It uses at most $2b+J$
specified hit classes per prime. The
[record approximation](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
gives a polynomial $P$ and nonnegative error majorant $D_0$ with
$$
 |\mathcal F-P|\le D_0,\qquad \mathbb E D_0\ll e^{-J_*},
 \qquad J_*=2b+\lceil64\log_2 T_*\rceil.
$$
Indeed apply that construction with parameter $J_*$ and cutoff
$Y$, retaining full small residues internally if necessary.
Their Fourier support consists of conductors
$\le \exp(O(J_*\ln Y))$. Choose $c_1$ so small that multiplying
this bound by $q$ still gives at most $X^\eta$. In transferring
$P$ and $D_0$ to primes, multiply by the normalized class indicator
modulo $q$, whose individual character coefficients have modulus one.
Thus (3) bounds the total cost of $D_0$ by $O_\psi(e^{-J_*})$ and
the coefficients of $P$ differ from those of $\mathcal F$ by
$O(e^{-J_*})$. Each remaining coefficient is multiplied by a prime
twist of conductor equal to the odd conductor times a divisor
of $q$. The principal term contributes the model expectation
up to the same errors.

For any character with odd conductor $f$, its coefficient against
$\mathcal F$ has absolute value at most
$$
        \prod_{\ell\mid f}
                  \min(1,\,2(2b+J)/(\ell-1)).                 \tag{7}
$$
To see this, condition on all hit records, with a single blank for
all other units at each prime. At a prime dividing $f$ the character
sums to zero on the units, so the absolute sum on the blank class
is no larger than the number of hit classes. Adding the absolute
sums on the individual hits gives the local bound after division
by $\ell-1$. The independent residue product proves (7).
This uses the actual records of $\mathcal F$, even if the auxiliary
approximation kept more information at small primes.

### Low frequencies

For $T=R$, we have $2b+J\le5B$ eventually. If $f>L^{D_1}$
for a sufficiently large fixed $D_1$, the bound (7) is at most
$\exp(-c_2 B/\ln B)$ for an absolute $c_2>0$. Indeed $f$ is
squarefree and the primes through $40B$ have product at most
$\exp(50B)$ for large $B$. For $\ell>40B$,
$\ln((\ell-1)/(10B))\gg(\ln\ell)/\ln B$. Take $D_1=100$
and sum over the prime divisors of $f$. The first estimate in (3)
therefore makes the total contribution of these conductors
$o(R^{-10})$. Smaller odd conductors, including one, give overall
conductors at most $L^{D_1+2}$. The second estimate in (3) applies
after subtracting the principal term. This proves the first line of
(6). In particular we do not have to assume a zero-free estimate
for all the products of the primes in the prefix.

### Large frequencies with the prefix retained

For $T=|t|\ge R$ we prove that every coefficient in (7), including
the principal one, is $O(T^{-10})$. The transfer and (3) then
give the second line of (6). We detail the modifications to
[the marked-prime argument](prime-classes.md#4-large-frequencies-and-the-moving-offset).

Fix $0<\alpha<1/4$ so small that the reciprocal prime sum on
$\mathcal B=(T^\alpha,T^{1/2}]$ exceeds 220 for all sufficiently
large $T$, by Mertens' theorem. Choose $C>10/\alpha$. In particular
$\ell>2b+J+1$ throughout this band. Thus all the prefix and forward
hit classes are nonzero and distinct there. Each prime of $\mathcal B$
dividing $f$ contributes at most $T^{-\alpha/2}$ in (7), so we
may assume that fewer than $40/\alpha$ such primes occur.
Fix their residues and all residues outside $\mathcal B$.
For the remaining band primes fix the prefix record only.
This fixes both the character and $G$. Each prime not hitting
the prefix now has an independent uniform residue among
$\ell-1-2b$ choices.

Except on an event of probability $O(T^{-40})$ there are only
$O_\alpha(B+\ln T)$ band primes hitting the prefix. Indeed even
the total number of band primes hitting any of the $2b+J$ classes
has mean $O_\alpha(B+\ln T)$ and the claimed tail follows from
the exponential moment at base two, with a sufficiently large
constant. After discarding the prefix hits and conductor primes,
the available reciprocal sum is still above 200. For each available
prime a given forward hit has probability $1/(\ell-1-2b)$ and
weight relative to blank
$$
                   w_\ell=1/(\ell-1-2b-J).
$$
Conditional on the fixed data, the number of forward hits is
$O_\alpha(\ln T)$ except with probability $O(T^{-40})$ by the
same moment bound, now using just $J$ classes.

Put $J_1=\lfloor(\log_2 T)/4\rfloor$. For fixed $l$ the probability
that fewer than $l$ positions among $1,\ldots,J_1$ receive forward
hits from the available primes is
$O_l(J_1^l)\exp(-200(J_1-l))=O_l(T^{-40})$. This follows by
requiring the primes to avoid all but a fixed list of at most $l$
positions, then summing over such lists. At each of the first $l$
occupied positions mark one hitting prime uniformly. Remove its
hit, leaving a blank. Restore the marked hits at their prescribed
positions using distinct available blank primes. For a fixed
list of positions and a remaining record the admissibility of
the list and the marking probabilities depend only on the restored
counts at each position. They are independent of the names of the
restored primes. This also holds for the bound on the total count.

Relative to the probability of the remaining record, apart from the
marking weights of size at most one, the oscillating factors in the
restoration sum are
$$
         w_\ell e(-v_j/\ell),\qquad
         v_j=t\,2^{-j} F_{b+j}^{\rm rest}.
$$
Here $F_{b+j}^{\rm rest}$ uses primes through $Y_0$ after removal.
Only one prime is restored at each chosen position. By the Mertens
product bound,
$$
               T^{3/4}/(C_3\ln T)\le |v_j|\le T .
$$
The [reciprocal prime sum estimate](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation, exactly as in the cited marked-prime
argument, bound each single sum by $O(T^{-\beta})$ for some
$0<\beta<\alpha/2$. Indeed on dyadic parts of the band the
phase ratio $|v_j|/\ell$ is between $T^{1/4}/(C_3\ln T)$ and
$T$, within fixed polynomial bounds in the prime scale.
The omitted primes and the replacement of $w_\ell$ by $1/\ell$
cost $O_\alpha((B+\ln T)T^{-\alpha})=O_\alpha(T^{-\alpha/2})$.

For distinct restorations use inclusion-exclusion over coincidences.
A block of $h\ge2$ equal prime labels costs at most
$\sum_{\ell\in\mathcal B} w_\ell^h\ll_h T^{-\alpha(h-1)}
\le T^{-\beta h}$ up to a fixed constant. Thus the restoration
sum is $O_l(T^{-\beta l})$. The remaining record probabilities sum
to at most one for each list and there are only $O_l(J_1^l)$ lists.
Choosing $\beta l>20$ proves the required coefficient bound.
In this calculation the prefix record was unchanged through every
removal and restoration. This is why the estimate is uniform in the
test function $G$.

## 4. From the Fourier estimates to matching

We give the total variation step since pointwise estimates at
individual records would not suffice. In the two joint measures
write $\nu_U,\mu_U$ for the measures on the real coordinate at
record $U$, using the smooth prime weight and the model respectively.
By duality in $G$, (6) implies
$$
   \int_{-T_*}^{T_*}\sum_U
        |\widehat\nu_U(t)-\widehat\mu_U(t)|\,dt=o(1).
$$
Outside this interval the integrand is $O(1)$ by total mass.

Take $\epsilon_0=R^{-3}$. For a bin $D$ of width $\delta$ use
smooth upper and lower approximations $f_+,f_-$, obtained by
enlarging or shrinking each end by $\epsilon_0\delta$, then
convolving with a smooth probability density supported in
$(-\epsilon_0\delta,\epsilon_0\delta)$. Their Fourier transforms
are $O_j(\delta(1+\epsilon_0\delta |t|)^{-j})$ for every fixed
$j$. Integrating the last display against these bounds gives
$$
      \sum_U\left|\int f_\pm\,d(\nu_U-\mu_U)\right|=o(\delta)
$$
uniformly in the bin. Indeed the tail with $j=6$ costs
$O(\epsilon_0^{-1}(1+\epsilon_0\delta T_*)^{-5})=o(\delta)$.
For the boundary cost, $\widehat{f_+-f_-}$ is
$O(\epsilon_0\delta)$, and (6) bounds the integral of the absolute
model characteristic function through $T_*$ by $O(R)$. Thus
$\sum_U\int(f_+-f_-)\,d\mu_U=o(\delta)$, using the same tail
estimate. Sandwiching both measures gives
$$
                  \sum_U|\nu_U(D)-\mu_U(D)|=o(\delta).
$$
There are $O(1/\delta)$ bins on the bounded supports. This proves
the smooth comparison in (5). Approximate the uniform interval
weight by smooth densities in $L^1$ as in Section 2. The difference
in the prime averages in total variation is at most the $L^1$
error plus $o(1)$, using smooth majorants of the absolute weight
difference, (3) and positivity. Replacing $\ln p$ by $L$ costs
$o(1)$ relatively. The screen in Section 1 costs $o(1)$ as
well. This proves (5).

The two lists for $u,u'$ have asymptotically equal size and have
joint laws differing in total variation by $o(1)$. Match within
each common record and bin until the shorter list is exhausted.
The total unmatched proportion is $o(1)$ on each side. At a
matched pair we have
$$
 |s_{p+b}-s_{p'+b}|\ll X\delta+H.
$$
At each $1\le |j|\le b$, the Euler products for $p+j,p'+j$
through $Y$ agree. By counting their larger prime factors,
$|a_{p+j}-a_{p'+j}|\ll H+XL/Y$, and the central difference
is $(p-p')/2$. Propagating backwards by
$2s_{i-1}=s_i+a_i$ is a contraction, so the discrepancy at
**every** offset in (2) is $O(X\delta+H+XL/Y)$. This gives
(2) for instance with $c=c_1/3$.

## 5. All odd classes at once

After decreasing $c$ in (2) if needed, one can form disjoint
groups of screened primes in $I$ with **one prime from every odd
class modulo $q$ in each group**, satisfying (2) for every pair
in each group. The number of groups is
$$
                     (1+o(1)) H/(\varphi(q)L).                 \tag{8}
$$
Thus the groups cover all but $o(1)$ of the primes in each odd
class. In particular, each group realizes the entire profile
$(0,V,2V)$ at precision $b$ with each possible $V$ exactly once,
and the pairing at any prescribed level can be chosen afterwards.

In fact in (8) one can replace $q$ by **any** power of two $Q$
with
$$
                    q\le Q\le\exp(L^{3/4}).
$$
Now the profile at $b$ is repeated $Q/q$ times per group. This
larger range is for prime residues, with no assertion of control
of the backward labels beyond precision $b$.

Two issues arise. Total variation for a single class does not bound
the loss in taking minima over all classes. Also, removing a small
fraction separately from each class could destroy the common groups.
We address the first by using one signed density for each class
with a common summable bound over primitive twists. To handle the
second we retain enough prime factors to **certify the screen from
the common records**.

### A signed measure and a comparison before binning

Use Section 2 with a fixed nonnegative smooth $\psi$ supported
inside $(0,1)$ and normalized to have integral one. Replace $q$
in $\mathcal P_u$ by $Q$. The second bound in (3) holds with
conductor cutoff $Q L^D$ **restricted to conductors whose odd
part is $\le L^D$**. Indeed their logarithms are $O_D(L^{3/4})$,
so the zero-free estimate still gives $(1-\Re\rho)L\gg_D L^{1/4}$.
A real primitive character has two-part of its conductor dividing
eight, so Siegel's estimate need only use conductors $\le8L^D$.
In particular before screening the count of primes per class is
$(1+o(1))H/(\varphi(Q)L)$, by the same smooth approximations.
All estimates below are uniform in $Q$.

Put $W=X^{1/B^4}$. Keep the prefix record $\mathcal R^+$ of
divisibilities of $p+i$ for $1\le |i|\le 2b$ at every odd prime
through $W$. Now use a suffix starting after $p+2b$. Put
$$
      J_0=\lceil64\log_2 T_*\rceil,\qquad
      Z^*=\sum_{j=1}^{J_0}2^{-j}
          \prod_{\substack{\ell\le Y\\
                       U_\ell\equiv-(2b+j)\bmod\ell}}(1-1/\ell).
$$
Use the same notation at actual primes by taking $U_\ell=p\bmod\ell$.
The factor at two is fixed. In the model let $\mathbb E$ denote
uniform expectation on the product $\mathcal G$ of the odd-prime
unit groups through $W$, with $U_2=1$. At actual sampled primes,
uniformly,
$$
         |Z^*-2s_{p+2b}/p|\ll (b+1)/X+2^{-J_0}+L/Y=o(\delta)
                                                                    \tag{9}
$$
by counting large prime factors.

For a function $F$ on $\mathcal G$ define
$$
  \mathcal L_u(F)=
    \sum_{\substack{\chi\in\widehat{\mathcal G},\ \xi\bmod Q\\
                         \operatorname{cond}(\chi\xi)\le X^\eta}}
       \overline{\xi(u)}\,\mathcal P(\chi\xi)\,
                       \mathbb E(F\overline\chi).              \tag{10}
$$
Each product $\chi\xi$ has a different primitive representative
as the pair varies. Induction changes none of the values on the
sampled primes since $W=o(X)$. Thus
$\sum_{\chi,\xi}|\mathcal P(\chi\xi)|\ll_\psi1$ in (10) by (3).
In particular the signed measure (10) has absolute density
$\ll_\psi1$ relative to the model. If $F$ has Fourier support
on conductors at most $X^\eta/Q$, orthogonality gives exactly
$\mathcal P_u(F)=\mathcal L_u(F)$.

For use in the next comparison refine the prefix record to include
the suffix hits defining $Z^*$, and keep full residues at odd primes
$\ell\le4(4b+J_0)+4$. Call the resulting patterns $\omega$.
There is a retained set $\mathcal T$ of patterns of model mass
$1-o(1)$ such that
$$
     \sum_{\omega\in\mathcal T}\max_{u\ {\rm odd}\bmod Q}
        |\mathcal P_u(\mathbf1_\omega)-\mathcal L_u(\mathbf1_\omega)|
                                                         =o(1). \tag{11}
$$
Here and below the maxima range over unit classes.

For the details use the
[prime-record polynomials](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
on two disjoint prime ranges. In the range through $Y$ take
parameter $4b+J_0$ and cutoff $Y$. In $Y<\ell\le W$ take
parameter $4b$ and cutoff $W$, intersecting each block of the
construction with this range. The prime reciprocal upper bounds
for the blocks can only decrease. Retain the patterns obeying
both sets of block count limits. By the indicated factorial
moment bounds the dropped model mass is
$O(e^{-4b}+e^{-J_0})$.

On each range separately, for a retained pattern the construction
gives a nonnegative polynomial upper bound $P_i$ for its indicator
$I_i$ and $0\le P_i-I_i\le D_i$, where the expected $D_i$ is at
most $O(e^{-4b})$ times the pattern probability. Indeed use the
specified-hit indicator times the product of the upper Bonferroni
sums, and for $D_i$ replace one block sum at a time by its
remainder bound and sum over the choice of block. Here no
additional error for unretained patterns is needed. Multiply
the two upper bounds to get $P_\omega$ and use
$D_\omega=D_1P_2+P_1D_2$ as error bound. Independence gives
$\sum_{\omega\in\mathcal T}\mathbb E D_\omega\ll e^{-4b}$.
All these polynomials have conductor logarithms at most
$$
       O((4b+J_0)\ln Y+b\ln W)
                        =O(c_1^2 L)+o(L)<\ln(X^\eta/Q)
$$
for sufficiently small $c_1$. Therefore
$$
 \begin{aligned}
 |\mathcal P_u(\mathbf1_\omega)-\mathcal L_u(\mathbf1_\omega)|
 &\le \mathcal P_u(D_\omega)+
             |\mathcal L_u(P_\omega-\mathbf1_\omega)|\\
 &\ll_\psi \mathbb E D_\omega
 \end{aligned}
$$
by (10) and exact transfer for $P_\omega,D_\omega$. This proves
(11). The error need not be smaller than the real bin width or
$1/Q$ because it is paid once, before the records are grouped
and uniformly over all classes.

### A maximum over the prime classes inside total variation

For each prefix record $U$ let $\lambda_{u,U}$ be the measure on
$Z^*$ from $\mathcal L_u$ restricted to $\mathcal R^+=U$, and let
$\mu_U$ be its uniform-model counterpart. We claim
$$
      \sum_{U,D}\max_u |\lambda_{u,U}(D)-\mu_U(D)|=o(1),       \tag{12}
$$
with bins $D$ of width $\delta$. We use all model patterns
temporarily, before restricting to $\mathcal T$.

For $\chi\in\widehat{\mathcal G}$ put
$$
 C_\chi(t)=\sum_U
   |\mathbb E(\mathbf1_{\mathcal R^+=U}e(tZ^*)\overline\chi)|
     =\sup_{|G|\le1}|\mathbb E(G(\mathcal R^+)e(tZ^*)\overline\chi)|.
$$
From (10), taking the triangle inequality before maximizing,
$$
 \sum_U\max_u|\widehat{\lambda}_{u,U}(t)-\widehat\mu_U(t)|
       \le\sum_{\chi,\xi} B_{(\chi\xi)^*}\,C_\chi(t),          \tag{13}
$$
where the star on the product denotes its primitive representative
and the sum uses the cutoff in (10). The principal coefficient
was subtracted using $\int\psi=1$.

The low- and high-frequency coefficient bounds of Section 3
apply here. More explicitly, truncate $Z^*$ to $J,Y_0$ as
there, now at shifts $2b+j$, costing $O(T^{-40})$ in $C_\chi(t)$
by the model expectation. Each prime uses at most $4b+J$ hit
classes, so at low frequencies the analogue of (7) gives
$\exp(-\Omega(B/\ln B))$ when the odd conductor exceeds $L^{200}$,
using primes above $80B$. Below this cutoff use $C_\chi(t)\le1$
and the strengthened small-odd-part bound following (8).
At high frequencies the marking band still exceeds $4b+J+1$.
Conditioning on prefix hits removes only $O_\alpha(B+\ln T)$
primes except on an event of probability $O(T^{-40})$, with
the same proof. The remaining restoration weights are now
$1/(\ell-1-4b-J)$ and the error in replacing these by $1/\ell$
has the same bound as before. All prefix records outside this
band, including those through $W$, stay fixed. This proves
$C_\chi(t)\ll |t|^{-4}$ there, also for the principal character.

Thus (13) has integral $o(1)$ through $T_*$ by (3). The integral
of the absolute model characteristic function in that range
is $O(R)$. Outside it the left side of (13) is $O_\psi(1)$ by
the density bound in (10). Apply the smooth bin calculation of
Section 4, moving the maximum inside the integral by the triangle
inequality. For the approximation of a bin indicator by $f_+$
use $|\lambda_{u,U}|\ll_\psi\mu_U$ to charge the error to
$\int(f_+-f_-)\,d\mu_U$ uniformly in $u$. This avoids any
positivity assumption on (10) and proves (12).

### A screen determined by the common record

In the prefix record keep only those $U$ for which every
$i$ with $1\le |i|\le2b$ has
$$
  \sum_{\substack{\exp(B^2)<\ell\le W\\ U_\ell=-i\bmod\ell}}
              \min(v_2(\ell-1),\lfloor\log_2 B\rfloor)\ge b+1 . \tag{14}
$$
This costs $o(1)$ model mass. In fact for each $i$ the hits are
independent with probabilities $1/(\ell-1)$, and the
[marked prime estimates](rare-pairs.md#12-the-product-of-the-tail-probabilities)
give mean $\mu=2B-12\ln B+O(1)$ and sum of the squared weights
times their hit probabilities at most $7B$. Replacing $1/\ell$
by $1/(\ell-1)$ is negligible since $\ell>\exp(B^2)$.
The lower tail is bounded by $\exp(-(\mu-b-1)^2/(14B))$
by exponential Markov, using $e^{-x}\le1-x+x^2/2$ for $x\ge0$.
This is $O(B^{-50})$, enough for the union over shifts.
At actual primes (14) certifies the divisibility screen and
also prime isolation, since each neighbor has a prime divisor
at most $W$ and is larger than $W$. The support of $\psi$ is
away from the ends.

Restrict (12) to the records satisfying (14) and discard
$\omega\notin\mathcal T$. The model loss is $o(1)$, and by the
density bound in (10) the total cost on the signed side is $o(1)$
even with the per-cell maxima. Use (11) on the remaining patterns,
which already determine both the prefix record and the bin of
$Z^*$. Consequently, for the cells $C$ given by these records
and bins with only the retained patterns counted,
$$
                    \sum_C \min_u\mathcal P_u(C)\ge1-o(1).
$$
Choose $\psi$ with supremum at most $1+\epsilon$ for an arbitrarily
small fixed $\epsilon>0$. In every cell take as many complete groups
as its least populated class allows. A prime contributes at most
$(1+\epsilon)\varphi(Q)(L+O(1))/H$ to the displayed weights, so
the number of groups is at least
$(1-o(1))H/((1+\epsilon)\varphi(Q)L)$. Let $\epsilon$ decrease
after taking the limit in $X$. The upper bound follows from the
unscreened count for any one class. Finally (9), the bin condition
and the common small prime factors give (2) by the same backwards
propagation from offset $2b$ as in Section 4. This proves (8)
and its extension.
