# How many digits can the original rounded predictions detect?

The [repeated-gap construction](chen-repeated.md) supplies many
pairs in every interval of the given length. We show that the
rounded predictions at **all** the original centers are
compatible with a normal binary expansion. An irrational
comparison sequence can satisfy these predictions while keeping
the individual two-adic valuations and many of the same pairs.
These restrictions concern the original sites. They do not apply
to the tests at translated sites in [the bracket argument](chen-bracket.md).

The first step concerns the actual locations alone. The second
uses modified coefficients. Whether the true totients violate
the predictions at unbounded scales remains open.

## 1. Statement

Keep $P,T,W,A,m,r$ from [the original rounding](chen-rounding.md).
In particular $P=P_{n-1}-P_{v-1}$ and $T=T_n-T_v$ on a pair
$n>v$, with $P+T=(2^{n-2}-2^{v-2})(S-3/4)$. Tildes denote the
corresponding quantities for the modified coefficients in Section 3.
For sites in $[2.4X,2.7X]$ put
$$
  L=\ln X,\qquad B=\ln L,\qquad
  D=\lfloor L^2/B^{13}\rfloor,\qquad E=\lfloor L/B^3\rfloor .
$$
The set below contains all centers used in the proof of
[the repeated-gap result](chen-repeated.md#3-supply-and-collisions).
$$
   \mathcal R_X=\{n\in[2.4X,2.7X]:\ p\nmid n(n+1)
       \text{ for every odd prime } p\le \exp(L/B^6)\}.
$$
This enlargement uses the same factor ranges as in
[the interval count](chen-interval.md#4-the-shortened-collision-count).
It requires no equality of $W$, moment bounds, choice of gap or
matching algorithm.

**A.** There are base-two normal phases $\theta\in[0,1]$ such that
at every sufficiently large integer $X$,
$$
  \operatorname{dist}(2^{n-2}\theta,2^D\mathbb Z)\le 2^{-D-2}
                       \qquad(n\in\mathcal R_X).              \tag{1}
$$
In fact these normal phases form a set of Hausdorff dimension one.
The doubling orbit modulo one can thus be equidistributed over
all times despite obeying this estimate at **all** sample times.

Section 4 strengthens (1) to a superpolynomial number of bits
in $L$ if restricted to the multiplier pools of the construction.
These phases can also be realized, up to a dyadic additive constant,
as $\widetilde S-3/4$ in the model of Section 3. For all pairs of
centers from $\mathcal R_X$, writing $J$ for the nearest integer
to the modified tail difference, one has
$$
    |\widetilde T-J|\le 2^{-D-1},\qquad
            2^D\mid\widetilde P+J .                            \tag{2}
$$
In particular **every** such pair with $J\ne0$ has
$v_2(J)=v_2(\widetilde P)=\widetilde m-1$. This holds on the
simultaneous supply of genuine and modified pairs in Section 3.
Even signed combinations of polynomially many of the sample sites have the
same prediction with only an $O(\log X)$ loss of bits.

**B.** A different choice of phases gives (1) and (2) and also
the corresponding conclusions with $D$ replaced by $E$ for
**all** sites or pairs of sites in $[2.4X,2.7X]$ with
$$
                   v_2(\widetilde P_{n-1})\le 3B              \tag{3}
$$
at each site, without any factor restrictions. In particular,
if a pair in the modified sequence satisfies the conditions in
the statement of the repeated-gap theorem, then $2^R\mid J$.
Indeed (3) holds at both sites, $2^R\mid\widetilde P$ and
$R=O(B)<E$. For the sites in (3) alone, if
$v_2(\widetilde P)\ge E$, we do not conclude equality of the
two valuations. The modified phase in B can have a dense
doubling orbit. In fact for every sufficiently large power of
two $Y$, the digits with indices in $[Y,2Y)$ contain every
binary word of length
$\lfloor\ln Y/(\ln\ln Y)^3\rfloor$.

Both modified sums are irrational. Thus $\widetilde T=J$ is
impossible on a nontrivial pair, since $\widetilde P+\widetilde T$
is a nonzero integer multiple of $\widetilde S-3/4$. The models
satisfy the congruences for the rounded integer $J$.

## 2. Where digits can be inserted

Use powers of two $Y$ throughout this section, writing $l=\ln Y$,
$b=\ln l$, $D_Y=\lfloor l^2/b^{13}\rfloor$ and
$E_Y=\lfloor l/b^3\rfloor$. Call $n\in[Y,2Y)$ rough here if
no odd prime up to $z=\exp(l/(2b^6))$ divides $n(n+1)$.
This includes $\mathcal R_X\cap[Y,2Y)$ for every relevant $X$
eventually, since $l=L+O(1)$ whenever the intervals meet.
In the digit string of $\theta$ after the binary point set to
zero every digit of index in
$$
              [n-10D_Y,n+10D_Y]
                       \quad\text{for every such rough }n.   \tag{4}
$$
Let $\mathcal F$ denote the union of the forbidden digit indices
at all sufficiently large dyadic scales. The remaining digits
are arbitrary. Indeed (1) holds because digits up to $n-2-D$ give
multiples of $2^D$, and the later nonzero digits begin well
beyond $n+D$. Any fixed dyadic additive constant preserves (1)
for large $X$.

There are $O(Y b^{12}/l^2)$ rough $n$ in the interval. We give
the uniform estimate also needed below. In fact if $N$ varies in
an arithmetic progression of length $Y^{1-o(1)}$ with step $M$,
and $\sum_{p\mid M}1/p=O(1)$, then for each shift $j$ the
proportion with $N+j$ avoiding both bad roots at primes up to
$z$ is $O(b^{12}/l^2)$. Drop the primes dividing $M$.
Use upper Bonferroni through the least even $r\ge100b$ on
the two forbidden residues per remaining odd prime. The main
product is $O((\ln z)^{-2})$ by Mertens. The omitted remainder
is at most $(2b+O(1))^{r+1}/(r+1)!=O(l^{-4})$ by the factorial
moment bound. Before division by the length, integer rounding
costs at most $\sum_{d\le z^r}d=Y^{o(1)}$, since a given product
$d$ gives at most $d$ classes. This proves the bound, also for
cutoffs of the form $\exp(l/b^6)$.

It follows that $|\mathcal F\cap[Y,2Y)|\ll Y/b$, including the
two adjacent dyadic scales. In particular $\mathcal F$ has density
zero. Fill all other digits with independent fair bits. Almost
surely the result is normal since altering a density zero set
of digits preserves all fixed word frequencies. To see the
initial almost-sure statement directly, count each fixed word
in disjoint blocks in each residue class modulo its length and
apply the strong law. A cylinder of length $m$ has probability
at most $2^{-m+o(m)}$, so for every $s<1$ intervals of length
$h$ have mass $O_s(h^s)$ by covering with adjacent dyadic
intervals of comparable length. Covering the normal set of
probability one proves its asserted dimension.

### Also excluding all small individual valuations

For B insert arbitrary words only within the following windows,
keeping zero digits elsewhere. Choose distinct primes in
$[l^2,2l^2]$, allocating $\lceil10b\rceil$ primes to each
integer $j$ with $|j|\le10E_Y$. This uses $O(l/b^2)$ primes,
available by the prime number theorem. Require $N+j$ to be
divisible by its allocated primes. These simultaneous congruences
select one class modulo their product $M$, with
$$
                   \ln M=O(l/b),\qquad
                   \sum_{p\mid M}1/p=o(1).
$$
There are $Y^{1-o(1)}$ such $N\in[1.2Y,1.8Y]$.
Discard those within $20D_Y$ of a rough $n$. By the uniform
estimate above the loss is an $O(1/b)$ proportion, by summing
over the shifts. Thus each remaining window $[N,N+E_Y-1]$
is disjoint from (4), including at other dyadic scales, since
it is in the interior of $[Y,2Y)$. The windows are pairwise
disjoint by the size of $M$, and there are many more of them
than the $2^{E_Y}=Y^{o(1)}$ possible words. We can write each
such word in a separate window.

For $|n-N|\le5E_Y$, each of the last $\lceil 4B\rceil$
indices preceding $n$ is among the allocated shifts, since
$B=b+o(1)$ and $b=o(E_Y)$. At each of these indices $i$ the
assigned odd primes give at least $\lceil10b\rceil$ factors of
two in $\varphi(i)$, so $2^{\lceil10b\rceil-1}\mid a_i$.
This holds for **any**
sequence preserving all the individual coefficient valuations.
Consequently $2^{\lceil4B\rceil}\mid\widetilde P_{n-1}$,
excluding (3). In particular at every site satisfying (3)
there is no nonzero digit in $[n-2E,n+2E]$ eventually.
For otherwise the responsible window would have $Y\asymp X$,
$E_Y\sim E$, and $|n-N|\le5E_Y$. This proves the extra version
of (1) for B.

## 3. Realization and common pairs

Apply [the phase realization](chen-markers.md#realizing-the-phase)
with the desired binary number in place of the marker sum $E$
of that proof. The greedy construction only needs the specified
real target up to addition of a dyadic rational. Thus, with
$\widetilde S=3/4+\sum_{i\ge3}2^{1-i}\widetilde a_i$, we obtain
$\widetilde S-3/4=\theta+C$ for dyadic $C$. The construction
gives positive integers $a_i\le\widetilde a_i\ll i$ with
unchanged valuations everywhere and exact equality at every
prime power and on a set of density one. For any prescribed
finite set of primes $\mathcal P$ it retains
$f(tn)=\varphi(t)f(n)$ when $(t,n)=1$ and $t$ is supported on
$\mathcal P$, with $f(1)=f(2)=1$, $f(i)=2\widetilde a_i$
otherwise. In A the realized values still have dimension one,
since countably many dyadic translates cover the initially
constructed set.

The identity
$$
        \widetilde P_{n-1}+\widetilde T_n=2^{n-2}(\theta+C)
$$
now gives (2) by subtraction from (1), and likewise in B
at the indicated sites. When $J\ne0$ and $D$ is used,
$|J|\ll X=o(2^D)$ by linear growth, proving the valuation equality.
For any integer linear combination with sum of absolute
coefficients $\le X^A$ at fixed $A>0$, the error is at most
$X^A2^{-D-2}$ and the same congruence holds for the nearest
integer. This proves the claim for polynomially many signed
sites. Density of the orbit in B follows from the inserted words,
and adding the dyadic constant $C$ leaves all sufficiently late
digits unchanged.

### Simultaneous supply in every short interval

Both constructions retain the entire supply assertion of
[the repeated-gap result](chen-repeated.md#1-result) on pairs
simultaneously valid for the true and the modified sequences.
As in [the earlier simultaneous construction](chen-markers.md#keeping-genuine-pairs-in-every-prescribed-interval),
the rounded integers and entering levels may differ.

Indeed the [quantitative bound on edits](chen-markers.md#realizing-the-phase)
uses $U=L/\sqrt B$, and discards $O(X\exp(-c_0U))$ exceptional
positions in $[X,4X]$, for a fixed $c_0>0$. Delete centers within
$100L$ of these positions **before matching**. This is negligible
relative to the supply $H\exp(-O(B\ln B))$ because
$$
          L/\sqrt{B\ln B}=o(U),\qquad B\ln B=o(U).
$$
All remaining centers have
$$
   \widetilde P_{n-1}\equiv P_{n-1}\pmod{2^R},
   \qquad |\widetilde T_n-T_n|\le X^{o(1)}.
$$
Indeed $R=o(U)$ and linear growth makes the tail beyond $100L$
negligible. The increments at $n,n+1$ are unchanged because the construction
edits only multiples of a fixed product of two odd primes, and
$n\in\mathcal R_X$.

Follow [the true matching proof](chen-repeated.md#3-supply-and-collisions)
including the exceptional line exclusions, tightening the lower
cutoff to $4|T|>XL^{-u-w-3}$. The second cost ratio still tends
to zero since $(\alpha+\beta)\ln2<2\ln2<3$. The true upper
bound is already $4|T|\le XL^{-w}$ by the bin used. These margins
absorb the $X^{o(1)}$ changes. The individual valuation band,
prefix match and strict drop hold for both sequences, as do
the equal $W$ values and the exact two-step return. For the
modified rounded condition use (2) directly, since $D>R>h$.

Apply [the visibility argument](two-unit-return.md#5-pairing-and-visibility)
to both sequences on the resulting disjoint matching. It uses
only the prefix plus tail identity, linear growth, the nonzero
tail bounds and the small gaps. The loss is still $O(B)$ per
interval of length comparable to $Xe^{-3cL/\sqrt{B\ln B}}$,
hence negligible in total. The [fixed gap count](chen-repeated.md#4-counting-at-a-fixed-gap)
now applies unchanged to this same set, since its lines and
increments are the original ones. Current parity is identical
at every depth.

This leaves full multiplicativity outside the model. Even on
the actual locations, (1) shows that a proof from the rounded
congruences via the doubling orbit needs more than normality
or a high number of repeated gaps.

## 4. A longer test restricted to the actual multiplier pool

For the actual centers in the construction the same examples
can simultaneously preserve the rounded congruences through
**more than every fixed power of $L$**. In addition to the earlier
bounds, we may use (1) and (2) with
$$
                  D'=\lfloor\exp(B\ln B)\rfloor                \tag{5}
$$
in place of $D$ on the full multiplier pools at all scales, before requiring
primality of the two final factors, equal $W$ or any matching.
More generally, for fixed $\nu$ one can replace the coefficient
one in the exponent by any fixed number below $\zeta(2)\nu^2$.

Here is a uniform count for this extra deletion. On $[Y,2Y)$,
take all integers $s$ in
$$
        \sqrt{(2/\zeta(2))b\ln b}\le s\le b .
$$
For each $s$ use the [allocations](chen-divisors.md#5-an-improvement-using-repeated-small-primes)
with no exclusions, writing $G_o$ for the common odd divisor.
In each slot choose a prime $p_i\equiv 1\bmod 2u_i$ in
$[Y^{1/b^2},3Y]$. Form $c$ as a product of $s$ such distinct
primes and $d$ as twice a second such product using a possibly
different allocation. Retain $(c,d)=1$ and $cd\le Y^{1/2}$.
Count all $n$ with $c\mid n$, $d\mid n+1$. These choices include
the full pool of [the repeated-gap proof](chen-repeated.md#3-supply-and-collisions)
eventually for every fixed permissible hierarchy of parameters.
Indeed $\zeta(2)\nu^2>2$, $s=\lfloor\nu\sqrt{B\ln B}\rfloor$ and
$X^{\epsilon_0/s}>Y^{1/b^2}$ for large $Y$.

Per slot, [Siegel–Walfisz as used in the slot argument](chen-short.md#1-a-larger-pool-of-primes)
and dyadic summation give
$$
 \sum_{p_i}\frac1{p_i}\ll \frac b{\varphi(2u_i)}
                         \ll \frac{b^{O(1)}}{u_i}.
$$
Indeed $u_i\le e^{6s}\le l^6$ is at most a fixed power of
the logarithm at the lower endpoint. The allocation count
$\mathcal A$ satisfies
$\ln G_o=(\zeta(2)+o(1))s^2$ and
$2\ln\mathcal A=\ln G_o+o(s^2)$. Therefore
$$
      \sum_{c,d}\frac1{cd}
      \le b^{O(s)}\mathcal A^2/G_o^2
      =\exp(-(\zeta(2)+o(1))s^2),
$$
since $s\ln b=o(s^2)$. For uniform $N$ in the full interval
or the progression in Section 2, and any shift $j$, the proportion
with $c\mid N+j$, $d\mid N+j+1$ is $O(1/(cd))$ by CRT.
Indeed the progression step is odd and has only prime factors
$\le2l^2$, so is coprime to $cd$, and the parameter length is
$Y^{1-o(1)}$. The union over $s$ thus costs proportion
$\le\exp(-(2-o(1))b\ln b)$.

Add forbidden digit windows of radius
$10\lfloor\exp(b\ln b)\rfloor$ around these centers in (4).
For B discard candidate starts $N$ within twice this radius of
a center. The same union over shifts as before shows that both
the extra digit loss for A and the relative loss of candidate
windows for B are $\le\exp(-(1-o(1))b\ln b)$. Since
$B=b+O(1/l)$, the radii give (5). For the fixed-$\nu$ improvement
add a second set of windows with the larger exponent, restricting
its union to $|s-\nu\sqrt{b\ln b}|\le2$. The exponent in the
proportion bound for these centers is then $\zeta(2)\nu^2-o(1)$,
strictly larger than the chosen coefficient for the radius for
all large $Y$. This completes the longer version of the obstruction.
