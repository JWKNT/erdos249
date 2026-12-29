# Crossing two original steps separates individual odd differences

At two adjacent bit lengths we compare four complete
four-column lists at their **original finite cutoffs**.
Their individual real first harmonics average at most
$.83265$ on certain short intervals of starts, while
each corresponding omitted harmonic tends to
$\rho=.83498887\ldots$. The result is unconditional and
uses each prescribed common legal step prime separately.
There is no deletion of a divisor or a slot.

The intervals are selected near a product of two primes.
We first exchange the two step sizes to obtain oscillation
of a product of four units. A pointwise inequality under
doubling then gives a signed gap for at least one individual
odd difference. The reference terms permit the same effect.
We do not prove a gap after subtracting the reference, and
the result does not prove irrationality.

## 1. Four readings near the same prime product

Use the [original trials](paired-intact-routes.md#1-result-at-the-original-cutoffs)
at the two scales of [Entry Shift](paired-intact-entry-shift.md).
Take $m=10p$ through primes $p\to\infty$, $X_+=X=2^{m-1}$,
$X_-=X-1$, $m_+=m$, $m_-=m-1$ and $B=\ln m$.
Take any common strict gap $G$ with $p\nmid G$, and
**any** common legal step prime $p_*$. In particular
$p_*\asymp m^3$ and $p_*\nmid G+a$ for $|a|\le3m$.
For $s\in\{+,-\}$ write
$$
 \begin{gathered}
  \Pi_s=\prod_{\ell\le m_s/10}\ell,\qquad
  h_s=2p_*\Pi_s,\qquad
  L_s=\left\lfloor\log_2\frac{X_s}{m_s\exp(\sqrt{\ln m_s}/4)}\right\rfloor,\\
  V_s(n)=\sum_{\substack{1<b<n,\ b\mid n\\(n/b,\Pi_s)=1}}\varphi(b),
  \qquad \Delta_a f(y)=f(y+a)-f(y),\\
  D_{s,k}(y)=\sum_{n=1}^k 2^{-n}\Delta_{h_s}\Delta_G V_s(y+n),
                      \qquad k=L_s,m_s,\infty .
 \end{gathered}
$$
Products indexed by $\ell$ here and below use primes.
In particular $\Pi_+=p\Pi_-$ and $h_+=p h_-$.

Fix any prime $q\in[1.4m,2.5m]$. Sample a prime $d$
uniformly subject to
$$
            qd\in I=[2.557X,2.633X].
$$
There are $\asymp X/(qm)$ choices by the prime number
theorem and $X/m\le d\le 2X/m$.
Set $R=B^{6/5}$ and
$$
 \begin{gathered}
   P_0=2\Pi_-,\qquad
   \mathcal K=[\log_2 P_0-2R,\log_2 P_0-R]\cap\mathbb Z,\\
   J=\{1\le j\le\min(L_+,L_-):\
          qd-j+\sigma+u\ \text{is odd and divisible by }p
                   \ \text{for some }u\in\mathcal K\}.
 \end{gathered}
$$
We specify a side $\sigma\in\{0,G\}$ using only $G,p,p_*$
in §3. The positions $u$ lie between $.13m$ and $.16m$
for large $m$ by the prime number theorem. For each $u$
there is one residue of $j$ modulo $2p$, hence four or
five choices, since both $L_s=10p-o(p)$. The residues
for different $u$ are distinct. Thus $|J|\asymp R$
and $J$ is a union of a bounded number of intervals of
consecutive integers. Write $\langle\cdot\rangle$ for
the average over $j\in J$, with $d$ fixed.

At $x=qd-j$, in the indicated order, use the four pairs
$$
        (+,x),\quad (+,x+h_-),\quad (-,x),\quad (-,x+h_+).
$$
For a pair $(s,y)$ and cutoff $k_s$ put
$$
          F_{s,y}=e(D_{s,k_s}(y)),\qquad
          W_{s,y}=e(D_{s,k_s}(y)-D_{s,\infty}(y)),
          \qquad e(v)=\exp(2\pi\mathrm i v).
$$
With $k_s=L_s$ each $F_{s,y}$ is the full original
remote unit. Indeed for every original row $r$ one
can take its start to be $y-2rh_s$, within the scan
since $rh_s=o(X)$. The two unshifted readings at
$y=x$ contain the literal summand $\varphi(d)$ at
the input $x+j=qd$. The two other readings are
translated by the other trial's step.

**Theorem.** Uniformly in the prescribed parameters,
with $o(1)$ in probability over $d$, for $k_s=L_s$,
$$
  \boxed{\begin{aligned}
      \frac14\sum_{s,y}\Re\langle F_{s,y}\rangle
            &\le 1-\frac{81}{484}+o(1),\\
      \langle W_{s,y}\rangle &=\rho+o(1)
                         \quad\text{for all four},\qquad
                   \rho=\exp(-1/(8\ln2)).
  \end{aligned}}                                                 \tag{1}
$$
The bound $1-81/484=.8326446\ldots$ implies that for
all but a vanishing proportion of $d$ some individual
reading satisfies
$$
                \Re\langle W_{s,y}-F_{s,y}\rangle>.0023.
$$
For $k_s=m_s$ the first inequality of (1) still holds
and the four omission means tend to one. These cutoffs
give the original finite reference units, by taking
starts $y-i h_s$ for $i=0,1$.

There is also an exact limiting comparison for the
products. For four units in the order above set
$\mathcal Q(U)=(U_2/U_1)/(U_4/U_3)$. For either choice
of cutoffs and every fixed integer $l\ne0$,
$$
       \langle\mathcal Q(F)^l\rangle=o(1),\qquad
       \langle|\mathcal Q(W)-1|\rangle=o(1).                   \tag{2}
$$
Thus the two empirical laws tend to Haar measure and
the point mass at one respectively, in probability.

## 2. The complete comparison

Introduce
$$
    f(y)=\prod_{\ell<p,\ \ell\mid y}(1-1/\ell),\qquad
    C(v)=-P_0\sum_{n\ge1}2^{-n}
                 \Delta_G(\mathbf1_{p\mid y} f(y))_{y=v+n}.
$$
By [Disjoint (2)](paired-disjoint.md),
$$
 D_{+,\infty}(v)=
       \Delta_{h_+}\sum_{n\ge1}2^{-n}\Delta_G V_-(v+n)
                  +p_* C(v).
$$
Indeed the small-prime Euler product changes by
$-\mathbf1_{p\mid y} f(y)/p$ on entering $p$.
Both coprimality tests are fixed by $h_+$, and
$h_+/p=p_*P_0$. Commuting $\Delta_{h_+}$ with
$\Delta_{h_-}$ now gives the exact identity
$$
                 \mathcal Q(F)=\mathcal Q(W)\,
                                e(p_* \Delta_{h_-} C(x)).        \tag{3}
$$
We next prove
$$
       \mathbb E_d\left|
         \big\langle e(l p_* \Delta_{h_-} C(x))\big\rangle
                            \right|=o(1)                       \tag{4}
$$
for every fixed nonzero integer $l$.

## 3. Choosing the side and the old primes

Truncate $C$ at $m$ at cost $O_l(p_*P_0 2^{-m})=o(1)$
in the phase. The four lists in $\Delta_{h_-} C(v)$
have indices $(b,a)\in\{0,1\}^2$. Each has ten labels
$$
     v+b h_-+aG+n,\qquad 1\le n\le m,\qquad
                       p\mid v+b h_-+aG+n .
$$
Take old primes $w$ in the band
$$
                    e^{B^{.95}}< w< m^{.1}.
$$
The sum of reciprocals in the band is $\asymp\ln B$.
For each ordered pair of lists, a possible index
difference $e'=n'-n$ satisfies
$$
        (b'-b)h_-+(a'-a)G+e'\equiv0\pmod p,\qquad |e'|\le m .
$$
This gives a set of bounded size for all pairs together.
Discard divisors of nonzero members and nonzero
differences between members. Their reciprocal cost
is $o(1)$. No remaining $w$ permits two distinct
labels with the same $a$ to coincide modulo $w$.
Indeed $w\mid h_-$, and $e'=0$ with $b\ne b'$
is impossible modulo $p$. Across $a=0$ to $a'=1$
a coincidence requires $w\mid G+e'$ for at most one
of the possible $e'$.

Classify the remaining primes by this $e'$ or by
absence of a coincidence. Choose a class $\mathcal W$
of maximal reciprocal mass, so
$\sum_{w\in\mathcal W}1/w\asymp\ln B$. Set $\sigma=0$
if there is no coincidence or $e'\ge0$, and
$\sigma=G$ if $e'<0$.

At a target $v+\sigma+u$ on the list with $b=0$,
a divisibility by $w\in\mathcal W$ affects at most
one companion label, with index $u+|e'|$.
Its index $b'$ is unique by $p\nmid h_-$. If the
companion occurs, it is the same for every such $w$.
A companion at the same depth must have $b'=1$ by
$p\nmid G$, so both $a$ and $b$ change. It therefore
has the **same** sign in $\Delta_{h_-} C$.


## 4. The oscillating factor for a fixed step and cofactor

The function in (4), including the choice of $J$,
depends on $qd$ only modulo $\Pi_+$. Its outer absolute
value is nonnegative. For an upper bound we may therefore
replace $qd$ by a uniform unit $z\bmod\Pi_+$ at a bounded
factor cost. Indeed $q$ is invertible and Brun–Titchmarsh
bounds the number of primes $d$ per unit class by
$O(X/(qm\varphi(\Pi_+)))$, since
$\Pi_+=X^{.1/\ln2+o(1)}$.

Write $j=t+u$. The target condition is
$$
       2\mid t,\qquad t\equiv z+\sigma\pmod p,\qquad
       u\in\mathcal K_t=\mathcal K\cap[1-t,\min(L_+,L_-)-t].
$$
This uses that $G$ is even. Put $y=z-t+\sigma$.
For each even $t$ with $|t|\le m$ and $p\nmid t-\sigma$,
the congruence on $z$ costs $1/(p-1)$, after which
$y$ is odd, $p\mid y$, and its residues at odd primes
$w<p$ are independent and uniform except for the
excluded class $\sigma-t\bmod w$. By the triangle
inequality over $t$ and $|J|\gg R$, it suffices to show
$$
 \mathbb E_y\left|
       \frac1R\sum_{u\in\mathcal K_t}
           e(l p_*\Delta_{h_-} C(y-\sigma-u))\right|=o(1)       \tag{5}
$$
outside $o(m)$ exceptions in $t$.

### Forcing one old prime

Remove from $\mathcal W$ the primes dividing $t-\sigma$,
leaving $\mathcal W_t$. In the average over $|t|\le m$
the removed reciprocal mass is
$O(\sum_{w\in\mathcal W}(1/w+1/m)/w)=o(1)$.
Thus outside the allowed exceptions
$M=\sum_{w\in\mathcal W_t}1/(w-1)\asymp\ln B$.
Choose $w\in\mathcal W_t$ with probabilities $1/((w-1)M)$
and overwrite its residue to make $w\mid y$.
This changes the law of $y$ in total variation by $o(1)$.
The new density relative to the old is the number of
hits in $\mathcal W_t$ divided by $M$, and the old
number has mean $M$ and variance at most $M$.

Partition $\mathcal K_t$ into $O(1)$ intervals on each
of which all the relative indices $n-u$ in the four
lists are fixed. Indeed each possible relative index
comes from the congruence in §3 with the target and
enters or leaves only at a truncation endpoint.
On such an interval $\mathcal D$, at fixed original
residues of $y$, all the Euler products before the
change are independent of $u$. With probability $1-o(1)$
the chosen prime originally missed every label, by the
bound $40/(w-1)$. Apart from this exception the change
multiplies the summand in (5) by
$$
                         e(D_*2^{-u}/w)
$$
with $D_*$ independent of $w,u$. In absolute value
$D_*$ is $|l|p_*P_0$ times the absolute value of
$$
                   f(y)\ \pm 2^{-|e'|}f(y')                    \tag{6}
$$
when a companion $y'$ is present, and just the
first factor when absent. Here (6) uses the original
residues and a same-depth companion has a plus sign.

Except with probability $o(1)$ over those residues the
absolute value in (6) is at least $\exp(-B^{1.1})$.
Plus signs, single targets and $|e'|>B$ use
$f(y)\gg1/B$ by Mertens. For a minus sign with
$1\le|e'|\le B$, the expression is nonzero as in
[Entry Shift §4](paired-intact-entry-shift.md).
After canceling common odd prime supports, the largest
differing odd prime survives in one denominator since
every smaller prime contributes a smaller numerator.
For identical odd supports use oddness of $y$.
The logarithm of a common denominator in (6) has
expectation $O(B)$ since each other odd prime
$\ell<p$ hits a prescribed label with probability
at most $1/(\ell-1)$ and
$\sum_{\ell<p}(\ln\ell)/(\ell-1)=O(B)$. Apply Markov.

### Averaging over the target depth

For distinct $u,u'\in\mathcal D$ this gives
$$
             \ln |D_* (2^{-u}-2^{-u'})|\asymp R .
$$
For any real $Q$ with $\ln |Q|\asymp R$ we use
$$
       \sum_{\substack{e^{B^{.95}}<w<m^{.1}\\w\ \mathrm{prime}}}
                  \frac{e(Q/w)}{w-1}=o(1).                     \tag{7}
$$
Indeed [Suzuki, Lemma 7](https://arxiv.org/pdf/1811.02556v2#page=14)
with parameter 18 applies as in [Harmonics](paired-intact-harmonics.md).
On a dyadic piece of size $W$ the threshold holds
since $\ln W\gg B^{.95}$ while
$(\ln |Q|)^{2/3}(\ln\ln |Q|)^{1/3}\ll B^{.8}(\ln B)^{1/3}$.
Also $W/|Q|\le\exp(-\Omega(R))$.
Partial summation gives $O(R^{-13})$ per piece and
there are $O(B)$ pieces. Negative signs use conjugation.

With $a_u$ the original unit at the specified residues,
Cauchy bounds the square of the average over the
chosen prime of
$$
      \left|\frac1R\sum_{u\in\mathcal D}
                          a_u e(D_*2^{-u}/w)\right|
$$
by
$$
      \frac1M\sum_{\substack{e^{B^{.95}}<w<m^{.1}\\w\ \mathrm{prime}}}
          \frac1{w-1}
          \left|\frac1R\sum_{u\in\mathcal D}
                            a_u e(D_*2^{-u}/w)\right|^2 .
$$
We have extended the nonnegative sum to the entire
band. The diagonal costs $O(1/R)$ and (7) gives
$o(1)$ for the off-diagonal. Sum over the bounded
partition and undo the change of measure to obtain
(5), proving (4).


## 5. Omission laws on the same intervals of depths

For each of the four $W_{s,y}$ at $k_s=L_s$ and
each fixed integer $l\ne0$ we prove
$$
           \mathbb E_d|\langle W_{s,y}^l\rangle-\rho|=o(1).
                                                                    \tag{8}
$$
Write $y=qd-j+\delta$ for the indicated translation.
Set
$$
        Y_s=X2^{-L_s}\asymp m e^{\sqrt B/4},\qquad
        U=m e^{2\sqrt B},\qquad K=\lceil3\sqrt B/\ln2\rceil .
$$
We will also use
$$
  \mathbb E_d\left\langle
       |e(2^{-L_s} V_s(qd-j+c+L_s+1))-1|
                           \right\rangle=o(1)                    \tag{9}
$$
for any prescribed column offset $0\le c\le .2X$.

### Preliminary estimates

For each $j$, membership in $J$ uses $O(R)$ classes
of $d\bmod 2p$. For a prime $m_s/10<\ell\le m^6$,
$\ell\ne p,q$, divisibility of $qd-j+c+n$ by $\ell$
has probability $O(1/\ell)$ under the joint law of
prime $d$ and uniform $j\in J$. Indeed apply
Brun–Titchmarsh in the combined classes, with no
primes in nonunit classes, then sum over $j\le m$
and divide by $|J|\gg R$. Two distinct such primes
cost $O(1/(\ell\ell'))$ jointly. A hit by $p$ or $q$
at a given slot costs $O(1/R)$ since it fixes $j$
modulo that prime.

The probability of any hit from $(m_s/10,U]$
at one slot is thus $O(1/\sqrt B+1/R)$.
Primes above $U$ through $m^6$ contribute
$O(Y_s/(U\ln U))$ in mean absolute turn by
[Disjoint (4)](paired-disjoint.md), and larger
primes cost $O(Y_s m^{-5})$ deterministically.
This proves (9), also with $L_s+1$ changed by
a bounded integer and a bounded multiplier in
the phase.

For (8) partition $qd$ into blocks of length
$S=\lfloor X^{.95}\rfloor$, with $x_0$ the left
endpoint. We may extend the two end blocks to full
length in upper bounds. Put
$$
  \begin{gathered}
   n_{u,v,a}=qd-j+\delta+u h_s+vG+L_s+a,
       \quad u,v\in\{0,1\},\qquad
   f_s(n)=\prod_{\ell\mid\Pi_s,\ \ell\mid n}(1-1/\ell),\\
   c_{v,a,j}=\frac{x_0+\delta+vG}{X}f_s(n_{u,v,a}).
  \end{gathered}
$$
The coefficient is independent of $u$ and fixed given
the block, $j$ and $d\bmod\Pi_+$. It lies between
$c_0/B$ and an absolute constant for some $c_0>0$.
Replace $W_{s,y}^l$ at each $j$ by
$$
      w_j(d)=e\left(-l\sum_{u,v}\sum_{a=1}^K
        (-1)^{u+v} c_{v,a,j}Y_s2^{-a}
          \sum_{\substack{mB^2<\ell\le U\\\ell\mid n_{u,v,a}}}
                                          \frac1\ell\right).
$$
The expected absolute error tends to zero.
For the first $K$ slots primes from $(m_s/10,mB^2]$
cost $O(K(\ln B)/B+K/R)$ in occurrence probability
by Mertens. Primes above $U$ cost the same order in
turn as in (9) by geometric decay. All subsequent
slots through $3m$ cost $O_l(Y_s2^{-K}/m)$ in mean
turn by Disjoint (4), including $p,q$ at their full
reciprocal bounds. The remaining infinite tail is
negligible by $V_s(n)\le n$. Use Disjoint (2)
to linearize the retained Euler product as in
[Poisson §2](paired-poisson.md). The coprimality
correction cancels in $u$, the pair error costs
$O_l(Y_s(\sum_{\ell>m/10}\ell^{-2})^2)=o(1)$,
and freezing $n_{u,v,a}/X$ at $(x_0+\delta+vG)/X$
costs $O_l(Y_s B S/X)=o(1)$.

### Conditional model and variance

Fix the block and a unit residue $d\bmod\Pi_+$,
so $J$ is fixed. Model the residues of $d$ at
the primes $mB^2<\ell\le U$ by independent
uniform choices. The model means $b_j=\mathbb E w_j$
satisfy $b_j=\rho+o(1)$ uniformly, by
[Poisson §§3–4](paired-poisson.md).
Indeed the $4K$ labels at each $j$ are distinct by
legality, with $O(K)$ distinct nonzero differences
between distinct labels, each $O(X)$ in size.
Discarding divisors of these differences costs
$O(K^2/B^3)$ in occurrence probability. Elsewhere
the labels are disjoint at a given prime since
$q$ is invertible. The calculation of Poisson (8)–(9)
applies with coefficients $c_{v,a,j}$ and
$\ln(|l|Y_s/(m_s/10))=\sqrt B/4+O_l(1)$.
All slots beyond $K$ are past the transition.

Consider $Z=|J|^{-1}\sum_{j\in J}(w_j-b_j)$.
Changing one prime residue affects at most $8K$
terms since $\ell>m$. All residues missing the
at most $4K|J|$ labels give the same value at that
prime. Thus the variance with respect to this one
variable, with all others fixed, is
$O((K/R)^2 KR/\ell)$. Summing by the
independent-variable variance inequality gives
$$
          \mathbb E|Z|^2\ll \frac{K^3}{R\sqrt B}
                                    \ll B/R=o(1).               \tag{10}
$$


### Transferring the variance to prime values of $d$

The conditioned cell has $A=(1+o(1))S/(q\Pi_+)\gg X^{.8}$
integer values of $d$. Use a one-root Selberg upper
square for primality of $d$ with divisors at most
$X^{.01}$. Sieve primes through $X^\alpha$ for
sufficiently small fixed $\alpha>0$, omitting prime
factors of $\Pi_+$ and the entire tested band
$(mB^2,U]$. In the progression parameter each remaining
prime forbids one residue. By the construction of
[Odd Valuations §1.1](odd-valuations.md) the square
has model mean $O(B/m)$ by Mertens, since
$\Pi_+/\varphi(\Pi_+)\asymp B$ and the band has
bounded reciprocal mass. Its weights on single
divisors $a$ have modulus at most $a$. Here the
construction is in the already conditioned
progression, with rounding accounted for below.

Multiply this nonnegative square by $|Z|^2$.
Each pair of sieve divisors restricts the progression
parameter to one class modulo their least common
multiple $b\le X^{.02}$. Since $b$ is prime to the
tested band the model moment there is unchanged.
For each joint moment of at most two factors
$w_j$ or their conjugates use the stopped expansion
of [Poisson (7)](paired-poisson.md) to degree
$\kappa=\lceil .1(\ln X)/B\rceil$. At each prime
the combined unit is one off at most $8K$ residues,
allowing coincident labels to be merged. The total
model probability summed over primes of these
exceptional residues is $O(1)$. Thus the factorial
error is $O(1)^\kappa/\kappa!=X^{-.1+o(1)}$ and
the CRT rounding error on a progression of length
$\asymp A/b$ is at most
$$
             O((2+32KU)^\kappa b/A)\le X^{-.68+o(1)}.
$$
Expanding the centered moment costs a bounded
absolute coefficient sum. The sum of absolute
products of sieve weights is $O(X^{.04})$, so
the total error after normalization by $A$,
including rounding the progression lengths, is
$O(X^{-.05})$. Using (10) gives in this cell
$$
          \sum_{d\ \mathrm{prime}} |Z|^2
              \ll A\big((B/m)(B/R)+X^{-.05}\big).
$$
Summing over $\varphi(\Pi_+)$ unit residues cancels
the factor $B$ in the sieve cost. The result is
$o(S/(qm))$ per block. Sum over blocks, divide by
the number of eligible primes $d$ and apply Cauchy.
Restoring the means and the preliminary approximations
proves (8).

## 6. From the comparison of products to individual harmonics

The cutoffs differ by at most one slot since
$X_+=X_-+1$ and $m_+=m_-+1$. For the remote cutoffs
the omission difference in $\mathcal Q(W)$ uses
the same eight columns on both scales after commuting
the two steps. A lone different slot costs $o(1)$
in mean chord distance by (9). In the common omitted
slots $V_+$ and $V_-$ agree except at multiples of
$p$. In the first $\lceil10 B\rceil$ such slots the
probability of any $p$ hit is $O(B/R)=o(1)$ by
the depth count in §5. The remaining tail costs
$O(Y_s2^{-10B})=o(1)$ by $V_s(n)\le n$.
For the reference cutoffs each omission unit is
$1+O(1/B)$ uniformly by [Disjoint (5)](paired-disjoint.md).
Together with (3)–(4) this proves (2).

For either cutoff each of the four units satisfies
$$
            \mathbb E_d\langle
                  |F_{s,y+1}-F_{s,y}^2|\rangle=o(1).
$$
Indeed their ratio is
$e(2^{-k_s}\Delta_{h_s}\Delta_G V_s(y+k_s+1))$.
Use (9) for the remote cutoff and the uniform bound
$V_s(n)\ll X/B$ at the reference cutoff in this range.
Advancing $x$ by one changes a depth average of bounded
functions of the four sites by $O(1/R)$ from endpoints
of the bounded number of intervals. Thus the joint
empirical law is invariant under simultaneous squaring
up to $o(1)$ in probability on each fixed Lipschitz test.

For a unit $U$ put $d_0(U)=1-\Re U$. For a pair
$U,V$ jointly invariant under squaring we have
$$
        \mathbb E d_0(U/V)\le\frac{11}{9}
                      \mathbb E(d_0(U)+d_0(V)).                 \tag{11}
$$
In fact the pointwise inequality
$$
 19(d_0(U)+d_0(V))+3(d_0(U^2)+d_0(V^2))
                        -19d_0(U/V)+d_0((U/V)^2)\ge0
$$
suffices. Write $U=\exp(\mathrm i u)$, $V=\exp(\mathrm i v)$,
$c=\cos((u-v)/2)$ and $z=\cos((u+v)/2)$, changing both
signs if necessary so $0\le c\le1$. Half the left side is
$$
              (6-12c^2)z^2-19cz+29c^2-4c^4 .
$$
For $c\le.45$ completing the square bounds this below
by $c^2(29-4c^2-361/(24-48c^2))\ge0$. For $c\ge.45$
its minimum over $[-1,1]$ occurs at $z=1$ by concavity
or $12-24c^2\le19c$. There the value is
$(1-c)(4c^3+4c^2-13c+6)$. With $a=c-3/4$
the cubic is $3/16-a/4+(13+4a)a^2>0$. This proves (11).

Apply (11) to the two pairs of readings and then
to their quotients, allowing the vanishing errors
of squaring. By (2),
$$
        1+o(1)=\langle d_0(\mathcal Q(F))\rangle
                    \le (11/9)^2 \sum_{s,y}
                           \langle d_0(F_{s,y})\rangle+o(1).
$$
This proves (1) using (8). The gap established here
is for the individual remote or reference units.
In the original signed reading the two complete factors
can have a common rotation, which cancels when
subtracting the reference.

## 7. Separation even after choosing a constant rotation

With an additional integer polynomial certificate one can
strengthen the first bound of (1) and obtain an absolute
value estimate. In the same probability sense, for either
choice of finite cutoffs,
$$
  \boxed{\displaystyle
    \frac14\sum_{s,y}\Re\langle F_{s,y}\rangle
         \le \frac{341}{441}+o(1),\qquad
    \min_{s,y}|\langle F_{s,y}\rangle|
         \le \frac{21}{\sqrt{641}}+o(1)<.82946.}               \tag{12}
$$
Thus for one individual remote reading the signed gap
exceeds $.0055$ even if the actual unit is multiplied by
any unit constant over the depths $j\in J$.
A reference depending on $j$ is still outside this result.

### A pointwise polynomial certificate

We improve $11/9$ in (11) to $21/20$. In the same
variables $c,z$ let $T_n$ denote the Chebyshev polynomial
$T_n(\cos t)=\cos(nt)$ and put
$$
 \begin{aligned}
      A_i&=1-T_{2^i}(c)T_{2^i}(z)
             =\tfrac12(d_0(U^{2^i})+d_0(V^{2^i})),\\
      B_i&=(1-T_{2^{i+1}}(c))/2
             =\tfrac12 d_0((U/V)^{2^i}).
 \end{aligned}
$$
The simultaneous change of signs of $c,z$ does not
change these expressions. On $[0,1]\times[-1,1]$ use
$$
 \begin{gathered}
  10500 A_0-10000 B_0+\sum_{i=1}^5
        \big(a_i(A_i-A_0)+b_i(B_i-B_0)\big)\ \ge\ 0,           \tag{13}\\
 (a_1,\ldots,a_5)=(3171,1937,883,386,192),\\
 (b_1,\ldots,b_5)=(-3137,-1855,-783,-307,-18).
 \end{gathered}
$$


Here is a finite integer check of (13). Run the
[verifier](experiments/paired_intact_crossed_steps.py)
with

    python3 -B experiments/paired_intact_crossed_steps.py

It certifies 69 rectangles, with maximum subdivision
depth 19. To explain the certificate, put $z=2w-1$.
Use the tensor product Bernstein basis of degrees 64
in $c$ and 32 in $w$. For powers on the unit interval,
the coefficient of $x^j$ at index $k$ of degree $n$
is $\binom{k}{j}/\binom{n}{j}$, interpreted as zero
for $k<j$, by the binomial identity. Multiply coefficients
in that variable by $n!$ for integrality. The verifier
uses $T_{2n}=2T_n^2-1$ and forms all tensor coefficients
of (13) with the common factor $2\cdot64!\cdot32!$.

If every coefficient is nonnegative, the polynomial is
nonnegative on the rectangle by nonnegativity of the
Bernstein basis. Otherwise bisect one variable at its
midpoint, alternating variables starting with $w$.
The two new lists of coefficients in one variable
are the left and reversed right edges of the triangle of
successive adjacent averages, by the Bernstein subdivision
identity. Equivalently, on the left half the new entry
at index $k$ is the mean of the original entries with
index distributed as $\mathrm{Binomial}(k,1/2)$, obtained
by substituting $x/2$ in the basis. The right half follows
by reflection. The code uses sums and powers of two
to clear denominators at each subdivision, and fails if
any rectangle at depth 19 remains uncertified.

Averaging (13) under simultaneous squaring gives the
claimed improvement to (11). Only finitely many powers
are used so the proof in §6 still applies with vanishing
errors. Applying the new inequality twice gives the
first bound in (12) since $1-1/(4(21/20)^2)=341/441$.
Finally write $\mu=\langle F_{s,y}\rangle$. Squaring
invariance and the variance identity give
$$
   |\mu-\mu^2|\le\langle|F_{s,y}-\mu|^2\rangle+o(1)
                     =1-|\mu|^2+o(1),
   \qquad |\mu|^2(3-2\Re\mu)\le1+o(1).
$$
Take a reading with smallest real part of its mean.
This proves the second bound in (12).
