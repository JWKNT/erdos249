# Two positions with a strict drop, exact recovery and odd pairing

Here is an unconditional argument for the **two-position pattern**.
The coefficients are $+1,-1$. We use Chen's sieve and a family of
small multipliers with the same totient. This gives enough exact
matches that we can discard every match in which the first
increments agree to too many binary digits. A separate estimate
on the real tails makes the two outer levels visible.

This is a working proof of an intermediate statement for Erdős #249.
The [stronger endpoint estimate](chen-precision.md) saves more than
every fixed power of $\ln X$. Its upper bound still grows.

## 1. Result

Write
$$
 a_i=\varphi(i)/2,\quad P_2=0,\quad P_i=2P_{i-1}+a_i\ (i\ge3),
 \quad s_i=\sum_{h\ge1}2^{-h}a_{i+h},\quad W(n)=2a_n+a_{n+1}.
$$
For $n>v$ let $\Delta f_j=f_{n+j}-f_{v+j}$,
$M_j=1+v_2(\Delta P_j)$ and $e_j=\Delta s_j/2^{M_j}$.
Put $L=\ln X$, $B=\ln L$, $R=X/L^{1/24}$.

At every sufficiently large scale $X$ there are at least
$X/L^{34/7+o(1)}$ disjoint pairs of centers in $[2.4X,2.7X]$
satisfying
$$
 \begin{gathered}
 0<n-v\le R,\qquad W(n)=W(v),\qquad
        \Delta a_0\ne0,\quad \Delta a_1=-2\Delta a_0,\\
 (2-o(1))B\le M_{-1}\le 3R,\qquad
 M_0\le (1/3+o(1))B,\qquad M_1=M_{-1}+2,\\
 \Delta P_1=4\Delta P_{-1},\qquad
 \Delta s_1=4\Delta s_{-1},\qquad e_1=e_{-1},\\
 X\exp(-3L^{1/5})<|\Delta s_1|\le R,\qquad
 |\Delta a_0|\le R,\qquad |\Delta s_0|\le 2R .
 \end{gathered}                                                   \tag{1}
$$
In fact $M_0$ also tends to infinity. For every pair there
are $\gg X/L$ integers $K\in[X,1.03X]$ with odd current pairing
$$
           a_{n-1-K}-a_{v-1-K}\equiv1\pmod2.
$$
At the **same two positions** and depths $K,K+1,K+2$ all
three levels are visible midpoints. At each of $\gg X/L$
common depths one can retain at least $X/L^{41/7+o(1)}$ disjoint
pairs. The pairs may depend on the common depth.

The exact match implies both factors of four by the recurrences.
If $v_2(\Delta a_0)<v_2(\Delta P_{-1})$, then
$\Delta P_0=2\Delta P_{-1}+\Delta a_0$ gives the strict drop.
Thus it suffices to make the entering prefixes highly divisible,
keep a nonzero low bit in the first difference, and control
visibility.

## 2. Many prime and almost-prime blocks

Set $Y=L^5$. Take the [product family](chen-collision.md#1-the-product-family)
of $N=Y^{5/7+o(1)}$ odd integers $c$, all with
$$
    \varphi(c)=F=Y^{1+o(1)},\qquad v_2(F)=o(B).
$$
It uses [Lichtman's Theorem 1.1](https://arxiv.org/pdf/2211.09641#page=1)
with $15/(32\sqrt{\mathrm e})<\beta<2/7$. The stronger smooth
shifted-prime hypothesis used in some other notes is unnecessary here.
There are $\gg N^2$ choices of coprime $c,d$ with $c$ a member and
$d$ twice a member. Thus $\varphi(d)=F$ as well. Uniformly,
$c/F=1+o(1)$ and $d/F=2+o(1)$ by the small reciprocal sum of
the prime factors of each odd product. Also $v_2(F)\to\infty$
since the number of distinct odd prime factors tends to infinity.

Fix such a choice. By the [uniform Chen estimate](chen-uniform.md)
applied with scale $2X$ we get $\gg X/(cdL^2)$ integers
$n\in[2.4X,2.7X]$ of the form
$$
                  n=cp,\qquad n+1=d\ell q,                      \tag{2}
$$
where $p,q$ are prime and $\ell=1$ or $\ell<q$ is a prime above
$X^{.09}$. In either case $q>X^{.09}$.

We may restrict $\ell\le X^{1/2-\delta}$ for a sufficiently
small fixed $0<\delta<.01$. Indeed in the discarded range
$\ell\le\sqrt{(2.7X+1)/d}$, and the solutions of $cp+1=d\ell q$
have steps $d\ell,c$ and determinant of absolute value one in
the two prime forms. The [upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
bounds their number by
$$
                    \ll X/(cd\ell L^2).
$$
Here the parameter interval has length $\gg X^{.49}$ and the
product of local losses is bounded absolutely, since the only
exceptional primes divide $2cd\ell$ and
$\prod_{r\mid 2cd\ell}(1-1/r)^{-1}=O(1)$ over prime $r$.
The reciprocal sum of the discarded primes $\ell$ is
$O(\delta)+o(1)$ by Mertens. This proves the restriction.
In particular $q>X^{1/2+\delta-o(1)}$.

Each $n$ determines its representation, since the parts supported
on primes below $X^{.05}$ of $n,n+1$ are exactly $c,d$ and we
ordered the remaining primes. Thus the supply has size at least
$$
                \frac{X N^2}{Y^2L^{2+o(1)}}
                      = X L^{-34/7+o(1)}.                       \tag{3}
$$
With $b=\varphi(\ell)$ and $T=2p+b(q-1)$, multiplicativity gives
$$
               a_n=F(p-1)/2,\qquad W(n)=F(T-2)/2 .
$$
There are at most $O(X/F)=X L^{-5+o(1)}$ possible weighted sums.
The surplus over this count in (3) is a factor $L^{1/7+o(1)}$.

## 3. Keeping the entering prefixes divisible

Put $r_0=\lfloor2B-B^{4/5}\rfloor$. Uniformly for each $c,d$
we may discard $o(X/(cdL^2))$ candidates to ensure
$$
                         2^{r_0}\mid P_{n-1}.                    \tag{4}
$$
Here are details accounting for the sparse sample in (2).

Use the integral parameter $t$ of [the Chen estimate](chen-uniform.md#1-linear-forms-and-local-densities),
with $p=P(t)$ and $(n+1)/d=W(t)$ in the local notation of that
note. The interval of parameters has length $\asymp X/(cd)$.
Fix $1\le j\le r_0$. At a prime
$$
                     L^{20}<h\le Z=X^{1/B^4}
$$
the three divisibility tests on $n,n+1,n-j$ specify three
distinct residues of $t$ since $h\nmid cd$ and $j+1<h$.
The first two outcomes are forbidden in (2).

For these primes we may use independent uniform residues, with
additive error $o(L^{-10})$ in probability for any event of
the records of the three tests. In fact use the [record
comparison](chen-tail.md#2-independence-with-a-sufficiently-small-error)
with mean number of nonempty records $O(B)$, truncation
$m=\lceil B^2\rceil$ and at most three nonempty residues.
The factorial tail and total Bonferroni error are
$\exp(-\Omega(B^2\ln B))$. The total rounding cost is
$O(Z^{2m}6^{2m}cd/X)=X^{-1+o(1)}$.

The model probability of avoiding the first two tests throughout
is $O(B^{10}/L^2)$ by Mertens. Conditional on this event the
third tests are independent with probabilities $1/(h-2)$.
Let $V$ sum $v_2(h-1)$ over the third hits. By the
[prime sum estimates](prime-poisson.md#1-weighted-prime-sums)
its mean is $2B+O(\ln B)$ and the sum of the second moments
of the summands is $O(B)$. Indeed $\ln\ln Z=B-4\ln B$,
and changing the reciprocal weights from $1/(h-1)$ to
$1/(h-2)$ costs $O(1)$ even with squared marks.
Using $e^{-u}\le 1-u+u^2/2$ for $u\ge0$ and the exponential
Markov bound with parameter a sufficiently small constant times
$B^{-1/5}$ gives
$$
      \Pr(V<r_0+1\mid\text{first two tests avoided})
                         \le\exp(-\Omega(B^{3/5})).
$$
Since $v_2(\varphi(n-j))\ge V$, the union bound over $j$
leaves $2^{r_0}\mid a_{n-j}$ for all the indicated predecessors
apart from the claimed exceptional set. The prefix recurrence
gives (4).

## 4. Removing every bad match

Put $k=\lfloor B/3\rfloor$. By the [collision estimate](chen-collision.md),
the number of ordered pairs of distinct centers with $W(n)=W(v)$
and $p\equiv p'\bmod 2^k$ is at most
$$
       \frac{X N^4 L^{o(1)}}{Y^3 L^4 2^k}(1+L/N^2)
       = X L^{-33/7-(\ln 2)/3+o(1)}=o(XL^{-34/7-o(1)}),        \tag{5}
$$
since $(\ln 2)/3>1/7$. Delete both endpoints of each such pair.
This leaves the lower bound (3). Now **every** remaining
match of distinct centers has
$$
  0\ne\Delta a_0=F(p-p')/2,\qquad
  1+v_2(\Delta a_0)=v_2(F)+v_2(p-p')\le (1/3+o(1))B .
$$
This is below $r_0$, so (4) gives the strict drop, with
$M_0=1+v_2(\Delta a_0)\to\infty$.

Also delete the endpoints of matches with
$|\Delta s_1|\le X\exp(-3L^{1/5})$. To see the cost, fix
$c,d,\ell,c',d',\ell'$. By [the progression calculation](chen-collision.md#3-four-distinct-forms-and-the-step-of-the-progression)
the common integer $T$ ranges in an arithmetic progression
of step $HH'/g$ where
$$
 H=2d\ell+c\varphi(\ell),\qquad
 H'=2d'\ell'+c'\varphi(\ell'),\qquad g=(H,H').
$$
We omit inconsistent choices and those admitting no nondiagonal
prime solution. Without testing primality, the centers are
integral affine functions of the progression index, with positive
slopes and polynomially bounded coefficients on choosing the
first positive $T$ as origin. They are distinct as functions.
The condition that both centers belong to $[2.4X,2.7X]$ cuts
out one interval.

There are at most $X^{1-2\delta+o(1)}$ choices of the six
parameters. Intervals of length below $X^\delta$ therefore
cost at most $X^{1-\delta+o(1)}$ in total. For the rest
the [tail estimate](chen-tail.md), including its equal-slope
version, saves a factor $\exp(-c_*L^{1/5})$ on each interval.
The total length before this saving is at most $XL^{O(1)}$.
Indeed each length is
$O(1+XY^{-3+o(1)}g/(\ell\ell'))$ and Sections 5–7 of the
[collision estimate](chen-collision.md#5-at-least-one-active-slot-and-nonzero-determinant)
at $k=0$ give
$$
          \sum\frac g{\ell\ell'}\le L^{o(1)}(N^4+LN^2)
$$
over the admitted parameter choices. Thus the second deletion
also costs less than any fixed inverse power of $L$ times $X$.

## 5. Pairing and visibility

Group the remaining centers by $W(n)$ and by intervals of
length $R$ for each of $n,a_n,s_{n+1}$. These three quantities
are $O(X)$, so the total number of keys is at most
$$
                 X L^{-5+3/24+o(1)}=o(XL^{-34/7-o(1)}) ,
$$
since $3/24<1/7$. Make arbitrary disjoint pairs inside each
key, losing at most one center per key. This gives the required
count, the gap bound and the two upper bounds on
$|\Delta a_0|,|\Delta s_1|$. The real recurrence gives
$\Delta s_0=\Delta s_1/2-\Delta a_0$.

It remains to cap the entering level. For each interval of
length $R$ used for $n$, call a pair in that interval hidden if
$M_{-1}>\lfloor3R\rfloor=:H_0$. Write $d_*=n-v$ and
$t=\Delta s_{-1}=\Delta s_1/4$. Since
$P_i+s_i=2^{i-1}(S-3/4)$, a hidden pair gives
$$
 S-3/4=\frac{z}{2^{v-2-H_0}(2^{d_*}-1)}
           +\frac{t}{2^{v-2}(2^{d_*}-1)},\qquad z\in\mathbb Z. \tag{6}
$$
For any two hidden pairs in that interval the first fractions
are equal. Otherwise their difference is at least the reciprocal
of
$$
      2^{\max(v,v')-2-H_0}(2^{d_*}-1)(2^{d_*'}-1).
$$
Multiplying the sum of absolute errors by this number gives
$O(X2^{2R-H_0})=o(1)$ since both gaps and $|v-v'|$ are at most
$R$. This is the [two-approximant argument](smooth-visibility.md#3-large-entering-levels-must-be-far-apart).

It follows from (6) that if $n'>n$ then
$$
            |t'|=2^{n'-n}\frac{1-2^{-d_*'}}{1-2^{-d_*}}|t|
                       \ge 2^{n'-n-1}|t| .
$$
The second deletion in Section 4 ensured $|t|>X\exp(-3L^{1/5})/4$,
while $|t'|\ll X$. Thus all larger centers of hidden pairs in
the interval lie in a span $O(L^{1/5})$. Disjointness bounds
their number by $O(1+L^{1/5})$ per interval. Discard them.
There are only $O(L^{1/24})$ intervals, so (3) survives.
All claims in (1) follow.

## 6. Returning to the two columns

Fix one of the pairs. At depth $K$ take the two positions
$u=n-1-K$, $w=v-1-K$, with signs $+1,-1$. For
$X\le K\le1.03X$, both are legal at depths $K,K+1,K+2$.
By the [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
there are $\gg X/L$ choices of $K$ with $u$ prime congruent to
$3\bmod4$ and $a_w$ even. The current pairing is odd.
At depth $D=K+1+j$, $-1\le j\le1$, the signed finite column sum
is
$$
  \sum_{h=1}^D2^{D-h}(a_{u+h}-a_{w+h})
       =\Delta P_j-2^D(P_u-P_w)
       \equiv2^{M_j-1}\pmod{2^{M_j}},
$$
since $M_j\le3R+2<D$ eventually. Counting incidences between
disjoint pairs and good depths gives the common-depth bound
in Section 1.

Finally the endpoint estimate is
$$
           |e_{-1}|=|e_1|\ll X/L^{1/24+2\ln 2-o(1)} .
$$
If $S$ is rational with odd denominator part $q$, the
identity used in (6) gives
$q\Delta s_j\equiv-q\Delta P_j\bmod 2^{M_j}$ at every visible
slot for large $X$. Hence $|e_j|\ge1/(2q)$. To contradict this
we would still need normalized errors tending to zero. The upper
bound above is too large for that conclusion.

## 7. Finite examples

The [verifier](experiments/adjacent/returns/chen.py) checks seven
illustrations of the multiplicative identity and strict return,
including both prime and semiprime cofactors. It uses trial division,
exact low prefix bits and rational intervals for the tails. These
examples illustrate the algebra independently of the asymptotic
parameter choices.

A small example comes from $t=53$. Put
$$
 q=6t-1,\qquad n=36t-7=1901,\qquad v=34t-1=1801 .
$$
All four of $t,q,n,v$ are prime. Since $n+1=6q$ and $v+1=34t$,
multiplicativity gives
$$
 W(n)=7q-3=42t-10=W(v)=2216.
$$
The half-totients at the two centers are $950,900$ and those
one step later are $316,416$. Thus $\Delta a_0=50$ and
$\Delta a_1=-100$. Reading the three preceding half-totients gives
$$
 \Delta P_{-1}\equiv(360-240)+2(630-768)+4(432-420)
                         \equiv4\pmod 8 .
$$
The levels are therefore **$3,2,5$**. At depth $K=726$ the
current positions $1174,1074$ have half-totients $293,178$,
so the pairing is $115$, odd. Even four terms of each exit
tail, bounding the rest by $a_i\le i/2$, give
$61\le\Delta s_1\le1417/8$.

The strict drop has a simple sufficient condition in this family.
For any positive $t\equiv53\pmod{5140}$ making all four forms
prime, the same identity of weights holds and
$\Delta a_0=t-3\equiv2\bmod4$. Now $20\mid n-1$ and $8\mid v-1$,
so $4$ divides both preceding half-totients. For the second
divisibility use $v-1>8$, so it has either an odd prime factor
or a further factor of two. Also $257\mid v-2$, and
$n-2=9(4t-1)$ with $3\nmid4t-1$ since primality of $v$ forces
$t\equiv2\bmod3$. Thus $a_{v-2},a_{n-2}$ are both even.
It follows that $4\mid\Delta P_{-1}$, enough for a strict drop.
The translated-prime argument applies to any sufficiently large
such pair with $X=14t$. This calculation gives no infinitude result for those
four prime forms. The proof in Sections 2–6 uses varying
multipliers and avoids a simultaneous primality conjecture.

For a larger example $n=147036785$, $v=146152265$ have
$$
 \begin{aligned}
 n&=35\cdot4201051,& n+1&=78\cdot29\cdot65003,\\
 v&=35\cdot4175779,& v+1&=78\cdot797\cdot2351.
 \end{aligned}
$$
Here $\varphi(35)=\varphi(78)=24$. Both weighted sums are
$122665872$ and the increments are $303264,-606528$.
At $K=58460921$ the two positions $88575863,87691343$ give
odd pairing and the levels are $9,6,11$.

Run from the repository root with

```sh
python3 -B experiments/adjacent/returns/chen.py
```
