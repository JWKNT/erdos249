# A power of three in the forward totient

The [three-neighbor argument](three-neighbors.md#1-the-three-integers)
needs three integers with both a large common divisor and a large
least common multiple. We can increase the height saving by
putting a large power of three into the forward integer while
keeping the other two prime to three. The cost compared with the
[first construction](three-neighbor-primes.md) is a longer gap.

Write $L=\ln X$, $V=\ln L$. Take $I=(x,x+J]\subset[2.4X,2.7X]$,
$$
  e^{4L/V}\le Y\le X^{1/19},\qquad J\ge XY^{-1/2},\qquad
                 Y^{7.75}X/J\le X^{0.4125}.
$$
These include $Y=X^{1/20}$ with $J=X^{39/40}$ and
$Y=X^{1/19}$ with $J\ge X Y^{-0.08}$.

**Proposition.** For all sufficiently large $X$ there are
$\gg JY^{-5.5}L^{-5}$ primes $p\in I$ with $p\equiv3\pmod8$
such that $a_{p-1},a_{p-2},a_{p+1}$ are even, where
$a_i=\varphi(i)/2$. With $a=a_p=(p-1)/2$ and
$$
       W_1=a,\qquad W_2=a+\varphi(a),\qquad W_f=\varphi(a+1)
$$
we have
$$
  \gcd(W_1,W_2,W_f)\ge Y^{1.1},\qquad
  \operatorname{lcm}(W_1,W_2,W_f)\gg X^2Y^{2.2}.                \tag{1}
$$
Moreover some interval of at most
$H=\lceil Y^{5.5}\exp(3L/V)\rceil$ consecutive integers in $I$
contains at least $\exp(2.9L/V)$ of these primes whose $a$ values
are pairwise coprime.

## 1. The congruences

Let $P$ be the least power of three at least $Y^{3.3}$. Take
two primes $d,\ell$ with
$$
  Y^{1.1}\le d<2Y^{1.1},\quad d\equiv1\pmod3,\qquad
  Y^{2.25}\le\ell<2Y^{2.25},\quad \ell\equiv1\pmod d.
$$
Impose the unit class
$$
       p\equiv3\pmod8,\qquad p\equiv1\pmod{d^2},\qquad
       p\equiv-1\pmod{P\ell}.                                  \tag{2}
$$
Thus $a=d^2v$ and $P\ell\mid a+1$. In particular
$d(d-1)\mid\varphi(a)$, so $d\mid W_1,W_2$ and
$W_1\equiv W_2\equiv-1\pmod3$. Also
$(P/3)(\ell-1)\mid W_f$, giving $d\mid W_f$.
Once we have $(a,\varphi(a))=d$, it follows that
$$
 \operatorname{lcm}(W_1,W_2,W_f)
    \ge \frac{W_1 W_2}{d}\frac P3
    \gg X^2 Y^{3.3-1.1}.
$$
This is the full gain required in (1).

## 2. Counting the prime centers

There are $\gg Y^{1.1}/L$ choices of $d$ each admitting
$\gg Y^{1.15}/L$ choices of $\ell$. Indeed use the prime number
theorem modulo three for $d$ and
[Bombieri–Vinogradov, Akbary and Hambrook, Corollary 1.4](https://arxiv.org/pdf/1309.2730#page=3)
for $\ell$. At both endpoints of the latter range take
modulus bound $2Y^{1.1}$ and least prime factor cutoff
$Y^{1.1}/2$. Since $1.1/2.25<1/2$, the sum of errors saves a
power of $Y$ relative to $Y^{2.25}$. Hence all but
$o(Y^{1.1}/\ln Y)$ of the primes $d$ have the stated supply.

We use the [prime estimate outside exceptional conductors](experiments/pair_translation/README.md#1-short-intervals-outside-exceptional-conductors)
with exponent $0.413<5/12$ and logarithmic saving $12$.
It gives a list of at most $L^C$ conductors $e\le X^3$.
For every unit class $u\bmod m$ with $m\ge2$ and
$mX/J\le X^{0.413}$,
$$
       \frac{\varphi(m)}J
        \sum_{\substack{p\in I\ \mathrm{prime}\\p\equiv u\bmod m}}
        \ln p=1+O(L^{-12})                                     \tag{3}
$$
unless some listed $e$ divides $m$. The **radical** of every
listed $e$ exceeds $L^{4C+50}$ for large $X$. This form matters
because our modulus has a large power of three. Delete from
both prime ranges every divisor of a listed conductor, at
cost $O(L^{C+1})$ primes, preserving the preceding lower bounds.

Fix a surviving $d,\ell$. Use
$$
 R=8d^2P\ell\asymp Y^{7.75},\quad
 B=\lceil e^{3.3L/V}\rceil,\qquad Z=(B+1)^{21/10}.
$$
For squarefree $l\le Z$ coprime to $R$, let $S_l$ be
$\varphi(R)/J$ times the sum of $\ln p$ over primes in $I$
satisfying (2) and $p\equiv1\pmod l$. Then
$$
          \sum_l \left|S_l-\frac1{\varphi(l)}\right|\ll L^{-4}. \tag{4}
$$
In fact $RZX/J\le X^{0.4125+o(1)}$, so (3) applies outside
the exceptions, at total cost $O(L^{-11})$ by
$\sum_{l\le Z}1/\varphi(l)\ll L$. If $e\mid Rl$ then
$b_e=e/(e,R)$ divides $l$ and $b_e\ge\operatorname{rad}(e)/6$
by our deletions. Counting integers gives $S_l\ll L/\varphi(l)$
since $Rl=o(J)$. The contribution over multiples of $b_e$
is $O(L^2/\varphi(b_e))$ by
$\varphi(uv)\ge\varphi(u)\varphi(v)$. Use
$\varphi(b_e)\gg\sqrt{b_e}$ and sum over the list to prove (4).

Sift out $p\equiv1\pmod r$ at all primes $r\le B$ outside
$R$. The [lower linear sieve, Theorem 2 and (13)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)
has positive lower factor at parameter $21/10$. The base mass
is one and the local densities are $1/(r-1)$, with error (4).
As in [the earlier sieve](three-neighbor-primes.md#2-factoring-the-predecessor),
one may insert independent artificial exclusions of probability
$1/r$ at the omitted primes dividing $R$ to make the densities
$1/r+O(1/r^2)$ everywhere. This multiplies each error by
$1/e'$ for extra squarefree $e'\mid R$, a bounded cost in total.
The survival product is $\gg1/L$ by Mertens' theorem.
Removing the logarithmic weights gives $\gg J/(RL^2)$ primes.

Remove $d^3\mid a$, costing $O(J/(Rd)+1)$ integers. We have
$(d,v)=1$, and every prime divisor of $v$ exceeds $B$.
Indeed $a$ is odd and prime to $P\ell$, and $d>B$.

## 3. Ensuring the exact gcd

Put $M=P\ell\asymp Y^{5.55}$, $U=2X/d^2$ and $U'=J/(2d^2)$.
The candidates $v\le U$ are in an interval of length $U'$
and the unit class $d^2v\equiv-1\pmod M$. We have
$\gg U'/(ML^2)$ candidates. We need to exclude
$d\mid\varphi(v)$ and any prime $t\mid v$ dividing
$(d-1)\varphi(v)$. This suffices since
$\varphi(a)=d(d-1)\varphi(v)$.

* For $t\mid(v,d-1)$ the count is $O(U'L/(BM)+L)$ by CRT, since
  $t>B$ and there are $O(L)$ such primes. Some $t^2\mid v$
  with $t>B$ costs $O(U'/(BM)+\sqrt U)$. Throughout these
  counts any factor of $v$ meeting $M$ is impossible.
* If $d\mid\varphi(v)$ then some prime $r\mid v$ satisfies
  $r\equiv1\pmod d$ since $d\nmid v$. For $r\le Y^7$ sum
  $O(U'/(rM)+1)$ by CRT. For $r>Y^7$ write $v=rw$ with
  $w\le U/Y^7$. At each $w$ count $r$ in a single class
  modulo $dM$ in an interval of length $U'/w$. The two
  ranges together cost $O(U'L/(dM)+Y^7+U/Y^7)$.
* It remains to exclude distinct primes $t,r\mid v$ with
  $t>B$ and $r\equiv1\pmod t$. For $t>Y^7$ ignore all
  other restrictions and sum $U/(tr)$, giving $O(UL/Y^7)$
  since $\sum_{1<r\le U,\ r\equiv1\bmod t}1/r\ll L/t$.
  For $t,r\le Y^7$ sum $O(U'/(trM)+1)$ by CRT. This costs
  $O(U'L/(BM)+Y^7 L)$ since each $r$ has only $O(L)$ possible
  $t\mid r-1$. For $t\le Y^7<r$ write $v=trw$. Counting
  $r$ at fixed $t,w$ in one class modulo $tM$ gives
  $O(U'/(t^2wM)+1)$. Summing over $w\le U/(tY^7)$ and
  $B<t\le Y^7$ gives $O(U'L/(BM)+UL/Y^7)$.

These counts are $o(U'/(ML^2))$ since $U\gg Y^{16.8}$,
$U'/M\gg U Y^{-6.05}$ and $L=B^{o(1)}=Y^{o(1)}$.

We now have (1). The half-totient at $p-1$ is even since
$v>1$ and $a$ has two distinct odd prime factors. At $p+1$
it is even since $4\ell\mid p+1$. If $a_{p-2}$ is odd, the
odd integer $p-2\equiv1\pmod4$ must be a square, since it
must be a power of a prime congruent to three modulo four.
Discard the $O(\sqrt X)$ corresponding primes. Each prime
has $O(L)$ representations because $d=(a,\varphi(a))$ is
determined and $\ell\mid a+1$. Thus the square deletion costs $O(\sqrt X L)$ representations.
Summing over $d,\ell$ gives
$\gg JY^{-5.5}L^{-4}$ representations even after this deletion,
as $JY^{-5.5}\ge XY^{-6}\gg X^{13/19}$. This proves the
claimed count of distinct primes.

## 4. Selecting a cluster

We exclude close pairs that could share a factor of their
$a$ values. Write $h=p'-p$ for two different represented primes
with $0<|h|\le H$. They satisfy $P\mid h$ and
$H\le 2Y^{6.25}$. All counts below are upper bounds on pairs
of representations. We ignore the factor eight in their moduli.

* For equal $d$ and equal $\ell$ the distance is at least
  $d^2P\ell>H$, which is impossible. For equal $d$ and
  different $\ell,\ell'$ there are $O(Y^{1.1+2(1.15)})$
  auxiliary choices by counting the progression $1\bmod d$.
  We have $Pd^2\mid h$. At fixed choices and $h$ there
  is at most one class of $p$ modulo $Pd^2\ell\ell'\asymp Y^{10}$.
  This costs
  $$
                 \ll Y^{3.4}(H/Y^{5.5})JY^{-10}
                    = JH Y^{-12.1}.
  $$
* For equal $\ell$ and different $d,d'$ there are
  $O(Y^{2.25}L^2)$ choices since $d,d'\mid\ell-1$.
  Now $P\ell\mid h$, and the modulus $Pd^2(d')^2\ell$
  is of order $Y^{9.95}$. The cost is
  $O(JH L^2 Y^{-13.25})$.
* With $d\ne d'$ and $\ell\ne\ell'$ there are
  $O(Y^{2(1.1+1.15)})=O(Y^{4.5})$ auxiliary choices.
  If $d\mid v'$ or $d'\mid v$ then $Pd\mid h$ or $Pd'\mid h$.
  At fixed choices and $h$ there is at most one class modulo
  $Pd^2(d')^2\ell\ell'\asymp Y^{12.2}$, giving a total
  $O(JH Y^{-12.1})$.
* Finally suppose a prime $t\mid(v,v')$ with different
  $d,d'$ and different $\ell,\ell'$. Then $t>B$ and $Pt\mid h$.
  It is distinct from all four auxiliary primes since $v$
  is prime to $d\ell$ and $v'$ to $d'\ell'$. At each $t$
  there are $O(H/(Pt))$ choices for $h$. The congruence
  $p\equiv1\pmod t$ increases the combined modulus by $t$,
  giving a total
  $$
     \ll Y^{4.5}\sum_{B<t\le H/P}
             \frac{H}{Pt}\frac{J}{Y^{12.2}t}
                 \ll JH Y^{-11}/B.
  $$

Every combined modulus is $O(Y^{12.2}H/P)=O(Y^{15.15})=o(J)$,
justifying the counts without rounding terms. The first three
costs total $O(JY^{-5.85})$, while the last is
$O(JY^{-5.5}\exp(-0.3L/V))$. Discarding both primes in all
these pairs leaves $\gg JY^{-5.5}L^{-5}$ primes. Partition $I$
into pieces of at most $H$ consecutive integers. One contains
$\gg HY^{-5.5}L^{-5}\ge \exp(2.9L/V)$ remaining primes.
Their $a$ values are pairwise coprime, since the exclusions
cover all possible shared factors of $d^2 v$ and $(d')^2 v'$.
