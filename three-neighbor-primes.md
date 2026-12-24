# Primes with both a large gcd and a large lcm at three neighbors

Here we supply the prime input for [the height reduction](three-neighbors.md).
Take an interval $I=(x,x+J]\subset[2.4X,2.7X]$
and use
$$
 L=\ln X,\quad V=\ln L,\quad \exp(4L/V)\le Y\le X^{1/32},\quad J\ge X Y^{-0.8},
              \qquad H=\lceil Y^{2.2}\exp(3L/V)\rceil .
$$
For all sufficiently large $X$ we obtain at least
$\gg J Y^{-2.2}L^{-7}$ primes $p\in I$ with the following
properties. Write $a_i=\varphi(i)/2$ and $a=(p-1)/2$. Then
$p=3\bmod8$, $a_{p-1},a_{p-2},a_{p+1}$ are all even and
$$
 \begin{gathered}
 W_1=a,\qquad W_2=a+\varphi(a),\qquad W_f=\varphi(a+1),\\
 (W_1,W_2,W_f)\ge Y^{1.1},\qquad
       \operatorname{lcm}(W_1,W_2,W_f)\gg X^2Y^{2.2}.          \tag{1}
 \end{gathered}
$$
In a single interval of at most $H$ consecutive integers inside
$I$, we can keep at least $\exp(2.9L/V)$ such primes with the $a$ values
pairwise coprime.

We force a prime $\ell$ into $a+1$ so that $\ell-1$ divides
$W_f$. Most of this last divisor, after removing the common
factor $d$, enlarges the lcm. The key is that $W_2$ is linear
in a separate prime factor $Q$ of $a$ once the cofactor is fixed.

## 1. Prime choices and distribution estimates

Use three primes in the following half-open ranges.
$$
 \begin{aligned}
 Y^{1.1}&\le d<2Y^{1.1},\\
 Y^{4.5}&\le\ell<2Y^{4.5},\qquad \ell=1\bmod d,\\
 Y^{6.5}&\le Q<2Y^{6.5},\qquad Q=1\bmod d .
 \end{aligned}                                                 \tag{2}
$$
For all but $o(Y^{1.1}/\ln Y)$ primes $d$ there are
$\gg Y^{3.4}/\ln Y$ choices of $\ell$ and
$\gg Y^{5.4}/\ln Y$ choices of $Q$. This follows by
[Bombieri–Vinogradov, for example Akbary and Hambrook, Corollary 1.4](https://arxiv.org/pdf/1309.2730#page=3)
at the endpoints of both intervals. The moduli are prime and
their exponents relative to the two scales are $1.1/4.5$ and
$1.1/6.5$. In the cited estimate take the least-prime-factor
cutoff $Y^{1.1}/2$ and the modulus bound $2Y^{1.1}$. The
total error saves a power at both scales. Also delete the
$O(Y^{2.3})$ candidates $\ell=1\bmod d^2$ at each $d$, so
$M=(\ell-1)/d$ is coprime to $d$.

Use the [prime estimate outside exceptional conductors](experiments/pair_translation/README.md#1-short-intervals-outside-exceptional-conductors)
with exponent $0.413<5/12$ and log saving $12$.
It uses in particular [Thorner–Zaman, Theorem 2.1](https://arxiv.org/pdf/2108.10878#page=4).
There is a list of at most $L^C$ exceptional conductors $e\le X^3$
such that for a unit class $b\bmod m$ with $m X/J\le X^{0.413}$
and $m\ge2$,
$$
  \frac{\varphi(m)}J \sum_{\substack{p\in I\\p=b\bmod m}}\ln p
                       =1+O(L^{-12})                           \tag{3}
$$
unless some $e\mid m$. The sum is over primes. Every exceptional
conductor exceeds $L^{4C+50}$ for large enough $X$.
Delete from all three ranges in (2) every prime dividing a
listed conductor, only $O(L^{C+1})$ individual deletions.
This leaves the stated orders of magnitude unchanged.

For each remaining triple impose
$$
     p=3\bmod8,\qquad p=1\bmod dQ,\qquad p=-1\bmod \ell.       \tag{4}
$$
The resulting unit class has modulus $R=8dQ\ell\ll Y^{12.1}$.
For squarefree $l$ coprime to $R$ write $P_l$ for $1/J$ times
the sum of $\ln p$ over primes in $I$ with conditions (4)
and $p=1\bmod l$. Put $B=\lceil\exp(3.3L/V)\rceil$, $z=B+1$,
$Z=z^{21/10}$. Then
$$
 \sum_{\substack{l\le Z\\(l,R)=1\\l\ \mathrm{squarefree}}}
  \left|\varphi(R)P_l-\frac{1}{\varphi(l)}\right|\ll L^{-4}.     \tag{5}
$$
Indeed $RZX/J\ll Y^{12.9}\exp(6.93L/V)\le X^{0.41}$ up to fixed factors,
so (3) applies outside the exceptions, with total error
$O(L^{-11})$ since $\sum_{l\le Z}1/\varphi(l)\ll L$.
If $e\mid Rl$ then $b_e=e/(e,R)$ divides $l$ and
$b_e\ge e/8$ by our deletions. The trivial bound on each
summand is $O(L/\varphi(l))$ by counting integers in the class,
since $Rl=o(J)$. Summing over multiples of $b_e$ costs
$O(L^2/\varphi(b_e))$ by $\varphi(uv)\ge\varphi(u)\varphi(v)$.
Use $\varphi(b_e)\gg\sqrt{b_e}$ and sum over the list to
obtain (5).

## 2. Factoring the predecessor

Sift the primes in (4) by primes $r\le B$ outside $R$, excluding
$p=1\bmod r$. By (5) the local densities are $1/(r-1)$ with
base mass one after normalization by $\varphi(R)$.
The [lower linear sieve, Theorem 2 and (13)](https://terrytao.wordpress.com/2015/01/29/254a-supplement-5-the-linear-sieve-and-chens-theorem-optional/)
has positive lower factor at parameter $21/10$. To include the
omitted primes dividing $R$ in the formulation with densities
$1/r+O(1/r^2)$ everywhere, split the weights using independent
artificial hits of probabilities $1/r$ there. Each actual
remainder in (5) is then multiplied by $1/e$ for extra squarefree
$e\mid R$, at bounded total cost. The artificial survival product
is bounded below. Mertens' theorem gives total survival product
$\gg1/L$. Consequently the count for **each** triple is
$$
                         \gg J/(R L^2).
$$
Remove $d^2\mid a$ or $Q^2\mid a$ by counting integers in the
additional classes, costing $O(J/(Rd)+J/(RQ)+1)$, negligible.
We have
$$
                       a=d Q v,\qquad
             r\mid v\Longrightarrow r>B\quad(r\ \text{prime}).
$$
Indeed $a$ is odd, $\ell\nmid a$ and the two exact exponents
handle the other omitted primes.

We further require $(a,\varphi(a))=d$ and $(a,M)=1$.
The factor $d$ occurs in $\varphi(a)$ because $Q=1\bmod d$.
The primes $d,Q$ are coprime to $M$ since $Q>M$ and we
excluded $d^2\mid\ell-1$. Put
$$
                  U=2X/(dQ),\qquad U'=J/(2dQ).
$$
The candidates $v\le U$ lie in an interval of length $U'$
in the unit class $dQv=-1\bmod\ell$. We have
$\gg U'/(\ell L^2)$ candidates. To preserve this bound in
a short interval we use $U'$ for main terms, allowing $U$
in rounding errors.

* A prime $t\mid v$ with $t\mid(d-1)(Q-1)M$ costs in total
  $O(U'L/(B\ell)+L)$ by CRT, since $t>B$ and $t=\ell$
  is impossible. The case $t^2\mid v$ for some prime $t>B$
  costs $O(U'/(B\ell)+\sqrt U)$ in the same way.
* For $Q\mid\varphi(v)$ we must have some prime $r\mid v$
  with $r=1\bmod Q$, since $Q\nmid v$. For $r\le Y^9$ count
  $v$ by CRT, costing $O(U'L/(Q\ell)+Y^9)$ by the harmonic
  sum over $r=1\bmod Q$. For $r>Y^9$ write $v=r w$ and
  count $r$ at fixed $w\le U/Y^9$ in an interval of length
  $U'/w$. The class conditions on $r$ modulo $Q$ and $\ell$
  give total cost $O(U'L/(Q\ell)+U/Y^9)$.
* The remaining possibility is distinct primes $t,r\mid v$,
  $t>B$, $r=1\bmod t$. For $t>Y^8$ the bound even ignoring
  the class and interval of $v$ is $O(UL/Y^8)$ by summing
  $U/(tr)$. For $t\le Y^8$, $r\le Y^9$ count $v$ by CRT at
  cost $O(U'L/(B\ell)+Y^{17})$ by summing $U'/(tr\ell)+1$.
  Otherwise for $t\le Y^8$, $r>Y^9$ write $v=t r w$.
  For fixed $t,w$ count $r$ in its class modulo $t\ell$.
  Summing $O(U'/(t^2 w\ell)+1)$ over
  $w\le U/(tY^9)$ and $B<t\le Y^8$ gives
  $O(U'L/(B\ell)+UL/Y^9)$.

These costs are negligible since $U\gg Y^{32-7.6}$,
$U'/\ell\gg U Y^{-5.3}$ and $L=B^{o(1)}=Y^{o(1)}$.
The exclusions suffice by the prime-power formula since $d,Q$
occur just once and $Q>d$.

## 3. Separating a factor of the successor

Fix $d,\ell$ among our retained choices. By Section 2 the total
count of pairs $Q,p$ for these two primes is
$$
           \gg Y^{5.4} J Y^{-12.1} L^{-3}
                        \asymp \frac{J}{d^2\ell L^3}.           \tag{6}
$$
We discard pairs for which $(M,W_2)>Y^{0.1}$. Fix a possible
divisor $t\mid M$ exceeding $Y^{0.1}$. Put $w=dv$.
Since $Q$ occurs just once in $a$,
$$
            W_2=Q(w+\varphi(w))-\varphi(w).
$$
If $t\mid W_2$ then $(w+\varphi(w),t)=1$, since any common
prime would divide both $\varphi(w)$ and $w$, whereas
$(a,M)=1$. Thus for fixed $v$, $Q$ lies in at most one class
modulo $t$. Combining with $Q=1\bmod d$ and $Qw=-1\bmod\ell$
gives at most one class modulo $d\ell t$.

Since $p=2dQv+1\asymp X$, we have $v\asymp X/(dY^{6.5})$.
For fixed $v$ the interval for $Q$ has length at most
$J/(2dv)\ll (J/X)Y^{6.5}$. Thus the number of excluded pairs
for the given $t$, even counting composite integers in the
class, is
$$
 \ll \frac{X}{dY^{6.5}}
       \left(\frac{J Y^{6.5}}{X d\ell t}+1\right)
 \ll \frac{J}{d^2\ell}
       \left(\frac1t+Y^{-0.1}\right).
$$
Here $X/J\le Y^{0.8}$ and $d\ell\ll Y^{5.6}$. The divisor
bound gives $Y^{o(1)}$ choices of $t$ as $M\ll Y^{3.4}$.
Their total cost is negligible in (6).

Finally $dM=\ell-1$ divides $W_f$ by $\ell\mid a+1$. Since
$(W_1,W_2)=d$ and $(M,W_1)=1$, we get the common factor $d$
in (1) and
$$
 \operatorname{lcm}(W_1,W_2,W_f)
 \ge \frac{W_1 W_2}{d}\frac{M}{(M,W_2)}
 \gg X^2 Y^{-1.1+3.4-0.1}=X^2Y^{2.2},
$$
proving (1). The two half-totients $a_{p-1}$ and $a_{p+1}$
are even, the first since $a$ has two distinct odd prime
factors and the second since $4\mid p+1$ with $p$ large.
For $a_{p-2}$ odd, $p-2=1\bmod4$ would have to be a square,
since it would be a power of one prime $3\bmod4$. Discard
the $O(\sqrt X)$ corresponding primes. There are $O(L^2)$
representations per $p$ since $d=(a,\varphi(a))$ is determined
and $a,a+1$ have $O(L)$ prime factors each.
Summing (6) over $\ell,d$ gives
$\gg J Y^{-2.2}L^{-5}$ representations after this deletion
and proves the stated count of primes.

## 4. Selecting a cluster

We remove repeated $d$ values **before** partitioning into short
intervals. This avoids the need for the gap to exceed the CRT
modulus. Since $Y\ge\exp(4L/V)$,
$$
                      H\le 2Y^{2.95}<Y^{4.5}.
$$
Consider two representations with the same $d$ at different primes
$p,p'$ at distance at most $H$. Their factors $Q,Q'$ are distinct
since both exceed $H$, and so are $\ell,\ell'$ for the same
reason. Fix these auxiliary primes and $h=p'-p$.
We have $d\mid h$. By (4) the candidate $p$ lies in at most
one residue class modulo
$$
                  d Q Q'\ell\ell'\asymp Y^{23.1}.
$$
All five primes are distinct. This modulus is $o(J)$, so the count
is $O(J/Y^{23.1})$. There are $O(Y^{1.1})$ choices for $d$,
$O(H/Y^{1.1})$ choices for $h$, and at fixed $d$ at most
$O(Y^{3.4})$ choices for each $\ell$ and $O(Y^{5.4})$ choices
for each $Q$ by (2). Thus all such pairs cost
$$
           \ll J H Y^{2(3.4+5.4)-23.1}
              = J H Y^{-5.5} \ll J Y^{-2.55}.
$$

For different $d,d'$ there are $O(Y^{2(1.1+3.4+5.4)})=O(Y^{19.8})$
auxiliary choices. If $d\mid v'$ or $d'\mid v$ we have $d\mid h$
or $d'\mid h$. Since the combined modulus from (4) without its
factor eight has size $\asymp Y^{24.2}=o(J)$, these pairs cost
$$
           \ll Y^{19.8}(H/Y^{1.1})J Y^{-24.2}\ll JY^{-2.55}.
$$

Finally we remove pairs with $d\ne d'$ sharing a prime $t$ of $v,v'$. Such a prime has $B<t\le H$ since it
divides $h$. It is distinct from all six auxiliary primes,
since $(v,d)=(v',d')=1$ and the other four primes exceed $H$.
The six auxiliary primes are distinct as above.
At each $t$ there are $O(H/t)$ choices of $h$ and at most
one class for $p$ modulo $d d' Q Q'\ell\ell' t$.
This modulus is $O(Y^{24.2}H)=o(J)$. The total is
$$
      \ll Y^{19.8}\sum_{B<t\le H}\frac{H}{t}\frac{J}{Y^{24.2}t}
            \ll J H Y^{-4.4}/B\ll J Y^{-2.2}\exp(-0.3L/V).
$$

Discard every prime appearing in one of these pairs. There are still
$\gg J Y^{-2.2} L^{-7}$ primes. Partitioning $I$ gives a piece
of at most $H$ consecutive integers with
$\gg H Y^{-2.2} L^{-7}\ge\exp(2.9L/V)$ of them.
The corresponding $a$ are pairwise coprime. Indeed the $d$ are
distinct and do not divide any of the other $v$.
No $Q>H$ can divide two such $a$, and common primes of the
remaining factors have been excluded.
