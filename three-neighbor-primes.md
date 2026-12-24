# Primes with both a large gcd and a large lcm at three neighbors

Here we supply the prime input for [the height reduction](three-neighbors.md).
Take an interval $I=(x,x+J]\subset[2.4X,2.7X]$
and use
$$
 L=\ln X,\quad V=\ln L,\quad \exp(4L/V)\le Y\le X^{1/42},\quad J\ge X Y^{-0.7},
              \qquad H=\lceil Y^{5.5}\exp(3L/V)\rceil .
$$
For all sufficiently large $X$ we obtain at least
$\gg J Y^{-5.5}L^{-7}$ primes $p\in I$ with the following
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

The main point is to force a factor $\ell$ of $W_f$ that
does not occur in $W_1W_2$. We use a separate prime divisor
$Q$ of $a$ as a variable when excluding $\ell\mid W_2$.

## 1. Prime choices and distribution estimates

Use three primes in the following half-open ranges:
$$
 \begin{aligned}
 Y^{1.1}&\le d<2Y^{1.1},\\
 Y^{3.3}&\le\ell<2Y^{3.3},\qquad \ell=1\bmod d,\\
 Y^{6.3}&\le Q<2Y^{6.3},\qquad Q=1\bmod d .
 \end{aligned}                                                 \tag{2}
$$
For all but $o(Y^{1.1}/\ln Y)$ primes $d$ there are
$\gg Y^{2.2}/\ln Y$ choices of $\ell$ and
$\gg Y^{5.2}/\ln Y$ choices of $Q$. This follows by
[Bombieri–Vinogradov, for example Akbary and Hambrook, Corollary 1.4](https://arxiv.org/pdf/1309.2730#page=3)
at the endpoints of both intervals. The moduli are prime and
their exponents relative to the two scales are $1/3$ and
$1.1/6.3$. In the cited estimate take the least-prime-factor
cutoff $Y^{1.1}/2$ and the modulus bound $2Y^{1.1}$. The
total error saves a power at both scales.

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
     p=3\bmod8,\qquad p=1\bmod dQ,\qquad p=-1\bmod \ell^2.       \tag{4}
$$
The resulting unit class has modulus $R=8dQ\ell^2\ll Y^{14}$.
For squarefree $l$ coprime to $R$ write $P_l$ for $1/J$ times
the sum of $\ln p$ over primes in $I$ with conditions (4)
and $p=1\bmod l$. Put $B=\lceil Y^{1.2}\rceil$, $z=B+1$,
$Z=z^{21/10}$. Then
$$
 \sum_{\substack{l\le Z\\(l,R)=1\\l\ \mathrm{squarefree}}}
  \left|\varphi(R)P_l-\frac{1}{\varphi(l)}\right|\ll L^{-4}.     \tag{5}
$$
Indeed $RZX/J\ll Y^{17.22}\le X^{0.41}$ up to fixed factors,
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

We further require $(a,\varphi(a))=d$. The factor $d$ occurs
because $Q=1\bmod d$. Put $U=2X/(d Q)$. Our candidates
$v\le U$ satisfy $d Q v=-1\bmod\ell^2$, one unit class. The
count before further exclusions is $\gg U Y^{-0.7}/(\ell^2 L^2)$.
We give details of the following exclusions, bounding the
cost in the whole range through $U$ even for a short $I$.

* A prime $t\mid v$ with $t\mid Q-1$ costs in total
  $O(UL/(B\ell^2)+L)$ by CRT, since $t>B$ and $t=\ell$
  is impossible. The case $t^2\mid v$ for some prime $t>B$
  costs $O(U/(B\ell^2)+\sqrt U)$ in the same way.
* For $Q\mid\varphi(v)$ we must have some prime $r\mid v$
  with $r=1\bmod Q$, since $Q\nmid v$. For $r\le Y^9$ count
  $v$ by CRT, costing $O(UL/(Q\ell^2)+Y^9)$ by the harmonic
  sum over $r=1\bmod Q$. For $r>Y^9$ write $v=r w$ and
  count $r$ at fixed $w\le U/Y^9$. The class conditions on
  $r$ modulo $Q$ and $\ell^2$ give total cost
  $O(UL/(Q\ell^2)+U/Y^9)$.
* The remaining possibility is distinct primes $t,r\mid v$,
  $t>B$, $r=1\bmod t$. For $t>Y^8$ the bound even ignoring
  the class of $v$ is $O(UL/Y^8)$ by summing $U/(tr)$.
  For $t\le Y^8$, $r\le Y^9$ count $v$ by CRT at cost
  $O(UL/(B\ell^2)+Y^{17})$ by summing $U/(tr\ell^2)+1$.
  Otherwise for $t\le Y^8$, $r>Y^9$ write $v=t r w$.
  For fixed $t,w$ count $r$ in its class modulo $t\ell^2$.
  Summing $O(U/(t^2 w\ell^2)+1)$ over
  $w\le U/(tY^9)$ and $B<t\le Y^8$ gives
  $O(UL/(B\ell^2)+UL/Y^9)$.

All counts are negligible since $U\gg Y^{42-7.4}$,
$\ell^2\ll Y^{6.6}$, and $L=Y^{o(1)}$. The list exhausts
the possible extra common factors by the prime-power formula,
as $d$ occurs only once and $Q>B>d$.

## 3. Separating a factor of the successor

Fix $d$ among our retained choices. Before any further exclusions
the number of triples with $p$ (now varying $\ell,Q,p$) is
$$
          \gg Y^{2.2+5.2} J Y^{-14}L^{-4}
                       =J Y^{-6.6} L^{-4}.                     \tag{6}
$$
If $\ell\mid W_2$, put $w=dv=a/Q$. We have
$$
       Qw=-1\bmod\ell,\qquad
           Qw+(Q-1)\varphi(w)=0\bmod\ell
$$
since $Q$ occurs exactly once in $a$. Thus
$$
                   \ell\mid w+(w+1)\varphi(w).
$$
For fixed $v\ll X/(dY^{6.3})$ this positive integer is $O(X^2)$,
giving $O(L)$ choices of $\ell$. For each choice the conditions
$Q=1\bmod d$ and $Qw=-1\bmod\ell^2$ give at most one residue
modulo $d\ell^2$. This exceeds the length of the $Q$ interval,
so each choice gives at most one $Q$ and determines $p$.
The total exclusion at this $d$ is
$$
            \ll \frac{X L}{dY^{6.3}}\ll J L Y^{-6.7},
$$
negligible in (6).

Now $d\mid W_1,W_2$ and $d\ell\mid W_f$ since
$\ell^2\mid a+1$ and $\ell=1\bmod d$. Also
$(W_1,W_2)=d$ and $\ell\nmid W_1 W_2$. Therefore
$$
 \operatorname{lcm}(W_1,W_2,W_f)
        \ge W_1 W_2\ell/d\gg X^2Y^{2.2},
$$
proving (1). The two half-totients $a_{p-1}$ and $a_{p+1}$
are even, the first since $a$ has two distinct odd prime
factors and the second since $4\mid p+1$ with $p$ large.
For $a_{p-2}$ odd, $p-2=1\bmod4$ would have to be a square,
since it would be a power of one prime $3\bmod4$. Discard
the $O(\sqrt X)$ corresponding primes. There are $O(L^2)$
representations per $p$ as $d$ is the unique prime factor of $a$
below $B$ and the two numbers $a,a+1$ have $O(L)$ prime
factors each. Summing (6) over $d$ gives
$\gg J Y^{-5.5}L^{-5}$ representations after this deletion
and proves the stated count of primes.

## 4. Selecting a cluster

We remove repeated $d$ values **before** partitioning into short
intervals. This avoids the need for the gap to exceed the CRT
modulus. Since $Y\ge\exp(4L/V)$,
$$
                      H\le 2Y^{6.25}<Y^{6.6}.
$$
Consider two representations with the same $d$ at different primes
$p,p'$ at distance at most $H$. Their factors $Q,Q'$ are distinct
since both exceed $H$, and $\ell,\ell'$ are distinct since their
squares exceed $H$. Fix these auxiliary primes and $h=p'-p$.
We have $d\mid h$. By (4) the candidate $p$ lies in at most
one residue class modulo
$$
                  d Q Q'\ell^2(\ell')^2\asymp Y^{26.9}.
$$
All five primes are distinct. This modulus is $o(J)$, so the count
is $O(J/Y^{26.9})$. There are $O(Y^{1.1})$ choices for $d$,
$O(H/Y^{1.1})$ choices for $h$, and at fixed $d$ at most
$O(Y^{2.2})$ choices for each $\ell$ and $O(Y^{5.2})$ choices
for each $Q$ by (2). Thus all such pairs cost
$$
           \ll J H Y^{2(2.2+5.2)-26.9}
              = J H Y^{-12.1} \ll J Y^{-5.85}.
$$

For different $d,d'$ we must also remove pairs sharing a
prime $t$ of $v,v'$. Such a prime has $B<t\le H$ since it
divides $h$. It is distinct from all six auxiliary primes,
since it exceeds $d,d'$, is below $Q,Q'$, and cannot divide
the respective successors $a+1$ or $a'+1$. The six auxiliary
primes are distinct as above. There are
$O(Y^{2(1.1+2.2+5.2)})=O(Y^{17})$ auxiliary choices.
At each $t$ there are $O(H/t)$ choices of $h$ and at most
one class for $p$ modulo $d d' Q Q'\ell^2(\ell')^2 t$.
This modulus is $O(Y^{28}H)=o(J)$. The total is
$$
      \ll Y^{17}\sum_{B<t\le H}\frac{H}{t}\frac{J}{Y^{28}t}
            \ll J H Y^{-11}/B\ll J Y^{-5.95}.
$$

Discard all primes in the two types of pairs. There are still
$\gg J Y^{-5.5} L^{-7}$ primes. Partitioning $I$ gives a piece
of at most $H$ consecutive integers with
$\gg H Y^{-5.5} L^{-7}\ge\exp(2.9L/V)$ of them.
The corresponding $a$ are pairwise coprime. Indeed the $d$ are
distinct and below $B$, no $Q>H$ can divide two such $a$,
and common primes of the remaining factors have been excluded.
