# What long prime words and leading tail digits leave undetermined

There is a limitation to using the [whole-word prime pairs](long-prime-word.md)
to exclude repetition of real tails. One can retain the **actual
coefficients** around almost every first prime and around all the
partners used, even though these partners are selected by rare
divisibility conditions. One can also retain any fixed fraction below
one of $\log_2 X$ bits per index, divided between the backward label
and the forward tail, in much longer neighborhoods. Both a rational series and an
irrational one can realize all these data.

We build on the [sparse grid comparison](grid-comparison.md#3-exact-local-windows-on-a-density-one-set)
and the [digit construction](comparison.md#proof-of-the-two-limitations).
A density-one assertion about ordinary integer starts would not suffice
here. Even keeping almost every prime would allow deleting all the
partners of a particular prime, word and depth. We locate the possible
changes using congruences already shared by the partners.

## 1. Statement

For $g=\varphi$ or a comparison function write
$$
 S_g=\sum_{n\ge1}2^{-n}g(n),\qquad a_n^g=g(n)/2\quad(n\ge3),
 \qquad
 P_i^g=\sum_{n=3}^i2^{i-n}a_n^g,\qquad
 s_i^g=\sum_{v\ge1}2^{-v}a_{i+v}^g .
$$
Omit the superscript for the true totient. Fix real parameters
$$
        \alpha>0,\qquad \beta>0,\qquad \alpha+\beta<1,\qquad
        \alpha/(1-\beta)<\eta<1 .
$$
Fix a finite set of primes $\mathcal P$, a positive integer $w_0$,
and a prefix length $N_0$. One may also prescribe positive integer
moduli $d(X)$ for integer $X$ with $d(X)\mid d(Y)$ for $X\le Y$
and $\ln d(X)=o(\ln X)$. For instance one may include all the
[common divisors on short blocks](prime-collisions.md#1-a-common-divisor-on-a-short-block)
by taking
$d(X)=\prod_{\ell\le D,\ \ell\ {\rm prime}}\ell^D$,
$D=\lceil(\ln\ln(10X))^2\rceil$.

**Comparison theorem.** There is an interval of positive length
immediately above $S_\varphi$ such that for every $\tau$ in that
interval there is a single positive integer function $g=g_\tau$
with $S_g=\tau$. The following properties hold simultaneously.

* $\varphi(n)\le g(n)\le n$ and $g(n)\equiv\varphi(n)\pmod4$ for
  every $n$. There is equality through $N_0$ and on all integers
  with at most $w_0$ distinct prime factors. For each
  $\ell\in\mathcal P$ and every $n$,
  $g(\ell n)=(\ell-1+\mathbf1_{\ell\mid n})g(n)$.
* The union over $\tau$ of the changed positions in $[X/2,4X]$
  has size $O(X/\ln X)$. Except at $O(X^\eta)$ indices
  $i$ there, all comparisons satisfy
  $$
  \begin{aligned}
        g(i)&\equiv\varphi(i)\pmod{2^{a+1}d(X)},\\
        P_i^g&\equiv P_i\pmod{2^a},\qquad
                           a=\lfloor\alpha\log_2 X\rfloor .
  \end{aligned}                                                \tag{1}
  $$
  We make no odd-modulus claim for the prefixes.
* There is $\nu>0$ and a set of integer scales $X$ of density one
  such that, except at $O(X^{1-3\nu})$ indices in $[X/2,4X]$,
  all comparisons also satisfy
  $$
         \left\lfloor 2^{b_*}s_i^g/X\right\rfloor
           =\left\lfloor 2^{b_*}s_i/X\right\rfloor,\qquad
                    b_*=\lfloor\beta\log_2 X\rfloor .          \tag{2}
  $$
  These are unshifted bins, with the same normalization $X$.
  The exceptional scales in $[Z,2Z)$ number $O(Z^{1-3\nu})$.

**Prime pairs.** Fix $7/12<\gamma<1$ and $0<\epsilon<\gamma$.
Use the [prime-word theorem](long-prime-word.md#1-result)
with a sufficiently small constant $c>0$, writing
$$
 I=[2.41X,2.69X],\qquad L=\ln X,\qquad h=\lfloor c\sqrt L\rfloor .
$$
Let $H(X)=o(L)$ be any prescribed nonnegative integer function.
Neither $g_\tau$ nor $\nu$ needs to depend on $H,\gamma,\epsilon$.

For all but $o(X/L)$ primes $p\in I$, for **every** depth
$X+1\le K\le1.05X$ with $a_{p-K}$ odd and **every** allowed
word $w\bmod 2^h$, one can use the same $\ge X^{\gamma-\epsilon}$
partner primes $q\in I$ for $\varphi$ and every $g_\tau$. The
allowed words are exactly the range guaranteed there, including
all words at every sufficiently large $X$ for $\gamma>31/46$,
and all words at unbounded scales for every $\gamma>7/12$.
The choices have $0<|p-q|\le\lceil X^\gamma\rceil$ and satisfy
the following stronger agreements.

1. At both centers $r=p,q$, for every $|u|\le H(X)$,
   $g(r+u)=\varphi(r+u)$. Both current entries $g(p-K)$
   and $g(q-K)$ are exact as well.
2. At every $i$ with $|i-r|\le X^\nu$, for $r=p,q$, we have (1)
   and $|s_i^g-s_i|\le X^{1-\nu}$. At the density-one scales we
   have (2) throughout these same neighborhoods. There are still
   unbounded such scales with **all** words available.
3. At every sufficiently large scale, with the indicated word
   restriction if needed, put
   $$
           b_0=\left\lfloor\frac{2h-6\ln L}{\ln 2}\right\rfloor .
   $$
   For each $-1\le j\le h$, the integer
   $$
                      \left\lfloor 2^{b_0}s_{r+j}^g/X\right\rfloor .
                                                                  \tag{3}
   $$
   is the same at $p$ and $q$, for the true and all comparison
   functions. This agreement **between the two primes** uses the
   coarser precision $b_0$. Equation (2) compares each prime
   only with itself.

In particular the same choices give the whole word
$P_p^g-P_q^g\equiv w\bmod 2^h$, odd current pairing and all the
exact first differing bits and real bounds in (2)–(3) of the linked
prime-word theorem. We may take $H$ larger than $20h$ in proving
any of these statements.

## 2. Where the coefficients may change

Choose
$$
 \alpha<\lambda_0<\lambda<1-\beta,\qquad
     \alpha/\lambda_0<\sigma<\eta .
$$

These choices are possible since $\alpha/(1-\beta)<\eta$.
Call an integer smooth here if supported on $\mathcal P$, and rough
if coprime to all primes in $\mathcal P$. Let $R$ be a product of
$\max(2,w_0+1)$ fixed distinct odd primes outside $\mathcal P$ and
put $W=R\prod_{\ell\in\mathcal P}\ell$. An integer $r\equiv R\bmod W$
is rough and divisible by $R$.

Choose $\xi>0$ small enough that
$32W\xi\ln2<\lambda-\lambda_0$. For each sufficiently large
integer $j$ choose an integer $D_j$ which is the product of
three distinct odd primes in
$[(\xi 2^j)^{1/3},2(\xi 2^j)^{1/3}]$, all coprime to $W$.
Such choices exist by the prime number theorem. Thus
$$
                \xi 2^j\le D_j\le8\xi 2^j.
$$
In the block $2^j\le\ln r<2^{j+1}$ use all the integers
$$
             r\equiv R\pmod W,\qquad r\equiv0\pmod{D_j}.       \tag{4}
$$
List the resulting integers in increasing order as $r_i$, starting
at a sufficiently large block. Consecutive gaps within a block
are $WD_j$. Across a block boundary the gap is at most the sum
of the two spacings. Thus
$$
                    r_i-r_{i-1}\le16W\xi\ln r_i .             \tag{5}
$$

Only arguments $n=s r_i$ with $s$ smooth can be changed. These
representations are unique. In $[X/3,5X]$, arguments with
$r_i<\sqrt X$ number $O(\sqrt X(1+L)^{|\mathcal P|})$ by listing
the smooth factors. The others are all multiples of one of
the $O(1)$ numbers
$$
 \mathcal D_X=\{D_j: [2^j,2^{j+1})\cap[L/2,\ln(5X)]\ne\varnothing\}.
$$
Every such $D_j$ is comparable to $L$ and has only primes
$O(L^{1/3})$ as factors. This proves the bound on the size
of the support and will be important when passing to primes.

### Filling the digits

Put
$$
 u(r)=2^{\lfloor\lambda_0\log_2 r\rfloor+3}
          d(\lceil r^{1/\sigma}\rceil),\qquad
 t_i=u(r_i)\sum_{s\ {\rm smooth}}\varphi(s)2^{-s r_i}.
$$
Here $u(r)$ is nondecreasing and $u(r)=r^{\lambda_0+o(1)}$.
In particular $t_i\to0$ and
$u(r_i)2^{-r_i}\le t_i\le 2u(r_i)2^{-r_i}$ by summing the
geometric series with weights $s$.

For any $\tau\in(S_\varphi,S_\varphi+t_1)$ start with
$z_0=\tau-S_\varphi$ and set
$$
       c_i=\lfloor z_{i-1}/t_i\rfloor,\qquad
       z_i=z_{i-1}-c_i t_i.
$$
We have $0\le z_i<t_i$, $c_1=0$ and
$c_i<t_{i-1}/t_i\le2^{1+r_i-r_{i-1}}$ for $i\ge2$.
By (5) and the choice of $\xi$, on starting sufficiently far out
we have $c_i u(r_i)\le r_i^\lambda$ for all $i$ and all targets.
Set
$$
          g(s r_i)=\varphi(s r_i)+\varphi(s)c_i u(r_i)
$$
for smooth $s$ and leave every other coefficient unchanged.
Since $r_i-\varphi(r_i)\ge r_i/R$ we have $g(s r_i)\le s r_i$.
The formula at a fixed rough part gives exactly the asserted
prime laws. The factor $R$ and the factor eight in $u$ give the
agreement on few-prime arguments and the parity condition.
Take the first block beyond $N_0$. Summing the changes gives
$\sum_i c_i t_i=\tau-S_\varphi$, as required.

## 3. Preserving the opposite ends of the binary records

If $r_i\ge X^\sigma$, the change at $s r_i$ is divisible by
$2^{a+1}d(X)$ for all sufficiently large $X$. Smaller $r_i$
account for $O(X^\sigma(1+L)^{|\mathcal P|})$ arguments
in $[X/3,5X]$. Remove them and their next $a$ successors.
This costs $O(X^\eta)$ indices and gives (1) since the last
$a$ terms suffice for the prefix.

For control of the other end put $F(s r_i)=s r_i^\lambda$
and $F(n)=0$ elsewhere. This single envelope bounds $g-\varphi$
for all targets. For $Z$ large,
$$
            \sum_{n\le 10Z} F(n)\ll Z^{1+\lambda}/\ln Z .      \tag{6}
$$
Indeed the number of selected $r_i\le Y$ is $O(Y/\ln(2Y))$
by (4), first counting those below $\sqrt Y$ trivially.
Sum over smooth $s\le\sqrt Z$, using
$s r_i^\lambda\ll Z^\lambda s^{1-\lambda}$ and
$\sum_{s\ {\rm smooth}}s^{-\lambda}<\infty$ by the finite Euler
product. For $s>\sqrt Z$ use just $10Z/s$ for the count of
$r_i$ and
$\sum_{s>\sqrt Z,\ s\ {\rm smooth}}s^{-\lambda}
 \ll Z^{-\lambda/4}$ by the same product at $\lambda/2$.

Put $E_i=\tfrac12\sum_{v\ge1}2^{-v} F(i+v)$. Thus
$0\le s_i^g-s_i\le E_i$ and
$$
                  \sum_{Z/2\le i\le 8Z} E_i
                              \ll Z^{1+\lambda}/\ln Z .       \tag{7}
$$
For $v\le Z$ use (6) and for larger $v$ use $F(n)\le n$.
Choose $\nu>0$ so small that
$$
          10\nu<\min(1-\eta,1-\lambda-\beta,1/2).
$$
At every scale $X$, (7) gives only $O(X^{1-3\nu})$ exceptions
to $E_i\le X^{1-\nu}$.

Now average over integers $X\in[Z,2Z)$. For fixed $i$ in (7) the
failure of (2) for any target requires a positive integer $l$ with
$$
              2^{b_*}s_i< l X \le 2^{b_*}(s_i+E_i).
$$
There are at most two possible $b_*$ and $l\ll Z^\beta$.
For each of these choices the interval for $X$ has length
at most $O(Z^\beta E_i/l)$. Including the rounding cost, the
number of possible scales for this $i$ is
$O(Z^\beta(1+E_i\ln Z))$. By (7) the number of bad pairs
$(i,X)$ is $O(Z^{1+\beta+\lambda})$. Removing scales with more
than $Z^{1-3\nu}$ bad indices costs $O(Z^{1-3\nu})$ scales,
proving (2) along a set of density one by dyadic summation.

For each $X$, mark as bad every $i$ failing (1) or the bound
on $E_i$, and include failures of (2) at the density-one scales.
Also mark the arguments $s r_i$ with $r_i<\sqrt X$.
Thicken the marked set by $\lceil X^\nu\rceil$ on both sides.
On $I$ the resulting set $\mathcal B_X$ has size $O(X^{1-2\nu})$.

## 4. Transferring the same choices of prime partners

Run the [whole-word construction, Sections 2–4](long-prime-word.md#2-a-sample-with-independently-chosen-neighboring-divisors)
with $0<\epsilon'<\min(\epsilon,\nu)/2$ in place of $\epsilon$.
Use its $h$ and $J=10h$. In particular the partners $q$ it gives
for each word and depth are in the same cell of length
$\lceil X^\gamma\rceil$ as $p$, and satisfy
$$
                  q\equiv p\pmod\ell
    \quad\text{for every odd prime }\ell\le4J+4.              \tag{8}
$$
They share the recorded hits through $\exp(2h)$ at the $J$
positive shifts. We use the construction itself to retain (8).

Discard first primes in $\mathcal B_X$, and whole cells with at
least $X^{\gamma-\epsilon'}/2$ members of $\mathcal B_X$.
The latter cells contain $O(X^{1-2\nu+\epsilon'})$ integers
in total. Both losses are $o(X/L)$. In each remaining cell
remove all possible partners in $\mathcal B_X$.
This leaves at least $X^{\gamma-\epsilon}$ partners per allowed
request, since **one** bound on the number removed in a cell
applies regardless of the depth and word. This proves the
power-neighborhood assertions.

For the claim about the raw coefficients, replace $H$ by
$\max(H,20h)$, which is still $o(L)$. From the first primes
discard those within $H$ of a multiple of some $D\in\mathcal D_X$.
For each $D$, there are at most $2H+1$ forbidden classes and
$\varphi(D)\asymp L$. Nonunit classes contain no primes of $I$.
By [Siegel–Walfisz, Theorem 11.5](https://kskedlaya.org/ant/chapter-11.html) the total loss
is $O((H+1)X/L^2)=o(X/L)$. By (8) and the size of the prime
factors of $D$ we have $q\equiv p\bmod D$ for all $D\in\mathcal D_X$.
Thus every partner avoids the same multiples over its entire
window, including the negative shifts. The possible changes at
smaller rough parts were already excluded by $\mathcal B_X$.
This proves exact agreement in both windows.

The same construction allows raw windows of radius
$H=\lfloor c_2\ln X\rfloor$ for a small fixed $c_2>0$ if we
permit a fixed fraction of first primes to be lost. Indeed the
last discard then costs $O(c_2 X/L)+o(X/L)$ with the implied
constant independent of $c_2$. Given any fixed $0<\delta<1$,
we can retain at least a fraction $1-\delta$ of the first primes
for all sufficiently large scales by choosing $c_2$ small enough.
All the partner counts per retained prime remain valid.

The current entry $a_{p-K}$ is odd. Its argument exceeds four,
so it is a prime power or twice a prime power by the totient
formula. In particular $R\nmid p-K$. By (8) we also have
$R\nmid q-K$. Since every changed argument is divisible by $R$,
both current entries are exact. No loss depending on $K$ occurs.

To verify the assertion about unbounded scales, in fact there are
infinitely many dyadic intervals $[2^j,2^{j+1})$ entirely free
of the exceptional character of
[the comparison of records](long-prime-word.md#3-comparing-the-records-for-all-requested-residues-at-once).
Otherwise choose a scale with such a character in each sufficiently
late interval. Consecutive choices satisfy $\ln X_{j+1}/\ln X_j\to1$.
The same Landau–Page uniqueness argument as there, at the larger
cutoff $\exp((\ln X_{j+1})^{2/3})$, makes their characters identical
eventually. Both real zeros are within
$O((\ln X_{j+1})^{-3/4})$ of one. This would give a fixed character
with zeros arbitrarily close to one, which is impossible.
Each free dyadic interval sufficiently far out has scales left
after the exclusions of Section 3.

## 5. Common leading digits at all offsets

For a prime $p$ and its partner $q$ the common Euler record
$\omega$ gives numbers $z_{\omega,j}$ for $-1\le j\le h$ such that,
for $r=p,q$,
$$
          s_{r+j}/X=(r/X)z_{\omega,j}+O(L e^{-2h}),
          \qquad c_1/h\le z_{\omega,j}\le1                  \tag{9}
$$
with an absolute $c_1>0$. To see this, put $F_0=1$ and take
$F_i$ for $1\le i\le J$ to be the Euler product of
$1-1/\ell$ over prime divisors of $r+i$ through $\exp(2h)$.
The factor at two is fixed by parity. Use
$$
           z_{\omega,j}=\frac12\sum_{i=j+1}^J 2^{j-i} F_i .
$$
The error follows from the $O(L)$ prime factors per argument,
the $O(J/X)$ cost of replacing $(r+i)/X$ by $r/X$, the prime
formula at $i=0$, and $2^{-9h}=o(e^{-2h})$.
The lower bound follows from the first term and
[Mertens' product estimate](carry-density.md#2-an-exponential-sum-over-primes).
In particular the two true normalized tails differ by
$O(L e^{-2h}+X^{\gamma-1})$, and the changes in the comparisons
are at most $X^{-\nu}$. These bounds give the real estimates
of the prime-word theorem with room to spare.

Here is a boundary estimate to get (3) without any averaging
over $X$. In each cell let $x$ be the left endpoint and exclude
the records for which, for any $-1\le j\le h$,
$$
       \operatorname{dist}\big((x/X)z_{\omega,j},
                                2^{-b_0}\mathbb Z\big)
                         \le L^2 e^{-2h}.                     \tag{10}
$$
For fixed $\omega,j$, the fraction of cells satisfying (10)
is at most
$$
          O\left(2^{b_0}(h L^2 e^{-2h}+X^{\gamma-1})\right).
$$
Indeed there are $O(2^{b_0})$ grid points in range, each excluding
an interval of normalized left endpoints of length
$O(h L^2 e^{-2h})$ by (9), plus one mesh step for rounding.
After summing over $j$ this is $o(1)$ by the choice of $b_0$.
The same bound holds on averaging over the common probability
model of the records.

For clarity, this average over cells also controls the proportion
of first primes discarded. In each cell take the nonnegative
smooth prime measure $\mathcal P_x$ of Section 2 of the linked
prime-word proof. For any subset $\mathcal C$ of records, its
mass there is
$$
               \mathcal P_x(\mathbf1_{\mathcal C})
                       \ll_\psi \mu(\mathcal C)+o(1),          \tag{11}
$$
uniformly in the cell and the subset, where $\mu$ is the model
of independent unit residues at odd primes through $\exp(2h)$.
Indeed average (11)–(12) of that proof with $R=1$ there over
the odd classes at two. The signed measures have uniformly
bounded absolute density relative to the model, their errors
on retained records are summable, and discarded records have
$o(1)$ prime mass. No lower estimate or exceptional-character
restriction is needed in (11). Sum (11) over the cells with
their respective bad sets (10). This costs $o(1)$ in the mean
smooth prime mass. On the interior fraction $[\delta,1-\delta]$
of each cell use a weight positive there. The remaining boundary
strips have $O(\delta X/L)$ primes in total for each fixed
$\delta>0$ by the short-interval prime estimate of the same proof.
Let $\delta$ decrease to zero to get $o(X/L)$ discarded primes
in ordinary counts. Outside (10) all the errors in (9), including
the displacement within a cell and the comparison errors, together
are $o(L^2 e^{-2h})$. This proves (3).

## 6. What remains possible

Choose a rational $\tau$ in the stated interval with any prescribed
odd denominator part $Q$, and an irrational target there as well.
The comparison functions share the same sets of records in the
theorem. Yet for the rational choice and every large $X$,
$$
       Qs_i^g\equiv-QP_i^g\pmod{2^m}
     \qquad (i\in I,\ 1\le m\le X)
$$
with $Qs_i^g$ integral, by subtracting the finite prefix from
$Q2^{i-1}\tau$. Thus its real errors at a midpoint cannot be
less than $2^{m-1}/Q$. It has exact repetitions at almost every
prime predecessor as well. Indeed (1) and the
[common two-power estimate](prime-collisions.md#3-counting-repetitions)
give $2^k\mid Qs_{p-1}^g$ at all but $o(X/L)$ primes, where
$k=(2-o(1))\ln L$ is the lower cutoff of the prime-word theorem.
There are $O_Q(X/2^k)$ possible values, so apart from another
$o(X/L)$ primes the multiplicities are at least
$2^k/(L\ln L)$ by counting small fibers. For the irrational
choice **no** two tails agree, since their difference differs
from $(2^{i-1}-2^{j-1})\tau$ by a rational number.

### The odd periods can coexist with these words

Choose $d(X)$ as in the example of Section 1. For the rational
comparison the [odd displacement theorem](odd-displacements.md#1-the-graph-and-the-results)
still holds with its same $M,D$ and all its choices of
$E=(\ln X)^\theta$, $k'=\lfloor b'\log_2\ln X\rfloor$,
$0<\theta<b'<2\ln2$. In particular on the original interval
$[2.4X,2.7X]$ contract pairs with equal $P_i^g\bmod 2^{k'}$
and $|s_i^g-s_j^g|\le E$, and keep steps with $M\mid a_i^g$.
Except on components of total weight $O_A(X/(\ln\ln X)^A)$
for every fixed $A$, every closed walk has displacement
divisible by $D$, with $\ln D=\tfrac12(\ln\ln X)\ln\ln\ln X+
O(\ln\ln X)$.

Indeed the contracted pairs have equal tails for $g$ by the
rational congruence and $QE<2^{k'}$. The integer trajectory
$C_i=Qs_i^g$ satisfies $C_i=2C_{i-1}-Q\varphi(i)/2$ except at
$O(X/L)$ indices of $(2X,4X]$. This is within the
$O(X/\sqrt L)$ defect allowance of
[the valuation bound there](odd-displacements.md#2-divisibility-estimates),
equation (6), for all its odd primes not dividing $Q$. At primes
dividing $Q$ the reduced denominator gives a unit as usual.
Thus the same proof by transport around walks applies. By (1)
the low labels and the divisibility screen $M\mid a_i^g$ agree
with the true ones outside $O(X^\eta)$ indices. If desired,
remove those indices first and use the true low labels and step
screen on the remainder. This only restricts the walks. The
edges selected by **real closeness** still use the tails of $g$.
Their agreement with the true close edges at this accuracy
does not follow from the much coarser (2).

Consequently the free words, the paired local data and the listed
bits alone are compatible with exact repetitions. The construction
leaves open arguments using the remaining bits, exact real
comparisons beyond the stated resolution, or the full prime laws
of the totient.
