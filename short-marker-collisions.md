# Exact earlier collisions and a prime at either of the next two positions

There is an unbounded version of several features of the
[finite collision](experiments/adjacent/marker_collision.md).
We can force the earlier fractions to agree **exactly**, keep
the same odd depth and gap, and put a common prime at the first
integer after one comparison and the second integer after the
other. The later tail differences are separated on the real
line. We have no corresponding separation modulo one.

The key observation is that the divisibility conditions **before
the next candidate** in the [equal-totient construction](tuned-clusters.md)
also control a growing block **after the present candidate**.
We use two internal candidates so this holds on both sides.

## 1. Result

Put $L=\ln X$, $T=c\sqrt L$ with a sufficiently small fixed
$c>0$, $Y=e^{8T}$, $a_n=\varphi(n)/2$ for $n\ge3$,
$P_2=0$, $P_n=2P_{n-1}+a_n$ and
$s_n=\sum_{l\ge1}2^{-l}a_{n+l}$.
For every sufficiently large $X$ there are integers
$$
 d\asymp T,\qquad T/50\le D\le T/20,\qquad
              1.5T<m<m'<1.75T
$$
and a prime $p\asymp e^{3T}$ with the following properties.
The gap $d$ is a multiple of every fixed positive integer
eventually. All centers are in $[2.4X,2.7X]$, in a common
interval of length $X^{1/4}+O_k(T)$.

At each of $\gg X/\ln L$ common depths $K\in[X,1.03X]$
there are two families of starts, each of size at least
$X^{.249}$, with all pairs $(n,n+d)$ disjoint. Throughout both
families,
$$
 \begin{aligned}
 \varphi(n)&=\varphi(n+d),& |s_n-s_{n+d}|&\ll Xe^{-2T},\\
 1+v_2(P_{n-1})&=m,& 1+v_2(P_{n+d-1})&=m',\\
 a_{n-1-K}&\text{ is odd},&a_{n+d-1-K}&\text{ is even}.
 \end{aligned}                                                 \tag{1}
$$
The signed pair $+1,-1$ has first split $m+b$ at depth $K+b$
for every $0\le b\le D+1$. The current pairing is asserted at
$K$. At the first step the prefix and real differences both
double exactly.

Consider the two blocks from $n$ to $n+D$ and $n+d$ to $n+d+D$.
At every corresponding position, divisibility by **every prime
through $Y$** is identical across the families. With $M=m-1$
write
$$
 V_D(n)=\sum_{a=0}^D 2^{-a-1}(a_{n+a}-a_{n+d+a}),\qquad
 H_D(n)=s_{n+D}-s_{n+d+D}.
$$
The earlier fraction $\{-V_D(n)/2^M\}$ is always zero. The prime
$p$ misses both blocks. For every start $n$ of the first family
and $w$ of the second,
$$
 \begin{aligned}
 p&\mid n+d+D+1,\qquad p\mid w+d+D+2,\\
                  H_D(n)-H_D(w)&\asymp Xe^{-3T}.               \tag{2}
 \end{aligned}
$$
In particular the separation in (2) has the same sign for every
such choice.

## 2. Internal indices and a block of exact zeros

Use [Sections 2–5 of the tuning proof](tuned-clusters.md#2-the-candidates-and-their-intended-first-levels)
with $r=3$, $\epsilon=1/2$, $G=T$, common initial targets and
its auxiliary delay still a multiple of $U$ between $L$ and $2L$.
This auxiliary delay plays no role in the short blocks below.
Retain its modulus $W$ and its planned Euler factors as the
starting point. The candidates are $N_b=U(Qt+h_b)$, $1\le b\le k$.
Successive gaps lie strictly between $1.5T$ and $1.75T$ with
a fixed positive margin times $T$. Put $R=\lfloor 11T/6\rfloor$.

For every $b<k$ and $1\le a\le T/20$, $N_b+a$ is among the
$R$ predecessors of $N_{b+1}$ and is not a candidate. Thus
[condition (6)](tuned-clusters.md#2-the-candidates-and-their-intended-first-levels)
gives
$$
                       2^R\mid a_{N_b+a}.                       \tag{3}
$$
From the four or more prime forms we can select two internal
indices $2\le i<j\le k-1$. Their candidates have equal totients
by multiplicativity, both equal to $\varphi(U)Qt$. Their ordered
levels $m,m'$ obey (1) by equation (7) there. With $n=N_i$,
$n+d=N_j$, the term at $a=0$ cancels. For every $D\le T/20$,
(3) gives $2^{R-D-1}\mid V_D(n)$ with $R-D-1>m'$ eventually.

In the prefix difference at step $b$, the initial difference
is multiplied by $2^b$ and all added terms vanish modulo $2^R$.
Since $m+D+1<R$, the first differing bit is $m+b$. At the
legal depth $K+b$ the two finite columns agree with their
prefixes modulo $2^{K+b}$ at their respective endpoints.
The equality at $a=0$ also gives exact doubling of the tail
difference on the first step.

## 3. Choosing many possible adjacent positions

Put $z=\lfloor(\ln T)/2\rfloor$, $V=\operatorname{lcm}(1,\ldots,z)$,
$A=V\lfloor T/(40V)\rfloor$ and $H=\lfloor T/40\rfloor$.
Thus $V\mid U$ and $A\sim T/40$.
For $1\le l\le H+1$ let $F_{b,l}$ be the planned product of
$1-1/q$ for prime divisors $q\le Y$ of $N_b+A+l$, before adding
any new primes. These positions lie in the original lists of
$J=\lceil6T\rceil$ forward terms.

There are $\gg T$ offsets $1\le l\le H$ with $l\equiv1\bmod4$
for which, simultaneously for all $b$,
$$
              E_{b,l}=F_{b,l}-F_{b,l+1}/2\ge .15 .             \tag{4}
$$
Indeed at primes through $z$ the factors for $l$ are exactly
those of $l$ itself. On the indicated progression the mean of
$\sum_{q\le z,\ q\mid l}1/q$ is at most
$$
         \sum_{a\ge3}1/a^2+O((\ln z)/H)<.40
$$
eventually, since $l$ is odd. A fixed positive proportion have
this sum at most $.45$. For each $b$ the mean contribution
from $z<q\le Y$ is at most
$$
       O\left(\sum_{q>z}q^{-2}+\frac1H\sum_{q\le Y}q^{-1}\right)=o(1).
$$
Here and below $q$ denotes a prime. Each planned prime hits at
most one class of $l$ modulo $q$, or none. Remove offsets where
the extra sum exceeds $.10$ for any $b$, losing $o(H)$ offsets
since $k$ is fixed. The remaining products are at least $.45$
by the product lower bound $1-\sum1/q$. Since $N_b+A+l+1$ is
even, $F_{b,l+1}\le1/2$, which proves (4) with room.

Call the resulting set of offsets $\mathcal L$ and let
$h=|\mathcal L|\asymp T$. For every $b,l$ with $l\in\mathcal L$
choose a distinct prime $p_{b,l}$ in
$$
       [x_{b,l},(1+1/(100k))x_{b,l}],\qquad
                     x_{b,l}=e^{3T} E_{b,l}/b .
$$
Omit prime divisors of $W$ and the conductors on the list in
[the avoidance estimate](avoidance-transfer.md#1-setting-and-conclusion).
There are only $L^{O_k(1)}$ such divisors by
[the conductor count](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid).
The prime number theorem in a fixed relative interval suffices.
In particular
$$
          e^{3T}E_{b,l}/p_{b,l}=b+\delta_{b,l},
                     \qquad |\delta_{b,l}|\le1/100.           \tag{5}
$$

## 4. Realizing the choices at common depths

For each word $\omega\in\{0,1\}^{\mathcal L}$ impose
$$
                p_{b,l}\mid N_b+A+l+\omega_l
                          \quad(1\le b\le k,\ l\in\mathcal L).
$$
Use the same bit at each candidate with its own prime. Since
$p_{b,l}$ exceeds $UQ$ and all nonzero differences among the
forward positions and candidates, it hits only the intended
integer, even in overlapping lists. It hits no candidate.
The simultaneous class modulo $W'=W\prod p_{b,l}$ therefore
keeps all the form values units at these primes. We have
$$
          \ln W'\le L^{.64}+O_k(L^{.61}+T^2),\qquad
                           W'\le X^{.0005}
$$
by decreasing $c$. Removing these primes from the avoidance
sieve preserves all other local counts. The conductor conditions
are unchanged since we omitted all the listed prime divisors.
Each original normalized tail changes from its unmarked plan by
$O_k(e^{-3T})$ at most, by the geometric weights and the lower
bound on the new primes. This preserves the first line of (1).

For clarity, the counting argument has the following sizes.

* By [the avoidance lemma](avoidance-transfer.md), each word
  has $\gg\mathcal N$ parameters with at least four prime forms,
  the required roughness and bounded valuations. Here
  $\mathcal N=\mu\mathcal R^k x/L^k$, $\mathcal R=W'/\varphi(W')$,
  $x=\lceil2.45X/(UQW')\rceil$ and $\mu$ is common to all words.
  We have $\mu=X^{-o(1)}$ and $\mathcal R\asymp\ln L$ by the
  primorial through $L^{.56}$ and $\ln W'\ll L$.
* Use [the common interval argument](marker-words.md#4-common-data-and-odd-pairing)
  for $N_k$ in bins of length $X^{1/4}$. The upper bound per
  word per bin is $O(N_{\rm bin})$ where
  $N_{\rm bin}=\mathcal N X^{-3/4}\ge X^{.2495-o(1)}$.
  The rounding term $O(X^{.034})$ is still negligible.
  Thus $\gg 2^h$ words each have $\gg N_{\rm bin}$ parameters
  in one bin with the same selected internal indices and levels.
  There are boundedly many index and level choices by the
  bounded valuations.
* Apply [the common depth count](word-polynomials.md#2-controlling-the-extra-prime-at-the-current-position)
  through Section 3 there. Only the lower bound for
  $N_{\rm bin}$ has changed in those estimates. In particular
  the upper sieve rounding cost $O(X^{.008})$ is negligible.
  The forbidden classes outside $W'$ are common, each prime
  there exceeds $L^{.56}$, and the new primes change
  $W/\varphi(W)$ by a factor $1+o(1)$. We obtain
  $\gg X/\mathcal R$ depths each supporting $\gg2^h$ words
  with $\gg N_{\rm bin}\mathcal R/L\ge X^{.249}$ parameters
  per word satisfying (1), including the specified parity.

Order the bits by increasing offset. Take a fixed integer $s$
large enough that $2^{h-s}$ is less than the last lower bound
for the number of words at a depth. There are two words with
different prefixes of length $s$ at each such depth. Their first
different offset $l_0$ is one of the first $s$ choices, so we
can keep $\gg X/\mathcal R$ depths with the same $l_0$.
Use the word with bit zero there for the first family and the
word with bit one for the second. The words may depend on $K$.
Set
$$
                   D=A+l_0-1,\qquad p=p_{j,l_0}.
$$
If necessary also fix the common prefix before $l_0$ across
depths at bounded cost. This gives the required interval for
$D$ and the two divisibilities in (2). No later bit changes
a factor in either block since the marked groups of offsets
about distinct candidates are disjoint. Thus all the earlier
prime divisibilities through $Y$ agree. Distinct parameters
give disjoint groups of centers since $h_k<Q$.

## 5. Separating the later differences

Write $Z_0$ for the left endpoint of the common bin for $N_k$.
In each tail $s_{N_b+D}$ truncate at $J-D$ terms. Replace the
numerators of all half-totients by $Z_0/2$ times their planned
Euler products including the marked primes through $Y$.
The total error per tail is
$$
       O_k(X^{1/4}+T+XL/Y+X2^{-J+D})=o(Xe^{-3T}).              \tag{6}
$$
The product error uses the bound $O(L)$ on the number of
distinct prime factors of each argument. The truncation works
since $(6-1/20)\ln2>3$.

Subtract the second word's tail from the first at each index
$b=i,j$. The common unmarked parts cancel. Markers at previous
candidates are behind the cut. Markers at later candidates are
at least $T$ positions ahead, so together contribute
$O_k(Xe^{-3T}2^{-T})$. At $b$ itself the contribution is exactly
$$
        -\frac{Z_0}{4}\sum_{l\ge l_0,\ l\in\mathcal L}
                  \sigma_l\,2^{-(l-l_0)} E_{b,l}/p_{b,l},
$$
where $\sigma_l$ is the second bit minus the first bit, so
$\sigma_{l_0}=1$. This uses the factor of two between consecutive
weights. Subtract the expression at $j$ from the one at $i$.
By (5) and (6) we get
$$
 \frac{4e^{3T}}{Z_0}\big(H_D(n)-H_D(w)\big)=
      \sum_{l\ge l_0,\ l\in\mathcal L}
          \sigma_l\,2^{-(l-l_0)}
             (j-i+\delta_{j,l}-\delta_{i,l})+o(1).
$$
The first term is at least $j-i-.02$. All the others together
have absolute value at most $(j-i+.02)/15$, as the offsets are
spaced at least four apart. This proves (2).

The order is visible even at the original centers. Indeed the
common products through $Y$ at all earlier positions give
$$
 |V_D(n)-V_D(w)|\ll_k X^{1/4}+T+XL/Y=o(Xe^{-3T}2^{-D}).
$$
Using $s_{n-1}-s_{n+d-1}=V_D(n)+2^{-D-1}H_D(n)$ and the
corresponding identity for $w$ shows that these original
differences are separated by $\asymp Xe^{-3T}2^{-D}$ with
the same sign.

## 6. What is still needed

If $S=\sum_{v\ge1}\varphi(v)/2^v$ is rational, then eventually
the odd denominator divides $2^d-1$. Thus the difference of
the tails at $n-1-m,n+d-1-m$ is integral. The prefix levels in
(1) give
$$
        \frac{s_{n-1}-s_{n+d-1}}{2^m}\equiv\frac12\pmod1
$$
by the exact prefix recurrence. Since $V_D(n)/2^m$ is integral
by (3), rationality forces
$$
            H_D(n)\equiv 2^{D+m}\pmod{2^{D+m+1}}
$$
for every start, where the congruence means membership in this
real arithmetic progression. A single pair of families with
$$
             \frac{H_D(n)-H_D(w)}{2^{D+m+1}}\notin\mathbb Z
$$
at unbounded scales would therefore suffice. The actual separation
in (2) is much larger than $2^{D+m+1}$, and the error in (6) is
also too large to decide this. In [the longer comparison](marker-words.md)
the delay is close to $\log_2 X$, so one can resolve the later
fractions modulo one. There the earlier collision is missing.
