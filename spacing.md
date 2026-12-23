# Spacing of starts with a low-height odd pairing

Let $a_n=\varphi(n)/2$ for $n\ge3$ and let $X$ be a large integer.
At an integer $X<n\le2X$ take integers $1\le d,h\le X$ and put
$$
 V_i(n,d)=\sum_{j=1}^d2^{d-j}a_{n+i+j}.
$$
A witness is a vector $y\in\mathbb Z^h$ satisfying
$$
 \sum_{i<h} y_i V_i(n,d)=0,\qquad
 \sum_{i<h} y_i a_{n+i}\text{ odd},
 \tag{1}
$$
where indices start at zero. Set $B=\|y\|_\infty$ and
$U=\sum_{i<h}2^i y_i$. We use natural logarithms except for
$\log_2$. The estimates below concern **exact integer equality**.

**Main consequence for primes.** Suppose $D/\ln X\to\infty$,
$D\le X$ and $H=o(\ln X)$. Sample $P$ uniformly among the primes
$P\equiv3\bmod4$ in $(X,2X]$. With probability tending to one,
every witness at $P$, simultaneously at all $D\le d\le X$
and $1\le h\le H$, satisfies
$$
 \boxed{\displaystyle B>2^{(1/2-o(1))d}.}
 \tag{2}
$$
One can take the $o(1)$ to be any $\epsilon=\epsilon_X\to0$
such that $\epsilon^2 D/\ln X\to\infty$. By choosing $H$ large
enough within this range, one also bounds every witness at the
first feasible width for any one prescribed depth $d\ge D$
with high probability, by the width law in
[first-odd.md](first-odd.md). The lower bound holds even
when the witness uses more than two columns.

At the same sampling of primes the existence of a two-column
witness at the first width gives an elementary upper bound
$3X2^d$ for the minimum height there. The rationality of the
series would raise the exponent $1/2$ in the lower bound to
$1-o(1)$, deterministically at all sufficiently large starts.
Section 4 gives bounds for arbitrary integer starts, including
a version of (2) conditional on having any odd entry in the
pairing row, for witnesses supported on two columns.

## 1. An odd numerator and a rational approximation

For $S=\sum_{m\ge1}2^{-m}\varphi(m)$ write
$$
 S_*=\sum_{m\ge3}2^{-m}a_m=\frac S2-\frac38,\qquad
 A_n=\sum_{3\le m\le n}2^{n-m}a_m,\qquad
 t_n=2^n S_*-A_n=\sum_{j\ge1}2^{-j}a_{n+j}.
$$
Thus $A_n\equiv a_n\bmod2$ and $0<t_n\le(n+2)/2$.
For every witness the integer
$$
 N=\sum_{i<h} y_i A_{n+i}
$$
is **odd**. By $V_i(n,d)=2^d t_{n+i}-t_{n+d+i}$,
$$
 \left|2^n U S_*-N\right|
 =2^{-d}\left|\sum_{i<h}y_i t_{n+d+i}\right|
 \le 3XhB\,2^{-d}.
 \tag{3}
$$
In particular $U=0$ already implies $B\ge 2^d/(3Xh)$.
For $U\ne0$ the approximation $N/(2^n U)$ has denominator in
lowest terms of exact 2-adic valuation
$$
 m=n+v_2(U).
 \tag{4}
$$
This integer will distinguish the approximations even if their
odd denominator parts have common factors.

If $S$ is rational, choose a fixed odd positive integer $q$ and
an integer $e\ge0$ with $2^e q S_*$ integral. For $n>e$,
$q(2^n U S_*-N)$ is an odd integer, including when $U=0$.
Consequently every witness satisfies
$$
 B\ge 2^d/(3qXh).
 \tag{5}
$$
In particular witnesses with $n\to\infty$ and $XhB/2^d\to0$
would prove irrationality. At the first feasible width the
two-column witness in [Section 1 of the width proof](first-odd.md#1-a-two-column-test-is-exact)
has height at most $\max_i V_i(n,d)\le 3X2^d$ for $h\le X$,
giving the upper bound stated above.

## 2. A spacing bound for finite parameters

Take $1\le H,D\le X$ and $B_0\ge1$. Consider **all** witnesses
at the starts in $(X,2X]$ satisfying
$$
 h\le H,\qquad d\ge D,\qquad B\le B_0 .
$$
Define
$$
 W=D-H-\log_2(6XH)-2\log_2 B_0.
 \tag{6}
$$
Assume $W>0$. By (3), none of these witnesses has $U=0$.
If two such witnesses have starts $n\le n'$ and different
values of $m$ in (4), then
$$
 n'-n\ge W.
 \tag{7}
$$
Indeed put $j=n'-n$ and use primes on the data of the second
witness. Multiplying (3) by $2^j|U'|$, and the second bound by
$|U|$, gives
$$
 |2^j U' N-U N'|
 \le 3X\big(2^j|U'|h B\,2^{-d}
          +|U|h'B'\,2^{-d'}\big)
 \le 6XH B_0^2\,2^{H+j-D}=2^{j-W}.
 \tag{8}
$$
Here $|U|,|U'|\le2^H B_0$. The two integer terms have valuations
$j+v_2(U')$ and $v_2(U)$, different by hypothesis, so the left
side is at least one. In fact it is at least
$2^{\min(j+v_2(U'),v_2(U))}$. When $j<W$ the determinant must
vanish, and the two rational approximations coincide exactly.

It follows that at most $1+X/W$ different values of (4) occur.
Choose one start for each value and apply (7). In particular
at most $1+X/W$ starts can have any witness with $U$ odd.
More generally, if all witnesses under consideration have
$v_2(U)\le R$, their starts lie in a union of at most $1+X/W$
integer intervals of the form $[m-R,m]$. This conclusion requires
no prime or sampling hypothesis. The trivial choice
$R=H+\log_2 B_0$ is always available.

If the first nonzero coefficient is odd, (4) is exactly its
absolute position, so $R=H-1$ suffices. In particular this applies
to all ternary vectors. For arbitrary coefficients one cannot
read $v_2(U)$ just from the first odd coefficient. For example
$(2^s-2,1)$ has first odd index one but $U=2^s$ for $s\ge2$.

## 3. Simultaneous depths and the prime sample

Take $0<\epsilon\le1/4$, and assume
$$
 H+\log_2(6XH)\le \epsilon D/2 .
 \tag{9}
$$
For each $D_i=(1+\epsilon)^iD\le X$, apply Section 2 to the
witnesses with
$$
 D_i\le d<(1+\epsilon)D_i,\qquad
 B\le 2^{(1/2-\epsilon)d}.
$$
Use $D_i$ in place of $D$ and
$B_0=2^{(1/2-\epsilon)(1+\epsilon)D_i}$.
Then $W\ge(\epsilon+2\epsilon^2)D_i-H-\log_2(6XH)
\ge\epsilon D_i/2$. Thus the sum over the depth ranges of the
numbers of distinct values in (4) is
$$
 \ll\sum_{i:D_i\le X}\frac{X}{\epsilon D_i}
 \ll \frac{X}{\epsilon^2 D}.
 \tag{10}
$$
In particular this bounds the number of starts admitting any
such witness with $U$ odd, even when $h,d$ and $y$ are chosen
after observing the start.

For the prime sample in (2), $a_P$ is odd and, with probability
$1-o(1)$, every $a_{P+i}$ for $1\le i<H$ is even. We give the
argument for all $H=o(\ln X)$, extending the shorter block used
in the width proof. Apart from $4$, the indices $n\ge3$ with
$a_n$ odd are precisely
$$
 n=p^j\quad\text{or}\quad n=2p^j,
 \qquad p\equiv3\bmod4\text{ prime},\ j\ge1 ,
 \tag{11}
$$
by the prime power formula for $\varphi$. Higher powers up to
$4X$ contribute $O(\sqrt X\ln X)$ possible indices. The number
of starts within $H$ of any of those indices is $O(H\sqrt X\ln X)$.

For a fixed positive shift $i\le H$, the number of primes
$P\in(X,2X]$ for which $P+i$ is a prime or twice a prime is
$$
 \ll \frac X{(\ln X)^2}
 \prod_{\substack{p\mid i\\ p>2}}(1-2/p)^{-1}
 +O(X^{6/100}).
 \tag{12}
$$
Indeed both integers avoid all odd prime factors up to $X^\alpha$
for small fixed $\alpha>0$. At primes not dividing $i$ there are
two forbidden residue classes, so use the
[upper sieve calculation](odd-valuations.md#11-a-sieve-in-one-progression)
with modulus one and all odd primes, as in
[the prime-pair bound](modular-height.md#3-sampling-at-prime-starts).
The proof works also on any interval of length $O(X)$ for pairs
of numbers of order $X$ each prime or twice a prime. The product
in (12) sums to $O(H)$ over $1\le i\le H$, by expanding it and
using $\prod_{p>2}(1+2/(p(p-2)))<\infty$.
Therefore the exceptional fraction of the prime sample is
$O(H/\ln X)+o(1)$, by the
[prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html).

Outside this exception every witness has $y_0$ odd by (1),
hence $U$ odd. By (10) the further exceptional fraction is
$O((\ln X)/(\epsilon^2D))$. This proves (2). The first width
is $\le H$ with probability tending to one for any prescribed
depth in the range if $H/\sqrt{6L/\ln L}\to\infty$ with
$L=\ln\ln X$, by [the width law](first-odd.md).
For instance one may use $H=\lceil L^2\rceil$ there.

## 4. Other starts, including two-column witnesses

Suppose now $1\le H\le\ln X$. Call an integer start *eligible*
if there is an odd $a_{n+i}$ for some $0\le i<H$. Write
$\mathcal A_H$ for this set of starts in $(X,2X]$. Then
$$
 |\mathcal A_H|\asymp XH/\ln X .
 \tag{13}
$$
Indeed let $M_n$ count those odd entries. By (11) and the prime
number theorem, $\sum_n M_n\asymp XH/\ln X$, the lower bound
already following from primes $3\bmod4$ in $(X+H,2X]$.
Ignoring starts near higher powers, the diagonal and (12) give
$\sum_n M_n^2\ll XH/\ln X+XH^2/(\ln X)^2$. The omitted starts
cost at most $O(H^3\sqrt X\ln X)$ in this second moment.
Cauchy–Schwarz proves the lower bound in (13), and the first
moment gives its upper bound.

Choose a start uniformly in $\mathcal A_H$. For witnesses with
parameters as in Section 2 and $v_2(U)\le R$, $0\le R\le 2X$,
the probability of existence is at most
$$
 \ll \sqrt{\frac{\ln X+R}{W}}+o(1).
 \tag{14}
$$
To prove this, take consecutive bins of length
$K=\lceil R+H+\ln X\rceil$ covering $(X,2X+H]$, allowing a shorter
last bin. Let $N_I$ count the indices in bin $I$ that are primes
or twice primes. By the diagonal and (12) for differences up to
$K$,
$$
 \sum_I N_I^2\ll X/\ln X + XK/(\ln X)^2 .
 \tag{15}
$$
Here the error $O(K X^{6/100})$ is absorbed in the second term.
Each interval $[m-R,m]$ of possible starts requires its odd entry
to lie in $[m-R,m+H]$, meeting at most three bins. The total
number of bins involved is thus $O(1+X/W)=O(X/W)$, since
$W\le X$. Apart from starts near higher prime powers, there
are at most $H\sum_I N_I$ eligible starts associated with
these bins, summing only over the bins involved. By Cauchy–Schwarz
and (15), division by (13) gives (14). The fraction near higher
powers is $O((\ln X)^2/\sqrt X)=o(1)$.

Here are three applications.

* With no restriction on the vector take $R=H+\log_2 B_0$.
  For $D/\ln X\to\infty$ and $\log_2 B_0=o(D)$, (14) tends
  to zero, simultaneously excluding such witnesses at all
  $d\ge D$, $h\le H$ on almost every eligible start.
* For a witness whose first nonzero coefficient is odd, use
  $R=H-1$. In the simultaneous depth setting of Section 3,
  replace $X/W$ in the bin argument by (10), keeping a single
  partition of the bins. The probability of finding such a
  witness of height at most $2^{(1/2-\epsilon)d}$ at any
  $d\ge D$ is $O(\sqrt{\ln X/(\epsilon^2D)})+o(1)$.
* The same last bound holds for **all two-column witnesses**.
  To see this, let the two nonzero positions be $i<j$ and
  put $s=j-i$. Positivity of the columns precludes a one-column
  witness. Factoring out $2^i$ in $U$ gives $U=2^i U_*$ with
  $U_*=y_i+2^s y_j$. When $y_i$ is odd we are done. Otherwise
  $y_j$ must be odd, and
  $$
    U_* V_i(n,d)=y_j\big(2^d C-C'\big),\qquad
    C=\sum_{r=1}^s2^{s-r}a_{n+i+r},\qquad
    C'=\sum_{r=1}^s2^{s-r}a_{n+i+d+r}.
  $$
  This follows by iterating
  $V_{i+1}=2V_i-2^d a_{n+i+1}+a_{n+d+i+1}$.
  Since $0<C'<3X2^s$ and $d>H+\log_2(3X)$ by (9),
  $v_2(2^d C-C')=v_2(C')<s+\log_2(3X)$. Thus
  $v_2(U)<j+\log_2(3X)$, and $R=H+\log_2(3X)$ suffices.
  This argument does not require that $a_n$ itself be odd.

For instance when $H=2$ and $D/\ln X\to\infty$, a uniformly
chosen eligible start has, with probability tending to one, no
witness of height at most $2^{(1/2-\epsilon)d}$ at any depth
$D\le d\le X$, for $\epsilon$ as in (2). This does not require
that eligible starts always admit witnesses.

## 5. A consequence for the gcd of two columns

Let $i<j<h$ and $g=\gcd(V_i,V_j)$. The primitive relation is
$y_i=V_j/g$, $y_j=-V_i/g$, with all other coefficients zero.
Suppose the pairing in (1) is odd for this relation. Then (2)
implies on its event
$$
 g<3X\,2^{(1/2+\epsilon)d}.
$$
The same conclusion applies under the sampling of Section 4
for all such pairs simultaneously. In particular the estimate
applies with high probability to the pair $0,J$ at the first
feasible width in the prime sample, for each prescribed $d\ge D$.

Under rationality there is a much smaller bound for all such
pairs and all sufficiently large starts. In (3) and (5) one
may replace $h$ by the number of nonzero coefficients by the
same proof. Thus $B\ge2^d/(6qX)$, and $B\le 3X2^d/g$ gives
$$
 g\le18qX^2 .
$$
Consequently an unbounded ratio $g/X^2$ along a sequence of
such pairs with odd pairing would already prove irrationality.
