# Prescribed odd residues in equal-totient dilations

Use $a_j=\varphi(j)/2$ for $j\ge3$,
$s_j=\sum_{i\ge1}2^{-i}a_{j+i}$ and $S=\sum_{i\ge1}2^{-i}\varphi(i)$.
In [the two-window test](dilated-split.md), take
$$
 L=\ln\ln X,\quad k_*=2L-50\sqrt{L\ln L},\quad k=\lfloor k_*\rfloor,
 \quad H=\lceil XL^2 2^{-k_*}\rceil,\quad
 x=X+3H,\quad I=[x,x+H)\cap\mathbb Z.
$$
We impose an arbitrary unit modulo $3^s$ on the common value in
the four-term equations. We can also ensure the oriented common
value is large and positive.

**Theorem.** Fix an odd integer $q_0\ge1$ and $s\ge1$. There are
fixed even $P<Q<3P/2$ with $\varphi(P)=\varphi(Q)$ as follows.
Put
$$
 E_n=s_{Qn-1}-s_{Pn-1},\qquad
 V_M(n)=\sum_{j=0}^{M-1}2^{M-1-j}a_{Mn+j}.
$$
Use **any** initial state $G_x$ modulo $3^s$ and run
$$
 G_{n+1}=2^P G_n+V_P(n)-V_Q(n)\pmod{3^s}.                  \tag{1}
$$
For every unit $u$ modulo $3^s$ there is a sign $\sigma=\pm1$
and $\gg H$ integers $n\in I$ satisfying
$$
 \begin{gathered}
 (n,PQ)=1,\qquad a_{Pn}=a_{Qn},\qquad
 2^k\mid a_{Mn-j}\quad(M=P,Q,\ 1\le j\le k),\\
 \sigma G_n\equiv 2^k u\pmod{3^s},\qquad
 \sigma E_n\ge PX/32.
 \end{gathered}                                             \tag{2}
$$
This is uniform in the initial state and the target, which can
change with $X$. The final inequality can be tested with a
slightly lower threshold on the finite sums in the two-window
test.

If $S$ is rational with odd denominator part dividing $q_0$, then
$E_n$ is an integer and one initial state gives $G_n=E_n\bmod3^s$.
With that initial state $\sigma E_n/2^k$ in (2) is a **positive
integer in the prescribed unit class**. In every such class
$\gg H$ selected positions have multiplicity $\gg L^2$ for their
exact value. In particular there are $\gg H$ disjoint pairs
$n,m$ with the two simultaneous equations
$$
 s_{Qn-1}-s_{Pn-1}=s_{Qm-1}-s_{Pm-1},\qquad
 s_{Qn}-s_{Pn}=s_{Qm}-s_{Pm}.                              \tag{3}
$$
The second follows from the first by the identical totient
transitions. This forces a distribution of the common differences
in persistent four-term matches. It does not rule out persistence.

## 1. Choosing the slopes

Take $T=\operatorname{ord}_{q_0 3^s}(2)$ and a prime $p_0\equiv1\bmod3$
not dividing $T$. Choose primes $3<p<l$ with
$$
 p\equiv l\equiv-1\pmod{3T},\quad p\equiv1\pmod{p_0},
 \quad l\equiv-1\pmod{p_0},\quad p\nmid l-1.
$$
Dirichlet's theorem and the Chinese remainder theorem suffice,
choosing $p>3Tp_0$ first and then imposing $l\equiv-1\bmod p$.
With $r=\operatorname{rad}((p-1)(l-1))$, set
$$
 P=rl(p-1),\qquad Q=rp(l-1).
$$
Then $\varphi(P)=\varphi(Q)=\varphi(r)(p-1)(l-1)$,
$3\nmid PQ$, $1<Q/P<p/(p-1)$, $T\mid Q-P$ and
$p_0\mid P/(P,Q)$. Thus $2^P=2^Q\bmod q_0 3^s$.
The class $2^P$ generates the group of residues $1\bmod3$
modulo $3^s$, by $v_3(2^{P3^i}-1)=i+1$ for $i\ge0$.

We have $s_j\equiv 2^{j-1}S\bmod1$ and $2s_{j-1}=s_j+a_j$.
In the stated rational case $q_0 s_j$ is integral eventually,
so $E_n$ is integral by $T\mid Q-P$. The term
$(2^Q-2^P)s_{Qn-1}$ is in $3^s\mathbb Z$. Thus (1) gives $E_n$
modulo $3^s$ with initial state $E_x$. For $(n,PQ)=1$ the
identity $a_{Pn}=a_{Qn}$ follows by multiplicativity.

## 2. A positive proportion of nonzero states modulo three

Call $j$ a hit when $3\nmid\varphi(j)$. Count hits in each step
$n\in I$, in the two tracks $Mn+i$, $M\in\{P,Q\}$,
$0\le i<M$. An isolated single hit at step $n$ makes
$G_{n+1}-G_n$ nonzero modulo three. A step without hits leaves
$G_n$ unchanged modulo three.

Write $\delta=(\ln X)^{-1/2}$. The number of hits is
$\gg H\delta$, already in the $P$ track. Use integers $dR$ in
$[Px,P(x+H))$ with $R\equiv2\bmod3$ prime and $d\le X^{1/4}$
a squarefree product of primes $\equiv2\bmod3$ up to $X^{1/32}$.
The [prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html) with a logarithmic
saving of arbitrary order gives $\gg H/(d\ln X)$ choices of $R$
uniformly. Indeed both endpoints after division by $d$ are
$\gg X^{3/4}$ and the relative length is $\gg(\ln X)^{-2}$.
The large prime $R$ is unique. The unrestricted product
$\prod_{p'\le X^{1/32},\ p'\equiv2\bmod3}(1+1/p')$ is
$\asymp\sqrt{\ln X}$ by the same theorem and partial summation.
At least half its weight has $d\le X^{1/4}$ since the mean of
$\ln d$ is at most
$\sum_{p'\le X^{1/32}}(\ln p')/p'\le (1/32+o(1))\ln X$.
This proves the lower bound.

For $1\le J\le\sqrt{\ln X}$, the number of ordered pairs
of distinct hits at steps at distance at most $J$ is
$$
                       \ll H\delta^2 J.                       \tag{4}
$$
Indeed for $Mn+i$ and $M'(n+h)+j$, $|h|\le J$, put
$d=M(M'h+j)-M'i$. When $d\ne0$ a Selberg upper bound gives
$$
 \ll H\delta^2
 \prod_{p'\mid d,\ p'\equiv1\bmod3}(1-2/p')^{-1}.
$$
Use [the progression sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with length $H$ and two forbidden residue classes at each prime
$p'\equiv1\bmod3$ up to $H^\alpha$ for a small fixed $\alpha$,
omitting divisors of $PQd$. The congruence count is unchanged
on a translated interval. The product over all these primes before
omissions is $\asymp1/\ln H$, and $\ln H\asymp\ln X$.
For each fixed $M,M',i,j$, the nonzero integers $d$ are distinct
as $h$ varies, with $|d|\ll J$. Summing the product costs $O(J)$,
by expansion and the convergent majorant
$\prod_{p'\equiv1\bmod3}(1+2/(p'(p'-2)))$.
For $d=0$ the same track only gives the identical position.
Across tracks, proportional arguments force the $P$ argument to
be divisible by $P/(P,Q)$, hence by $p_0$, precluding a hit.
This proves (4).

Choose $J=\lfloor\epsilon/\delta\rfloor$ with $\epsilon>0$
a sufficiently small fixed constant. By (4) at least
$\gg H\delta$ hits are alone within distance $J$ of their step.
We may exclude steps within $J$ of either boundary at cost $O(J)$.
For each remaining hit at $n$, one of $[n-J+1,n]$ and
$[n+1,n+J]$ consists of nonzero states of constant class modulo
three. These chosen intervals have multiplicity at most two.
Consequently $\gg H$ states are units, uniformly in the initial
state of (1).

## 3. Lifting the residue and imposing a real sign

The number of steps where some argument in either track has
$v_3(\varphi)<s$ is $o(H)$. For example, fix any finite list of
primes $\equiv1\bmod3$ outside the divisors of $PQ$. For each
fixed track and offset the number of these primes dividing the
argument has, in the limit, the distribution of a sum of independent
Bernoulli variables of respective means $1/p'$, by the Chinese
remainder theorem. Its mean tends to infinity as the list grows
and the variance is at most the mean. Taking first $X$ large then
the list large proves the assertion.

Choose a sign $\sigma$ such that at least $\rho H$ states satisfy
$\sigma G_n\equiv 2^k u\bmod3$, with $\rho>0$ fixed by Section 2.
For any fixed modulus $W$ coprime to three and any class $b\bmod W$,
at least
$$
                 \frac{\rho H}{2W3^{s-1}}                  \tag{5}
$$
positions have $n\equiv b\bmod W$ and
$\sigma G_n\equiv 2^k u\bmod3^s$, for large $X$.
Partition into blocks of length $W3^{s-1}$, discarding the final
partial block and those containing a step with some valuation
below $s$. This costs $o(H)$ positions for fixed $W,s$.
On each retained block the class modulo three is constant, and
(1) multiplies by $2^P$ at each step. On a block with the right
class modulo three, precisely one position in the progression has
the target lift, since $(W,3)=1$.

We now choose $W,b$ to ensure $(n,PQ)=1$ and the real lower bound.
Write $(C,D)=(Q,P)$ if $\sigma=1$, and $(C,D)=(P,Q)$ otherwise.
We need $s_{Cn}>s_{Dn}$ since $2\sigma E_n=s_{Cn}-s_{Dn}$ when
the totients at $Pn,Qn$ agree.

Choose a large fixed $Y>PQ$ depending on $\rho,s$. At each prime
$p'\le Y$ other than three, choose a class of $n$ avoiding
$p'\mid Cn+1$ and, when $p'\mid PQ$, avoiding $p'\mid n$.
This is possible also at two since $C$ is even. For $1\le j\le10$
take disjoint finite sets of further primes, avoiding divisors
of $CD(Cj-D)$, with product of $(1-1/p')$ in each set below
$1/100$. Here $Cj-D\ne0$ since $1<Q/P<3/2$. Impose
$Dn+j\equiv0\bmod p'$ on set $j$. No chosen prime divides
$Cn+1$. These conditions define a class $b$ modulo the product $W$
of all imposed primes. Throughout this class
$$
 s_{Dn}\le (Dn+2)/200+2^{-10}(Dn+12)/2\le Dn/100
$$
eventually.

On the full progression in $I$, the sum of
$\sum_{p'>Y,\ p'\mid Cn+1}1/p'$ over $n$ is at most
$$
 \frac HW\sum_{p'>Y}\frac1{p'^2}+O_{P,Q}(\ln X).
$$
Indeed imposed primes contribute nothing and each other prime
has at most $H/(Wp')+1$ solutions. Thus with $Y$ large enough,
fewer than half the number in (5) have reciprocal sum exceeding
$1/4$. On the remaining positions,
$\varphi(Cn+1)/(Cn+1)\ge (2/3)(1-1/4)=1/2$, allowing for three.
Hence $s_{Cn}\ge Cn/8$. This gives $\sigma E_n\ge PX/32$
at $\gg H$ of the desired lifts. The order of choices matters
here. The constant $\rho$ is independent of $Y$ and $W$, and the
error term is negligible after fixing them.

## 4. Binary labels and four-term matches

By [the two-window estimate, Section 2](dilated-split.md#2-existence-and-persistence),
all but $o(H)$ integers in $I$ have $2^k\mid a_{Mn-j}$ for
$M=P,Q$ and $1\le j\le k$. This proves (2). Under rationality
with odd denominator part dividing $q_0$, the last $k$ steps of
the recurrence $s_i=2s_{i-1}-a_i$ give $2^k\mid q_0s_{Mn-1}$.
Since $q_0$ is odd, $2^k\mid E_n$ as an integer. The normalized
values in (2) take $O_{P,Q}(X/2^k)=O(H/L^2)$ possibilities.
Removing all values of multiplicity below $cL^2$ for sufficiently
small $c>0$ costs fewer than half the positions. Pairing within
fibers proves the multiplicity and disjoint pair claims. For
large $X$ the two tracks are separated as $H=o(X)$, and different
$n$ use disjoint positions even after the unit shift.

For an unconditional finite selection, replace the real lower
bound by $\sigma\widehat E_n\ge PX/64$, with the truncation in
the two-window test. This still gives $\gg H$ positions because
$|E_n-\widehat E_n|\ll_{P,Q}1/L$. Either selection rule in that
test, applied separately at fixed sign and initial state, uses
$O(H/L)$ classes, so still gives $\gg H$ disjoint matches.
Under rationality with **any** fixed odd denominator part every
selected match gives (3) eventually. To cover the actual residues
when that part divides $q_0$, run the selection for all $3^s$
initial states. One of them has all its selected differences in
the prescribed unit class after orientation and normalization.
Only two windows of length $O_{P,Q}(H)$ are required, without
reading the intervening totients. Under irrationality the
[separation argument](dilated-split.md#3-two-collisions-eliminate-one-unknown-phase)
still applies since it holds for arbitrary distinct pairs in $I$.
