# Concentrating the absolute tail after exact weighted cancellation

An integer combination of intact comparisons can have zero entering
slots through order $m/\ln m$ and zero weighted prefixes at a further
order $m/\ln m$ prescribed cuts beyond them. After a prescribed odd
multiplier is divided out, almost all the remaining absolute cost lies
at **one slot**. The total is at most $2+O(X^{-c})$, while rationality
would force at least $2$.

The absolute values here are taken separately at each offset **after**
combining the trials. We allow overlapping trials and integer weights.
Inside each original trial both positions, their signs and the original
odd pairing are retained.

## 1. Statement

For integer $X$ write $m=\lfloor\log_2 X\rfloor+1$, fix $0<\eta<.1$ and put
$\gamma=\eta/10$, $L=\lfloor(1+\gamma)m\rfloor$. For sufficiently
small $c_0=c_0(\eta)>0$ prescribe integers
$$
 1\le d<b_1<\cdots<b_s\le L,\qquad d+s\le c_0 m/\ln m,
             \qquad X^\gamma\le Q\le X^{2\gamma},\quad Q\text{ odd}.
$$
For example $d,s$ can both have order $m/\ln m$ with $b_s=L$
and successive cuts after $d$ at distance $O_\eta(\ln m)$.

Use the [centered integer labels](paired-reciprocal-square.md#1-result)
with both lists at their full length. We use two strict pairs at each
of $O_\eta(1)$ scales $Y$ from $X$ down to $m^{O(1)}$. Section 2
gives the precise choices, including independent prescribed factors
of the effective gaps. Write $Z_j$ for a combination of labels shifted
by $j$, and $F_j$ for the same combination of the associated signed
half-totient slots. Set
$$
 W_j=\sum_{k=1}^j2^{j-k}F_k,\qquad T_0=\sum_{j\ge1}2^{-j} F_j .
$$
At every sufficiently large $X$, for **every** initial
$2.588X\le t\le2.592X$ one can choose such a combination with integer coefficients
of total absolute value at most $X^\eta$, using only finite data.
The coefficients may depend on the initial parameter. The formal
binary moment, defined in Section 5, is nonzero. For
$c=\gamma/3$ we have
$$
 \begin{aligned}
 F_j&=0\quad(1\le j\le d),\qquad W_{b_i}=0\quad(1\le i\le s),\\
 \max_{1\le j\le L} (|W_j|+|F_j|)/Q&\le X^{-c},\qquad
 Q^{-1}\sum_{\substack{j\ge1\\j\ne L+1}}2^{-j}|F_j|\le X^{-c},\\
 |T_0|/Q\ <\ Q^{-1}\sum_{j\ge1}2^{-j}|F_j|
                   &\le |T_0|/Q+X^{-c}\le 2+2X^{-c}.
 \end{aligned}                                                   \tag{1}
$$
Subtracting successive weighted prefixes with the appropriate power
of two gives exact weighted cancellation on each intervening interval.

For the labels either $v_2(Z_j)=2+j$ for $0\le j\le d$, or a single
original comparison used in the construction has absolute centered
value exceeding $1/8$ before multiplication by $2^{m_Y}$.
Such a comparison yields a forbidden five-weight reading on its own
strict pair.
If $S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational, the latter alternative
is impossible at large scales and $T_0/Q$ is exactly $2$ or $-2$.
Thus (1) does not give a strict saving below the rationality threshold.

## 2. Original labels and effective translations

Let $Y_b\asymp m^A$ be the bottom scale chosen in Section 3, with
$A$ a sufficiently large absolute constant. Descend from $X$ to $Y_b$
by factors $X^\gamma$, shortening the last step and rounding to
integers. Successive ratios are at most $2X^\gamma$.

At each $Y$ write $m_Y=\lfloor\log_2 Y\rfloor+1$. By the
[short strict gap count](paired-reciprocal.md#2-geometry-and-short-strict-gaps)
there are $Y^\rho$ or more distinct strict gaps $G$ in $(m_Y^3,o(Y)]$
for a fixed $\rho>0$, all multiples of
$12\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln Y}\rfloor)$.
The [two original signs and odd pairing](five-weights.md#1-test-on-the-same-two-positions)
belong to each such gap. In particular for centers $i,j$ with
$i-j=G$ at depth $K$, the two positions are $+(i-1-K)$ and
$-(j-1-K)$. Outer coefficients always apply to whole comparisons.
Prescribe any integer $1\le q_Y\le Y^{\rho/3}$.
Take the closest two gaps $G_1<G_2$ in a most populated class
modulo $q_Y(10m+1)\le Y^{\rho/2}$. Then
$$
             q_Y\mid D=G_2-G_1,\qquad 10m<D\ll Y^{1-\rho/2}.
$$
Use a [common auxiliary prime](paired-reciprocal-two.md#2-the-effective-translation)
$p_*\in[m_Y^3,2m_Y^3]$ avoiding every $G_i+e$, $|e|\le3m_Y$.
Put
$$
 h=12p_*\prod_{5\le p\le m_Y/10}p,\qquad R=(2r-\iota)h ,
$$
where the product is over primes and we may take either reference
$\iota=0,1$ and any row $\lfloor Y^{.8}\rfloor\le r<2\lfloor Y^{.8}\rfloor$,
common to the two pairs. Since $h=Y^{.1/\ln 2+o(1)}$, all three
shifts $D,h,R$ lie between $10m$ and $Y^{1-\xi}$ for some absolute
$\xi>0$, on taking $A$ large enough.

Let $f(x)=\varphi(x)/2$ for $x\ge3$, $\Delta_a u(x)=u(x+a)-u(x)$,
and take the [proper-divisor entry](paired-disjoint.md#1-the-statistic)
$$
 V(x)=\sum_{\substack{e\mid x,\ 1<e<x\\(x/e,\prod_{p\le m_Y/10}p)=1}}\varphi(e).
$$
Abbreviate $P_G=\Delta_G\Delta_h\Delta_R f$. The original centered
label at physical start $t-m_Y-\iota h$ is
$$
 B_G(t)=2^{m_Y}\operatorname{ctr}\left(
       \sum_{k=1}^{m_Y}2^{-k}\Delta_G\Delta_h\Delta_R V(t-m_Y+k)
                                   \right),
$$
with $\operatorname{ctr}$ the representative in $[-1/2,1/2)$.
Its associated slot is $P_G(t)$. By
[affine cancellation](paired-disjoint.md#2-disjointness-and-exact-cancellation)
the three differences of $V$ give $-2P_G$, since $V+\varphi$ is
affine on each progression of step $h$. Indeed for
$\Pi=\prod_{p\le m_Y/10} p$, summing first over divisors of the
part coprime to $\Pi$ gives
$V(x)+\varphi(x)=x\prod_{p\mid(x,\Pi)}(1-1/p)-\mathbf1_{(x,\Pi)=1}$.
Consequently
$$
 B_G(t)\equiv-2\sum_{k=0}^{m_Y-1}2^kP_G(t-k),\qquad
 2B_G(t)-B_G(t+1)\equiv2P_G(t+1)\pmod{2^{m_Y}}.                 \tag{2}
$$
Both congruences use the same modulus. For $x\le4Y$ we have
$V(x)\le x\sum_{p\mid x,\ p>m_Y/10}1/p\ll Y/\ln m_Y$ by the
product formula and counting prime factors. Thus
$2P_G(t+1)=O(Y/\ln m_Y)=o(2^{m_Y})$, so the second congruence
is an equality if both labels have magnitude at most $2^{m_Y}/8$.
Under rationality the infinite version inside the centering is
integral, since the order of two modulo the odd denominator part
eventually divides $G$, and $2^{t-m_Y}$ absorbs the even part.
The omitted tail is uniformly $O(1/\ln m_Y)$, by the estimate on
$V$ for the next $m_Y$ slots and $V(x)\le x$ thereafter, as in the
[centered identity](paired-alternating.md#1-statement).
Hence for large scales
$$
       B_G(t)=2\sum_{j\ge1}2^{-j}P_G(t+j),\qquad
                     |B_G(t)|\le2^{m_Y}/8.                      \tag{3}
$$

Use the elementary trial $B_{G_2}(t)-B_{G_1}(t+D)$.
Its associated slot is
$$
               g_Y(t)=\Delta_D\Delta_h\Delta_R f(t)
$$
by subtraction. We use $2.588Y\le t\le2.592Y$. All physical starts,
including translations by $O(m)$ in this proof, lie inside
$[2.58Y,2.60Y]$ for large $X$, hence in the
[consecutive scan](paired-alternating.md#1-statement).
Each trial costs two original labels.

For clarity, a physical start is $3x-3+e$ with $4\mid x$ and
$0\le e\le11$. Its four times are $z=x+\ell h/3$ with
$\ell=\iota,\iota+1,2r,2r+1$. If the five readings avoid $3,4,5$
at all $z,\ldots,z+8$, the
[local bound](paired-disjoint.md#4-what-avoidance-requires)
places each $2^{3z-3}(2^G-1)S$ within $(14/1024)8^{-6}$ of an
integer. By affine cancellation the infinite comparison is their
signed sum times $2^e$ modulo one. Thus the centered
finite comparison has magnitude at most
$4\cdot2^{11}(14/1024)8^{-6}+O(1/\ln m_Y)<1/8$.
This proves the asserted implication for a large comparison.

## 3. Integer generation in a high interval

Here is the needed variation of the
[integer interpolation argument](interpolation.md#2-from-a-finite-relation-to-an-everywhere-valid-one).
Fix $\sigma=10^{-4}$. At any large prescribed size one can choose an
integer $P$ comparable to it such that
$[(1+\sigma/4)P,(1+3\sigma/4)P]$ contains powers of both two and three.
Indeed the irrational rotation by $\ln 2/\ln 3$ has bounded waiting
time to a fixed open arc, by density and a finite subcover. Find a
power of two near a power of three within relative error $\sigma/100$,
then divide the former by $1+\sigma/2$ and round.

**Lemma.** For fixed $\alpha>0$, if $k\le P^{1-\alpha}$ then the columns
$(f(t+i))_{0\le i<k}$, $P\le t\le(1+\sigma)P$, generate $\mathbb Z^k$.

A nonzero quotient would map onto a group of prime order. Suppose
therefore that a nontrivial row relation holds modulo a prime $\ell$.
Trimming zero ends gives a recurrence of width less than $k$ with
invertible end coefficients. As in
[the rank-defect argument](multiplicative-inverse.md#2-consequences-of-a-rank-defect),
it extends to a periodic sequence $U$ on the integers agreeing with
$f$ throughout $[P+k,(1+\sigma)P]$. A one-term relation gives the
zero sequence. Periodicity follows because the recurrence is
invertible on a finite state space. The dimension of the span of translates is at most $k$.
Dilation $D_a U(n)=U(an)$ cannot increase that dimension. Multiplying
by a sequence of period $p$ increases it by a factor at most $p$.
A sequence of dimension at most $b$ vanishing at $b$ consecutive
indices vanishes everywhere, by the shift recurrence.

For $\ell=2$, on multiples of three the half-totient is odd exactly
at powers of three and twice such powers. The $k$ entries of $D_3 U$
immediately before the designated power of three divided by three
vanish, while the next is nonzero, a contradiction.

For odd $\ell$, take the first $r=\lceil3\ln P/\ln\ln P\rceil$
odd primes $p$ with $p,p-1$ nonzero modulo $\ell$. They are
at most $6(r+1)2^r=P^{o(1)}$ uniformly by the
[elementary prime bound](odd-interpolation.md#3-an-elementary-uniform-bound-for-the-primes),
and $\prod_p(p-1)\ge r!>k$. Choose positive integers $a_p,b_p$ with
$a_p=O_\sigma(1)$ and $|\ln(p^{a_p}/2^{b_p})|<\sigma/100$ by
Dirichlet approximation. For the first such prime, either 3 or 5,
allow two nonproportional pairs, possible by irrationality of
$\ln p/\ln 2$ and density. Both pairs have bounded entries at this
fixed prime.

Put $V_*(n)=U(2n)$ and $h_p(n)=p-1+\mathbf1_{p\mid n}$. Then
$$
 D_{p^{a_p}}V_*=c_p h_p D_{2^{b_p}}V_*,
                     \qquad c_p=p^{a_p-1}/2^{b_p}.               \tag{4}
$$
Indeed multiplicativity gives (4) where both $2p^{a_p}n$ and
$2^{b_p+1}n$ lie in the agreement interval. This contains
$P^{1-o(1)}>(p+1)k$ consecutive choices of $n$, so the dimension
bound propagates the identity everywhere. All multipliers are units.
For the two pairs $(a,b),(a',b')$ at the first prime,
$V_*(2^{ba'}n)$ and $V_*(2^{b'a}n)$ are each nonzero exactly when
$V_*(p^{aa'}n)$ is nonzero, by iteration. Starting at the nonzero
value supplied by the designated power of two, we can therefore
increase its exponent indefinitely by $|ba'-b'a|$. Thus
$V_t=D_{2^t}V_*$ is nonzero for every $t\ge0$.

Use one pair per prime. Put $M=\prod p^{a_p}$, $B=\sum b_p$,
$c_*=\prod c_p$, $u=\prod h_p$ and $U^\sharp_t=D_M V_t$. Multiplying (4)
successively yields
$$
          U^\sharp_t=c_* u V_{t+B},\qquad D_M U^\sharp_t=c_* u(0) U^\sharp_{t+B}.
$$
The positive least periods of the nonzero $U^\sharp_t$ stabilize, since
$U^\sharp_{t+1}=D_2 U^\sharp_t$. The stable period $T$ is coprime to $M$,
since $D_M U^\sharp_t$ has period $T/(T,M)$ and the second identity
gives it least period $T$. Now $V_{t+B}=c_*^{-1}u^{-1}U^\sharp_t$.
By the [coprime-period product argument](odd-interpolation.md#1-removing-one-prime-factor),
its translate dimension is at least $\prod_p(p-1)$.
Indeed the Chinese remainder theorem allows independent translations
of all $h_p^{-1}$ and $U^\sharp_t$, and products of bases in the separate
residue variables are independent. Differences of translates of
$h_p^{-1}$ span the $p-1$ independent differences of point indicators.
This contradicts the bound $k$ and proves the lemma.

Choose this $P\asymp m^A$ and round $(1+\sigma/2)P/2.59$ to obtain
$Y_b$. Then $[P,(1+\sigma)P]$ lies inside the allowed $t$ interval.
Use $k=1+2m+D+h+R\le P^{1-\xi/2}$ at $Y_b$. For every
$J\subseteq\{1,\ldots,2m\}$ the columns
$$
                v_Y(t)=(g_Y(t+j))_{j\in J}
$$
at $Y=Y_b$ generate $\mathbb Z^{|J|}$. Indeed the map from the
lemma's coordinates to these differences is integrally surjective.
Row $j$ starts with coefficient $-1$ at $j$ and has further entries
only at larger indices, so use back substitution.

## 4. Bounds on coefficient cost

For $n=|J|>0$ and any real unit vector $\lambda$, every grid scale
satisfies
$$
                  \max_t |\lambda\cdot v_Y(t)|\ge Y/m^6.         \tag{5}
$$
Choose $j$ with $|\lambda_j|\ge n^{-1/2}$. In the expansion using
inputs $t+a$, the constant $j$ occurs just once, since all nonzero
corner shifts exceed $10m$. Choose a prime $p\in[m^4,2m^4]$ dividing
none of the nonzero $a-j$. There are $O(m^2)$ excluded primes by
counting factors. Compare the class $t\equiv-j\bmod p$ with one
avoiding all the inputs. As in the
[product averages](paired-reciprocal-block.md#62-uniform-product-averages),
the mean of $\varphi(t+a)/(t+a)$ on either class is
$$
 (1-\mathbf1_{p\mid t+a}/p)\prod_{\ell\ne p}(1-\ell^{-2})
                             +O(p\ln Y/Y),
$$
with product over primes. After removing the factor at $p$, expand
in $\mu(e)/e$ over $e\mid t+a$ coprime to $p$. The frequencies are
$1/e+O(p/Y)$ for $e\le4Y$, and extending the main term costs $O(1/Y)$.
In $\lambda\cdot v_Y(t)/t$ replacing $(t+a)/t$ by one and taking
these averages costs $O(\sqrt n(Y^{-\xi}+p\ln Y/Y))=o(1/(p\sqrt n))$
for sufficiently large $A$. Only the term at $j$ distinguishes the
main terms, by $\gg1/(p\sqrt n)$, proving (5).

By separation the convex hull of $\pm v_Y(t)$ contains the Euclidean
ball of radius $Y/m^6$. Thus a real target $z$ can be represented
at cost at most $m^6|z|/Y$, with $|\cdot|$ Euclidean norm.
Carathéodory gives at most $n+1$ terms. Rounding to nearest integers
adds $O(m)$ to the cost and leaves error $O(m^{3/2}Y)$.

At $Y_b$ an integral target of norm $m^{O_A(1)}$ can be attained
exactly at cost $m^{O_A(n)}$. Use (5) successively to pick $n$
columns at distance at least $Y_b/m^6$ from the span of preceding
ones. Their integer span has at most $(2nB+1)^n$ cosets, where
$B=O(Y_b)$ bounds each entry, by counting integer points in their
half-open fundamental parallelepiped. By Section 3 all cosets are
reachable in at most that many unit steps by signed columns, since
a shortest path has no repetition. The remaining target in the
chosen span has norm $m^{O_A(n)}$. Recover its integral coefficients
in reverse order by projecting perpendicular to the preceding span.
Each coefficient is at most $m^6/Y_b$ times the current norm in
absolute value, so subtraction increases the norm by a factor at most
$1+O(\sqrt n m^6)$ per step. This gives the asserted cost.

## 5. The profile and the remaining slot

Start with twice one trial at $X$, with labels $Z^*_j$ and
$$
 F^*_j=2g_X(t+j),\qquad T^*_j=\sum_{r\ge1}2^{-r}F^*_{j+r}.
$$
One may optionally take $t$ prime, $t\equiv3\bmod4$, and at each distinct positive
corner shift $a$ require $t+a$ divisible by two fresh primes in
$[m^2,2m^2]$ avoiding $a$. Each $a$ excludes only $O(m)$ primes.
The resulting reduced class has modulus $m^{O(1)}$, so
[Siegel–Walfisz](chen-short.md#1-a-larger-pool-of-primes)
gives $X^{1-o(1)}$ choices in the allowed interval. Only $f(t)$
is odd among the corners. Thus $g_X(t)$ is odd and (2) gives
$v_2(Z^*_0)=2$.

For general $t$, (2) gives $Z^*_0\equiv-4g_X(t)\pmod8$.
Choose $b\equiv2+2g_X(t)\bmod4$ nearest to the negative of the truncation
of $T^*_0$ through $3m$ terms. For $\delta=T^*_0+b$ we have
$|\delta|\le 2+O(X^{-2})$
by the linear bound on each input. Put $u=\lfloor\gamma m\rfloor$
and prescribe the integer vector
$$
 w_{j+1}=\begin{cases}
 2^j b+\sum_{r=1}^j2^{j-r}F^*_r=2^j\delta-T^*_j,&0\le j\le L,\\
 0,&L<j\le L+u.
 \end{cases}
$$
Then $w_1=b$ and $|w|\le X^{1+\gamma}m^{O(1)}$. On
$J'=\{1,\ldots,L+u+1\}\subseteq[1,2m]$ approximate $Qw$ by the
rounded real representations of Section 4, taking the residual as
the next target as we descend the grid. The top cost is
$QX^\gamma m^{O(1)}$, each subsequent cost $X^\gamma m^{O(1)}$
by the rounding bound and grid ratios. After the bottom rounding
the integral residual is $m^{O_A(1)}$ independently of $Q$.
Correct it exactly on
$$
                  J=\{1,\ldots,d+1\}\cup\{b_i+1:1\le i\le s\}.
$$
By Section 4 this costs at most $X^{\gamma/4}$ for small enough $c_0$.
Writing $H_j$ for the resulting combination of $g_Y(t+j)$ at all
offsets, we have
$$
 E=Qw-H,\qquad E|_J=0,\qquad \max_{J'}|E_j|\le X^{\gamma/3},
$$
since the integral correction elsewhere costs $O(Y_bX^{\gamma/4})$
in magnitude.

Take the actual labels corresponding to
$$
                       F_j=QF^*_j+2H_j-H_{j+1}.
$$
The two original labels per trial and neighboring translates keep
the cost $O(QX^\gamma m^{O(1)})\le X^\eta$. In the formal expansion
$F_j=\sum_a z_a f(a+j)$ the moment $\sum_a2^a z_a$ is
$2Q\,2^t(2^D-1)(2^h-1)(2^R-1)$ using the top shifts, since
translation by one doubles the moment and each correction vanishes
there. As $H_1=Qb$, telescoping gives
$$
              T_0=Q\delta,\qquad W_j=E_{j+1}\quad(0\le j\le L).
$$
Thus $F_j=E_{j+1}-2E_j$ through $L$, giving all exact cancellations
and the maximum bound in (1). For $L+1<j\le L+u$ both targets are
zero, so $F_j=O(QX+X^{\gamma/3})$. Beyond that use $O(X+j)$ per
original label. Hence
$$
 Q^{-1}\sum_{\substack{j\ge1\\j\ne L+1}}2^{-j}|F_j|
 \ll X^{-2\gamma/3}+X2^{-L}
          +X^{1+\gamma}m^{O(1)}2^{-L-u}\le X^{-\gamma/2}.
$$
Separating the single remaining slot and using the triangle
inequality twice proves the upper bounds in (1).

Check the individual labels through shift $d+1$. Unless a large
comparison occurs, (2) holds with equality in the recurrence,
so the correction contributes $2H_1$ to $Z_0$. Thus
$Z_0=Q(Z^*_0+2b)\equiv4Q\bmod 8$ has valuation two by oddness of $Q$, and
$2Z_j-Z_{j+1}=2F_{j+1}$ gives the other valuations. Under rationality,
(3) gives $T^*_0=Z^*_0/2\equiv-2g_X(t)\bmod4$. The finite choice of $b$
therefore gives $\delta=\pm2$, as claimed.

## 6. Strict excess over the signed magnitude

Write $F_j=\sum_a z_a f(a+j)$ after collecting all equal arguments.
At most $M\ll X^\eta$ coefficients are nonzero, and they are
integers. Their sum and first moment in $a$ vanish by the three
differences. They cannot all vanish by the formal moment.
Both signs of $F_j$ occur for
$$
                 J\le j\le2J,\qquad
                    J=\lceil C M^3 (\ln X)^4\rceil             \tag{6}
$$
with a suitable fixed $C$. This also works with arbitrarily large
multiples of $J$ up to $X$, and in particular $J>L+1$ eventually.

Indeed put $v=3J/2$ and $W=\sum_a|z_a|(a+v)$. For each sign
there is some $a_*$ of that sign with
$|z_{a_*}|(a_*+v)\ge W/(2M)$, by the two vanishing moments.
Choose a prime $p\asymp M\ln X$ dividing none of $a_*-a$ for
the other occupied indices. This is possible by taking a sufficiently
large lower constant, since the log of the product of those differences
is $O(M\ln X)$. On $j\equiv-a_*\pmod p$ in (6) the mean of $F_j$
is
$$
        -\frac{z_{a_*}(a_*+v)}{2p\zeta(2)(1-p^{-2})}
                                +O(W p\ln X/J).
$$
To check the error use $\varphi(n)/n=\sum_{d\mid n}\mu(d)/d$,
extract the $p$ factor and sum the linear weights on each progression
for $(d,p)=1$. A single divisibility condition has mean weight
$(a+v)/d+O((a+v)p/J)$, by summing the arithmetic progression,
and the reciprocal-square tail beyond $a+2J$ costs $O(1)$ per
coefficient. The common main term drops out by the vanishing moments.
The error is smaller than the surviving term since $J\gg M p^2\ln X$
with a growing margin. Choosing the two signs of $z_{a_*}$ proves
(6). The same calculation for arbitrarily large intervals with the
fixed coefficients and fixed isolating primes proves that neither
sign eventually disappears.

Since $F_j$ is integral, one term of each sign contributes at
least $2^{-2J}$ to the absolute sum. Thus
$$
 Q^{-1}\sum_{j\ge1}2^{-j}|F_j|
                  \ge |T_0|/Q+2^{1-2J}/Q.
$$
This establishes strictness in (1). In particular the error in
the upper bound cannot simply be dropped on the basis of the
first slot. At signed equality the later slots necessarily raise
the absolute cost above two.
