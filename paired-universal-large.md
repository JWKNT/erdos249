# Large values at every step and every even length

The [one-class construction](paired-alternating-large.md#7-every-step-and-every-even-length)
gives many large alternating sums for every progression. We can count
how often the **actual integer labels** must be large throughout a range
of thresholds. The count is sharp in exponential order for a bound
uniform over all lengths, as shown by the omitted tails at length two.

## 1. Result

Keep the [disjoint proper-divisor lists](paired-disjoint.md#1-the-statistic),
including the two original positions, signs and odd pairing. Average over
the full interval $I$ of $t=3n-3+j$ in the
[alternating test](paired-alternating.md#1-statement). Write
$B=\ln m$, $h=3H$, $N=\lfloor X^{.8}\rfloor$. Fix either reference
$i=0,1$, a positive integer step $q$, and an even length $M\ge2$.
Take $r_l=r_0+ql$ for $0\le l<M$, with all $r_l$ in $[0,3N]$.
In particular $r_0=N$ is allowed for $q(M-1)\le2N$. Set
$$
 \begin{aligned}
 A(t)&=\sum_{l=0}^{M-1}(-1)^l
            \operatorname{ctr}\big(D_m(2r_l)-D_m(i)\big),\\
 E(t)&=\sum_{l=0}^{M-1}(-1)^l\big(D_m(2r_l)-D_\infty(2r_l)\big).
 \end{aligned}
$$
The centered representative is in $[-1/2,1/2)$, and $2^m A(t)$
is an integer.

**Unconditional lower bound.** There are absolute $c,\delta>0$ such
that for every permitted strict gap and step $H$, all choices above,
every center $y$ on the circle, and all integers $1\le k\le\delta m/B$,
$$
             \Pr_I\big(\|A(t)-y\|\ge c k/m\big)
                          \ge \left(\frac{c}{kB}\right)^k         \tag{1}
$$
at all sufficiently large scales. The norm is distance to an integer.
The same estimate holds with $E$ in place of $A$. The successful
starts may depend on the parameters.

**Upper bound for two terms.** At $M=2$, for every fixed $a>0$
and the same range of $k$,
$$
 \Pr_I\big(|E(t)|\ge a k/m\big)
       \le \exp\big(-c_a k\ln(kB)\big),\qquad
 \Pr_I\big(|E(t)|\ge a/m\big)\ll_a 1/B .                          \tag{2}
$$
These bounds on $E$ are unconditional. Rationality would give $A=E$
exactly at all sufficiently large scales. In particular, at a
sufficiently small constant times $1/m$ the minimum over the indicated
progressions of the proportion outside the arc about zero is at least
a constant times $1/B$ for $A$, and would have order $1/B$ under
rationality. This leaves open whether the actual proportion is larger.
At some longer lengths the
[stronger lower bound](paired-alternating-large.md#6-varying-the-bias-on-the-selected-primes)
uses many possible classes per prime.

## 2. Forcing one contribution at each of $k$ primes

Let $v=t+m+1+2hr_0$, $v_l=v+2hql$, and
$\Delta_s V(z)=V(z+s)-V(z)$. The [single entering slot](paired-alternating-large.md#2-a-single-slot)
gives
$$
 \begin{aligned}
 W(t)&=2^{-m}\sum_{l=0}^{M-1}(-1)^l\Delta_G\Delta_h V(v_l)\\
     &=E(t+1)-2E(t)\equiv A(t+1)-2A(t)\pmod1.
 \end{aligned}                                                  \tag{3}
$$
Indeed the first finite and infinite slots dropped in the shift
coincide and are integral. The reference has total weight zero.

Partition $I$ without its last point into blocks of
$\lfloor X/m^3\rfloor$ consecutive integers, ignoring an incomplete
block. Fix a block with first point $t_0$. Write $U=\Pi p_*$ and
$F_U(z)=\prod_{p\mid U,\,p\mid z}(1-1/p)$ over primes. Choose a
class of $t$ modulo $U$ with $F_U(v)\ge1/4$. A positive proportion
work since the average of $F_U$ is
$\prod_{p\mid U}(1-p^{-2})\ge1/2$. On this class the numbers
$$
        a_0=2^{-m} t_0 F_U(v),\qquad
        b_0=2^{-m}(t_0+G) F_U(v+G)
$$
are fixed and bounded, with $a_0\gg1$ and $b_0\ge0$.

Let $\mathcal P$ consist of all primes $3m<p\le6m$ avoiding $qMG$.
Then $|\mathcal P|\asymp m/B$ by the prime number theorem since
$qM\le6N$ and $\ln(qMG)\le(1.8\ln2+o(1))m$. These primes are
coprime to $2h$. For any positive integer $d$ coprime to $U$ put
$$
 L_d(u)=\sum_{l=0}^{M-1}(-1)^l\mathbf1_{d\mid u+2hql},\qquad
 f_d(u)=b_0\Delta_h L_d(u+G)-a_0\Delta_h L_d(u).
$$
Each $L_d$ has mean zero modulo $d$ and magnitude at most one since
the indices selected are empty or in one class of odd step $d/(d,q)$.
In particular $f_d$ is bounded and has mean zero.

For every $p\in\mathcal P$, $L_p$ is nonzero since $p\nmid M$ and
the counts on classes of $l$ take two consecutive values. The integer
function $\Delta_h L_p$ has mean zero and is nonzero since $p\nmid h$.
Moving around the single cycle of step $G$ modulo $p$ one encounters
a negative value followed by a nonnegative one, and a positive value
followed by a nonpositive one. Hence, for either sign $s=\pm1$, one
can designate one residue $u_p\bmod p$ with $s f_p(u_p)\ge a_0$.

Take $s$ to be the sign of $y_0=\operatorname{ctr}(y)$, using either
sign at zero. Fix one designated residue per prime for this sign.
Choose any subset $\mathcal S\subset\mathcal P$ of size $k$ and
prescribe $v\equiv u_p\bmod p$ at its primes. Together with the
class modulo $U$ this fixes one class of $t$ modulo
$$
       R=UL,\qquad L=\prod_{p\in\mathcal S}p .
$$
For sufficiently small fixed $\delta\le .005$ the number of starts
on this class in the block is $J+O(1)$, where
$$
        J=X/(m^3R)\gg N X^{.02},
$$
since $\ln R\le(.1+\delta+o(1))m$. The prescribed prime sum
$$
       \nu=\sum_{p\in\mathcal S}\frac{f_p(u_p)}p
          \qquad\text{satisfies}\qquad
                 c_1 k/m\le s\nu\le C_1 k/m                    \tag{4}
$$
with absolute positive constants. We need errors on the scale
$k/m$ even at $k=1$, where the unconditioned root mean square
bound for the remaining terms could be much larger.

## 3. Keeping the other prime terms

On each of the prescribed classes use $\mathbb E_*$ and
$\|\cdot\|_{2,*}$ for the mean and root mean square in the block.
Put $Y=m^2B^2$ and
$$
                      Z=\sum_{\substack{p\le Y\\(p,R)=1}}\frac{f_p(v)}p
$$
over primes. We claim, uniformly in the prescriptions,
$$
                   \|W-\nu-Z\|_{2,*}=o(k/m).                    \tag{5}
$$
In particular we retain the random variable $Z$ in this approximation.

For any argument $z$ in (3) the [divisor expansion](paired-alternating-large.md#4-prescribing-the-prime-contributions)
gives
$$
 V(z)=zF_P(z)-\mathbf1_{(z,\Pi)=1}
     -z F_U(z)\sum_{e\mid L}\frac{\mu(e)}e\mathbf1_{e\mid z}
       \sum_{\substack{d\le4X\\(d,R)=1}}\frac{\mu(d)}d\mathbf1_{d\mid z}.
                                                                    \tag{6}
$$
The first two terms and the term $d=e=1$ disappear in (3), by
affinity on progressions of step $h$ and zero total weight.
In the last term replace $2^{-m}z F_U(z)$ by $a_0$ or $b_0$
according to side. The error at each side and shift is monotone in
$l$ and $O(m^{-3})$ since $Nh/X$ decays by a power. Both divisibility
tests together select a single class of odd step when consistent.
Thus the alternating error before the weights $1/(de)$ is $O(m^{-3})$
by partial summation. Summing it costs $O(m^{-2})$ in all, since
$\sum_{e\mid L}1/e=O(1)$ and $\sum_{d\le4X}1/d=O(m)$.
The resulting expression for $W$ up to this error is
$$
         -\sum_{e\mid L}\frac{\mu(e)}e
               \sum_{\substack{d\le4X\\(d,R)=1}}\frac{\mu(d)}d f_{ed}(v),
                                                                    \tag{7}
$$
where for $ed$ the same definition of $f$ applies since $(ed,U)=1$.

When $d=1$ the prime terms in $e$ give $\nu$, and composite $e$
cost $O((k/m)^2)$ by boundedness and the product over the $k$
primes. To treat terms with $d>1$ we will use, for $e\mid L$ and
$P\le D_0\le4X$, the estimate
$$
 \left\|\sum_{\substack{D_0<d\le4X\\(d,R)=1}}
                 \frac{\mu(d)}d f_{ed}(v)\right\|_{2,*}
         \ll \frac1{\sqrt{D_0 B}}+m\sqrt{M/J}.                  \tag{8}
$$
This is the [large sieve argument on prescribed classes](paired-alternating-large.md#5-remaining-divisors-on-the-prescribed-classes)
with a lower cutoff. We give details to keep track of the dependence
on $D_0$ and the possibly nonsmooth step $q$.

For each of the four shifts separately restrict $l$ by the
divisibility condition modulo $e$, fixed on the prescribed class.
It gives a progression of odd step $e$ since $(e,2hq)=1$.
Expand the test modulo $d$ in additive characters, writing
$\mathrm e(x)=\exp(2\pi i x)$. The zero frequency costs $O(1/D_0)$
by alternation. At a reduced frequency $u/s'$ with $s'>1$ the
coefficient before summing over $l$ is bounded by
$$
                   \sum_{d>D_0,\ s'\mid d}d^{-2}
                            \ll\frac1{s'\max(s',D_0)}.
$$
The denominator $s'$ is coprime to $R$ and exceeds $P$. Write
$t=t_*+Rj$ on the class. The frequencies $Ru/s'$ in $j$ are
distinct modulo one and have unchanged denominators. The alternating
sum over $l$ costs
$$
                 O\big(\min(M,1/\|2hqe u/s'+1/2\|)\big).
$$
Over $u\bmod s'$ the arguments before adding $1/2$ run through
all fractions of odd denominator $s''=s'/(s',q)$, each $s'/s''$
times, since $(s',2he)=1$. Summing the squares of the bound gives
$O(s'\min(s'',M))$ by summing
$(s'/s'')\min(M,s''/j)^2$ for $1\le j\le s''$ up to constant factors.

In $D\le s'<2D$ there are $O(D/B)$ possible denominators by the
[upper sieve](paired-alternating.md#3-two-estimates-used-in-the-mean-square).
The sum of squared coefficients is therefore
$O(\min(D,M)/(B\max(D,D_0)^2))$. The additive large sieve multiplies
this by $O(1+D^2/J)$ for the mean square. Sum the square roots over
dyadic $D$ from $P$ to $4X$. The part from one sums geometrically
on either side of $D_0$ using $\min(D,M)\le D$. The part from $D^2/J$
costs $O(\sqrt{M/J})$ per band. This proves (8).

With $D_0=P$, (8) shows that all terms $e>1$, $d>1$ in (7) cost
$O((k/m)/\sqrt{mB})$ in root mean square since
$\sum_{e\mid L,\,e>1}1/e\ll k/m$. With $e=1$ and $D_0=Y$ it
bounds the terms $d>Y$ by $O(1/(mB^{3/2}))$.

### Products of two unselected primes

It remains to treat $e=1$, $1<d\le Y$. The primes contribute $Z$.
As $Y<P^3$ for large $m$, all other terms with nonzero Möbius
coefficient are products of two distinct primes above $P$.
Their aggregate root mean square is $O(1/(mB))$.

To see this, use independent uniform residues of $v$ modulo the
primes through $Y$ coprime to $R$. For a product of up to four
functions $f_d$ with squarefree $d\le Y$ and $(d,R)=1$, its mean
on the prescribed class
differs from the independent mean by $O(Y^4/J)$, by the Chinese
remainder theorem and boundedness. This costs $O(X^{-c_2})$ for
an absolute $c_2>0$ even after summing with the reciprocal weights
in any of the moments through order four. Indeed the weight sum per
factor is at most $1+\ln Y$.

For the second moment of the sum over products, disjoint pairs of
primes have zero cross term by independence and mean zero.
The diagonal costs $O((\sum_{p>P}p^{-2})^2)$. For two distinct
products $pu,pw$ of primes, conditioning on the residue modulo $p$
gives conditional means $f_p(v)/u$ and $f_p(v)/w$ by averaging
each divisibility test separately. This works even when one of these
primes divides the step $q$. The conditional product mean factors
by independence. With the reciprocal weights the total of these
cross terms is $O((\sum_{p>P}p^{-2})^3)$. Since the prime counting
upper bound gives $\sum_{p>P}p^{-2}\ll1/(mB)$, this proves the
assertion. All errors above are $o(k/m)$, proving (5).

## 4. A fixed proportion on every prescribed class

Set $\alpha=\nu+y_0$ and let $V_0$ denote the variance of $Z$
in the independent model of Section 3. Then
$$
       |\alpha|\ge c_1 k/m,\qquad
       |\alpha|\le1/2+O(1/B),\qquad V_0\ll1/(mB).
$$
The first inequality uses the choice of sign. Each independent
summand of $Z$ has mean zero and absolute value $O(1/m)$. Thus
the fourth moment of $Z$ in the model is $O(V_0^2+m^{-2}V_0)$ by
expanding and retaining only pairs and fourth powers. The comparison
of moments in Section 3 gives
$$
 \mathbb E_*[(\alpha+Z)^2]=\alpha^2+V_0+O(X^{-c_2}),\qquad
 \mathbb E_*[(\alpha+Z)^4]\ll(\alpha^2+V_0)^2 .
$$
Here $m^{-2}V_0\ll\alpha^2 V_0$ even for $k=1$. By Cauchy–Schwarz
applied on the event where $(\alpha+Z)^2$ exceeds half its mean,
a fixed positive fraction of the class satisfies
$|\alpha+Z|\ge c_3 k/m$ for an absolute $c_3>0$.
Only $o(1)$ of the class has $|\alpha+Z|>3/4$, by the second
moment of $Z$. On the remaining event distance to an integer is
at least $\min(c_3 k/m,1/4)$. By (5), after decreasing the constant
we have
$$
                          \|W(t)+y\|\gg k/m                      \tag{9}
$$
on a fixed positive fraction of every prescribed class.

We may also require $v\not\equiv u_p\bmod p$ for all
$p\in\mathcal P\setminus\mathcal S$. Indeed on the prescribed class
the total excluded proportion is at most
$\sum_{p\in\mathcal P\setminus\mathcal S}(1/p+O(1/J))=O(1/B)$.
This makes the events for distinct $k$-element subsets disjoint.
For the fixed class modulo $U$, each choice of $\mathcal S$ prescribed
a fraction $\gg1/L\ge (6m)^{-k}$ up to an absolute factor.
A positive proportion of classes modulo $U$ were eligible and the
full blocks cover a proportion $1-o(1)$ of $I$. Consequently the
fraction in (9) is at least
$$
            c_4\binom{|\mathcal P|}{k}(6m)^{-k}
                     \ge c_4\left(\frac{c_5}{kB}\right)^k
$$
for absolute positive $c_4,c_5$. Finally (3) yields
$$
      \|W(t)+y\|\le\|A(t+1)-y\|+2\|A(t)-y\|,
$$
and the same for $E$. Either time can witness the lower bound,
with at most twofold counting. This proves (1).

## 5. Upper bound for length two

For any fixed slot $z=t+c'$ in the first $m$ places after the cutoff
on one of the two pairs, put
$$
 Y_z=\sum_{\substack{p>P\\p\mid z}}\frac Pp .
$$
Here $z<4X$ and the sum is over primes. We have
$\Pr_I(d\mid z)\ll1/d$ for every positive integer $d$ by counting
in $I$ when $d\le4X$ and using impossibility otherwise.
Consequently $\mathbb E_I Y_z\ll P\sum_{p>P}p^{-2}\ll 1/B$.
For $s\ge0$, expansion with nonnegative coefficients gives
$$
 \mathbb E_I\exp(sY_z)
   \ll\prod_{P<p\le4X}\left(1+\frac{\exp(sP/p)-1}{p}\right)
   \le \exp\left(C_2\frac{\exp(s)-1}{B}\right).
$$
Indeed a product of distinct divisibility indicators is the indicator
for the product divisor, so only one absolute counting constant
is needed. The last step uses convexity on $0\le P/p\le1$.

By the [proper-divisor bound](paired-disjoint.md#2-disjointness-and-exact-cancellation)
we have $V(z)\le zY_z/P$. In $E$ at length two there are eight
tails with coefficient magnitudes $2^{-m-j}$ at places $j\ge1$.
Terms with $j>m$ cost $O(1/X)$ by $V(z)\le z$. Hence
$$
            |E|\le C_3 Y_*/m+O(1/X)
$$
where $Y_*$ is a weighted average of the $Y_z$ for $1\le j\le m$
with weights proportional to $2^{-j}$. Jensen's inequality gives
the same exponential moment bound for $Y_*$, with no independence
assumption between slots, and $\mathbb E_I Y_*\ll1/B$.
For large scales $|E|\ge a k/m$ requires $Y_*\ge a k/(2C_3)$.
Taking $s=\ln(kB)$ in the exponential moment bound yields
$$
 \Pr_I(|E|\ge a k/m)
       \ll\exp\left(C_2 k-\frac{a}{2C_3} k\ln(kB)\right).
$$
Since $B\to\infty$ this gives the first bound of (2). The ordinary
mean bound at $k=1$ gives the second.
