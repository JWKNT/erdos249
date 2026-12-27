# A positive proportion of original rows with both gains

In the [disjoint test](paired-disjoint.md#1-the-statistic),
keep the lists, cutoffs, gap, step, signs and both references
unchanged. The [short interval comparison](paired-intact-row-signs.md)
gives both gains on a common set of rows of size
$\gg N/\sqrt{\ln m}$ at some start in every $2h+2$ consecutive
starts. On longer intervals we obtain a **positive proportion
of all rows** and can increase the factor multiplying each
circular discrepancy from $.28$ to $.30$. This holds at every
legal step.

The argument compares a remote point with the original references
and then uses that point as a reference for a second comparison.
Both rows come from the original range. Each successful comparison
holds for both references on its own row.

## 1. Statement

Take the bit length $m=\lfloor\log_2 X\rfloor+1$,
$B=\ln m$, $P=m/10$ and $\Pi=\prod_{p\le P}p$ over primes.
Use any legal strict gap $G$ of the disjoint test and
$h=2p_*\Pi$, where $m^3\le p_*\le2m^3$ is prime and
$p_*\nmid G+e$ for $|e|\le3m$. Write
$$
        N=\lfloor X^{.8}\rfloor,\qquad
        L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
$$
The scan consists of the consecutive physical starts
$t=3n-3+j_0$ with $4\mid n$, $.852X\le n\le.878X$ and
$0\le j_0\le11$. For $\Delta_a F(x)=F(x+a)-F(x)$ put
$$
 \begin{aligned}
 V(x)&=\sum_{\substack{1<d<x,\ d\mid x\\ (x/d,\Pi)=1}}\varphi(d),\\
 D_k(x)&=\Delta_h\Delta_G\sum_{j=1}^k2^{-j}V(x+j),\qquad
 f(x)=D_\infty(x),\qquad W(x)=D_L(x)-f(x).
 \end{aligned}
$$
Use turns, with $\operatorname{ctr}$ denoting the representative
in $[-1/2,1/2)$ and $\|x\|=|\operatorname{ctr}(x)|$.
For $N\le r<2N$ and $i=0,1$ the three turns are
$$
 \begin{aligned}
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=f(t+2rh)-f(t+ih),\\
 U_i(t,r)&=A_i(t,r)-Y_i(t,r).
 \end{aligned}
$$

**Theorem.** Fix $0<\epsilon\le1$. At all sufficiently large
scales, every interval $I$ of at least $(2+\epsilon)Nh$
consecutive starts in the scan contains
$\gg_\epsilon |I|/h$ distinct starts at which at least
$c_\epsilon N$ rows satisfy
$$
 \boxed{\displaystyle
   \cos(2\pi U_i(t,r))-\cos(2\pi A_i(t,r))
                        \ \ge\ .30\|Y_i(t,r)\|
                   \qquad (i=0,1).}                            \tag{1}
$$
One may take $c_\epsilon=10^{-13}\epsilon$ and
$10^{-14}\epsilon |I|/h$ as a lower bound for the number of
starts. The bounds are uniform in the step and gap. For
$\epsilon>1$ use the result with $\epsilon=1$.

By [the complete phase identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
each $Y_i$ modulo one is
$$
          -2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih})\,
                    \sum_{n\ge1}\frac{\varphi(n)}{2^n} .
$$
Thus if the series is irrational, the two gains on each of
the indicated rows are strictly positive. Exact equality is
allowed in (1), and under rationality both sides eventually
vanish. The remaining rows may contribute negative gains to
the two averages.

## 2. Choosing the omitted turns

We call a row good if both comparisons satisfy (1). Integrality
of $V$ gives $f(x+1)\equiv2f(x)\pmod1$ exactly. Also
$$
   U_i(t,r)=W(t+2rh)+O(1/B)
$$
uniformly by the [reference tail bound](paired-disjoint.md#2-disjointness-and-exact-cancellation).
We first work out which values of the remote omission will
suffice.

Set $\delta=.0158$. For $y=\operatorname{ctr}(Y_i)$ and
$u=\operatorname{ctr}(U_i)$ the gain is
$2\sin(\pi y)\sin(\pi(y+2u))$. Each line below suffices
for (1) at one reference.

| Omitted turn | Complete discrepancy |
|---|---|
| $\lvert u\rvert\le .00025$ | $\lvert y\rvert\ge\delta$ |
| $.00775\le \lvert u\rvert\le .00825$ | $uy\ge0$ or $\lvert y\rvert\ge .032$ |
| $\lvert u\rvert$ within $.00025$ of $.124$ or $.248$ | $uy\ge0$ and $\lvert y\rvert\le .479$ |

Indeed zero discrepancy always suffices. In the first two lines
the sines have the same sign. For $0<|y|\le .05$ the ratio
of the gain to $|y|$ is at least
$40\sin(.05\pi)\sin(.0153\pi)>.30$, by concavity of sine.
For larger $|y|$ use $|\sin(\pi y)|\ge2|y|$ and
$|\sin(\pi(y+2u))|\ge\sin(.0335\pi)$. In the third line the
signs agree and the second sine has magnitude at least
$\sin(.0245\pi)>.075$.

### Two separated references

Let the initial complete reference turns be $a,b$ and the
initial complete remote turn be $x$. Write $a_j=2^ja$ modulo
one, and similarly for the other turns. Suppose
$$
                      d=\|a_2-b_2\|\ge .1508 .                 \tag{2}
$$
For any target $\eta$ one can choose
$$
                  u\in\{0,\pm.124,\pm.248\}                    \tag{3}
$$
depending only on $a,b,\eta$, with the following property.
For every $\|x-\eta\|<\delta$, if the two actual omitted turns
are within $.00025$ of $2^ju$ at each time $0\le j\le3$,
both references satisfy (1) together at some such time.

Take $k=2$ for $d\ge .175$ and $k=3$ otherwise.
First try $u=0$ at the times in $\{0,2,k\}$. If the first line of the
table does not cover the target neighborhood by these times,
some $x'$ in it is within $\delta$ of a reference at each time.
At times 0 and 2 it must be the same reference $a$, after
relabeling, since $4\delta+\delta<.1508$. When $k=3$,
the separation at time 3 is $2d\ge .3016>3\delta$, so $x'_3$
must also be within $\delta$ of $a_3$. Since $8\delta<1/2$,
we obtain $\|x'-a\|<2^{-k}\delta$. Consequently **every**
$x$ in the target neighborhood satisfies
$$
                    \|x-a\|<(2+2^{-k})\delta .
$$
In particular $\|x_k-b_k\|>.032$, by the respective lower bounds
$$
             .175-9\delta=.0328,\qquad
             2(.1508)-17\delta=.033 .
$$

Choose $u$ of magnitude $.992/2^k$ with the sign of
$\operatorname{ctr}(a-b)$. Its $k$-th advance has the opposite
sign and magnitude $.008$. The $b$ reference passes then by
the second line of the table. If the $a$ reference fails,
the signed discrepancy at $k$ has the initial sign of $u$ and
magnitude below $.032$. The small lift of $x-a$ doubles as
a real number through $k$, since $17\delta<1/2$.
Thus initially $x-a$ has that sign and magnitude below $.008$.
By (2), $a-b$ has distance at least $.1508/4$ from both zero
and a half-turn. Hence $x-b$ has the same centered sign as
$a-b$ and magnitude below $.479$. Both references pass at
time zero by the third line.

### Two ordered pairs

Suppose instead we can compare the same remote point against
two pairs $(a,b),(c,d)$, with $a,b,c,d$ having monotone real
lifts in an interval of length $.0001$. Ties are allowed.
For any target $\eta$ a choice of (3) again suffices, now
for one of the two pairs at time 0 or 2. The same tolerance
is required of the actual omitted turns for both pairs.

If $\|\eta-a\|\ge .032$, take $u=0$ at time zero. Otherwise
all four signed differences have magnitude below $.048$
and keep their signs after two doublings. One pair lies weakly
on a single side of $x$. Choose $u=.248$. Use time zero if
the differences for this pair are nonnegative and time 2 if
they are nonpositive.

## 3. Two spatially adjacent remote omissions

Let $s=t+2rh$ with $r$ uniform on any interval of
$\gg_\epsilon N$ consecutive integers in $[N,3N]$.
Modulo one we have the joint limiting law
$$
       (W(s),W(s+h))\ \Longrightarrow\ (Z_1-Z_0,Z_2-Z_1),       \tag{4}
$$
where $Z_0,Z_1,Z_2$ are independent with common law
$$
       \beta\delta_0+(1-\beta)\,dx,\qquad
       \beta=\exp(-1/(16\ln2))=.91377\ldots
$$
and $dx$ denotes uniform probability on the circle.
For $e=0,1$ and $0\le j\le3$,
$$
             W(s+eh+j)=2^jW(s+eh)+o(1)
                          \quad\text{in probability}.           \tag{5}
$$
These statements are uniform in the initial start, step and gap.

For clarity, (4) uses the [joint vertex law](paired-intact-many.md#1-the-vertices-on-the-common-progression)
with the sampling progression changed to stride $2h$.
Here are the details of that change. For a vertex $v$ take
$Z(v)=-\Delta_G\sum_{n>L}2^{-n}V(v+n)$, so
$W(v)=Z(v+h)-Z(v)$. In a fixed Fourier test of the three
vertices $s,s+h,s+2h$, use the
[omitted-prime calculation](paired-poisson.md#2-reduction-to-individual-large-primes)
with two labels per vertex and its own integer Fourier
coefficient. The stride is invertible at all primes above $P$
except $p_*$, whose entire cost is $O(X2^{-L}/p_*)=o(1)$.
Changing $r$ over the stated range gives prefactor drift
$O(Nh/X)$ before multiplying by the weights, with
$X2^{-L} BNh/X=o(1)$. All inputs through the first $3m$
omitted positions stay below $4X$.

For the first $K=O(\sqrt B)$ positions the label differences
are of the form $a h+bG+j-j'$, $|a|\le2$, $|b|\le1$.
Distinct labels have nonzero difference by the size of $h,G$
and by $p_*\nmid G+e$ for $|e|\le3m$. There are $O(K)$
distinct differences. Thus the [collision and CRT estimates](paired-poisson.md#3-which-primes-can-have-two-labels)
still apply, with $\gg_\epsilon N$ samples. In
[the Poisson exponent](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
each vertex with nonzero coefficient contributes two labels
and hence half the four-label exponent. The limiting Fourier
mean is $\beta$ to the power of the number of nonzero
coefficients, proving (4). Finally
$$
       W(v+1)-2W(v)=2^{-L}\Delta_h\Delta_G V(v+L+1).
$$
Each such entering term is $o(1)$ in probability by
[the one-position bound](paired-poisson.md#5-offsets-and-the-comparison-with-the-observed-lists),
giving (5) by iteration.

Put $d=\epsilon/4$ and define integer index sets
$$
 R=[N+1,N+\lfloor dN\rfloor]\cap\mathbb Z,\qquad
 Q=[5N/2,29N/10]\cap\mathbb Z .
$$
We use two consequences of (4) and (5).

* At least $.3N$ indices $l\in Q$ have
  $\|W(t+2lh)\|<.0001$, since the one-dimensional law has
  mass $\beta^2>.83$ at zero. The same holds for $N+1\le l<2N$.
* For any two prescribed choices $u_0,u_1$ of (3), at least
  $c_2 N$ indices $r\in R$, with $c_2=5\cdot10^{-12}\epsilon$,
  satisfy
  $$
       \|W(s+eh+j)-2^j u_e\|<.000245
                   \quad(e=0,1,\ 0\le j\le3).                  \tag{6}
  $$
  Indeed the independent uniform components at the two outer
  vertices alone give density at least $(1-\beta)^2$ on the
  two-dimensional torus. Prescribe both initial turns within
  $.00003$ of the chosen values. The limiting lower bound
  for the count divided by $N$ is
  $d(1-\beta)^2(.00006)^2>6\cdot10^{-12}\epsilon$.
  By (5) only $o(N)$ indices need be discarded to get (6).

The uniform reference tail error then keeps each actual
omission within the $.00025$ tolerance of §2.

## 4. Using a remote point as a new reference

Write $c=10^{-13}\epsilon$ and let $\mathcal K$ be the set of
starts in $I$ with at least $cN$ good rows. Consider a base
$t$ satisfying either of the following conditions.

* Both reference pairs beginning at $t,t+h$ satisfy (2).
* The five turns $f(t+a h)$ for $0\le a\le4$ have monotone
  lifts in an interval of length $.0001$.

Assume the sixteen starts
$$
                  t+a h+j,\qquad 0\le a\le3,\quad 0\le j\le3     \tag{7}
$$
and all $s=t+2rh$, $r\in R$, belong to $I$. We claim that
either one of (7) lies in $\mathcal K$, or at least $.1c_2N$
of these starts $s$ lie in $\mathcal K$.

Take any of the indices $l\in Q$ with small omission from §3,
and put
$$
                 q=t+2lh,\qquad \eta=f(q).
$$
Choose $u_e$ in (3) for each $e=0,1$ using §2. For separated
references use the pair beginning at $t+eh$. In the monotone
case use the two pairs beginning at $t+eh$ and $t+(e+2)h$.
These choices depend on the complete turns at the original
references and at $q$, and precede the choice of $r$.

For every $r$ satisfying (6), consider the two complete turns
$f(s),f(s+h)$. If either has distance below $\delta$ from
$\eta$, §2 gives a good row at one of the starts (7). Indeed
the remote point $s+eh+j$ corresponds to row $r$ at $t+eh+j$
and to row $r-1$ at $t+(e+2)h+j$. If both turns have distance
at least $\delta$ from $\eta$, use **the start $s$ itself**.
Its references are now $s,s+h$ and its remote point is $q$
at the legal row $l-r$, since $N\le l-r<2N$.
The small omission at $q$ makes this row good by the first
line of the table.

Suppose none of (7) lies in $\mathcal K$. At most $16cN$
values of $r$ give the first outcome, since the row index
at each fixed start in (7) is either always $r$ or always
$r-1$. Thus for each such $l$ at least $c_2N/2$ values of
$r$ give the second outcome. There are at least $.15c_2N^2$
successful pairs $(r,l)$ of this kind. For fixed $r$, their
row indices $l-r$ are distinct. The starts outside $\mathcal K$
account for at most $cN^2$ pairs. This proves the claim.
The two counts in §3 were used separately, without any
independence assumption between omissions and complete turns.

## 5. Counting the starts

Take the first $\lfloor\epsilon |I|/10\rfloor$ starts in $I$,
omit the first $2h+10$ of them, and denote the remaining interval
by $J$. All bases in $J$ and its translates by $-h-2$ and $-2$
have the required starts of §4 in $I$, since
$$
        (1-\epsilon/10)(2+\epsilon)>2+2d .
$$
The number of bases in this union satisfying either condition
of §4 is at most $C|\mathcal K|$, where
$$
            C=16+\frac{|R|}{.1c_2N}\le 6\cdot10^{11}.
$$
For the first conclusion
of §4 sum over the sixteen translations in (7). For the second
sum $\sum_{r\in R}\mathbf1_{\mathcal K}(t+2rh)$ over the bases.
The upper bound is $|R|\,|\mathcal K|$, and each such base
contributes at least $.1c_2N$.

Put $v(t)=f(t+h)-f(t)$. We have
$$
      \#\{t\in J:\|v(t)\|\ge .33325\}\le (2C+2)|\mathcal K| .  \tag{8}
$$
Indeed, at a start counted on the left, if $\|v(t-h)\|$
or $\|v(t+h)\|$ is at least $.1508$, apply the first condition
of §4 with base $t-h-2$ or $t-2$ respectively. Otherwise the
two pairs of reference turns beginning at $t-h$ and $t+h$
are separated as sets by at least
$.33325-2(.1508)=.03165>2\delta$. For each common remote point
$t-h+2rh$ with $N+1\le r<2N$ and omission of norm below $.0001$,
one pair therefore has both discrepancies of norm at least
$\delta$. This gives a good row at $t-h$ or $t+h$ with index
$r$ or $r-1$ respectively. There are at least $.3N$ choices
by §3, so at least one of these two starts lies in $\mathcal K$.
Summing gives (8).

Finally, if $[t,t+4h+20]\subset J$ contains no point counted
in (8), the centered $v$ doubles as a real number throughout
this interval. Indeed the difference of twice one centered
value and the next is integral with magnitude less than
$3(.33325)<1$. The four increments at $t,t+h,t+2h,t+3h$
therefore have the same weak sign and magnitudes at most
$.33325\cdot2^{-20}$. The five turns have the monotone lifts of
§4. There are at most $C|\mathcal K|$ such bases, and
each exceptional point in (8) removes at most $4h+21$ bases.
Thus
$$
        |J|-4h-20\le\big(C+(4h+21)(2C+2)\big)|\mathcal K|
                           \le 7\cdot10^{12}h|\mathcal K|
$$
for large scales. Since $|I|\ge(2+\epsilon)Nh$, the left side
is at least $.09\epsilon|I|$ for sufficiently large scales.
This proves the theorem.
