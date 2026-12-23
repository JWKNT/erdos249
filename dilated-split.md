# Four signed columns from two disjoint intervals

Take $a_j=\varphi(j)/2$ for $j\ge3$ and write
$$
 S=\sum_{j\ge1}2^{-j}\varphi(j),\qquad
 s_j=\sum_{i\ge1}2^{-i}a_{j+i},\qquad
 A_j(d)=\sum_{i=0}^{d-1}2^i a_{j-i}\pmod{2^d}.
$$
Fix positive integers $P<Q<3P/2$ with $\varphi(P)=\varphi(Q)$.
Examples are $(3,4)$ and $(8,10)$. For $(n,PQ)=1$ we have
$$
             a_{Pn}=a_{Qn}=\varphi(P)\varphi(n)/2.            \tag{1}
$$
We give a test with four nonzero coefficients. The span of
the endpoints is of order $X$, but only two separate intervals
of length $o(X)$ are needed. At unbounded scales under
irrationality **at most one** pair can persist. A split transfers
exactly to the same signed columns at the next depth.

## 1. Parameters and two ways to choose a match

Let $X$ run through large integers and put
$$
 L=\ln\ln X,\qquad
 k_*=2L-50\sqrt{L\ln L},\qquad k=\lfloor k_*\rfloor,\qquad
 H=\lceil XL^2 2^{-k_*}\rceil,\qquad D=3QH.
$$
Thus $H=X/(\ln X)^{2\ln2-o(1)}$. Take
$$
 I=[X+3H,X+4H)\cap\mathbb Z,\qquad
 B_n(d)=A_{Qn-1}(d)-A_{Pn-1}(d)\pmod{2^d},\qquad
 E_n=s_{Qn-1}-s_{Pn-1}.
$$
Retain $n\in I$ coprime to $PQ$ satisfying
$$
          2^k\mid a_{jn-u}\qquad(j=P,Q,\ 1\le u\le k).
                                                               \tag{2}
$$
In particular $B_n(k)=0$ for each retained $n$.
Use either one of the following selection rules.

* **Backward labels.** Take $r=\lceil\log_2(XL)\rceil$. Match
  distinct retained $n,n'$ if $B_n(r)=B_{n'}(r)$.
* **Forward sums.** Replace the two tails in $E_n$ by their
  first $r$ terms, giving $\widehat E_n$. Match distinct
  retained $n,n'$ if $|\widehat E_n-\widehat E_{n'}|\le 2^k/L$.

Test whether $B_n(D)\ne B_{n'}(D)$. For either selection rule
all data for this comparison are in the two intervals
$$
       [j(X+3H)-D,\ j(X+4H)+r],\qquad j=P,Q.
$$
The intervals are disjoint for large $X$.

**Theorem.** Each rule gives at least
$(\varphi(PQ)/(2PQ)-o(1))H$ matches with disjoint parameter
pairs at every large scale. If $S$ is rational then all the
matches eventually persist through precision $X$. If $S$ is
irrational, at unbounded scales there is at most one unordered
pair in **all** of $I$ with equal $B_n(D)$. Hence it suffices
to select any two different matches from either rule and ask
for a split of at least one. Success at unbounded scales is
equivalent to irrationality.

## 2. Existence and persistence

All but $o(H)$ integers in $I$ satisfy (2). Use the
[common two-power estimate](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
at scale $H$, in its integer version. The proof there works for
each $jn-u$ in place of the shifted argument. Indeed the counted
primes exceed $\exp((\ln\ln H)^2)$, so none divides $j$, and
each divisibility condition on $jn-u$ specifies one class for $n$.
For a squarefree product $d$ of the primes the count is still
$H/d+O(1)$, regardless of the interval start. With $L_H=\ln\ln H$
we have $L_H=L+o(1)$ and
$$
      k+1\le\lfloor2L_H-20\sqrt{2L_H\ln L_H}\rfloor
$$
for large $X$, allowing for the factor two in $a$. The cited
bound $O(H L_H^{-40})$ at each shift absorbs the $2k$ choices.
The retained set therefore has $(\varphi(PQ)/(PQ)+o(1))H$ members.

For the backward rule there are at most $2^{r-k}=O(H/L)$
labels because of (2). For the forward rule use intervals
of length $2^k/L$ on the real line. Since $0<s_j\le(j+2)/2$,
the number of occupied intervals is $O(H/L)$.
Pairing within each class proves the count in both cases.

Suppose $S$ is rational with odd denominator part $q$. For all
our endpoints $i$ and $1\le d\le X$, $q s_i$ and $q s_{i-d}$
are integers at large scales. The identity
$$
           A_i(d)\equiv 2^d s_{i-d}-s_i\pmod{2^d}          \tag{3}
$$
gives $qB_n(d)\equiv -qE_n\pmod{2^d}$. In the backward rule
$q(E_n-E_{n'})$ is divisible by $2^r$ and of size $O_q(X)=o(2^r)$.
In the forward rule $q(E_n-E_{n'})$ is divisible by $2^k$ and
of size $O_q(2^k/L+X2^{-r})=o(2^k)$ by truncation.
Thus $E_n=E_{n'}$ in either case and (3) proves persistence
because $q$ is odd.

## 3. Two collisions eliminate one unknown phase

Here no divisibility restriction on $n$ is needed. Put
$$
 x_j=2^{j(X+3H)-2-D}S\quad(j=P,Q),\qquad N=2^{(P+Q)H}.
$$
If $S$ is irrational then at unbounded scales
$$
   \|u x_Q\|\ge \kappa/N\qquad (1\le u<N),\qquad
   \kappa=2^{-P-2Q-2},                                    \tag{4}
$$
where $\|\cdot\|$ denotes distance to the nearest integer.
Indeed $x_Q=2^{QX-2}S$ and $H$ increases by zero or one
eventually, by differentiating $XL^2 2^{-k_*}$.
At successive scales $x'_Q=2^Q x_Q$ and $1\le N'/N\le 2^{P+Q}$.
If each sufficiently large scale violated (4), choose a violation
$|ux_Q-p|<\kappa/N$ each time. Then
$$
        |2^Qpu'-p'u|<\kappa(2^QN'/N+N/N')<1.
$$
The integer vanishes, making $p/(u2^{QX-2})$ eventually constant
with limit $S$, impossible.

For $n<n+d$ in $I$, put $v=n-(X+3H)$ and define
$$
           c_j=2^{jv}(2^{jd}-1)\qquad (j=P,Q).
$$
A collision of $B_n(D)$ and $B_{n+d}(D)$ implies
$$
      \|c_Q x_Q-c_P x_P\|\ll X2^{-D}                        \tag{5}
$$
by (3), $s_i\equiv2^{i-1}S\pmod1$ and $|E_n|\ll X$.
For any two distinct pairs the rows $(c_P,c_Q)$ and
$(c'_P,c'_Q)$ are linearly independent. Indeed
$$
        c_Q/c_P=2^{(Q-P)v}
          \left(2^{(Q-P)d}+\frac{2^{(Q-P)d}-1}{2^{Pd}-1}\right).
$$
The 2-adic valuation of this ratio is $(Q-P)v$, recovering $v$.
The expression in parentheses lies strictly between
$2^{(Q-P)d}$ and $2^{(Q-P)d}+1$ since $Q<2P$, recovering $d$.

Consequently $u=|c_Pc'_Q-c'_Pc_Q|$ lies in $[1,N)$, since
$0<c_j<2^{jH}$. Eliminating $x_P$ between the two instances
of (5) yields
$$
           \|u x_Q\|\ll X2^{PH-D}=o(1/N),
$$
contradicting (4) for large $X$. This proves the theorem.
The elimination avoids needing precision comparable to the
gap separating the two intervals.

The separation argument works for any integer width $H$ with
$\ln X=o(H)$, $H=o(X)$ and successive differences zero or one.
In particular a sparser selection of candidates may use a wider
interval without changing the proof.

## 4. Adjacent depths with exactly the same vector

Take a split and orient the match by $n<n'$. Give signs
$+1,-1,-1,+1$ to the respective endpoints
$$
            Qn-1,\quad Pn-1,\quad Qn'-1,\quad Pn'-1.
$$
Let $m\le D$ be the first differing precision. By (2) we have
$m\ge k+1$, and the signed sum of endpoint labels is
$2^{m-1}\bmod 2^m$. Choose fixed $Q/3<c_1<c_2<P/2$.
For $c_1X\le K\le c_2X$ subtract $K$ from each endpoint $e$
to give a column $e-K$ with sign $y_{e-K}$. For large $X$ these
four positions are in both $[K+3,2K+2]$ and $[K+4,2K+4]$.

Writing
$$
        W_d(y)=\sum_v y_v\sum_{i=1}^d 2^{d-i}a_{v+i},
$$
we now have
$$
      W_K(y)\equiv2^{m-1}\pmod{2^m},\qquad
      W_{K+1}(y)=2W_K(y)\equiv 2^m\pmod{2^{m+1}}.
$$
The equality follows by (1) since the new endpoint term cancels
at $n$ and at $n'$. Thus the shifted endpoints have their first
split exactly one bit later. Likewise the corresponding real
tail differences at the shifted endpoints are twice the
original differences.

One can choose $K$ with $F_0=\sum_v y_v a_v$ odd, which then holds
at both depths. Indeed insist that the first displayed endpoint
minus $K$ is prime congruent to $3\bmod4$. There are
$\gg X/\ln X$ such choices by the prime number theorem in fixed
progressions. By [the two-residue sieve](halfway.md#2-two-positions-within-42k-of-the-target)
only $o(X/\ln X)$ choices have another odd current entry, since
the other three differences are nonzero and $O(X)$.
Selecting a split from either rule only requires the stated
two intervals. Locating a particular $K$ can use further
totients.


## 5. At most one surviving ternary direction

In fact the separation statement of Section 3 holds among
**all nonzero ternary masks up to sign**, with a small change
in the error estimate. Put $n_0=X+3H$. For
$y\in\{-1,0,1\}^H\setminus\{0\}$ set
$$
     F_y(z)=\sum_{i=0}^{H-1} y_i z^i,\qquad
     B_y(d)=\sum_i y_i B_{n_0+i}(d),\qquad
     E_y=\sum_i y_i E_{n_0+i}.
$$
At any large scale satisfying (4) there is at most one unordered
pair $\{y,-y\}$ with $B_y(D)=0\bmod 2^D$. This stronger statement
uses no restrictions on the indices $n_0+i$.

Orient each mask to have last nonzero coefficient $+1$.
We prove that $F_y(2^Q)/F_y(2^P)$ determines $y$. Put
$p=2^P\ge8$, $q_*=2^Q\ge2p$ and $u=\deg F_y$. At $z=p,q_*$,
$$
     1-\frac1{z-1}\le z^{-u} F_y(z)\le1+\frac1{z-1}.
$$
The ratio divided by $(q_*/p)^u$ thus lies in
$[49/60,56/45]$. These ranges after multiplication by the
successive powers of $q_*/p$ are disjoint, recovering $u$.

For two masks $y,y'$ of degree $u$ let their first difference
from the top occur at $u-r$, $r\ge1$, with magnitude $a=1$ or
$2$. The leading difference and a geometric bound on all smaller
differences give
$$
 \left|\frac{F_{y'}(p)}{F_y(p)}-1\right|
 \ge \frac{a-2/7}{1+1/7}p^{-r}
 \ge \frac58\,a p^{-r},
$$
$$
 \left|\frac{F_{y'}(q_*)}{F_y(q_*)}-1\right|
 \le \frac{a+2/15}{1-1/15}q_*^{-r}
 \le \frac{17}{28}\,a p^{-r}.
$$
Since $17/28<5/8$, the two ratios cannot coincide.

Take $c_j=F_y(2^j)$ in (5). For a surviving mask the right
side is now $O(HX2^{-D})$, since $|E_y|\ll HX$. The coefficients
still satisfy $0<c_j<2^{jH}$. Two different oriented masks have
nonzero determinant by the ratio argument. Eliminating $x_P$
gives $\|u x_Q\|\ll HX2^{PH-D}=o(1/N)$ for $1\le u<N$, which
is again impossible.

## 6. Exactly $4t$ terms in shorter intervals

For fixed integer $t\ge1$, replace $H$ by
$$
          H=\left\lceil(XL^2 2^{-k_*})^{1/t}\right\rceil ,
$$
keeping $I,D,r$ and the eligibility rule of Section 1. The
proof of (2) on almost all parameters works unchanged, since
$\ln\ln H=L-\ln t+o(1)$ still leaves the required margin in $k$.
The successive changes of the new width are again zero or one.

Take disjoint $t$-subsets of the retained parameters whose sums
of $B_n(r)$ agree modulo $2^r$, and let $y$ be the difference
of their masks. There are $\gg_t H^t$ such directions up to
sign, with the implicit constant also depending on $P,Q$.
Indeed write $h$ for the number of retained parameters, and
$M=2^{r-k}$. On $\mathbb Z/M\mathbb Z$ put
$$
       f(a)=\sum_{n\ \mathrm{retained}}
          e^{2\pi i a B_n(r)/(2^k M)},\qquad
       T_j=M^{-1}\sum_a |f(a)|^{2j}.
$$
The choices of representatives in the exponent are immaterial.
By orthogonality $T_t$ counts equal sums with ordered slots and
repetition allowed, and $T_t\ge h^{2t}/M$. Fixing any two
slots to agree contributes at most $h T_{t-1}$. For opposite
signs cancel them and for equal signs use $|f(2a)|\le h$.
Thus all repeated-index choices contribute at most
$$
       2t^2 h T_t^{1-1/t}=o(T_t)
$$
by Hölder and $M=o(h^t)$. Each direction has at most $2(t!)^2$
representations, proving the count.

Under rationality all these matches persist as in Section 2,
since $t$ is fixed. Under irrationality Section 5 leaves at
most one surviving direction at unbounded scales. Hence one may
test any two different directions. Each gives $4t$ distinct
columns, and for each split the two consecutive depths and odd
pairing follow as in Section 4, using the sieve at $4t-1$
other positions.

The same conclusions hold for near matches of forward sums
with $| \sum_i y_i \widehat E_{n_0+i} |\le 2^k/L$.
For the count round each $\widehat E_n$ down to a multiple of
$2^k/(tL)$, divide by that unit, and count equal integer
$t$-sums. They have only $O_t(XL2^{-k})=o(h^t)$ possible
values, so one may use the preceding proof with a modulus
larger than the range of those sums and still $o(h^t)$.
A rounded equality gives the desired bound on the true finite
sums. The persistence proof again loses only a constant factor.

## 7. Logarithmic interval lengths with unrestricted masks

Keep $P,Q$ fixed and take any fixed odd prime $\ell\nmid PQ(Q-P)$.
Choose a single class $n\bmod M$ with $M=\ell PQ$ such that
$n\equiv1\bmod PQ$ and $(Q-P)n\equiv1\bmod\ell$.
For $a=\lceil\log_2 X\rceil$ put
$$
    h=a+\lceil\tfrac12\log_2 a\rceil+\lceil\log_2 L\rceil,
    \qquad H=Mh,\qquad D=3QH.
$$
Use the $h$ parameters of this class in $I$, without condition
(2). For the two tails in $\widehat E_n$ use
$r=a+2\lceil\log_2 a\rceil$ terms here. Seek two distinct binary
masks on the chosen parameters whose signed difference satisfies
$$
         B_y(1)=0,\qquad
         \left|\sum_i y_i\widehat E_{n_0+i}\right|\le L^{-1/2}.
$$
There are at least two different such directions up to sign.
Indeed, the forward sum of a uniform random binary mask has
variance $O(hX^2)$ by independence. At least half the masks
lie in an interval of length $O(X\sqrt h)$. Grouping by bins
of length $L^{-1/2}$ and the two values of the one-bit label
uses $O(X\sqrt{hL})=o(2^h)$ classes, so one class has three
distinct masks. Their differences give at least two directions.

Here $|E_y|\ll L^{-1/2}+hX2^{-r}=o(1)$. Thus rationality again
gives persistence since $qE_y$ is integral. The proof of
Section 5 works with this new $H$, since $H$ has bounded
successive changes and $HX2^{-2(Q-P)H}=o(1)$. In (4) just use
a smaller fixed $\kappa>0$ to accommodate the bounded ratio
of successive $N$ values. So at unbounded scales under
irrationality one of any two selected directions splits.

To see that the actual columns still permit odd pairing, choose
$K$ in the interval of Section 4 in the class
$K\equiv Pn-1\bmod\ell$. In the $P$ group all current positions
are multiples of $\ell$. Their $a$ values are even unless the
position is $\ell^j$ or $2\ell^j$, by the totient formula.
The positions lie in $[cX,CX]$ for fixed positive $c,C$, giving
only $O(1)$ possible exceptional values. Each excludes an
interval of length $O(H)$ of $K$ values, leaving an interval
of length $\gg X$ with all $P$ entries even on our class.

All current positions in the $Q$ group are congruent to
$1\bmod\ell$. Suppose the pairing were even throughout that
interval on the class. Let $n_1$ be the smallest occupied
parameter. As $K$ varies on the class, the index
$v=(Q n_1-1-K-1)/\ell$ runs through consecutive integers.
The sequence $a_{1+\ell v}\bmod2$ therefore obeys a nontrivial
recurrence on a segment of length $\gg X$, with shifts
$Q(n-n_1)/\ell$ for the occupied parameters. Its order
$d$ is $O(H)$ and its end coefficients are nonzero.

As in [the parity argument](modular-masks.md#4-odd-parity-for-any-nonzero-mask-difference),
extend this segment to a bi-infinite solution. In the middle
third of the corresponding interval of arguments choose a
square $p^2$ of a prime $p\equiv1\bmod\ell$,
$p\equiv3\bmod4$, by the prime number theorem in fixed
progressions. Then $p^2+2\ell p j$, $0\le j\le d$, are in
the interval and below $p^3$, since $d=O(\log X)$.
The first normalized totient is odd and the next $d$ are even
because they are odd multiples of $p$ which are not powers
of $p$. The sampled sequence has recurrence order at most $d$
by restriction of translates of the extension. This forbids
a one followed by $d$ zeros, also for $d=0$ when the extension
is identically zero. This contradiction proves the odd pairing.
The shift to the next depth is still exact by (1).


## 8. Removing the last possible exception

With a constant increase in precision, **any one match** works.
In Sections 1, 6 or 7 change the interval and precision to
$$
          n_0=X+9H,\qquad I=[n_0,n_0+H),\qquad D=9QH .
$$
Use the corresponding start shift in the sampled intervals,
which are now $[jn_0-D,j(n_0+H)+r]$ for $j=P,Q$.
The selection, parity and rational persistence arguments do not
change. Under irrationality, at unbounded scales there are no
nonzero ternary masks whatsoever with $B_y(D)=0\bmod 2^D$.

Indeed, first apply the separation proof of Sections 3 and 5
at the enlarged width $3H$, using the full interval
$[X+9H,X+12H)$. It gives at most one surviving direction at
unbounded scales. For the logarithmic width the same bounded
ratio modification as in Section 7 applies. In all cases
$H$ is nondecreasing and
$$
           H'=H(X+H(X))=(1+o(1))H(X)
$$
by the explicit formulas for the widths. The new test intervals
for $X$ and $X'=X+H(X)$ are disjoint, since the latter starts
at $X+H+9H'\ge n_0+H$. Both are inside the enlarged interval
for large $X$, since $X+H+10H'\le X+12H$. Any survivor at the
second scale also vanishes at the smaller precision $D$ of the
first scale. A survivor in each interval would therefore give
two nonzero masks on disjoint supports in the enlarged interval,
contrary to uniqueness up to sign. At least one of the two
scales has the required full separation.

This proves equivalence for every selection rule, even one
depending on the high labels. In particular it works for the
first repeated low label of Section 1.
