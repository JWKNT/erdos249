# A one-sided distance test with a prime partner

The [one-sided exterior observation](chen-exterior-drop.md#2-the-shorter-observation)
gives a sufficient test by taking its distance to an integer.
Here that **distance alone** gives an equivalence for a translated
version. We do not decode any candidate coefficient. Instead one
prime partner is chosen using low bits from the preceding observation.

The price is a scan. One option has the constant threshold $1/8$.
Another uses $O(X/\sqrt{\log X})$ comparisons at scale $X$, still
saving order $\sqrt{\log X}$ in the window length. The two positions
of each comparison also admit an earlier visible strict drop and
rise. Unlike the original exterior drop, the observation need not
immediately follow the rise, and we do not keep the ratio $9/8$
between the two sites on every comparison. Section 5 uses the
actual exterior multipliers to generate the partners. Section 6
gives a sign version. We do not know whether varying $w$ alone
in the original family suffices.

## 1. The comparisons

Use base two logarithms, $a_i=\varphi(i)/2$ for $i\ge3$, and
$$
 P_2=0,\quad P_i=2P_{i-1}+a_i,\quad
 T_i=\sum_{j\ge0}2^{-1-j}a_{i+j},\quad
 \theta=S-3/4,\quad S=\sum_{i\ge1}\varphi(i)2^{-i}.
$$
Use consecutive scales $X=\lfloor1.005^k\rfloor$ for all large
integers $k$. Put
$$
 h=\lfloor c\sqrt{\log X}\rfloor,\quad t=3h,\quad
 Q=\text{odd part of }\lfloor(\log X)^{1/4}\rfloor!,
 \qquad B_i=P_i\bmod 2^t ,
$$
with $c>0$ sufficiently small. Any integer $1\le r\le h$ may
serve as the step. Set
$$
 D=\lceil\log(1024QX)\rceil+r-1-t .
$$
For endpoints $i,p$ compute just
$$
 E(i,p)=\frac Q{2^t}\sum_{j=0}^{D-1}2^{-1-j}
                         (a_{p+1+j}-a_{i+1+j}).
$$
A hit means
$$
                      \|E(i,p)\|>2^{-r-2},                   \tag{1}
$$
with distance to the nearest integer. Taking $r=1$ gives $1/8$.
Since $\log Q=O((\log X)^{1/4}\log\log X)=o(h)$, in every
case $D=\log X-\Theta(\sqrt{\log X})$.

Choose the following indices by congruences as justified in
Section 3, independently of any tail measurements.

* Take $a\in[2.500X,2.501X]$ and $z\in[2.540X,2.544X]$
  with $B_a=0$ and $B_{z+j}=0$ for $0\le j\le10$.
* For each $0\le b<2^t$ take one prime $p_b\in[2.60X,2.61X]$
  with $B_{p_b}=b$ and $B_{p_b-1}=0$.

Use the following list.

1. Start at $i=a$ and advance by $r$ up to $z$, shortening the
   last step if necessary to end at $z$. Continue through
   $z+1,\ldots,z+10$ by unit steps. At every start use
   $(i,p_{B_i})$.
2. For each $b$ use $(z,p_b-1)$.

The first label is known. At the next start $i+s$ the new label
comes from
$$
     B_{i+s}\equiv2^sB_i+\sum_{j=1}^s2^{s-j}a_{i+j}\pmod{2^t}.
$$
All these entries were in the preceding observation since
$s\le r<D$. Thus the windows need only be read to the right,
keeping the individual entries needed for the label update.
The scalar $E$ alone need not determine the next label.
There are $O(X/r+2^t)=O(X/r)$ comparisons. Each has equal
labels at its endpoints.

**Criterion.** Rationality implies no late hits. Irrationality
implies that at unbounded scales **every** permitted choice of
step, anchors and primes gives a hit. The list uses only (1)
as a decision test.

## 2. Why the prime immediately after a zero label matters

Put $x_i=Q2^{i-1-t}\theta\bmod1$. We have
$P_i+T_{i+1}=2^{i-1}\theta$. Thus equal labels give
$$
     E(i,p)\equiv x_p-x_i+\text{error}\pmod1,\qquad
      |\text{error}|\le 3QX2^{-D-t}\le(6/1024)2^{-r}.          \tag{2}
$$
Here $T_m\le(m+1)/2$ bounds the truncations. Rationality
makes all the $x_i$ zero eventually, proving one direction.

If no hit occurs, every compared pair has circle distance at
most $\delta=.26\cdot 2^{-r}$. For $i=z,\ldots,z+10$ the
common partner is $p_0$. The identity $x_{i+1}=2x_i$ gives
$\|x_i\|=\|x_{i+1}-x_i\|\le2\delta$ through $z+9$.
The centered representatives double exactly through that last
site, since $6\delta<1$. In particular $\|x_z\|\le\delta/256$.

The second list now gives $\|x_{p_b-1}\|\le(1+1/256)\delta$.
One doubling bounds $\|x_{p_b}\|$ for **every** label $b$.
By the first list, each sampled $i$ from $a$ to $z$ satisfies
$$
                    \|x_i\|\le(3+1/128)\delta<.79\cdot 2^{-r}.
$$
Go backwards from $z$. If the next sampled site $i+s$ has
centered representative of magnitude at most $1/8$, the
centered representative at $i$ multiplied by $2^s$ has
magnitude below $.79$. It must equal that next representative
as a real number, since $.79+1/8<1$. This proves inductively
that
$$
              \|Q2^{a-1-t}\theta\|\le 2^{a-z}\le2^{-.039X}.
                                                                  \tag{3}
$$
In particular the loss of information in the individual
truncations is compatible with exponential accuracy at the
start of the scan.

Suppose some permitted list fails at every sufficiently late
scale. Use (3) on one such list at each scale. Consecutive
scales $X,X'$ have exponents $a-1-t,a'-1-t'$ differing by
at most $.015X$ eventually, by the ranges of $a$ and $t$.
The two corresponding rational approximations to $\theta$
have denominators $Q2^{a-1-t},Q'2^{a'-1-t'}$. Multiplying
the sum of their error bounds by
$QQ'2^{\max(a-1-t,a'-1-t')}$ gives at most
$(Q+Q')2^{-.024X}=o(1)$, since $\log Q=o(\log X)$.
Different rationals would have separation at least the
reciprocal of that multiplier. Thus they agree eventually,
giving rationality and proving the criterion.

## 3. The supply of primes

We spell out the uniformity needed here and for the earlier
drops below. In a fixed positive proportional interval of size
$\asymp X$ one may prescribe a prime $w$ in any odd class
modulo $2^e$, $1\le e\le 4h+1$, and require
$$
                 2^{4h}\mid a_{w+j}                           \tag{4}
$$
for at most $20h$ specified nonzero shifts $|j|\le X/4$,
provided the shifted arguments are positive of order $X$.
Optionally leave one further shift $|j_*|\le X/4$ distinct from the
prescribed shifts and require that $w+j_*$ avoid all the
auxiliary odd primes used in the construction. Only finitely
many fixed proportional intervals will occur.

Use the [two disjoint lists of auxiliary primes](chen-exterior-drop.md#3-choosing-multipliers-by-congruences).
For clarity, first exclude all prime divisors of the nonzero
shifts and, when needed, of the differences $j-j_*$. This
excludes $O(h\log X)$ primes. We can take $\lceil(\log X)^3\rceil$
distinct classes $1+2^{4h+1}v\bmod 2^{8h+2}$ with
$1\le v\le\lceil(\log X)^3\rceil$. As in the cited argument,
Linnik's theorem gives a different prime of size $2^{O(h)}$
from each class. Enough survive for two disjoint lists.
Within a list use a separate surviving prime $\ell$ per shift,
prescribing $w\equiv-j\bmod\ell$. These are unit classes and
keep $w+j_*$ nonzero if required.

Write $R_i$ for the two odd products. The total modulus
$2^eR_1R_2$ is at most $X^\nu$ for a sufficiently small
absolute $\nu>0$ by choosing $c$ sufficiently small. The
[Thorner–Zaman estimate, Theorem 1.1](https://arxiv.org/pdf/2108.10878v2#page=1)
applies as in the two-list argument. A real primitive character
of conductor a power of two has conductor at most eight, so
the possible exceptional character for large $X$ must still
involve an odd prime. Leave the list containing such a prime
free. Half the reduced extensions have character value $-1$,
and in the absence of an exceptional character take all
extensions of either prescription. The main term factor
is at least one in each case. The interval length divided
by the totient of the total modulus is $\gg X^{1-\nu}$,
above the required power even for exponent $32/37$, and
the relative error is below $1/2$ on taking $\nu$ sufficiently
small. Thus at least one list gives
$\gg X/(2^eR_i\ln X)$ primes.

For $p_b$ prescribe $w\equiv1+2b\bmod 2^{t+1}$ and use (4)
at the shifts $-t,\ldots,-1$. Then $B_{w-1}=0$ and $B_w=b$.
For $a,z$ no prime is needed. Force divisibility of $a_{a+j}$
and $a_{z+j}$ for $1-t\le j\le10$, including zero, by
separate congruences of the same type on each anchor.
The resulting moduli are $o(X)$, so their classes meet the
stated intervals. This proves all the required labels without
reading any of the tails.

## 4. An earlier drop on the same two positions

For **every** gap $g=p-i$ occurring in Section 1 we may also
impose a visible drop, then a one-bit rise at each of the next
$t$ steps, at an earlier depth. This assertion does not enter
the criterion. The same argument works for any prescribed
$.05X\le g\le .12X$, a range including all the gaps for large
$X$.

Take $w\in[2.44X,2.45X]$ prime $3\bmod4$ and put the two
centers at $w,w-g$. Fix $i_0$ with $h<i_0<2h$. Require (4)
for all shifts
$$
             j,\ j-g\qquad(-4h\le j\le3h),
$$
except the shifts $0,-i_0$. Use $j_*=-i_0$. The two lists
of shifts are disjoint, with at most $20h$ requirements.
The negative shifts about both centers give the desired
high divisibilities with the sole exception of $w-i_0$.
Choose $i_0$ even so that this exceptional argument is odd.

We can further require
$$
              v_2(\varphi(w-i_0))\le(\log\log X)^4 .
$$
Indeed in either progression $w=w_0+4R_i l$ the form
$w-i_0$ is primitive by the avoidance at $j_*$ and its
oddness. Its slope has 2-adic valuation two and the length
is $\gg X^{1-\nu}$. The
[exceptional predecessor estimate](chen-exterior-drop.md#4-just-one-untreated-predecessor)
applies with $Z=3X$ and $s=\lfloor(\log\log X)^2\rfloor$.
Explicitly, putting $b=\lfloor s/2\rfloor$, the fraction
with at least $s$ prime factors counted without multiplicity
is at most $2(O(\ln\ln X))^b/b!$ by summing divisibility
by products of the smallest $b$ factors. The fraction with
a divisor prime $1\bmod 2^s$ is
$O(2^{-s}\ln X+X^{\nu-1/2})$ by the small and large prime
split there. Both bounds are $o(1/\ln X)$, so primes remain
in the more numerous progression relative to its length.

The entering level is now exactly
$$
      m=1+v_2(P_{w-1}-P_{w-g-1})
        =i_0+v_2(a_{w-i_0})\in[h,2h+o(h)] .
$$
Indeed only the indicated term contributes below $4h$ bits.
The increment $a_w-a_{w-g}$ is odd, and the next $t$ increments
are divisible by $2^{4h}$. Hence the levels start
$m,1,2,\ldots,t+1$ and include $m+2$.

Choose a prime $u\equiv3\bmod4$ in $[1.44X,1.45X]$ with
$a_{u-g}$ even by the
[translated-prime estimate](pair-split.md#4-obtaining-the-odd-pairing).
The signs on $u,u-g$ have odd pairing. At depth $K=w-1-u$
the sites are the drop centers. At depth $K'=p-u$ the
two sites are exactly $p+1,i+1$ of the observation.
All intervening depths $k$ lie between $.99X-O(1)$ and
$1.17X+O(1)$, so both positions are in $[k+3,2k+2]$ with
linear slack. In particular the original drop and rise
are visible. Neither the selection of $w$ nor a measurement
at that earlier depth is required to perform (1).

## 5. Using actual exterior multipliers as all the upper partners

We can make the entire bank of partners out of the upper
centers $9N$ of exterior drops, with a change in the allowed
odd classes of the prime multiplier. The key is that **every
fourth prefix has even label**, since $a_i$ is even for
$4\mid i$, $i>4$. A bank representing the even labels suffices.

Keep $X,Q,h,t,D$ and (1) as before, but take $r$ a multiple
of four with $4\le r\le h$. Choose $n$ a power of three in
$[16\log X,48\log X]$, and put
$$
     Y=X/(6n),\quad N=6nw,\quad
     2.602X\le9N\le2.608X .
$$
Thus primes $w$ are sought in a fixed proportional interval
at scale $Y=X^{1-o(1)}$. Set $h_0=4h$, $t_0=3h_0$.
For every **even** $b$ modulo $2^t$ we can choose a prime
$w_b$ in this range, with $N_b=6nw_b$, satisfying
$$
 \begin{aligned}
      &a_{9N_b}\equiv b\pmod{2^t},\qquad
                      v_2(a_{9N_b})\le t,\\
      &2^{4h_0}\mid a_{eN_b+j}\quad(e=8,9,\quad
       -4h_0\le j\le t_0+10,\quad j\ne0,\quad
                            (e,j)\ne(9,-i_0)),                \tag{5}
 \end{aligned}
$$
where $h_0<i_0<2h_0$ is a prime coprime to $6n$. Also require
$v_2(\varphi(9N_b-i_0))\le t+2+(\log\log X)^4$. One can use the
same odd auxiliary congruences for all $b$.

Indeed $\varphi(6n)=2n$, so
$$
                 a_{9N}=9\varphi(6n)(w-1)/2=9n(w-1).
$$
For $b\ne0$ prescribe $w$ modulo $2^t$ by this formula,
and for $b=0$ take $w\equiv1+2^t\bmod 2^{t+1}$.
These are odd classes and we can lift them all to modulus
$2^{t+1}$. Use the two auxiliary lists in the
[exterior-drop construction](chen-exterior-drop.md#3-choosing-multipliers-by-congruences)
with $h_0$ instead of $h$. The additional ten shifts per
center cost only $O(h_0)$ bits in the modulus. The primes
used are larger than $1000n$, and their unit prescriptions
$6enw\equiv-j$ keep $54nw-i_0$ nonzero as there. As in
Section 3 the exceptional character, if present, involves
an odd factor. Accordingly one and the same list gives the
prime lower bound for all the odd classes.

There is a change needed in the exceptional predecessor
estimate. In each such progression $F=54nw-i_0$ is a
primitive odd linear form, bounded by $Z=3X$, whose slope
has valuation $t+2$. With $s=\lfloor(\log\log X)^2\rfloor$
the count for at least $s$ distinct prime factors and the
count for divisors $p\le\sqrt Z$, $p\equiv1\bmod2^s$, are
unchanged from Section 4. For the at most one prime factor
$p>\sqrt Z$ exclude only $p\equiv1\bmod2^{t+2+s}$. Indeed
writing $F=v p$ gives $F\equiv v\bmod v2^{t+2+s}$. The
factor $2^{t+2}$ lost to the slope leaves a proportion
at most $2^{-s}/v+1/T$ for a given odd $v\le\sqrt Z$,
where $T\gg Y^{1-\nu}$ is the progression length.
Thus the total discarded fraction is still $o(1/\ln Y)$.
On the remainder the valuation of the totient is at most
$t+2+s^2$, as required.

Consequently the original pair at $9N_b,8N_b$ has entering
level between $h_0$ and $2h_0+t+o(h)$, by the unique untreated
term. The increment is $a_{N_b}=a_{9N_b}/9$. The level drops
to at most $t+1<h_0$, then increases by one per step through
$t_0$ steps, passing the entering level plus two. These are
the visible drops with odd pairing of the exterior construction.
In particular $B_{9N_b-1}=0$, $B_{9N_b}=b$.

Now make the following changes in Section 1.

* Take $a\in[2.250X,2.251X]$ a multiple of four with $B_a=0$,
  including this residue condition in the anchor CRT.
  Use $z=8N_0+t_0$. This is a multiple of four.
* For $b\ne0$ even take $p_b=9N_b$, and take $p_0=9N_0+t_0$.
  Here the notation $p_b$ denotes a partner, no longer itself
  prime. By (5), $B_{z+j}=0$ for $0\le j\le10$ and
  $B_{p_0}=B_{p_0-1}=0$. In fact the last $t$ entries at
  each of those indices are divisible by $2^t$.
* Use both lists exactly as before with only the even labels.
  All starts up to $z$ are multiples of four. The ten later
  starts have label zero. Thus every requested label is available.

The proof in Section 2 now applies verbatim with a longer
interval, since $z-a>.05X$ and the consecutive initial
exponents still differ by less than $.015X$. The scan
contains in particular the actual comparison at
$8N_0+t_0+1,9N_0+t_0+1$ after the rise, normalized by $2^t$.
It also uses comparisons with independently chosen lower
sites. Success of the post-rise comparison alone is not
asserted.

The separate earlier drop of Section 4 is still available
for every measured gap, now between $.27X$ and $.36X$.
Use $w\in[2.52X,2.54X]$ for that argument, allowing shifts
up to $.4X$ in Section 3, which leaves its exclusion count
unchanged. Use physical primes in $[1.53X,1.54X]$. All depths
are between $.98X-O(1)$ and $1.08X+O(1)$ and the smaller
position is at least $1.17X$, giving the same slack.

## 6. Constant threshold and centered signs

For any step in either version one can instead test the same
observations at threshold $1/8$ with a short list of **odd**
scalar multipliers. At each comparison use
$$
        \|3^j E(i,p)\|>1/8,\qquad
        0\le j\le J=\lceil(r-1)/\log 3\rceil .
$$
No further coefficients are needed. Under rationality (2)
rules out all late hits since $3^J\le3\cdot2^{r-1}$. Conversely
if none hits, the centered representatives triple exactly,
since three times $1/8$ is less than $1/2$. Hence
$\|E(i,p)\|\le3^{-J}/8\le2^{-r-2}$, as required above.
For step four in Section 5 the multipliers are just $1,3,9$.

Equivalently, at least one of the two centered representatives
in $[-1/2,1/2)$ of
$$
                   1/8\ \pm\ 3^j E(i,p)
$$
must be negative to register a hit. In fact if both are
nonnegative their sum belongs to $[0,1)$ and equals $1/4$
modulo one, hence equals $1/4$. This puts the centered
representative of $3^jE(i,p)$ in $[-1/8,1/8]$. The reverse
implication is immediate.
