# Avoiding a simultaneous hit at two prescribed orders

Consider the doubling map on the circle. For a real $x$ and a
positive integer $g$ put
$$
       x_t=2^t x\pmod1,\qquad
       r_t=\|x_t\|,\qquad u_t=\|x_t+x_{t+g}\| ,
$$
where $\|\cdot\|$ is distance to the nearest integer. Fix
$1/8\le\delta<1/7$. Avoidance on $[0,H]$ means
$$
                        \min(r_t,u_t)<\delta
                \qquad(0\le t\le H).                          \tag{1}
$$
We prove that only $O_\delta(g)$ of these times can have
$u_t\ge\delta$. Even a single such run can occur arbitrarily
far from both ends. For the analogous question with $k\ge3$
summands there are irrational examples avoiding a joint hit
forever. The examples concern abstract real phases only.

### Connection with the block test

In [the short block test](short-block-pairs.md#1-what-would-settle-the-problem),
at endpoints $e<f$ of gap $d=f-e$, take
$$
                    x=(2^g-1)(2^d-1)2^e S .
$$
Then the two main terms in (2) there, at orders $g,2g$ and
offset $t$, have norms $r_t,u_t$, respectively.
For example one can use $\delta=63/500=0.126$ with block
lengths
$$
           L_h=h\left\lceil\frac{j+h+13}{h}\right\rceil,
           \quad j=\lceil\log_2 X\rceil,\quad h=g,2g.
$$
Indeed the two moduli $(2^{L_h}-1)/(2^h-1)$ exceed $8192X$
and the two tail corrections are $<7/8192<0.001$ for
$h=o(\log X)$ and shifted endpoints in $[X,3X]$. If at every
offset at least one test misses the $1/8$ threshold, (1) holds.

## 1. Counting the exceptional times

Let $N$ count the times in (1) with $u_t\ge\delta$. Then
$$
           \frac{1-7\delta}{4} N\ \le\ \frac g2+5\delta.        \tag{2}
$$
In particular $N\le17g+22$ at $\delta=63/500$.

For the proof put $D_t=r_{t+g}-r_t$. The triangle inequality
on the circle in both directions gives
$$
                 D_t\ge\max(-u_t,u_t-2r_t),\qquad
                 \sum_{t=0}^H D_t\le g/2.
$$
The second bound follows by telescoping, since each $r_t\le1/2$.

Break the exceptional times into maximal runs. Attach to each
run all immediately preceding nonexceptional times back to the
previous run or the start. For a run $s,\ldots,s+m-1$, the attached
times cost at most $u_s$ in the sum of the $D_t$, since $u$ doubles
exactly from a value below $\delta$. During the run $r_t<\delta$
by (1), so $r$ doubles there too. Consequently the contribution of
the run together with its attached times is at least
$$
              \sum_{i=1}^{m-1}u_{s+i}
                          -4\delta(1-2^{-m}).                 \tag{3}
$$
If the run is followed by a nonexceptional time, the last
$u_{s+m-1}$ exceeds $(1-\delta)/2$ by the doubling map.
For $m\ge2$ the bound in (3) is therefore at least
$$
        (m-2)\delta+\frac{1-\delta}{2}-4\delta(1-2^{-m})
        \ \ge\ \frac{1-7\delta}{2}+\frac{(m-2)\delta}{2}
        \ \ge\ \frac{1-7\delta}{4}m .
$$
Here $1-2^{2-m}\le(m-2)/2$ and $\delta\ge1/8$.
If $m=1$ such a run must start at zero, since otherwise
$u_s<2\delta$. Its contribution then exceeds $(1-5\delta)/2$.

A run reaching $H$ contributes at least $(m-5)\delta$ by (3),
so it can cost an additive $5\delta$ against the linear bound.
If there is no such run the final nonexceptional times cost
less than $2\delta$ by the geometric series. This proves (2).

In particular, at fixed $g$, infinite avoidance forces
$(2^g+1)x$ to be dyadic. Indeed $u$ eventually stays below
$\delta$ and keeps doubling, hence is eventually zero. At finite
length, if $N<H+1$, there is a consecutive interval of length
$$
                     h\ge (H+1-N)/(N+1)
$$
starting at some $s$ on which $u_t<\delta$. Then
$\|2^s(2^g+1)x\|<2^{1-h}\delta$. This is a local approximation
and the interval need not extend back to the original start.

## 2. A run in the interior

Take $g\ge2$ and $x=2^{-J}/(2^g+1)$ with $J\ge4$. For $t<J$
we have $r_t\le1/(2(2^g+1))\le1/10$ and $u_t=2^{t-J}$.
For $t\ge J$ we have $u_t=0$. Thus (1) holds and there is
exactly one exceptional run ending at $J-1$, with both $J$ and
$H-J$ arbitrarily large. For a finite window one can perturb
$x$ to an irrational number while retaining avoidance and the
exceptional times $J-2,J-1$, by the strict margins there.

In fact the linear dependence on $g$ in (2) is necessary. For
$g\ge8$ set $b=\lfloor g/4\rfloor$, take any positive integer $Q$,
and put
$$
       J_i=J+i(2gQ+4),\qquad
       x=\frac1{2^g+1}\sum_{i=0}^{b-1}2^{-J_i}.
$$
In $u_t$ all terms with $J_i\le t$ disappear. If the next
$J_i$ is at least four steps away, the remaining sum is at most
$2^{-4}/(1-2^{-20})<1/8$. At $t=J_i-a$ with $1\le a\le3$,
the terms of $x_t$ from earlier $J_j$ reduce modulo one to
$$
              \frac{2^{4(i-j)-a}}{2^g+1},
$$
since $2^{2g}\equiv1\bmod(2^g+1)$ and $4(i-j)-a\ge0$.
Their sum is less than $2^{4i}/(2^g+1)<1/16$.
The current and later terms add less than $1/(2^g+1)$.
This proves avoidance, while $u_{J_i-1},u_{J_i-2}>1/5$ for
every $i$. Thus $\lfloor g/4\rfloor$ separate runs are possible,
with arbitrarily long gaps.

## 3. Three or more summands

Let $k\ge3$ and $g\ge3$ be fixed. Replace $u_t$ by
$$
             u_t^{(k)}=\left\|\sum_{j=0}^{k-1}x_{t+jg}\right\|.
$$
This is the second main term for orders $g,kg$. There is an
irrational $x$ with
$$
          \min(r_t,u_t^{(k)})\le\frac1{2(2^g-1)}<1/8
                            \qquad(t\ge0).
$$
In this example $u_t^{(k)}$ even exceeds $1/3$ at bounded gaps.

Put $B=2^g$ and choose positions $p_1=1<p_2<\cdots$ with gaps
$p_{m+1}-p_m=k-1$ except for $m=4,8,16,32,\ldots$, when the gap
is $k-2$. Set $b_{p_m}=(-1)^m$ and $b_i=0$ elsewhere. Take
$$
               x=\sum_{i\ge1} b_i B^{-i},\qquad
               c_i=\sum_{j=0}^{k-1}b_{i+j}.
$$
The real $x$ is irrational because $x+1/(B-1)$ has base-$B$
digits $1+b_i$ which are not eventually periodic. The signs
alternate, so $|c_i|\le1$. Whenever $b_i\ne0$ there are exactly
two nonzero digits in its length-$k$ window. Indeed the next
position is at distance at most $k-1$ and any two successive
gaps sum to at least $2k-3\ge k$. Thus $b_i c_i=0$.

Modulo one, $(1+B+\cdots+B^{k-1})x$ has the signed expansion
$\sum_{i\ge1}c_i B^{-i}$. At time $t=(i-1)g+h$, $0\le h<g$,
one of the two leading digits $b_i,c_i$ vanishes. Its remaining
tail has magnitude at most $2^h/(B(B-1))\le1/(2(B-1))$.
Whenever two consecutive gaps after $p_m$ both equal $k-1$,
$c_{p_m+1}$ has magnitude one. This occurs with bounded gaps.
At $i=p_m+1$, $h=g-1$, the corresponding norm is at least
$1/2-1/(2(B-1))>1/3$, as claimed.

## 4. Moving factorial orders at one fixed gap

There is a further obstruction even for $k=2$. Use the factorial
schedule of [the short block test](short-block-pairs.md),
$$
   m=\max(3,\lfloor\sqrt{\log_2 j}\rfloor),\qquad g=m!,
   \qquad j=\lceil\log_2 X\rceil.
$$
We construct an irrational real $Y$ such that for **every** large
$X$ and all integers $X\le e<f\le3X$ with $d=f-e\le g-3$,
$$
 \min_{h\in\{g,2g\}}
        \|(2^h-1)(2^d-1)2^eY\|\le1/16+o(1).                 \tag{4}
$$
This covers any fixed gap, including all the offsets allowed
in the original smaller window. It shows why infinite avoidance
at a single fixed $g$ and avoidance under the varying schedule
have different implications. It does not describe the actual $S$.

Set $X_i=2^{2^{i^2}}$, $J_i=3X_i$, and
$$
                  Y=\sum_{\substack{i\ge4\\i\ \rm even}}
                         \frac{2^{-J_i}}{2^{2i!}-1}.
$$
The partial sum through an even $i$ has denominator dividing
$2^{J_i}(2^{2i!}-1)$ and the positive remainder is less than
$2^{1-J_{i+2}}$. Rational separation proves irrationality.

For large $X$ in the $m$th range we have $X_m/2<X\le X_{m+1}/2$.
All terms $i<m$ have $J_i<e$ and $2i!\mid2g$, so they disappear
modulo one for $h=2g$. When $m$ is even, $2i!\mid g$ as well.
For both orders the terms $i>m$ contribute at most
$$
       2^{2g+f+1-J_{m+1}}=o(1)
$$
uniformly, since $f\le3X_{m+1}/2$. This already proves (4)
when $m$ is odd. For even $m$ and $e\ge J_m$, the current term
also disappears at $h=2g$. Otherwise its contribution at $h=g$
is
$$
           \frac{(2^d-1)2^{e-J_m}}{2^g+1}<1/16
$$
by $d\le g-3$. This proves (4).
