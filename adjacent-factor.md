# One large factor and two adjacent tests

Use $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod 2^m$. A hit at $n$
means coprime positive $v,w$ and some $1\le m\le M$ with
$$
  vA_m(n)-w A_m(n-1)\equiv2^{m-1}\pmod {2^m},\qquad
                 |v s_n-ws_{n-1}|\le E.                        \tag{1}
$$
For $M\le n/3$ it has $\gg n/\ln n$ legal depths giving odd
current pairing by the [adjacent depth argument](adjacent-criterion.md#1-a-common-depth-and-a-single-real-phase).
When $n=p+O(1)$ with $p\in[2.45X,2.65X]$, one may instead use
$K\in[X,1.05X]$ by the same fixed progressions.

**Large factor result.** Let $p$ be any sufficiently large prime,
$a=(p-1)/2$, and let $q>\sqrt p$ be a prime divisor of $p-1$.

* At least one of $p-1,p$ gives (1) with
  $$M=\lceil\log_2(2p)\rceil,\qquad E=a/q,
                                  \qquad \max(v,w)<q.$$
* For $p\equiv3\bmod4$ one may take $p,p+1$ instead, at
  **any** $1\le M\le p/3$, with the same $E$ and height
  $$\max(v,w)< q\max(1,\lceil 2p/2^M\rceil).$$
  In particular this allows exactly one bit.

One can replace $q$ in the error and height bounds by any
real $Q$ with $p^{1/3}\le Q\le q$. Thus if $q>p^\alpha$ for a
fixed $\alpha>1/2$, one can take $E<p^{1-\alpha}/2$ at height
$<p^\alpha$ with the logarithmic cap, and at height
$<p^{1+\alpha}$ with one bit in the second case.
These are unconditional finite implications of a large factor
in a shifted prime. They use neither an assumption on the sum
$S=\sum_{i\ge1}2^{-i}\varphi(i)$ nor a separation estimate for
its binary digits.

## 1. A general transfer

Take $e=p-1$ or $p+1$ and write $b=a_e$. Define
$$
 R=\frac{a}{\gcd(a,b)},\qquad
 Q_* = \min_{d\mid R}\max(d,R/d).
$$
Let $p^{1/3}\le Q\le Q_*$, $E=a/Q$, and
$J=\max(1,\lceil2p/2^M\rceil)$. Assume that for $n=p,e$
$$
       (A_M(n-1),a_n)\not\equiv(0,0)\pmod {2^M}.               \tag{2}
$$
Then one of these two indices gives (1) at height $<JQ$.
At $M=\lceil\log_2(2p)\rceil$ condition (2) is automatic.

For either $n$, write $c=a_n$, $x=s_{n-1}$, $C=A_M(n-1)$.
Put $u=2v-w$. The recurrences give
$$
 D=v s_n-ws_{n-1}=ux-vc,\qquad
 v A_M(n)-w A_M(n-1)\equiv u C+vc\pmod {2^M}.               \tag{3}
$$
Here $c,x,s_n\gg p^{3/4}$ and $E\ll p^{2/3}$. Indeed
$\varphi(i)\gg i^{3/4}$ by the prime-power formula, since
$1-1/r\ge r^{-1/4}$ at all sufficiently large primes $r$.
Also $2s_i\le 5i/6+2$ since the even arguments take at least
one third of the geometric weights and lose a factor of two.
Thus $\max(x,s_n)\le0.9a$ for all sufficiently large $p$.

Suppose there is no hit at either index. The
$\lceil Jc/E\rceil$ points $ix/c\bmod1$, starting at $i=0$,
give, by closest circular spacing and reduction, coprime $u,v$
with
$$
                1\le u<Jc/E,\qquad |D|\le E/J.                 \tag{4}
$$
For any such $u$ and even the weaker $|D|\le E$,
$cv=ux-D$ and $cw=u s_n-2D$ give $0<v,w<JQ$.
They are coprime as $u,v$ are. Failure implies that the label
in (3) vanishes modulo $2^M$, since otherwise its first
nonzero bit gives (1).

In fact
$$
                  u<c/E,\qquad v,w<Q .                         \tag{5}
$$
Otherwise, if $u\ge c/E$, take $1\le u'\le u$ and
$v'\in\mathbb Z$ with $uv'-u'v=\sigma$, where
$\sigma=\operatorname{sign}D$ or $1$ if $D=0$. Then
$$
          u'x-v'c=(u'/u)D-\sigma c/u
$$
has magnitude at most $\max(|D|,c/u)\le E$. The bounds on the
new weights follow as before. Both labels cannot vanish modulo
$2^M$ by (2) and the unit determinant, a contradiction. Hence
$u<c/E$, and repeating the height bound with $J=1$ proves (5).

Let $i,i+1$ be the tested indices in increasing order, and
attach indices to $u,v,w,D$. The integer
$$
   I=2u_{i+1}D_i-u_i D_{i+1}
    =u_i v_{i+1} a_{i+1}-u_{i+1} w_i a_i                    \tag{6}
$$
is divisible by $2^M$: replacing each error by its corresponding
label in the left side gives $-I$ modulo $2^M$ using the label
recurrence. But by (4) and (5),
$$
      |I| < (2a_{i+1}+a_i)/J < 2p/J\le 2^M.
$$
Consequently $I=0$. If $i=p$ then $R\mid u_p v_e$.
If $i+1=p$ then $R\mid u_p w_e$. Both factors in the relevant
product are positive and $<Q$ by (5). This is impossible by
the definition of $Q_*$: take $d$ to be the gcd of $R$ with
the first factor, so $R/d$ divides the second. This proves
the transfer.

## 2. Where the large factor goes

For $e=p-1$ the prime $q>\sqrt p$ occurs to exponent one
in $p-1$. Writing $p-1=qf$ gives $f<q$ and
$\varphi(p-1)=(q-1)\varphi(f)$, hence $q\nmid b$.

For $e=p+1$ and $p\equiv3\bmod4$ we have $q\nmid p+1$.
If $q\mid\varphi(p+1)$ then there is a prime $t\mid p+1$ with
$t\equiv1\bmod q$. Write $p+1=rt$. Since $t>q$ and
$p+1\le q^2$, we have $r<q$. But $r\equiv2\bmod q$, so
$r=2$, contrary to $4\mid p+1$ and odd $t$. Also (2)
is automatic at both indices in this orientation, since $a_p$
and $A_M(p)$ are odd. Without $p\equiv3\bmod4$ the exception
$p+1=2t$ is possible, which explains the backward choice
in the first result.

In either applicable case $q\mid R$, implying $Q_*\ge q$.
The result follows.

## 3. The dyadic special case

Suppose $S$ is dyadic and put $h_n=s_{n-1}$, an integer
for all large $n$. Put $g_n=\gcd(h_n,a_n)=\gcd(h_n,h_{n+1})$.
In the backward orientation either $q\nmid g_p$, giving
$g_p\le a/q$, or $q\mid h_p$ and $q\nmid g_{p-1}$,
giving $qg_{p-1}\mid h_p$. Since $h_p<a$ this suffices.
In the forward orientation for $p\equiv3\bmod4$ use
$h_{p+1}=2h_p-a_p<a$ in the second case instead. In particular
in either applicable orientation
$$
                           \min(g_p,g_e)\le a/q.
$$
For the forward orientation both gcds are odd. The nonzero
minimum attainable absolute error at the selected index is
its gcd by Bézout, and an odd error gives precisely the one-bit
midpoint under dyadicity. Positive weights of height $O(p)$ suffice:
solve $u h_n-v a_n=g_n$ with $1\le u\le a_n/g_n$ and use
$w=2v-u$. Positivity follows as soon as $g_n\le a/q$, by
the lower bounds on $h_n,h_{n+1}$ above.
