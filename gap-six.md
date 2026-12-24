# A unit-coefficient return at gap six

There is a four-prime family with **bounded increments for each
fixed gap**. At gap six the two half-totient differences are
$3,-6$. The starting level can be read off from the preceding
copy of the block. The [finite examples](experiments/adjacent/returns/check.py)
are unconditional. Infinitude in this proof requires Dickson's
conjecture for four linear forms.

## 1. Exact identities and a visible drop

Write $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$.
Put $\Delta f_j=f_{n+j}-f_{v+j}$, $M_j=1+v_2(\Delta P_j)$
and $e_j=\Delta s_j/2^{M_j}$.
For fixed integers $b,r\ge1$ set
$$
     H=16^r,\qquad h=(H-1)/5,\qquad D=2^b h .
$$
Suppose all four numbers
$$
      p,\qquad q=Hp-h,\qquad n=2^b H p-1,\qquad
                                      v=2^b q-1                 \tag{1}
$$
are odd primes. Then $n-v=D$. Since $h$ is odd,
$$
 \begin{aligned}
   \varphi(n)-\varphi(v)&=D,\\
   \varphi(n+1)-\varphi(v+1)
       &=2^{b-1}\big(H(p-1)-(q-1)\big)=-2D .
 \end{aligned}                                                   \tag{2}
$$
Consequently $\Delta P_1=4\Delta P_{-1}$,
$\Delta s_1=4\Delta s_{-1}$ and $e_1=e_{-1}$. If $M_{-1}>b$
then $M_0=b$ since $v_2(\Delta a_0)=b-1$.

The following local conditions suffice to force
$(M_{-1},M_0,M_1)=(D,b,D+2)$:
$$
 \begin{aligned}
 2^{D-j+1}&\mid\varphi(v-j) &&(1\le j\le D),\\
 2^{D-j+1}&\mid\varphi(n-j) &&(1\le j\le D-2).
 \end{aligned}                                                   \tag{3}
$$
Assume $v>D+2$. Unwinding $D$ steps gives
$$
      2\Delta P_{-1}\equiv
       2^{D-2}\big(2\varphi(v)+\varphi(v+1)\big)\pmod{2^{D+1}}.
$$
Indeed the two unprescribed terms on the larger side are
$n-D+1=v+1$ and $n-D=v$. The parenthesis has valuation exactly
two. We have $h\equiv3\bmod16$, so $q\equiv13\bmod16$
and $v_2(\varphi(v+1))=b+1$. If $b=1$, $v\equiv1\bmod4$,
so $8\mid 2\varphi(v)$. If $b\ge2$, $v\equiv3\bmod4$, so
$2\varphi(v)$ has valuation two. This proves the claimed levels.

For $b=r=1$ the forms are $p,16p-3,32p-1,32p-7$.
Here are two instances with $K$ chosen for odd current pairing.

| $p$ | $n$ | $v$ | $K$ | Levels | Satisfies (3) |
|---:|---:|---:|---:|---|---|
| 1669 | 53407 | 53401 | 21032 | $6,1,8$ | No |
| 271849 | 8699167 | 8699161 | 3479704 | $6,1,8$ | Yes |

The [checker](experiments/adjacent/returns/check.py) verifies the
four primes, (2), all congruences, the levels and the legal
positions with odd pairing. For example the second pair uses
positions $5219462,5219456$ with half-totients $1304865,1182720$.

## 2. Infinitude subject to the four-prime conjecture

Assume that four pairwise nonproportional linear forms with
integer coefficients and positive slopes whose product has no
fixed prime divisor are simultaneously prime infinitely often.
For every fixed $b,r$, this implies infinitely many returns
(1)–(3), keeping the unit coefficients $+1,-1$.

In fact the roots of the four forms in the coordinate $n$ are
$-1,D-1,0,D$, respectively. At two use odd $p$. At three,
$H\equiv1$ and $h\equiv0$, so $p\equiv-(-1)^b\bmod3$ works.
Each larger prime excludes at most four classes. For each
argument in (3) take a distinct, sufficiently large prime
$P\equiv1\bmod 2^D$ by Dirichlet's theorem, and prescribe the
single class making the argument divisible by $P$. Its root
has coordinate in $[1,D-2]$ or $[D+1,2D]$, disjoint from the
four prime roots. Taking $P>3D$ keeps all four forms units.
The Chinese remainder theorem combines these conditions, and
the resulting progression remains admissible at every prime.
This proves the assertion.

At $\gg n/\ln n$ depths $.38v\le K\le.40v$ the
[translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $a_{n-1-K}$ odd and $a_{v-1-K}$ even. Since $D$ is fixed
and $p$ can be arbitrarily large, both positions are legal and
all three levels visible at depths $K,K+1,K+2$.

## 3. Keeping all three real differences small relative to the centers

In this conditional family one can take $b=1$, keep the middle
level **exactly one**, and let $r\to\infty$ with
$$
 \begin{gathered}
     \Delta s_1=-(5/4+o(1))n\,2^{-D},\qquad
     \Delta s_{-1}=\Delta s_1/4,\qquad
     \Delta s_0=\Delta s_1/2-D/2,\\
     |e_{-1}|=|e_1|=(5/16+o(1))n\,4^{-D}.
 \end{gathered}                                                   \tag{4}
$$
For each fixed $r$ we can choose $p$ as large as desired.
Require $\varphi(w)/w\le4^{-D}$ on the finite list
$$
        w=v+2,\ldots,n-1,\qquad w=n+2,\ldots,n+1+2D .
$$
This is compatible with (3). For each $w$ use a fresh finite
set of primes above $10D$ whose product of $1-1/P$ is below
$4^{-D}$, possible by divergence of the prime reciprocal sum.
At each impose $P\mid w$. The four candidate roots are still
avoided, and no previous condition changes. Use the conjecture
on the new admissible progression.

Now $s_{n+1}=O(n4^{-D})$ by truncation and
$$
  \Delta s_1=(1-2^{-D})s_{n+1}
       -\sum_{j=1}^{D-2}2^{-j}a_{v+1+j}
       -2^{-D}(2a_n+a_{n+1}).
$$
The finite sum is $O(n4^{-D})$, while
$2a_n+a_{n+1}=(5/4+o(1))n$ as $p\to\infty$, by (1).
This proves (4) by choosing successively larger $p$ as $r$ grows.
In particular all three real differences can be $o(n)$.
These divisibility conditions require very large centers.
There is no bound here giving $n4^{-D}\to0$.

## 4. Why six is the first gap for this mechanism

Consider four fixed positive multipliers $a,b',c,d$ on the
prime factors of $n,n+1,v,v+1$, respectively, at a fixed
positive gap. Suppose the two totient differences are bounded
as the prime factors tend to infinity. Since
$\varphi(aP)=f(a)(aP-a)$ for large prime $P$ and
$f(a)=\varphi(a)/a$, boundedness forces $f(a)=f(c)$ and
$f(b')=f(d)$. Hence the two multipliers on each side have
the same prime support by the largest-prime argument in
[the bounded coefficient proof](bounded-return.md#2-a-tuple-with-close-gaps-and-different-ratios).
The two supports are disjoint by consecutiveness, and their
union contains two. Every prime in the union divides the gap.

For a gap below six only the even gaps two and four are
possible, and the only available prime is two. One side thus
has both multipliers one and the other has positive powers
of two. Write the gap as $D$. If $n,v$ are even with
multipliers $a,c$, cancellation gives $a-c=2D$.
But the valuation of a nonzero difference of distinct powers
of two is the lesser exponent, whose power already divides
$D$. If $n,v$ are odd with multipliers $b',d$ at their
successors, cancellation gives $b'-d=5D$, impossible for
$D=2,4$ since $5$ is not $2^j-1$. This proves minimality
within this four-prime, bounded-difference construction.
