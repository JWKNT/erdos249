# Two shorter residues at an index and near half the index

The [shorter sign words](sign-words.md) give many positive signs
at lengths a slowly growing amount below the one-residue test.
Those signs by themselves are compatible with rationality.
Here is an exact test at such shorter lengths. It compares just
two residues of the **same length** at separated starts.
One is near half the other. A deterministic change of the second
start at alternate steps is used in the converse.

Write $a_i=\varphi(i)/2$ for $i\ge3$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$, $S=\sum_{i\ge1}2^{-i}\varphi(i)$.
For a large dyadic integer $X$ write $L=\ln X$, $B=\ln L$.
Put $h=\ln B$ and take
$$
 y=L/h,\quad P=\prod_{p\le y}p,\qquad
 j=\lfloor\sqrt h\rfloor,\quad q=j!,\qquad
 d=\lfloor\log_2(qXh^2/B)\rfloor,\qquad M=2^d+1.
$$
In particular $q=B^{o(1)}$, $P=X^{o(1)}$ and
$d=\log_2 X-(1-o(1))\log_2 B$.
Only the scale $X$ sets the parameters.

For every integer $n\in[X,8X]$ let
$$
 \begin{aligned}
 m(n)&=n-P\left(\left\lfloor\frac n{2P}\right\rfloor+
                                      \mathbf1_{n\ {\rm odd}}\right),
      & m(n)&=n/2+O(P),\\
 C(i)&=\sum_{v=1}^d 2^{d-v}a_{i+v},&
 Z(i)&=q C(i)/M\pmod1 .
 \end{aligned}
$$
Let $\|\cdot\|$ denote distance to the nearest integer.

**Theorem.** The following are equivalent.

1. $S$ is irrational.
2. At unbounded dyadic scales there is an $n$ with
   $$
                    \| Z(n)-2 Z(m(n))\|>1/6.                 \tag{1}
   $$
3. At unbounded dyadic scales the following comparison of two
   four-bit labels succeeds somewhere. Use $[0,1)$ representatives
   and $b(i)=\lfloor16 Z(i)\rfloor$, $b'(i)=\lfloor16\{2 Z(i)\}\rfloor$.
   The comparison is
   $$
              \left\|\frac{b(n)-b'(m(n))}{16}\right\|>1/16.
                                                                  \tag{2}
   $$

Equivalently one can use the [fixed multiplier](one-residue.md#3-a-fixed-multiplier-and-a-fixed-fraction)
formulation, keeping $q$ constant throughout and requiring unbounded
success for every fixed positive integer $q$.

Every query in these tests uses only the two $d$-term blocks of
totients with disjoint supports. No argument beyond $n+d$ is used.
The latest argument is below $n+\log_2 n$ by a diverging amount.
The total number of terms in the two blocks is still about
$2\log_2 X$. Each individual residue lies in the shorter-length
regime. We do not prove that the comparisons succeed on unbounded
scales.

## 1. A uniform use of the small prime factors

At this scale put $\theta_i=q s_i\bmod1$. Then
$\theta_{i+1}=2\theta_i\bmod1$. The exact formula is
$$
             Z(i)=\theta_i-\frac{q(s_i+s_{i+d})}{M}\pmod1 .    \tag{3}
$$
The Euler product gives, uniformly over **every** $n$ with $m=m(n)$,
$$
        \big\|Z(n)-2Z(m)-(\theta_n-2\theta_m)\big\|=o(1).
                                                                  \tag{4}
$$
Indeed write $f(v)=\varphi(v)/v$. At every $1\le t\le3L$ the
arguments $n+t$ and $m+t$ have exactly the same prime factors
through $y$ because $m\equiv n\pmod P$. Each argument is at
most $10X$ and has at most $\ln(10X)/\ln y$ distinct larger
prime factors. Hence
$$
     |f(n+t)-f(m+t)|\le\frac{2\ln(10X)}{y\ln y}
                         \ll h/B.
$$
Since $n-2m=O(P)$, this bounds
$|a_{n+t}-2a_{m+t}|\ll X h/B+P+L$.
Truncate both tails in (3) after $\lceil L\rceil$ terms, permissible
since $d+\lceil L\rceil\le3L$ and the omitted part is $O(X2^{-L})$.
The claim follows from $qX/M\ll B/h^2$,
$P\le\exp(O(y))$ by the prime number theorem and $h\to\infty$.

If $S$ is rational, eventually $q$ contains its odd denominator part,
so all $\theta_i$ here vanish as
$s_i\equiv 2^{i-1}(S-3/4)\pmod1$. Formula (4) proves uniform
convergence of the left side of (1) to zero.

## 2. The converse

At one large scale let $e(n)$ be the centered representative of
$\theta_n-2\theta_{m(n)}$ and suppose
$$
                  |e(n)|<1/5\qquad (X\le n\le8X).             \tag{5}
$$
When $n$ and $n+2$ are in the same interval
$[2kP,2(k+1)P)$ we have $m(n+2)=m(n)+2$. Hence
$e(n+2)=4e(n)$ exactly, since the difference is integral and
has absolute value strictly below one. In particular for every
such interval contained in $[X,8X]$,
$$
              |e(2kP+t)|\le 4\cdot2^{-P}
                         \qquad(0\le t\le P),                 \tag{6}
$$
by iterating within each parity class up to its last index.

For every even $z$ between $0.6X$ and $3.9X$ write $z-2=kP+t$
with $0\le t<P$. Then $t$ is even. Take $n=2kP+t$. The whole
interval $[2kP,2(k+1)P)$ is admissible since $n=2z+O(P+1)$.
We have $m(n)=z-2$ and $m(n+1)=m(n)+1-P$. Subtracting twice
the comparison at $n$ from the one at $n+1$ now gives
$$
     \|\theta_z-\theta_{z-P}\|
            =\|e(n+1)-2e(n)\|\le 12\cdot2^{-P}.              \tag{7}
$$
For odd $z$ use doubling from the preceding even index. Thus
(7) with constant $24$ holds throughout $[0.61X,3.8X]$.

For $1.3X\le n\le3.5X$ both $n$ and $m(n)$ are in the
interior of this last interval. Their difference is a multiple
of $P$. Telescoping (7) gives
$\|\theta_n-\theta_{m(n)}\|\ll X2^{-P}=o(1)$, since
$\ln P\sim y$ by the prime number theorem. Together with
(5) this gives $\|\theta_n\|<1/4$ throughout $[1.3X,3.5X]$.
The centered values of $\theta_n$ therefore double without
reduction there. In particular
$$
            \|\theta_n\|\le2^{-X/3}\qquad
                              (1.3X\le n\le3X).              \tag{8}
$$

If (1) fails on all large dyadic scales, (4) implies (5)
on all of them. For each large integer $n$ use the unique
dyadic $X$ with $1.4X\le n<2.8X$, setting $q_n=q(X)$.
By (8), the centered $e_n$ of $q_n s_n$ satisfies
$|e_n|\le2^{-X/3}$. The ratio $q_{n+1}/q_n$ is an integer
of size $O(1+\sqrt{\ln B})$ since $j$ increases by at most one
at a dyadic change. Thus
$$
                  e_{n+1}=2(q_{n+1}/q_n)e_n
$$
exactly for every sufficiently large $n$, using the congruence
and the small bounds. This forces $e_n=0$ eventually and proves
rationality. The fixed multiplier version uses the same proof
with ratio one in this last argument.

## 3. A coarse pair of labels

The difference in (2) is obtained by replacing each of $Z(n)$
and $2 Z(m(n))$ by the midpoint of its own interval, so the
change in distance is at most $1/16$. Thus (1) implies (2)
at the same query. Conversely the left side of (2) is an
integer multiple of $1/16$. Any success makes the true distance
at least $1/16$, excluded uniformly under rationality by (4).
This proves the last equivalence.

Each label in (2) can be read as four signs of centered odd
residues by successive doubling of the multiplier. A zero is
counted as nonnegative. The first label uses multipliers
$q,2q,4q,8q$, and the second uses
$2q,4q,8q,16q$. None of these changes requires a longer block.

Equivalently, in the language of [short sign words](sign-words.md),
rationality imposes an almost deterministic coupling on the two
four-bit letters. Their cyclic
distance must be at most one at **every** start for the factorial
schedule, eventually. For fixed $q$ containing the odd denominator,
even equality of the letters holds except at $o(X)$ starts.
Indeed (4) is uniform and the first letter's underlying circle
coordinate tends to uniform measure under rationality by the
fixed-length word prediction, applied on the three dyadic
subintervals. Only a vanishing fraction can then be within the
$o(1)$ error of a boundary.

## 4. Three bits if the second start has two options

For each $n$ allow a choice of $\epsilon=0$ or $1$ and use
$$
       m_\epsilon(n)=n-P(\lfloor n/(2P)\rfloor+\epsilon).
$$
With all other parameters as before, irrationality is also
equivalent to success at unbounded scales of
$$
  \left\|\frac{\lfloor8Z(n)\rfloor-
                 \lfloor8\{2Z(m_\epsilon(n))\}\rfloor}{8}
                 \right\|>1/8
$$
for some $n,\epsilon$. Each query uses two three-bit labels.
Indeed (4) holds uniformly for both choices. Under rationality
a success would require true distance at least $1/8$, which
eventually fails.

If neither option ever succeeds within a scale, all true distances
are at most $1/4$. Thus both centered differences
$e_\epsilon(n)$ of $\theta_n-2\theta_{m_\epsilon(n)}$ have
absolute value below $.3$ at large scales. Inside each interval
$[2kP,2(k+1)P)$ each doubles exactly at **every** step, since
$3\cdot .3<1$. On the first $P$ indices of each complete interval
both are therefore bounded by $2^{-P}$. Subtracting the two
comparisons gives
$$
     \|\theta_z-\theta_{z-P}\|\le2\cdot 2^{-P},
                \qquad z=m_0(n)+1.
$$
Taking $n=2kP+t$, $0\le t<P$, covers $kP+1\le z\le(k+1)P$,
hence the entire interval $[.61X,3.8X]$ as $k$ varies.
The telescoping proof in Section 2 with $m_0$ gives
$\|\theta_n\|<.31$ on $[1.3X,3.5X]$. This still implies exact
doubling since $3\cdot .31<1$. The rest of that proof applies.
