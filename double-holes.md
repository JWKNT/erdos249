# Predicting the middle of three missing entries using doubling

Write $a_i=\varphi(i)/2$ for $i\ge3$,
$s_i=\sum_{v\ge1}2^{-v}a_{i+v}$,
$S=\sum_{i\ge1}2^{-i}\varphi(i)$, and $\|x\|$ for distance to
the nearest integer. For each odd $n$ we omit all five entries at
$$
             n,n+1,\qquad 2n,2n+1,2n+2 .
$$
The target is **just** $a_{2n+1}$. Across the second block the
tail recurrence gives the combination $4a_{2n}+2a_{2n+1}+a_{2n+2}$. Doubling cancels the two neighbors exactly.

## 1. Two exterior sums

Fix $0<\delta\le1$. For large integer $X$ put $B=\log_2 X$,
$H=\lfloor\delta B/32\rfloor$, and use odd $X\le n\le X+H$.
Let $1\le r,h\le2B$ be integers with
$r+h\ge(1+\delta)B$ and $r(X+1)-r(X)\in\{0,1\}$ eventually.
Read
$$
 \begin{aligned}
 L&=\sum_{j=1}^r2^{j-1}(a_{2n-j}-a_{n-j})\pmod{2^r},\\
 R&=\sum_{j=1}^h2^{-j}(a_{2n+2+j}-2a_{n+1+j}).
 \end{aligned}
$$
These sums avoid both holes for the current $n$. Different trials
can use overlapping data. Take any integer representative for $L$.

A candidate is an integer $0\le a\le 2X$ with
$$
 \left\|\frac{q(8L+R+2a)}{2^{r+3}}\right\|
       \le \frac{8qX}{2^{r+3+h}}
       \quad\text{for some integer }1\le q\le B.                  \tag{1}
$$
The decoder uses $X,r,h,L,R$ alone. It need not know $n$ or the
correct denominator.

* For rational $S$ the true value is a candidate at **every** trial
  at all sufficiently large scales.
* For irrational $S$ there are arbitrarily large $X$ at which
  **at most one** trial has any candidate within $X2^{-h}$ of
  the true value, even though $q$ is allowed to vary by trial.

Thus a missing true value in any one trial at arbitrarily large
scales is equivalent to irrationality. Two useful parameter choices
are as follows.

1. With $r=h=\lceil(1+\delta)B/2\rceil$, each side needs just
   over half a logarithm of data per hole for small $\delta$.
   The candidate set always has size $O(B^2 X^{1-\delta})$.
   Indeed for fixed $q$ the allowed real values of $a$ are in
   intervals of radius $4X2^{-h}$ and spacing $2^{r+2}/q$.
   At most $O(1+qX2^{-r})$ intervals meet $[0,2X]$.
2. With $r=\lceil\log_2(X B^3)\rceil$, all candidates differ
   by at most $8X2^{-h}$. Subtract the two approximations in
   (1) after dividing out their respective $q$ and clearing
   the power of two. The difference of the rational centers in
   the $a$ variable is either zero or at least $2^{r+2}/B^2$,
   too large. Taking $h=\lceil\delta B\rceil$ gives a prediction
   to $O(X^{1-\delta})$. Taking $h=\lceil\log_2(XB)\rceil$
   gives at most one candidate, hence exact recovery under
   rationality. The two choices of $r$ have the required increments
   for all large $X$ by differentiation.

## 2. Exact cancellation and separation of phases

Put $Z=s_{2n-1}-s_{n-1}$, $U=s_{2n+2}-2s_{n+1}$. As $n$ is odd,
multiplicativity gives $a_{2n}=a_n$ and $a_{2n+2}=2a_{n+1}$.
Iterating $s_j=2s_{j-1}-a_j$ therefore yields
$$
             8Z-U=2a_{2n+1}.                                    \tag{2}
$$
The two backward sums give
$Z+L\equiv2^r(s_{2n-1-r}-s_{n-1-r})\pmod{2^r}$
as real numbers modulo the indicated integer.
Using $s_i\equiv2^{i-1}S\pmod1$ for $i\ge3$ gives the exact identity
$$
 \frac{8L+U+2a_{2n+1}}{2^{r+3}}
     \equiv (2^{2n-r-2}-2^{n-r-2})S\pmod1.                    \tag{3}
$$
Since $s_i\le(i+2)/2$, the error $|U-R|$ is at most
$4X2^{-h}$ for large $X$. For rational $S$, its fixed odd
denominator part eventually belongs to $[1,B]$ and kills the
right side of (3) modulo one. This proves the first assertion.

For irrational $S$ set $Q=\lfloor X^{\delta/4}\rfloor$,
$D=X-r-2$. At arbitrarily large $X$,
$$
 \min_{1\le u\le Q}\|u2^D S\|\ge 1/(16Q).                      \tag{4}
$$
Indeed otherwise take $u,p$ violating (4) at every late scale
and primes on the letters to denote the next scale.
Since $D'-D\in\{0,1\}$ and $1\le Q'/Q\le2$,
the integer $2^{D'-D}pu'-p'u$ has absolute value less than one.
The approximations $p/(2^D u)$ then eventually coincide and
converge to $S$, a contradiction.

For each trial with a candidate within $X2^{-h}$ of the true
value, (1) and (3) imply
$$
    \|q(2^{2n-r-2}-2^{n-r-2})S\|\le 2B X^{-\delta}.
$$
At two such trials $n,n+d$, multiply by the other trial's
denominator and eliminate the higher power by multiplying the
first relation by $2^{2d}$. We obtain
$$
   \|u2^D S\|\le 4B^2 2^{2H}X^{-\delta},\quad
   u=qq'2^{n-X}(2^{2d}-2^d).
$$
Here $1\le u\le B^2 2^{2H}<Q$ since $n+d\le X+H$.
The right side is $o(1/Q)$, contradicting (4).
This proves the second assertion.

The argument uses multiplicativity at two to isolate one interior
entry. It supplies no unconditional error of the decoder on the
actual totients.

## 3. A wider hole using powers of two

Take an integer $b\ge1$ and write
$$
 N=2b+1,\qquad D_j=2^j\quad(0\le j<N),\qquad D=4^b.
$$
The half-width $b$ may depend on $X$, subject to
$$
                    b4^b=o(B),\qquad B=\log_2 X .              \tag{5}
$$
For instance $b\le(1/2-\epsilon)\log_2 B$ works for any fixed
$0<\epsilon<1/2$. Use odd centers
$$
 n=n_0+t,\qquad n_0=X+r+1-b,\qquad
 0\le t\le H'=\lfloor\delta B/(64D)\rfloor .
$$
Here $1\le r,h\le2B$ and $r+h\ge(1+\delta)B$, as before.
This centering removes any increment restrictions on $b,r,h$.
There are $\gg H'$ trials and $H'/b\to\infty$.

Omit **every** entry
$$
                 a_{D_j(n+i)}\qquad(0\le j<N,\ -b\le i\le b).
$$
The base hole is the entire interval $[n-b,n+b]$. On a higher
track, omit its dilated copy but read the intervening terms, those
not divisible by $D_j$. We also read $r$ terms immediately before
and $h$ immediately after each track. The tracks together with
their margins are disjoint for large $X$ because $n\sim X$,
$b=O(\log B)$ and the successive slopes double. Thus no omitted
value is read. This version uses more data than Section 1 even
at $b=1$.

We will give a single scalar test for **just the middle value**
$a_n$. Under rationality the correct value always passes at
sufficiently large scales. Under irrationality there are arbitrarily
large scales at which at most $2b$ trials admit any candidate within
$X2^{-h}$ of $a_n$. The exact-recovery version below uses
$r,h=(1+o(1))B$ and at most $O(bB)$ measurements per trial. The
cost bound counts the interleaving terms too, since
$\sum_j 2bD_j<4bD=o(B)$.

### 3.1. Eliminating the neighbors

Let $c_i=1$ if $n+i$ is odd, and $c_i=2$ otherwise. These
coefficients are independent of the trial because $n$ is odd.
For $j\ge1$ multiplicativity gives
$$
                 a_{D_j(n+i)}=2^{j-1}c_i a_{n+i}.
$$
For a vector $y=(y_i)_{-b\le i\le b}$ define
$$
 P(z)=\sum_{i=-b}^b c_i y_i z^{b-i},\qquad
 T_0(y)=\sum_{i=-b}^b 2^{b-i} y_i,\qquad
 T_j(y)=2^{j-1}P(2^{D_j})\quad(j\ge1).
$$
Thus $T_j$ evaluated at $y_i=a_{n+i}$ is the missing part of
the ordinary weighted sum over the $j$th track, with weight one
at its right endpoint.

The $N$ integer rows $T_j$ form an invertible matrix $T$.
Indeed
$$
            T_0(y)=\frac{3P(2)-(-1)^{n+b}P(-2)}4 .
$$
If all higher rows vanish, $P$ is a scalar multiple of
$P_*(z)=\prod_{j=1}^{2b}(z-2^{D_j})$. But
$$
          \frac{P_*(-2)}{P_*(2)}
              =\prod_{j=1}^{2b}\frac{2^{D_j}+2}{2^{D_j}-2}>3
$$
because the first factor is three and there is at least one more.
So $T_0$ vanishes as well only for the zero vector.

Take $\lambda=\det T$ and the integer row of the adjugate giving
$$
                 \sum_{j=0}^{N-1} w_j T_j(y)=\lambda y_0 .
$$
To see that $w_0\ne0$, evaluate this identity at the vector giving
$P=P_*$. The coefficient of $z^b$ in $P_*$ is
nonzero by positivity of the roots. Put
$$
          C=|\lambda|+2D\sum_j|w_j|.
$$
Then $\log_2 C=O(bD)=o(B)$. Indeed the Euclidean norm of row $j$
is at most $\sqrt N\,2^{j+2bD_j}$, so Hadamard's inequality
bounds the binary logarithms of all nonzero minors by
$O(N\log N+N^2+b\sum_j D_j)=O(bD)$.

### 3.2. The test and its resolution

Write $l_j=D_j(n-b)$, $u_j=D_j(n+b)$ and $d_j=u_j-l_j+1$.
Form the observed sums
$$
 \begin{aligned}
 L_j&=\sum_{v=1}^r2^{v-1}a_{l_j-v}\pmod{2^r},\qquad
 R_j=\sum_{v=1}^h2^{-v}a_{u_j+v},\\
 I_j&=\sum_{l_j\le v\le u_j,\ D_j\nmid v}2^{u_j-v}a_v .
 \end{aligned}
$$
In particular $I_0=0$. For $0\le a\le2X$ integral, use the test
$$
 F(a)=\frac{\lambda a+\sum_j w_j(2^{d_j}L_j+I_j+R_j)}{2^r},
 \qquad
       \|qF(a)\|\le q C X2^{-r-h}
               \quad\text{for some integer }1\le q\le B.         \tag{6}
$$
No other missing entries appear as inputs or as guesses.

For $r=h=\lceil(1+\delta)B/2\rceil$, the interval count in
Section 1 gives at most
$$
     O\left(\sum_{q\le B}(1+q|\lambda|X2^{-r})
                      (1+CX2^{-h}/|\lambda|)\right)
                 \le X^{1-\delta+o(1)}
$$
candidates. For **exact recovery** take
$$
                r=h=\lceil B+\log_2 C+3\log_2 B\rceil .
$$
These lengths obey all requirements by (5). Subtracting two
successful approximations to $F$ shows that
$\lambda(a-a')$ differs from a rational of the form
$2^r z/(qq')$ by at most $2CX2^{-h}$. If $z\ne0$, this rational
has magnitude at least $2^r/B^2>2|\lambda|X+2CX2^{-h}$ eventually.
Thus $z=0$, and $2CX2^{-h}<1$ forces $a=a'$.

### 3.3. Why the test separates the two cases

Let $F_*(a)$ use the true $s_{u_j}$ in place of $R_j$. Since
$s_{u_j+h}\le2DX$ eventually, $|F_*(a)-F(a)|\le CX2^{-r-h}$.
By the tail recurrence, the full weighted sum over $[l_j,u_j]$
equals $2^{d_j}s_{l_j-1}-s_{u_j}$. Adding $s_{u_j}+2^{d_j} L_j$
and dividing by $2^r$ therefore gives $2^{u_j-1-r}S$ modulo one.
The elimination identity now yields
$$
            F_*(a_n)\equiv
                \sum_{j=0}^{N-1}w_j 2^{D_j(n+b)-1-r}S\pmod1.     \tag{7}
$$
This proves the rational assertion, using the odd denominator
part of $S$ in (6).

For irrational $S$, take (4) with $D$ there replaced by $X$ and
$Q=\lfloor X^{\delta/4}\rfloor$. The same adjacent-scale proof
applies. Suppose at such a scale there are $N$ distinct good trials
$t_i$ with respective denominators $q_i$ and candidates within
$X2^{-h}$ of the target. Define
$$
   V_{ij}=2^{D_j t_i},\qquad
   x_j=2^{D_j(X+r+1)-1-r}S .
$$
Thus $x_0=2^X S$. By (6) and (7),
$$
            \left\|q_i \sum_j V_{ij}w_jx_j\right\|
                      \le 3BC X^{-\delta}.
$$
The matrix $V$ is nonsingular because a nonzero polynomial with at most
$N$ monomials cannot vanish at $N$ distinct positive numbers
$2^{t_i}$. Divide by its lowest monomial and apply Rolle's theorem
and induction. Each minor has magnitude at most
$N!2^{H'\sum_j D_j}\le N!2^{2DH'}$ by expansion.

Multiply equation $i$ by $\prod_{k\ne i}q_k$, then take the
adjugate row selecting column zero. This gives
$$
 \begin{aligned}
    1\le u&=|w_0\det V|\prod_i q_i
                      \le C B^N N!2^{2DH'},\\
    \|u2^X S\|&\le 3N C B^N N!2^{2DH'} X^{-\delta}.
 \end{aligned}
$$
Here $C B^N N!=X^{o(1)}$ by (5), and
$2^{2DH'}\le X^{\delta/32}$. The first bound gives $u<Q$
and the second is $o(1/Q)$, contradicting (4). Thus at most
$N-1=2b$ trials can be good.

## 4. Wider holes with prime dilations

The same conclusion of Section 3 holds with the higher powers of
two replaced by selected **prime slopes**. The permitted growth
increases to
$$
                         b^3\log(2b)=o(B).                       \tag{8}
$$
We allow a shift of at most $\delta B/32$ in the trial window
and choose the slopes once per scale. The shift lets us avoid
all exceptional multiplicative factors in every trial.

Use $N=2b+1$, and put
$$
 V=\sqrt{B\log_2(2N)/N^3},\qquad P=\lceil2N^2 V\rceil,
 \qquad H'=\left\lfloor\min\{N\sqrt V,\delta B/(32P)\}\right\rfloor.
$$
Then $V/\log(2N)\to\infty$, $NP=o(B)$ and $H'/N\to\infty$.
Take $C=2^{10NP}$ as a common bound in Section 3.2. In particular
the exact-recovery lengths can be specified before choosing any
slopes. Use $n_0=X+r+1-b$ as before.

Take a pool of $2N$ primes in $[NV,2NV]$, possible by the prime
number theorem since $V/\log(NV)\to\infty$. For a uniformly
chosen integer $0\le z\le\delta B/32$, a given pool prime $p$
divides some integer in
$$
                  [n_0+z-b,n_0+z+H'+b]
$$
with probability at most
$O_\delta((H'+2b+1)(1/p+1/B))=o(1)$ by counting residue classes.
Choose a shift leaving at least $N-1$ primes that divide none
of these integers. Take $D_0=1$ and use $N-1$ such primes as
$D_1<\cdots<D_{N-1}$. Thus $\sum_j D_j\le P$. All choices
can be made by testing divisibility of indices alone.

Use the same holes and data as in Section 3 with these slopes
and odd centers $n=n_0+z+t$ for $0\le t\le H'$. The track
intervals with margins are still disjoint since successive
slopes differ by at least one and $bD_{N-1}+r+h=o(X)$.
Now $a_{D_j(n+i)}=(D_j-1)a_{n+i}$ for $j>0$. Consequently
$T_j(y)$ is just the evaluation of
$\sum_{i=-b}^b y_i x^{b-i}$ at $x=2^{D_j}$ times $D_j-1$ for
$j>0$, and the evaluation at $x=2$ for $j=0$. Thus $T$ is
invertible by ordinary polynomial interpolation, and $w_0\ne0$
by the nonzero middle coefficient of
$\prod_{j>0}(x-2^{D_j})$. Every minor has magnitude at most
$N!\prod_j D_j\,2^{2bP}\le N!2^{NP}$ by expansion. In particular
$|\lambda|+2D_{N-1}\sum_j|w_j|\le C$ and $C=X^{o(1)}$.
Counting interleaving terms uses $2bP=o(B)$, so the same
$O(bB)$ measurement bound holds.

The rest of the proof is unchanged except in the final
elimination. There $x_0=2^{X+z} S$ and the phase matrix with
entries $2^{D_j t_i}$ has minors at most $N!2^{PH'}$.
Thus the integer multiplying $2^X S$ is now bounded by
$$
               C B^N N!2^{PH'+z}\le X^{\delta/16+o(1)}<Q,
$$
and its distance estimate is at most
$3N C B^N N!2^{PH'}X^{-\delta}=o(1/Q)$.
This again contradicts (4) and leaves at most $2b$ near-correct
trials on those scales.
