# Two real tails, a prescribed odd endpoint and one bit

Write
$$
 a_n=\varphi(n)/2,\qquad s_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad
 S=\sum_{n\ge1}2^{-n}\varphi(n).
$$
Fix $7/12<\eta<1$ and a positive integer $F$. At integer scale
$X$ put
$$
       N=\lceil2.5X\rceil,\quad H=\lfloor X^\eta\rfloor,
       \qquad X^{-1}\le\epsilon=\epsilon(X)=o(1).
$$
An anchor is a prime $p\equiv3\bmod4$ in $[N+H/2,N+H]$.
There are anchors at every sufficiently large scale by the
[short interval estimate](experiments/pair_translation/README.md#1-short-intervals-outside-exceptional-conductors)
at modulus four with exponent strictly between $1-\eta$ and
$5/12$. No exceptional conductor there divides four.

**Theorem.** The series $S$ is irrational if and only if at
unbounded scales, for **every** anchor $p$, there are
$N\le e<p$ with $F\mid p-e$, $a_e$ even, and coprime positive
integers $A,B$ with
$$
    A\ \text{odd},\qquad \max(A,B)\ll_F X^2/\epsilon,\qquad
                           |A s_p-B s_e|\le\epsilon.            \tag{1}
$$
In fact the existence of one such pair on an unbounded sequence
suffices for the converse, with no upper bound on the heights
when using the full real tails.
For example, take $\epsilon=1/\ln X$.

This is exact one-bit matching with integer coefficients on only
two positions. Indeed $Aa_p-Ba_e$ is odd, so the corresponding
signed sum of labels $A_1(j)=a_j\bmod 2$ equals the midpoint.
At $\gg X/\ln X$ depths $K\in[X,1.05X]$, $p-K$ is prime
$3\bmod4$ and $a_{e-K}$ is even, by
[the two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
Thus the same two coefficients give odd current pairing.
With the stated height bound the proof also works if the real tails in (1) are truncated
to $\lceil8\log_2 X\rceil$ shifts. It does not give unit
coefficients.

**Growing gap divisor.** For any fixed $0<\delta<1$, one may take
$F=F(X)\le(\ln X)^{1-\delta}$ with height bound
$X^{2+o(1)}/\epsilon$. This includes the product of every prime
through $(1-2\delta)\ln\ln X$ when $0<\delta<1/2$.

## 1. A two-coordinate alternative

For $x,y\in[1,2X]$, $0<\epsilon\le1$ and an integer
$T>100X/\epsilon$, one of the following holds for large $X$.

* There are coprime positive $A,B\le T$ with $A$ odd and
  $|Ax-By|\le\epsilon/2$.
* There are coprime positive $u,v\le Q=\lceil16X/\epsilon\rceil$
  with $u$ even, $v$ odd and
  $|u x-v y|\le 8X/T$.

To see this, use Dirichlet approximation of the smaller over
the larger with denominator at most $\lfloor T/2\rfloor$.
It gives a primitive pair of positive integers $u,v\le T/2$,
after reduction, with $|u x-v y|\le 8X/T$. The numerator
cannot be zero since each coordinate is at least one and
$8X/T<1$. If $u$ is odd use the first alternative. Otherwise
$v$ is odd. If $\max(u,v)>Q$, choose positive
$A\le u+1,B\le v$ with $Av-Bu=1$ by inversion modulo $u$.
Take $A\le u$ when $v>1$ and $A=u+1,B=1$ otherwise. These coefficients are
coprime and $A$ is odd. When $v>1$, the two identities
$$
   v(Ax-By)=x+B(ux-vy),\qquad
   u(Ax-By)=y+A(ux-vy)
$$
give $|Ax-By|\le 2X/\max(u,v)+8X/T<\epsilon/2$.
When $v=1$ the same bound with $16X/T$ in place of $8X/T$
works and $u+1\le T$. Thus failure of the first alternative
implies the second.

## 2. Why the small even approximants must agree

Choose an odd prime $\ell\equiv1\bmod4$ not dividing $F$ and put
$J=\ell F$. We can take $\ell\ll\ln(2F)$ by the prime number
theorem in this fixed progression, since the logarithm of the
product of such primes through $z$ is asymptotic to $z/2$.
In particular $J=o(\ln X)$ for the allowed growing $F$.
Test just the progression
$$
             e\equiv p\bmod F,\qquad e\equiv0\bmod\ell .
$$
Each $a_e$ is even by the prime-power formula.
With $Q$ as above fix the height
$$
                        T=\lceil1000\cdot2^{2J}XQ\rceil .
$$

Suppose the first alternative of Section 1 fails for
$x=s_p,y=s_i$ at every $i$ in the progression in $[N,p)$.
The bounds $1\le s_i,s_p\le 2X$ hold eventually by
$\varphi(n)\ge\sqrt{n/2}$ and $\varphi(n)\le n$.
Thus for all those $i$ there are $u_i$ even, $v_i$ odd,
at most $Q$, satisfying
$$
                          |u_i s_p-v_i s_i|\le8X/T.            \tag{2}
$$
Let $i_0=p-j$ be the largest such index, so $1\le j\le J$.
By $s_{n+1}=2s_n-a_{n+1}$,
$$
       s_p=2^j s_{i_0}-R,\qquad
       R=\sum_{t=1}^j2^{j-t}a_{i_0+t}.
$$
In particular $R$ is positive and odd, as $a_p$ is odd.
Write
$$
        D=2^j u_{i_0}-v_{i_0},\qquad h_p=R v_{i_0}.
$$
Then $D$ is odd, $|D|\le2^{J+1}Q$, and
$$
          |D s_p-h_p|\le 2^J\,8X/T .
$$
Thus $D>0$. Define rational numbers $h_i$ for all $N\le i<p$
by the backward rule $h_i=(h_{i+1}+D a_{i+1})/2$.
In particular
$$
                    |D s_i-h_i|\le 2^{J+i-p}\,8X/T.           \tag{3}
$$

For **every** tested index $i$, $h_i$ is an integer. To prove
this induct downwards starting from $h_p$. If $h_i$ follows
an integral value at the next larger tested index (or at $p$),
its denominator divides $2^J$. But
$$
 \begin{aligned}
      |v_i h_i-u_i h_p|
        &\le |D|\,|v_i s_i-u_i s_p|
            +v_i|D s_i-h_i|+u_i|D s_p-h_p|\\
        &\le 32\cdot 2^J Q X/T<2^{-J}.
 \end{aligned}
$$
The left side must vanish since it is a multiple of $2^{-J}$.
Now $v_i$ is odd and $h_i$ has dyadic denominator, so $h_i$
is integral. This proves the induction. The rough denominator
bound between tests gives $2^J h_N\in\mathbb Z$ even if $N$
itself is not tested. This step is why taking a small
determinant error at a single adjacent pair is not enough.

## 3. Agreement between scales

If the conclusion for every anchor fails eventually, choose
one failing anchor at each late integer $X$. We have shown
that $s_N$ lies within $2^{-H/2+O(J)}$ of a rational of
denominator dividing $2^J D$. The same holds if using truncated
tails: the total truncation error at height $T$ is
$O(T X2^{-8\log_2 X})=o(\epsilon)$, so failure with tolerance
$\epsilon$ implies failure of the first alternative for the
full tails with tolerance $\epsilon/2$.

Since $s_N-2^{N-1}S$ is an integer for $N\ge3$, there is a
rational $R_X$ with denominator dividing $2^{N-1+J}D$ and
$$
                      |R_X-S|\le2^{-N-H/2+O(J)} .
$$
Two neighboring $R_X$ and $R_{X+1}$ have least common
denominator at most $2^{N+O(\ln X)}$: the dyadic parts
overlap, $N$ moves by at most three, and $D\le X^{2+o(1)}$.
For all large $X$ the sum of approximation errors is less than
the reciprocal of that denominator, so $R_X=R_{X+1}$.
Hence $S$ equals one fixed rational. This proves necessity.

Conversely, if $S$ has odd denominator part $q$ in lowest
terms, $qs_i$ is integral for large $i$ and
$qs_i\equiv a_i\bmod2$ by the recurrence. The integer
$q(A s_p-B s_e)$ must therefore be odd and has absolute
value at least one. This contradicts (1) along an unbounded
sequence, also for the truncated test by the vanishing
truncation error.
