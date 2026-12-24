# Exact recovery at gap two

With fixed multipliers times large primes, the smallest possible
gap for a nonconstant two-step return is **two**, assuming
Dickson's conjecture for existence. There is a unique choice
of multipliers at this gap. Both the classification and the
examples below are unconditional. The
[gap-six minimality result](gap-six.md#4-why-six-is-the-first-gap-for-this-mechanism)
additionally requires bounded increments. Here the increments
grow linearly with the centers.

Use $a_i=\varphi(i)/2$ for $i\ge3$, $P_2=0$,
$P_i=2P_{i-1}+a_i$ and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$.
For centers $n,v$ put $\Delta f_j=f_{n+j}-f_{v+j}$ and
$M_j=1+v_2(\Delta P_j)$. We seek
$$
             W(n)=W(v),\qquad W(n)=2a_n+a_{n+1},\qquad
             \Delta a_0\ne0,\quad M_0<M_{-1}.
$$

## 1. Two separate cancellations

For a positive integer $t$ take
$$
 p=9t+1,\qquad q=8t+1,\qquad r=12p+1,\qquad s=24p+1.
$$
Suppose these four numbers are primes greater than three.
Set $n=24p+2$ and $v=n-2$. Then
$$
\begin{array}{c|cccc}
 i & n & n+1 & v & v+1\\ \hline
 i\text{ factored} & 2r &27q&24p&s\\
 \varphi(i)&12p&16(p-1)&8(p-1)&24p
\end{array}
$$
In particular $2a_n=a_{v+1}$ and $2a_v=a_{n+1}$.
Thus, writing $d=2(p+2)$,
$$
    (\Delta a_0,\Delta a_1)=(d,-2d),\qquad
    \Delta P_1=4\Delta P_{-1},\qquad \Delta s_1=4\Delta s_{-1}.
$$
The middle level is two whenever $M_{-1}>2$, since $v_2(d)=1$.
The entering difference is
$$
       \Delta P_{-1}=3P_{n-3}+2a_{n-2}+a_{n-1}
                     =3P_{n-3}+8(p-1)+12p .
$$
In particular $8\mid P_{n-3}$ suffices for levels $(3,2,5)$.
One sufficient set of local conditions is
$$
            2^{7-j}\mid\varphi(n-j)\qquad(3\le j\le5).         \tag{1}
$$

The [checker](experiments/adjacent/returns/check.py) verifies
the following examples, including legal positions
$n-1-K,n-3-K$ with odd pairing throughout the three depths.

| $t$ | $n$ | $K$ | Levels | Satisfies (1) |
|---:|---:|---:|---|---|
| 392 | 84698 | 33038 | 3, 2, 5 | yes |
| 3872 | 836378 | 326198 | 5, 2, 7 | no |
| 30192 | 6521498 | 2543426 | 7, 2, 9 | no |

Dickson's conjecture for four admissible nonproportional affine
forms implies infinitely many examples satisfying (1).
Indeed the four roots, in coordinate $n$, are $2,-1,0,1$.
At two take $t$ even, at three take $t=0$ locally and every
larger prime excludes at most four residues since all slopes
have prime factors only two and three. For each $j=3,4,5$
choose a different prime $l>7$ with $l=1\bmod16$ and impose
$n=j\bmod l$. The coefficient of $t$ in $n$ is 216, so
this is one class preserving all four units. These classes
ensure (1) and give an admissible progression by CRT. At each
sufficiently large hit there are $\gg n/\ln n$ legal depths
$.38v\le K\le.40v$ with odd current pairing by the
[translated-prime argument](pair-split.md#4-obtaining-the-odd-pairing).

## 2. The adjacent obstruction

Write $f(A)=\varphi(A)/A$. For $i=AP$ with $P$ a prime
coprime to $A$ we have
$$
                        \varphi(i)=i f(A)-\varphi(A).
$$
With the three positions $n-1,n,n+1$ having respective
multipliers $A,B,C$, the coefficient of $n$ in
$2(W(n)-W(n-1))$ is
$$
                       -2 f(A)+f(B)+f(C).                       \tag{2}
$$
Assume the primes left after removing the multipliers are odd.
No odd prime divides two of the multipliers. If there is an
odd prime in $ABC$, take the largest one $l$. Exactly one
Euler product has a denominator divisible by $l$ after reduction,
since no prime dividing any multiplier has predecessor divisible
by $l$. The coefficient on that term is a unit modulo $l$,
so (2) is nonzero. With no odd prime, odd positions have Euler
factor one and even positions have factor $1/2$. Either parity
gives (2) nonzero.

Consequently no fixed triple of multipliers gives an infinite
family of adjacent exact returns. More quantitatively let
$U=\max(A,B,C)$ and $D=\operatorname{rad}(ABC)$, the product of
the distinct primes dividing $ABC$. Then
$$
        2|W(n)-W(n-1)|\ \ge\ n/D-4U-3.
$$
Indeed (2) has denominator dividing $D$ and the remaining
constant terms have absolute sum at most $4U+3$.
An exact return forces $n\le (4U+3)U^3$. In particular at least
one of the three positions must lack a prime factor exceeding
$3n^{3/4}$ for large $n$.

## 3. Classification at gap two

Use the four multipliers $A,B,C,D$ in order at $n,n+1,n-2,n-1$.
If they are fixed and each cofactor is a prime tending to
infinity, equality of the weighted sums at two distinct large
centers forces equality of slopes
$$
                     2f(A)+f(B)=2f(C)+f(D).                    \tag{3}
$$
As above the largest prime in the multipliers cannot exceed
three, since the diameter is three. Exactly one of $n,n+1,n-1$
is divisible by three. If it is $n$ or $n-1$, only one of
the four multipliers contains three, impossible by (3).
Thus $3\mid n+1,n-2$. For odd $n$, (3) would read
$2+1/3=4/3+1/2$. For even $n$ the only possibility is
$$
          A=2^\alpha,\quad B=3^\beta,\quad
          C=2^\gamma 3^\delta,\quad D=1,
          \qquad \alpha,\beta,\gamma,\delta\ge1 .
$$
These slopes agree. Equality of constants gives
$$
                 2^{\alpha-1}=2-3^{\beta-1}
                                +2^\gamma 3^{\delta-1}.         \tag{4}
$$
Indeed substituting the four Euler factors into the full
identity gives $A-2=(2/3)(3-B+C)$. The right side of (4)
is odd, so $\alpha=1$. Since $n=2\bmod4$, $\gamma\ge2$.
Now $3^{\beta-1}-1=2^\gamma 3^{\delta-1}$, giving $\delta=1$.
The exponent $\beta-1$ must be even by reduction modulo four.
Writing $\beta-1=2h$, both $3^h-1$ and $3^h+1$ are powers
of two. The only positive powers of two differing by two
are two and four. Hence $h=1$, giving
$$
                       (A,B,C,D)=(2,27,24,1).
$$
Writing $n-2=24p$ now forces $p=1\bmod9$ and recovers
exactly the four forms in Section 1.

This classification also works at a **single** sufficiently
large hit with all four multipliers at most $n^{1/5}/3$
and prime cofactors exceeding three and coprime to their
respective multipliers. Indeed a nonzero slope difference has
magnitude at least $U^{-4}$ with $U=\max(A,B,C,D)$, whereas
the constant terms are bounded by $6U+6$. Thus the slope
difference must vanish and (4) follows as before.
