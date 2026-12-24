# Fixed gaps and the first odd gap

Write $a_i=\varphi(i)/2$, $W(i)=2a_i+a_{i+1}$ and let $N_g(X)$
count all $X\le n\le 2X$ with $W(n)=W(n-g)$. Take $g\ge2$
fixed. In order at the four offsets put
$$
       I=(0,1,-g,1-g),\quad c=(2,1,-2,-1),\qquad
       f(m)=\varphi(m)/m .
$$
A prime family uses fixed positive multipliers $A_i$ with
$n+i=A_i p_i$ for primes $p_i$ tending to infinity. We require
the affine expressions for the two weighted sums to agree
identically. We allow the family to have only finitely many
actual prime hits.

* For every fixed gap there are only **finitely many** such
  multiplier tuples compatible with the divisibilities, when
  the residual primes must be larger than the multipliers and
  $g+1$. Let $F_g(X)$ count hits from their union. Then
  $$
             N_g(X)=F_g(X)+O_g(X/(\ln X)^{5-o(1)}).              \tag{1}
  $$
  All counts and bounds here are unconditional.
* Among odd gaps the first admissible prime family occurs at
  **961**. A verified hit with a strict drop, exact recovery
  and odd pairing has levels $6,5,8$. Dickson's conjecture for
  four forms would give infinitely many with levels $965,5,967$.
  The [gap-one obstruction](gap-two-return.md#2-the-adjacent-obstruction)
  handles the overlapping case $g=1$.

The minimal gap refers to this prime construction only. Individual
returns and even infinite sequences of smaller order can occur
outside the families as far as (1) is concerned.

## 1. Why only finitely many prime families occur

For large primes the totient on slot $i$ is
$(n+i) f(A_i)-\varphi(A_i)$. Thus the two tests are
$$
    \sum_i c_i f(A_i)=0,\qquad
    \sum_i c_i\varphi(A_i)=\sum_i c_i i f(A_i).                 \tag{2}
$$
They are necessary even if one merely asks for two distinct
hits with the same multipliers and coprime prime cofactors.

Start with the primes of $g(g-1)(g+1)$. Whenever $q$ has
been included, include every prime factor of $q-1$. This
terminates and gives a finite set $S$ of primes $\le g+1$.
Every prime of a multiplier is in $S$. Indeed any prime
shared by two slots divides their distance. An odd prime $p$
on only one slot must divide $q-1$ for some larger prime $q$
on that slot, or the corresponding term in the first equation
has a factor $p$ in its reduced denominator that cannot cancel.
Follow these larger primes until reaching a shared one. Two
already belongs to $S$.

Fix the prime supports. The $f(A_i)$ and the right side $T$
of the second equation in (2) are now constants. The equation
becomes
$$
                       \sum_i c_i f(A_i) A_i - T=0 .
$$
Omit the last term if zero. Partition the terms into minimal
nonempty zero sums. In each part divide by one term. By the
[finite-rank unit equation theorem of Evertse, Schlickewei and Schmidt](https://arxiv.org/abs/math/0409604)
there are only finitely many possibilities for the ratios of
the variables in that part. Indeed the variables after division
are rational $S$-units, the coefficients are fixed nonzero
rationals, and minimality excludes vanishing subsums. A
two-term part fixes its ratio directly.

A part containing the constant fixes all its multipliers up to
finitely many choices. Every other part has at least two
multipliers, and a fixed ratio in lowest terms fixes the pair
up to their gcd. But $\gcd(A_i,A_j)\mid i-j$, so that gcd is
bounded. This proves finiteness without an effective enumeration
of all exponents. For each tuple the simultaneous divisibilities
give at most one class modulo $\operatorname{lcm}_i A_i$.
The four quotients are affine forms on that class with distinct
roots. Nonadmissible tuples have only bounded hits.

## 2. The counting error for arbitrary fixed gap

Use the [small-prime estimate](short-return-count.md#1-an-estimate-using-only-small-primes)
with the four offsets above. In its proof discard primes through
$g+1$ when selecting the subproduct, and record $n$ modulo
their product in place of six. The denominators lose at most
a constant depending on $g$. All other primes meet at most one
slot, and the shift error in the full weighted sum is $O_g(1)$.
Consequently with $L=\ln X$, $B=\ln L$, $Z=\exp(4L/(5B))$,
all but $O_{g,H}(X/L^H)$ exact hits for any fixed $H$ have
$$
                 \sum_i c_i f_Z(n+i)=0 ,
$$
where $f_Z$ retains Euler factors only through $Z$.
The support argument above puts all primes through $Z$ of
these four integers in $S$. Let $A_i$ be their entire parts
supported on $S$, including prime powers. Discard powers of
any prime of $S$ beyond $L^{10}$, at cost $O_g(X/L^{10})$
by counting multiples. Each $A_i$ is then bounded by
$L^{10|S|}$.

Each remaining cofactor is greater than one. If all are prime,
the second equality in (2) follows immediately from the first
and the exact hit. Otherwise the least prime $p>Z$ on these
slots is at most $\sqrt{3X}$. Its Euler factor changes a term
by $\gg_g1/p$, since the small Euler products are bounded
below in terms of $g$. There are $O(B)$ factors above $Z$,
and exact equality leaves a normalized residual $O_g(1/X)$.
Thus there is a prime $p<q\ll_g Bp$ on a slot of opposite sign.

Apply the [modular hyperbola count](short-return-count.md#3-counting-the-two-comparable-primes)
to those two primes. Sieve only by primes above $g+1$, so
the three nonzero products to be excluded are still distinct
and the local density is still $5/l-4/l^2$. The right hand
side $i-j$ of the product congruence is a unit modulo $q$.
These are the only changes, giving the error in (1).
Conversely each sufficiently large prime hit counted by
$F_g$ is an exact return.

When no support passes the first equation in (2), the same
small-prime estimate with $h=\sqrt{(5/2)LB}$ instead gives
$$
                N_g(X)\le X\exp(-(1/\sqrt{10}-o(1))\sqrt{LB}).
$$
Here the two exponents are $h/5$ and $(L/h)\ln(L/h)$ to
leading order. This also bounds near returns within $X e^{-h}$.

## 3. The odd-gap search

The [exact checker](experiments/adjacent/returns/odd_gaps.py)
enumerates the possible radicals $R_i=\operatorname{rad}(A_i)$
for every odd $3\le g\le 1000$. For each $p\in S$ choose the
residue of $-n$ among the offset residues or outside them if
possible. This selects all slots divisible by $p$. Large prime
cofactors cannot affect these choices. Descend in $p$, clearing
denominators by multiplying each term by $p-1$ on a selected
slot and by $p$ elsewhere. If just one slot is selected and its
current numerator is a unit modulo $p$, the choice cannot give
zero, since later primes are smaller. Test the final sum for
zero. There are four surviving rows.

For each row write $A_i=R_i u_i$ with every prime of $u_i$
dividing $R_i$. Put $b_i=c_i\varphi(R_i)$. We still need
$\sum b_i u_i=T$ by (2).

| $g$ | $R_i$ in order | $b_i$ in order | $T$ |
|---:|---|---|---:|
| 69 | 1265, 14, 322, 1 | 1760, 6, −264, −1 | 125 |
| 559 | 4030, 1, 39, 62 | 2880, 1, −48, −30 | 959 |
| 897 | 322, 1, 1265, 14 | 264, 1, −1760, −6 | 1633 |
| 961 | 2, 2015, 39, 62 | 2, 1440, −48, −30 | 1648 |

At gaps 69 and 897 the equation modulo three demands that
the extra factor on 1265 be divisible by three. This is
impossible. At gap 559 the left side is one modulo three,
the right side two. This excludes **all exponents** at
every smaller odd gap.

In fact this holds at a single sufficiently large hit with
multipliers at most $U=n^{1/5}/2$ and coprime prime cofactors
larger than $g+1$. A nonzero first sum in (2) has absolute
value at least $U^{-4}$, whereas its product by $n$ has to be
at most $6U+O_g(1)$. Thus both tests are necessary.

## 4. A strict return at gap 961

Use
$$
 (A_i)=(1024,10075,4563,1984),\qquad
 n=3621196800t+1869466624,\qquad v=n-961 .
$$
These give the last row with $u_i=512,5,117,32$ respectively.
The quotients $(n+i)/A_i$ in order are
$$
\begin{array}{rl}
 p_0     &=3536325t+1825651,\\
 p_1     &=359424t+185555,\\
 p_{-961}&=793600t+409701,\\
 p_{-960}&=1825200t+942271 .
\end{array}
$$
The checker verifies integrality and local admissibility by
testing the primes dividing six times the step. Every other
prime exceeds four and excludes at most four classes. At
large prime hits the two equations (2) hold, giving $W(n)=W(v)$.
With $\Delta f_j=f_{n+j}-f_{v+j}$, this implies
$$
      \Delta P_1=4\Delta P_{-1},\qquad
      \Delta s_1=4\Delta s_{-1}
$$
for the [prefixes and tails](gap-two-return.md#1-two-separate-cancellations).

At $t=17488$ all four quotients are prime. The checker verifies
$$
 \begin{gathered}
 n=63329359105024,\qquad K=24698450050700,\\
 \Delta a_0=-3653616870000,\qquad
 \Delta a_1=-2\Delta a_0,\qquad
 (M_{-1},M_0,M_1)=(6,5,8).
 \end{gathered}
$$
Here $M_j=1+v_2(\Delta P_j)$. The two legal positions
$38630909054323$ and $38630909053362$ have opposite half-totient
parities. Their coefficients stay $+1,-1$ at all three depths.
Run the support enumeration and the verification from the root with
~~~sh
python3 -B experiments/adjacent/returns/odd_gaps.py
~~~

## 5. The levels after imposing divisibility at the other shifts

The valuations of the four totients in the family are
$$
               (\ge10,\ 6,\ 5,\ 7).
$$
Indeed the multiplier totients are $512,7200,2808,960$.
The second and fourth quotients are three modulo four and the
third is five modulo eight. Hence $v_2(\Delta a_0)=4$ and
$v_2(W(v))=5$.

Force $2^{966}\mid\varphi(n-j)$ for $1\le j\le1926$ other
than $960,961$. Then $P_{v-1}$ vanishes modulo $2^{965}$
since its first 965 terms do. The only surviving terms in
$\Delta P_{-1}$ modulo $2^{965}$ are
$$
         2^{960} a_v+2^{959}a_{v+1}=2^{959} W(v).
$$
Thus $v_2(\Delta P_{-1})=964$, giving the levels $965,5,967$.
For sufficiently large hits the
[prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives odd pairing at $\gg n/\ln n$ common legal depths, with
all three levels visible.

These are finitely many local conditions. For each required
$j$ take a different prime $l>3000$ equal to one modulo
$2^{966}$, avoiding the step, and impose $n=j\bmod l$.
The four prime candidates remain units at $l$. The combined
progression stays admissible by CRT. Thus Dickson's conjecture
for four forms implies infinitely many of the stated strict
returns.

Even without Dickson, at most $O(X/(\ln X)^{5-o(1)})$ hits of
this family in $[X,2X]$ miss the sufficient divisibility
conditions. Indeed a failing shift has fewer than 966 distinct
odd prime divisors. Apply the
[fifth excluded residue count](short-return-count.md#4-how-often-the-strict-drop-is-automatic)
with primes above 3000, decreasing the fixed sieve exponent so
the product of 965 small primes is at most $X^{.1}$.
The omitted prime products cost $O((\ln\ln X)^{965})$ in
the reciprocal sum, and all offsets are fixed. The estimate
is asymptotic and says little at the scale of the example.
It supplies no lower bound on the number of hits.
