# Simultaneous binary rank at slopes one and three

Put $a_n=\varphi(n)/2$ for $n\ge3$.

**Theorem.** There is an absolute constant $C$ with the following
property. For all integers $B\ge5$ and $k\ge0$, take the columns
indexed by integers $B\le n\le C(B+k)$. The following $4(k+1)$
rows on these columns are linearly independent over $\mathbb F_2$.
$$
 (a_{n+j})_n,\quad
 (a_{3(n+j)})_n,\quad
 (a_{3(n+j)+1})_n,\quad
 (a_{3(n+j)+2})_n
 \qquad (0\le j\le k).
$$
In particular one may use the two families $a_{n+j},a_{3n+j}$ for
$0\le j\le k$. If some of the rows are required to vanish **over the
integers**, the remaining rows still give independent parity tests on
that integer kernel. Indeed take an odd maximal minor and use its
cofactor vectors, padded with zeros, to pair with any one row to an
odd value while annihilating all other rows.

This extends the [one-slope binary rank result](binary-rank.md) in a
different direction. The constant from this proof is large. The theorem
by itself gives no reduction of the gap in [the counting argument](parity.md).
The new independent tests also come with new independent future rows.

## 1. Four series in characteristic two

Let $f_n$ indicate the positive powers of primes $p\equiv3\pmod4$.
Put $f_0=0$, and write $f_{n/2}=0$ at odd $n$. For $n\ge5$ the
parity of $a_n$ equals
$$
 u_n=f_n+f_{n/2}.
$$
Indeed a second odd prime divisor, a prime divisor $1\bmod4$, or a
factor of four together with any odd prime divisor makes the totient
divisible by four. Among the powers of two only $4$ has totient two
modulo four. Define $u_n$ by the displayed formula at *all* $n\ge0$.
In particular $u_0=u_1=u_2=u_4=0$, and the discrepancy at $4$ never
enters the rows in the theorem.

In $\mathbb F_2[[x]]$ write
$$
 \begin{aligned}
 F(x)&=\sum_{n\ge0} f_n x^n,&
 A(x)&=\sum_{n\ge0} u_n x^n,&
 U_i(x)&=\sum_{n\ge0}u_{3n+i}x^n\quad(0\le i\le2),\\
 H(x)&=\sum_{r\ge0} x^{3^r},&
 C_3(x)&=\sum_{r\ge0} x^{(3^r-1)/2},\\
 V(x)&=\sum_{n\ge0} f_{6n+1}x^n,&
 W(x)&=\sum_{n\ge0} f_{12n+11}x^n .
 \end{aligned}
$$
Thus $H(x)=x C_3(x^2)$ and
$x C_3(x^3)=C_3(x)+1$. We have the exact identities
$$
 \begin{aligned}
 F(x)&=xV(x^6)+x^{11} W(x^{12})+H(x^3),&
 A(x)&=F(x)+F(x)^2,\\
 U_0(x)&=H(x)+H(x)^2,\\
 U_1(x)&=V(x^2)+x^7 W(x^8),\\
 U_2(x)&=V(x^4)+x^3 W(x^4).
 \end{aligned} \tag{1}
$$
For $F$, the powers of three contribute $H(x^3)$. All other
powers counted by $f$ are $1\bmod6$ or $11\bmod12$. In particular
even powers of primes other than three are included in $V$.
A power $6n+1$ and its double occur at indices $2n$ in $U_1$ and
$4n$ in $U_2$, respectively. A power $12n+11$ and its double occur
at $4n+3$ in $U_2$ and $8n+7$ in $U_1$. Dividing powers of three
and their doubles by three explains $U_0$, including the term at
index one. These checks use $F(x)^2=F(x^2)$.

## 2. Relations with a long interval of zero coefficients

If the theorem fails there is a sequence of relations on intervals
$[B,N]$ with $N/h\to\infty$, where $h=B+k$. Multiplying a row
at shift $j$ by its coefficient corresponds to multiplying its
unshifted series by that coefficient times $x^{k-j}$ and reading
coefficients at $n+k$. Consequently for each relation there are
polynomials $P,P_0,P_1,P_2$ of degrees at most $k$, not all zero,
and a polynomial $R$ of degree $<h$, such that
$$
 P A + P_0 U_0 + P_1 U_1 + P_2 U_2 \simeq R . \tag{2}
$$
Here $\simeq$ means that the order of the difference at zero, divided
by $h$, tends to infinity. Initially the order is at least $N+k+1$.
This convention works with Laurent series, giving order $+\infty$
to zero. We may pass to subsequences to keep any of the finitely many
cases below fixed.

We use rational functions whose numerators and denominators have
degrees $O(h)$. We call this the degree bound. Any fixed number
of field operations preserves the bound, with an enlarged constant.
Multiplication by such a function preserves $\simeq$, since it loses
at most $O(h)$ in order. So do addition of approximate identities,
squaring, replacing $x$ by $x^3$, twisting $x$ to $\zeta x$ by a
nonzero field constant, and taking the even or odd coefficients
as a series in $x^2$ and then renaming the variable. For this last
operation the order becomes at least half the old order minus one.
The sections of a rational function again satisfy the degree bound,
by multiplying the numerator and denominator by the denominator to
make the latter a polynomial in $x^2$.

All statements about linear combinations below use rational functions
with this degree bound. We spell out the dimension argument we will use.
If $m$ series are each $\simeq$ a linear combination of $s<m$ given
series, for fixed $m,s$, then they have a nontrivial polynomial relation
up to $\simeq$ of degree $O(h)$. Indeed take a rational dependence of
the coefficient vectors. A maximal nonzero minor and Cramer's rule
give one with the degree bound, and clearing denominators keeps degree
$O(h)$. For a zero matrix take any unit vector. The series used to
form the combinations may include $1$.

## 3. Eliminating the primitive slope-three rows

Suppose $P_1$ or $P_2$ is nonzero. First let $P_2\ne0$ and write
$$
 P_1/P_2=a(x^2)+x b(x^2)
$$
with rational $a,b$. Divide (2) by $P_2$, move all terms except
$U_1,U_2$ to the right, and take even and odd sections. Renaming
$x^2$ as $z$, we obtain
$$
 \begin{aligned}
 V^2+a V+z^4 b W^4&\simeq T_0,\\
 z W^2+b V+z^3 a W^4&\simeq T_1 ,
 \end{aligned} \tag{3}
$$
where $V,W,a,b$ are now evaluated at $z$. Both right sides are linear
combinations of
$$
 1,\qquad C_3(z),C_3(z)^2,\qquad
 V(z^3),V(z^3)^2,\qquad W(z^3)^2,W(z^3)^4 . \tag{4}
$$
This follows from (1), since $H(x^3)=H(x)+x$. In particular
the ordinary unscaled rows in (2) introduce only the same two
series $V,W$ at the next dilation, in addition to the powers of three.

We claim that one of $W^2,W^4,W^8$ is expressible up to $\simeq$
using lower Frobenius powers of $W$, the list (4) and its squares.
Also $V^2$ is expressible using $V,W^4$ and (4).
The second statement is immediate from (3). For the first, if
$b\ne0$, solve the second equation for $V$ and substitute in the
first. For $a\ne0$ the coefficient of $W^8$ is
$z^6a^2/b^2\ne0$. For $a=0$ the highest term is $W^4$ with
coefficient
$$
 z^2/b^2+z^4b\ne0 ,
$$
because $b^3=z^{-2}$ would be impossible by the order at zero.
If $b=0$ and $a\ne0$, the second equation directly gives $W^4$
in terms of $W^2$ and (4). For $a=b=0$ we get $W^2$ directly.
Finally if $P_2=0$, divide by $P_1$.
The two sections of $U_1$ give $V$ and $z^3 W^4$ directly in terms
of (4). This likewise permits reduction beginning at $W^4$, and
squaring gives $V^2$ in terms of squares of (4).

## 4. A linear upper bound on a two-parameter dimension

For $l\ge0$ write $V_l=V(x^{3^l})$, $W_l=W(x^{3^l})$.
Take fixed positive integers $J,L$. All the $JL$ series
$$
 V_l^{2^j}\qquad(0\le l<L,\ 0\le j<J) \tag{5}
$$
are expressible up to $\simeq$ in terms of the following list,
where $M=J+5L$.
$$
 \begin{array}{ll}
 1,\\
 V_l,W_l,W_l^2,W_l^4 & (0\le l<L),\\
 V_L^{2^i},W_L^{2^i},C_3(x)^{2^i} & (0\le i\le M).
 \end{array} \tag{6}
$$
Here the constants in the degree bound can depend arbitrarily
on $J,L$, which are fixed before taking the sequence of relations.

Indeed apply the preceding reduction rules with $z=x^{3^l}$.
To reduce powers of $V_l$ with Frobenius index at most $m$, square
the equation for $V_l^2$ repeatedly and substitute in decreasing
order of index. This leaves $V_l$ and powers of $W_l$ of index at
most $m+1$. To reduce the latter, use the equation for $W_l^8$
(or the indicated lower power) and its successive squares, again
in decreasing order. The powers of next-level series and of
$C_3(x^{3^l})$ used in these substitutions have index at most $m+5$,
since (4) and its squares have index at most three. Finally
$x C_3(x^3)=C_3(x)+1$ expresses each $C_3(x^{3^l})$ using just
$C_3(x)$ and $1$. This proves (6) by induction in the level.

Now work over a field of characteristic two containing a primitive
seventh root $\zeta$ of unity, for instance an algebraic closure.
For each series in (5) take the section keeping those exponents
$e$ with
$$
 e\equiv 3^l2^j\pmod7
$$
and leaving the exponents unchanged. This is a linear combination
of the seven twists $x\mapsto\zeta^t x$ by the geometric sum
identity. The selected series for all $l,j$ together are therefore
expressible using the seven twists of (6), a list of at most
$$
 7(1+4L+3(M+1))
$$
series. Take $J=L=1000$, so this number is less than $JL$.
The dimension argument in Section 2 gives a nontrivial polynomial
relation of degree $O(h)$ up to $\simeq$ among the selected series.

In $V$, the condition on the index is $n\equiv1\pmod7$, exactly
$7\mid 6n+1$. The contributing terms have $6n+1=7^r$, $r\ge1$.
Thus the selected series are exactly
$$
 \sum_{r\ge1}x^{3^l2^j(7^r-1)/6}.
 \tag{7}
$$
They admit no such relation. To see it, any two distinct triples
$(l,j,r)$ give distinct numbers $3^l2^j7^r$ by unique factorization.
With $l,j$ in the fixed ranges, the ratios of two distinct such numbers
are uniformly separated from one, since only finitely many ratios
are in $[1/2,2]$. Subtracting $3^l2^j$ and dividing by six changes
this separation by only bounded additive errors after rescaling.
In particular every sufficiently large exponent $e$ in (7) is at
distance $\gg_{J,L}e$ from every other exponent.

Take a nonzero polynomial coefficient in the relation. In its series
choose the first exponent $e$ above $C' h$ with $C'$ sufficiently
large relative to the degree bound and separation constant. We have
$e=O_{J,L,C'}(h)$ since successive exponents in that series grow
by a bounded ratio. Multiplication by the polynomial gives a
nonzero block at $e$ which no other term can meet, and which is
entirely below the asserted order of vanishing for large members
of the sequence. This contradiction handles every case with a
primitive slope-three term.

## 5. The ordinary rows and multiples of three

It remains to exclude
$$
 P A+P_0(H+H^2)\simeq R .
$$
For $P=0$, the exponents $3^r,2\cdot3^r$ are separated by a fixed
fraction of their size, so the same isolated-block argument applies.
For $P\ne0$, divide by $P$ and extract exponents divisible by seven
using the seven twists. On the left the series $A$ gives
$$
 \sum_{r\ge1}(x^{7^r}+x^{2\cdot7^r}).
$$
On the right we have rational combinations of $1$ and the twists of
$H,H^2$. Clearing denominators produces a nonzero polynomial of
degree $O(h)$ times the displayed series on the left. The right
has support only within $O(h)$ of zero and of $3^s,2\cdot3^s$.

Among two successive powers $7^r,7^{r+1}$, at least one has distance
at least a fixed positive fraction of its size from every $3^s,2\cdot3^s$.
Otherwise ratios from $\{1,2,1/2\}\,3^{\mathbb Z}$ could approach
seven, which is impossible by discreteness near seven and unique
factorization. Choose $7^r$ just above a sufficiently large constant
times $h$. The selected exponent is still $O(h)$, and its polynomial
block cannot meet the right side or any other block on the left.
This contradicts $\simeq$ and finishes the proof.
