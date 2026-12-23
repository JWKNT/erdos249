# Exactly how much more height does the prescribed bit need?

Write $x=s_p$, $y=s_{p+\sigma}$ on either side $\sigma=\pm1$,
using the tails and labels of [the adjacent tests](adjacent-factor.md).
Suppose the two labels modulo $2^m$ are $2^{m-1},0$ in that
order. The coefficient on the prime must be odd. The real test is
$$
             |Ax-By|<E,\qquad 1\le A,B<N,\qquad A\text{ odd}.    \tag{1}
$$
Take $N$ integral, $\max(x,y)<NE$ and $2E<\min(x,y)$.
These hold at $E=a_p/N$ for large primes and $N$ a fixed
positive power of $p$. Common factors can be removed in (1).

**If (1) fails**, dropping the oddness requirement leaves
exactly one primitive solution $(u,v)$. It has $u$ even and
$v$ odd. Write $r=ux-vy$. Then $uE\le y$ and $vE\le x$.

* If $r=0$ no amount of height suffices on this side.
* Otherwise let $j=-\operatorname{sign}r$. Take the first integer
  $A$ satisfying
  $$
     A>\frac{y-uE}{|r|},\qquad A\equiv jv^{-1}\pmod u,
     \qquad B=(Av-j)/u .                                      \tag{2}
  $$
  This gives the **minimum** height $\max(A,B)$ for the strict
  real test with the odd coefficient, among all positive pairs.
  Both coordinates are separately minimal. They are coprime,
  and $Av-Bu=\pm1$.

## 1. Proof

Take the larger of $x,y$ as modulus and put the first $N$
multiples of the smaller, starting with zero, on that circle.
Closest spacing gives a positive pair below $N$ with error
at most $\max(x,y)/N<E$. A zero coefficient is excluded by
$E<\min(x,y)$. Reduce it to $(u,v)$. Failure forces even $u$,
so $v$ is odd.

If two distinct primitive pairs were available, choose two
with minimum nonzero absolute determinant. Half their sum
is integral by parity. It lies in the same positive box with
error $<E$ and halves that determinant with either original
vector, even before reduction. This contradicts minimality.

For $\epsilon=\operatorname{sign}r$ (either sign if zero) take
$1\le A_0<u$ with $A_0v-B_0u=-\epsilon$. Then $A_0$ is odd,
$0\le B_0\le v$, and
$$
 A_0x-B_0y=(A_0r-\epsilon y)/u=(B_0r-\epsilon x)/v.
$$
If either $uE>y$ or $vE>x$, this has magnitude $<E$, forcing
$B_0>0$ and contradicting failure. Thus both weak inequalities
hold as claimed. When $r=0$ any odd $A$ gives error at least
$y/u$ by the nonzero determinant, proving the first case.

For $r\ne0$ put $T=(y-uE)/|r|$. With $Av-Bu=j$ the exact
error condition is $T<A<T+2uE/|r|$. Formula (2) gives
$T<A\le T+u$ and hence a solution. Positivity of $B$ follows
from $Ax>E$, and the unit determinant gives oddness and
coprimality. Moreover $A>u$, since $A<u$ would imply $B\le v$
and violate the original failure, and $A=u$ is impossible.

For any other positive solution with odd first weight write
$A'v-B'u=dj$. Then $d\ge1$ since the determinant is odd and
the opposite sign gives error at least $y/u$. Thus $A'>dT$
and $A'\equiv dA\bmod u$, so $A'\ge dA-(d-1)u\ge A$.
Substitution gives $B'\ge dB-(d-1)v\ge B$, since $A>u$
implies $B\ge v$. This proves (2).

## 2. Keeping the original height instead

Suppose both sides fail, with primitive solutions
$(u_L,v_L),(u_R,v_R)$ and errors $r_L,r_R$.
Write $a=a_p$, $b=a_{p+1}$ and set
$$
 d_L=2u_L-v_L,\qquad d_R=2v_R-u_R,\qquad
 D=d_L v_R b-d_R v_L a .
$$
The integer $D$ equals $2d_Rr_L+d_Lr_R$ by the tail
recurrence. Replacing each error by its corresponding weighted
label gives $-D$ modulo every tested power of two by the label
recurrence. Therefore if $D\ne0$ one of the two vectors works at
some bit $m<k\le 1+v_2(D)$, provided that precision is legal.

In fact the **least** working bit at height below $N$ is the
earlier of the two first nonzero label bits. The uniqueness
above proves this without a search over all coefficient pairs.
For primes as in [the prescribed-bit theorem](adjacent-shifted.md)
with $q>N$, $E=a/N$, we have $D\ne0$. Indeed
$d_Ls_{p-1}=u_La+r_L$ and $u_LE\le s_{p-1}$ imply
$0<d_L<N+1$. Hence $q\nmid d_Lv_Rb$ while $q\mid a$.
In particular at least one of the real errors is nonzero, so
one can also keep the prescribed bit by (2).

See the [full calculation](experiments/adjacent/factor/README.md#minimum-repairs)
for both options on every failure.
