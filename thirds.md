# A summatory totient test for adjacent error at most one

Write $\Phi(X)=\sum_{i\le X}\varphi(i)$, $a_i=\varphi(i)/2$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$, and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod 2^m$ when $i-m\ge2$.
Call $n$ a success at cap $M$ and height $T$ if, for some
$1\le m\le M$ and coprime positive integers $v,w\le T$,
$$
 v A_m(n)-w A_m(n-1)\equiv 2^{m-1}\pmod {2^m},
 \qquad |v s_n-w s_{n-1}|\le1.                              \tag{1}
$$
All caps used below are at most $0.38n$ for large $n$. Thus the
[adjacent depth argument](adjacent-criterion.md#1-a-common-depth-and-a-single-real-phase)
gives $\gg n/\ln n$ legal depths with odd current pairing.

[Section 6](#6-a-sharp-distinction-between-dyadic-and-other-rational-sums)
also gives a result without any summatory test. Strict error below
$1/2$ at height $n$ and cap $\lceil\log_2 n\rceil+1$ occurs
infinitely often if and only if $S$ is nondyadic.

Set $N=3^j$, $B=\lceil\log_2 N\rceil+2$, and take $j$ sufficiently
large. The only hypothesis for the following finite implications is
$$
                           3\nmid\Phi(2N).                       \tag{2}
$$

* At least one of $N,4N/3,2N$ succeeds at height $10N$, with
  respective caps $B,N/3+B,2N/3+B$.
* For any integer $1\le h\le N/3$, at least one of
  $N,N+h,\ldots,N+\lfloor N/h\rfloor h,2N$ succeeds at
  height $10N$ and cap $B+h$. In particular $h=1$ costs only
  $\lceil\log_2 N\rceil+3$ bits.
* One bit suffices at height $2^{N^\eta}$ for each fixed
  $7/12<\eta<1$ if we add intermediate primes $3\bmod4$.
* One can require **one bit at an endpoint** $N$ or $2N$ if the
  height at $N$ is raised to $100N^2 2^N$ and that at $2N$ to
  $100N^2$. Under rationality of $S=\sum_{i\ge1}2^{-i}\varphi(i)$,
  with odd denominator part $q$, the one-bit conclusion holds
  at height $10qN$ with error exactly $1/q$.

These are unconditional implications from an ordinary integer sum.
In particular they do not assume irrationality. We do not establish
that (2) holds for infinitely many $j$. Section 4 records a stronger
necessary condition for failure even when (2) does not hold.

## 1. Why the summatory function appears

Put $W(x)=\sum_{i\le x}(-1)^i\varphi(i)$. For every positive $i$,
$$
              \varphi(2i)\equiv(-1)^{i+1}\varphi(i)\pmod3 .
$$
This uses $\varphi(2i)=\varphi(i)$ for odd $i$ and
$\varphi(2i)=2\varphi(i)$ for even $i$. Hence
$$
        W(2N)=2\sum_{i\le N}\varphi(2i)-\Phi(2N)
                       \equiv W(N)-\Phi(2N)\pmod3 .
$$
Define
$$
     R(b,c)=\sum_{i=b}^{c-1}2^{c-1-i}a_i,\qquad R=R(N,2N).
$$
As $a_N=a_{2N}=N/3$ is divisible by three, we have
$$
                  2R\equiv-W(2N)+W(N)\equiv\Phi(2N)\pmod3.   \tag{3}
$$
The two endpoint half-totients have no other prime divisor.

## 2. An exact identity from overlapping caps

For $N\le n\le2N$ let $a=a_n$, $x=s_{n-1}$, $C=A_M(n-1)$.
Since $s_n=2x-a$, on putting $u=2v-w$ we have
$$
 v s_n-ws_{n-1}=ux-va,\qquad
 v A_M(n)-w A_M(n-1)\equiv uC+va\pmod {2^M}.              \tag{4}
$$
Take the $a$ points $i x/a\bmod 1$, $0\le i<a$. Two have
circular distance at most $1/a$, giving, after division by a gcd,
$$
     1\le u<a,\qquad \gcd(u,v)=1,\qquad |ux-va|\le1.         \tag{5}
$$
Here $v>0$ and $w=2v-u>0$ since $av=u x+O(1)$,
$aw=u s_n+O(2)$ and $x,s_n\gg\sqrt N$.
The lower bounds follow from $\varphi(i)\ge\sqrt{i/2}$.
Also $x\le N+1$ gives $v\le N+2$, hence $w\le 2N+4$.
If the label in (4) is nonzero modulo $2^M$, its first nonzero
bit gives (1).

Take any list $n_1=N<\cdots<n_l=2N$. Set $g_1=0$ and
$g_i=n_i-n_{i-1}$ for $i\ge2$, and use caps $M_i=B+g_i$,
assuming these fit the depth restriction. Suppose every test
fails. Choose (5) at each index, writing
$z_i=v_i a_{n_i}$, $x_i=s_{n_i-1}$, $C_i=A_{M_i}(n_i-1)$.
Then
$$
           u_i C_i+z_i\equiv0\pmod {2^{M_i}},
             \qquad |u_i x_i-z_i|\le1.                       \tag{6}
$$
For successive indices put $g=g_i$, $R_i=R(n_{i-1},n_i)$.
The two recurrences give
$$
 x_i=2^g x_{i-1}-R_i,\qquad
 C_i\equiv2^g C_{i-1}+R_i\pmod{2^{B+g}}.
$$
In particular
$$
       2^g u_i z_{i-1}-u_{i-1}z_i-u_i u_{i-1}R_i
$$
is divisible by $2^{B+g}$ by the first part of (6).
Its absolute value is at most $2^g u_i+u_{i-1}<2^{B+g}$
by the second part since $u_i<a_{n_i}\le N$. It is zero.
Writing $y_i=z_i/u_i$ gives the exact relations
$$
                  y_i=2^{g_i}y_{i-1}-R_i,\qquad
                  y_l=2^N y_1-R.                             \tag{7}
$$
At both endpoints $a=N/3=3^{j-1}$. By $u<a$ the reduced
numerator of $va/u$ is divisible by three and its denominator
is prime to three. Thus (7) implies $3\mid R$, contradicting
(2) and (3). This proves the two linear-height conclusions,
since an increase in a cap preserves all successes.

## 3. Just one bit

Here we use only $N,2N$ with their common $a=N/3$.
Let $n$ be either endpoint, $x=s_{n-1}$, $C=A_1(n-1)$,
and $U$ any integer at least $10N^2$. If there is no success
at one bit and height $10U$, then there are coprime $u,v$ with
$$
                   1\le u<a,\qquad |ux-va|\le a/U.           \tag{8}
$$
Indeed apply the circle argument to $U+1$ points and reduce
to a primitive pair $1\le u\le U$. We have $x/a\le4$ for large
$N$, so $v,w\le10U$, again positive. By failure $u C+va$
is even. If $u\ge a$, let $\sigma=\operatorname{sign}(ux-va)$,
taking $\sigma=1$ in case of equality. Choose $1\le u'\le u$
and integral $v'$ with $uv'-u'v=\sigma$. Then
$$
       u'x-v'a=\frac{u'}u(ux-va)-\frac{\sigma a}u
$$
has magnitude at most $\max(a/U,a/u)\le1$. This choice of
sign permits $u=a$. It gives positive $v',2v'-u'\le10U$
as before. The two labels cannot both vanish modulo two, by
the unit determinant and odd $a$. This proves (8).

If both endpoint tests fail, use (8) at $n_1=N,n_2=2N$ with
$U_1=10N^2 2^N,U_2=10N^2$. The integer in Section 2 now has
absolute value at most
$$
                   2^N u_2 a/U_1+u_1a/U_2<1.
$$
Hence (7) holds and we have the same contradiction.

To improve the height with extra anchors fix $7/12<\beta<\eta<1$.
Take the endpoints and all intervening primes $3\bmod4$.
Every gap is $\le N^\beta$ for sufficiently large $N$ by the
[short interval estimate at modulus four](experiments/pair_translation/README.md#1-short-intervals-outside-exceptional-conductors),
using an exponent strictly between $1-\beta$ and $5/12$.
At each new anchor $a$ is odd, $a\le N$ and $x/a\le4$, so
(8) holds by the same proof. Take $U=\lceil 10 N^2 2^{N^\beta}\rceil$
at all anchors, with $10U\le 2^{N^\eta}$. If every one-bit test
fails the integer in Section 2 has magnitude at most
$(2^{N^\beta}+1)N^2/U<1$ at every step. Again (7) contradicts (2).

Under rationality put $h_i=q s_{i-1}$ for all sufficiently
large $i$. These are integers coprime to $q$ since
$s_{i-1}\equiv 2^{i-2}S\bmod 1$. The identity
$h_{2N}=2^N h_N-qR$ shows that at least one of $h_N,h_{2N}$
is prime to three. This is automatic if $3\mid q$.
At that index $n$, $\gcd(h_n,qa)=1$. Choose $1\le u\le qa$
and $v$ satisfying $uh_n-vqa=1$. Then $v$ and $w=2v-u$
are positive and at most $10qN$ for large $N$, and the error
is $1/q$. Reducing the recurrence for $h_n$ modulo two gives
$h_n\equiv a_{n-1}\pmod2$ and hence one-bit success by (4).

## 4. The residual obstruction

If a list in Section 2 fails, let $d$ be the reduced denominator
of $y_1$. Since $u_1 C_1+v_1 a_N$ is even, $a_N$ is odd and
$\gcd(u_1,v_1)=1$, we have $u_1$ odd. Thus $d$ is odd.
By (7) it is also the reduced denominator of $y_l$, and
$3\nmid d$. At either endpoint let $b=\gcd(u,a)$, so the
reduced denominator is $u/b=d$ and the reduced numerator is
a multiple of $a/b$, a power of three **strictly larger than**
$d$ by (5). Applying (7) again gives
$$
       d<3^{v_3(R)},\qquad d<N/3,\qquad
       \|d2^{N-2}S\|\le2^{-N}.                               \tag{9}
$$
Indeed the smaller of the two powers of three divides $dR$,
and $d|x_1-y_1|=d 2^{-N}|x_l-y_l|\le 2^{-N}d/u_l\le2^{-N}$.
Here $\|\cdot\|$ denotes distance to the nearest integer.

Condition (9) gives a short list of denominators when $v_3(R)$
is small. The mod-three computation (3) detects exactly when
this list is empty. It does not control the higher valuations.


## 5. A second test using only two linear-height anchors

The next interval gives a different sufficient condition,
$$
                        W(3N)\not\equiv W(2N)\pmod3.             \tag{10}
$$
In this case one of $2N,3N$ succeeds at height $10N$ with
respective caps $B,N+B$. Indeed $a_{2N}=N/3$ and $a_{3N}=N$.
Thus (5) still gives $u<N$ and $v\le 3N/2+2$, while both
half-totients are powers of three. The argument giving (7) applies
unchanged, and failure would imply $3\mid R(2N,3N)$, contrary to
(10). The caps are within $0.38n$ for large $N$. One can reduce
the caps by inserting intermediate anchors as in Section 2, with
$B$ replaced by $B+1$ since $u<3N/2$ there.

In particular, if there are only finitely many adjacent successes
at height $10n$ and cap $\lceil\log_2 n\rceil+4$, then eventually
$\Phi(2\cdot3^j)\equiv0\pmod3$ **and** $W(3^j)$ is constant
modulo three. Neither eventual behavior has been ruled out here.

For a finite check the following computes the residues of
$\Phi(2\cdot3^j)$ by grouping equal quotients in the identity
$\sum_{d\le x}\Phi(\lfloor x/d\rfloor)=x(x+1)/2$, which follows
from $\sum_{d\mid n}\varphi(d)=n$.

```python
from functools import cache

@cache
def phi_sum_mod_three(n):
    i, total = 2, n * (n + 1) // 2
    while i <= n:
        quotient = n // i
        end = n // quotient
        total -= (end - i + 1) * phi_sum_mod_three(quotient)
        i = end + 1
    return total % 3

assert [phi_sum_mod_three(2 * 3**j) for j in range(1, 17)] == [
    0, 0, 0, 0, 2, 0, 2, 2, 1, 0, 0, 2, 2, 1, 0, 0
]
```

## 6. A sharp distinction between dyadic and other rational sums

Independently of (2), the following two statements are equivalent.

* $S$ is not a dyadic rational.
* For arbitrarily large $n$, there are coprime positive integers
  $v,w\le n$ giving the midpoint in (1) with
  $m\le\lceil\log_2 n\rceil+1$ and
  $|v s_n-w s_{n-1}|<1/2$.

The dyadic case precludes even a strict error below one. Indeed
eventually $s_i$ is integral, and the exact recurrence gives
$s_i\equiv-A_m(i)\bmod 2^m$ for both $i=n-1,n$ at these caps.
Thus (1) forces the error to be a nonzero integer.

Conversely suppose the second statement fails. For every sufficiently
large $n$, take $a=a_n$, $x=s_{n-1}$, $M_n=\lceil\log_2 n\rceil+1$
and apply the circle argument to $2a+1$ points. After reduction,
$$
    1\le u_n\le 2a,\quad \gcd(u_n,v_n)=1,\qquad
    |u_n x-v_n a|\le\frac a{2a+1}<\frac12 .
$$
The coefficients $v_n,w_n=2v_n-u_n$ are positive and at most $n$
for large $n$. Indeed $v_n\le 2x+1/a$ and
$w_n\le2s_n+1/a$. Uniformly $2s_i\le5i/6+2$ since the even
arguments take at least a third of the geometric weights and
lose a factor of two in $\varphi(i+j)/(i+j)$.

Every label must then vanish at its cap. Apply the argument of
Section 2 to $n,n+1$. Since $M_n\le M_{n+1}\le M_n+1$, the integer
$$
       2u_{n+1} v_n a_n-u_n v_{n+1}a_{n+1}-u_nu_{n+1}a_n
$$
is divisible by $2^{M_{n+1}}$. Its magnitude is below
$u_{n+1}+u_n/2\le n+1+n/2<2^{M_{n+1}}$. Hence
$y_n=v_n a_n/u_n$ satisfies $y_{n+1}=2y_n-a_n$ throughout
the half-line. The bounded errors $s_{n-1}-y_n$ double at each
step, so they are zero. In particular $S$ is rational.

Let $q$ be its reduced odd denominator part. If $q>1$, choose
any prime $p\mid q$ and take $n=p^k$ arbitrarily large. Then
$h=q s_{n-1}$ is an integer prime to $q$, and
$$
 a_n=p^{k-1}(p-1)/2,\qquad
 \gcd(h,a_n)\le (p-1)/2<q/2.
$$
Consequently $s_{n-1}/a_n=h/(qa_n)$ has reduced denominator
strictly greater than $2a_n$. This contradicts the *exact*
representation $s_{n-1}/a_n=v_n/u_n$ above. Thus $q=1$,
proving the equivalence.

In fact for rational $S$ with $p\mid q$ the success occurs at
**every** sufficiently large $p^k$. At such $n$ the approximation
just constructed has nonzero error $D$, with $0<|qD|<q/2$.
The label cannot vanish since it is congruent to $-D$ after
multiplying both by $q$ modulo $2^{M_n}$. One may also realize
the minimum possible nonzero absolute error
$\gcd(h,a_n)/q$ by Bézout at height $O(qn)$.

Thus if there are only finitely many successes even at error
**at most one**, cap $\lceil\log_2 n\rceil+4$ and height $10n$,
then $S$ must be dyadic, and both eventual congruences of
Section 5 must hold. Neither the dyadic possibility nor these
congruences are eliminated by this argument.
