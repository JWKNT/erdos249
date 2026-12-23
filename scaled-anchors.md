# Two positions at a prescribed bit via multiplication by a power of two

Write $S=\sum_{n\ge1}\varphi(n)2^{-n}$, $a_i=\varphi(i)/2$,
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod 2^m$.
Fix $\kappa>\tfrac34\ln2$, set
$$
 L=\ln X,\quad V=\ln L,\quad H=\lceil\exp(\kappa L/V)\rceil ,
$$
and choose any integer $0\le h\le c_\kappa\sqrt{L/V}$ for
$c_\kappa>0$ sufficiently small. Put $E=2^h$, $F=2E$.

**Theorem.** At every sufficiently large integer scale $X$ there
are $X^{1-o(1)}$ distinct endpoints $t=Fp\in[2.46X,2.51X]$,
$p$ prime, each admitting both of the following constructions.
In each take $t-H\le i<t$ and coprime positive integers $A,B$
such that
$$
  A A_m(t)-B A_m(i)\equiv 2^{m-1}\pmod{2^m},
  \qquad |A s_t-B s_i|\le E .                               \tag{1}
$$

* **Prescribed bit.** Take $m=h+1$, $A$ odd and
  $\max(A,B)\ll X^2/E$.
* **Smaller coefficients.** Take
  $h<m\le\lceil\log_2 X\rceil+\lceil\exp(C(h+1)(h+V))\rceil$
  and $\max(A,B)\ll X/E$, with an absolute $C$.

Partners and coefficients may differ. In either case some
coefficient is odd. Placing a current prime $3\bmod4$ there,
with the other current half-totient even, gives odd current pairing
at $\gg X/L$ legal depths $K\in[X,1.05X]$ by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
The precisions used are $o(X)$, so the labels agree with the
weighted columns through the selected bit.

The error can be made strict if $S$ is nondyadic. Under rationality
with odd denominator part $q$, we can also attain $E/q$ at
$m=h+1$ with height $\le2qX/E$ at the same endpoints. This is
the minimum possible for $m>h$ by the
[tail congruence](pair-split.md#2-when-the-equality-persists).

For example the second construction gives height
$O(X\exp(-c\sqrt{L/V}))$ and error divided by $2^m$ at most $1/2$.
The theorem does not make that ratio tend to zero. In the
first construction the **absolute** error allowance grows with
the prescribed bit.

## 1. The primes to be used

Choose $0<\lambda<1/4$ and $\kappa_2$ with
$(1-\lambda)\ln2<\kappa_2<\kappa$. Fix $\delta>0$ so small that
$\kappa_2+4\delta<\kappa$ and $\delta<\kappa_2/2$. We will arrange
$$
 \begin{gathered}
 p\equiv3\bmod8,\qquad r\mid a_p\ \Longrightarrow\ r>X^\lambda
                       \quad(r\text{ prime}),\\
 F\mid a_{t-j}\quad(1\le j\le h+1),\qquad t=Fp .
 \end{gathered}                                                 \tag{2}
$$
By multiplicativity, $a_t=E a_p$, including $h=0$. In particular
$$
          A_{h+1}(t)=E,\qquad A_{h+1}(t-1)=0 .
$$
We prove there are at least $X\exp(-2\delta L/V)$ such $t$.
Moreover the second line of (2) will hold on a whole progression
$t\bmod J$ with $J\le\exp(\delta L/V)$ and
$\ln(2J)\ll(h+1)(h+V)$.

### 1.1. Choosing the progression

Let $x=X/F$, $d=h+2+\lceil40V\rceil$. Choose distinct primes
$r_j\equiv1\bmod 2^d$ in $(2^{4d},2^{4d+1}]$ for
$1\le j\le h+1$. There are $\gg2^{3d}/d$ candidates by
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4),
since $3/4>17/30$ and higher prime powers are negligible.
We make one selection below to ensure a small total error in the sieve.
Put
$$
       J=\prod_{j=1}^{h+1} r_j,\qquad R=8J,\qquad
       p\equiv3\bmod8,\qquad Fp\equiv j\bmod r_j .
$$
This specifies a unit class $b\bmod R$. As $0<j<F<r_j$,
$b\not\equiv1\bmod r_j$. The prime-power formula gives
$F\mid a_{Fp-j}$. Since $\ln R\le O(1)+(4d+1)(h+1)\ln2$,
decreasing $c_\kappa$ gives the asserted bound on $J$.

Use a fixed nonnegative nonzero smooth weight $w$ supported
inside $(2.46,2.51)$ and the normalized prime average
$$
             P(\chi)=x^{-1}\sum_p(\ln p)w(p/x)\chi(p).
$$
By [summability of primitive twists](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
the sum of $|P(\chi)|$ over primitive characters of conductor
$f\le x^{1/100}$ is $O(1)$. Charge this weight to every candidate
prime dividing $f$. All charges together are $O(L)$, since
$f$ has $O(L)$ prime factors. Discard every candidate charged
more than $L^{-10}$. There are only $O(L^{11})$ such candidates,
so we can choose $h+1$ remaining ones. Thus the weight from
these small conductors meeting $J$ is $O((h+1)L^{-10})$.

### 1.2. Sieve errors in the progression

Take $z=X^\lambda+1$, fix $2<s<\min(3,1/(2\lambda))$ and
put $Y=z^s$. For odd squarefree $l\le Y$ coprime to $R$ let
$P_l$ be the same normalized average with the two restrictions
$p\equiv b\bmod R$ and $p\equiv1\bmod l$ in place of $\chi$.
We claim
$$
 \sum_l\left|\varphi(R)P_l-\frac{P(1)}{\varphi(l)}\right|
                         \ll L^{-3}.                            \tag{3}
$$
Indeed $RY\le x^{1/2-\xi}$ for some fixed $\xi>0$. For each
$l$ expand the class in characters. All sampled primes exceed
$Rl$, so induced characters have the same values as their
primitive versions. Summing errors by conductor gives at most
$$
    \sum_{1<f\le RY}\sum_{\chi\bmod f}^{*}
           |P(\chi)|\sum_{\substack{l\le Y\\ f\mid Rl}}
                    \frac{1}{\varphi(l)} .
$$
The inner sum is $\ll L/\varphi(f/(f,R))$ since
$\sum_{n\le Y}1/\varphi(n)\ll\ln(2Y)$ and
$\varphi(ab)\ge\varphi(a)\varphi(b)$. The sum estimate follows
by expanding $n/\varphi(n)=\sum_{d\mid n}\mu^2(d)/\varphi(d)$.

For $f\le x^{1/100}$ meeting $J$, use the preceding charge
bound. For the others in this range, $(f,R)\le8$. When
$f>L^{20}$ use $\varphi(f/(f,R))\gg\sqrt f$ and summability.
For smaller nonprincipal conductors use
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
with an arbitrarily large logarithmic saving and partial
summation. The combined cost is $O(L^{-3})$.

For $x^{1/100}<f\le RY$ use dyadic intervals $U<f\le2U$.
By [Vaughan's mean value inequality, Akbary and Hambrook, Theorem 1.2](https://arxiv.org/pdf/1309.2730#page=2)
and partial summation,
$$
  \sum_{U<f\le 2U}\sum_{\chi\bmod f}^* |P(\chi)|
  \ll L^4(1+x^{-1/2}U^2+x^{-1/3}U^{3/2}+x^{-1/6}U).
$$
Removing higher prime powers costs $O(U^2 x^{-1/2} L^2)$,
already covered. The inner sum over $l$ is
$\ll L^2 R/U$ using $n/\varphi(n)\ll\ln(2n)$. Since
$R=x^{o(1)}$ and $U\le x^{1/2-\xi}$ this gives a power saving
after summation, proving (3).

Now apply the [lower linear sieve](one-bit-unit.md#1-a-short-interval-of-rough-shifted-primes)
to the weighted primes in the class. The density of the condition
$l\mid a_p$ is $1/\varphi(l)$ for squarefree $l$ coprime to
$R$, and zero for $l$ meeting $R$. The latter assertion uses
$p\equiv3\bmod8$ and $b\not\equiv1\bmod r_j$.
The dimension-one upper bounds on local products remain valid
after deleting these primes, and the full survival product is
$\gg1/L$. With base mass $P(1)\asymp1$ after multiplying by
$\varphi(R)$, (3) gives $\gg x/(\varphi(R)L^2)$ primes satisfying
(2), which suffices.

## 2. What failure at one anchor implies

Partition $[2.46X,2.51X]$ into pieces of at most $H$ consecutive
integers. Call an anchor bad if its construction fails, requiring
strict error for nondyadic $S$. Work separately with the two
constructions. If $t_0$ is a bad anchor, we will construct
an odd positive integer $D\le4Q$, $Q=\lceil16X/E\rceil$,
and integers $H_j$ back through the piece (apart from at most
the first $J$ positions), satisfying
$$
 \begin{aligned}
 H_j&=2H_{j-1}-D a_j,\\
 D s_j-H_j&=2^{j-t_0}(D s_{t_0}-H_{t_0}),\qquad
                    |D s_{t_0}-H_{t_0}|\le16X/T .              \tag{4}
 \end{aligned}
$$
Here $T$ is the height cap specified below. Divide out any
common factor of $D$ and $H_{t_0}$. This works throughout by
the recurrence and oddness of $D$. Thus $(D,H_j)=1$ everywhere.

For both constructions test $t_0$ against $t_0-1$ first.
Use the [two-coordinate alternative](two-heights.md#1-a-two-coordinate-alternative)
with tolerance $E$ and height $T\ge 2^{10}Q$. This proof
applies since both tails are $\gg\sqrt X$ and $E=X^{o(1)}$,
as in [the height argument](height-precision.md#1-a-list-of-test-indices).
An odd first coefficient would give the prescribed bit by (2).
Hence there are coprime $u,v\le Q$, $u$ even, $v$ odd, with
$|u s_{t_0}-v s_{t_0-1}|\le8X/T$. Before dividing out any gcd put
$$
            D=2u-v,\qquad H_{t_0}=v a_{t_0}.
$$
This gives the last bound of (4) since $2s_{t_0-1}=s_{t_0}+a_{t_0}$.
Thus $D$ is positive as $a_{t_0}\gg\sqrt X$, and odd. Define
all earlier $H_j$ backwards by (4), for now as dyadic rationals.

### 2.1. Prescribing the bit without a loss for long gaps

Take $T=\lceil10^7 X^2/E\rceil$. For every earlier index $i$
in the piece, put $x_1=s_{t_0}$, $y_1=s_i$. Test the two
coordinates $x_1,Fy_1$. Any odd first coefficient $A$ and
second coefficient $B$ divisible by $F$ give the midpoint
in (1) at $h+1$, **whatever the label at $i$**.

We claim that failure gives coprime positive integers $u_i,v_i$
with
$$
  u_i\text{ even},\quad v_i\text{ odd},\qquad
  \max(u_i,Fv_i)\le128X,\qquad
  |u_i x_1-Fv_i y_1|\le16FX/T .                               \tag{5}
$$
Take the values $a x_1-b F y_1$ for $0\le a\le T/2$,
$0\le b\le T/(2F)$ integral. They lie in an interval of
length at most $2TX$ and number more than $T^2/(4F)$, counting
multiplicity. Two differ by at most $16FX/T$. Both nonzero
coordinate differences have the same sign, and neither can
vanish since $x_1,y_1\gg\sqrt X$. Divide the differences by
their gcd before putting the $F$ back. Write the result as
$u,v$ with $\Delta=u x_1-Fv y_1$. If $u$ is odd, $(u,Fv)=1$
and we have a success. Thus $u$ is even and $v$ odd.

If $\max(u,Fv)>128X$, choose $1\le A\le u+1$, $1\le b\le v$
with $Av-bu=1$ by inversion modulo $u$, using $A=u+1$ for
$v=1$. Then $A$ is odd and $(A,Fb)=1$. The identities
$$
 v(Ax_1-Fb y_1)=x_1+b\Delta,\qquad
 u(Ax_1-Fb y_1)=F y_1+A\Delta
$$
would give an error $\le2FX/\max(u,Fv)+2|\Delta|<E$
at height at most $T$. This proves (5).

If $H_{i+1}$ is integral then so is $2H_i$. Therefore
$$
                Fv_i H_i-u_i H_{t_0}\in E\mathbb Z
$$
since $E\mid H_{t_0}$. By (4) and (5) its magnitude is at most
$$
            (4Q\cdot16F+256X\cdot16)X/T<E.
$$
It vanishes. As $u_i$ is even we have
$H_i=(u_i/2)(H_{t_0}/E)/v_i$ with odd denominator.
Being dyadic as well, $H_i$ is integral. This proves (4) by
induction. The multiple of $E$ in the determinant saves a
factor $E$ in the height bound.

### 2.2. Using a choice of bits

Take $T=2^{10}Q$, $M=\lceil\log_2 X\rceil+2J$.
In the piece test $t_0$ against every earlier $i$ with
$i\equiv t_0-1\bmod J$. All have $A_{h+1}(i)=0$ by the
progression in Section 1. Their gaps are at most $J$ and
the last gap is one. Apply the
[backward determinant argument](height-precision.md#2-a-determinant-divisible-by-the-full-modulus)
with tolerance $E$ (relative parameter one). Its two estimates
are $2X/Q+16X/T<E/2$ and $32\cdot2^J QX/T<2^{M-J}$,
so they apply unchanged. The initial approximant at $t_0-1$
is the one above. The argument proves integrality at the
tested indices and
$$
                   H_j+D A_M(j)\equiv0\pmod{2^M} .             \tag{6}
$$
Integrality and (6) propagate forward from the first test to
all intermediate indices by recurrence. The common odd divisor
removed in (4) preserves (6). This proves the claim with the
second height cap.

## 3. Matching two anchors in the same piece

Discard the $O(X^{1-c})$ exceptional primes of the
[joint factor count](rough-anchors.md#1-a-counting-bound-independent-of-the-denominator).
That count works unchanged here. Its proof counts all possible
$p=1+2g(2c'-b')/D$ with $g\mid a_p$, using only the upper
bound $a_p\ll X$ and the size bounds on the reduced coordinates
$b',c'$.

Suppose a piece contains at least $\exp(\kappa_2 L/V)$ remaining
bad anchors. Choose the last as $t_0$ and discard, for the
following selection, the first $2J+2h+10$ positions and those
within $20\log_2 X$ of $t_0$. This costs a vanishing fraction.
For every retained $t=Fp$ take
$$
                     b_p=H_t/E,\qquad c_p=H_{t-1}/E .
$$
The recurrence from $h+1$ steps back gives
$H_j\equiv-D A_{h+1}(j)\bmod F$. Hence $b_p,c_p$ are integral
with $b_p$ odd and $c_p$ even. They are positive and at most
$2DX/E$ by (4) and the bounds $\sqrt X\ll s_j\le1.4X$ here.
Most importantly
$$
                      2c_p-b_p=D a_p,\qquad
                        (b_p,c_p)\mid a_p.                     \tag{7}
$$
The second relation uses $(D,H_j)=1$. Thus dividing by $E$
recovers exactly the equation at the underlying prime.

Apply the [cross gcd argument](rough-anchors.md#2-a-small-cross-gcd)
with the same $\lambda,\kappa_2$. The $a_p$ are pairwise
coprime by (2) and the gap bound. Counting the supports uses
only (7), $D\ll X$, the bound $2DX$ on coordinates and the
joint factor count, and is valid with a constant fraction of
$\exp(\kappa_2 L/V)$ indices. Obtain $p\ge r$ with
$$
          g=(b_p,c_r)\le\max(1,DX^{-\epsilon})
$$
for some fixed $\epsilon>0$. Put $t=Fp$ and $i=Fr-1$.
These lie in the same piece, with $t-H\le i<t$.

For the prescribed bit, $b_p/g,c_r/g\le2DX/E<T$. For the
second construction they are in fact at most $Q$. Indeed
failure at $t$ tested against $i$ gives coprime $u,v\le Q$
with $|u s_t-v s_i|\le8X/T$ and
$u A_M(t)\equiv v A_M(i)\bmod2^M$ by the
[small approximant argument](height-precision.md#1-a-list-of-test-indices),
since $A_{h+1}(i)=0$. By (6), $uH_t-vH_i$ is a multiple of
$2^M$ of magnitude at most $(4Q\cdot8+2Q\cdot16)X/T<2^M$.
Hence $b_p/g=v,c_r/g=u$.

Both reduced coordinates tend to infinity since $g\le D$
and the tails are $\gg\sqrt X$. For each sign we can choose
positive coprime $A\le c_r/g,B\le b_p/g$ with
$A b_p-B c_r=\pm g$. Then $A$ is odd, giving the prescribed
bit, and
$$
         D(A s_t-B s_i)=\pm E g+
                   (A-2^{i-t}B)(D s_t-H_t).                   \tag{8}
$$
The coefficient of the perturbation is positive for both
signs since
$$
       (2^{t-i}A-B)H_i
           =A D\sum_{j=i+1}^t2^{t-j}a_j\ \pm E g>0
$$
by $a_t=E a_p$ and $g\le D$. The perturbation is $o(1)$
by (4) and the buffer below $t_0$. Choose the opposite sign
to obtain error at most $Eg/D\le E$. Equality forces zero
perturbation and $g=D=1$, hence integral $s_t$ and dyadic
$S$. This contradicts failure in both constructions.

For the separate rational assertion use $D=q,H_j=q s_j$
directly, counting failures to achieve $E/q$ at height $2qX/E$.
The coordinates are integral and prime to $q$ at these indices.
The same argument gives $g=1$ for large $X$ and the exact
Bézout value in (8).

For each assertion the total losses are
$O(X^{1-c}+(X/H)\exp(\kappa_2 L/V))=o(X\exp(-2\delta L/V))$.
Removing their union from the sample in Section 1 proves
the theorem.
