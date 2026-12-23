# Sublinear height at the original bit by using a rough neighbor

Put $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod2^m$. We seek primes
$p\in[2.46X,2.51X]$ and a partner $i$ for which
$$
 \begin{aligned}
 A A_m(p)-B A_m(i)&\equiv2^{m-1}\pmod{2^m},\\
 |A s_p-B s_i|&<\frac{p-1}{2Q},\qquad Q=p^\alpha,
 \end{aligned}                                                   \tag{1}
$$
with $A,B$ positive coprime, **$A$ odd and $B$ even**.

* For **each fixed** $m\ge1$ and $0<\alpha<1/7$ there are
  $\gg_{m,\alpha} X/(\ln X)^2$ such primes at every sufficiently
  large scale, with $i=p-1$ or $p-2$ and height $<6Q$.
* For $0<\alpha<1/8$ and any $\eta>0$, the same conclusion
  holds with at least $X^{1-\eta}$ primes for **any prescribed**
  $1\le m\le c_{\alpha,\eta}\sqrt{\ln X}$.
* For $m=1$ and $0<\alpha<1/7$ there are
  $\gg_\alpha X/(\ln X)^2$ primes giving **gap one**,
  $i=p-1$ or $p+1$, and height $<2Q$.

In each case we get odd current pairing at $\gg X/\ln X$
legal depths $K\in[X,1.05X]$ simply by taking $p-K$ prime
$3\bmod4$. Indeed the other coefficient is even and $m\le K$.
Thus a power saving in absolute error and sublinear height hold
at the same prescribed bit. The [large-factor argument](adjacent-shifted.md)
gives a substantially smaller error when the bit or the height
can increase. Here the error still grows as a power of $p$.

## 1. One approximation and a choice of parity

Write $a=a_p=(p-1)/2$, $x=s_p$ and $b=a_{p-1}$ in the
first two claims, $b=a_{p+1}$ in the third. We will arrange
$$
 \begin{gathered}
 A_m(p)=2^{m-1},\qquad A_m(i)\equiv0\pmod {2^{m-1}}
                         \quad\text{for both possible partners},\\
                       |2b-a|=o(a/Q^2).                        \tag{2}
 \end{gathered}
$$
For $m=1$ the condition on the partner labels is empty.

On the circle take the first $\lceil C Q\rceil$ multiples of
$x/a$, starting with zero. Closest spacing and reduction give
coprime $u,v$ with
$$
       1\le u<C Q,\qquad D=ux-va,\qquad |D|\le a/(C Q),
$$
where $C=21/10$ for the first two claims and $C=11/10$ for
the third. Here $v>0$ and $v\le 2u/3+o(1)$. Indeed
$x\gg_\alpha p^{1-\alpha/2}$ by the prime-power formula, and
$x\le p/3+O(1)$ since the even terms have geometric mass $2/3$
and half the usual upper bound. The same lower estimate holds
for the neighboring tails.

If $u+v$ is odd, take
$$
        i=p-1,\qquad A=u+v,\qquad B=2v .
$$
The error is exactly $D$ since $2s_{p-1}=x+a$.

Otherwise both $u,v$ are odd. Use the appropriate row below.

| Partner | $A$ | $B$ | $A s_p-Bs_i$ |
|:--|--:|--:|--:|
| $p-2$ in the first two claims | $2u+v$ | $4v$ | $2D+v(a-2b)$ |
| $p+1$ in the third claim | $4v-u$ | $2v$ | $-D+v(2b-a)$ |

The identities follow from $4s_{p-2}=x+a+2a_{p-1}$ and
$s_{p+1}=2x-a_{p+1}$. In both rows $A$ is odd and coprime
to $B$, and the perturbation is $o(a/Q)$ by (2). The forward
$A$ is positive since $A x=2v s_{p+1}+O(a/Q)>0$. The height
is at most $(8/3)u+o(1)$ in the first two claims and
$(5/3)u+o(1)$ in the third. This proves (1) from (2).

## 2. Fixed bits

Choose $\max(2\alpha,1/4)<\lambda<2/7$.
For the backward construction impose
$$
 p\equiv 1+2^m\pmod{2^{m+1}},\qquad
 p\equiv j\pmod{r_j}\quad(2\le j\le m+1)
                                                               \tag{3}
$$
with distinct fixed primes $r_j>m+2$ congruent to $1\bmod 2^{m+1}$.
Require every prime factor of $r=(p-1)/2^m$ to exceed $X^\lambda$.
This gives the required count by
[Harper, Propositions 11 and 13 and Lemma 3](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/S0008414X00031631#page=12).
Indeed the class $a_0\bmod k$ in (3) is reduced,
$\gcd(a_0-1,k)=2^m$ and $(a_0-1)/2^m$ is odd. To use the
fixed interval, apply the lower sieve there to the interval
itself. The base mass is the difference of the logarithmic
integrals divided by $\varphi(k)$, the local densities outside
$k$ are unchanged, and the signed errors of Proposition 13
and absolute errors through $(3X)^{1/4}$ are bounded separately
at both endpoints. One may use level $(3X)^\theta$ with
$2\lambda<\theta<4/7$ and sieve limit $(3X)^\lambda$.

Since $r>1$ is odd, $2^{m-1}\mid b=2^{m-2}\varphi(r)$.
Also $2^m\mid a_{p-j}$ for $2\le j\le m+1$ by (3).
Thus $A_m(p-2)=0$, $2^{m-1}\mid A_m(p-1)$ and
$A_m(p)=2^{m-1}$. Multiplicativity gives
$$
                  \frac{2b}a=\frac{\varphi(r)}r
                       =1+O_\lambda(X^{-\lambda}),              \tag{4}
$$
since $r$ has $O_\lambda(1)$ prime factors. This proves (2).

For the forward construction take $p\equiv-1\bmod4$ with
every odd prime factor of $p+1$ larger than $X^\lambda$, using
[the forward lower sieve](forward-sieve.md). Then $a$ is odd
and
$$
 \frac{2b}a=\frac{p+1}{p-1}
     \prod_{\substack{\ell\mid p+1\\\ell\text{ odd prime}}}(1-1/\ell)
            =1+O_\lambda(X^{-\lambda}).
$$
This proves the one-bit adjacent claim.

## 3. Growing bits

For $\alpha<1/8$ take $2\alpha<\lambda<1/4$. We give details
of the distribution estimate since (3) now varies with $X$.
Write $L=\ln X$. Fix $2<s<3$ with $\lambda s<1/2$ and
$0<\epsilon<\min(1/1000,\eta/2)$ with $\lambda s+4\epsilon<1/2$.
Let $d=\lfloor c\sqrt L\rfloor$. Use the smooth normalized
prime average
$$
 P(G)=X^{-1}\sum_{p\ \mathrm{prime}}(\ln p)w(p/X)G(p)
$$
with fixed smooth nonnegative nonzero $w$ supported inside
$(2.46,2.51)$. Take the progression (3) for each $m\le d$
with the $r_j$ chosen by
[the auxiliary prime selection](gap-two-labels.md#1-choosing-auxiliary-primes-with-small-total-character-sums).
Thus $R=2^{m+1}\prod r_j\le X^\epsilon$ for small enough $c$,
and the sum of $|P(\chi)|$ over primitive characters of conductor
$\le X^{1/100}$ divisible by any of the $r_j$ is $\ll d2^{-20d}$.

For squarefree $l\le Y=(X^\lambda+1)^s$ coprime to $R$, let
$P_l$ denote the mass in (3) also satisfying $l\mid p-1$.
We claim
$$
 \sum_l\left|\varphi(R)P_l-\frac{P(1)}{\varphi(l)}\right|
                            \ll L^{-3}.                        \tag{5}
$$
Expand the class modulo $Rl$ into characters, whose coefficients
after normalization have magnitude $1/\varphi(l)$. For each
conductor $f>1$ put $v=f/(f,R)$. The total weight for each
primitive character is $\ll L/\varphi(v)$ by summing over
multiples of $v$ as in
[the scaled sieve estimate](scaled-anchors.md#12-sieve-errors-in-the-progression).

* For $f>X^{1/100}$ use the Vaughan bound there. A dyadic
  range $U<f\le2U$ contributes at most
  $$
   \ll L^6 X^\epsilon
    (U^{-1}+X^{-1/2}U+X^{-1/3}U^{1/2}+X^{-1/6}),
  $$
  which saves a power since $U\le RY\le X^{1/2-2\epsilon}$.
* Below the cutoff, conductors meeting any $r_j$ cost
  $O(Ld2^{-20d})$. For $v>L^{20}$ use
  $\varphi(v)\gg\sqrt v$ and
  [primitive summability](prime-transfer.md#1-a-summable-estimate-for-primitive-twists).
* In the remaining range, for each $l$ and $v\mid l$, $v\le L^{20}$,
  group together all characters of the two-part for each fixed
  primitive character modulo $v$. The conductor cutoff is now
  automatic. Their signed sum before the factor $1/\varphi(l)$
  is the normalized mass in the class modulo $2^{m+1}$ twisted
  by this character, up to a constant phase, with the principal
  term subtracted for $v=1$. It is $O_A(L^{-A})$ for any fixed
  $A$. Indeed apply [Thorner–Zaman, Corollary 1.4](https://arxiv.org/pdf/2108.10878v2#page=3)
  to the unit classes modulo $2^{m+1}v$, then sum with the
  twist and use partial summation. The logarithm of the
  modulus is $O(\sqrt L)$, and every real primitive conductor
  divides $8v$. For such a conductor the
  [Siegel bound](https://kskedlaya.org/ant/chapter-11.html)
  gives $1-\beta\gg (8v)^{-1/40}\gg L^{-1/2}$ for any
  exceptional zero. The bound is therefore uniform, with
  ineffective constants. There are at most $O(L^{40})$
  possible odd twists, and $\sum_{l\le Y}1/\varphi(l)\ll L$.

This proves (5). Sift by the odd primes up to $X^\lambda$,
omitting the $r_j$ since $p\not\equiv1\bmod r_j$ in (3).
The density is $1/(\ell-1)$ at every sieving prime $\ell$.
The [lower linear sieve](one-bit-unit.md#1-a-short-interval-of-rough-shifted-primes)
with $s>2$ gives $\gg X/(\varphi(R)L^2)$ primes since the
survival product is $\gg1/L$ and $P(1)\asymp1$. This exceeds
$X^{1-\eta}$. Formula (4) applies unchanged.

## 4. A consequence for absolute error at fixed bits

For each **fixed** $h\ge0$ the two conclusions of
[the scaled anchor theorem](scaled-anchors.md) hold with
$$
      \kappa>\tfrac57\ln2,\qquad
      H=\left\lceil\exp(\kappa\ln X/\ln\ln X)\right\rceil
$$
in place of the earlier $\kappa>\tfrac34\ln2$. There are
$\gg_h X/(\ln X)^2$ such anchors (the constant can also depend
on $\kappa$). In particular, one can attain error $\le2^h$ at
exactly $m=h+1$, with odd current pairing and height $O(X^2/2^h)$.

Indeed choose $\lambda<2/7$ with $(1-\lambda)\ln2<\kappa$.
For $F=2^{h+1}$ use the progression $p=3\bmod8$,
$Fp=j\bmod r_j$ for $1\le j\le h+1$ there, choosing fixed
distinct primes $r_j>F+h+1$ congruent to $1\bmod 2^{h+2}$.
Since $j<F$, the odd components avoid $p=1$, so Harper's
lemma above applies with $\gcd(a_0-1,k)=2$ and $(a_0-1)/2$
odd. Sift in the fixed interval for $p$ with $Fp$ in the target
range, taking an intermediate exponent between $\lambda$ and
$2/7$ to absorb the fixed scaling. This supplies the required
primes with $a_p$ free of factors through $X^\lambda$. All
later steps of the scaled proof use only these low labels,
the common progression, and the inequality
$(1-\lambda)\ln2<\kappa$. Its exceptional count is negligible
compared with the lower sieve count.

## 5. Gap one at any prescribed bit

The forward construction also gives the following variant of
(1), with $A$ odd, $B$ even as before. For every $0<\alpha<1/12$
and $\eta>0$, for any $1\le m\le c_{\alpha,\eta}\sqrt{\ln X}$
we have **$i=p\pm1$ and height $<2Q$** for at least $X^{1-\eta}$
primes at every sufficiently large scale. For fixed $m$ there
are $\gg_{m,\alpha} X/(\ln X)^2$ such primes.

In addition to making the odd part of $p+1$ rough, arrange one
of its large prime factors to be $1\bmod 2^{m+1}$. That forces
the forward label without introducing a small odd prime into
the product for $2b/a$.

Choose $2\alpha<\lambda<\mu<\nu$ and $s>2$ with
$\lambda>1/100$, $\lambda s+\nu<1/2$. Use the setup of
Section 3 with $\lambda s+\nu+4\epsilon<1/2$, but in (3)
take $1\le j\le m$ instead of $2\le j\le m+1$. This forces
$A_m(p-1)=0$ and $A_m(p)=2^{m-1}$. No odd prime of $R$
divides $p+1$. Let $\mathcal T$ consist of primes $t$ in
$(X^\mu,X^\nu]$ congruent to $1\bmod 2^{m+1}$. By the prime
number theorem in this class as used in Section 3,
$$
              Z=\sum_{t\in\mathcal T}\frac1{t-1}
                     \sim 2^{-m}\ln(\nu/\mu).
$$

Use the same $l,Y$ as in (5), now restricted to products of
primes at most $X^\lambda+1$, so $(l,t)=1$. Let $P_{l,t}$
be the mass in the modified progression with $lt\mid p+1$.
Then
$$
 \sum_{t\in\mathcal T}\sum_l
 \left|\varphi(R)P_{l,t}-\frac{P(1)}{(t-1)\varphi(l)}\right|
                            \ll Z L^{-3}.                      \tag{6}
$$
Indeed the coefficient magnitude in each character expansion
is $1/((t-1)\varphi(l))$. For $f\le X^{1/100}$, $t\nmid f$,
so the entire small-conductor argument of (5) carries over with
the extra factor $Z$. The class at $l$ is now $-1$ instead of
$1$, changing only constant phases. For larger conductors,
the total weight at each $f$ is still $\ll L/\varphi(f/(f,R))$
because each $lt$ occurs only once, $t$ being its largest prime
factor. Here $f\le RYX^\nu\le X^{1/2-2\epsilon}$, so the same
dyadic estimates save a power, more than enough to absorb
$1/Z=X^{o(1)}$. For fixed $m$ choose fixed $r_j$ instead, and
(6) follows directly from Bombieri–Vinogradov at the distinct
moduli $Rlt$ by partial summation.

Apply the lower linear sieve to the primes in the modified
class weighted also by $\sum_{t\in\mathcal T}\mathbf1_{t\mid p+1}$.
The main mass after normalization is $ZP(1)$, and the local
density is $1/(\ell-1)$ outside $R$. Thus we obtain
$\gg ZX/(\varphi(R)L^2)$ distinct primes, since each $p+1$
has only $O_\mu(1)$ possible factors $t$. The factor $t$ gives
$2^m\mid a_{p+1}$, and all odd factors of $p+1$ exceed
$X^\lambda$. Thus (2) holds with $b=a_{p+1}$. The forward
formulas of Section 1 give the result.
