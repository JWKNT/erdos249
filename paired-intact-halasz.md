# Four prime factors and large values of character sums

We improve the uniform range of [Smooth Slots](paired-intact-smooth-slots.md)
using a Halász–Montgomery inequality for products of two
dyadic characters. On the exceptional factorizations in the
rank argument we can mark four prime factors on one side.
This lets us control the frequency average needed for that side
by counting the large values of four character sums.

## 1. Statement

Use the [notation and hypotheses of Smooth Slots §1](paired-intact-smooth-slots.md#1-statement).
In particular $m=\lfloor\log_2 X\rfloor+1$, $N=\lfloor X^{.8}\rfloor$,
$z=z_*+d_0r\in[X,5X]$ on $N$ consecutive rows,
$g=(z_*,d_0)$, $H=d_0/g$, $x=z_*/g$, $W=z/g=x+Hr$
and $\tau=d_0N/X$. Write $G=\log_X g$,
$h=.1/\ln2$, $Q=2^j$ and $e(t)=\exp(2\pi\mathrm i t)$.
Here $d_0=X^{h+o(1)}$ and the proper-divisor sum at the
chosen physical input is
$$
    V(z)=CW-\chi(g)-\varphi(gW),\qquad C=gF_P(g).
$$

**Theorem.** Let $\mathcal R$ be the record of
Smooth Slots (1), consisting of $r\bmod D$ and the full
valuations at each prime $q\le Y$ of up to $h_q$ prescribed
integer affine forms. Thus
$$
          \ln(2D)+\ln(2Y)+
                \sum_{q\le Y}h_q\frac{\ln q}q=o(m).
$$
For every row subinterval $I$ and integer $l$ with
$1\le |l|=X^{o(1)}$ one has
$$
 \boxed{\displaystyle
   \sup_{|f|\le1}\left|\mathbb E_r \mathbf1_I(r)
            f(\mathcal R)e(lV(z)/Q)\right|=o(1)
       \qquad \left(.04\le j/m\le\frac14+o(1)\right).} \tag{1}
$$
The average has denominator $N$. Uniformity has the same
meaning as in Smooth Slots. The bound with $8/35+4G/7$
as the upper endpoint there is still available.

In particular the mixed Gram inequality for the original
odd pairing in Smooth Slots §1 holds in this larger range
by exactly the same prediction of the omitted contribution.
This gives a test for one address. The cancellation question
for the intact comparison remains open.

## 2. Four marked primes

Set $J=1/4$ and $J'=j/m$.
By Smooth Slots it suffices to treat $8/35\le J'\le J+o(1)$.
We first use its §1 removal of the event
$P^+(W)\ge X^{.2}/g$. We can also use its §4 removal of (3)
there with $G\le .017$.

Here are the adjustments for this last use. The lower
prime exponent in that argument is at least
$.2-.017-.16(h-.017)>.162$. Use $.162$ in place
of $.165$ as the lower exponent for both primes and
$.676$ instead of $.67$ as the upper exponent for $gA$.
We have $H=X^{h-G+o(1)}\ge X^{.127}$ and
$Z\ge H^{5/6+.005}$ as before. The inverse bound of
Smooth Slots §§2–3 therefore applies unchanged.
The bound on $H/(Z^2A)$ is still $X^{-.696}$.
Only the cases $Q\le X^{.49}$ of the final count there
are needed here, with unchanged bounds on all removed
prime sizes. Thus the same proof works. After this the **second**
largest prime factor has exponent at most $.183$. Indeed
for $G\le .017$ use $.2-G-.16(h-G)<.177$ and above
that range use $.2-G$.

Fix $0<\eta<10^{-8}$ and $0<\epsilon<\eta^2$, sufficiently
small. Use the preliminary selections of Smooth Slots §6.
Require that the part of $W$ supported through $X^\epsilon$
be at most $X^{.001}$ and impose the inequality
$$
      \sum_{\substack{m^4<p\le X^\epsilon\\p\mid W}}
         (1+\mathbf1_{p\equiv1\bmod4})
                        \ge D_*=\lfloor1.48\ln m\rfloor .
$$
Require primes
above $X^\epsilon$ to be simple and have distinct colors,
using $K_0$ colors as in [Slot Rank §4](paired-intact-slot-rank.md#4-separated-factorizations-in-the-remaining-range).
In place of the thin prime band in Smooth Slots exclude primes
with exponents $\log_X p$ within $1000\eta$ of any of
$.1+G$, $.15$ or $.2-G$. The total excluded mass is
$O(\eta+\epsilon+\epsilon^{-2}/K_0)+o(1)$ at fixed
parameters by the same bounds. All exclusions use the
original bounded multiplier.

Call primes above $X^{.1+G}$ large, and those of exponent
in $(\epsilon,.1+G]$ medium. Use fixed bins of exponent
width at most $\epsilon\eta/10$, cut also at all thresholds
above. Use bin order, breaking ties by color, and a lower
endpoint exponent for each prime. The difference between
the sum of these exponents and the true exponent of any
subproduct is less than $\eta$ for large $X$, since there
are at most $2/\epsilon$ primes under consideration.

Put $\alpha=.45-G+10\eta$, $\beta=.55-10\eta$.
If any subset of the large and medium primes has sum
of lower endpoints in $[\alpha,\beta]$, choose one
by a deterministic rule on the color and bin pattern.
Use the rank estimate of Smooth Slots §§5–6 with that
product. Both progression lengths are
$\gg_\xi X^{J+8\eta}$ at each fixed geometric grid
parameter $\xi>0$. All prime restrictions separate
at fixed pattern. The chosen product uses only primes
above $X^\epsilon$, leaving the valuation inequality
on the other side. Thus the proof there including the
record estimate and the grid boundary error applies
unchanged.

Suppose no such subset exists. Let $n$ be the number of
large primes, so $n\le9$. For a fixed $k\le n$ consider
all subsets of exactly $k$ large primes and any medium
primes. Their sums either all lie below $\alpha$ or all
above $\beta$. Indeed these subsets are connected by
exchanges of two large primes and by additions or deletions
of one medium prime. Each move changes the sum by less than
$\beta-\alpha$, by the discarded bands. For the maximum
sum with this $k$ we have the lower bound
$(k/n)(1-G-.001-\eta)$ when $n>0$, by taking the
largest $k$ and all medium primes. With $k=n$ the lower
bound $1-G-.001-\eta$ works even when $n=0$.

For $n\le4$ choose $k=\min(2,n)$, for $n=5,6$ choose
$k=3$ and for $n=8$ choose $k=4$. The lower bound for
the maximum always exceeds $\alpha$. But the minimum
does not exceed $\beta$. For $k\le2$ this is clear.
For $k=3$ the three smallest in actual size avoid the largest,
so the sum is at most $3(.183)=.549$. For $n=8$
the four smallest have sum at most $.5+o(1)$.
This contradiction leaves $n=7,9$.

In these two cases let $k=(n-1)/2$. The minimum with $k$
is at most $(k/n)(1-G+o(1))<\beta$ using the smallest
$k$. The maximum with $k+1$ exceeds $\alpha$ by the lower
bound above. Thus all $k$ have sums below $\alpha$ and
all $k+1$ have sums above $\beta$. Set
$$
       W=A U,\qquad U=p_1 p_2 p_3 p_4 b_0,
$$
where $A$ consists of the largest $k$ and all medium
primes, and $p_1,\ldots,p_4$ are the four smallest large
primes in increasing bin order. The remaining factor
$b_0$ contains the small part and, when $n=9$, one more
large prime. Use dyadic ranges
$A\asymp A_0,\ p_i\asymp P_i,\ b_0\asymp B_*$ with
the indicated lower endpoints and put
$$
 U_0=B_*\prod_i P_i,\quad B_i=U_0/P_i,\quad
        a=\log_X A_0,\quad \pi_i=\log_X P_i .
$$
The partition just proved gives
$$
 \begin{gathered}
       .41<a\le .45-G+12\eta,\qquad
         \log_X B_i\le .45-G+12\eta,\\
      \pi_i\ge .1+G+900\eta .
 \end{gathered}                                                   \tag{2}
$$
Indeed $Ap_i$ has $k+1$ large primes and
$a\ge(k/n)(1-G-.001-\eta)-o(1)$, while
$n(.1+G)\le1-G+o(1)$ gives $G<.038$. For $n=7$
we also have
$$
       \pi_i\le .15-900\eta,\qquad
                       \sum_i\pi_i\le4/7+2\eta .                \tag{3}
$$
The first bound uses the excluded band at $.15$ since
the largest three have sum below $\alpha$, and the
second uses the four smallest primes. For $n=9$ we have
$\pi_1\le1/9+\eta$ and $\pi_i\ge\pi_1-\eta$.

## 3. Dyadic correlations

We give the estimates needed for pairs of dyadic characters.
Write $\nu=v_2$. Take $P=P_i$, $1\le b=o(m)$ integral,
and odd integers $u$ for which $p=1+2^b u\in[P,2P)$.
Let
$$
     T(u)=\chi_1(p)\chi_2(u),\qquad
            K=\max(I_1-b,I_2)
$$
where the characters have conductors $2^{I_1},2^{I_2}$.
The trivial character has exponent zero.
We need only $K\gg m$ with $K\le j$.

We treat $T(u)$ and its difference $T(u+d)/T(u)$ for
$d$ with $\nu(d)\gg m$. Write $k=K$ in the first case
and $k=\max(I_1-2b,I_2)-\nu(d)$ in the second. Assume
$k\gg m$. On any interval of odd inputs of length at most
$L$ the magnitude of the sum of the chosen function divided by $L$
is at most
$$
        X^{o(1)}(2^{k/2}/L+2^{-k/3}).                           \tag{4}
$$

To check (4), write $T_*(u)$ for the function used.
The character ratio at $u+t$ versus $u$, for $4\mid t$,
has the form
$$
 \frac{T_*(u+t)}{T_*(u)}
     =e_{2^k}\left(\sum_{i\ge1} c_i(u)t^i\right),\qquad
       c_1=B,\qquad 2c_2=B',\qquad \nu(c_i)\ge-\nu(i),
$$
where $e_{2^k}(z)=e(z/2^k)$ on dyadic integers reduced
modulo $2^k$. In the two respective cases
$$
 B(u)=
 \begin{cases}
 A_1/p+A_2/u,\\
 A_1/(p(p+2^b d))+A_2/(u(u+d)).
 \end{cases}
$$
The coefficients $A_1,A_2$ are dyadic integers, at least
one odd. Indeed on $1+4\mathbb Z_2$ a character of conductor
$2^I$ is $e_{2^I}(c\log z)$ with odd $c$, by the dyadic
logarithm series. It converts products to sums and
$\nu(\log z)=\nu(z-1)$ there, giving an isomorphism onto
the multiples of four modulo each power of two.
Primitivity gives odd $c$ when $I>2$ and any odd $c$ works otherwise.
Differentiate the logarithm series of the argument ratios
in $t$ with the character coefficients scaled to denominator
$2^k$. The result is $B(u+t)$, since the logarithmic
derivative of $(u+d)/u$ is $-d/(u(u+d))$. Thus the
coefficient valuations are $k+b-I_1,k-I_2$ in the first
case and $k+2b+\nu(d)-I_1,k+\nu(d)-I_2$ in the second.
All Taylor coefficients of $B$ at odd inputs are dyadic
integers. This proves the stated expansion.

On odd residues at any depth at least $v$ we have
$$
        \Pr(\nu(B'(u))\ge v)\ll 2^{b-v}.                       \tag{5}
$$
In fact the two rational functions
$F(z)=1/z$ and $F(z)=1/(z(z+d'))$ with $\nu(d')\gg m$
have derivative valuations zero and one respectively at
odd inputs, and both have second derivative valuation one.
The bound follows at once unless $A_1$ is odd and
$\nu(A_2)=b$. In this tie $B'/2^b$ has integral dyadic
Taylor coefficients and derivative of valuation one.
On each odd class modulo four the difference of its values
has valuation exactly one more than the difference of the
inputs by Taylor expansion. This proves (5).

Assume $L\ge2^{k/2}$ since otherwise (4) holds trivially.
Inputs with $\nu(B')\ge\lceil k/3\rceil$ already contribute
$O(2^{b-k/3})$ by (5). For each lower level $v=\nu(B')$
take
$$
        w=\lceil(k-v)/2\rceil+1,\qquad w'=k-w.
$$
On each progression modulo $2^w$ the level is fixed and
all terms after the linear term vanish modulo $2^k$,
since $2w+v-1\ge k$ and $iw-\nu(i)\ge k$ for $i\ge3$.
Hence $T_*(u+2^w t)=T_*(u)e(t B(u)/2^{w'})$.
For $u$ uniform modulo $2^w$ at that level, condition on
$u\bmod 2^{v+1}$. The slope $B(u)/2^{w'}$ modulo one
is uniform on a translated grid of size
$2^{(w'-2v-1)_+}$. Indeed within a class, Taylor expansion
gives $\nu(B(u)-B(u'))=v+\nu(u-u')$ at distinct inputs,
and $w\ge w'-v$.

The contribution of this level after division by $L$ is
bounded using geometric summation by a constant times
$2^{b-v}$ times the conditional mean of
$$
             \min(1,(2^w/L)/\|B(u)/2^{w'}\|),
$$
where $\|\cdot\|$ denotes distance to the nearest integer
and the minimum at zero is one. By harmonic summation on
the grid the resulting bound is
$$
       \ll 2^{b-v}(m 2^w/L+2^{2v+1-w'})
       \ll 2^b(m2^{k/2}/L+2^{-(k-v)/2}).
$$
Summing over $v<k/3$ proves (4).

## 4. Large values on four integer intervals

For a specified mark $i$ retain $P=P_i$, $T(u)$ and the
domain of odd $u$ from §3. Set
$$
   \sigma_i^*=(\pi_i-.1)/2+20\eta\quad(n=7),\qquad
   \sigma_i^*=(\pi_1-.1)/2+20\eta\quad(n=9).
$$
Take $\xi=(\chi_1,\chi_2)$ over pairs of characters of
two fixed dyadic moduli dividing $Q$ and write $T_\xi=T$.
Let $|c(u)|\le1$ be arbitrary and
$$
       Z_\xi=\langle c,T_\xi\rangle,\qquad
       \langle c,f\rangle=P^{-1}\sum_u c(u)\overline{f(u)} .
$$
For $0\le\sigma\le\sigma_i^*$ set
$$
  \delta=
   \begin{cases}
      (J-2\pi_i+4\sigma+10\eta)_+,& n=7,\\
      0,&n=9.
   \end{cases}
$$
We claim
$$
     \#\{\xi: |Z_\xi|\ge X^{-\sigma}\}
                            \ll X^{2\delta+4\sigma+o(1)} .       \tag{6}
$$
Here and below powers at fixed dyadic levels are uniform
in the allowed levels.

### Correlations within a coset

Split into cosets of the subgroup of pairs factoring through
$2^{\lfloor(J-\delta)m\rfloor}$ in each coordinate, using
the entire group in a coordinate if its modulus is smaller.
There are at most $X^{2\delta+o(1)}$ cosets.
Within a coset further partition into blocks according to
whether both quotient characters factor through
$2^{\lfloor\pi_i\log_2 X\rfloor}$.

For pairs in different blocks of the same coset we have
$$
            |\langle T_\xi,T_{\xi'}\rangle|
                            =o(X^{-2\sigma}).                  \tag{7}
$$
The quotient characters give $K/m\ge\pi_i-o(1)$ and
$K/m\le J-\delta+o(1)$ in (4).
For $n=7$, (4) with $L=P$ suffices since
$$
       \min(\pi_i/3,\pi_i-(J-\delta)/2)\ge 2\sigma+5\eta
$$
by (3). For $n=9$ put $\rho=\pi_1-2\eta$ and
$\lambda=\rho/2-.043$. Then $.1<\rho<1/9$,
$\pi_i\ge\rho$ and $\lambda>2\sigma_i^*+.001$.
When $K\le.18m$, (4) with $L=P$ saves at least
$\min(\rho/3,\rho-.09)>\lambda$ in exponent.

For $n=9$ and $K>.18m$ apply van der Corput once to the
quotient character sum, with shifts
$d=2^s v$, $s=K-\lceil.172m\rceil$ and
$1\le v\le R=\lfloor X^{2\lambda}\rfloor$.
The largest shift is $o(P/2^b)$ since
$J-.172+2\lambda=\rho-.008$. Averaging these translates
after extending the sequence by zero outside its interval,
then using Cauchy and expanding the square, bounds the
square of the absolute sum divided by $P^2$ by
$O(1/R)$ plus a constant times the mean over $v$ of
the absolute differenced sums divided by $P$.
Use (4) on the intersected intervals with $L=P$,
$k=.172m-\nu(v)+o(m)>.14m$. The first term saves
at least $\rho-.086=2\lambda$ in exponent, up to $o(1)$.
The second saves more. This proves (7).

### Mixed fourth moment on a block

On any one block $\mathcal C$, for $\|f\|_2=1$ in the
displayed inner product,
$$
      \sum_{\xi\in\mathcal C}|Z_\xi|^2
              |\langle f,T_\xi\rangle|^2\ll X^{o(1)}.         \tag{8}
$$
Write $q=2^{\lfloor\pi_i\log_2 X\rfloor}$.
Absorb a fixed pair in $c,f$, then extend to all character
pairs modulo $q$. By orthogonality the sum is at most
$q^2/P^4$ times the sum of $|f(v) f(v')|$ over
$u,v,u',v'$ in the summation domain satisfying
$$
          uv\equiv u'v',\qquad
    (1+2^bu)(1+2^bv)\equiv(1+2^bu')(1+2^bv')\pmod q.
$$
By symmetry the weight can be replaced by $|f(v)|^2$
as an upper bound. For fixed $v$ these congruences imply
$(u'-u)(u'-v)\equiv0\bmod 2^{-b}q$ by equality of
the sums modulo $2^{-b}q$ and the products modulo $q$.
There are $O(2^b q\ln q)$ possible residue pairs
$u,u'\bmod q$, by splitting the power of two between
the two factors. The product fixes $v'$ modulo $q$
since all inputs are odd.
Each residue occurs $O(P/q)$ times, so $\sum_v|f(v)|^2=P$ gives (8).

### The large-values inequality

Within one coset let $\mathcal T$ be the set where
$|Z_\xi|\ge X^{-\sigma}$ and put
$$
 W_\mathcal C=\sum_{\xi\in\mathcal T\cap\mathcal C}
               |Z_\xi|^2 Z_\xi T_\xi,\qquad
                     S=\sum_{\xi\in\mathcal T}|Z_\xi|^4.
$$
By Cauchy and (8), for every unit vector $f$,
$$
  |\langle f,W_\mathcal C\rangle|^2
        \ll X^{o(1)}
            \sum_{\xi\in\mathcal T\cap\mathcal C}|Z_\xi|^4 .
$$
This bounds the squared norm of each $W_\mathcal C$.
Against $c$ their sum has inner product $S$. Applying
Cauchy, expanding the norm and using (7) off the blocks
therefore gives
$$
 S^2\ll X^{o(1)}S+
      o(X^{-2\sigma})\left(\sum_{\xi\in\mathcal T}|Z_\xi|^3\right)^2
       \le X^{o(1)}S+o(S^2).
$$
Here $\|c\|_2\ll1$ and $|Z_\xi|^3\le X^\sigma|Z_\xi|^4$
on $\mathcal T$. Hence $S\ll X^{o(1)}$. Summing the
cardinality estimate over the cosets proves (6).

## 5. Collision count for the marked factor

Write $H_o$ for the odd part of $H$. Restrict $U$ and
$\varphi(gU)$ to prescribed valuation caps
$\nu(U),\nu(\varphi(gU))=o(m)$, at total cost $o(1)$
on the original bounded test. Indeed $\nu(\varphi(g))=o(m)$
by Slot Rank §2, and $\nu(W)\le(\ln m)^3$ except on a
vanishing fraction by a progression count. Except on a
further vanishing fraction, $W$ has at most $(\ln m)^2$
distinct prime factors, each satisfying
$\nu(p-1)\le(\ln m)^3$. Use the first divisibility
moment through $X^{.2}$ and, for the last exclusion,
sum reciprocals and rounding over integers greater than
one in the class $1\bmod 2^{\lfloor(\ln m)^3\rfloor}$
through this cutoff. These bounds allow caps on $U$ alone.

Let $E_U$ count pairs of permitted $U,U'$ within
the dyadic choices and color pattern satisfying
$$
  |\ln(U/U')|\ll\tau,\qquad U\equiv U'\bmod H_o Q,\qquad
                 \varphi(gU)\equiv\varphi(gU')\bmod Q .
$$
We claim
$$
 E_U\ll U_0^2 X^{o(1)}\left(
     \frac{X^{.026}}{Q^2}
       +\sum_{i=1}^4 X^{-2\sigma_i^*}
                   \left(\frac1{B_i}+\frac{\tau}{H Q}\right)
                          \right).                             \tag{9}
$$
For $n=9$ the sum on the right may be restricted to
$i=1$.

Split into pairs in the same valuation classes
$c_1=\nu(U)$, $c_2=\nu(\varphi(gU))$, $b_i=\nu(p_i-1)$.
This suffices at polynomial cost in $m$ by subdividing
the log ranges into intervals of width $\tau$ and applying
Cauchy to the counts for each pair of residues over the
valuation choices. Neighboring intervals cost a bounded
factor by $2uv\le u^2+v^2$.
The mark valuations have $b_i=o(m)$ by simplicity.

Enlarge the count to all four independent integer variables
$p_i\in[P_i,2P_i)$ with $\nu(p_i-1)=b_i$, and integer
$b_0\asymp B_*$. Require all variables coprime to $H_o$,
$\nu(b_0)=c_1$ and $\nu(\varphi(gb_0))=c_2-\sum b_i$.
Keep the formal totient product
$$
                 \varphi(g b_0)\prod_i(p_i-1)
$$
which agrees on the original selection by the simplicity
of the marks and their coprimality with $g$.

Use uniform character averages with $\chi_o$ modulo
$H_o$, $\chi_1$ modulo $2^{j-c_1}$ and $\chi_2$ modulo
$2^{j-c_2}$. For $i\ge1$ write
$$
 Z_i=P_i^{-1}\sum_{p_i}\chi_o(p_i)e(t\ln p_i)
       \chi_1(p_i)\chi_2((p_i-1)/2^{b_i}).
$$
For $Z_0$ use the corresponding sum over $b_0$ divided
by $B_*$, with $\chi_o$ on $b_0$, the real twist
$e(t\ln b_0)$ and dyadic characters on the odd parts of
$b_0$ and $\varphi(g b_0)$ respectively.

A sufficiently large constant multiple of
$(\sin(\pi_0 c y/\tau)/(\pi_0 c y/\tau))^2$ at
$y=\ln(U/U')$ with $\pi_0=3.14159\ldots$ and small
fixed $c>0$ majorizes the log condition. Its Fourier
transform is supported on $|t|\le1/\tau$ and bounded
by $O(\tau)$. Thus character orthogonality bounds the
count by
$$
 X^{o(1)}\tau U_0^2
      \mathbb E_{\chi_o,\chi_1,\chi_2}
          \int_{|t|\le1/\tau}|Z_0Z_1Z_2Z_3Z_4|^2\,dt .         \tag{10}
$$
The two dyadic character groups together have size
$Q^2 X^{o(1)}$.

When $|Z_i|<X^{-\sigma_i^*}$, bound it by that cutoff,
then enlarge to all characters and twists in (10).
At fixed $\chi_2$ the remaining product satisfies
$$
 \tau\mathbb E_{\chi_o,\chi_1}\int_{|t|\le1/\tau}
                \left|\prod_{r\ne i}Z_r\right|^2dt
       \ll X^{o(1)}(B_i^{-1}+\tau/(H Q)).
$$
Indeed each product $b_0\prod_{1\le r\le4,\ r\ne i} p_r$
of size $\asymp B_i$ has at most $X^{o(1)}$
representations by the divisor bound. For distinct products
the difference must be divisible by $H_o Q$, and the twist
integral costs at most a constant times the reciprocal
log difference. Harmonic summation gives the stated result.
This proves the corresponding terms in (9).

It remains to estimate the integrand for the larger values,
at fixed $\chi_o,t$. Use $|Z_0|\ll1$ throughout. When
$n=9$ use the preceding small-value estimate only for $i=1$.
On the remaining set $M=\max_{1\le i\le4}|Z_i|$ is at
least $X^{-\sigma_1^*}$. Use (6) with $\delta=0$ on each
dyadic range for $M$, for any one of the four possible
maximizers. This bounds the sum of $M^8$ over this set
by $X^{o(1)}$, since on $M\asymp X^{-\sigma}$ the count
is $O(X^{4\sigma+o(1)})$. The endpoint ranges can use
the count at $0$ or $\sigma_1^*$.

For $n=7$ take all four $|Z_i|\ge X^{-\sigma_i^*}$
and subdivide them dyadically, writing
$|Z_i|\asymp X^{-\sigma_i}$ with
$0\le\sigma_i\le\sigma_i^*$. Choose the lower bound
$X^{-\sigma_i}$ within each range for use in (6),
capping it at one for a possible range above one.
Put $S=\sum_i\sigma_i$. Apply (6) for any $i$.
The sum of $|Z_0Z_1Z_2Z_3Z_4|^2$ over dyadic character
pairs in this range is bounded by
$$
       X^{2\min_i(\delta_i+2\sigma_i-S)+o(1)},\qquad
       \delta_i=(J-2\pi_i+4\sigma_i+10\eta)_+ .
$$
The minimum is no greater than the average
$\frac14\sum_i(\delta_i-2\sigma_i)$. Each summand
$\delta_i-2\sigma_i$ is at most $.15-\pi_i+50\eta$
by the definition of $\sigma_i^*$ and (3).
The four smallest primes have total exponent at least
$\beta-o(1)$ since $k=3$. Thus
$$
          \frac14\sum_i(\delta_i-2\sigma_i)
                   \le .15-\beta/4+50\eta+o(1)<.013 .
$$
Summing the polynomially many choices of ranges, dividing
by the group sizes and using (10) proves (9).

## 6. The two-coordinate Fourier estimate

On the branch with four marks, after all initial exclusions
on the bounded test, expand the record multiplier by
[Interior Pair §9](paired-intact-interior-pair.md#9-the-record-expansion).
Pay the mean error $o(1)$ once. The remaining expansion
has total absolute coefficient cost $X^{o(1)}$ and
denominators $X^{o(1)}$ by the budget in §1.

Split $A,U$ into cells of unit residue modulo $H$ and
log width $\tau$. Each cell meets only a bounded number
of partner cells by the row interval and product congruence
$A U\equiv x\bmod H$. The bin and color pattern separates
all prime tests, with the small part on $U$. The exact
interval on $A U$ separates at polynomial cost in $m$.
Indeed for fixed $U$ the allowed $A$ form an interval
with Fourier coefficients bounded by $O(1/(1+|t|))$
at signed frequency $t$ on a cyclic group of order
$\lceil10X\rceil$. A record frequency of denominator $d$
on $r=(A U-x)/H$ separates by specifying $A,U\bmod Hd$
within the original classes modulo $H$, at further
cost $X^{o(1)}$.

The phase up to a constant is the kernel
$$
          e((l C U A-l\varphi(gU)\varphi(A))/Q),
$$
since the colors ensure $(gU,A)=1$ for every permitted
combination. Push the separated unit-bounded weights
to the labels $(U,\varphi(gU))$ and $(A,\varphi(A))$
modulo $Q$. On these two-coordinate tables the kernel
has operator norm at most $Q X^{o(1)}$ for counting
measure. This follows by Fourier orthogonality in each
coordinate and $\nu(lC)=o(m)$ by Slot Rank §2.

For $U$ the sum over all cells of squared Euclidean
norms of the tables is at most $E_U$. For $A$ it is at
most $O(A_0(1+\tau A_0/(H Q)))$ by ignoring the totient
coordinate and using $(H,Q)\le8$. By Cauchy over the
compatible cell pairs and $N\asymp\tau U_0 A_0/H$,
the square of the normalized contribution is therefore
at most
$$
 X^{o(1)}\left(1+\frac{H Q}{\tau A_0}\right)
   \left(\frac{X^{.026} H}{\tau Q}
       +\sum_i X^{-2\sigma_i^*}
                         \left(1+\frac{H Q}{\tau B_i}\right)\right)
$$
by (9). Take just $i=1$ in the sum for $n=9$.

Since $H/\tau\asymp X^{.2-G}$, the first term has
exponent bounded by
$$
      \max(.226-G-J',\ .426-2G-a)+o(1)<-.001
$$
using $J'\ge 8/35$ and
$a\ge (3/7)(1-G-.001-\eta)-o(1)$.
In each other term, (2) gives
$$
 \begin{aligned}
    \log_X\left((1+H Q/(\tau A_0))(1+H Q/(\tau B_i))\right)
      &\le .9-2G+24\eta-\log_X(A_0 B_i)+o(1)\\
      &=\pi_i-.1-G+24\eta+o(1)\\
      &<2\sigma_i^*-15\eta .
 \end{aligned}
$$
This gives a fixed power saving for each box, absorbing
all dyadic subdivisions and the record expansion costs.
Together with the rank branch, let the color count tend
to infinity after the scale limit and then let
$\epsilon,\eta,\xi$ tend to zero as in Smooth Slots.
This proves (1).
