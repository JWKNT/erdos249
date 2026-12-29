# Uniform cancellation through $8/35$ of the slot depth

We prove an $o(1)$ bound for the character of **one complete
physical input** at every start. The bound includes inputs all
of whose prime factors are small. Two-dimensional differencing
of Kloosterman sums allows smaller prime factors in
[Two primes](paired-intact-two-prime-slots.md). The remaining
factorizations admit a partition whose two lengths are sufficient
for [Slot Rank](paired-intact-slot-rank.md).

## 1. Statement

Use the [disjoint trial](paired-disjoint.md#1-the-statistic).
Write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad N=\lfloor X^{.8}\rfloor,
 \qquad P=m/10,\qquad \Pi=\prod_{p\le P}p,\\
 d_0=4p_*\Pi=X^{h+o(1)},\qquad h=.1/\ln2,\qquad
 \tau=d_0N/X,\qquad Q=2^j,
 \qquad e(x)=\exp(2\pi\mathrm i x).
 \end{gathered}
$$
The step prime $p_*$ lies in $[m^3,2m^3]$.
Take any $z=z_*+d_0 r$ on $N$ consecutive rows with $X\le z\le5X$.
Put
$$
 \begin{gathered}
 g=(z_*,d_0),\qquad H=d_0/g,\qquad
 x=z_*/g,\qquad W=z/g=x+Hr,\qquad (x,H)=1,\qquad
 G=\log_X g,\\
 F_P(z)=\prod_{p\le P,\ p\mid z}(1-1/p),\qquad
 \chi(z)=\mathbf1_{(z,\Pi)=1},\qquad C=gF_P(g).
 \end{gathered}
$$
Here $h$ and $G$ denote exponents. The proper-divisor sum on
this input, with the original odd pairing, is
$$
 V(z)=\sum_{\substack{d\mid z,\ 1<d<z\\(z/d,\Pi)=1}}\varphi(d)
        =CW-\chi(g)-\varphi(gW).
$$

Use [Interior Pair §1](paired-intact-interior-pair.md#1-statements)
with logarithmic cost $o(m)$. The record $\mathcal R$ gives
$r\bmod D$ and the full valuations at each prime $p\le Y$ of
up to $h_p$ integer affine forms of $r$. The forms are fixed
before seeing the row, and may depend on the prime. Require
$$
          \ln(2D)+\ln(2Y)+
                \sum_{p\le Y} h_p\frac{\ln p}{p}=o(m).         \tag{1}
$$

**Theorem.** For every subinterval $I$ of the rows and every
integer $l$ with $1\le |l|=X^{o(1)}$, uniformly for
$$
              .04\le \frac jm\le
                        \frac8{35}+\frac47 G+o(1),
$$
one has
$$
 \boxed{\displaystyle
 \sup_{|f|\le1}\left|\mathbb E_r \mathbf1_I(r) f(\mathcal R)
                            e(l V(z)/Q)\right|=o(1).}           \tag{2}
$$
The average has denominator $N$. The multiplier is any function
of the record of modulus at most one. The little-oh budgets
can be prescribed by arbitrary functions tending to zero
after division by the indicated scales. In particular
$j/m\le8/35$ works without a gcd condition.

The mixed Gram inequality of
[Slot Rank §1](paired-intact-slot-rank.md#1-a-slot-and-the-complementary-list)
therefore extends to these slots. Indeed choose
$\ln m=o(J)$ and $J=o(\sqrt m)$. The record there with at
most $100J$ forms through $2^J$ satisfies (1).
It predicts the true omission to $o(2^{-J/4})$ by Slot Rank §7.
Thus at $1\le|l|\le 2^{J/4}$ and either reference,
$$
            |\mathbb E e(lZ)|^2+
            |\mathbb E e(l(Z'-\sigma V(z)/Q))|^2\le1+o(1),
$$
where $Z,Z'$ independently denote the actual finite comparison
or its infinite version and $\sigma$ is the sign of this
address. The two unit vectors have inner product $o(1)$ by
(2) and the omission prediction. This leaves the intact
comparison open.

We use [Twisted slots §1](paired-intact-twisted-slots.md)
on $P^+(W)\ge X^{.2}/g$, with $P^+$ denoting the largest
prime factor. A possible equality at the boundary costs
$o(1)$ by one divisibility count. For $G\le .014$ we next
handle the event that the two largest primes are both in
$$
              [X^{.2-G-.16(h-G)},X^{.2}/g).                   \tag{3}
$$
Sections 2–4 handle (3), including every real linear twist
through $j=.94m$. Sections 5–6 prove (2) on the rest.

## 2. Smaller boxes on a modular hyperbola

Use [Two primes §§1–2](paired-intact-two-prime-slots.md) including
the notation $F,Z,p_0,q_0,\alpha,\gamma,\zeta$ and the normalized
sum $S$ there. In §§2–3 here $m,n$ are dual integer indices,
and $D$ will be a temporary shift modulus.

**Lemma.** For fixed $\eta>0$ one may use any
$$
                        H^{5/6+\eta}\le Z\le H .
$$
The normalized count in such a square is $O(1)$.
If $|S|\ge H^{-o(1)}$, there are integers $a,k,d$ with
$1\le k,d\le H^{o(1)}$ such that for
$\beta=\alpha-a/(H k)$,
$$
 |\beta|\le H^{o(1)}/Z^2,\qquad
 \|d(\gamma+\beta q_0)\|+\|d(\zeta+\beta p_0)\|
                        \le H^{o(1)}/Z .                       \tag{4}
$$
All the other assumptions of Two primes §1 are unchanged.

Take $\rho=\log_H(H/Z)\le1/6-\eta$.
Use the Dirichlet approximation $a/k$ to $H\alpha$ as there,
so $B=1+|\beta|Z^2$ satisfies
$$
         k B\ll Z/\sqrt H,\qquad M=H^\rho k B\ll \sqrt H.
$$
The dual rectangle has sides at most $M H^{o(1)}$ after
truncation. Write $H=H_0H_1$ as in Two primes (3).
The Fourier coefficients have the form
$$
 C(m,n)=\frac{e(\theta_*mn)}{k\sqrt{H_0}}\,
                 f_*(m,n)K_{H_0}(m,n),
$$
with $|f_*|\le1$ periodic modulo $H_1$ in each argument.
The $K$ are the products of normalized Kloosterman sums
defined there. On the odd part of $H_1$ the support of $f_*$
requires $mn\equiv a^2 w$, where $w$ is the prescribed unit
on the hyperbola. In particular there are $O(H_1)$ supported
residue pairs modulo $H_1$.

For each $e\mid H_0$ the number of supported pairs on the dual
rectangle divisible in both coordinates by $e$ is at most
$$
           H^{o(1)}(1+M/e)(1+M/(H_1 e)).
$$
Indeed after fixing $m$ divisible by $e$ there are at most
eight possible classes of $n\bmod H_1$, and $(e,H_1)=1$.
Summing with weights $\sqrt e$ and using $H_1\le8k\le8M$
gives the bound $H^{o(1)}(M^2/H_1+\sqrt{H_0})$ on the sum
of $(m,n,H_0)^{1/2}$. The integral $I(s,t)$ in Two primes §1
is $O(1/B)$. By the Weil bound of Two primes (4), we obtain
$$
        |S|\ll H^{o(1)}
                \left(\frac{H^\rho M}{\sqrt{HH_1}}
                                +\frac1{k B}\right).           \tag{5}
$$
The first term saves a power unless
$H_1\le H^{1/3}$ and $M\ge H^{1/3}$. Section 3 below
rules out large sums in this last range.

Consequently a large sum requires $kB=H^{o(1)}$ and then
$M\le H^{1/6+o(1)}$. There must be a dual pair with
$(m,n,H_0)\ge H^{1-o(1)}$. Otherwise for some fixed
$c>0$ one can restrict the divisor sum above to
$e\le H^{1-c}$, replacing $\sqrt{H_0}$ by $H^{(1-c)/2}$
against $kB\sqrt{H_0}=H^{1/2+o(1)}$. Taking
$d=Hk/(m,n,H_0)$ now gives (4) by the dual rectangle
centers in Two primes §1.

For the count use a fixed smooth nonnegative majorant
with $a=0,k=B=1$ and zero input frequencies. In
$|m|,|n|\le H^{.17}$ all pairs except $(0,0)$ have
$(m,n,H_0)\le H^{.17}$. Their contribution is
$O(H^{.34+.085-.5+o(1)})=o(1)$. The origin contributes
$O(1)$ and the tails are negligible by smoothness.

## 3. Two-dimensional shifts

Suppose $H_1\le H^{1/3}$ and $M\ge H^{1/3}$.
Choose $h_1\mid H_0$ by greedy enlargement with the
available small prime factors so
$$
      D=H_1h_1=H^{1/3+o(1)},\qquad h_2=H/D=H^{2/3+o(1)}.
$$

On the retained dual rectangle, the integral $I(s,t)$ of Two
primes §1 is a bilinear and linear phase times a function with
two-dimensional partial summation cost $O(H^{o(1)}/B)$.
Indeed for $B>2$ take out $e(-st/b)$ as in the displayed
transform there. Each derivative of order $i$ in $s$ and $j$
in $t$, $i,j\in\{0,1\}$, of the remaining function is
$O(B^{-1-i-j})$ by the rapid decay of $\widehat F$. The
rectangle in $s,t$ has both sides $O(BH^{o(1)})$. For $B\le2$
use the integral directly. Thus it suffices to bound rectangle
sums
$$
 \mathcal T=
    \sum_{m,n} f_*(m,n)K_{h_1}(m,n)K_{h_2}(m,n)
                         e(\theta mn+\xi m+\zeta n)
$$
uniformly in all three real parameters. Both side lengths are
$\le MH^{o(1)}$.

### A two-dimensional incomplete correlation

Write $b_*=h_2$. For any rectangle of the same maximum size
and any real $\alpha,\beta$, we have
$$
 \left|\sum_{m,n}K_{b_*}(m+Dj,n+Dj')\overline{K_{b_*}(m,n)}
                                       e(\alpha m+\beta n)\right|
       \le b_* H^{o(1)}(j,j',b_*)^{1/2}.                        \tag{6}
$$
To prove this, first take a complete rectangle modulo $b_*$
with rational linear twists $r/b_*,s/b_*$. At a local odd prime
$p\mid b_*$, open the two normalized Kloosterman sums and sum
$m,n$ first. Orthogonality gives a factor $p$ and requires the
two unit variables $u,v$ to satisfy
$$
              u-v=r',\qquad u^{-1}-v^{-1}=s',
$$
where $r',s'$ are fixed unit multiples of $r,s$ modulo $p$.
If $(r',s')\ne(0,0)$ there are at most two pairs, by substitution.
Otherwise $u=v$ and one has the Kloosterman sum on the shifted
coefficients, bounded by $2\sqrt p$ unless $p\mid j,j'$, when
the trivial bound $p$ suffices. Thus the complete bound is
$$
      b_* H^{o(1)}(r,s,b_*)^{1/2}(j,j',b_*)^{1/2}.
$$

For the incomplete rectangle use Fourier completion separately
in each variable. The terms where $e\mid r$, for $e\mid b_*$,
cost in absolute coefficient sum
$$
 H^{o(1)}\big(1/e+M/b_*\big)
$$
by the geometric sum bound and spacing $e/b_*$ of the frequencies.
The same holds in $s$, also for arbitrary shifts of the frequency
centers. The extra gcd weight therefore costs at most
$$
 H^{o(1)}\sum_{e\mid b_*} e^{1/2}
                  \left(\frac1e+\frac{M}{b_*}\right)^2
           \le H^{o(1)}\left(1+\frac{M^2}{b_*^{3/2}}\right)
           \le H^{o(1)}.
$$
Here $M\ll H^{1/2}$ and $b_*=H^{2/3+o(1)}$ are used together.
This gives (6).

### Gain at the critical Dirichlet scale

Group by both residues modulo $D$. By Parseval on the two
coordinates $\sum_{m,n\bmod h_1}|K_{h_1}(m,n)|^2\le h_1^2$.
Since $f_*$ is supported on $O(H_1)$ residue pairs modulo $H_1$,
CRT gives
$\sum_{m,n\bmod D}|f_*(m,n)K_{h_1}(m,n)|^2\ll D^2/H_1$.
Cauchy on these residue pairs and expansion of the resulting
squares show that
$$
 |\mathcal T|^2
   \ll \frac{D^2}{H_1}\sum_{|j|,|j'|\ll MH^{o(1)}/D}
      \left|\sum_{(m,n)\in I_{j,j'}}
        K_{h_2}(m+Dj,n+Dj')\overline{K_{h_2}(m,n)}
                   e(\alpha_{j,j'}m+\beta_{j,j'}n)\right|.
$$
The intersections $I_{j,j'}$ are rectangles and the bilinear
phase gives just a linear twist under these shifts. The diagonal
costs $D^2 M^2 H^{o(1)}/H_1$ since
$|K_{h_2}(m,n)|\le H^{o(1)}(m,n,h_2)^{1/2}$
and
$$
 \sum_{e\mid h_2} e(1+MH^{o(1)}/e)^2
         \le H^{o(1)}(h_2+M+M^2)\le M^2 H^{o(1)}.
$$
Use (6) off the diagonal. The sum of $(j,j',h_2)^{1/2}$
on a box of radius $R\ge1$ excluding $(0,0)$ is
$\ll R^2H^{o(1)}$, by divisor summation over $e\le R$,
including the axes. Thus
$$
           H_1|\mathcal T|^2\ll M^2 H^{o(1)}(D^2+h_2)
                           \ll M^2 H^{2/3+o(1)}.
$$
Consequently the original sum now costs
$$
       \frac{M H^{1/3+o(1)}}{k B\sqrt{H}}
               \le H^{\rho-1/6+o(1)}=o(1)
$$
with power saving. This proves the lemma of §2.

## 4. Two prime factors below the progression threshold

Suppose $G\le .014$, $.04m\le j\le .94m$ and impose the
event in (3). On this event we claim (2) even with a multiplier
$e(\theta r)$ for arbitrary real $\theta$. Here we give the
parameter changes to [Two primes §§3,5](paired-intact-two-prime-slots.md)
and verify the margins.

Write $W=a p q$ with the largest primes $p>q>P^+(a)$.
As there, discard repetitions among the indicated large
primes, impose the two small marks $r_1,r_2$, the small-part
bound $X^{.001}$ and the divisor and valuation conditions
of Two primes §5. All exclusions have the same estimates,
since $q\gg X^{.165}$ and the prime factors of $a$ are
at most $X^{.2}$. Use its $0<\epsilon<10^{-6}$.
It suffices to save a fixed power at fixed $\epsilon$ for
the unrecorded sum with arbitrary linear twist on the
selection. Indeed the record expansion in Interior Pair §9
has cost $X^{o(1)}$ and error $o(1)$ under (1). Pay all
exclusions first on the original bounded test, then send
$\epsilon$ to zero after the scale limit.

If this saving fails take a sequence as in Two primes §3
with normalized magnitude $X^{-o(1)}$ and choose dyadic scales
$a\asymp A$, $p\asymp U$, $q\asymp V_0$ retaining this property.
Thus $A U V_0\asymp X/g$. Use square side
$$
                    Z=.1\tau\min(U,V_0).
$$
Since $\tau/H\asymp gX^{-.2}$, the dyadic lower bounds in
(3) give $Z\ge H^{5/6+.005}$ and the upper bounds give
$Z\le H$. The covering by $O(U V_0\tau/Z^2)$ squares in
Two primes §3 is therefore valid with the new count bound
of §2. Also
$$
 \min(U,V_0)\gg X^{.165},\qquad gA\ll X^{.67},\qquad
 A\gg X^{.6}g,\qquad
 \frac{H}{Z^2A}\ll X^{-.6-G-(2/3)(h-G)+o(1)}
                                         \le X^{-.696}.
$$

In the large hyperbola sums obtained by Cauchy put
$$
 \mathcal F(a)=lH(Ca-\varphi(ga))/Q+\theta a,\qquad
 H\alpha=\mathcal F(a)-\mathcal F(a'),\qquad
 \gamma=\zeta=l(\varphi(ga)-\varphi(ga'))/Q .
$$
Apply (4), with the Dirichlet numerator there unrelated to
the cofactor $a$. For $Q>X^{.82}$ the bounds
$$
       |\gamma|\ll X^{-.15+o(1)}=o(1/Z),\qquad
       |\beta|\max(U,V_0)\ll X^{.2+o(1)} H^{-5/3}=o(1)
$$
save fixed powers against $1/Z$ and one respectively.
The linear inverse constraint in (4) using the larger
coordinate gives $|\beta|\le X^{o(1)}/(Z\max(U,V_0))$,
since there is no wrap even after multiplying by $d$.

Thus as in Two primes §5 the products of $k$ with the
values $\mathcal F(a)$ on at least $A X^{-o(1)}$ retained
cofactors lie within $\Delta X^{o(1)}$ of one target per
cell of unit residue modulo $H$ and log width $\tau$, where
$k=X^{o(1)}$ is common and
$$
    \Delta=
    \begin{cases}
       H/Z^2,&Q\le X^{.82},\\
       H/(Z\max(U,V_0)),&Q>X^{.82}.
    \end{cases}
$$
Use the prime-removal argument there until the scale falls
below $X^{.47}$, then remove $r_1$. The prime sizes have
upper bound $X^{.2}$, so the new cofactor scale $U_1$ still
satisfies $X^{.268}\le U_1\ll X^{.47}$. There must be
$U_1 L_1 X^{-o(1)}$ pairs of retained quotients
$b,b'\asymp U_1$ in common cells, where $L_1=U_1\tau/H$,
with
$$
 \begin{gathered}
     \|\alpha_1(y(b)-y(b'))\|\le\lambda,\qquad
     y(b)=\varphi(gb)/\varphi(g),\qquad
     \alpha_1=d_1|l|H\varphi(g)/Q,\qquad 1\le d_1=X^{o(1)},\\
     \lambda=\Delta(U_1/A)X^{\epsilon+o(1)}
                               \le U_1 X^{-.695}.
 \end{gathered}
$$
The integer $d_1$ is common. This uses only the affine
identity for $\mathcal F$ on multiplying by each removed
prime and the lengths and tolerances just verified.

Here are the resulting contradictions, writing $J'=\log_X Q$.

* For $.21\le J'\le .49$ use the integer count of Two primes §5.
  For each $b'$ the ratio of the count to $L_1$ is bounded
  by $X^{o(1)}$ times
  $$
         L_1^{-1}+X^{.2}/Q+X^{.2}\lambda+
                                  X^{.2}\lambda Q/U_1.
  $$
  The last two exponents are at most $.2-.695+.47$ and
  $.2-.695+.49$. For $.49<J'\le .63$ use $1/\alpha_1$
  in place of $Q$ in the count. The second exponent is
  then $.2+h-J'+o(1)$ and the last is at most
  $.2-.695+.63-h+o(1)$. All these bounds save a power.
* For $J'<.21$ we still have $\lambda Q\ll X^{-.015}$.
  Apply the exact dyadic congruence argument of Two primes §5
  with $r_2$ and $L_1\gg X^{.068}$.
* For $J'>.63$ we have $\alpha_1 U_1=o(1)$ and therefore
  $$
          |y(b)/b-y(b')/b'|\ll
                         \tau+\lambda/(\alpha_1 U_1).
  $$
  Through $.82$ the second term has exponent at most
  $\epsilon-.696+.82-h+o(1)<-.019$. Above $.82$ it is
  $$
       \ll X^{-.06+\epsilon+o(1)}\min(U,V_0)/Z\ll X^{-.004}.
  $$
  Thus the small-mark count at $r_2$ in Two primes §4
  excludes this many pairs as well.

This proves the claim on (3).

## 5. Full valuation records in the rank estimate

On the remaining factorizations we will use the rank estimate
in [Slot Rank §§5–7](paired-intact-slot-rank.md).
We verify the record extension (1) for that argument here.
The cost $X^{o(1)}$ in absolute coefficients alone would
be too large for the logarithmic saving there.

As in [Interior Pair §9](paired-intact-interior-pair.md#9-the-record-expansion)
remove constant tests and divide out powers common to the
coefficients of each form. At each prime $p\le100$ cap the
reduced valuations at $\lceil\sqrt m\rceil$. This changes
the bounded test with probability $o(1)$ by (1) and single
class counts. Combine the dyadic part of $D$ and this cap
at 2 into the one row modulus
$$
             D_2=2^{\max(v_2(D),\lceil\sqrt m\rceil)}.
$$
Fix $w=r\bmod D_2$ as a table parameter for now.

We need the analogue of Slot Rank (11)–(12). The new
multiplier $G_{1,w}(r)$ has odd Fourier denominators and
absolute coefficient sum bounded by $T=X^{o(1)}$, with
each denominator also at most $T$. Its row mean absolute
error is $o(1)$ with $w=r\bmod D_2$. For any units
$a,b\bmod H$ with $ab\equiv x\bmod H$ put
$$
            r(i,i')=\frac{(a+Hi)(b+Hi')-x}{H}.
$$
The extra requirement is
$$
                \|G_{1,w}(r(i,i'))\|_2\le1+o(1)               \tag{7}
$$
for every fixed $w$ and independent uniform $i,i'$ modulo
the common odd period of the expansion and error bounds.

Group $p>100$ by $w_j/2<\ln p\le w_j$,
$w_j=2^{-j}\ln(2Y)$, $j\ge0$. Put
$\mu_j=\sum_{p\text{ in group }j} h_p/p$.
Take $R\to\infty$ so slowly that $R\ln(2Y)=o(m)$ and
$R_j=\lceil C_0(\mu_j+R+j)\rceil$ with a sufficiently
large absolute $C_0$. Then $\sum_j R_j w_j=o(m)$.
Use the telescoping expansion of Interior Pair §9,
truncated in each group at total order $R_j$. If $l_p$
is the maximum reduced valuation at $p$ (zero for no tests),
the group error is bounded by
$$
 E_j=2\cdot 3^{R_j}\sum_{\sum v_p=R_j}
                    \prod_{p:v_p>0}\mathbf1_{l_p\ge v_p}.
$$
The sum uses nonnegative integer orders on primes in that
group. The combined error bound is $\prod_j(1+E_j)-1$,
uniformly in the small-prime data, $w$ and the class modulo
the odd part of $D$.

For either the uniform row residue model or the bilinear
model (7), the event $l_p\ge v$ has probability at most
$h_p(v+1)/p^v$ by the count in Slot Rank §6. In particular
when $p\nmid H$ each prescribed row residue asks for a product
of two uniform residues to equal a given value modulo $p^v$.
Conditioning on the valuation of the first factor gives
the bound $(v+1)/p^v$. If $p\mid H$, the slope in $i$ is a
unit. The coordinates for distinct primes are independent.

For each group
$$
 E_j\le 2(3/5)^{R_j}
        \prod_p\left(1+\sum_{v=1}^{R_j}5^v\mathbf1_{l_p\ge v}\right).
$$
The square of each factor is bounded by
$1+O(1)\sum_{v=1}^{R_j}25^v\mathbf1_{l_p\ge v}$ by the
geometric series. Its expectation is at most $1+O(h_p/p)$
since $p>100$. Thus $\|E_j\|_2\le2(3/5)^{R_j}e^{O(\mu_j)}
\ll e^{-R-j}$ in both models. The combined error bound
has norm at most $\prod_j(1+\|E_j\|_2)-1=o(1)$.
This proves (7) by the boundedness of the original table.
Possible infinite valuations cause no problem. A row residue
specifying all terms of the expansion has an integer lift,
at which the pointwise bound applies with the fixed table
parameter $w$.

The count of terms and absolute weights in the expansion
and in the positive error bound is $X^{o(1)}$ by Interior
Pair §9 and $\sum_j R_jw_j=o(m)$. Include the capped odd
primes through 100 and the odd part of $D$ by residue
expansion, at further cost $X^{o(1)}$. These periods can
overlap the other ones since only an upper bound on their
least common multiple is needed for each term. Fourier
expansion of each residue class gives the required $T$.
The positive error bound has row mean differing from its
uniform residue mean by $X^{o(1)}/N$. This proves the
claimed approximation on the rows.

## 6. Ordering the remaining prime factors

Set $a_*=1-G$. After removing the branches of §1, every
prime factor of $W$ is below $X^{.2}/g$. The product of
its three largest primes has exponent at most
$$
 \begin{cases}
 .6-3G-.32(h-G),& G\le.014,\\
 .6-3G,&G>.014.
 \end{cases}
$$
In either case this is at most $4a_*/7-.005$.
Here the first bound uses the removal of (3), so at most
one prime is in (3).

Fix $0<\eta<.001$. As in Slot Rank §§2,4 use a small
constant $\epsilon>0$, omit repetitions of primes above
$X^\epsilon$, and require the part through $X^\epsilon$
to be at most $X^{.1}$. Also require
$$
  \sum_{\substack{m^4<p\le X^\epsilon\\p\mid W}}
         (1+\mathbf1_{p\equiv1\bmod4})\ge
                          D_*=\lfloor1.48\ln m\rfloor .
$$
These exclusions cost $O(\epsilon)+o_\epsilon(1)$.
Omit rows with a prime factor of $W$ having exponent
$\log_X p$ in $[a_*/7-4\eta,a_*/7+4\eta]$. This costs
$O(\eta)+o(1)$ by reciprocal primes and a rounding error
$O(X^{.15}/N)$ since the progression of $W$ is reduced.

Give primes above $X^\epsilon$ colors as in Slot Rank §4,
omitting repeated colors for a further cost
$O(\epsilon^{-2}/K_0)$ with $K_0$ colors. Put the primes
above the excluded band first, then those below down to
$X^\epsilon$, ordering by color in each part.
Take their product $v$ through the first crossing of
$X^{3a_*/7+\eta}$, and put $u=W/v$. This crossing exists
since the available product is $\ge X^{a_*-.1}$.

If the last prime is above the band then at most three
primes are needed. The three-prime bound gives
$v\le X^{4a_*/7-.005}$. If the last prime is below the
band we have $v\le X^{4a_*/7-3\eta}$. Thus
$$
                 v\ge X^{3a_*/7+\eta},\qquad
                 u\ge X^{3a_*/7+3\eta}.
$$
The conditions separate by specifying the colors in each
prime range and the last color in $v$, as in Slot Rank §4.
Include the endpoints of (3) among the cuts for the
color specification when applicable. This enforces the
count of primes in that interval on the two factors
together. The bound on the three largest primes is only
a consequence of these cuts.

Use Slot Rank §5 with its geometric grid of relative width
$\xi\tau$, $0<\xi<1/10$. The two progression lengths satisfy
$$
          \min(T_1,T_2)\gg_\xi X^{3a_*/7+\eta}\tau/H
                   \gg_\xi X^{8/35+(4/7)G+\eta}.
$$
On each rectangle the phase uses
$$
                V(g u v)=C u v-\varphi(gu)\varphi(v)-\chi(g).
$$
Write $q=2^{j-v_2(l C H^2)}$. We have
$X^{.039}< q\le X^{8/35+(4/7)G+o(1)}$ for large $X$
since $v_2(CH^2)=o(m)$ by Slot Rank §2. In particular
$D_2^2\mid q$ and $q T^2\ln(2qT)=o(\min(T_1,T_2))$
with §5's $D_2,T$. Pay the row error of §5 once, by
uniqueness of the factorization. The argument of Slot Rank
§7 using (7) gives operator norm
$O(\sqrt{T_1 T_2/q})$ for the Fourier matrix of the
$C u v$ term with the approximated multiplier.

The totient matrix has rank $\le64q2^{-D_*}$, since the
valuation test above uses only primes of $u$. The estimate
of Slot Rank §5 now applies without further change.
The rough support of $v$ supplies the factor $m^{-1/2}$
in the sum over classes. For each fixed color pattern the
normalized bound is
$$
             O_\epsilon(m^{1/2-.74\ln2})=o(1).
$$
The number of patterns is fixed at fixed $\epsilon,K_0$.
The grid boundary cost is $O(\xi+1/N)$. Let $K_0$ tend to
infinity and then let $\epsilon,\eta,\xi$ tend to zero.
This proves (2).

For some larger $g$ there is an additional extension.
If $k\ge2$ is fixed and
$$
          .2-G<\frac{(1+1/k)a_*}{2k+1}
$$
with fixed positive slack, (2) holds through
$j/m\le k a_* /(2k+1)-.2+G+o(1)$.
Indeed after Twisted slots, discard the thin band centered
at $a_* /(2k+1)$ and cross $k a_* /(2k+1)+\eta$ in
exponents. If the last prime is above the band then at most
$k$ primes suffice, so the product has exponent less than
$(k+1)a_* /(2k+1)$ with fixed slack. Otherwise the same
bound holds with slack $3\eta$. This gives the required
lengths as above. For example when $G=h+o(1)$ one can
take $k=8$.

At small $G$ the remaining issue beyond $8/35$ includes
configurations of seven primes with exponents near $1/7$.
The theorem does not show cancellation for the original
comparison containing every slot.
