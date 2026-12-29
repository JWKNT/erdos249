# Additive cancellation after logarithmic probes of a complete input

The additive frequency in the intact comparison gives a
square-root bound for a multiplicative Fourier kernel.
This allows us to condition on scattered digits of the
dyadic logarithm of one entire proper-divisor input and
still obtain cancellation at the exact additive frequency
one. The estimate holds for every physical start, including
the smooth factorizations. We keep the original odd pairing.
Dependence across inputs remains open.

## 1. Statement

Use [Odd Numerators §1](paired-intact-odd-numerators.md#1-statement)
with either stride. Thus at integer scale $X$ put
$$
 \begin{gathered}
 m=\lfloor\log_2X\rfloor+1,\quad N=\lfloor X^{.8}\rfloor,\quad
 P=m/10,\qquad \Pi=\prod_{q\le P}q,\\
 d_0=4p_*\Pi\ \text{or}\ 4\Pi,\qquad
 h=.1/\ln2,\qquad d_0=X^{h+o(1)},
 \end{gathered}
$$
where $q$ runs over primes and $p_*$ is a prime between
$m^3$ and $2m^3$. For $r_{\rm row}$ uniform on any $N$
consecutive rows take
$z=z_*+d_0r_{\rm row}\in[X,5X]$ throughout, and write
$$
 \begin{gathered}
 g=(z_*,d_0),\quad G=\log_Xg,\quad H=d_0/g,\quad
 W=z/g=x+Hr_{\rm row},\quad x=z_*/g,\quad \tau=d_0 N/X,\\
 C=g\prod_{q\mid g,\ q\le P}(1-1/q),\qquad
 \chi=\mathbf1_{(g,\Pi)=1}.
 \end{gathered}
$$
Use the exact label
$$
 V=V(z)=\sum_{\substack{1<d<z,\ d\mid z\\(z/d,\Pi)=1}}\varphi(d)
         = CW-\varphi(gW)-\chi .
$$
We have $\nu(C),\nu(\varphi(g))=o(m)$ for $\nu=v_2$ by
[Twisted Slots §2](paired-intact-twisted-slots.md#2-selection-and-reduction-to-a-power-saving).
The record $\mathcal R$ of Twisted Slots §1 may contain
$r_{\rm row}\bmod D$ and the full valuations at each
prime $q\le Y$ of up to $h_q$ prescribed integer affine
forms of the row, with
$$
 \ln(2D)+\ln(2Y)+\sum_{q\le Y} h_q(\ln q)/q=o(m).
$$
All little-oh budgets here may use any prescribed rates.

Set $e(t)=\exp(2\pi i t)$, $e_M(t)=e(t/M)$. For any nonzero integer $u$
write
$$
 u^\circ=u/2^{\nu(u)}=(-1)^{e_u}5^{L(u)},\qquad e_u\in\{0,1\}
$$
on dyadic units. This specifies a unique logarithm
$L(u)\bmod 2^k$ for each modulus $2^{k+2}$ on units, by
$\nu(5^{2^t}-1)=t+2$ and the order of the subgroup of
units $1\bmod4$. Use arbitrary placeholders at zero and
$\nu(0)=\infty$.

**Theorem.** Fix $0<\delta<.04$, and take
$$
              \delta m\le j\le(.25+.55G)m .
$$
In addition to the full valuation record $\mathcal R$,
give the observer $r=\nu(V)$ and $e_V$. Then allow
$s=o(m)$ adaptive probes of the binary digits of $L(V)$,
the dyadic logarithm of the odd part of $V$ with its
sign removed.
Positions are counted from one and may range over
$$
                   1\le k\le j+o(m).                           \tag{1}
$$

Write $\mathcal T$ for the given data and transcript. Then
for every subinterval $I$ of rows,
$$
 \boxed{\displaystyle
   \sup_{\substack{l\ \mathrm{odd}\\ |B|\le1}}
        \left|\mathbb E_{r_{\rm row}}
           \mathbf1_I B(\mathcal T)e(lV/2^j)\right|=o(1) .}     \tag{2}
$$
The probe rule is arbitrary subject to these conditions,
uniformly at all starts. In particular the exact numerator
one is allowed and the original odd pairing is unchanged.
Giving any fixed number of the adjacent logarithmic bits
at this same position leaves the actual additive phase
unpredictable in this precise sense.

Section 11 includes ordinary probes from the same input
and gives a joint total variation statement. Section 12
gives a conditional Gram bound for the original intact
and single-deletion comparisons.

## 2. Frequency reduction

We can cap $r$ at $o(m)$ at cost $o(1)$ on the full
rows. Indeed for any fixed $0<d<.04$ the event
$2^{\lfloor dm\rfloor}\mid V$ has probability $o(1)$ by
[Odd Numerators (17)](paired-intact-odd-numerators.md#12-including-the-smooth-inputs).
Expand the indicator on its common set with lower cutoff
$d/3$ and count the fraction of frequencies reducing to
depth below that cutoff trivially. Then send the excluded
mass to zero. A diagonal choice suffices to cap $r$,
including removal of $V=0$.

In §§5–10 we prove two common estimates. For any fixed
tolerance we obtain a power saving $O(X^{-c})$, $c>0$,
on one selected set of rows missing at most the tolerance
for all plain additive phases $e(lV/2^j)$ as in (2),
allowing a rational row frequency of denominator $X^{o(1)}$
and a restriction to any row interval. For this $c$ fix $0<\kappa<\min(\delta/20,c/10)$.

At each fixed record, $r,e_V$ write the bounded transcript
test as a function of $L(V)$. Average this function over
the higher digits of a uniform logarithm, keeping the first
$\lfloor\kappa m\rfloor$ digits, and subtract this average.
The resulting two tests have bounds one and two. For the
low test on a fixed $r$ include its sign condition. It
is a function of $V\bmod 2^{r+\lfloor\kappa m\rfloor+2}$,
of Fourier coefficient sum $\le X^{\kappa+o(1)}$.
Every frequency after multiplying by $e(lV/2^j)$ is
still odd at denominator $2^j$. Thus the common power
estimate pays for this expansion and all record costs.

The high test has Fourier coefficient sum $X^{o(1)}$
in the logarithmic coordinate by the adaptive path expansion
in [Odd Numerators §11](paired-intact-odd-numerators.md).
Repeated positions may be answered from previous results.
The constant and all lower frequencies are removed by the
centering. Each remaining frequency gives a multiplicative
character $\psi(V^\circ)$ of conductor $2^J$, with
$J=k+2$ at a queried position $k>\lfloor\kappa m\rfloor$.
In particular
$$
      J\ge\kappa m,\qquad J\le j+o(m).       \tag{3}
$$
A sign test may be absorbed by twisting by a character
modulo four. At any candidate record one may enforce
the probe conditions before expanding, extending the
test by zero on invalid paths.

It suffices to prove a new common power saving, on one
set of arbitrarily high mass, for the high frequencies
$$
                 \mathbf1_{\nu(V)=r}\psi(V^\circ)e(lV/2^j),
                                                               \tag{4}
$$
including subpower-denominator rational row twists. Indeed
on each of the two bounded tests apply the record expansion
of [Interior Pair §9](paired-intact-interior-pair.md)
to the whole table, with the data other than the record
as free arguments. The uniform positive error majorant
costs only $o(1)$, and there are only polynomially many
valuation choices. Restore the discarded mass using the bounded tests, so its
cost is independent of the expansions. Send the tolerance to
zero. The two common sets need not coincide.

## 3. A multiplicative Fourier kernel

Sections 5–6 handle $P^+(W)>X^{.2}/g$. On the remaining
branch §§7–10 will use a common smooth selection with
$$
          w=\nu(CW)=o(m),\qquad s_*=\nu(\varphi(gW))=o(m).
$$
Here $s_*\ge1$. Write $a,b$ for the two odd labels
$(CW)^\circ,\varphi(gW)^\circ$. We need the norm
of the matrix with entries $k(xx',yy')$ for a kernel
$k(a,b)$ on two odd units modulo a power $M$ of two.
Here $(x,y),(x',y')$ index the rows and columns of
this matrix only. For counting measure its norm equals
$$
 \max_{\xi_1,\xi_2}\left|\sum_{a,b} k(a,b)\xi_1(a)\xi_2(b)\right|
$$
by multiplicative orthogonality, over characters modulo
$M$. First take $k$ to be (4), with
$$
                     V=2^w a-2^{s_*} b-\chi .
$$
When $\chi=1$, $w=0$ since $C=g$ is odd and $W$ is odd,
so $r\ge1$. Throughout write
$$
            n_0=J+r,\qquad M_0=2^{n_0}.
$$
For fixed $r$ we now drop any selection on the valuation
of $V$ itself, since the indicator in (4) already imposes
exactly that valuation. Before doing so, take each retained
$r$ in the chosen cap separately. This leaves only the
separated selections needed for the collision argument, even
after resolving the indicator in the kernel.
By Gauss inversion (4) equals
$$
   c_0 \sum_{t\bmod M_0\ \mathrm{odd}}
        \overline{\psi(t)}
               e\left(\left(\frac t{M_0}+\frac l{2^j}\right)V\right),
           \qquad |c_0|=2^{-r-J/2}.
                                                               \tag{5}
$$
Indeed summation over lifts first enforces $2^r\mid V$.
A Gauss sum over odd residues with primitive additive
frequency vanishes for imprimitive multiplicative
characters by summing the lifts. For a primitive
multiplicative character all nonunit additive frequencies
give zero by translation by half the modulus, and each
unit frequency gives magnitude the square root of the
modulus by Parseval and unit multiplication.

First consider $n_0\ne j$. Use modulus
$M=2^{\max(j,n_0)}$. The combined additive numerator is
$$
        u(t)=\begin{cases}
          t+l2^{n_0-j},& n_0>j,\\
          l+2^{j-n_0}t,& n_0<j.
        \end{cases}
$$
This is odd. In a multiplicative Fourier coefficient of the
kernel on $a,b$ the summation on those units gives two
Gauss sums with additive arguments of valuations $w,s_*$
respectively. Summing the lifts and using the same Gauss
bound shows that their product has
magnitude at most $M2^{(w+s_*)/2}$ and their dependence
on $t$ is through a single multiplicative character
$\xi(u(t))$ modulo $M$, as both arguments have the same
unit factor. Thus the remaining sum is, up to a unit,
$$
  \sum_{t\bmod M_0\ \mathrm{odd}}
         \overline{\psi(t)}\xi(u(t)) e_{M_0}(-\chi t).          \tag{6}
$$
Except for one case dealt with separately below, we
prove it is $\ll M_0^{1/2} X^{o(1)}$. This implies
the desired multiplicative Fourier norm $M X^{o(1)}$
by (5), where $M=2^j X^{o(1)}$.

Use the character expansion of
[Four Factors §3](paired-intact-halasz.md). Translate
$t$ by multiples of
$2^{n_0-h}$ with $h=\lfloor n_0/2\rfloor-1$. Only a
class satisfying
$$
      A/t+B/u(t)-\chi\equiv0\bmod 2^h                           \tag{7}
$$
can contribute. The dyadic coefficients have
$\nu(A)=r$, $\nu(B)\ge0$, allowing $B=0$. Indeed in the
second case the slope $2^{j-n_0}$ is absorbed by the
larger denominator $2^j$ of $\xi$. The translation increments on $t,u(t)$ have
valuations at least $n_0-h,\log_2 M-h$, respectively.
Thus all quadratic and higher terms vanish, and the
primitive character of conductor $2^J$ contributes
an odd coefficient multiplied by $2^r$.

For $\chi=0$ multiply by $t u(t)$. The resulting linear
congruence has constant coefficient of valuation
$r+(n_0-j)_+=o(m)$ by (3). Thus it has at most
$X^{o(1)}$ solutions modulo $2^h$.

For $\chi=1$, if $n_0>j$, the cleared polynomial has
leading coefficient $-1$ and constant coefficient
$A l2^{n_0-j}$ even. Existence of an odd solution forces
the linear coefficient odd. Differences of the polynomial
on odd inputs therefore have exactly the valuation of
their input difference, so there is at most one odd class.
If $n_0<j$, put $d=j-n_0$. The cleared polynomial is
$$
       A l+(2^d A+B-l)t-2^d t^2 .
$$
The constant and quadratic coefficient valuations are
$r,d$. If these differ then at an odd solution
the linear coefficient must have valuation $\min(r,d)$.
After division by this power of two the same argument
applies, leaving at most $2^{\min(r,d)}=X^{o(1)}$ classes.
These counts prove the bound on (6) in all cases so
far considered.

### The critical relation $J=j-2r$

Now take $\chi=1$ and $r=d=j-n_0$. We show how to
retain the norm bound up to an arbitrarily small fixed
power loss while isolating an exceptional set of values
of $V$. Put $D_*=\lfloor\gamma m\rfloor$ with
$0<\gamma<\delta/100$ to be chosen in §7. The odd
residue $A_*=A/2^r$ is well defined modulo $2^{D_*}$
by (7) and the primitive logarithmic character.

Split the sum in (5) into the bad classes
$$
             t^2\equiv -l A_*\pmod {2^{D_*}}
$$
and the rest. There are at most four bad classes modulo
$2^{D_*}$ since the squaring map on odd units has kernel
of order four for $D_*\ge3$.

On the rest the same translations preserve the restriction.
If $F(t)=A l+(2^r A+B-l)t-2^r t^2$, then at every
solution to (7) there we have
$$
          F'(t)\equiv-A l/t-2^r t\pmod{2^h},\qquad
                         \nu(F'(t))<r+D_* .
$$
Two solutions in the same class modulo $2^{r+D_*}$
therefore agree modulo $2^{h-r-D_*}$, by factoring the
difference of the quadratic values. Thus there are
at most $2^{2r+2D_*}$ solutions modulo $2^h$. The norm
bound on this part becomes
$$
                        M X^{2\gamma+o(1)} .
$$
Here $M=2^j$.

Each bad class of $t$ in (5) is supported on a single
class of $V$. Indeed translation by $2^J$ first forces
$2^r\mid V$. Translation by $2^{J-D_*}$ then gives
$$
                  V/2^r\equiv - A_*/t\pmod {2^{D_*}} .
$$
To see that the coefficient is the same as in (7),
the restriction of $\overline\psi$ to $1+2^{J-D_*}u$
is additive in $u$ modulo $2^{D_*}$. Its coefficient
is the reduction of the primitive coefficient used on
$1+2^{n_0-h}u$ in (7), since $J-D_*\ge n_0-h$.
For each admissible $V$ the congruence specifies just one
class of $t$. Thus the restricted summand of (5), summed
over one bad class, is exactly (4) times the corresponding
residue indicator on $V$. In particular it has absolute
value at most one, even before any cancellation over rows.
Section 7 will bound the mass of each such class on the
same smooth selection.

## 4. Coincident moduli

Now $n_0=j$. Split (5) by the exact power $h_1\ge1$
dividing $t+l$ modulo $2^j$, treating zero separately.
For fixed $h_1<j$ write
$$
             t=-l+2^{h_1} u,\qquad
             u\bmod M\ \text{odd},\qquad M=2^{j-h_1}.
$$
If $M<X^{\delta/3}$ sum trivially in (5). Even including
zero and all such pieces together the cost is
$$
                 O\big(X^{\delta/3}2^{-r-J/2}\big)
                         \ll X^{-\delta/6+o(1)} .
$$

Otherwise transform on the two unit labels modulo $M$.
As above the product of Gauss factors is at most
$M2^{(w+s_*)/2}$ in absolute value. The remaining sum is
$$
    \sum_{u\bmod M\ \mathrm{odd}}
       \overline{\psi(-l+2^{h_1}u)}\xi(u)e_M(-\chi u),
$$
where $\xi$ is now a character modulo $M$.
The necessary derivative congruence to depth
$\lfloor(\log_2 M)/2\rfloor-1$ is
$$
       \frac A{-l+2^{h_1}u}+\frac B u-\chi=0
                         \pmod{2^{\lfloor(\log_2 M)/2\rfloor-1}},
                     \qquad \nu(A)=r .
$$
Again the extra slope is absorbed by the larger modulus
of the logarithmic character.
For $\chi=0$ this gives the linear
polynomial $-Bl+(A+2^{h_1}B)u$, which has at least
one coefficient of valuation at most $r$. For $\chi=1$
the polynomial
$$
         -Bl+(A+2^{h_1}B+l)u-2^{h_1}u^2
$$
has odd linear coefficient since $r\ge1$ and $l$ is
odd. Thus the sum is $\ll M^{1/2} X^{o(1)}$ in both
cases. By (5) the kernel norm of this piece is
$$
        \ll M\,2^{-h_1/2} X^{o(1)} ,
$$
in particular $\ll M X^{o(1)}$ at its own modulus.

For the plain additive phase omit the character and
the valuation indicator entirely. At $M=2^j$ summation
over the two unit labels gives the same two Gauss bounds
directly, so this kernel too has norm $\ll M X^{o(1)}$.

## 5. Character sums for a large prime factor

Write $\mathcal P=\{P^+(W)>X^{.2}/g\}$. For the plain
additive estimate on this branch use the bilinear and
giant branches of Odd Numerators §1 as in the beginning
of its §12. Here $j/m<.33$ and the full odd-numerator
range there applies, including arbitrary real row twists.

For (4) on $\mathcal P$ we prove a uniform power saving
on a common selection under arbitrary real row twists,
even when the additive frequency $l/2^j$ on $V$ is
replaced by any real $\alpha$. We only need
$\kappa m\le J\le m$. The argument also permits either
value of $\chi$ in $V$ regardless of $g$.

### Preliminary selections

Take $0<\vartheta<\min(10^{-5},\kappa/100)$ sufficiently small for any
fixed tolerance. First discard the primes at the lower
edge $X^{.2}/g<P^+(W)<X^{.2+10\vartheta}/g$, at cost
$O(\vartheta)+o(1)$ by single divisibility counts.
Write $W=cp$ where $p$ is its largest prime factor. With
$0<\epsilon<\vartheta/100$ sufficiently small require
a simple prime $q\mid c$ in $[X^{\epsilon^2},X^\epsilon]$.
Require simplicity of all primes above $X^{\epsilon^2}/2$,
$\omega(c),\nu(c)\le(\ln m)^2$ and $\nu(s-1)\le(\ln m)^2$
for every prime $s\mid c$. These cost
$O(1/\ln(1/\epsilon))+o(1)$ by Twisted Slots §2.

Put
$$
       A_c=Cc-\varphi(gc),\quad B_c=\varphi(gc)-\chi,
             \qquad V=A_c p+B_c.                               \tag{8}
$$
Then $A_c>0$ by the mark $q>P$ and
$\nu(B_c)=o(m)$, since $\nu(\varphi(gc))=o(m)$
and $\varphi(gc)$ is even. We may impose
$$
       \nu(A_c)\le L_0,\quad \nu(V)\le2L_0,\quad
                  \nu(p-1)\le L_0,\qquad L_0=\lfloor m^{3/4}\rfloor+3\nu(\varphi(g))
                                                                    \tag{9}
$$
at cost $o(1)$. For the first condition write $c=qb$.
As $q$ is simple the affine expression is
$$
             A_{qb}=q(Cb-\varphi(gb))+\varphi(gb).
$$
Then $\nu(\varphi(gb))\le L_0/2$ by the selections
for sufficiently large $X$. A violation forces the slope
valuation to equal this last valuation and $q$ to lie in
one class modulo $2^{\lfloor L_0/2\rfloor}$. On a dyad
$R\le q<2R$, counting such integers at fixed $b$ costs
$O(1+R2^{-L_0/2})$.
For any $c\ll X^{.8-10\vartheta}$ there are $O(N/c)$
possible integers $p$ by the product progression and window.
Thus the total mass here is
$O(m^2(X^{-\epsilon^2}+2^{-L_0/2}))=o(1)$ by harmonic
summation. For the other conditions in (9), count possible
$p$ instead at each $c$. Either failure imposes a single
congruence of modulus at least $2^{L_0}$ up to rounding,
using the first condition. Since $\nu(H)\le3$ the total
cost is $O(X^{-10\vartheta}+m2^{-L_0})$.

We will obtain a uniform power before record expansion
on this retained set, after splitting all displayed
valuation conditions. Fix
$r_*=\nu(V),\ b_*=\nu(p-1),\ a_*=\nu(A_c)$
and the valuations of $c,\varphi(gc)$, at polynomial
cost. Thus we may
impose all restrictions involving $p$ by a dyadic class
$p\bmod 2^d$ with
$d=\max(2,r_*+2,b_*+2,\nu(H))=o(m)$, splitting into
$X^{o(1)}$ possibilities, plus the original product
congruence and interval and $p>P^+(c)$. Compatibility
with each dyadic class is now a test on $c$ alone.

### Character ratios of affine functions

Here is an observation used twice. Take odd affine
functions $L_i(n)$ on the integers with common slope
valuation $a=o(m)$, $a\ge1$. Write
$$
       L_i(n)=D_i+2^a u_i n,\qquad
                D_i,u_i\ \text{odd}.
$$
Assume
$\nu(u_1D_2-u_2D_1)\le\kappa m/3$.
On every interval of length at most $M$,
$M\ge X^\vartheta$, the sum of
$$
          \psi(L_1(n))\overline{\psi(L_2(n))} e(\lambda n)
$$
is $\ll M X^{-\sigma}$ for some
$\sigma=\sigma(\kappa,\vartheta)>0$, uniformly for
all real $\lambda$. The single factor version holds
without the determinant assumption. Recall that
$\vartheta<\kappa/100$.

Write $d_*=\nu(u_1D_2-u_2D_1)$, taking $d_*=0$ in the
single factor case. Choose a fixed even $s\ge100/\vartheta$,
and put
$$
 E=J-(s+1)a-d_*,\qquad
 b=\lfloor(E-\vartheta m/4)/s\rfloor .
$$
Then $E\ge\kappa m/2$ and $b\gg_{\vartheta,\kappa,s}m$.
Use $s$ successive Cauchy differences, as in the tiny
mark argument of Odd Numerators §12, with shifts
$h_i=2^b v_i$, $1\le v_i\le R=\lfloor X^{\vartheta/10}\rfloor$.
These are $o(M)$. Thus the $2^s$ power of the normalized
sum is bounded by $O_s(R^{-1})$ plus $O_s(1)$ times
the mean absolute final sum normalized by $M$. The
linear phase vanishes after two differences.

Put
$$
 E'=E-sb-\sum_i\nu(v_i)-\nu(s!).
$$
Except on a proportion $O_s(X^{-\vartheta/8+o(1)})$ of
the shift tuples we have $E'>\vartheta m/10$, by summing
the cost $2^{-\sum_i\nu(v_i)}$ over polynomially many
valuation tuples. On the good tuples the final product
has period $2^{E'}$ with opposite values half a period
apart.

Indeed append a shift $h_{s+1}$ equal to the period
or half of it. Write $B_i=u_i/L_i(n)$ in the dyadic
integers. For each $i$ the multiplicative difference of
order $s+1$ is
$$
 \prod_{T\subseteq\{1,\ldots,s+1\}}
   \left(1+B_i\sum_{j\in T}2^a h_j\right)^{(-1)^{s+1-|T|}}.
$$
Every nonconstant monomial contains all shifts by
setting each shift in turn to zero. At degree $s+1$
the coefficient of their product in variables $2^a h_j$
is $(-1)^s s! B_i^{s+1}$ by the formal logarithm.
At each larger degree $t$ the coefficients are fixed
integers multiplied by $B_i^t$. Subtract the products
for $i=1,2$. Then $\nu(B_1-B_2)=d_*$, so each coefficient
difference gains at least this valuation from the powers
of $B_i$, with equality at degree $s+1$ since $s+1$ is
odd. The valuation of the difference is exactly
$$
       (s+1)a+\sum_{j=1}^{s+1}\nu(h_j)+\nu(s!)+d_* ,
$$
since all shifts have valuation $\gg m$. This also
holds for a single product minus one with $d_*=0$.
For the ratio minus one this gives $J$ or $J-1$,
respectively, proving the claimed period and sign
change by primitivity of $\psi$. Thus each final sum
costs $O(2^{E'})\ll_s X^{\vartheta/4+o(1)}$. Taking
the successive square roots proves the saving.

### Giant prime

For $p>X^{.65}/g$ fix $c\le5X^{.35}$. Put
$P_1=X/(gc)$, $T=\tau$, $H_1=[H,2^d]$ (least common
multiple). We have a single reduced class for $p$
modulo $H_1$ on an interval of length $O(TP_1)$ in
$[P_1,5P_1]$. Our summand after (8) is
$\psi((A_c p+B_c)/2^{r_*})$ times a linear phase.

Use Vaughan's identity as in
[Slot Rank §3](paired-intact-slot-rank.md) with cutoff
$Z=X^{.215}/g$. In Type I, for each $d_1\le Z^2$
coprime to $H_1$, the free variable has progression
$p=d_1(u_0+H_1 n)$ with index length at most a constant
times
$$
        TP_1/(d_1 H_1)\gg X^{.02+2G+o(1)}.
$$
The slope valuation is $a=a_*+\nu(H_1)-r_*\ge1$ and
$o(m)$, so the single-factor estimate just proved saves
a power. Logarithms are removed by partial summation.

In Type II use dyads $u\asymp R$, $w\asymp S$ with
$RS\asymp P_1$, $R,S\gg Z$, $p=uw$. Here
$$
 L_R=TR/H_1,\qquad L_S=TS/H_1,\qquad
             \min(L_R,L_S)\gg X^{.015+o(1)}.
$$
Apply Cauchy in $u$ with factor $R X^{o(1)}$ in the
square. The common product condition gives
$w'\equiv w\bmod H_1$ and $|w-w'|\ll TS$, hence
$O(S L_S)$ pairs, with the fraction
$O(X^{-\vartheta/10+o(1)})$ of this scale for
$\nu(w-w')\ge\vartheta m/10$ by the stronger congruence
including the diagonal. For each pair the intersecting
progressions have $u=u_0+H_1 n$ with index length
$O(L_R)$. Both slopes in the character ratio have
valuation $a$, and after removing $2^a$ the determinant
has valuation
$$
           \nu(B_c)+\nu(w-w')-r_*
$$
by direct expansion. Thus on the remaining pairs the
valuation is at most $\kappa m/3$, and the ratio
estimate saves a power over $L_R$. Since
$R S L_S L_R\asymp(TP_1/H_1)^2$ this suffices.
All Vaughan coefficients and subdivisions cost only
$X^{o(1)}$, and prime powers contribute at most
$P_1^{1/2}X^{o(1)}$, also power-small against $TP_1/H_1$
since $\log_X P_1\ge .65-G-o(1)$. Finally sum over $c$
using $TP_1/H_1\le N/c$.

## 6. Determinant concentration and the bilinear range

For $p\le X^{.65}/g$ use the dyads and cells of
Twisted Slots §3. Say $c\asymp B$, $p\asymp P_1$ and
$$
       K=B\tau/H,\qquad T=P_1\tau/H,
             \qquad B\gg X^{.35},\quad
             K\gg X^{.15},\quad T\gg X^{10\vartheta}.
$$
Each $c$-cell has residue fixed modulo $H$ and
log width $\tau$, hence size $O(K)$.

Choose $0<\kappa_0<\min(.02,\kappa/10)$ fixed, and take
$\epsilon$ in §5 sufficiently small depending also on
$\kappa_0$. Put $Q_0=2^{\lfloor\kappa_0 m\rfloor}$.
By the tiny mark proof of Odd Numerators §12 the number of pairs
in common cells with both
$$
              c\equiv c',\qquad
          \varphi(gc)\equiv\varphi(gc')\pmod {Q_0}
$$
is at most
$$
                 O(B K Q_0^{-1}X^{-\sigma_0})                  \tag{10}
$$
for some $\sigma_0>0$. Indeed use the marked factor $q$,
with the other factor of size $\gg B X^{-\epsilon}$,
so its progression length exceeds $Q_0 X^{.1}$.
For precision, apply the ordinary rank marking estimate
in §12 there to $c$, using $Q_0$ and lower threshold
$X^{\kappa_0/2}$ on the second dyadic character. Then
the low fraction is $X^{-\kappa_0/2+o(1)}$. The shift
construction has $E$ at least $\kappa_0 m/2-O(1)$,
still sufficient when $\epsilon^2<\kappa_0/10$.
Every contributing $c$ has $\nu(c),\nu(\varphi(gc))=o(m)$
by §5. Subdivisions in the mark and its valuation cost
only $m^{O(1)}$ by Cauchy on counts with the same labels.

For any fixed retained $c'$ the condition
$$
               A_c B_{c'}-A_{c'} B_c\equiv0\pmod {Q_0}
$$
defines an affine congruence in the two displayed labels
of $c$.
The coefficient of $c$ is $C B_{c'}$, with
valuation $o(m)$ by §5. Thus there are at most
$Q_0 X^{o(1)}$ possible label pairs at fixed $c'$.
If $E_i$ denotes the sum of squared label multiplicities
on cell $i$, the number of compatible $c$ there is at
most $(Q_0 X^{o(1)} E_i)^{1/2}$ by Cauchy. Multiply
by the number of $c'$ in that cell and sum by Cauchy
again, using (10) and the crude common-cell pair count
$O(BK)$. The number of pairs with this determinant
congruence is therefore at most
$$
                 B K X^{-\sigma_0/2+o(1)} .                     \tag{11}
$$

### Bilinear conclusion

In each cofactor cell apply Cauchy in $p$ as in Twisted Slots §3,
enlarging the nonnegative square to all integers in the
specified common progression modulo $H_1=[H,2^d]$.
The cell contribution squared is bounded by $O(T)$
times the sum over $c,c'$ in it of absolute sums over
$p=p_0+H_1 n$ on intervals of length $O(T)$.
Those sums have an extra linear phase in $n$ multiplying
the pair of affine characters of §5, since (8) holds
on the retained primes before enlargement. The two
slope valuations are again $a=a_*+\nu(H_1)-r_*$.
The determinant after their common division by $2^a$
has valuation
$$
        \nu(A_c B_{c'}-A_{c'} B_c)-a_*-r_* .
$$
Use the trivial bound $O(T)$ on pairs in (11), and §5
otherwise, since then the displayed valuation is
$\le \kappa_0 m<\kappa m/3$.
Cauchy over $O(B/K)$
cells now bounds the squared normalized sum by
$$
        \ll \frac{(B/K)T^2 B K}{N^2}
                      (X^{-\sigma_0/2+o(1)}+X^{-\sigma}),
$$
which saves a power since $BT\asymp N$. This proves
the common bound after all subpower subdivisions.

## 7. Smooth selection and rank estimate

On $P^+(W)\le X^{.2}/g$ use each kernel piece from
§§3–4 at its own modulus $Q=M$ with $j'=\log_2 Q$.
Thus
$$
         \delta/4\le j'/m\le .25+.55G+o(1)
$$
and we first work under the norm bound $Q X^{o(1)}$.
This includes the plain additive kernel. The small loss
and exceptional classes of §3 are handled below. We will obtain a fixed power for
each piece on one common set, using just these bounds.
In particular the loss from the $O(m)$ pieces in §4 is
harmless, as is the negligible term bounded directly there.
An $o(1)$ upper perturbation in a depth bound can be
absorbed into subpower factors at our fixed tolerances.

Write $a=1-G$. Fix $0<\eta<10^{-9}$ arbitrarily small.
Discard all rows of this branch where a prime has exponent
$\log_X p>.2-G-1000\eta$. The cost is $O(\eta)+o(1)$
by counting divisibilities. Use the same common small
mark, colors and valuation caps as Odd Numerators §12,
with $\epsilon$ sufficiently small depending on all
parameters and small part through $X^\epsilon$ bounded
by $X^{a\eta}$. Then on all divisors $b\mid W$ the valuations
of $b$ and $\varphi(gb)$ are $o(m)$.
Choose the parameters in Odd Numerators §12 for the
mark, valuations and colors only. No two-prime removal
is needed. The small-part condition costs
$O(\epsilon/\eta)+o(1)$ by the first moment there.
Exclude also all primes with $\log_{X^a}p$ within
$1000\eta$ of $.1,.15,.2$ at cost $O(\eta)+o(1)$.
All selections here are independent of $Q,j,l$ and the
character $\psi$. Fix $\eta$ sufficiently small first,
then $\epsilon$ sufficiently small, then the number of
colors sufficiently large, for any prescribed tolerance.

Order primes above $X^\epsilon$ in decreasing exponent
bins of width at most $a\epsilon\eta/10$, breaking ties by color
and cutting also at the fixed thresholds below. Write
the factorization as $W=D F$ where $D$ uses only
specified primes of this kind and $F$ contains the
whole small part. Every crossing comparison, including
that with the preceding product, is determined by tests
on one factor or interval comparisons as below. At a
fixed color and bin pattern the prime conditions separate,
and $(D,gF)=1$ for all permitted combinations, because
the primes above $X^\epsilon$ have distinct colors.

As in Four Factors §6 use dyadic scales $D_0,F_0$
and cells of unit residue modulo $H$ and log width $\tau$.
The relation $D F\equiv x\bmod H$ and the product window
give bounded incidence of cells. The exact product
interval separates by Fourier expansion in $D$ on a
cyclic group of order $\lceil10X\rceil$, with absolute
coefficient cost $O(m)$ using the uniform bound
$O(1/(1+|t|))$ on each signed frequency for any fixed
$F$. Rational row twists of denominator $d=X^{o(1)}$
separate by refining residues of each factor modulo
$Hd$ at cost $d^2$. Push separated bounded weights to
the labels
$$
         (D,\varphi(D)^\circ),\quad
            (C^\circ F^\circ,\varphi(gF)^\circ)\pmod Q,
$$
fixing all individual valuations at polynomial cost.
Their coordinatewise products are exactly the unit
labels of §§3–4. In particular no further test of $\nu(V)$
is needed. Coincidences in these labels imply coincidences
in the original integer and totient labels modulo $Q$
since $C^\circ$ is odd. On interchanging factors, take
the odd part also on $D$ and attach $g$ in the totient
wherever the small part lies.

Let $E_D,E_F$ be the respective sums of within-cell
collision counts in these original labels. They majorize
the sums over cells of the squared Euclidean norms of the
weight tables. Cauchy over cell pairs and the kernel norm
bound the normalized square by
$$
        X^{o(1)} Q^2 E_D E_F/N^2,\qquad N\asymp\tau D_0 F_0/H .
                                                               \tag{12}
$$
By the integer coordinate alone we always have
$E_D\ll D_0(1+\tau D_0/(H Q))$.

When
$$
         D,F\gg X^{.2-G+\eta/2}Q,                              \tag{13}
$$
use the ordinary rank estimate of Odd Numerators §12
before any interchange. This gives
$E_F\ll X^{-\sigma}\tau F_0^2/(H Q)$ for a fixed
$\sigma>0$, proving a power saving in (12). Indeed the
small mark in $F$ leaves cofactor progression length
$\gg Q X^{\eta/3}$ by choosing $\epsilon$ sufficiently
small. The tiny integer-mark estimate there uses
$\zeta=\delta/5$, with upper shift exponent
$a_0/m\le .034\epsilon^2$ and the same step bound
$X^{.19\epsilon^2}$ since $j'/m<.33$.

### Absorbing the critical case of §3

The arguments here and in §§8–10 with norm bound
$Q X^{o(1)}$ give a saving $X^{-c_*}$ for some
$c_*>0$ determined by the fixed selection parameters.
Choose
$$
       0<\gamma<\min(\delta/100,c_*/10).
$$
In the critical case of §3 the good part therefore
still saves a power by (12) with the additional factor
$X^{4\gamma+o(1)}$ on the normalized square.

For the bad classes augment the selection by requiring
a simple prime in
$[X^{\epsilon_2^2},X^{\epsilon_2}]$, where
$\epsilon_2<\min(\epsilon^2/10,\gamma/100)$ is chosen
sufficiently small **after** $\gamma$. The loss is
$O(1/\ln(1/\epsilon_2))+o(1)$ as in §5, for which we
reserve part of the tolerance. The test lies entirely
on the small part through $X^\epsilon$. Thus every
preceding estimate and every one in §§8–10 still holds
with the original saving, since the condition separates
in the factor weights and can be dropped in positive
collision counts. In particular the previous marking
interval remains available.

On this same set we have an additional power saving for
plain additive odd numerators at every depth
$$
          D_*/2\le j''\le 2D_*,\qquad D_*=\lfloor\gamma m\rfloor.
$$
Indeed use the first crossing in §8 and (13) with
$Q=2^{j''}$, now applying Odd Numerators §12 with the
second tiny mark, parameter $\epsilon_2$ and lower
threshold $\zeta=\gamma/4$. The cofactor length and
valuation bounds have ample margin. This saving need
only be positive.

A residue indicator on $V$ modulo $2^{D_*+r}$ has
additive Fourier coefficient sum one. A fraction at most
$2^{-D_*/2+O(1)}$ of its frequencies reduce to depths
below $D_*/2$, and all the others lie in the range just
treated since $r=o(m)$. Thus each bad class has
power-small mass on the selected smooth rows, uniformly
even though the classes depend on the frequencies.
This suffices for the bad part of (5) with every row
twist and interval.

## 8. Three marks through the first range

Suppose $j'/m\le 7/30+17G/30$.
If $j'/m\le .2+G+4\eta$, just append primes above
$X^\epsilon$ in order until reaching product
exponent $.4+10\eta$. The overshoot is at most
$.2-G-1000\eta$, so (13) holds.

Take the remaining range and put
$$
    \alpha=13a/30+\eta,\qquad
    \beta=17a/30-\eta,\qquad y=\beta-\alpha .
$$
Call primes of exponent above $y$ large and those
in $(\epsilon,y]$ medium. Start $D$ with up to the
two largest large primes in bin order. This is short
of exponent $\alpha$, since $2(.2-G)<13a/30$.
Append medium primes and then large primes in
**increasing** bin order to the first crossing of
$\alpha$. This succeeds by the small-part cap.
If the product exponent is at most $\beta$, (13)
applies. This includes every medium crossing.

In the remaining case let $p_1$ be the last prime
appended and $D$ the product before it. Then
$$
     W=D F,\qquad F=p_1 B,\quad
        D<X^\alpha,\quad Dp_1>X^\beta,\quad B\le5X^\alpha .
$$
At least two other large primes remain in $B$.
Otherwise at most two are available at this last
appending, so the total exponent is at most
$\alpha+2(.2-G)+\eta<a$, impossible.
Designate two by color as $p_2,p_3$.
Use dyadic scales $D_0,B_0,P_i,F_0=P_1B_0$ and set
$$
      z=\log_X D_0,\qquad\pi=\log_X P_1,\qquad\rho=\pi-2\eta.
$$
We have
$$
 \begin{gathered}
    2a/15-3\eta\le\pi\le .2a-990\eta,\qquad
                   \log_X P_i\ge\rho,\\
      z,\log_X B_0\le\alpha+o(1),\qquad
          z+\log_X B_0=a-\pi+o(1).
 \end{gathered}
$$
If $B_0>D_0$ interchange $D$ and $B$, leaving
$p_1$ on the $F$ side and using the initial two
large primes of the original $D$ as $p_2,p_3$.
These are also of exponent at least $\rho$.
Keep $g$ in the totient on the side containing
the small part and use the odd labels accordingly.
All previous bounds are preserved, with the extra
$$
                    z\ge(a-\pi)/2+o(1).                        \tag{14}
$$
The test on the original $D p_1$ in the unswapped case
separates by the same interval expansion as in Four
Factors §6 since $p_1$ is identified inside $F$.
In the swapped case it is on $F$ alone.

Use Four Factors §§4–6 with three marks on $F$ in
place of four. In (10) there set
$$
       t_0=2\sigma_0=\pi-2a/15+10\eta .
$$
We claim the collision bound corresponding to (9) of Four Factors
$$
 E_F\ll F_0^2 X^{o(1)}
        \left(X^{1.6G}/Q^2+
                    X^{-t_0}(B_0^{-1}+\tau/(H Q))\right).      \tag{15}
$$
Here as before we may count coincidences of the original
integer and totient labels modulo $Q$, and $g$ is dropped
from the cofactor totient in the swapped case.
When $\max_i|Z_i|<X^{-\sigma_0}$ take
$|Z_1|^2\le X^{-t_0}$ and use the same remaining
mean square as in Four Factors §5.

On each larger dyadic band of that maximum with size
$\asymp X^{-\sigma}$, $0\le\sigma\le\sigma_0$,
split into cosets with quotient character conductors
at most $2^{\lfloor(7a/30)m\rfloor}$. Their index
is at most $X^{1.6G+o(1)}$ by the current depth bound. In one coset
the number of pairs attaining this amplitude on any
given mark is $O(X^{4\sigma+o(1)})$ by the mixed
fourth moment in Four Factors §4. Indeed take the
local blocks there at modulus $2^{\lfloor\rho m\rfloor}$.
The local bound (8) there remains valid since $P_i\ge X^\rho$
and the valuation $b_i$ is $o(m)$. For different
blocks the effective exponent of a quotient is
between $\rho-o(1)$ and $7a/30+o(1)$, so Four Factors
(4) gives saving at least
$$
      \min(\rho/3,\rho-7a/60)-o(1)>t_0+10\eta
$$
using $\pi\le.2a-990\eta$. This gives (7) there and
the asserted count follows by the same absorption.
The sixth power of the maximum then costs at most
$X^{o(1)}$ per coset after summing bands.
Dividing by the cardinality $Q^2 X^{o(1)}$ proves (15).

As in (12) the exponent of the
first contribution to the normalized square is at most
$$
        \max(.2+.6G-j'/m,\ .4a-z)+o(1)<-3\eta
$$
by the depth range and (14). For the other contribution it
is at most
$$
       -t_0+2\alpha-(a-\pi)+o(1)=-8\eta+o(1).
$$
This pays for all splits and expansions.

## 9. The scaled partition in the remaining range

For $j'/m\ge 7/30+17G/30$ write
$X_*=X^a$. In this section and §10 use $J,J'$ for
local scaled depth parameters, unrelated to the
logarithmic conductor. We have
$$
      j'/m=.8G+a J',\qquad 7/30\le J'\le J=.25
$$
up to $o(1)$. Thus
$$
    Q=2^{j'}=X^{.8G}X_*^{J'+o(1)},\qquad
    HQ/\tau=X_*^{.2+J'+o(1)} .
$$
Measure all following exponents in base $X_*$.
The small-part bound may be taken as $X_*^\eta$ and we
have discarded the bands within $1000\eta$ of $.1,.15,.2$.
Section 7 uses sufficiently narrow bins so that every subproduct above
the tiny cutoff has exponent error below $\eta$.
These changes to the common set are made for all depths.

Use Four Factors §2 with $G$ there set to zero and
$\alpha=.45+10\eta,\ \beta=.55-10\eta$.
There are at most nine primes above $X_*^{.1}$
(large). Call the remaining primes above $X^\epsilon$
medium. All the large and medium primes are below $X_*^{.2-1000\eta}$ by the
smooth cutoff and band. Ordinary rank follows by §7 if
any subset of large and medium primes meets
the required lower-endpoint sum interval $[\alpha,\beta]$.
Otherwise the subset connectivity proof of Four Factors §2
still holds but we retain $n=5$ alongside $n=7,9$.
For $n=6$, the three smallest primes have sum at most
$.5+o(1)$, so this case is still impossible. In all
remaining cases the same argument forces all subsets
of $k=(n-1)/2$ large primes and any medium ones below
$\alpha$, and all subsets of $k+1$ above $\beta$.

For $n=7,9$ apply Four Factors §§3–6 in base $X_*$.
To detail the scaling, keep the original modulus $Q$.
Whenever the local large-values proof there uses cutoff
$X^{J-\delta}$ to bound both quotient conductors with
coset index at most $X^{2\delta+o(1)}$, here use
$X_*^{J-\delta}$ and index at most
$X^{1.6G} X_*^{2\delta+o(1)}$. Thus the first term
of (9) there becomes $X_*^{.026-2J'+o(1)}$ inside
the parentheses. The other terms scale unchanged as
$\tau/(HQ)=X_*^{-.2-J'+o(1)}$.
This gives precisely the same final power since
$J'\ge7/30>8/35$, using (12) for the new
kernel and §7 for the collision labels.

## 10. Five large primes

When $n=5$, take $D$ to be the two largest primes
in bin order and all medium ones. Write
$$
        W=D F,\qquad F=p_1 p_2 p_3 b_0
$$
with the three other large primes and small part
$b_0\le X_*^\eta$. Let $D_0,F_0,P_i,B_i=F_0/P_i$
be the respective dyadic scales as in Four Factors §2.
Write $z=\log_{X_*}D_0$, $\pi_i=\log_{X_*}P_i$,
$\Sigma=\sum_i\pi_i$. The partition gives
$$
 \begin{gathered}
     .1+990\eta\le\pi_i\le.2-990\eta,\qquad
       z,\log_{X_*} B_i\le.45+12\eta,\\
     1-2\eta\le z+\Sigma\le1+o(1),\qquad
             z\ge.4+2900\eta .                                  \tag{16}
 \end{gathered}
$$
Indeed $B_i$ contains two large primes and the small
part. The last bound uses $\Sigma\le.6-2970\eta$.

In Four Factors §5 keep three sums and the cofactor
sum. When $|Z_i|\le X_*^{-\sigma_i^*}$,
$\sigma_i^*=(\pi_i-.1)/2+20\eta$, its mean-square
bound works as written, using (16) in the normalization
of §6 there. The normalized square then saves at least
$X_*^{15\eta}$ in the denominator.

Otherwise fix dyadic bands
$|Z_i|\asymp X_*^{-\sigma_i}$, $0\le\sigma_i\le\sigma_i^*$
as there. Put $S=\sum_i\sigma_i$. At each fixed odd
character and real twist we need to bound the number
of dyadic character pairs in this joint band.

### Completion in the Gram domain

Fix $i$ and abbreviate $\rho=\pi_i$, $\sigma=\sigma_i$,
$P=P_i$. Define
$$
       \kappa=1.5\rho-2\sigma-10\eta
                     \ge .5\rho+.1-50\eta>\rho.
$$
We claim the number of pairs is at most
$$
 X^{1.6G} X_*^{\,4\sigma+2(J'-\kappa)_+
                         +\mathbf1_{\kappa<J'}(\kappa-\rho)+o(1)}.
                                                               \tag{17}
$$
As in Four Factors §4 this is uniform for the bounded
weight at the marked interval. In particular no distribution
of primes is used in this estimate.

#### If $\kappa\ge J'$

Use the proof of Four Factors §4 with coset cap
$X_*^{J'}$ and index at most $X^{1.6G+o(1)}$.
For distinct blocks at local modulus $X_*^{\rho+o(1)}$
the quotient has effective exponent between $\rho-o(1)$
and $J'+o(1)$. The direct estimate (4) of Four Factors saves at
least $\min(\rho/3,\rho-J'/2)-o(1)>2\sigma+5\eta$.
Indeed $2\sigma\le 1.5\rho-J'-10\eta$ and
$J'\ge7/30\ge7\rho/6$. Thus the mixed fourth moment
proves (17) as written.

#### If $\kappa<J'$

Put $L=2^{\lfloor\kappa\log_2 X_*\rfloor}$ and
$q=2^{\lfloor\rho\log_2 X_*\rfloor}$.
Use the cosets of the character pairs factoring through
$L$ in both coordinates, of index at most
$X^{1.6G}X_*^{2(J'-\kappa)+o(1)}$. In one coset absorb
a representative in the bounded coefficient sequence $c$
on odd $u$ with $1+2^b u\in[P,2P)$. Denote the vectors
of Four Factors §4 by
$$
         T_\xi(u)=\chi_1(1+2^b u)\chi_2(u).
$$
Now **extend** the domain to every odd residue modulo $L$,
extending $c$ by zero while keeping the normalization
$P^{-1}\sum_u$. This is possible since the original
interval has length at most $P<L$. For these vectors
both characters are taken modulo $L$ after removing
the coset representative.

Group into blocks according to quotient conductors
dividing $q$ in both coordinates. Between different
blocks a quotient has effective conductor $2^K$ with
$K\ge\log_2 q-o(m)$. By a complete-period estimate,
$$
  |\langle T_\xi,T_{\xi'}\rangle|
        \ll (L/P)2^{-K/2}
        \le X_*^{\kappa-1.5\rho+o(1)}
        =o(X_*^{-2\sigma}).
$$
Indeed use the dyadic expansion of Four Factors §3 on
the full period with shifts by multiples of
$2^{\lceil K/2\rceil+1}$, still within the complete
residue sum. The required derivative congruence to
depth $\lfloor K/2\rfloor-1$ is
$A_1/(1+2^b u)+A_2/u\equiv0$, at least one coefficient
odd. Clearing denominators gives at most one residue
class, as $A_1$ even makes the numerator odd and
$A_1$ odd gives odd slope.

Within each block the mixed fourth moment (8) of Four
Factors is now bounded by
$$
                        X_*^{o(1)}L/P .
$$
To check this, take $f$ arbitrary of norm one on the
**extended** interval and absorb a representative as
usual. Orthogonality bounds the sum by $q^2/P^4$ times
the sum of $|f(v)f(v')|$ on collisions as there,
with $u,u'$ still restricted to the support interval
of $c$, but $v,v'$ ranging over all odd residues modulo
$L$. By symmetry bound the sum using $|f(v)|^2$.
For fixed $v$ the count of choices of $u,u'$ is
$O(2^b q\ln q)$ as before, since each residue occurs
$O(1)$ times in the small interval and the collision
condition implies $(u'-u)(u'-v)\equiv0\bmod 2^{-b}q$.
For each such choice $v'$ is fixed modulo $q$, giving
at most $L/q$ choices in the enlarged domain.
Now use $\sum_v |f(v)|^2=P$ to get the claimed bound.

The proof of the large-values inequality in Four
Factors §4 uses $\|c\|_2\ll1$, unchanged by extension.
Its block-diagonal term thus costs $X_*^{o(1)}L/P$
times the fourth-power total, with the off-block term
absorbed by the preceding complete-period bound.
We obtain $O(X_*^{4\sigma+\kappa-\rho+o(1)})$ pairs in
the coset. This proves (17).

### Balancing the three marks

The sum of squared products over the joint band
is bounded, using (17) for any mark, by
$$
         X^{1.6G}X_*^{2L_*+o(1)},\qquad L_*=\min_i L_i,
$$
where
$$
 L_i=\begin{cases}
 J'-1.25\pi_i+3\sigma_i-S+5\eta,
           &\kappa_i<J',\\
 2\sigma_i-S,&\kappa_i\ge J',
 \end{cases}
 \qquad\kappa_i=1.5\pi_i-2\sigma_i-10\eta .
$$
Dividing by $Q^2 X^{o(1)}$ and normalizing as in
Four Factors §6 leaves the exponent, in base $X_*$,
$$
        2L_*+\max(.2-J',.4-z)+o(1).
$$

For the second alternative use $J'\le .25$ in the
first line for $L_i$. This also bounds the second
line since $1.25\pi_i\le.25$. Thus by averaging
over the three marks,
$$
   L_*\le .25-5\Sigma/12+5\eta
         \le .25-5(1-z)/12+6\eta
         <(z-.4)/2-100\eta
$$
by (16).

For the first alternative, if for any $i$ we have
$\sigma_i<1.25\pi_i-J'$ and $\kappa_i\ge J'$,
then
$$
   L_*\le\sigma_i<.25-J'-1200\eta
                      \le (J'-.2)/2-1200\eta
$$
since $J'\ge7/30$. Otherwise the first line for $L_i$
bounds both cases directly, so
$$
      L_*\le J'-5\Sigma/12+5\eta
                  <(J'-.2)/2-.003
$$
by $\Sigma\ge.55-14\eta$ and $J'\le.25$.
Both alternatives therefore save a fixed power.

All dyadic subdivisions, valuation splits, color and
bin choices and rational twist costs are subpower.
This completes the common bounds of §2 and hence (2).

## 11. Joint adaptive ordinary words

In (2) the observer may also query ordinary bits of $V$
strictly below $j$ within the same total budget.
Indeed on each fixed path expand the ordinary tests in
additive frequencies as in Odd Numerators §11. Their product
with $e(lV/2^j)$ keeps the denominator $2^j$ and numerator
odd. The Fourier cost is $X^{o(1)}$ as before. In §2 the
low-logarithm averaging is performed with the ordinary
coordinate held fixed, so it still separates a bounded
low test with subpower ordinary path cost and the same
$X^{\kappa+o(1)}$ additional cost for the first
$\lfloor\kappa m\rfloor$ logarithmic digits.

Here is a version with no distinguished digit. Choose any
cut $j_0$ with $\delta m\le j_0\le(.25+.55G)m$ and
allow $o(m)$ adaptive probes in all, given the record,
valuation and sign. Permit ordinary probes of distinct
digits of $V$ anywhere in $[j_0,(.25+.55G)m]$, and
logarithmic probes of $L(V)$ through $j_0+o(m)$.
Then the joint data
and transcript law is within $o(1)$ in total variation
of that obtained by replacing **only the ordinary probes**
by independent fair answers. All logarithmic answers
remain actual in this replacement.

To prove this, subtract the average over the fair ordinary
digits from a bounded transcript test at each value of the
record and remaining data, with the logarithmic coordinate
held fixed. At each fixed path expand the gate products in
both coordinates. The constant additive terms cancel,
since averaging ordinary bits is precisely averaging a
uniform residue with all these positions. Each surviving
additive frequency reduces to an odd numerator at a
queried ordinary position $j$. For that path (3) holds
after subtracting the low logarithmic average, now taking
$J=k+2$ at a logarithmic position $k$ from the same path.
Use the proof of §2 with both bounded subtractions, choosing
$\kappa$ sufficiently small for the same uniform power in
the low contribution at all ordinary depths. The high
contribution uses (4), whose common selection and power
also hold over all these parameters and paths. Thus the
record expansion and the subpower path costs on the
retained sets are harmless. The discarded rows are paid
on the bounded centered test. This proves the assertion.

## 12. A conditional Gram estimate with the original omission

Use [Slot Rank §1](paired-intact-slot-rank.md#1-a-slot-and-the-complementary-list)
with either reference and any of the four remote columns,
taking the slot depth $j$ in the range of (2).
Write $V_j=\sigma 2^{-j}V(z)$ with the original sign.
Choose $Z,Z'$ independently from the two genuine comparisons
$$
          A=D_L^t(2r_{\rm row})-D_m^t(i),\qquad
          Y=D_\infty^t(2r_{\rm row})-D_\infty^t(i).
$$
Let $\ln m=o(J_*)$, $J_*=o(\sqrt m)$.
Add to the record the omission data of Slot Rank §7 through
$2^{J_*}$, which meets our budget since at most $100J_*$
forms are needed per prime, for logarithmic cost
$O(J_*^2)=o(m)$. Let $\mathcal T$ be the enlarged
transcript of (2), allowing the ordinary probes strictly
below $j$ as in §11.

Uniformly at all starts, for any odd $|l|\le2^{J_*/4}$,
$$
 \boxed{\displaystyle
 \mathbb E\left[
   |\mathbb E[e(lZ)\mid\mathcal T]|^2+
   |\mathbb E[e(l(Z'-V_j))\mid\mathcal T]|^2
           \right]\le 1+o(1).}                                 \tag{18}
$$
Indeed the record determines $e(l(Z-Z'))$ to $o(1)$
by the omitted-angle estimate of Slot Rank §7.
Thus (2) and duality give
$$
      \mathbb E\left|\mathbb E[e(l(Z-Z'+V_j))\mid
                                      \mathcal T]\right|=o(1).
$$
At each transcript use the Gram bound for the two
conditional unit vectors in (18) against the constant
one, with largest eigenvalue one plus the absolute
conditional inner product. Averaging proves (18).

In particular, if $Y$ is integral throughout the rows,
take $Z=Y$ and $l=1$. Then both single-address deletions
have conditional means tending to zero in mean square,
even with the true logarithmic digits from the deleted
input in the transcript. This leaves open cancellation
for the comparison with that input restored.
