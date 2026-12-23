# Harmonics of the forward prime record at the true length

Use the [prime-fork notation](prime_forks.md) with
$L=\ln X$, $B=\ln L$, $r=\lceil\log_2(XB)\rceil$, $M=2^{r+1}$,
$J=[2.4X,2.7X]$, $e(x)=\exp(2\pi i x)$.
Let $\mathcal P$ be **all** primes $p$ with $p+r\in J$ and write
$P=|\mathcal P|$. Set
$$
 s_n=\sum_{j\ge1}2^{-j}a_{n+j},\qquad a_i=\varphi(i)/2,\qquad
 F(p)=\sum_{j=1}^r 2^{r-j}a_{p+j}\pmod M .
$$
For an integer function $1\le f(i)\le i$ agreeing with $\varphi$ at primes
and modulo four everywhere, write $S_f=\sum_{i\ge1}2^{-i}f(i)$
and use superscript $f$ for the corresponding tails and records.
In particular $S=S_\varphi$. For odd integers $t$ put
$$
    C_f(t)=\frac1P\sum_{p\in\mathcal P}\chi_4(p)e(tF^f(p)/M).
$$

Two bounds concern the full word, including its top bit.

* **Necessary resonances.** If $S$ is rational then for some fixed
  odd $Q$, every sufficiently large $X$ has
  $$
        \sum_{1\le t\le B,\ t\ \mathrm{odd}} |C_\varphi(t)|^2
                \gg_Q B.                                        \tag{1}
  $$
  Hence $o(B)$ along unbounded scales suffices for irrationality.
  This criterion uses only $O(B)$ harmonics. It does not itself
  produce a cross-class matching pair.
* **Obstruction for subranges and exceptional frequencies.** Put
  $U=L^{1/3}/B$. At each sufficiently large scale there exists an
  $f=f_X$ satisfying $\varphi(n)\le f(n)\le n$ with rational $S_f$
  whose odd denominator part $Q$ is a power of three in $(B/12,B/4]$.
  It has **no** prime-fork cross-class match, yet
  $$
           |C_f(t)|\ll e^{-cU}\qquad
     (1\le t\le e^U,\quad t\ \mathrm{odd},\quad Q/9\nmid t) .    \tag{2}
  $$
  Thus every odd $t<B/108$ is covered. The exceptional frequencies
  in the whole range have proportion $O(1/B)$. For this sequence
  of comparisons the left side of (1) is $\asymp1$.
  The function agrees with $\varphi$ up through $2.3X$, at every
  prime power, and modulo four everywhere. It preserves all
  multiplicative prime laws through a cutoff tending to infinity,
  and **all** records $F(p)$ modulo $2^{\lfloor\log_2 X\rfloor-
  \lceil8U\rceil}$. The construction depends on $X$, so (2)
  gives no counterexample to (1) for a fixed rational sequence.

Both conclusions persist for the filtered prime population in
[the prime-fork test](prime_forks.md#2-exactly-what-is-left-to-prove),
replacing the error in (2) by $o(1)$ due to the $o(P)$ removed primes.
The filter itself agrees for both arrays because it uses only low bits.

## 1. The necessary lower bound

For every prime under consideration,
$$
       F^f(p)/M\equiv s_p^f/2-s_{p+r}^f/M
              \equiv 2^{p-2}S_f-a_p/2-s_{p+r}^f/M\pmod1.
$$
The second congruence holds because $f(p)=\varphi(p)$, because
$f(p-1)$ is even, and because the earlier terms have integral
multipliers. As $(-1)^{a_p}=\chi_4(p)$, for odd $t$ this gives
$$
     \chi_4(p)e(tF^f(p)/M)=e(t2^{p-2}S_f)e(-t s_{p+r}^f/M).     \tag{3}
$$
For fixed rational $S$ take its odd denominator part $Q$. On every
odd multiple $t$ of $Q$ in $[1,B/10]$ the first factor is one
for large $X$. Since $s_{p+r}\le1.35X+1$ and $M\ge2XB$,
the real part of the second factor exceeds $1/2$. There are
$\gg_Q B$ such multiples, proving (1).

## 2. Cancellation from the high digits of a prime modulo powers of three

Here is a lemma for the **true** tails, independent of any hypothesis
on $S$. Suppose $Q=3^\nu\le B$ with $\nu\ge3$, $3\nmid A$ and
$(Q/9)\nmid t$. For $p\equiv a\bmod12$ with $(a,12)=1$ set
$w(p)=e(tA2^p/Q)$. Uniformly for $|u|\le e^U$,
$$
 \frac1P\left|\sum_{p\in\mathcal P,\ p\equiv a\bmod12}
              w(p)e(u s_{p+r}/X)\right|\ll e^{-cU}.             \tag{4}
$$
The integer $A$ can absorb arbitrary powers of two or their inverses
modulo $Q$. The same proof works with any nonnegative shift $r$
of size $O(L)$ and the corresponding interval of starts.

Write $D=4\cdot3^{\nu-1}$. On the lifts of $a\bmod12$ to $D$ the
values $2^p\bmod Q$ run over the full coset of $2^a\bmod9$.
Indeed $v_3(2^{12}-1)=2$, and cubing a number congruent to 1
modulo 3 increases the valuation of its difference from 1 by one.
Thus $2^{12}$ has order $3^{\nu-2}$ modulo $Q$. The sum of $w$
over these lifts is zero. Moreover every real Dirichlet character
modulo $Dd$ with $(d,6)=1$ is constant on these lifts when the
class modulo $d$ is fixed. Its restriction to the kernel of
reduction from the units modulo $3^{\nu-1}$ to those modulo 3
is trivial because this kernel has odd order.

For $d$ coprime to 6 with $\ln d\le C U^2\ln U$ for a fixed $C$,
any reduced class $b\bmod d$ and subinterval $I$ of $J-r$, we get
$$
 \left|\sum_{p\in I,\ p\equiv a\bmod12,\ p\equiv b\bmod d}
                    w(p)\ln p\right|
       \ll_C \frac{X}{\varphi(d)}\exp(-c_C U B^2).              \tag{5}
$$
Apply [Thorner–Zaman, Corollary 1.4 and Remark 1.5](https://arxiv.org/pdf/2108.10878v2#page=3)
at each endpoint with modulus $Dd$. Here $(Dd)^{12}\le2X$ eventually,
and the two error exponents are at least a constant times
$\min(L/\ln(Dd),L^{3/5}/B^{1/5})\gg_C U B^2$.
Both the principal and possible exceptional real-character terms
cancel on summing over the lifts. There are at most $\varphi(D)$
lifts. The same estimate holds for open or closed endpoints since
individual weights are $O(L)$ and $Dd=X^{o(1)}$.

To pass to the tail, keep $H=\lceil8U\rceil$ future entries
and only primes $\ell\le y=e^{6U}$ in their factors
$\varphi(n)/n=\prod_{\ell\mid n}(1-1/\ell)$.
The change in the phase is $O(e^U(2^{-H}+L/y))=O(e^{-3U})$
since each argument has $O(L)$ distinct prime factors. At 2 and
3 the divisibility conditions are fixed by $a$. For $3<\ell\le y$
call the prime a hit if it divides some $p+r+j$ with $1\le j\le H$.
Its residue record is $p\bmod\ell$, with at most $H$ choices
for a hit, even if several shifts are hit. All are units since
$p>y$.

For each subset $S$ of the hits let $V_S(p)$ be the truncated
exponential using the factors from $S$ in addition to 2 and 3.
On prescribed residue records for $S$, this is the restriction
of an exponential with affine real phase of slope $O(e^U/X)$.
For the full hit set $R_p$, expand
$$
     V_{R_p}(p)=\sum_{S\subset R_p}\Delta_S(p),\qquad
     \Delta_S(p)=\sum_{T\subset S}(-1)^{|S|-|T|} V_T(p).
$$
Truncate at $m=\lceil C_1 H\ln U\rceil$ hits with a sufficiently
large absolute $C_1$. For $n=|R_p|>m$, the error is at most
$2\cdot 3^{m+1}\binom{n}{m+1}$ by bounding each $|\Delta_S|$
by $2^{|S|}$ and using
$\binom nj\le\binom n{m+1}\binom{m+1}j$ for $j\le m$.
For $n\le m$ there is no error. Averaging over primes in the
whole window, and even counting all integers for the numerator,
$$
    \mathbb E\binom{|R_p|}{m+1}
       \ll L\frac{(H\sum_{\ell\le y}1/\ell)^{m+1}}{(m+1)!}.
$$
Indeed each specified tuple of hits of product $d$ gives at most
$H^{m+1}$ classes with $O(X/d)$ integers per class, since
$d\le y^{m+1}=X^{o(1)}$. The prime count in the denominator is
$\asymp X/L$. By Mertens' bound the prime reciprocal sum is
$O(\ln U)$, so taking $C_1$ large makes the average error
$O(e^{-U})$ even with the factor $2\cdot 3^{m+1}$.

For the retained terms use (5) with $d=\prod_{\ell\in S}\ell$.
Partial summation with $\Delta_S(p)/\ln p$ costs
$O(2^{|S|}e^U/L)$ by the affine phase bound on each hit pattern.
Summing over those patterns and all retained subsets and dividing
by $P$, the total is bounded by
$$
  \ll e^{U-c_C U B^2}
       \prod_{3<\ell\le y}\left(1+\frac{2H}{\ell-1}\right)
     \le \exp(U-c_C U B^2+O(H\ln U)).
$$
This proves (4).

## 3. A comparison without a cross-class match

Take $Q$ to be the largest power of three at most $B/4$,
$j=\lfloor\log_2 X\rfloor$ and $h=\lceil8U\rceil$.
Use the [single-scale comparison](../../near-full.md#4-a-growing-number-of-exact-laws-at-any-single-scale),
with the following two minor changes.

* The scale need not be dyadic. Use $2^{j-h+1}$ for the
  coefficient digit unit and keep the same progression spacing
  and threshold $2.3X$. All the size inequalities there still hold
  since $2^j\le X$.
* Use $D_*=A/(2^b Q)$ in the greedy construction, where $b$ is
  the first rough argument above $2.3X$ in that construction.
  It satisfies $b\le2.31X$. We can require $3\nmid A$ since
  the interval for $D_*$ has length at least $2^{j-h+1-b}$,
  much larger than the spacing $1/(2^b Q)$.

The resulting $f$ has $S_f=D_*$ with all the claimed coefficient
and low-word properties. In $[1,4X]$ its entries differ from
$\varphi$ by $O(X2^{-3h/4})$, so
$$
    \sup_{n\in J}|s_n^f-s_n|/X\ll 2^{-3h/4}+2^{-X}.
$$
Here the terms beyond $4X$ are bounded using $f(i)\le i$.
For $p\in\mathcal P$ we have $p-2\ge b$ for large $X$.
Consequently the first factor on the right in (3) is
$e(tA'2^p/Q)$ with $A'\equiv A2^{-2-b}\bmod Q$. Replace the
tail in the other factor by the original one with error
$O(e^U 2^{-3h/4}+e^U2^{-X})=O(e^{-2U})$, and use (4) with
$u=-tX/M$ in each of the four classes. This gives (2).
Only $O(1)$ excluded frequencies occur up through $B$, so the sum
in (1) is $O(1)$ for $f_X$. At $t=Q$ the first factor in (3)
is one and $0<Qs_{p+r}^f/M<0.18$ for all large $X$, giving
a positive constant lower bound as well. The same conclusion
survives the prime filter since the per-frequency change is
$O(B^{-38})$ by the per-shift bound in the prime-fork note and
the union over $O(B)$ shifts.

Finally, multiplying the forward congruence by $Q$ gives
$$
        Q F^f(p)\equiv -2^r Q a_p-Qs_{p+r}^f\pmod M .
$$
The tails after multiplication are integers since the indices
exceed $b+1$. A cross-class equality would give two such tails
differing by $M/2$ modulo $M$, impossible since both are positive
and at most $Q(1.35X+1)<2^r$. This proves the obstruction.

For comparison the same argument in Section 2 applies directly
if the **actual** $S$ has odd denominator part a fixed $3^\nu$,
$\nu\ge3$. In this case (2) holds for $C_\varphi$ with this
fixed $Q$, alongside the necessary resonances in (1).
No assumption of independence of consecutive totients is used.
