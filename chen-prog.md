# A further progression in Chen's sieve

Put $L=\ln X$, $B=\ln L$. Use the possible exceptional prime
$p_*$ of [the individual Chen estimate](chen-large-uniform.md)
at scale $2X$, with roughness parameter $.09$. Suppose $c,d$
are coprime positive integers of opposite parity with
$\ln(cd)=O(B^7)$ and $p_*\nmid cd$. Let
$$
 1\le m\le X^{1/B^6},\qquad P^+(m)\le X^{1/B^{10}},\qquad
 (m,cd\,a(a+1)p_*)=1,
$$
dropping $p_*$ throughout when absent. In any fixed proportional
interval $I\subset[2X,4X]$, uniformly in the data, there are
$$
 \gg \frac{|I|}{cdmL^2}\,\mathfrak S(cd)
       \prod_{\ell\mid m}\frac{\ell}{\ell-2},
 \qquad
 \mathfrak S(cd)=\prod_{\substack{\ell\mid cd\\\ell>2}}
                              \frac{\ell-1}{\ell-2}
$$
integers $n\in I$ with $n\equiv a\bmod m$, $n=cp$, $n+1=dw$,
$p$ prime and $w$ either prime or a product of two distinct primes
above $X^{.09}$. In the latter case the smaller prime can be required
to be at most $X^{1/2-\delta}$ for a sufficiently small fixed
$\delta>0$. Products indexed by $\ell$ are over primes.

**Proof.** Take $n_0$ modulo $cdm$ satisfying the three congruences
$n_0\equiv0\bmod c$, $n_0\equiv-1\bmod d$ and
$n_0\equiv a\bmod m$. On $n=n_0+cdm t$ the two forms are
$$
 P(t)=dm t+n_0/c,\qquad W(t)=cm t+(n_0+1)/d.
$$
Both are primitive. Their determinant is $m$, and both are constant
units at every prime dividing $m$. Put $x=\lfloor2X/(cdm)\rfloor$.
The parameter interval $J$ has length $|I|/(cdm)\asymp x$, with
the same images $I/c$ and $(I+1)/d$ as before restriction.
Use $(4X+1)/d$ in place of $W(2x)$ for the upper bound in
the switched triple ranges.

Use [the prime and switched estimates](chen-large-uniform.md#2-the-distribution-estimates-in-chens-argument)
with slopes $dm,cm$ and this $x$. For squarefree $r$ coprime to
$cm$, the condition $r\mid W(t)$ places $P(t)$ in one reduced
class modulo $dmr$ by the determinant and primitivity. Otherwise
it gives no solutions. The reversed conditions are identical with
$c,d$ exchanged. Thus the two main densities are
$\varphi(dm)/\varphi(dmr)$ and $\varphi(cm)/\varphi(cmr)$ on the
respective allowed moduli, zero otherwise. The proofs of the
discrepancy bounds use only these reduced classes, the two image
intervals and the individual slopes. Both slopes are $X^{o(1)}$,
have greatest prime factor below $(2X)^{\eta/\ln\ln(2X)}$
and avoid $p_*$. In particular the prime scale is
$\asymp dmx$, the switched product scale is $\asymp cmx$, and
the errors summed through $x^{1/2-\epsilon}$ away from $p_*$
are $O(xL^{-10})$ as there.

In the [local product identity](chen-uniform.md#1-linear-forms-and-local-densities)
use $dm/\varphi(dm)$ and $cm/\varphi(cm)$ as the respective
normalizations. At each $\ell\mid m$ the sieve densities are zero,
so the normalized factor in each product is $\ell/(\ell-1)$.
Relative to the ordinary $(\ell-2)/(\ell-1)$ this gives the
claimed extra factor. All primes of $cdm$ are below every cutoff
in the [sieve calculation](chen-large-uniform.md#3-sieve-with-one-prime-omitted).
The logarithms of the slopes are $o(\ln x)$, so the limiting
numerical margin is unchanged. The exceptional-prime removal in
that calculation also has the extra product, since the upper sieve
has zero forbidden roots at primes of $m$. This proves the bound
before the upper cutoff on the smaller prime.

Finally, if $w=\ell q$ with $X^{1/2-\delta}<\ell<q$, then
$\ell\le\sqrt{(4X+1)/d}$ and $\ell\nmid cdm$. On the one
progression $\ell\mid W(t)$, the forms $P(t),W(t)/\ell$ have
slopes $dm\ell,cm$ and determinant $m$. There are zero forbidden
roots at primes dividing $m$, one at primes dividing $cd\ell$,
and two otherwise. The parameter length $|J|/\ell\gg X^{.49}$
permits the [two-form upper sieve](chen-collision.md#2-the-one-dimensional-sieve)
through a sufficiently small fixed power of $X$, keeping its actual
survival product. This costs
$$
  \ll \frac{|J|}{\ell L^2}\,\mathfrak S(cd)
                     \prod_{r\mid m,\ r\ \mathrm{prime}}\frac r{r-2}
$$
with a uniform constant. The sum of $1/\ell$ in the indicated band
is $O(\delta)+o(1)$ by Mertens, so a sufficiently small fixed
$\delta$ preserves the lower bound.
