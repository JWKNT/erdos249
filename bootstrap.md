# From few heavy left labels to a quantitative bound

Use [the three-color proposition](colors.md) with the endpoint family
$$
   e=bp,\qquad b\in\{1,2,3,6\},\quad p\text{ prime},\qquad
                      2.002K<e<2.998K .
$$
As there, $a_e=\varphi(e)/2$, so
$2a_e=q_b(p-1)$ with $q_1=q_2=1$ and $q_3=q_6=2$.
Allow a bounded number of forbidden columns and count endpoints
whose two columns are allowed. Let $\mathcal C$ be those of color
$C$, meaning the left label is heavy among all allowed columns.
Write
$$
       m=|\mathcal C|,\qquad L=\ln K,\qquad
       H=\exp(\sigma L^{1/9}),\qquad Q=\exp(L^{1/40}).
$$

**Proposition.** Fix an integer $|z|\le0.99K$ and suppose the
nine-column adjustment fails as in [the color argument](colors.md).
For some constant $\eta>0$ and all large $K$,
$$
                    m<K/H^{9/10}\qquad\text{or}\qquad
                    m\ge\eta K/L .                         \tag{1}
$$
In particular a qualitative estimate $m=o(K/L)$ along a
sequence of failures implies $m=o(K/Q)$ there since
$H^{9/10}/Q\to\infty$. The argument only needs that outside
$O(K^2/H)$ exceptions, every signed triangle representing $z$
through a vertex in $\mathcal C$ has another vertex in
$\mathcal C$. It does not prove the qualitative estimate.

## 1. Completing one fixed vertex

We may take $z\ge0$ by reversing all signs. For $x\in\mathcal C$
put $r=|a_x-z|$, so $0\le r\le1.5K$. We will represent $r$ by
two further endpoint values. The ranges for $q_b p/(2K)$ are
$$
 \begin{aligned}
 B&=(1.001,1.499) &&(b=1),\\
 A&=(0.5005,0.7495) &&(b=2),\\
 J_3&=(2.002/3,2.998/3) &&(b=3),\\
 J_6&=(2.002/6,2.998/6) &&(b=6).
 \end{aligned}
$$
The open intervals
$$
                    B-B,\quad B-A,\quad A+J_6,\quad A+J_3
$$
cover $[0,1.5]$. Thus one choice contains $r/K$ with a fixed
positive margin, uniformly by compactness. The first added
endpoint has multiplier $q_b=1$. Writing $q=1$ or $2$ for the
second multiplier, the required prime equation is
$$
            p_1+\epsilon q p_2=h,\qquad
            h=2r+1+\epsilon q,\qquad \epsilon=\pm1 .        \tag{2}
$$
Here $h\equiv1+q\bmod2$. If $I,J$ are the corresponding prime
intervals, the margin ensures $|I\cap(h-\epsilon q J)|\gg K$,
including the bounded shifts from the subtracted ones.
The map $x\mapsto h$ has bounded multiplicity for each choice,
since the family has bounded multiplicity per integer $a_x$.
Use the two new terms with their signs in (2) if $a_x\le z$,
or with both signs reversed otherwise, to get a triangle
representing $z$.

We use the following estimates, proved in Section 3. For the
fixed intervals and either coefficient in (2), among the
$|h|=O(K)$ with the indicated parity and overlap,

* except for $O(K/L^{250})$ values, there are $\gg K/L^2$
  prime pairs,
* for $L^{10000}\le R\le H^{90}$, except for $O(K R^{-1/40})$
  values, there are $\gg K R^{-1/1000}$ prime pairs.

We can always include $h=0$ among the exceptions. Removing a
bounded number of forbidden endpoints costs $O(1)$ pairs per
$x$, because either prime determines the other. Over all $x$
the triples with any pair of overlapping columns cost $O(K)$
by bounded multiplicity, as in [the color argument](colors.md).
We include these losses in the $O(K^2/H)$ exceptional triples.

First suppose $K/H^{9/10}\le m<K/L^{100}$. Set $R=(K/m)^{100}$.
The second estimate loses
$$
                  O(K R^{-1/40})=O(m(m/K)^{3/2})=o(m)
$$
vertices. Summing over the others gives
$$
                   \gg m K(m/K)^{1/10}                     \tag{3}
$$
triangles, even after losing the exceptional triples since
$mK(m/K)^{1/10}\ge K^2/H^{99/100}$. Every such triangle has a second
vertex in $\mathcal C$. Two specified vertices determine the
third up to bounded multiplicity, giving $O(m^2)$ triangles.
This contradicts (3), which exceeds $m^2$ by an unbounded
factor.

## 2. A fourth moment for the larger range

Now let $m\ge K/L^{100}$. The first estimate loses $o(m)$
vertices and gives $\gg mK/L^2$ triangles even after the
exceptional losses. As above each has a second vertex in
$\mathcal C$. Retain a fixed positive fraction by fixing the
second such role, all endpoint types and all signs. Call the
first two roles $x,y$, the remaining role $u$. Denote the
sets of primes furnishing the first two roles in color $C$
by $P_x,P_y$, both of cardinality at most $m$.

Join $p\in P_x$ to $s\in P_y$ if their triangle can be completed
by a prime in the third interval. The completion is unique, so
the edge count $E$ satisfies
$$
                        E\gg mK/L^2 .                       \tag{4}
$$
Let $r(p,p')$ count common prime neighbors with *all* primes
allowed in the $y$ interval. For primes $p,p'$ ranging over
the whole $x$ interval we claim
$$
                     \sum_{p,p'} r(p,p')^4\ll K^6/L^{14}.  \tag{5}
$$
Indeed use the six free odd primes $p_i=2v_i+1$ for $i=1,2$
and $s_j=2w_j+1$ for $1\le j\le4$. The eight completion primes
are the affine forms
$$
    1+\frac{2\epsilon_u}{q_u}
           (z-\epsilon_x q_x v_i-\epsilon_y q_y w_j),
             \qquad i=1,2,\quad j=1,\ldots,4 ,
$$
where $q_x,q_y,q_u$ denote the multipliers of the three roles.
These forms are integral also for $q_u=2$. Configurations with
coincident prime values need no separate estimate.

Apply [Green and Tao, Corollary 1.7](https://arxiv.org/pdf/math/0606088#page=10)
to the fourteen forms restricted to their prime intervals in
a box of side $O(K)$. The domain is convex, every prime is
$\asymp K$, the linear coefficients are bounded and the
constant terms are $O(K)$. The complexity is at most one.
For an edge form on $(v_i,w_j)$ split the others according
to whether they involve $v_i$. The first class misses $w_j$,
the second misses $v_i$. For a singleton target on one variable,
the other forms involving it are edge forms with distinct
other variables, so cannot span that singleton. The remaining
forms do not involve the target variable. All linear parts are
pairwise nonproportional, so the large-prime local factors are
$1+O(\ell^{-2})$ uniformly. The local product is bounded above,
and the weighted count is $O(K^6)$. Dividing by the minimum
weight $\gg L^{14}$ on prime solutions proves (5).

Cauchy–Schwarz over $P_y$, then Hölder over $P_x^2$, give
$$
  E^2\le m\sum_{p,p'\in P_x} r(p,p')
          \ll m^{5/2} (K^6/L^{14})^{1/4}.
$$
Thus $E\ll m^{5/4}(K/L)^{3/4}/L$. Comparing with (4) gives
$m\gg K/L$, completing (1).

## 3. Prime pairs with multiplier one or two

We give the details of the changes to
[the prime-difference argument](shifts.md#3-differences-of-primes-on-proportional-intervals).
Take $L^{10000}\le R\le H^{90}$ and use
$|\alpha-a/b|\le R/K$ for reduced $a/b$ with $b\le R$ as
major arcs. The arcs are disjoint for large $K$. Write
$e(t)=\exp(2\pi i t)$ and
$$
 S_V(\alpha)=\sum_{p\in V} w(p)(\ln p)e(\alpha p),\qquad
 U_V(t)=\int_V e(tx)\,dx\qquad(V=I,J).
$$
We estimate the Fourier coefficients of
$S_I(\alpha)S_J(\epsilon q\alpha)$.

### 3.1. Progressions and weights

For the first estimate in Section 1 take $R=L^{10000}$
and $w=1$. Use the [Siegel–Walfisz theorem](https://kskedlaya.org/ant/chapter-11.html)
(Theorem 11.5) on reduced classes through $R^2$ with error
$O(K R^{-100})$ at all $x\asymp K$. Prime powers contribute
$O(\sqrt K L^2)$ and may be omitted.

For the second estimate use
[the exceptional character argument](shifts.md#31-the-one-possible-exceptional-character)
with $R$ in place of its $Q$. There is at most one primitive
character $\chi$ of conductor $D\le R^2$ having a real zero
$\beta\ge1-1/(70\ln R)$. If present it is real. For every
$b\le R^2$, reduced $a\bmod b$ and $x\asymp K$,
$$
 \sum_{\substack{p\le x\\p\equiv a\bmod b}}\ln p
   =\frac{x-\mathbf1_{D\mid b}\chi(a)x^\beta/\beta}{\varphi(b)}
                      +O(K R^{-100}) .                    \tag{6}
$$
Omit the second term if there is no such character. The proof
there is uniform here since $\ln R=O(L^{1/9})$. In particular
the zero-free bound at modulus $\le R^4$ ensures uniqueness,
and [Thorner and Zaman, Theorem 1.1 and (1.7)](https://arxiv.org/pdf/2108.10878v2#page=1)
apply with main term $K^{1-o(1)}$. Their error saves
$\exp(-\Omega(L^{3/5}/(\ln L)^{1/5}))$, and any other secondary
term saves $\exp(-\Omega(L/\ln R))$.

For $D\le R^{1/10}$ take $w(p)=(1-\chi(p)p^{\beta-1})^{-1}$.
Otherwise use $w=1$. By [Siegel's theorem, Theorem 11.3](https://kskedlaya.org/ant/chapter-11.html)
we have $1-\beta\gg D^{-1/1000}$ and hence
$$
                         0<w(p)\ll R^{1/10000} .
$$
The implied constants in these applications may be ineffective.
On either character sign the weight as a function of $p$ is
monotone with total variation $O(R^{1/10000})$.

### 3.2. Major and minor arcs

At $a/b+t$, for $(a,b)=1$, $b\le R$, $|t|\le2R/K$, we have
$$
 S_V(a/b+t)=\frac{\mu(b)}{\varphi(b)}U_V(t)
             +O(K R^{-20})
             +O\left(\mathbf1_{D\mid b}
                \frac{\sqrt D}{\varphi(b)}
                \frac K{1+K|t|}\right).                    \tag{7}
$$
The last error is present only in the second estimate if
$D>R^{1/10}$ exists. For small $D$ use (6) modulo
$[D,b]\le R^2$. The weight exactly cancels the density
$1-\chi(a')x^{\beta-1}$ on each unit class $a'$ of that
modulus. Partial summation costs $O(R^{1+1/10000})$ per class,
and reduction to the units modulo $b$ has equal fibers.
For large $D$ the extra term follows from the Gauss sum bound
$\sqrt D$ in [Section 3.1 of the difference estimate](shifts.md#31-the-one-possible-exceptional-character)
and integration by parts. In the first estimate the same main
term follows directly from Siegel–Walfisz. All primes in our
intervals are larger than these moduli.

On a major arc at $a/b$, put $b'=b/(q,b)$. The second phase
has reduced denominator $b'$ and displacement $\epsilon q t$,
so (7) applies to both. We have $\varphi(b')\ge\varphi(b)/2$
and $D\mid b'$ implies $D\mid b$. Replacing the product there by
$$
     \frac{\mu(b)\mu(b')}{\varphi(b)\varphi(b')}
                       U_I(t)U_J(\epsilon q t)             \tag{8}
$$
costs total squared $L^2$ error over the major arcs at most
$$
 \ll K^3R^{-10}
       +K^3 D^2\sum_{\substack{b\le R\\D\mid b}}\varphi(b)^{-3}
 \ll K^3 R^{-1/15}.
$$
As in (7), the second term is omitted unless $D>R^{1/10}$
occurs in the second estimate. The integral of
$(K/(1+K|t|))^4$ is $O(K^3)$ and there are $\varphi(b)$ arcs
of each denominator. The final bound follows from
$b/\varphi(b)\ll\ln(2b)$.

On the minor arcs [Vaughan's bound, Lemma 3.1](https://people.dmi.unipr.it/alessandro.zaccagnini/psfiles/didattica/circle.pdf#page=11)
gives $S_I(\alpha)\ll K R^{-1/3}$. To detail the weighted case,
write the weights as their half sum at the two signs plus
$\chi(p)$ times their half difference. Expand $\chi$ into
additive characters modulo $D$, costing $\le\sqrt D$ in
absolute coefficient sum by Parseval. For every translated
phase $\alpha+j/D$, Dirichlet approximation through
$\lceil K/R\rceil$ gives denominator $b>R/D$ since otherwise
$\alpha$ would lie on a major arc. Vaughan's estimate for
logarithmically weighted primes up to $x\asymp K$ gives
$$
 O\left((K\sqrt{D/R}+K^{4/5}+K/\sqrt R)L^4\right).
$$
The Fourier cost, the weight variation and $L^4\le R^{1/2500}$
still give the desired bound since $D\le R^{1/10}$ here.
For $w=1$ no translation is needed and the same estimate
works with $D=1$. Finally
$$
    \int_0^1|S_J(\epsilon q\alpha)|^2\,d\alpha
                       \ll K L^2 R^{1/5000}
$$
by periodicity and orthogonality. The minor arcs therefore fit
within the same squared error bound with (8) extended by zero.

### 3.3. Singular series and exceptions

By Bessel's inequality the Fourier coefficients at $h$ agree
with those of (8) up to $O(K R^{-1/60})$, except for
$O(KR^{-1/30})$ integers. Extending the $t$ integrals to
$\mathbb R$ costs $O(K(\ln R)^2/R)$ after summing over
denominators, since $\sum_{b\le R}1/\varphi(b)\ll(\ln R)^2$.
Fourier inversion gives the overlap factor
$|I\cap(h-\epsilon q J)|/q$. It is multiplied by
$$
     \sum_{b\le R}\frac{\mu(b)\mu(b')c_b(h)}
                              {\varphi(b)\varphi(b')},
       \qquad c_b(h)=\sum_{a\bmod b}^* e(ah/b).
$$
Only squarefree $b$ matter. When $q=2$ and $b$ is even,
$\mu(b')=-\mu(b)$ and $\varphi(b')=\varphi(b)$. This sign
cancels $c_2(h)=-1$ since $h$ is odd. When $q=1$ we have
$c_2(h)=1$ since $h$ is even. Thus in both cases the local
factor at two is 2. For $h\ne0$ the completed product is
bounded below by $2\prod_{\ell>2}(1-(\ell-1)^{-2})>0$ over
odd primes $\ell$. The absolute tail summed over
$0<|h|=O(K)$ is $O(KR^{-1+o(1)})$ by the
[squarefree Ramanujan sum estimate](shifts.md#33-recovering-the-counts),
using $|c_b(h)|\le(b,h)$. Another $O(KR^{-1/2})$ exceptional
integers therefore suffice.

The weighted count for every remaining compatible $h$ with
the prescribed overlap is $\gg K$. For $w=1$ this gives
$\gg K/L^2$ prime pairs, with at most $O(KL^{-250})$
exceptions at $R=L^{10000}$. In the second estimate each pair
has weight $O(L^2 R^{1/5000})=O(R^{1/2500})$. We get
$\gg K R^{-1/1000}$ representations outside
$O(KR^{-1/40})$ exceptions as claimed.
