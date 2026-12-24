# Denominators after changing the square

Use [the two-axis strip model](rational-strips.md) with either target $F$ and rational input sequences of polynomial growth with fixed common denominator. Let $A_Y$ be the ordinary series at $1/2$ summed over the union of the two strips with at least one axis index at most $Y$. Write $D_Y$ for its reduced denominator. Then
$$
          \frac{Y^4}{\ln^2 Y}\ll\log_2 D_Y\ll\frac{Y^4}{F_0(Y)},
 \qquad F_0(Y)=(\ln Y)^{1-(1+\ln\ln2)/\ln2}(\ln\ln Y)^{3/2}.
$$
All constants may depend on the fixed formula. For one summand we obtain the upper order on both sides, even allowing arbitrary fixed rational filters in [formula (8)](rational-strips.md#4-classification-with-one-summand).

## 1. A contribution forced by two primes

Choose bases $u,v$ (column vectors of sequences) for the two lists of axis functions over $\mathbb Q$. Thus $F=u^T K v$ with a rectangular matrix $K$ of convolution kernels. Since the value vectors of each basis span its coordinate space, the strip conditions imply that every entry of $K,P=Kv,Q=K^Tu$ lies in $\mathcal R$. With $[G](z)=\sum_{n\ge1}G(n)z^n$, we have
$$
 A_Y=\sum_{a\le Y}\big(u(a)^T[P](2^{-a})+[Q](2^{-a})^Tv(a)\big)
       -\sum_{a,b\le Y}u(a)^T[K](2^{-ab})v(b).
$$
The rational functions here have fixed denominators dividing powers of $1-z^M$ for some fixed $M$. This gives the upper bound by the [multiplication table estimate](rectangle-denominators.md#3-the-common-part-of-comparable-rectangles) with side $MY$, allowing also $O(Y^2)$ bits for powers of two and fixed constants.

Apply [specialization (4)](rational-strips.md#2-independent-coordinates) to all these sequences, excluding three. Then $K,P,Q$ are affine in $t$, with $K'=L$ independent of the lift. From $F=u^TKv=1/(1+t)$,
$$
           F''=2(u')^TKv',\qquad F'''=-6(u')^TLv'.
$$
Indeed $F'= (Q')^Tv+u^TP'-u^TLv$, and $Kv''=-2Lv'$, $K^Tu''=-2L^Tu'$. At zero this yields
$$
       \left(\sum_p\alpha_p u(p)\right)^TL
                    \left(\sum_p\alpha_p v(p)\right)=1.
$$
Choose $\gg Y/\ln Y$ disjoint blocks of primes in $(.8Y,Y]$, each with enough primes per reduced residue class to span (3) there, by the [prime number theorem in progressions](https://personal.science.psu.edu/rcv4/personal/Publications/MNTI/15.0_pp_358_396_Primes_in_arithmetic_progressions_II.pdf). For two blocks apply the identity to their separate lifts and to the average of the two tangent vectors on their union. Some cross pair $p,q$ has
$$
                         u(p)^TLv(q)+u(q)^TLv(p)\ne0.
$$
Hence $G=u(p)^TKv(q)+u(q)^TKv(p)$ has infinite support, since its specialization has nonzero slope. This gives $\gg Y^2/\ln^2Y$ different products $j=pq$.

## 2. Counting the surviving bits

For each such $j$ the rational function $[G](1/T)$ has a cyclotomic factor $\Phi_l(T)$ in its reduced denominator, $l\mid M$, since $[G]$ is not a polynomial. After multiplying $A_Y$ by a fixed integer to clear scalar denominators, the numerator in this representation is integral of fixed bounded degree and size $Y^{O(1)}$ (cancel monic factors). Its resultant with $\Phi_l$ is a nonzero integer of size $Y^{O(1)}$ by the determinant formula. By the polynomial Bézout identity this bounds the gcd after evaluation at $T=2^j$.

The [primitive part](mersenne-denominator.md#1-cancellation-at-each-order) $H_{lj}$ divides $\Phi_l(2^j)$, since two has order $lj$ at its primes and no proper divisor of $l$ suffices for $2^j$. No other term contributes those primes to a denominator. Indeed $lj\mid Mab$ forces $pq\mid ab$, so $ab=j>Y^2/2$, with only the two orientations already collected. The single strips have smaller indices. Thus $\varphi(lj)-O(\ln Y)\gg Y^2$ bits survive per product. The orders are distinct since $p,q>M$, giving the claimed lower bound.

## 3. One summand

For filters $A,B$ of (8) the axis coefficients through $Y$ have polynomial size and polynomial common denominator. For example $1/A$ uses only the convolution powers of $e-A$ through $\lfloor\log_2Y\rfloor$ by geometric expansion. Their absolute coefficient sums are bounded by powers of a constant and one can clear all coefficients using the corresponding power of a fixed denominator. This polynomial cost is harmless on clearing the entire sum.

Use the [isolated products](rectangle-denominators.md#3-the-common-part-of-comparable-rectangles) with $\beta=1$, $.8<l<r<1$, taking the prime exclusion threshold larger than three and both filter supports. There are $\gg Y^2/F_0(Y)$ products $j=ab>Y^2/2$ with $\varphi(j)\gg Y^2$, unique up to order, squarefree with $\varphi(a)\ne\varphi(b)$. Put $R=\max(\operatorname{supp} A)\max(\operatorname{supp} B)$. In $[K](2^{-ab})$ the denominators are $2^{sab}-1$ with $s\le R$ weighted by $(A*B)(s)$. Only $s=R$ and the two orientations of $j$ can contribute at order $Rj$ by coprimality with $j$. Single strips again have indices $O(Y)$. The weight is
$$
              (A*B)(R)(\mu(a)\varphi(b)+\mu(b)\varphi(a))\ne0 .
$$
So the loss from $H_{Rj}$ is at most $O(\ln Y)$ bits per product after clearing scalar denominators. This proves the matching bound.

Finally the first omitted nonzero axis indices $a_0,b_0$ are both $(1+o(1))Y$ by testing primes above $Y$. Their term at kernel index one has modulus at least $Y^{-O(1)}2^{-a_0b_0}$. All remaining terms together are $O(Y^{O(1)}2^{-a_0b_0-Y})$ by polynomial growth and geometric summation. Hence the error has negative binary logarithm $(1+o(1))Y^2$. Simply clearing the denominator cannot give a vanishing error for these squares. The argument leaves open the distribution of their continued fractions.
