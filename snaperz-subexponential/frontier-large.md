# Balanced periods with logarithm of order at least n^(7/8) log n

**Theorem.** For an explicit unbounded family of widths n there
are ordinary Snaperz cycles in the Catalan shell of mass n with

    max occupancy over the entire cycle <= 7,
    last occupancy identically zero,
    log(primitive period) >= Omega(n^(7/8) log n).

[Construction, period and binary-time access](frontier_large.py)
all have polynomial bit cost in n and the time length. This
strengthens the [quadratic block construction](frontier-balanced.md).
The cycles are silent, so this gives no lower bound for the
packed-root period.

The ingredients are one long [unary carrier](frontier-unary.md),
many clocks given by linear forms in the same two huge numbers,
and a bound on the repetitions of prime powers among those forms.
No primality tests or factoring are needed in the construction.

## 1. Coprimality from the carrier layers

Take r>=2 and put X=2r². Use q in [X,2X) boxes, starting empty
on the staircase

    0,1,0,2,0,...,r,0,0,...,0.

Write C=r(r+1)/2 and L=q-1+C. Let P,U,N be the primitive numbers
of ticks, pickups and idles, respectively. Put

    H=(PC-U)/q,     M=P+H,     R=gcd(M,LH),
    alpha=LH/R,     beta=M/R.

We claim that the choice of q maximizing beta has

    log beta >= r log r - O(r).

We recall the [staircase formulas](frontier-spaced.md#3-long-periods-from-distinct-pair-sums).
The layer moduli are p_i=1+i(q-2r+i-1) for i=0,...,r, and d_i
are the layer displacements per previous idle. The Wronskian and
difference identities are

    p_(i-1) d_i - p_i d_(i-1) = 1,      d_0=0,
    d_(r+1)-d_r=P/N.

Extend p_i to i=r+1, so p_(r+1)-p_r=q. Dividing the Wronskian
by p_i p_(i-1) and telescoping gives the useful identity

    P = N (1/p_r + q sum_(i=1..r) 1/(p_(i-1) p_i)).             (1)

Let large(x) keep just the prime powers in x supported at primes
greater than X. Every such prime l dividing some p_i occurs in
exactly one p_i, since a common prime at i<j divides
(j-i)(1-ij). Moreover the valuation in N equals that in p_i
by the layer divisibility in the staircase proof. Hence

    large(N) = product_(i=1..r) large(p_i).

We show each such l is coprime to P. In (1) divide out N/p_i,
an l-adic unit, and reduce modulo l. Terms with no p_i in the
denominator vanish because of the remaining factor p_i. For
i<r the result is

    q(1/p_(i-1) + 1/p_(i+1)) = 2q/(p_(i-1) p_(i+1)) mod l,

by the second difference of p_i. The prime l cannot divide q,
since 0<abs(p_i-iq)<X. For i=r the surviving terms give

    1+q/p_(r-1) = 2/p_(r-1) mod l,

using p_r-p_(r-1)=q-2. Both results are nonzero.

Now N=2qH-(2C-1)P, so gcd(M,H)=gcd(P,H) divides gcd(P,N).
Since M>=P>=N, this gives

    beta >= large(N)/L.

For completeness, averaging over q yields a large right-hand
side. Each prime power l^a for l<=X divides p_i on a fraction at
most 1/l^a+1/X of that range, by the linear congruence. Since
p_i<=3rX, the expected logarithm removed from each p_i is at most

    sum_(l<=X prime) log(l)/(l-1) + pi(X) log(3rX)/X
        <= log X + O(1).

The [elementary factorial argument](frontier-spaced.md#4-finding-a-large-product-in-polynomial-time)
proves both estimates. Since p_i>=iX/2, summing gives expected
log large(N) at least log(r!)-O(r). This proves the claim about
maximizing beta. Every candidate beta is available by the short
arithmetic layer recursion.

## 2. Many clock slopes

For this fixed q take all q³ [neutral scanner blocks](frontier-unary.md#4-two-neutral-words)
with integer parameters

    q<=z<2q,      0<=b<q,      1<=j<=q.

Recall D=240240. The block with these parameters has

    m=L+70z-1,               g=gcd(M,Lm),
    B=m(116L+8060z+2b)+D j(m+1),
    E=(mLH+BM)/g

as spacing period, common divisor, coefficient and ordinary
period respectively. Define the integer

    F=m alpha+B beta,         g E=R F.

The coefficient vectors (m,B) are contained in a rectangle
of width O(q) and height O(q²). There are Omega(q³) distinct
slopes B/m.

To see this, first keep pairs z,j with j coprime to 70. There
are (24/70)q²+O(q) such pairs. If gcd(m,j)>1, some prime l>=11
divides j and restricts z to one residue class modulo l.
An upper bound for the number of bad pairs is

    sum_(k=8..q) (q/k)(1+q/k) <= q²/7 + O(q log q).

This leaves Omega(q²) pairs with gcd(m,j)=1. Their slopes
have reduced denominator m/gcd(m,D), so at a given slope
there are at most as many m as there are divisors of D. For
fixed m the fractional part of the slope specifies D j
modulo m. There are at most 1+q gcd(m,D)/m=O(1) possible
values of j, and then the integer b is determined. Since each
good pair allows q choices of b this proves the slope claim.

## 3. Bounding the loss to the least common multiple

Choose one vector per distinct slope for this proof only. For
any prime power l^a, take the subset for which l^a divides F.
For any two vectors in this subset, their determinant is
divisible by l^a. Indeed the two linear forms vanish modulo
l^a, so both alpha and beta times the determinant vanish,
and gcd(alpha,beta)=1.

Sort this subset by increasing slope. Each pair of consecutive
vectors spans a triangle with the origin of area at least
l^a/2, by the nonzero determinant. The interiors of these
triangles are disjoint and lie in the same rectangle with the
origin as lower left corner. Thus for an absolute Y=O(q³),
the number of multiples of l^a in the selected F is at most

    1 + Y/l^a.

For l^a>Y, at most one occurs. Counting the repetitions at all
valuations shows that

    sum log F - log lcm(F)
       <= Y sum_(l^a<=Y) log(l)/l^a = O(q³ log q),

by the same elementary prime sum as above. Each F>=beta and
there are Omega(q³) vectors. The lcm of F divides the lcm of
the corresponding g E, which in turn divides the product of
all g times the lcm of E. The g are O(q²), costing just
O(q³ log q) further logarithm. Consequently

    log lcm(E) >= Omega(q³ r log r)
                = Omega(q^(7/2) log q).

## 4. Concatenate

Use all the blocks, ordered lexicographically by (z,b,j).
The last entry of each block stays zero, so every boundary
gate is idle and the full primitive period equals the lcm
of all the block periods. Every block has width Theta(q),
giving n=Theta(q^4). Each is Catalan of mass its own width.
The cap, silence and claimed lower bound follow.

The algorithm needs only a polynomial-size search for q,
integer recursions for P and N, then explicit linear forms
and a balanced tree of least common multiples. The initial
clocks have O(r log q) bits by (1) and the layer formulas.
Their product bounds all intermediate integers. Arbitrary
binary times are handled separately in each scanner.

```python
from frontier_large import large_silent

x = large_silent(2)
assert (x.q, x.width, x.period().bit_length()) == (15, 2367846000, 93178)
```

This example computes only compressed data. The [tests](test_frontier_large.py)
compare (1) to carrier elimination, check large-prime coprimality,
count distinct slopes on a sample and independently compute every
clock of this example. Run `python -m unittest test_frontier_large`.
