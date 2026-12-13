# Silent Catalan cycles beyond the Landau scale at occupancy seven

**Theorem.** There is an explicit family of ordinary Snaperz words of
unbounded width n, mass n, all prefixes at least their length, with

    max occupancy over the entire cycle <= 7,
    last occupancy identically zero,
    log(primitive period) >= Omega((n log n)^(2/3)).

The [construction](frontier_products.py), period and access at arbitrary
binary time take polynomial bit cost in n and the binary time length.
One may keep the input as a list of integer parameters. The exponent
improves on the sqrt(n log n) scale of the [cap-four wave
products](bounded-four-waves.md). The new cycles are silent. They do
not contain the packed root, and the canonical subexponential counting
question remains open.

The key is a [balanced block](frontier_balanced.py) at width 10q-7+C
with a **quadratic** ordinary clock depending on two independent
parameters. This makes a long arithmetic progression of periods
available at small width.

## 1. Encoding a carrier in the balanced shell

Fix positive multiplicities m_1,...,m_D, with D from one through five.
Take q>=2 sum(m_j)+1 boxes. Start with carrier empty and the box list

    0, (1,0)^(m_1), (2,0)^(m_2), ..., (D,0)^(m_D), 0,...,0.

Write C=sum(j m_j). In [carrier elimination](frontier-carrier.md)
this is an idle word with no minimum to remove. The maximal pair
sum is D. It is still D at every subsequent idle word. Between
idles the carrier transfers one unit within each of a list of
disjoint adjacent pairs of sum at most D. Therefore every reached
state (c,v) satisfies

    v_j <= D for all j,       v_0 + c <= D.

Here c is the bit, v_0 the next box. The inequality while carrying
uses the fact that the previous box just gave up a ball from that
same pair.

Choose the following constants.

| D | delta | h | k=(h-2)/3 |
| --- | --- | --- | --- |
| 1 | 1 | 5 | 1 |
| 2 | 1 | 23 | 7 |
| 3 | 2 | 3299 | 1099 |
| 4 | 2 | 145259 | 48419 |
| 5 | 2 | 1668599 | 556199 |

Set d=2q-2+delta C. Use [triangular section
coordinates](frontier-rotation.md) with code

    w = (3+delta v_0, 1^k, ..., 3+delta v_(q-2), 1^k,
         0, e, delta c, 0^(d-1)),        e = 1+delta v_(q-1).

The physical state is (1,) followed by the decoded tail. Its width
and mass both equal

    n = (k+3)q-k+delta C.

Every proper prefix of w through e is at least its length, and the
remaining prefixes lose at most one by the total mass identity.
The inverse sweeps in decoding preserve the corresponding shifted
prefix constraints, since each gate permutes the finite shell with
each such bound. The extra unit at the head of the decoded tail covers
the possible deficit of one. This proves Catalan membership.

## 2. A finite local identity

Use one active section step followed by k steps whose code head is
one. The active step pops x=1+delta v_0 and shifts e+2 into the active
list. Write Y=(delta c,0^(d-1)). The residual word after the fixed
zero starts as (e,Y). By the positive-passage and collision rules it
becomes G_2 R(x,Y) on the first step, followed by G_3 on each of
the k remaining steps. With G_j=K^(-1) A^j K this gives

    K G_h R(x,Y) = A^(h+1) J^x (0 || K Y).

Here K Y=Y. Let M=x+delta c, at most 1+delta D. Put R_M=(M,0,...)
with trailing zeros to the residual width d+1, and let p_M be its
ordinary period. This packed Catalan orbit uses only the first M
sites. Its suffix of zeros is inert because the terminal occupancy
of every Catalan word is at most one. For the two inputs we have

    J^x (0 || K Y) = (1+delta c,1^(x-1),0,...)
                   = A^(x-1) R_M.

The desired new bit c' is one for c=0 and x>1, zero otherwise.
For the new box x'=M-delta c' the target triangle is

    K (x',delta c',0,...) = (x',1^(delta c'),0,...)
                           = A^(delta c') R_M.

The first equality uses delta in {1,2}. If M=1 the check is
automatic. At M>1 we need precisely

    h + M - delta = 0 mod p_M.

Indeed c+c'=1 at M>1. The table satisfies all these congruences
for M=1+delta j, 1<=j<=D. The only required packed periods are
within the list

    (p_1,...,p_11) = (1,2,5,6,13,14,28,30,31,32,64).

The constructor verifies these bounded identities using literal
ordinary sweeps. This proves the carrier simulation. At all k
intermediate section phases the code begins with a one, so a
primitive carrier lap gives a primitive ordinary lap.

One tick costs h+3+delta v_0 ordinary sweeps. For P ticks in a full
carrier lap with U pickups the exact ordinary period is

    (h+3)P + delta (PC-U)/q,                                    (1)

by the box-moment identity. To query arbitrary time, use the
[carrier selector](frontier-box-jump.md) with this same per-tick
price and finish within the last k+1 section steps. All local
parameters in the table are constants.

## 3. Silence and a uniform occupancy bound

We give details because the section code by itself does not directly
bound every ordinary phase. Write i=(q-1)(k+1), the position of
the fixed zero in the code, indexed from zero. At each active phase
K(e,Y) is a packed-tail Catalan word on its first e+delta c sites
with trailing zeros. During the following inactive phases the
residual triangle lies on the packed orbit in Section 2. Thus at
all phases its mass is at most L=1+delta(D+1), and it and its
ordinary shifts use only the first L sites. At an active phase
v_(q-1) may be D even when c=1, explaining the extra unit of load
in L. We have d>=L.

To test a fixed physical coordinate j>=2 over a full lap, use the
[observable shortening](frontier-boxes.md#3-moving-the-terminal-observable-to-three-cells)
with the predicate on the same site **counted from the right**
throughout. Each peeling argument is unchanged while the tested site
survives. Stop after p=min(j,i) leading sites have been removed.
For each section step of code head a, the resulting list to test
uses position j-p in the following words of length n-p, with v=w[p:].

    J^s(0 || K v),  0<=s<=a,            A J^a(0 || K v).

For j<i this is their first entry. It is zero at s=0,
w_j+1 for s>=1, and w_j in the final word since w_j>0. All the
positive prefix entries have size at most 3+delta D by the carrier
simulation.

For j>=i write (e,Y) for the current residual pair and tail, which
may now be in an inactive phase. The first two words are
(0,0,I K(e,Y)) and (1,0,K(e,Y)). If a=1 the final word is
(1,0,A K(e,Y)). These are bounded by L and end in zero. Otherwise
this is an active phase. The remaining injection words are

    (1,e+1,J^(s-2)(0 || K Y)),     2<=s<=a,

and the final word is (e+2,0,A J^(a-2)(0 || K Y)). The same
support bound follows from the local check above. All these entries
are at most 5+delta D and the terminal tests always give zero.
The two physical head sites are bounded directly. The first has
peak a+2, and the second is initially a+1, then zero, then w_1+1
during the remaining injections. This proves silence and the
5+delta D occupancy cap, in particular seven at D=2.

## 4. A quadratic period with adjustable constant term

Specialize to D=2 and multiplicities a,b>=1. Put C=a+2b,
s=q+1-2(a+b), t=2q+1-2C. The marks in each deletion layer all
coincide. Indeed removing the displayed pairs produces equal marks
within each size. Consequently the order of translating them is
the ordinary order modulo the layer's modulus.

The size-one layer has modulus s, with idle count s, tick count
s+2a and moved mass a. The size-two layer has modulus t and
displacement 2(s+2a)-2a=t+1. The lift therefore gives

    idle count = st,
    P = (q+1)t+2b,            U = (a+b)t+b,
    (PC-U)/q = Ct+2b.

The width and primitive period are exactly

    n = 10q-7+C,       E = (26(q+1)+C)(2q+1-2C) + 54b.          (2)

For a=b=1 this gives E=52q²-72q-91. The adjustable b term will
give a denser set of possible periods than a single quadratic.

## 5. A long arithmetic progression

Let R be a positive integer and J=floor(R/100). For each j=0..J take

    q=58R+1-9j,       C=4R+1-18j,
    1<=b<=2R-9j,      a=C-2b.

All these multiplicities are positive and q>=2(a+b)+1. Every block
has width Theta(R). Substituting into (2) gives

    E = (1512R+53)(108R+1) + 54(13j-84j²+b).

The consecutive b intervals overlap between successive j since
177j-96<=2R. Their union is a progression of

    m = 2R-13J+84J² = Theta(R²)

terms of step 54, all congruent to 53 modulo 54 and of size Theta(R²).

Let A be the first term. The least common multiple of the progression
is at least the product of its terms divided by (m-1)!. Indeed, for
each prime l occurring in the product, choose an index j with maximal
l-adic valuation. Every other index i has valuation at most that of
i-j, since l does not divide 54. The latter valuations sum to the
valuation of the product of two factorials dividing (m-1)!. As A>=2m,
the least common multiple is at least 2^m.

## 6. Keep only the necessary blocks

Keep a block exactly when its period increases the running least
common multiple. Every increase introduces at least one new prime
power dividing that multiple. The periods are O(R²), so there are
O(R²/log R) possible prime powers. For primes this is the elementary
Chebyshev bound, proved for example in [the spaced construction](frontier-spaced.md#4-finding-a-large-product-in-polynomial-time).
Higher powers contribute at most O(R log R) more.

Concatenate the kept blocks. Their boundary gates are always idle
by silence. The primitive period of the concatenation is the least
common multiple, its terminal count is zero, and it has mass equal
to its width n. We have

    n = O(R³/log R),            log(period) >= Omega(R²).

These imply the theorem. Constructing the progression and applying
the gcd filter costs polynomial time, with O(R² log R)-bit numbers
sufficient. Even one retained block has width Theta(R). Arbitrary
time access evaluates each retained block independently.

```python
from frontier_products import long_silent

x = long_silent(100)
assert len(x.blocks) == 271
assert x.width == 15806856
assert x.period.bit_length() == 7202
```

Run `python -m unittest test_frontier_balanced test_frontier_products`.
These [tests](test_frontier_balanced.py) include the finite port
checks, exact ordinary cycles and occupancy bounds, lift identities,
large binary queries and the general carrier computation against
(2). The [progression tests](test_frontier_products.py) verify the
full interval and least common multiple at six scales and compare
a concatenated word against ordinary sweeps.
