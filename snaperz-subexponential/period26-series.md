# Counting period-26 cycles with a prescribed erasure time

Let C(n,m) count erodible cycles of primitive ordinary period 26,
width n and **maximum** erasure time m. Put

    F(x,y) = sum C(n,m) x^n y^(4n+11-m).

The [algorithm](period26_series.py) constructs F=P/D. The polynomial
P has 251 nonzero terms, with degrees 91 in x and 68 in y. The
denominator is

    D = 1 - x^24(y^19 + y^6) - x^46 y^18
          - x^47(y^22 + y^21) + x^48 y^25 - x^52.

Consequently the total cycle count at width n takes O(log(n+2))
integer arithmetic operations, either exactly or reduced modulo any
positive integer. At a supplied prime q, counting cycles realizing
an erasure time h modulo q takes polynomial bit work in q and
log(n+h+2), including preprocessing. The same bound holds for
counting those with specified maximum. This counts a fixed-period
family and does not infer a canonical period.

## The rational function

Use the [weighted transfer](period26-inventory.md) with one factor
x y^(4-d) per edge of weight d. A path starts at width one and
maximum one, so give the source a factor x y^14. Keep the 48 full
terminal vertices, and divide by 26 since these count starting phases.
All phases on one cycle have the same maximum. Intermediate edge
weights allow negative powers of y.

With B the 259-vertex weighted adjacency matrix, the generating
function is a source and terminal entry sum of (I-B)^(-1).
Expanding the determinant, each disjoint collection of simple cycles
contributes the product of its weights with sign minus one per cycle.
The six cycles and single disjoint pair in the inventory give exactly
D above. The adjugate and the source x bound the numerator degree in
x by 259. Thus multiplying the directly counted first 259 width layers
by D and truncating there recovers the *entire* numerator. The test
checks the degree bounds and absence of negative exponents. This
also proves 4n+11 is a universal upper bound on m in this class.

At y=1 the growth rate in n is approximately 1.046920285.
The only cyclic component has a strongly connected nonnegative
matrix and cycle lengths of gcd one. Its positive spectral radius
contributes to the paths from source to terminal, and its reciprocal
is the smallest positive root of D(x,1).

## Taking coefficients

For the univariate query set y=1. Multiply both polynomials by
D(-x,1). The denominator now contains only even degrees. Select
the numerator degrees with the supplied parity of n, halve the
exponents after removing that parity, and continue at floor(n/2).
The degrees remain bounded and the denominator has constant term one.
Exact integers have O(n+1) bits by the bounded number of products
per step and the doubling in each step's bit bound.

For the bivariate query each primitive cycle contributes one state
at every time h=m-25,...,m. Thus counting the cycles realizing h
uses the coefficient at n,4n+11-h after multiplying P by
1+y+...+y^25. For the maximum query omit this multiplication.

Over the prime field write P/D = P D^(q-1) / D(x^q,y^q).
Keep exactly those numerator terms whose exponent pair has the
desired residues modulo q, subtract the residues and divide the
exponents by q. The new denominator is again D. Repeat at the
quotient exponent pair. At the end take the numerator constant.
All coordinates of intermediate exponents are O(q) by the degree
bounds, and the number of steps is logarithmic in the requested
exponents. Constructing P by integer division before reduction
works also for 2 and 13.

## Running the queries

    g++ -O3 -std=c++17 particle_arch.cpp -o /tmp/p-arch
    python3 period26_series.py /tmp/p-arch 500
    python3 period26_series.py /tmp/p-arch 1000000 1000000007
    python3 period26_series.py /tmp/p-arch 1000000 3500000 5
    python3 -m unittest test_period26_inventory

These give 2,151,018,249 cycles, then the total 380221675 modulo
1000000007, then 1 modulo 5 for the specified duration. The tests
include direct transfers past the numerator construction range.
