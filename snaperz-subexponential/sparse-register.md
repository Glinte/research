# A quadratic binary feedback register for the canonical count

Set N=2n+1 and s=n modulo two. For a register z with N bits indexed
from zero, shift out the first bit and append the following bit,
doing arithmetic in the binary field.

    z_N = z_0 + s + (z_(N-2) + z_(N-1)) (1 + s + z_1 + z_(N-2)).  (1)

There are only three taps in addition to the outgoing bit. Complement
commutes with this reversible update. One selected initial register
returns to itself or its complement for the first time after
**N p_n** shifts. The register itself has period N p_n when n p_n
is even and 2 N p_n when n p_n is odd. One sampled bit difference
per N shifts recovers the physical midpoint bit.

## The projection

Use the [cyclic binary tape](facilitated-sweep.md#a-cyclic-binary-tape).
Its turn exchanges bits two and three if the first is one, then rotates
one place left. This part works for any N>=3 and either parity s.
On a tape of Hamming weight congruent to s write the bits in the order

    (y_(D-1), c, y_0, ..., y_(D-2)),     D=N-1.

Then c=s+sum y_i. A turn discards y_0 from the list y and appends
y_0 if y_(D-1)=1 and c otherwise. Thus

    y_D = y_0 + (1+y_(D-1))(s+y_1+...+y_(D-2)).

Put y_i=z_i+z_(i+1), choosing either z_0 and taking successive prefix
sums. Substitution gives (1). In particular this represents every
tape in the given parity class, with exactly two lifts interchanged
by complement. The conserved *integer* weight in these coordinates
is the number of changes along z plus the bit s+z_0+z_(N-1).

## Count

For the initial tape take n ones and n+1 zeros, and choose z_0=0.
As proved for the cyclic tape, one round of N turns on W(x)||0
emits W(A x)||0 as its leading bits and leaves exactly that tape.
The marked cut has advanced by the number of turns modulo N, so the
first tape return is at N p_n. Equality of projections means equality
or complement on the register. Over these shifts the leading bits
sum to n p_n. They are the successive differences z_(D-1)+z_D.
Their sum records the complement bit by telescoping. This gives
both register periods stated above, including the case n=1.

For n>=2 sample z_(N-2)+z_(N-1) just before shift number 2n-1 of
each round, numbering shifts from one. That leading bit is the
penultimate bit of W(A x), exactly the terminal indicator. Its
parity over a lap is [epsilon](canonical-membership-counting.md).
Take epsilon=0 at width one and return (1+epsilon)p_n-n+1.

[Code](sparse_register.py) implements the register literally. One
shift can use a circular buffer and constant bit changes, but the
counter still takes N p_n shifts. This gives a sparse feedback
problem with a specified initial state. No fast order computation
for this family has been established.

Run `python -m unittest test_sparse_register` for both lifts of
every tape through length eleven, all Catalan round outputs through
width eight, and primitive register periods and physical counts
through width 21.
