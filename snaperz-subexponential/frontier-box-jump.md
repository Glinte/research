# Random access inside a long carrier orbit

The [ordinary jump algorithm](frontier_box_jump.py) accepts either a
[spaced input](frontier-spaced.md) or an [unspaced
code](frontier-boxes.md), and a nonnegative binary time t. It returns
the ordinary state at sweep t, the number of terminal-one pre-states
at times 0 through t-1, and the number of head-one arrivals at times
1 through t. Bit cost is polynomial in the width, the binary mass
length and log(t+2). In particular this recovers midpoints of the
superpolynomial laps from the spaced construction.

```python
from frontier_box_jump import spaced_at
from frontier_spaced import long_example

source = long_example(8, 3)
middle = spaced_at(source, source.count().period // 2)
```

## 1. Carrier selection by a cumulative price

Use the [carrier elimination proof](frontier-carrier.md) and its
notation. The new [selector](frontier_carrier_jump.py) finds the
greatest tick count b with price(b,H)<=t. Here H is the sum of
occupancies of the boxes about to be popped, including every tick
and counting a box before its interaction. The caller supplies an
integer cumulative price which starts at zero and increases by at
least one per tick.

At a normalized idle word, sum any B idle passages. Start on its
all-zero residual with length P=B and moved mass J=0. When restoring
a layer with maximal pair sum a, modulus p and mark multiset U, put

    D = aP - 2J,
    R = sum_(Q in U) floor((D+p-1-Q)/p).

These count the total displacement and wraps in the idle identity.
The final marks are Q-D modulo p. Increase P by 2R and J by aR.
The final word can be reconstructed by descending insertion at each
layer. To evaluate only the cumulative price omit reconstruction.

For the removed minimum s and q boxes, a whole turn of the alternating
prefix sees every box exactly once, with total popped mass equal to
the initial box mass M. The remaining (normalized) prefix sees
the adjusted even entries and the original odd entries increased
by s. There is one extra s per pickup/drop pair. Thus B whole
passages take

    P + qsB ticks,      J + s(MB + (P-B)/2) popped units.

The inverse of normalization recovers the endpoint.

To price a partial run without idles, use direct alternating transfers.
For even q a whole turn adds or subtracts one from each box according
to its parity and the initial bit. For odd q, two complete alternating
turns restore the state. In either case only O(q) individual ticks
are needed. The popped mass H of any prefix with b ticks, input bit c,
output bit d, N idles and change in box moment V satisfies

    drops = (b-N+c-d)/2,
    qH = V + bM - drops + (q-1)(d-c).

Here M includes the initial bit and the moment is sum(j x_j).
These equalities follow by summing the bit change and the moment
change tick by tick.

Reach the first idle as in the period proof, or stay on an
alternating orbit forever. When the initial nonidle run fits the
budget, binary search the number of further complete idle passages,
using at most t as an upper bound. The partial final passage has
one idle tick followed by an alternating run. One more binary search
prices the required part of that run. This proves polynomial bit cost
for the prices below, which have explicit integer formulas.

## 2. Individual box statistics

For arbitrary labels the terminal correction can depend on which
box was idle. Tag the q boxes at the beginning of a prefix. Let D_i
and U_i count drops and pickups at tag i. Rotate the final boxes back
by b mod q and compare occupancies to obtain D_i-U_i at each tag.
For 1<=i<q,

    D_i = U_(i-1) - d [i = b mod q].

This accounts for a pickup still in the carrier at the end. The
recurrence determines all D_i up to their common offset, which is
fixed by the total drops above. Each tag's idle count is the number
of times it was used minus (D_i+U_i). This gives exact prefix weights
without assuming a complete lap.

## 3. Transfer to ordinary time

The spaced price is (k+2)(3b+H). For unspaced inputs with last
coordinate zero or two, first rotate to a positive pop, in at most
one turn. Group each positive pop with the zero slots following it.
The fixed part of a group clock is four times its length in slots
plus the positive label. These fixed contributions form a periodic
list. Add 2H to their b-term prefix sum for the full price. The
carrier answer and rotated labels give the section code after the
selected full groups. Unspaced rotation-only cases have polynomially
many section returns per lap and use those directly after whole-lap
division.

The terminal formulas used on complete laps have a boundary term
on partial paths. For a section code w with its first zero at i
and terminal-one test t, put

    phi(w) = t(I K(w[1:])) + sum_(j=1..i) t(K(w[j:])).

Indeed, the first shortening in [the observable
proof](frontier-boxes.md) moves the inverse test and j=1 term to
the next section. Each subsequent shortening moves one more term,
and the final replacement of t(I(e,f)) moves j=i. Thus the original
count is the local count plus phi(start)-phi(end). The local count
for spaced groups is 2b+N. For unspaced groups it is two per pickup,
one per drop, and two per idle of a label-two box, computed by the
tagged identities. The remaining partial group consists of at most
a width's worth of [ordinary head-one sections](four_cell_dynamics.py),
whose binary durations are handled by injection saturation.

Run `python -m unittest test_frontier_carrier_jump test_frontier_box_jump`.
Tests cover weighted selection, tagged-box statistics, arbitrary
ordinary endpoints, exact prefix observations and phase transport
over 121-digit multiples of large periods.
