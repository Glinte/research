# Positive temporal entropy at density one

**Theorem.** The infinite inverse Snaperz rule F admits a jointly
stationary, spatially ergodic law with all of the following properties.

* Mean occupancy is one, with individual occupancies in 0,...,5.
* The cumulative heights stay in 0,...,4, in a stationary choice of
  origin for the heights. Across any edge, the signed integrated
  current over **any** time interval has absolute value at most four.
* The temporal entropy is **(log 2)/19** nats per update.

Thus density one is the smallest density admitting positive temporal
entropy under these stationarity and spatial ergodicity hypotheses, by
[the subcritical theorem](bulk-entropy.md). This answers the existence
question at equality. The critical i.i.d. geometric law is a different
measure. The constructed law has a finite phase factor and is not
mixing.

There is also a complete fast counter for this family on rings. A
nonconstant binary message of primitive period d gives a ring period
of exactly 19d. Even constant messages have primitive period 19.
These are critical rings, with a different boundary from the canonical
finite extender.

## 1. Eleven independent bits on 57 cells

Use S for left shift on either binary sequences or occupancies.
Group a two-sided binary message b into eleven-bit groups, and
replace each successive bit with the corresponding entry in its row.

| Index | Zero | One |
| ---: | --- | --- |
| 0 | 400200 | 500100 |
| 1 | 112200 | 212100 |
| 2 | 30020 | 12020 |
| 3 | 2200 | 3100 |
| 4 | 310110 | 410100 |
| 5 | 201210 | 112110 |
| 6 | 2101 | 3001 |
| 7 | 30110 | 40100 |
| 8 | 212010 | 312000 |
| 9 | 12011 | 20111 |
| 10 | 3010 | 4000 |

Call the result E(b), placing the first digit for bit zero at site
zero. Each group has length and mass 57 and has prefix surpluses in
0,...,4. Also S^57 E(b)=E(S^11 b). The key identity is

    F E(b) = S^(-21) E(S^4 b).                                    (1)

Here F acts by the [inverse flux](ring-parking.md)

    f(a,b) = a[b=0] - [a>0],
    (Fx)_i = x_i + f(x_(i-1),x_i) - f(x_i,x_(i+1)).

There is a small finite proof of (1). For j=0,...,56 read the
symbols in the table at j-1, j, j+1 and j-21. At any site 57q+r
the binary index controlling that symbol is 11q plus the row
containing r. Add four to the index on the last read only. For
each assignment to the distinct binary indices, the flux expression
on the first three symbols equals the fourth symbol. This is
**158** equalities total. The [certificate](critical_shift.py)
checks all of them, including independent bits across group joins.

Phases S^a E, 0<=a<57, have disjoint images. For each nonzero shift
modulo 57, at some position the possible digits and the shifted
possible digits are disjoint. The same certificate checks these
56 tests. Once the phase is known, each row decodes its bit uniquely.

One way to find the code was to ask for a returning [queue](queue-cycles.md)
of constant length whose input and output are both 00000001011.
All 2048 table words satisfy this 11-step condition including exact
return to the same word. A sweep with equal bits at both boundaries
moves the marked cut left one site when the bit is one. Hence three
sites of translation per eleven steps in reverse time. Factoring
the solutions into independent choices and checking (1) gives a
stronger one-step relation. The proof needs no completeness of the
search for queue words.

## 2. Clocks, periods and entropy

Since F commutes with S, (1) implies

    F^11 E(b) = S^(-3) E(b),         F^19 E(b) = E(S^(-1)b).

Indeed 11*21=4*57+3 and 19*21=7*57. More generally, for t=19q+r,

    F^t S^a E(b) = S^(a-21r) E(S^(4r-q) b).                        (2)

This holds also for negative t on the indicated subsystem. The phase
returns precisely at multiples of 19. At such times the binary
message is shifted by one bit per 19 steps, proving the period
formula. Its primitive spatial period for binary period d is
57d/gcd(d,11), by the same phase separation. A ring representation
can always use 57d cells.

Take fair independent b and a uniform independent phase a. A spatial
shift advances the phase by one, shifting the data by eleven bits
at a wrap. Thus the law is spatially stationary and ergodic, since
S^57 is ergodic within each phase by independence of disjoint bit
blocks. The law is also F-stationary by (1). The phase average gives
mean occupancy one. For F^19 the phase is constant and the observed
data evolve by one bit shift. Its entropy is log 2 because the
phase contributes zero rate, one fresh fair bit per tick is observable,
and any fixed finite bit window for T ticks uses only T+O(1) bits.
The phase and bit coordinates generate the full process by unique
decoding. Grouping time into blocks of 19 gives the claimed rate
for F. Equivalently a finite window revealing one bit and the phase
already attains the lower bound by sampling every 19 ticks.

At all times take the height after a cell to be its group's prefix
surplus, shifted with the phase. It is the unique lift with minimum
zero. The update h_i -> h_i - f(x_i,x_(i+1)) keeps this normalization
since the minimum survives at a descent into it. Summing the updates
telescopes, giving the claimed four-unit bound. This exhibits
information transport even with uniformly bounded net mass transport.

## 3. Finite queries and scope

With a supplied coding on N ring cells, (2) uses O(N) coordinate
work plus arithmetic on t and N. The decoder tests 57 phases and
the primitive data period can be found by a shortest rotation match.
Observation counts over arbitrarily many ticks use division by 19
and, for each residue, a sum over a cyclic binary interval in (2).
Whole laps use the Hamming weight and at most one remaining lap per
residue needs scanning.

The same translation holds in any finite ordinary inverse cone
whose entire base is in an encoded word. At time t this applies
after ignoring t cells on each end. In the actual open system, the
boundary fluxes are pinned. The critical ring trajectory generally
does not extend beyond those cones without a boundary argument.
The result gives neither a lower bound nor an upper bound on the
canonical orbit period.

Run `python -m unittest test_critical_shift`. This includes the
local and phase certificate, all 2048 queue words, several primitive
ring periods, arithmetic powers at 1001-bit times, and comparisons
against finite inverse gate sweeps.
