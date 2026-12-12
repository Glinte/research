# Independent bits inside one erodible period-26 trajectory family

Take any binary message of length k and weight b. There is an
explicit width 16+47k erodible word with ordinary primitive period 26.
At phase t its full erasure time is

    H(t) = 52 + W - ((t + W - 21) mod 26),       W = 166k + b.

Its only terminal zero in each lap is at t+W = 22 modulo 26. Distinct
messages of a given length give distinct cycles. The clock forgets
the ordering of the bits. All completions land at ordinary phase 21.

The [algorithm](period26_code.py) also works on straight-line programs
encoding messages of exponential length. It returns an arbitrary cell
at any binary time, the number of terminal visits, and the remaining
width at an arbitrary point of erasure. It uses polynomial bit work in
the program and query lengths, including construction.

These cycles were found using the [first branching
graph](particle-arch.md). The following proof uses just six short
ordinary trajectories. They are foreign to the canonical orbit. In
particular, that orbit cannot have a width-independent period on this
family of widths.

## Five extensions

Use this initial word P at phase zero.

    2020220021102101

The symbols in the following table name further words V.

| Symbol | Word V | Weight w | Exit residue r |
| --- | --- | ---: | ---: |
| 0 | 12101120400014000411000201130012020210201400101 | 166 | 17 |
| 1 | 12101120400050000311100120400030013010120310101 | 167 | 17 |
| a | 121011204000301031003001 | 77 | 17 |
| b | 1210112012014000411000201130012020210201400101 | 166 | 12 |
| c | 1210112040003010310011210122010211050010030021102101 | 208 | 17 |

Allow arbitrary messages in the five symbols, with W the sum of
their weights and total width 16 plus the sum of their word lengths.
The same period, erasure and terminal formulas apply.

At phase t take the first 16 particle positions from the trajectory
of P. For each symbol in order, let u=t plus the sum of earlier
weights, m=16 plus the sum of earlier lengths. Take the last |V|
particle positions from the trajectory of P V at phase u and add
m-16 to them. All phases are taken modulo 26. A copied particle may
cross back into the previous block. Only at certain phases are the
occupancy words concatenated literally. For example, P followed by
any number of copies of c at phase zero is literal.

### Local certificate

For a particle of rank i and position j, put h=i-j. Use one-based
ranks and zero-based positions. The [test](test_period26_code.py)
checks the following claims on P and the five words P V by ordinary
sweeps and by literal terminal deletion. This part takes no large
graph or discovery algorithm.

1. Their ordinary periods are 26. On P V the first 16 particles
   follow P throughout. Every particle height has minimum one. All
   heights are at most nine.
2. The last height of P at phase u is 1+[u=22 mod 26]. The last
   height of P V has the very same profile at phase u+w.
3. Starting from phase u of P V, the first |V| deletions cost
   w+r-e ticks, with e=(u+w-21) mod 26. Emptying P alone costs
   52-((u-21) mod 26).

To verify the join, suppose the current last rank is m. Its height
matches rank 16 of the next P V at the chosen phase, by item 2.
In the [rank sweep](facilitated-sweep.md) the only previous
transition that could be changed by adding a right neighbor is that
of rank m. Its old right neighbor was the sentinel, hence separate.
A join can alter the decision only when rank m moves one step right
with the sentinel present. In that case the same right movement of
rank 16 on P V proves that its next particle is separate as required.
All later transitions copy P V exactly, since they use the already
updated left position and the old next position. Sortedness across
the join follows from the same matching of heights. This proves
compatibility at every time. The projected first 16 particles force
primitivity. The minimum-height condition gives erodibility.

On the binary subalphabet one can recover each symbol in order.
At a known phase u the two proposed blocks end with distinct
*temporal profiles*, since their shifts differ by one. Thus two
identical states cannot first differ there, since all their future
states would agree. Even the phase is recoverable from the first
16 particles, giving distinct cycles.

## Additive erasure clock

In a periodic erodible history the next deletion from current rank i
is at the next strictly later time with height h_i=1. This follows
from [balanced-prefix coupling](particle-pump-completion.md). In
particular only the ranks being removed are needed to price a
packet. The calculation in item 3 is valid on every copy.

Maintain the residue e=(t+W-21) mod 26, with t the current time
and W the weight remaining. Removing the last block costs w+r-e,
changes t by that amount and subtracts w from W. The new residue is
exactly r. All intermediate residues telescope. For a nonempty
substring the duration to remove it from the right is its total
weight plus the exit residue of its **leftmost** symbol minus the
incoming residue. The final P costs 52 minus its incoming residue.
This proves the formula including empty messages.

A binary straight-line program consists of a list of symbols and
concatenations of two earlier entries. The last entry is the
message. A summary at each entry records its total length and
weight and the leftmost exit residue. To find the position of a
particular particle, descend by lengths and add the weight of each
skipped left child to the time. For a site j only ranks j+1 through
j+9 can contribute. To stop partway through erasure, skip complete
right children using the duration formula. Only the final partial
symbol needs individual contact lookups. The remaining state is the
prefix of that width at the advanced ordinary phase.

An input of g instructions has summaries of O(g+1) bits. Each search
takes O(g+1) arithmetic operations plus reduction of supplied times.
The [tests](test_period26_code.py) check every ordered pair of
symbols at every phase, mixed erasure prefixes, and a binary message
of length 2^2049 without expansion.

    python3 -m unittest test_period26_code
