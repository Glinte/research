# Counting with a table of shortened passages

An exact algorithm needs only the width n. It discovers reusable
[passages](terminal-passage.md) while following the packed
orbit and uses the same table recursively for all the powers
that certify a reuse. It counts the ordinary period p and the
number of terminal visits, hence also the pulse count.

The growth condition below concerns only a **single packed lap**.
In particular it covers the cost of unsuccessful attempts to
reuse an entry. It remains open whether the condition holds.

[Code](terminal_table.py) · [Tests](test_terminal_table.py)

    from terminal_table import Table
    table = Table(margin=5)
    print(table.packed(31))
    # Result(period=115318, visits=45826, epsilon=0, pulses=115288)

## An intrinsic count

Choose a margin b between 1 and n. In a passage of width w, cap
each of the two removed masses at max(0,w−b). Shorten as much
as these caps allow by the [prefix and record rules](terminal-passage.md).
Use the shortened starting vertex as the description of the passage
when its requested length is known.

Fix a contiguous range of physical sites and an integer L with

    H < L ≤ 4^(n+1),      H ≥ 10n².

Take disjoint intervals of length floor(L/2) in one ordinary
packed lap, without wrapping. At each start require the chosen
range to be a marked Catalan row and to evolve by itself under A
through that interval. Run it in isolation to the first mark at
or after L ticks. Record the description just defined. Let
J(b,H,n) be the **maximum number of different descriptions** over
all such choices at fixed range and L, then maximized over range
and L. Take zero for an empty family.

There is a deterministic implementation with bit cost at most

    (1+J(b,H,n)) (1+H) exp(O(b + (1+n/b) log(n+1))).         (1)

Here we can restrict H≤4^(n+1). For example take b=ceil(√n)
and H=10n² at large n. More generally, a subexponential J for
some computable subexponential H with log n=o(b) and b=o(n) suffices,
where the parameters themselves should be obtainable within
the same budget.

## Requests and entries

Time starts at zero at the packed mark. All calls use this
same clock. The algorithm distinguishes two operations.

* A power advances a Catalan row x by exactly T sweeps. It can
  optionally watch the terminal bit on the outputs and fail as
  soon as one is positive.
* A block starts at a forward mark v at time t in a dyadic
  interval [a,a+s), and requests the first mark at or beyond
  a+s. Its key is (v,L), with L=a+s−t. It may watch either the
  terminal bit or the return to the original packed mark.

Start with an empty table and a root-watching block at t=0 of
span 4^n. The packing is a mark at every n≥2 and returns within
this bound since there are fewer than 4^n Catalan rows. Width
one is handled directly.

Power calls with w≤b use literal sweeps, skipping full periods
upon returning to their starting state. This takes at most twice
4^b sweeps. Also use literal sweeps for T≤3w. Otherwise find the
first mark by scanning forward, testing any watched outputs.
Every [mark gap](terminal-section.md) is shorter than 3w. Decompose
the remaining time up to **3w before the target** into maximal
aligned dyadic intervals, omitting this step if the cutoff has
passed. There are O(log(T+1)) intervals. Call a block for each
one in order, skipping those passed by a previous overrun.
The final at most 3w sweeps are literal. A mark overrun never
takes the power beyond its target.

A block first tries an exact key. It then tries every pair
of candidate removals at the start, including one-sided choices.
There are O(n²) pairs. For each present key check the stored
depth and suffix record if applicable. To check a left insertion
X, use a watched power on X for the stored duration followed by
at most n further literal tests. After it passes, compute the
right output, if required, by powering the ordinary factors of
the visible parked suffix for that same duration. These powers
all start at the block clock t. Each has width at most w−b.
The [passage theorem](terminal-passage.md) proves the resulting
counts and end vertex, including the first-mark convention.

In a watched terminal block an exact entry with visits reports
failure immediately. Skip any nontrivial candidate with visits.
A nontrivial successful lift cannot pass through the packed
mark of this width. Its left word stays nonempty or its code
retains positive mass after the head at **every** mark. The
packed mark has neither property. An exact hit at the original
width cannot conceal a return either. All entries of that width
were completed earlier by the same root-watching traversal,
and a block reporting a stop is never stored.

On a miss, bisect the interval. Discard left halves already
passed, then follow the two children in order until the end or
a stop. A single tick of need requires one turn. Combine completed
children by adding times and visits and taking minimum depth.
Store the result under the shortened starting vertex and the
**original need** L. Computing the shortest permitted left side
again takes only watched powers followed by O(n) literal tests.
No table entry depends on the absolute clock.

One may also use a larger literal cutoff for short blocks and
powers. For (1) with large H use leaf=H and direct=H+3n in
the code. With polynomial H the default cutoffs work as well.

## Why failed attempts still occur near the packed orbit

Define a request's required end as the earlier of its normal
end and its first watched stop. For a block, the normal end
includes the overrun to the next mark. Children at the same
width never go beyond this required end. For a terminal stop a
literal turn can of course compute past the stopped tick, but
it spawns no requests for that overshoot.

In a successful lift, right powers see actual physical subrows
throughout, by [the independence proof](terminal-passage.md#the-right-powers-occur-in-the-actual-ordinary-row).
The same is true of a left test up to but excluding its first
positive output. All tests during shortening finish within
the completed block, apart from the O(n) literal checks.

The delicate case is a watched left power while **trying** an
entry. Let d be its own required duration, at most the proposed
passage time. Its isolated left row agrees with the actual left
part through tick d−1. Why could the enclosing request not have
stopped much sooner?

Every initial part of the proposed passage ending at a mark
at time j with j+n<d passes the left test, since its additional
deadline is at most n. The right depth test also passes on
that part. These lifts exclude a packed return and, when
watching the terminal, exclude visits by the candidate filter.
As all mark gaps are at most 3n−4, this proves agreement to a
mark at least d−4n ticks along, or gives a vacuous bound when
d≤4n. This mark is no later than the first mark at the requested
boundary since it comes from the proposed passage. Thus the
required end of the left power exceeds its parent's required
end by at most 4n. Final literal probes do not spawn powers.

Induct down a branch of the computation. After j reductions of
width every request agrees with a spatial subrange of the packed
lap from its starting time through all but at most its final
5nj required ticks. The assertion is vacuous for a shorter
request. The loss is at most 4n plus the possible last tick of
a failed test per descent. As j≤n/b, every completed block with
L>10n² gives a witness through floor(L/2) on the actual lap.
All required times are bounded by 4^n+O(n²) and have O(n) bits.

## Charging the work

Every expanded, completed block discovers its shortened key.
If that entry had already been present at the start, its lift
would have passed, including the cap, depth and visit checks.
The shortened trajectory is uniquely determined by that key
and the depth is unchanged by shortening. Duplicate discoveries
while an earlier call is still pending cost at most a polynomial
factor. The recursion stack has O(n) dyadic levels between
width reductions and at most n such reductions.

For a fixed range, dyadic span and starting offset t−a there is
one need L. The offset is less than 3n because it arises only
from an overrun, including after any skipped halves. Hence there
are only polynomially many triples. For any one triple the
starting times are on a grid spaced by the span, so the half
intervals in the definition of J are disjoint. Equal starts
give the same description. There are at most poly(n) J distinct
completed long keys.

It remains to charge the other calls. At a fixed width a power
starts O(n) blocks. A stopped traversal has only one chain of
stopped descendants, of length O(n). Hits have no same-width
descendants. All expanded long nodes outside that chain complete
and are charged above. With the larger cutoffs each short node
takes O((1+H) poly(n)) work including its smaller powers, which
are literal. All other nodes initiate only polynomially many
smaller powers. With polynomial H and the default cutoffs,
a maximal short subtree has only polynomially many same-width
nodes since completed leaves cover at least one tick each.
It therefore adds only polynomially many smaller power calls
per such subtree.

Consequently, starting with the root and the charged long
discoveries, all further branching costs at most

    poly(n)^O(1+n/b) (1+H) (1+4^b).

Keys and counters need polynomially many bits. A bit trie gives
deterministic polynomial lookup cost. This proves (1). The
Python reference uses a dictionary and recursive calls, so its
stack limit may need adjustment on very large inputs.

## Checks and scale

Run `python3 -m unittest test_terminal_table`. The tests compare
packed counts through width 24, check watched and ordinary
powers on all small rows, and include powers beyond 2^103.

The following runs used leaf=1, direct=0. Turns include all
recursive powers. Sweeps count the literal power loops and
searches for marks, excluding short tests during lifting and
the algebra inside the turn calculation.

| n | b | period | visits | entries | turns | sweeps |
|---:|---:|---:|---:|---:|---:|---:|
| 28 | 1 | 7,520 | 78 | 1,154 | 349 | 20,629 |
| 31 | 5 | 115,318 | 45,826 | 39,078 | 10,054 | 634,161 |
| 35 | 5 | 201,661 | 56,320 | 102,758 | 33,660 | 1,191,505 |
| 50 | 6 | 439,822 | 71,672 | 147,341 | 40,021 | 2,231,570 |
| 69 | 8 | 1,125,011 | 791,548 | 327,786 | 103,616 | 7,007,992 |

These runs establish reuse. The extra sweeps alone exceed
direct iteration here. Table occupancy includes short keys
and cannot serve as a measurement of J.
