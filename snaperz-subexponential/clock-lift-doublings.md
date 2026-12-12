# A gap between successive spatial doublings

Consider **any** branch of the [singleton queue cycle tree](queue-cycles.md).
Call a level t a doubling if its input cycle length d becomes 2d at
t+1. The root at t=0 is one such level.

**Theorem.** After a doubling at d >= 8, the next doubling is at
least 34 levels later. This includes the actual
[all-one bulk](erasure-bulk.md). The bound is uniform in d and t.
The small positive gaps 4 and 10 from levels 1 and 5 are the only
possibilities below 34, with old periods two and four respectively.

Here is a finite test for short gaps. It deals with arbitrarily
many primes of arbitrarily large length by a graph and one
excess-mass prefix. The test only needs 16 pairs of input bits per
queue. It gives no upper bound on the time until a new doubling.

## Pairing on every branch

For a queue q, let f_q(a) be the output bit on input a. A cycle at
level t consists of cyclically ordered queues after t steps, the
output stream of each serving as the input stream of the next.
Their concatenation is a primitive Catalan tile W of width d.
Empty queues copy their input. A doubling occurs exactly when
f_W is a flip, by the cycle lift rule.

Say a prime is shallow when it is a singleton or has form

    (2) || O_r || (0),         r >= 0.

On a nonsingleton prime P(v), input one gives output zero and
input zero gives one exactly when v consists entirely of ones,
by the [prime gate identities](prime-slices.md). Indeed leading ones
in v peel off as singletons, and a head >=2 in the remaining v
gives a prime ending in zero. A singleton itself has flip output.
Thus f_q is nonconstant exactly when every prime of q is shallow,
and then it flips once per prime.

On any cycle, every input has equal bits at positions 2j and 2j+1
whenever both are available, for j>=1 with positions counted from
one. After odd tick 2j-1 every nonempty queue lies in the staggered
sector S_1. At tick one this follows from the singleton transition.
For the induction, a pair 00 or 11 fed to S_1 gives equal output
bits and a new S_1 or empty queue. These are the paired updates
G^2(q) and G^2((2,0)||q) from the
[reset calculation](clock-lift-records.md).

Suppose some drive on this pair is unequal. Then every drive on the
cycle is unequal, since equality propagates. Write a for a first
input, b for its output and y for the queue after that bit. The
second output must depend on its input since a matching second input
would yield b. Thus y has only shallow primes. For every nonempty
starting q there are just three cases.

* If a=1 then y starts at head at least three, impossible.
* If a=b=0 then y=A(q) lies in the aligned sector S_0 and ends in
  zero. In such a word any first nonsingleton shallow prime would
  start with a two either at an aligned pair start or following a
  singleton. Both violate the good-pair condition. The word cannot
  consist entirely of singletons since it ends in zero.
* If a=0 and b=1, this one reaches the next nonempty queue, giving
  the first impossibility.

Some queue is nonempty since the total width is d. This proves the
induction. It also excludes doubling at a positive even level, since
both extended values of the last bit would occur over the same base
word. In S_1 all balanced cuts have even width. Thus at any positive
doubling level W is an **odd** number of primes of the forms

    P_l = (2) || O_(2l-2) || (0),       l >= 1.             (1)

## A graph for a proposed gap 2k

Take two consecutive doubling levels at positive times t and t+2k.
There are two copies of the old W in the projection of the next
cycle of period 2d. No intervening lift changes this period. Process
the 2k extra bits after level t through each prime of both copies,
using composition of driven queues. At the end every resulting
nonempty factor has only shallow primes, since this is true of
the entire tile at t+2k. Each copy receives paired bits and has
paired outputs at all prime cuts. At corresponding cuts in the two
copies the first incoming bits are opposite. Indeed f_W flips the
first bit and each f_(P_l) flips it again at the corresponding
prime in both copies.

Use one binary digit per pair. A vertex consists of two k-digit
drives (a,b), the first starting in 0 and the second in 1. Denote
the output words through a P_l by F_l(a), F_l(b). Add the edge

    (a,b) --> (F_l(b),F_l(a))             with label l

only if both final queues pass the shallow test. The order changes
because P_l flips the first bit. One full traversal of W gives
a closed walk of odd length. Indeed the copies exchange at the end,
and ordering by the first bit restores the initial vertex. We may
therefore keep just edges inside strongly connected components
containing an odd closed walk. A component with a two-coloring
across every directed edge has none.

To reduce the graph, begin with the first digit of the two drives.
Use for each l only prefixes of drives which pass the final test at
the full horizon. Output prefixes are well defined by causality.
Keep only the indicated components, extend both drives by one digit,
and repeat. Every required odd walk projects to an odd walk at each
shorter length, so this loses none. This graph construction is
conditional on a finite cutoff on l.

## The cutoff and finite verification

For every l>=11 the prefix

    u = (2) || O_20

of P_l has excess mass one. On any paired drive beginning in 11 the
calculation on u alone is legal for 32 ticks. At **each** positive
even time through tick 32 its queue fails the following necessary
test for a prefix of a shallow S_1 word. A nonempty word must start
in two, with two after a zero and zero or one after any positive
entry. These claims are checked directly by trying every such drive.

The prefix proof works also inside P_l. Until the isolated sweep
exports more than one, the full word has the same retained prefix.
A zero does nothing at its boundary and a one is the incoming
singleton for what follows. The suffix has mass at most width on
all its suffixes and keeps that property under the updates. The
prefix cannot empty since its excess mass persists. This proves
failure for **all** l>=11 by examining only u. This use of a
[legal excess prefix](overflow-clock.md) is independent of the
actual period of the underlying tile.

For l=1 through 10 use the same test on the full final queues. The
[verifier](clock_lift_doublings.py) computes every even gap through
32. Exactly two final graphs are nonempty. Writing the paired inputs
as integers padded to k binary digits, each has one self-loop.

| Gap | Vertex | Label |
| ---: | --- | ---: |
| 4 | (0,2) | 1 |
| 10 | (0,24) | 2 |

The old W must therefore be a power of P_1 or of P_2. Primitivity
forces the first powers. The actual first three positive doubling
levels are 1, 5 and 15, so both gaps occur. This proves the theorem.

Run `python clock_lift_doublings.py` and
`python -m unittest test_clock_lift_doublings`. Tests include the
full graph certificate, direct unpruned graphs at short horizons and
the sector test on all small primes and products. No cycle catalogue
beyond these calculations is required.
