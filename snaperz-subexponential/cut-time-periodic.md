# All ordinary realizations of one periodic controlled projection

Supply a primitive p-periodic loop of **controlled states** in width
m. An edge follows A or the stopped sweep. This includes loops with
changed arrows, repeated states in different contexts, or a permanently
zero lower terminal. Let c be the maximum position of particle m,
and choose a phase attaining it. Only three data are needed.

1. The value c.
2. The [four-letter interface](cut-time-excursions.md) F,D,U,J
   over the p steps starting at this phase.
3. Whether every proper prefix length of the lower word is balanced
   somewhere on the loop.

For k>=1, the [census](cut_time_periodic.py) counts ordinary cycles
on m+k particles projecting to this repeated state loop. It counts by
the primitive upper period, terminal-one visits in that period, and
erodibility. For a supplied size-s binary concatenation program of the
interface, the bit cost is

    4^k poly(m+k,s,log(p+2)).

This extends the [one-particle compatibility test](contact-lift-obstruction.md)
to many simultaneous lifts, ending with an ordinary upper orbit. The
lower loop is a promise. For an explicit short list of states the
helper `Loop.from_rows` checks each arrow and constructs the interface.
It assumes primitive input, including in the case where the interface
itself repeats with a shorter period.

## The classification

At the chosen phase, decompose the lift using anchor c,
one nonempty active Catalan word and m-1-c passive Catalan words,
of total width k+1. Every lift admits this anchor. Since the walk
returns to its maximum, the [excursion table](cut-time-excursions.md)
gives an active partial map on each possible width. These maps are
injective on their domains. Indeed fix the lower phase and any
passive completion. The upper power A^p is injective, the final
lower row is fixed, and the passive words take independent fixed
powers. Recovery of the upper row from these coordinates proves
active injectivity. Only widths allowing some completion are needed.

Every active q-cycle gives a joint lower and active cycle of period
pq. A full upper return forces the same entire future of lower
rows by determinism, hence takes a multiple of p even if several
phases individually repeat a state. At stride p the passive factors
advance independently. Consequently appending a passive cycle of
period l to a current cycle of period P gives gcd(P,l) cycles
of period lcm(P,l). This product count follows by dividing Pl by
the common joint period. Every compatible upper cycle appears exactly
once by uniqueness of the chosen lower phase modulo p and the forest
decomposition there.

When c<m-1, all upper cycles miss cut m-1 forever. Their terminal
count comes entirely from the last passive factor. Apply the
[width and period recurrence](cut-time-anchor.md#all-compatible-cycles)
to count them without enumerating all ordered width lists. Otherwise
the active factor has width k+1 and supplies all terminal visits.
For cuts smaller than m the balanced bits agree with the lower rows
because the first m ranks determine them. For the other k cuts take
the union of the excursion masks on the q edges. The upper orbit is
erodible exactly when all these bits occur together with complete
lower coverage, by the [contact criterion](contact-observer.md).
This proves all labels of the census.

As one example, the [obstructed controlled loop](contact-lift-obstruction.md)
at m=6 has c=5 and interface UUJDD. It has no ordinary realization
at k=1, one silent five-cycle at k=2, and two cycles at k=4 with
(period, visits) equal to (5,5) and (10,5). All are nonerodible.

## Shorter interface periods

Even when the lower state period is unavailable, the interface gives
a period bound on the **last k particle positions** of any periodic
ordinary realization. If d is an interface period, these positions
have a common period dQ with

    Q <= Catalan(k+1).

The position of rank m also repeats every d, since a nonzero
displacement repeated indefinitely is impossible on a finite row.
At a maximum, the active factor therefore follows the same partial
map every d ticks, independently of any changes in the first m-1
positions. The passive factors follow fixed powers. The chosen upper
trajectory is periodic, so the tuple of factors lies on a cycle of
this map. Its length is at most the product of the Catalan numbers
of the factor widths. Concatenation is injective for given widths,
so this product is at most Catalan(k+1). The excursion rules determine
all intermediate tail positions from this tuple and the interface.

In particular the primitive upper state period divided by the
primitive projected state period is at most Catalan(k+1). When a J
occurs and c=m-1, this bound can be lowered to
Catalan(k+1)-Catalan(k). Take a segment containing that J between
consecutive visits to c. At its start the active head must exceed
one. Otherwise a J at c is impossible, and in an excursion strictly
below c the head-one branch forbids every interior J. Thus successive
d-blocks at this phase have at most the stated number of different
active inputs.

There is a canonical limitation. For any m>=2 on the packed-root
orbit, position zero of particle m occurs in runs of length at most
n-m+1. At such a phase the head has at least m units and drops by
one per sweep until the run ends. Equality occurs once per lap,
precisely at the packed root. The position history therefore has
the whole primitive canonical period, as does its interface. A
shorter cyclic period cannot compress it. A small concatenation
program for one complete interface could still help, but discovery
of such a program remains open.

Run `python -m unittest test_cut_time_periodic`. The tests compare
the complete realization histograms above every projected loop
observed through width eight and include the empty width-seven
realization set in the controlled example.
