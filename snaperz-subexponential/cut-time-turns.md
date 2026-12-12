# Falls reveal hidden pile sizes and bound positional periods

Number particles from one and positions from zero. Follow any ordinary
Catalan orbit, writing r(t)=p_m(t) for a retained rank m<n. Put k=n-m.

**Turn rule.** If the next step from time t is a fall of r, count
all stationary steps from t up to the first later rise. The count is

    e(t) = number of particles of rank >m at position r(t) at time t.   (1)

The stays need not be consecutive. The same rule holds at any phase
when particles m-1 and m coincide, including a zero count when the
very next step is a rise.

**Period bound.** Let r be nonconstant with period d, and choose a
departure t from its maximum by a fall. The last k position histories
have a common period dQ with

    Q <= a/(2B-a) binom(2B-a,B) <= Catalan(k),
    B = k+1,          a = e(t)+1.                                   (2)

The [earlier bound](cut-time-periodic.md#shorter-interface-periods)
used four-letter controls including a distinction between free and
suppressed stays, and gave Catalan(k+1). Here the position record
alone suffices. One can use the best bound across maximum departures.

For k=1 this proves that the primitive last-position period **divides**
the primitive penultimate-position period whenever the latter position
is nonconstant. With both positions nonconstant, the last-position
history is uniquely determined by the penultimate one, including phase.

## Proof of the turn rule

A fall pulls the entire pile from the old site. It preserves the
number e of extra particles at the site of rank m and leaves ranks
m-1,m together. Whenever those ranks coincide, a further isolated
step on the first m particles must be a rise or fall by the
[particle rule](controlled-peak-recursion.md). Each actual stay must
then be a suppressed rise. The gate at that site sends one particle
to the right, with m-1,m still together. It decreases e by one.
A rise occurs precisely on an isolated rise with e=0. Thus every
initial extra particle is accounted for by exactly one stay before
the first rise. This rise exists after any fall by periodicity.
Starting with m-1,m already together it also exists, since there
are only finitely many possible consecutive falls and stays.

## Why the positions alone give a period

In the [anchored forest](cut-time-anchor.md) the two kinds of
stationary step have the **same update** when they occur. If the
current anchor is c and r=c, both use y -> A y. In a suppressed
rise the extra particles at c send one unit right while the first
m particles stay at c or farther left. This is precisely the sweep
on y starting with its head greater than one. If r<c a suppressed
rise cannot occur. A stationary step then acts by
y -> 1 || A(y[1:]). Thus for a promised actual position word the
update needs no distinction between F and J. For *validating* a
controlled projection the distinction is still necessary.

Choose c=max r and start at the departure in the theorem. At stride
d use the [closed excursion rule](cut-time-excursions.md) with all
stays read as F. The anchor returns to c at each stride. The active
Catalan word has a fixed width b and the other factors have fixed
widths summing to B-b. Each d-block uses the same deterministic map
on this tuple. The actual tuple is periodic by finiteness of the
ordinary orbit and has no transient. At each stride the active word
has head a by (1).

Concatenating the factors without their separators gives a Catalan
word of width B and head a. The known widths recover every factor.
Hence the tuple period Q is at most the number of such words.
The tail after a head a is parked with deficit a-1 and therefore
splits into a Catalan factors of total width B-a. The
[forest coefficient](cut-time-lifts.md#closing-an-entry-and-charging-the-work)
gives the first bound of (2). Its ratio at consecutive positive
heads a+1 and a is

    (a+1)(B-a) / (a(2B-a-1)) <= 1,       a<B.

At a=1 the count is Catalan(B-1), proving the second bound.
All intermediate tail positions repeat as well by the common input
word and the deterministic updates. For k=2 the value Q=2 is
attained. On the ten-cell orbit through (1,1,2,0,1,1,2,0,1,1)
the last three position periods are 35,70,70.

## Recovering the last position

Take m=n-1 and write q=p_n. At the maximum departure c an actual
nonconstant q must have

    q = c+1-e(t).

Indeed a q>=c+2 stays fixed forever by the particle rule. If the
penultimate particle ever reaches n-2, this constant alternative
is excluded by the rank bound. From each new penultimate position R
the update of q simply swaps R and R+1, leaving all other positions
unchanged. To see it, the old q is at least R, since a lower rise
requires separation. The rank gate pushes at equality, pulls at gap
one and is idle at larger gaps.

The [algorithm](cut_time_turns.py) finds a maximum departure in a
periodic positive-time word supplied by a concatenation program.
It skips whole nodes until the first subsequent rise using their
first and last positions and a flag for any internal increase.
Elapsed ticks minus net fall give e. It then composes the swaps on
the rotated word, emits a program of output positions, and restores
the original phase. For size s and period d this uses
poly(n,s,log(d+2)) bit work, including terminal counts. This decoder
assumes a realized pair of nonconstant histories. It does not test
whether an arbitrary proposed penultimate word has such a realization.

Divisibility can be strict even for an erodible state. Append one
to the [width-27 section example](root-terminal-observation.md#3-a-terminal-period-can-be-too-short-even-from-a-section-input).
The word

    (18, 0^16, 3,0,1,0,3,0,0,1,1,0,1)

is erodible by append-one closure. Its penultimate period is 468
and last-position period 234. This also follows by the
[even-run extension rule](ordinary-payload-extensions.md) on the
two-one runs and one direct lap checking the penultimate positions.

Run `python -m unittest test_cut_time_turns`. The tests verify (1),
(2) and the decoder over every ordinary orbit through width nine,
both examples, and a compressed word of 10^400 laps. On a canonical
orbit n>=3 the penultimate position already has period p_n by its
unique maximal zero run. A cost bound for producing that history is
still needed.
