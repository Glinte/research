# Count all finite mass projection windows above one lower source

Let u be a Catalan source of width m, k>=1, n=m+k. Supply the positive-time
last positions of its ordinary orbit for H sweeps as a binary concatenation
program of size s. For **every** Catalan x of width n projecting to u put

    h(x) = largest h<=H for which P_m A_n^t x = A_m^t u for 0<=t<=h,
    b(x) = sum of terminal-one visits on x at times 1,...,h(x) modulo two.

The [algorithm](cut_time_lifts.py) counts these sources by (h,b) in

    4^k poly(n,s,log(H+2)) bit work.                            (1)

The number of possible sources can be much larger than 4^k times a
polynomial. For example take u to be the packed root and place the
remaining k particles in any k distinct sites from 1 through m. The
individual position bounds hold and there are binom(m,k) such lifts.

A supplied periodic last-position word also suffices to classify **all**
finite lifetimes, without an a priori bound on the number of lower laps
to run. This word can have smaller period than the lower states.

## Sweep the possible anchors

Use the notation of [the anchored decomposition](cut-time-anchor.md).
Each x has a unique starting anchor c=max(r,s'-1), where r is the
lower last position and s' the first added position. It has a unique
active Catalan word v of width w>=2 and D=m-1-c passive Catalan
words. They use total width B=k+1. When c>r the head of v must be one.
These conditions are sufficient, by the inverse construction there.

Try all initial anchors from r through m-1. For a fixed choice, ignore
the final descent for now. Each subsequent increase occurs at a
deterministic first tick, namely the next isolated lower last position
greater than c. Until that tick use the partial injection

    T_1(v)=A v,         T_0(1 || z)=1 || A z

with the new bit [lower last position = c]. Read each intervening
chunk by its [partial product](two-cut.md), storing the endpoint,
number of accepted ticks and terminal sum on each active state. A
program for the chunk is obtained by skipping whole nodes, using their
precomputed maxima to find the first excess. There are only O(m)
chunks per initial anchor.

Maintain a count by active word and, when D=0, terminal parity so
far. Passive words still present are **free choices**, omitted from
the count until used. In particular with D>0 there is no restriction
on their widths except the unused budget B-w. This is valid because
up to use each passive word has followed an independent ordinary
permutation. At an increase or a stopping time one may choose its
current phase instead of its initial phase.

If the chunk finishes and there is a higher letter, a head larger
than one causes immediate failure. For a head of one, absorb the
first passive word z at that letter. Select any j=|z|<=B-w, requiring
equality when D=1. Enumerate z of that width. The new active word
of width w+j is obtained by dropping the head one of the old active
word, appending zero, incrementing its head, appending z, then
sweeping the result. Add the previous count to this new entry at the
next anchor. When D=1 this consumes the last passive word, so charge
its positive-time terminal parity from time 1 through the previous
tick, then charge the new active terminal on the consuming tick.
Before that consumption the last passive word supplied all terminal
visits, including the convention of zero visits for an empty word.

If a lower letter first rejects inside the chunk, the step itself
agrees and starts the final descent. Read consecutive decreasing
positions starting with that letter. These and only these remaining
steps agree. The next rise fails, and the number of decreases is less
than m. If D=0 at the rejection, use the active terminal sum up to the
rejection and then sweep the tail after its head once per decrease.
The extra zeros inserted by each decrease lie to the left of this
tail. If D>0 the original final passive word still supplies the whole
terminal trace.

## Closing an entry and charging the work

When no more increases are accepted, let h be the total number of
agreeing ticks. This includes reaching H without a failure. With
D=0 record the accumulated parity. With D>0 choose j<=B-w for the
last passive width. The number of ways to fill the D-1 intermediate
slots with remaining width a=B-w-j is

    [z^a] C(z)^(D-1),     C(z) = 1 + z C(z)^2.

For exponent e>0 this is e binom(2a+e,a)/(2a+e). Indeed write
C^e=C^(e-1)+z C^(e+1) and induct by total degree then increasing
e, with exponent zero giving the unit series. The expression satisfies
this recurrence by Pascal's identity and has constant coefficient
one. Independently enumerate the final words of width j, weighting
by their terminal parity over h ticks. Sum the products into the
histogram at h.

For any width j and duration t used above, build the ordinary
permutation power on that shell by repeated squaring with additive
terminal statistics, then index by **final** state. This takes
4^j poly(j+1,log(t+2)) bit work and includes all possible chosen
words. Widths zero and one are immediate. For each of at most 4^w
active words, this cost, or the cost of merging with all next words
of width j, occurs only under w+j<=k+1. This proves (1), including
duration queries that differ for different active words. Counters
have O(n+log(H+2)) bits and Catalan ranking or ordered tables suffice
for deterministic indexing.

## A finite bound for periodic drivers

Suppose the lower last positions repeat with period d from the start.
If they are constant, choose their value as anchor at all times and
use only T_1. Every lift agrees forever. Otherwise choose a departure
phase t in 0,...,d-1 at the maximum with a smaller next position.
Any lift agreeing so far admits the maximum as anchor, so there are
no further increases. Observe the same phase at stride d. For a copy
of this departure to avoid starting the final descent the active
head must be one. At fixed active width w there are exactly
Catalan(w-1)<=Catalan(k) such states.

If Catalan(k)+1 copies pass without a rejected letter, two of those
active states agree. The intervening positive-time bits repeat, so
the same active path runs forever. Otherwise a rejected letter occurs
by the last of those departures, possibly at another phase between
them. The final descent lasts less than d, because a strictly decreasing
run cannot include d steps of a periodic walk. The first failure,
if finite, therefore occurs by

    (Catalan(k)+2) d.

When applying the finite census to a complete repeating driver, use
this many ticks by binary repetition. This still satisfies (1) with
s the size of one driver period and log(H+2) replaced by O(k+log(d+2)).
The survivors can have different full periods. For the period and
visit distribution given a primitive lower **state** lap, use the
[compatible cycle census](cut-time-anchor.md#all-compatible-cycles).

For example u=(2,2,0,0), k=3 and d=3 give 48 lifts. Of these 20,
14, 4 and 1 first fail at times 1, 4, 7 and 10 respectively. The
other nine survive forever. The finite parity at each horizon is
returned directly. The cost of discovering a compressed driver and
handling changes of lower trajectory at the failures is still open
for the packed root.

Run `python -m unittest test_cut_time_lifts`. This checks every lift
through width eight at three horizons and a program with 10^120
copies of the example lap.
