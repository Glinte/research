# Which active cuts admit finitely many prefixes?

At each physical cut h follow successive [active pulls](peak-gap-active.md)
starting with the canonical prefix U_h, the decoding of h ones.
Allow any positive pile at each pull. The set of reachable earlier
prefixes is finite **exactly** at

    h = 1, 2, 3, 4, 7, 8, 16.

In fact at every other cut the **third** pull alone gives infinitely
many distinct prefixes. This remains true using actual packed laps
at width h+1 with varying mass. Requiring the width to equal the mass
gives a [sharp uniform bound](wall-opening.md) on the first two
pull phases relative to the all-ones row.

The [algorithm](wall_kernels.py) gives a quantitative result. The
number of pushes between the second and third pulls is always the
incoming pile clipped at an explicit bound. It also gives the
duration except on at most 15 pile sizes per cut. All the exceptional
cases have a common first-event formulation. Merely simulating those
waits need not be cheap.

## Timings

Take mass h+a with a>=1 at width h+1. Start at

    O_h || (a),          O_h = (1,...,1),

the ordinary phase h+a-1 from the packed root. The active pull
with earlier prefix U_h is at phase -h from that root. From it the
earlier prefix at the next pull is independent of the pile by the
[wall rule](wall-cut.md), since the all-zero address is W-fixed.
It is the same prefix as the first pull in our new time frame.
Thus the following table also applies at the second active prefix
with an arbitrary arrival a, independent of any further suffix.

Use these times relative to the displayed starting state.

* g is the last time before the terminal pile first clears.
* s is the first time it is positive again after clearing.
* t is the last time before this second run clears.
* b is its mass at t.

In [wall notation](wall-stacks.md) the outside duration from the
mate of the all-zero address is s-g. The subsequent positive
duration is t-s and the new address has first mass h+a-b+1 and
initial duration t-s+1-b. Thus determining b separately still
determines the first mass even when a clock remains expensive.

### Finite cases

At h in 1,2,3,4,8,16 use g equal to 0,1,0,5,15,435 respectively,
s=2h+g, b=a and t=s+a-1+g. These are the [unimodal
kernels](unimodal-return-kernels.md), with just one active prefix.
At h=7 use g=0, s=16, b=a and t=15+a by the
[two-prefix return](peak-gap-active.md#4-examples).

### All other cases

In every remaining case b=min(a,C). The cap depends on h modulo
16 as follows.

| h mod 16 | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| C | see below | 434 | 431 | 430 | 423 | 4 | 1 | 420 |
| h mod 16 | 8 | 9 | 10 | 11 | 12 | 13 | 14 | 15 |
| C | 405 | 14 | 11 | 10 | 3 | 4 | 1 | 1 |

At multiples of 16 above the finite range, C=1421 at h=32,
366325 at h=64, 4413 at all later multiples of 32 and 1 otherwise.

At **odd** h one has g=0. The remaining times are

| Condition | s | t |
|---|---:|---|
| 1 mod 4 | 2 | a+1 if a<C, otherwise the value below |
| 3 mod 8 | 6 | 5+b+[a>=C] |
| 7 mod 16 | 16 | min(a+15,436) |
| 15 mod 16 | 436 if a=1, else 32 | s |

The missing t at 1 mod 4 is 12 for C=4 and 30 for C=14.
For C=434 it is 466 at h=17 and 450 thereafter.

At **even** h let k be the largest of 2,4,8 dividing h. Write
f=1,5,15 respectively. Put g=f except that g=435 at multiples of
16. Then s=g+2k. Set q=s+C. The second departure obeys

    t = q-1             if a>=C,
        s+a-1+f         if a+f<C.

In the remaining case set u=C-a in [1,f]. Start with the balanced row

    G^(q-1) O_h || A^u O_k

of width h. Here G sweeps and deletes a final singleton and A sweeps
without deleting. If its first positive terminal time under A is
j>=1, the answer is t=q-2+j. This probe uses only the one width-h
state and the endpoint can be recovered in the same run. For example
at h=24 and a=395 it gives t=4686 despite s=31.

The [packed event counter](event-clock.md) completes these
exceptional waits. At h=120 and a=392 a
[reflection certificate](wall-reflection.md) gives j=371237019715
and t=371237020149.

## Proof of clipping and the timings

The [concatenation rule](erasure-profiles.md) writes the ordinary
row at time i as

    G^i O_h || z_i,      z_0=(a),    z_(i+1)=A(1^d || z_i)

where d is the next erasure bit of O_h. An arriving one absorbs
the head of z_i, leaves a zero after it and sweeps the remaining
tail. Thus terminal tests can be made from only the erasure bits
and the shorter z. When its initial length is one the absorption
gives (a+1,0).

For even h outside the finite cases the first k+1 erasure ticks
of O_h are

    g+1,...,g+k, q.

The finite verification appears below. Thus the first departure
is at g and z at tick g+k is a packed pile of k+a on k+1 sites.
There is no new arrival until tick q. The pile expands from the
left, reaching the terminal at s=g+2k and adding one there per tick
until the terminal contains a at time s+a-1, if reached before q.

For a>=C the suffix at q-1 is (a+1-C,1^(k-1),C).
The singleton arriving at tick q absorbs its head. The remaining
odd number of ones clears the terminal at that tick since the
last one pulls C. This proves both formulas in that case.

For a<C, at s+a-1 the prefix of length h is balanced and ends in
O_k. The terminal stays at a until that prefix sweeps to a terminal
one. The older eroding prefix still sends nothing until q. The
k ones take f+1 sweeps to their own first positive terminal, so
when a+f<C the test succeeds before q. Otherwise at q-1 the
earlier prefix is exactly the exceptional row displayed above.
It evolves in isolation up to its first success, which must occur
since the ordinary lap is periodic and includes a clearing. This
proves all the even rules.

For odd h outside the finite cases the certificate runs the suffix
recursion through tick 467 for 1<=a<=469, stopping on clearing the
second run. This suffices for arbitrary a. On increasing a above
469, the additional units stay together on the marked pile.
An arrival adds one to that pile and an ordinary tick costs at
most one, so throughout these 467 steps it stays large enough to
make the same decisions. After the first arrival it stays strictly
before the terminal. The timings and the resulting pile at the
terminal are therefore unchanged.

For the width reduction, equality of erasure records through a
given horizon persists on appending one singleton to both words by
[queue composition](queue-cycles.md). Direct erasure checks equality
for widths 32 and 64 through tick 467 and widths 96 and 128 through
4864. Thus the odd checks need only h<64. For even h the first
k+1 erasures are checked literally through q at each representative
below 128, including the exceptional h=64 through 366776. Every
larger width has q<=4864 and can use its representative in [96,127].
The small first terminal times f+1 are checked by the same procedure.

Finally the terminal clearing is a pull of a positive pile, so the
mass of the prefix just before it is h+a-b. At every finite C
these masses are pairwise distinct for all a>=C. This proves the
claimed exclusion even with the two successive arrivals forced to
come from one packed lap. In particular no larger finite set of
prefixes extends the seven listed cuts under unrestricted arrivals.

Run `python3 -m unittest test_wall_kernels`. The finite checks
include the full classification, comparison to ordinary trajectories
and wall addresses, and arithmetic on 4000-bit arguments. The
function `runs` uses O(log(h+a+1)) bit operations, returning the
offset u instead of running any exceptional wait. The function
`complete` also evaluates that wait by literal sweeps. For larger
cases [the event counter](event-clock.md#completing-wall-runs)
provides packed evaluation, endpoint recovery and checkpoint replay.
