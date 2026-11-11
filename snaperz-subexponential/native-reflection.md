# A complete outward-and-returning native excursion

For every multiple k of six with k>=24, the single-deficit state at its
driver has an exact 6k-sweep transformation. A front crosses the old
clock, scatters at the receiver, and sends excesses two and four back
through the new clock. Their arrival phase is independent of k. The
complete endpoint has a constant-size repeated-block description, and
there are zero terminal-one visits throughout the excursion.

This advances the [delay-line identity](native-delay-line.md) beyond its
first overflow, through an interaction at each end of an arbitrarily
long line. It is still one interval identity. The returned boundary word
differs from the initial word, so it cannot be iterated as a period
formula. The family is noncanonical, and the general counting goal
remains open.

## 1. The exact transformation

Concatenation is written by juxtaposition; a superscript on a word means
repetition. Define

    D = (0,4,5,5,5,5),       W = (5,5,0,4,5,5),
    R = (0,0,1,1),           T = (1,3,0,0,0,0,1,1,1,1),
    B = (1,3,0,4,1,1,0,8,0,8).

For k=6m+24, m>=0, let

    X_k = (1,1,3,3) D^(k/6) R 0^(3k+2),
    Y_k = B W^(k/6-1) T 0^(3k-4).

Both words have mass and width N=4k+10. They are Catalan and belong to
the aligned even sector. The theorem is

    A_N^(6k)(X_k) = Y_k,
    sum( (A_N^t X_k)_(N-1) : 0<=t<6k ) = 0.

The endpoint also has terminal coordinate zero. The initial state is
exactly the head-arrival state of any single two-unit deficit in the
earlier k-cell delay line. A deficit initially at positive-site rank a
therefore reaches Y_k after 6a+6k sweeps, with the same zero readout.

## 2. Two clocks and a moving front

Write f=(1,1,1,1,0,-4), with temporal indices modulo six, and q_t=f_(t+2).
The old clock D takes and emits f. The new clock W takes and emits q.
A negative input is a pull from the left; whenever the prescribed input
is -4, the relevant first cell must actually contain four. The local
certificate explicitly checks this boundary condition.

Let E=(5,5,5,5,5,5) and F=E D E. The outgoing front satisfies the driven
six-sweep identity

    F D  ->  W F,

with incoming q and outgoing f throughout. It consumes one old block,
leaves one new block, and moves six coordinates right in six sweeps.
The complete gate trace has fixed size, independent of the line length.
At the only pull against the next block, both D and the old receiver R
present four; hence the same identity applies at the last old block.

The ten-cell driver has three six-sweep phases:

    C_0 = (1,3,0,2,1,5,0,4,0,4),
    C_1 = (1,3,0,4,0,0,3,1,3,5),
    C_2 = (1,3,0,4,1,1,0,6,0,4).

With a new-clock block on its right it advances C_j -> C_(j+1 mod 3),
emitting q. Thus the driver has period eighteen while the bulk has
period six. A fixed 24-sweep kickoff gives

    X_k  ->  C_0 F D^m R 0^(3k+2).

The initial 28-cell calculation emits f, so the untouched old-clock
suffix follows its usual six-cycle during this kickoff. After m front
steps, at time k=24+6m, the state is

    C_(m mod 3) W^m F R 0^(3k+2).

## 3. Receiver scattering and unbounded packet amplitudes

Under incoming q, a fixed receiver calculation takes 108 sweeps:

    F R 0^12  ->  V W^2 T 0^6,
    V = (7,9,0,4,5,5).

Every left pull during this calculation removes exactly four units;
there is no earlier feedback into the new clock. The right output is
identically zero, so any further zero padding is untouched. The new
receiver T itself repeats after six driven sweeps, also with zero right
output. These are constant-size, fully checked gate calculations.

The two excesses in V can travel back without enumerating the history.
In fact, for every a,b>=0, put

    V(a,b)=(5+a,5+b,0,4,5,5).

There is a universal driven identity

    W V(a,b)  ->  V(a,b) W        in 30 sweeps,

with incoming and outgoing q throughout. The proof does not sample
amplitudes: it propagates affine expressions in a and b through all
360 gates. Every branching value is identically zero, identically one,
or has nonnegative coefficients and constant at least two. This proves
the identity for all nonnegative amplitudes. Even amplitudes preserve
the native sector.

The mechanism is the earlier deficit transport with positive excesses.
At a background-five cell, a push stays a push. At a background-four
cell, a singleton on its left pulls all its mass, moving the excess left.
The destination was zero, so packets retain their order and separation.
Each six-cell block has five positive sites; crossing it takes thirty
sweeps. Here a=2 and b=4.

At time k+108 the full state is consequently

    C_(m mod 3) W^m V W^2 T 0^(3k-4).

Move V left across m blocks, paying 30m sweeps arithmetically. The driver
has advanced another 5m six-sweep phases, so its index is m+5m=0 modulo
three. At time k+108+30m=6k-12 the state is

    C_0 V W^(m+2) T 0^(3k-4).

This is the phase cancellation that removes the length parameter from
the final collision. One last fixed twelve-sweep calculation gives

    C_0 V  ->  B W,

emitting q throughout. The remaining blocks and receiver repeat twice.
The total clock is

    24 + 6m + 108 + 30m + 12 = 6k.

The two returning packets first alter the driver at times 6k-8 and
6k-2, when its pull removes six and eight units respectively instead
of four. The twelve-sweep absorption calculation verifies these
microstep timings as well as the final word.

All right-boundary outputs in this construction are zero. The global
terminal coordinate therefore stays zero for the entire interval.

## 4. Constructor, proof certificate, and scope

[native_reflection.py](native_reflection.py) constructs X_k, Y_k, and the
intermediate milestones as constant-size lists of repeated words. A
coordinate query uses a constant number of arithmetic operations on
O(log k)-bit integers. Explicit materialization uses O(N) coordinate
work; the endpoint constructor performs no source sweeps, no smaller
orbit search, and no work proportional to the 6k clock. Literal replay
would use 6k(4k+9) local gates.

`reflection_certificate` checks 5,592 scalar local gates and the 360
affine packet gates. The checks expose the boundary fluxes and verify
the values available at every reset. This is why the fixed calculations
compose across arbitrarily many blocks. The kickoff also checks the
case where the receiver immediately follows its 28-cell prefix.

This theorem covers k divisible by six and k>=24. It makes no assertion
for the other residues. It does not claim that 6k is a primitive period
or a return to X_k. Although the first reflected excursion is now closed,
iteration would require a transformation starting from B and T. These
new boundary states are part of the output, not discarded as harmless
phase information. Canonical coverage remains excluded by the earlier
prefix certificate for the orbit containing X_k.

## 5. Independent verification

Five tests pass. The [scalar audit](results/native-reflection.json)
replays all 45 eligible delay lengths from 24 through 288, checking
every milestone, terminal coordinate, alternating sector, and first
returning-packet time. These checks use 42,120 source sweeps and
33,219,720 source gates, separately from the local proof certificate.
Nine further controls compose the earlier single-deficit transport
with the complete reflected excursion.

At delay length 1,200, the 4,810-cell endpoint replaces 7,200 source
sweeps, or 34,624,800 local gates. A separately charged replay verifies
the complete interval and both packet arrivals. The constructor itself
only materializes 4,810 coordinates. A symbolic control uses k=6*10^100
and a supplied deficit rank, with no source sweep or full-state
materialization. Eight source hashes accompany the audit.

## 6. Bounded continuation: the three clock words do not persist

The [continuation diagnostic](results/native-reflection-continuation.json)
replays X_120 through time 2,040, with 997,560 scalar gate evaluations.
At each multiple of 120 starting from the proved endpoint time 720, it
examines six-cell blocks beginning at positions 4,10,...,118 in the
original delay interval. The three tested clock words are D, W, and
(5,5,5,5,0,4).

At time 720 the longest constant run has nineteen W blocks. At times
1,440, 1,560, 1,680, 1,800 and 1,920, the longest runs among the three
words have lengths 16, 7, 3, 2 and 1. At time 2,040 none of those aligned
blocks is any of the three words. Every terminal coordinate remains zero
through the sampled interval; the maximum observed occupancy is nineteen.

This makes a persistent three-word clock with merely changing endpoints
an inadequate description of this continuation. It is a single bounded
diagnostic, not a proof of unbounded controller growth or an obstruction
to other alignments, clock families, or compressed transformations. The
proved first-reflection rule remains valid. A further closure attempt
would need an enlarged structural description; repeating the original
rule on its new boundary words is still unjustified.
