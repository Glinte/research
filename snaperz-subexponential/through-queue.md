# Counting fixed-width queues for a positive periodic drive

Let w be a binary word of length p with r>0 ones. On step t, sweep
`1^w[t] || x` and erase its terminal one if present. Require that the
erasure bit equals w[t] at **every** step and that the queue returns to
its exact starting state after p steps. The queue stays at constant
width n. Its spatial word repeated cyclically gives a ring solution
`F^p x = S^(-r) x`, by the [closed carrier identity](queue-cycles.md).
Here F is the inverse ring map and S the left shift.

**Theorem.** All widths can be counted by a single finite graph
constructible in exp(O(p)) bit operations. The number of frontier
profiles is at most

    (9/2)^(p-r) 4^r.

There is no erodibility assumption or externally chosen height bound.
The starting-state count at width n is the (o,o) entry of the nth
power of the adjacency matrix. The width series is rational, and it
is decidable whether the count ever exceeds one at a single width.
In that case it grows exponentially along a subsequence of widths.

The [algorithm](through_queue.py) finds the **first branching drive**
at p=11. Up to rotation it is uniquely `00000001011`. With the optional
height cap three the first is at p=15, uniquely `000000000000011`.
These gave the [critical code](critical-shift.md) and
[mixing construction](height-three-shift.md). The optional staggered
sector at phase zero gives 128 words at width 48 for `00000000001111`.

These minima concern closed queues with constant width under a specified
positive drive. The theorem does not require that every travelling
ring solution admit such a cut. Nor does it require that a periodic
point of a queue as a map on **streams** return the finite queue state.
The canonical counting question still calls for a clock bound or a
different treatment of long periods.

## 1. Every cut automatically touches zero

Write X_t for the width-n queue before bit w[t], with X_p=X_0.
The prefix surplus at cut k is the mass of its first k cells minus k.
All are nonnegative. At any positive drive step the head increases by
one and otherwise it drops by at most one, so 2r<=p for n>0.

Suppose cut k<n has strictly positive surplus at every time. If cut
k+1 touches zero in Y=X_(t+1), the last cell of this prefix must be
zero. At w[t]=0, applying I to Y preserves that balanced prefix length
because the inverse gate at a zero is inert. Thus X_t also touches zero
at k+1. At w[t]=1, applying I to `Y || 1` gives `1 || X_t`. The same
inert boundary gives a contact of X_t at k, impossible. Tracing back
from any contact at k+1 eventually encounters such a one. Hence cut
k+1 also never contacts. This contradicts the permanent contact at n
by induction.

This replaces the [erodibility hypothesis](particle-contact-transfer.md)
of the ordinary transfer by the presence of a positive drive. It
asserts contacts in the driven trajectory, not its ordinary orbit.

## 2. Temporal profiles of ranks

Number particles and sites from zero. For rank j let d_j(t)=j-p_j(t)
where p_j is the position. Set d_n=0 for the sentinel, at position n.
Cut j touches precisely at d_j=0. Thus every profile has minimum zero.

At w[t]=0 a particle advances at most one site by the
[rank gate](facilitated-sweep.md). At w[t]=1 and j>0 the particle
ending at rank j comes from rank j-1 shifted one site by prepending
the singleton. Its updated position cannot exceed the old site of the
next particle, namely p_j(t)+1, since rank moves preserve order even
before that next rank is processed. Rank zero always stays at zero.
Therefore

    d_j(t+1) >= d_j(t)-1,       max d_j <= p-1.                   (1)

The last bound uses cyclicity and minimum zero. A cap on all rank
heights is equivalent to the same cap on prefix surpluses. Within a
nonempty cell the last particle realizes the surplus just after the
cell, and empty cells decrease it.

Use a frontier (H,q) with H=d_j and q the requirements on whether
the next particle joins this one in the input at each phase. A free
requirement is -1. At positive steps no requirement is needed. The
origin o consists of the all-zero profile and all-free requirements.
To propose K=d_(j+1) require

    0 <= K(t) <= H(t)+1,    [K(t)=H(t)+1] satisfies q(t).

At each step let a be H(t) if w[t]=1, else K(t). This is the old
depth at rank j+1 in the sweep, accounting for an inserted singleton.
The gap to rank j after it moves is g=1+H(t+1)-a. Reject a negative
gap. The rank gate gives

| g | K(t+1) | Requirement for the next edge |
| --- | --- | --- |
| >1 | a | free |
| 1 | a+1 | free |
| 0, no insertion | a-1 | must not join |
| 0, no insertion | a | must join |
| 0, insertion | a-1+[K(t)=H(t)+1] | free |

In the last row the next-old-particle test is known because of the
insertion. Enforce temporal closure, the contact minimum and (1).
The resulting target profile and requirements form one edge.

The last edge ends at the dummy frontier o representing d_n. Without
insertion it requires the previous join constraint to allow separation,
and 1+H(t+1)>1, so the final cell is indeed zero after the sweep.
With insertion this edge processes the actual final particle, with no
further join. Depth zero then gives the required outgoing one. Thus
all boundaries are exact. Conversely, every accepted walk decodes
an ordered configuration at each time. It starts at the fixed first
particle, obeys every rank gate, and has the prescribed endpoints.
The deterministic trajectory of a starting state uniquely determines
the walk, including its requirements. The empty queue is counted once
at width zero.

Optionally track rank parity and impose an even sector at phase zero.
A full pair of sites is good if it is (0, even) or (odd, odd). Particle
pairs (2i,2i+1) must coincide or split by one from a pair-start site.
If the second particle of such a pair is itself at a pair-start site
the following particle must be there too. Indeed each spatial pair
has even mass, and a positive first cell ends with an even-indexed
particle followed by its partner on the second cell. Conversely these
requirements give exactly those first-cell parities, including a
possible unpaired even head and the final sentinel test. This costs a
factor two in profiles.

## 3. Size, branching, and finite minima

The increments of H determine H by the contact minimum. Give an
increment b weight z^(b+1). For a zero drive step the table has
generating polynomial 1+2z+z^2 including its requirements. For a one
step use 1/(1-z) by (1). The coefficient at degree p is at most the
evaluation at 1/2 times 2^p, proving the bound. From each vertex try
at most p starting heights for K and at most two continuations on each
zero step. With polynomial work per partial path this gives the stated
construction complexity. Width-n dynamic programming then costs
exp(O(p)) poly(n) bit work.

Trim to the vertices reachable from o and able to return there. Any
branching in the remaining graph gives two distinct walks from o to o
with differing edges at the same step. Repeat to a common length,
then concatenate arbitrary choices. Conversely without branching there
is at most one walk of any length. This proves the growth dichotomy.
Without a sector-at-zero restriction, rotations of the drive preserve
counts by rotating the trajectories. Each step is injective on the
accepted domain since inserting the known outgoing bit and inverting
the sweep recovers its input.

Run `python through_queue.py` for the two complete minimum searches.
Including nonprimitive drives modulo rotations and imposing 0<2r<=p,
the branch checks for lengths starting at two cover

    1 1 3 3 8 9 22 29 66 93 215 315 713 1095

drives per length through fifteen. The unrestricted search stops at
eleven. There the exceptional graph has 1168 reachable and 110 trimmed
profiles with 126 trimmed edges. The height-three search at fifteen
has 9487 reachable and 198 trimmed profiles with 223 trimmed edges.
Every other graph in its respective range has no branching.
Run `python -m unittest test_through_queue` for direct comparison to
all small queues, native edge tests through width ten, and independent
decoding of the first families.
