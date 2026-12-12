# Every correction is needed on one packed transition

Write R_n for the packed root, O_n for the all-ones state and A for
the ordinary sweep. Use the [colex decomposition](colex-sweep.md),
first increment D and then corrections N_3 through N_(n-1). Particle
indices start at one and sites at zero. Only N_i can move particle
i+1 among the corrections. It exchanges sites p_i and p_i+1 as
choices for p_(i+1) if both are legal and p_i lies strictly beyond
the first double occupancy. Here p_i+1 means the site after p_i.

## One transition forces an increasing subsequence

For every n >= 4, consider the following three ordinary sweeps.
Pad each row to length n with zeros.

    x = (1,1,1,n-3)
    A x = (2,0,n-2)
    A² x = (1,n-1)
    A³ x = R_n

The gate rule verifies each row. As A is a permutation this puts
x on the packed cycle, also the cycle of O_n. Now

    D x = (2,0,1,n-3).

Particles 4 through n are at site 3 and must all reach site 2
to produce A x. A particle j among them can first reach site 2
only when particle j-1 is already at site 2 or earlier. Thus any
word of corrections taking D x to A x contains

    3, 4, ..., n-1

as a subsequence, even allowing repeats and state-dependent choices.
These first arrivals are sequential. In particular a missing rank
cannot move from tick to tick and still give the canonical states.
A schedule with each rank used at most once is forced in full on
this tick.

## The first use of each rank

Start instead from O_n at tick zero. For 3 <= i < n the first tick
on which N_i acts nontrivially in the ordinary decomposition is
independent of n.

| i | First tick |
|---|---:|
| odd | 1 |
| 2 modulo 4 | 2 |
| 4 | 7 |
| 4 modulo 8, above 4 | 6 |
| 8 modulo 16 | 16 |
| multiple of 16 | 436 |

Indeed take k the largest divisor of i in 1, 2, 4, 8, 16. The
[first pull calculation](wall-opening.md) gives the first positive
terminal time t of O_i as 1, 2, 6, 16, 436 respectively. Until this
tick the prefix and suffix evolve independently. Particle i+1
stays at site i, the positive head of the suffix. D cannot have
moved it on any previous tick, since D is the initial part of a
physical sweep with no transfer across this cut.

On tick t the final cell of the swept prefix pulls the suffix head,
moving particle i+1 to i-1. If an earlier cell of that prefix has
output at least two, D stops earlier, so N_i must make the move.
For i > k, the first block O_k also pulls a positive head on that
tick and gives such a cell. For i = 8 or 16 the isolated block
outputs at t begin with (1,3) or (1,5), respectively. This leaves
only i = 4.

For i = 4 the prefix before tick 6 is (2,1,1,0). The pull occurs
in D itself. If h is the head of the suffix before tick 6, the
first five cells after that tick are (1,1,1,h+1,0). On tick 7
D stops after the first gate, giving (2,0,1,h+1,0) there.
The ordinary sweep gives (2,0,h+2,0,0), requiring N_4.

Consequently any fixed word of corrections after D agreeing with
the first 436 ordinary states from O_n must contain every rank
from 3 to n-1. For a fixed deletion from the ordered schedule,
the first disagreement is precisely the earliest listed tick
among deleted ranks. Until then all omitted operations are idle,
and at that tick the relevant particle cannot be moved by any
remaining correction.

Run `python colex-seams.py` for direct checks. These obstructions
concern exact intermediate states with the specified D. They leave
open a change of coordinates, a method preserving just the period
and terminal count, or a compressed operation implementing many
corrections at once.
