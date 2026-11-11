# An exact nested seven-cell passage with a cubic elapsed time

There is an unbounded seven-cell family whose first entrance to a
one-parameter section can be computed with one integer division and a
bounded number of arithmetic operations. Its controller makes an
unbounded number of internal returns during each of an unbounded number
of outer rounds. Both repetitions are removed, including the complete
endpoint, elapsed clock and integer terminal-one count.

This is a new long-passage identity, not a complete seven-cell counter.
The inputs have arbitrary mass at width seven. Canonical reachability
at growing width has not been established for this family.

Implementation: [seven_cell_channel.py](seven_cell_channel.py).
Unbounded symbolic certificate: [seven_channel_certificate.py](seven_channel_certificate.py).

## 1. The first-entrance theorem

Let q>=5, A>=14 and C>=7 be integers, and start the ordinary sweep at

    X(q,A,C)=(1,1,2,3,4q,A,C).

Let S be the section of head-one states with at least four of their six
tail coordinates at most six. The source is outside S. Set

    j=floor((A-14)/5),       a=A-5j in {14,15,16,17,18},
    M=4q+A+C+7.

**Theorem.** The first positive entrance to S is

    endpoint = (1,1,C+5j+10,4q,3,4,a-12),
    elapsed  = j [q(M+12)+5] + 4q+a+11,
    visits   = 5qj+4,
    head-one returns = j(8q+2)+8.                         (1)

Visits count pre-sweep terminal coordinates equal to one, including the
source and excluding the endpoint. They are integer counts, not just
parities. An integer entered in binary is never expanded into j or q
iterations.

The endpoint is on the one-parameter section at fixed M: only its third
and fourth coordinates can be large, and their sum is determined once
the bounded final coordinate a-12 is fixed. This is precisely the kind
of dimension reduction needed by the preceding six-cell interval method.
Coverage of other seven-cell entrance families remains missing.

## 2. Two exact controller transitions

For a head-one physical state (1,z), let T be its positive first return
to head one, represented on its six-cell tail. As established by the
saturated-injection identity,

    T(z)=J^(z_0) A_6(0,z_1,...,z_5),      clock=z_0+1.

Only five injections need execution; further injections increment the
terminal coordinate. Here A_6 denotes a sweep, distinct from the scalar
parameter A below.

Consider tails P(B,D,A,C)=(1,B,3,D,A,C). Under the guards

    B>=6, D>=4, B+D>=22, A>=14, C>=7,

the following eight T steps hold:

| Step | Tail |
| --- | --- |
| 0 | (1,B,3,D,A,C) |
| 1 | (B,0,2,D,A,C+2) |
| 2 | (1,D+2,1,A-2,C+7,B-5) |
| 3 | (D+2,0,A-1,0,C+6,B-3) |
| 4 | (1,A-2,C+7,B-2,3,D-3) |
| 5 | (A-2,0,C+6,B-2,3,D-1) |
| 6 | (1,C+5,B-2,3,D+4,A-7) |
| 7 | (C+5,0,B-3,3,D+4,A-5) |
| 8 | (1,B-4,3,D+4,A,C) |

Adding the eight head-one clocks gives M+12, where
M=A+B+C+D+5. The complete terminal-one count is five. Every displayed
state is outside S. For example, at the potentially tight step four,
A-2 and C+7 are large; if both B-2 and D-3 were at most six then
B+D<=17, contrary to the guard. The other steps have the same direct
check. Physical times between T returns have head greater than one,
so cannot meet S either.

At B=2, a different ten-step transition applies for D>=20, A>=19, C>=7:

| Step | Tail |
| --- | --- |
| 0 | (1,2,3,D,A,C) |
| 1 | (2,0,2,D,A,C+2) |
| 2 | (1,D+2,0,0,A-2,C+5) |
| 3 | (D+2,0,1,0,A-4,C+7) |
| 4 | (1,2,1,A-7,C+12,D-3) |
| 5 | (2,0,A-6,0,C+11,D-1) |
| 6 | (1,A-7,0,C+11,D,1) |
| 7 | (A-7,0,C+11,D,0,2) |
| 8 | (1,C+10,D,3,4,A-12) |
| 9 | (C+10,0,D-1,3,4,A-10) |
| 10 | (1,D-2,3,4,A-5,C+5) |

Its clock is M+17 and its terminal-one count is again five. Every
displayed state is outside S under these guards.

These tables follow directly from the saturated T formula. The exact
symbolic verifier also checks their observations: on each head-one
excursion, only the first six physical pre-states and a possible late
visit at time seven can contribute. It splits the necessary equality
and inequality guards, without sampling large parameter values. The
normal transition has three final observation boxes; the wrap and exit
below each have one. Their interval splits are exhaustive and disjoint.

## 3. An entire controller lap, then all outer laps

Write B=4u+2 and D=4(q-u). The normal transition decrements u by one.
At u=0 the ten-step transition sends

    (u,A,C)=(0,A,C) -> (q-1,A-5,C+5).

It is followed by q-1 normal transitions. At all of them B+D=4q+2>=22,
and A-5>=14. Thus from X(q,A,C), for A>=19, a complete controller lap is

    X(q,A,C) -> X(q,A-5,C+5),
    clock=q(M+12)+5, visits=5q, T steps=8q+2.             (2)

No phase of the lap meets S. Mass and q are unchanged, so (2) repeats
exactly j times before A first enters {14,...,18}. Every preceding source
has A>=19, and the last endpoint has a=A-5j in that five-element range.
Summing (2) therefore uses multiplication, not a traversal of the laps.

For 14<=a<=18, the first eight rows of the wrap table still hold. Rows
zero through seven stay outside S, while row eight now lies in S because
a-12 is between two and six. Its elapsed clock is D+a+11=4q+a+11 and
its terminal count is four. This proves both the values and first-entrance
minimality in (1).

## 4. A cubic gap with an explicit endpoint

Set q=r, A=5r+14, C=7, where r>=5. Then j=r and M=9r+28. Formula (1)
becomes

    (1,1,2,3,4r,5r+14,7)
        -> (1,1,5r+17,4r,3,4,2),
    elapsed = 9r^3+40r^2+9r+25,
    visits = 5r^2+4,
    head-one returns = 8r^2+2r+8.                         (3)

This is a genuine first passage of cubic duration in the mass, evaluated
in polynomial bit work. It supplies no lower bound on the primitive
canonical period: these seven-cell arbitrary-mass inputs are not claimed
to be canonical states at width M.

## 5. What this changes, and what remains

A bounded symbolic exploration at tail width six found controller loops
of lengths 34 and 74 as its small-coordinate cutoff grew. Those were
instances of the variable length 8q+2 above. Increasing a flat search
depth would not expose the all-q rule by itself; the nested controller
identity is the useful output of that exploration. The exploration did
not classify the full domain, and its unresolved boxes are not an
impossibility theorem.

The next constructive question is whether the other seven-cell passages
close under a controlled collection of such identities. Even a complete
fixed-width seven-cell solver would still need a bound on construction
as width grows to establish the original subexponential goal. Also,
clocks after this reduction can have higher polynomial degree on a
section chart; the implemented affine-weight interval counter cannot
silently be used for those weights without an extension and proof.

Five tests check the unbounded certificate, 525 independently replayed
first entrances, 33 full controller laps, a 5001-bit parameter in (3),
and guard rejection:

```sh
python -m unittest test_seven_cell_channel -q
```
