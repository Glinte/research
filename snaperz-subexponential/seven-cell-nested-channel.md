# An exact nested seven-cell passage with a cubic elapsed time

There are unbounded seven-cell families whose first entrance, and positive
first return, to a one-parameter section can be computed with one integer
division and a bounded number of arithmetic operations. Their controller makes an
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

## 5. A genuine first return from the interval section

The entrance can be preceded by an explicitly constructed S state. For
q>=5 and A>=19 put

    Y(q,A)=(1,2,0,2,4q,A,4),       M=4q+A+9,
    k=floor((A-14)/5),             a=A-5k in {14,...,18}.

This source has four small tail coordinates, so belongs to S. Its
**positive first S return** is

    endpoint = (1,1,5k+12,4q,3,4,a-12),
    elapsed = k[q(M+12)+5]+4q+a+9,
    visits = 5qk+4,
    head-one returns = k(8q+2)+7.                         (4)

To prove the entrance, start with the tail (2,0,2,4q,A,4). Nine T steps
give (1,4q-2,3,4,A-5,7), with clock M+15 and five terminal visits.
Their table is rows one through ten of the wrap table after substituting
C=2, but this is a separately verified identity: the previous C>=7
guard is not being assumed at C=2. Only the initial row belongs to S.
Then q-1 normal transitions give X(q,A-5,7). The entire initial passage
has clock q(M+12)+3, terminal count 5q and 8q+1 head-one returns, with
no intervening S visit. Applying (1) to that endpoint proves (4).

In particular, q=r and A=5r+14 give the genuine first-return family

    (1,2,0,2,4r,5r+14,4) -> (1,1,5r+12,4r,3,4,2),
    elapsed = 9r^3+35r^2+9r+23,
    visits = 5r^2+4,
    head-one returns = 8r^2+2r+7,                        (5)

for every r>=5. Both endpoints are on S, and every intervening ordinary
state is outside S. Thus the long gap is an actual edge of the induced
section map, not only an entrance from a specially chosen outside state.
The endpoints are distinct, so the primitive ordinary period of this
source is strictly larger than the displayed gap: an earlier full return
would already be a return to S. In particular, maximum arbitrary-mass
seven-cell periods are at least cubic along the masses M=9r+23. This is
again a fixed-width statement, not a canonical period lower bound.

### The clock is genuinely quadratic on a fixed-mass interval chart

At fixed M, this family has A=M-4q-9. Refine q by its residue modulo five
and write q=q_0+5t. Then a is constant and k=k_0-4t. The endpoint in (4)
is affine in t: its two large coordinates change by -20 and +20, while
its small coordinates remain fixed. Charts refined modulo twenty turn
that endpoint rule into a reflected interval isometry.

However, the elapsed clock has leading coefficient -20(M+12) in t^2,
and the terminal count has leading coefficient -100. Equivalently,

    second clock difference = -40(M+12),
    second visit difference = -200.                     (6)

These are nonzero throughout the chart. An affine weight can therefore
cover at most two consecutive chart points. Each residue chart has
Theta(M) admissible q values as M grows, so a purely affine-weight
compilation in these natural charts requires Omega(M) pieces for this
family alone. This does not obstruct polynomial weights: degree two
describes the same weights with O(log M)-bit coefficients. It identifies
a concrete extension needed before applying the interval counter at
seven cells. It is not a lower bound for all coordinate encodings or
for seven-cell counting.

## 6. What this changes, and what remains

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
clocks after this reduction have higher polynomial degree on a section
chart. The subsequent [polynomial-weight extension](polynomial-interval-orbits.md)
now handles these weights and compiles this channel's native edges.
The [continuation theorem](seven-channel-followup.md) then proves the
next one or two section returns from every endpoint of this channel.
Together they compile to thirteen pairings and eighteen polynomial-weight
pieces. The later [boundary-cycle theorem](seven-boundary-cycles.md)
closes the A=0 mod 5 source family and gives its primitive period directly.
The four other source residues, general seven-cell return coverage and
a construction bound as width grows remain open.

Seven tests check the unbounded certificate, 525 independently replayed
first entrances, 360 independently replayed positive S returns, 33 full
controller laps, a 5001-bit parameter in (3), the exact quadratic
differences in (6), and guard rejection:

```sh
python -m unittest test_seven_cell_channel -q
```

The [separate branch audit](seven_channel_audit.py) and
[saved results](results/seven-cell-nested-channel.json) check all four
primitive identities with literal ordinary gates, including parameter
residues outside the controller's multiples-of-four family. It checks
504 normal, 108 wrap, 135 exit and 90 entry cases: 837 in total, with
57,741 physical sweeps and 346,446 local gates. It also records a 1001-bit
parameter control and nine source hashes. The binary control uses the
proved formulas; it is not presented as an independent huge-orbit replay.
All twelve channel and six-cell arithmetic-section regression tests pass.

```sh
python seven_channel_audit.py
python -m unittest test_seven_cell_channel test_six_cell_returns -q
```
