# Arbitrary layouts on the erodible promise

**Theorem.** For every sufficiently large k, any s>=18 and every
n>=s+6k+700, the tables

    y = I^k x,     x = A^k y,     x = first forward event from y at time k

have separated linear rank exp(Omega(k)) somewhere in **every linear
order and every binary tree of whole cells**, over every field.
An event means a positive-time terminal one. In all three relations
both endpoints can be promised erodible, with both root colors zero
and an orbit visiting a head at least s followed by s-1 zeros.
Off-promise behavior is arbitrary. Input and output cells can be
separate or paired by site. The clock k is fixed before the layout,
and can be dyadic and linear in n.

This combines the domain of the [erodible power and event bound](critical-window.md)
with the layouts of the [arbitrary-order bound](layout-independent-rank.md).
The witnesses use the [stopping rule](cut-time-freeze.md). They do
not impose the even sectors or handle arbitrary bit interleavings.
No canonical-only lower bound or lower bound for scalar counting
follows. All the displayed powers take polynomial work to evaluate.

## 1. The available patterns

In the source x, take the indicated sites relative to a base u.
In the target y, take the two sites j and j+D. One bit of a signature
will vary **precisely** these sites. All coordinates are zero based.

| Code | Phase r | Source offsets | D |
| --- | ---: | --- | ---: |
| Critical | 0 | 0,3 | 3 |
| Critical | 1 | 1,4 | 3 |
| Critical | 2 | 2,3 | 3 |
| Critical | 3 | 2,4 | 3 |
| Critical | 4 | 3,4 | 3 |
| Critical | 9 | 3,7 | 3 |
| Critical | 0 | 0,3,6,9 | 6 |
| Native | 1 | 1,5 | 4 |
| Native | 3 | 3,5 | 4 |
| Native | 5 | 4,5 | 4 |
| Native | 6 | 4,6 | 4 |
| Native | 9 | 4,8 | 4 |
| Native | 13 | 4,9 | 4 |

For the code's pitch d, the compatibility condition is

    u = j mod d.                                                (1)

Take m=floor(k/24)>=128, a fixed source interval [v,v+m) and a fixed
target interval [v+2m,v+3m), with v=s+2k+300. Use patterns contained
in the respective intervals. For any one row, **Omega(m²) compatible
placements contain Omega(m) simultaneously realizable ones**, with
all their signature bits independent.

### Physical construction

Use the constants g,W,H,d of the stopping rule. Number groups from
the right starting with h=1, and take b to be the right edge of the
code. At group h flip the first bit, or the first two bits together
for D=6, from an otherwise all-zero message. On the full coded line
the varying sites after r steps of I are exactly the offsets in the
table from the group's start. For a finite check take three groups,
toggle the middle one as prescribed and compare r-step images with
the all-zero case. Only the first twelve cells in the group can vary
initially. Since 2r<=26 and W>=48, the varying intervals do not
interact even for adjacent groups. The [test](test_cut_time_layout.py)
checks all thirteen rows this way.

After q extra periods of H+d steps the line has moved right by dq.
After enough steps at a positive right tail the two final varying
sites start at b-dgh, by the difference and cancellation formulas.
Hence we need

    u = b-Wh+dq,     j = b-dgh,     j-u = (W-dg)h-dq.            (2)

Write M=W-dg, equal to 24 or 20. Since d divides M, condition (1)
gives a unique q in [0,M/d) and integer h solving the last equation.
Set b by the second one. The total starting phase t=r+(H+d)q is at
most 87. In this geometry

    m < j-u <= 3m+3,    m/24 < h <= (3m+24)/20,
    b <= v+3m+33(3m+24)/20.

There are only O(m) choices of (q,b). Within one such family each
placement corresponds to a different group number h by (2).
Pigeonholing proves the claimed multiplicity.

Choose a in [s,s+W) with a=b mod W. For all selected groups use the
indicated flips independently, starting from the finite state

    Z = R_a || encoded groups of total width b-a || 1^(n-k-1-b).
    x = I^t(Z) || 1^(k+1),      y = I^k x.                       (3)

The initial group starts are in [v-25,v+m). Every such group with
2(k+t) cells added to each side fits in [a,n-k-1). This generous
margin ensures that **all** potential variation through time k+t
agrees with the semi-infinite code and its positive tail. A radius-one
rule can only change a site within k+t of the initial variation,
and the entire cone of each such site lies in the matching interval.
Appending the last ones at time t has no effect there. At time t
the first twelve cells of the chosen groups have more than 2t cells
of code on the right, by Wh>=2m, so the source variation is exactly
as on the full coded line. Finally H(gh+1)<=k for these h, so all
target variations have reached their fixed positive blocks. Different
groups have disjoint target pairs. This proves (3) realizes every
choice of signature, without any further varying cells.

### Domain and clock

The [critical](critical-window.md) and [native](native-window.md)
balanced suffix tests give erodibility of Z. For the native code only
the erasure part of its certificate is used. It needs sixteen preceding
zeros or the end of another group, and makes no parity test on the
root width. The [erasure invariant](eroding-prefix-invariant.md)
also permits the final appended ones after changing phase.

Advancing x by t forward sweeps recovers at least the first a cells
of Z. Indeed each forward sweep uses only one cell of right lookahead,
and a+t<=n-k-1. Thus x and y both have the required section and root
colors. The final k+1 ones of x alone certify that its terminal value
is one and those of I^l x for 1<=l<=k are zero, by radius one and
the all-one to root trajectory. Hence the event starting at y has
exact time k and endpoint x.

## 2. A cut with quadratically many separated placements

Call a placement separated at a cut if all source variables it uses
are on one side and all target variables on the other. We prove that
some cut separates Omega(m²) placements. All density statements below
refer to the source interval. A class of starts or edges with o(m)
members is called negligible in this proof.

First read the two-site source choices directly from the table. For a
fixed target start j, let C_j and N_j be the critical and native source
graphs. A pair (i,i+r) is allowed in the following cases.

| Graph | r | i minus j, modulo the pitch |
| --- | ---: | --- |
| C | 1 | -1,0 |
| C | 2 | -1 |
| C | 3 | 0,1 |
| C | 4 | 0 |
| N | 1,5 | 0 |
| N | 2 | -1,0 |
| N | 4 | 0,1 |

Three elementary bounds will be useful. In each, a set with only
negligibly many internal allowed edges has the stated upper density,
up to o(1).

* For C_j the bound is 1/3. Triples starting at i=j-1 mod 3
  partition the interval apart from its ends, and each is a triangle.
* For N_j the bound is 1/2. The length-two edges starting at j-1
  and j modulo four form a matching covering all but O(1) vertices.
* For the union of N_j and N_(j+2) the bound is 1/3. For each
  i=j mod 2 use triangles (i,i+1,i+5) and (i,i+4,i+5).
  Every interior vertex is counted three times and every edge
  a bounded number of times.

Suppose along a sequence m tending to infinity no cut separates more
than o(m²) placements. For a linear order take a cut halving the
source variables. For a tree give each of those variables weight one
and every other variable weight zero. At a weighted centroid, each
of the at most three incident branches has at most half the weight.
Such a vertex is reached by walking toward any branch with more
than half. Whole paired sites cause no problem since each carries
at most one source variable. Use the resulting two or three classes
of variables, each separated from the rest by one allowed cut.
Take a subsequence so their source densities have limits.

Partition the target interval into blocks of 24. Some fixed coloring
of a block occurs Omega(m) times, taking a subsequence if needed.
All its copies have the same residues modulo three and four.
For any one target pair in this block and any one cut, allowed source
patterns entirely opposite that pair must therefore be negligible,
or we get Omega(m²) placements.

### A class larger than one third

If one class has limiting density greater than 1/3, so does its
complement. Color the target block by these two sides. Every pair
at distance three must have different colors by the C_j bound.
Thus colors repeat at distance six. Among sites 0,4,8,12 relative
to the block, sites 0 and 12 agree, so some consecutive pair in this
list agrees. Translate that pair by six. These two pairs at distance
four have the same color and their starts differ by two modulo four.
Apply the bound for N_j union N_(j+2) to the opposite side, a
contradiction. This already settles every linear order.

### Three equal limiting classes

Now all three classes have limiting density 1/3. Each pair at
distance three or four in the target block has different colors,
since the complement of any class has density 2/3 and exceeds both
single-graph bounds. Each pair omits a third class.

For distance three, a class cannot be omitted at two distinct
residues modulo three. Otherwise rename them j and j+1 cyclically.
That source class has negligibly many edges in both C_j and C_(j+1).
Write A_q,B_q,C_q for its three indicators at sites 3q+j-1,3q+j,3q+j+1.
By equality in the triangle bound, for all but negligibly many q,

    A_q+B_q+C_q = B_q+C_q+A_(q+1) = 1.

Thus A_q=A_(q+1), and the distance-three edge in C_(j+1) forces
both zero. Then B_q and C_q must alternate their occupied positions
between successive triples by distance-three edges in C_j. But
B_q and C_(q+1) cannot both be one, by the distance-four edge
in C_j. These constraints contradict each other on three successive
good triples, which exist since the exceptions are negligible.

Consequently the omitted classes are a permutation i_0,i_1,i_2 of
the three colors indexed by the start residue. Each residue alternates
between its other two colors along distance-three edges. The target
block therefore repeats at distance six. In each residue modulo four
the first four sites, spaced by four, return to their starting color
after three edges. All those edges are proper, so each color is
omitted on one of them.

Each source class now has negligible internal edges in the union of
**all four** N_j graphs. These include all distance-one and distance-two
edges. Every consecutive source triple therefore has all colors except
at negligible starts. The colors agree at distance three except at
negligible starts. By the distance-three edges of the respective C_j,
color i_j can occur only at residue j-1 modulo three up to negligible
exceptions. Thus almost every source site of residue j has color i_(j+1).

Finally pick a target pair at distance six in residue j with both
sites colored i_(j+2). Such a pair exists by the alternation. The
critical four-site pattern at u,u+3,u+6,u+9 is compatible at every
start u=j mod 3. All but negligibly many of these patterns lie wholly
in color i_(j+1), opposite the pair. This last contradiction proves
the quadratic bound.

## 3. Rank

Choose the cut, the pattern and the orientation yielding Omega(m²)
placements, then take one simultaneous family as in section 1.
For every signature put its full assignment on the first side into
the row list and its assignment on the other side into the column
list. Every splice gives a complete x from one signature and a
complete y from the other. All remain in the promised domains.
Since I is invertible, each displayed relation holds exactly on
equal signatures. This gives an identity minor of size
2^Omega(m), as claimed. Swapping the logical registers allows
arbitrary layouts of the forward relation as well.

The [implementation](cut_time_layout.py) finds a family at a given cut
by a quadratic search and constructs individual witnesses. Run
`python -m unittest test_cut_time_layout test_cut_time_freeze` for the
source table, geometry, finite outputs and local code certificates.
