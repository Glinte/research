# Stopping a moving message at a positive interval

The [critical](critical-shift.md) and [native](native-window.md) codes
translate to the right under inverse sweeps I. Both have an exact
boundary rule. At a positive right tail the message stops **one bit at
a time**, retaining the information as nearest-neighbor differences.
The displacement at a fixed power can now vary with the location of
the tail. This gives another way to speed up long sweeps on structured
inputs and to construct separated examples.

## 1. One step of the boundary

On the integer line use the radius-one rule
[for I](physical-power-rank.md). Repeat the relevant table of code rows
indefinitely to the left of site b, ending with the last row just before
b. The bits z_1,z_2,... are arbitrary, indexed **from right to left**.
All values at and to the right of b are positive. Use these constants.

| Code | Rows g | Width W | I steps H | Pitch d | New positive block | Gain at b |
| --- | ---: | ---: | ---: | ---: | --- | ---: |
| Critical | 11 | 57 | 8 | 3 | (4+z,1,2) | 4-z |
| Native | 7 | 48 | 10 | 4 | (8-2z,1,1,1) | 3+2z |

**Claim.** After H steps with z=z_1 the new boundary is b-d. The
remaining bits z_2,z_3,... are encoded to the left of that boundary
with z_2 now in the last row, z_3 in the penultimate row, and so on.
The table specifies sites b-d through b-1 and the increase at b.
Nothing changes farther to the right. With the code on the entire
line, H+d steps instead translate it by d sites to the right.

Here is a finite proof. Translate b to zero. Write

    f(a,c) = a [c=0] - [a>0],
    I(x)_i = x_i + f(x_(i-1),x_i) - f(x_i,x_(i+1)).

On a positive right tail only site zero can change. It gains one
whenever the left neighbor is zero, and this neighbor sees only the
positivity of site zero. Thus ones suffice for the right tail test.

For each i=-H-W,...,0, write the old window [i-H,i+H] and the claimed
new value at i as functions of their bits. A code cell at site j<0
belongs to bit -(qg+r), where q=floor(j/W) and r is the zero-based
row containing site j-qW. For i<-d the target uses this recipe at
i+d with the bit index increased by one. Enumerate all assignments of
the bits that affect at least one of the window or target cells.
Apply H ordinary inverse sweeps on the window and compare its center
with the target. Both ends are far enough away for the center by
radius one. Farther left, shifting the whole check W sites left adds
g to all bit indices, so the first W tests cover every missing case.

For whole-line translation test i=0,...,W-1, horizon H+d and target
the old site i-d. The same row recipe allows all integer bit indices.
The [executable proof](cut_time_freeze.py) gives the following totals.
In both columns there are zero disagreements.

| Code | Boundary tests | Max bits | Translation tests | Max bits |
| --- | ---: | ---: | ---: | ---: |
| Critical | 860 | 4 | 1744 | 5 |
| Native | 696 | 4 | 1376 | 5 |

## 2. Iterating and reading the stored bits

After r rounds the left edge of the positive tail is b-dr. For
1<=j<r the block at b-dj now has its final values

    critical    (8+z_j-z_(j+1), 1, 2),
    native      (11+2(z_(j+1)-z_j), 1, 1, 1).

Site b records the gain for z_1. Block r still has the new values in
the first table. This follows by induction since only the head of
the old positive tail changes. In particular these interior blocks
remain fixed at all later steps, including times between rounds.
Together with the gain at b the differences recover the removed bits.
Changing a run of L consecutive bits from all zero to all one changes
only two final values, spaced dL apart.

For a finite interval [a,c) matching the initial data, the rule is
exact on [a+t,c-t) through time t. In particular it applies inside a
Catalan state with a sufficiently long fixed code prefix and all-one
right padding. For a requested interior window at time t=rH+s with
0<=s<H, evaluate its s-neighborhood at time rH using the formulas
and row lookup, then take s literal steps. This costs linear work in
the output length plus a constant number of cells, with random access
to the original bits and padding. It does not evaluate arbitrary
boundary effects on a full orbit.

Run `python -m unittest test_cut_time_freeze` for the two local
certificates and finite checks of iteration and cancellation.
