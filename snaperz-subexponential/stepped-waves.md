# Exact number of critical waves moving more than one cell per tick

Let F be the inverse local rule on the full line, S a left shift.
For integers 0<p<r the number of nonconstant, spatially periodic
critical rows satisfying

    F^p x = S^(-r) x

is exactly **binom(2r-1,r)**, independent of p. Each labelled row
has mean occupancy one. Count it once across all possible spatial
widths, with rotations counted when they are distinct. No coprimality
assumption is needed. The all-one solution can be added separately.

There is a bijection with all weak compositions of r into r cells.
One temporal step on this set is a product of the r elementary
inverse Snaperz gates around a **ring**, each used exactly once.
Its primitive period equals the wave's primitive temporal period.
This replaces the [steep-wave bound](orbit-lift-waves.md) by an
exact formula in these directions. The count takes polynomial work
in r. The period of one composition is a different question.

## 1. Read a line of heights

Use the [normalized heights](ring-parking.md) after each cell,
writing x_i=1+H_i-H_(i-1). The minimum of H is zero. On a
nonconstant critical periodic orbit they evolve by

    H_i(t+1) = J(a,b,c),
    (a,b,c) = (H_(i-1)(t), H_i(t), H_(i+1)(t)),

    J(a,b,c) = b       if b=a-1,
               a       otherwise if c=b-1,
               b+1     otherwise.                            (1)

The spacetime diagram is unique in both directions. The shift
relation gives H_(i+r)(t+p)=H_i(t), including for negative times.
In (1) the test c=b-1 can equally use C=H_(i+1)(t+1) in place of
c. Indeed c=b-1 stays fixed, and c>=b gives C>=b.

Choose times t_i with t_(i+r)=t_i+p and successive differences
zero or one. For example take t_i=min(i,p) for 0<=i<r. Read

    h_i=H_i(t_i),    u_i=1+h_i-h_(i-1).

The list h has period r. Its steps are at least -1 even across a
time change, by the observation about C. Thus u is nonnegative
and sums to r.

## 2. Advance the line locally

When the three consecutive times are (t,t,t+1), one can advance
the middle time. The only change is b becoming J(a,b,C), where
the three current values are (a,b,C). On the two adjacent masses
u_i,u_(i+1) this is exactly

    (0,y) -> (0,y),
    (x,0) -> (1,x-1)          for x>0,
    (x,y) -> (x+1,y-1)        for x,y>0.

This is the inverse ordinary gate. The change preserves min(a,b)
and hence the global minimum of h. The heights can be advanced
or undone uniquely, including the additive constant.

Advance every site once. For the edge from i-1 to i with equal
starting times, site i must go first. For a time rise, site i-1
must go first. The cycle has both kinds of steps, so these conditions
have a linear extension. With the example above one order is

    0,1,...,p-1, r-1,r-2,...,p.

An update in this order always sees a permitted triple. This includes
r=2, where the left and right neighbor are copies of one site. At the
end we have translated every time by one. Repeating in both directions
visits every spacetime entry. In an actual wave some entry is zero,
so the preserved line minimum must be zero.

## 3. Every composition works

Conversely take any u of length r and mass r. Integrate to the
unique h of minimum zero and iterate the line permutation forward
and backward. The result has a finite temporal period d. For
0<=i<r define H_i(t_i+k) to be the value at site i after k full
line translations. Extend by H_(i+r)(t+p)=H_i(t). All entries have
heights between zero and r-1, and every horizontal row is periodic
with spatial period dividing rd.

On equal-time neighboring sites the step is at least -1. In fact
every pair of neighbors at a common time appears on an intermediate
line just before its right site advances. Each update uses left
and middle old heights and the **new** right height. The update
of the right site itself fixes it when its old height is b-1,
and gives a value at least b otherwise. So the constructed
diagram satisfies (1) with the **old** right height as well.
This proves the full horizontal dynamics without assuming a
backward inverse for F.

A horizontal row cannot be constant, since then all its future
heights would grow by one forever. In a nonconstant periodic row
a descent into the minimum remains there by (1), and no lower
height can arise. Thus the horizontal minimum too is constant in
time, necessarily zero. We have reconstructed a normalized wave.
Reading the original line and reconstructing are inverse operations.
One full translation of the line corresponds to F. This gives
the stated equality of primitive temporal periods, and the count
by weak compositions.

## 4. A comparison with the physical boundary

The permutation of line masses is defined even away from critical
mass. At total r-1 it is exactly r copies of the ordinary inverse
sweep up to conjugacy. Indeed the [subcritical separator](ring-predecessors.md)
is a distinguished extra zero after a Catalan block. Every individual
gate preserves this decomposition, since the last cell of a Catalan
block is zero or one and both gates touching that separator are
inert. Internal gates preserve the prefix inequalities. Their order
is a permutation of the gates on a path.

All orders on a path give conjugate products. A cyclic shift of
the order is a conjugation and disjoint gates commute. For example,
to sort into increasing order, regard each adjacent pair in the
order as an oriented edge on the path of gate labels. A source
can be moved to the beginning by commutations and then to the end,
reversing its incident edges. Use the **rightmost** backward edge, whose
right endpoint is always a source. It moves one place right or
disappears at the end. Repetition sorts the orientation and the
order. The decreasing order follows by reversing the labels.

Thus the change of total mass by one gives precisely the subcritical
permutation containing the canonical problem. This does not imply
a period formula on either mass shell. In particular the wave count
is an aggregate over all widths, with no restriction on the unknown
temporal period.

[Code](stepped_waves.py) uses literal iteration for a given temporal
period and can expand a labelled wave to length rd. Run
`python -m unittest test_stepped_waves`. Tests include every composition
through r=5, primitive temporal periods, and the reverse direction
on independently generated critical rings through width six for
all 0<p<r<=7.
