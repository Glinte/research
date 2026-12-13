# Odd height columns are cyclic two-step particle sweeps

Two applications of the [height predecessor H](height-rows.md) give
the [position sweep F₂](fuss-sweep.md) on a ring, up to translation.
The ordinary boundary can also be encoded by a ring, using one extra
empty site. These identities link two counting problems, with
different boundary conditions. They give no time bound on successive
visits to the packed state.

## The map

An odd-level height column a has drops of at most one, minimum zero
and alternating parity. Encode it by

    X_s = (1 + a_(s+1) - a_s)/2.

This gives m marks on N=2m sites. Conversely integrate the increments
2X_s−1 and normalize the minimum to zero. This parametrizes all such
columns, allowing either parity at the first phase.

Unroll the marks in order with p_(i+m)=p_i+N. Use the same rule as
F₂, with g_i=p_i−p_(i−1) the **old** gap.

    y_i = p_i           if g_i > 2
          y_(i−1)       if g_i = 2 or p_(i+1) = p_i in the remaining cases
          p_i+1         otherwise.

Start where a gap exceeds two. The only balanced exceptions have
all gaps two, the two alternating rows. They represent level one
up to repetition and phase. There H² is undefined. For all other
rows the new site counts are the encoding of c=H²a moved **right
by two**. Equivalently, on the odd levels of the cycle tree, applying
this sweep moves down two levels and translates the column.

**Ordinary boundary.** Place any ordinary input p_0=0, p_i≤2i,
on 2m+1 sites. Then the initial gap is at least three, and the final
mark sees no tie to its right. This remains true after every step.
Hence the cyclic sweep always gives the ordinary sweep. On 2m
sites the same reasoning works until the first visit to
p_(m−1)=2m−2. For the extra-site version let a_(s+N)=a_s−1,
so the increments are periodic and the same formula for H² applies.
Starting with m marks at zero on 2m+1 sites, twice the first
return time is p_(2m). The parity of visits to a last mark at
2m−2 is epsilon_(2m), by the position counting theorem.

## Proof by flux

Allow N≥2m and a drift of 2m−N. For any column let e_s=1+a_(s+1)−a_s,
b=Ha and f_s=b_s−a_(s+1). The predecessor rule reads

    f_s = −1                       if e_s ≥ 2
            0                       if e_s = 0
            e_(s+1) + f_(s+1)       if e_s = 1
    e'_s = e_(s+1) + f_(s+1) − f_s.

These recurrences require just one nonflat step. Starting with
e=2X, write u_s=[X_s>0]. The first pass has f_s=−u_s and
Y_s=e'_s=2X_(s+1)+u_s−u_(s+1). The only way Y can be identically
one is alternation. Write F for f on the second pass.

Let C_s be the number of marks crossing from ≥s to <s minus the
number crossing the opposite way, using the unrolled positions.
We claim that

    C_s = (F_(s−2)−u_(s−1))/2 = (c_(s−2)−a_s)/2.

Check the recurrence in the three cases for Y_(s−2).

* Zero means sites s−2 and s−1 are empty. No mark crosses.
* At least two means a mark at s−1 has another there or just
  behind it. The last mark there advances and none can come back
  over that boundary, giving −1.
* One requires the output count at s to vanish. Indeed substitution
  in the displayed formula gives C_s=X_s+C_(s+1). If s−1 is empty
  and s−2 occupied, any first mark at s copies from the left. If
  s−1 holds one mark with s−2 empty, it cannot advance, and any
  first mark at s either copies below s or advances. In both cases
  further marks can only copy a value other than s, stay above s,
  or advance.

The first two cases anchor the recurrence. The output count
X_s+C_(s+1)−C_s is therefore (1+c_(s−1)−c_(s−2))/2, as claimed.

## Inverse and period loss

Group the output marks into piles at A_j of size r_j, in cyclic
order. Write d_j=A_(j+1)−A_j−2r_j. At the start of each pile the
old position was A_j−b_j with b_j a bit. The other old positions
in the pile, at offsets i=1,...,r_j−1, are

    min(A_j−b_j + 2i, A_(j+1)−b_(j+1)).
    b_(j+1) = [d_j+b_j ≤ 0].

As in the [open inverse](fuss-sweep.md), a copy is exactly an
output tie. Copies have input gaps two until a shorter gap forces
an input tie through the next pile start. This proves the formula.
Conversely the minimum gives just such a run of copies, and the
next start has gap above two for bit zero and below two for bit
one. Some bit is zero, since an all-one solution would require
every d_j negative despite their nonnegative sum.

A nonzero d forces the next bit, hence gives exactly one cyclic
inverse. When all d vanish the bits alternate, giving two inverses
for evenly many piles and none for oddly many. In the balanced
case all d vanish precisely when the column is saturated. In fact
each positive jump then starts from zero and is followed by unit
drops back to zero, in a block of length 2r_j. The pile count is
the number of zeros.

Suppose a saturated column with an odd number of piles has m
marks. Its doubled copy has two inverses, exchanged by translating
by 2m sites. Choose a pile start as site zero. Both inverse rows
have **all marks distinct**, with

    p_i = 2i−b_i,       b_(i+m) = 1−b_i,     i modulo 2m,

where the bit is constant within each output pile. Conversely any
such complementary halves give precisely two copies of a saturated
row with an odd number of piles per half. For this converse, the
index origin can be chosen at a bit change. Within a constant run
the marks copy, and at its start they stay or advance to 2i.
Complementarity forces an odd number of changes over m steps.

Consequently, a gap of 2k between successive positive
[doublings](clock-lift-doublings.md) requires k sweeps on 4m
sites. They go from a saturated row with an odd number of piles
to two copies of another such row, via the complementary row above.
The earlier doubling has input period 2m. An arbitrary trajectory
of that shape need not have the history from level zero.

Run `python3 -m unittest test_height_particles`. The
[code](height_particles.py) includes the difference update on
drifting columns. Tests compare all preimages for up to five
marks at lengths 2m through 2m+2, ordinary position words through
seven marks, complementary halves through eight bits, and two
cycle branches through level 651.
