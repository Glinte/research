# A uniform cutoff for the prime lengths between circular lifts

Take a [circular sweep](cyclic-fuss.md) of threshold k≥1. A run
consists of the ranks at a single occupied position. Its start a
has depth x_a, and its successive depths are x_a+kj for j starting
at zero. A profile is saturated if all run starts have depth zero.

Suppose a saturated profile undergoes a **doubling**, then h more
inverse sweeps before the next saturation, which may split or
double. Write r for any old run length and s for any new run length.
Then

    r ≤ h + [k=1],                s ≤ 1 + floor((h+1)/k).       (1)

At k=2, r is the half-width of a prime in the
[queue calculation](clock-lift-doublings.md). A proposed gap of 2a
physical levels after a positive doubling therefore needs **only
prime labels 1 through a−1**. Indeed the first two levels give the
binary lift and h=a−1. This works at every horizon without a
separate finite certificate for long primes. If the event at 2a
also doubles and the next gap is 2b, its labels are at most

    min(1 + floor(a/2), b−1).                                 (2)

The bounds concern individual prime widths. They leave the number
of primes unbounded.

## Erosion by at most one rank

Mark all ranks belonging to runs whose start has positive depth.
Write u_i for the consecutive number marked ending at rank i, with
u_i=0 at an unmarked rank. There is always an unmarked rank since
the minimum depth is zero. For any one inverse step from x to y,

    u_i(y) ≥ u_i(x)−1,         y_i ≤ x_i+1.                     (3)

The first inequality is pointwise even if the lift doubles, reading
all indices on the new circumference. Also u_i(x)>0 implies y_i>0.

To see this, consider a run from a through c−1, with c the next
start. In positions p_j=kj−x_j, the inverse positions have

    q_a=p_a−e_a,     e_a in {0,1},
    q_j=min(q_a+k(j−a),q_c)              for a<j<c.

The new depths at a and throughout its run are at least x_a.
Thus every marked rank stays positive in depth. In addition,

* if e_a=0, then q_a=p_a>p_(a−1)≥q_(a−1), so a is still a start,
* if e_a=1, then q_c≥p_c−1≥p_a>q_a, so a+1 is a start.

In a marked block ending at i, take a at the beginning of that
block. It was a start, and either a or a+1 is a start in y.
Every rank up to i from that new start is still positive, proving
the first inequality. The second follows at starts from the bit,
and between starts from q_j≥p_a−1=p_j−1.

## Applying the cutoff

The first inverse step from a saturated profile gives a binary
profile, alternating its values on the old runs. In a doubling,
each old run appears as an entire block of ones in one of the
two copies. At k≥2 all those ranks are marked. At k=1 only
the first is unmarked. By (3), erasing their marks by the new
saturation needs the first bound of (1). In the equality case
with h>0, the last rank of the block must still have positive
depth at the new saturation, as it was marked one step earlier.

From any binary profile, after j inverse steps every depth is
at most j+1 by (3). The last rank of a new run has depth
k(s−1), proving the other bound. At each intermediate step j a
search can discard profiles with depths above j+1 or with more
than h−j consecutive marked ranks.

The identification of run lengths and prime half-widths follows
from the [binary box correspondence](cyclic-fuss.md#4-the-binary-box-calculation).
At a saturation the starts mark the ones of the box word. The
distance r between ones is both the number of ranks in that run
and half the width of the corresponding prime.

Run `python3 -m unittest -q carry_return_erosion_test`. The
[tests](carry_return_erosion_test.py) check (3), the survival
condition and complete passages between saturations. The
[implementation](carry_return_erosion.py) uses a single pass
around a profile.
