# Which parts of the height history can be skipped?

Use inverse time and cut heights H_i = sum(x[:i]) − i, with both
exterior heights zero. On an ordinary cycle let

    J = max H_i over i>0 with x_i ≥ 2, using −1 for an empty set.

For h≥0 follow the horizontal runs of cuts with H_i>h. A run can
gain cells only on its left. **The levels at which a surviving run
ever gains cells are precisely 0,...,J−1.** At every other level a
run born with width q lasts exactly 2q−1 ticks. The entire history
inside it has a closed form.

The [counter](height_excursions.py) tests a proposed h≥J on the
packed cycle starting at all ones. It stores expiration times for
all higher cuts, returning a certified failure on the first attachment.
The literal cost is still O(np) small integer operations. Sections
below give a period identity and bounds on J. This J is local to this
note and differs from the [rank merge count](rank-merge.md).

## One horizontal run

The [inverse update](height-particles.md) at a triple of heights
(l,b,r) is

    b            if l=b+1,
    l            otherwise if b=r+1,
    b+1          otherwise.

Call cuts with H_i>h high. A new high cut has height h+1. If its
old left neighbor was high it could not rise, since the drop
from left to right can be at most one. Inside an old high run
every cut except possibly the first stays high. The right edge is
therefore fixed for the lifetime of the run. A new run of high
cuts can attach only immediately **before** an old first cut
that stays high.

Give a run starting at a of width w the positive value

    2w − (H_a − h).

Indeed H_a−h ≤ w by the unit drop bound. Before attaching any
new cuts this value decreases by one per tick. When H_(a+1)≥H_a
the first height increases by one. Otherwise the first cut drops
out and the second, if present, keeps height H_a−1. A vanished
run had value one. This is the [release walk](slice-clock.md#2-a-short-complete-code)
at an arbitrary level.

With no attachments, every run therefore has a birth, even on a
cyclic history. Its q initial heights are all h+1. At age s the
excess at offset j, for 0≤j<q, is

    min(1+s, q−j)     for s < q+j,
    0                 afterwards, for this run alone.             (1)

For the first q rows the flat top grows by one and shortens
by one position at each tick. The unit descent on its right
stays fixed. Once only the descent remains, its first cut leaves
at every tick. This proves (1), including q=1. New runs in the
vacated space are treated separately.

An attachment at h occurs exactly at an index i with

    H_(i−1) ≤ H_i = h < H_(i+1) ≤ H_(i+2).

Here x_i≥2 has both neighbors positive. At the next tick H_i=h+1
and the pile still has the same size, proving h<J. Conversely if
there are no attachments at h, (1) shows every horizontal high run
is nonincreasing in space. No x_i≥2 can start at H_i>h. This gives
the stated interval of levels, for **every** cycle.

For the counter, use the ordinary height update on low cuts. It
only needs to know whether a high neighbor is high. A high left
neighbor forces a stay, and a high right neighbor rules out a fall
to that neighbor. On expiration, (1) copies the already low left
neighbor's old height. Check for attachments before assigning each
fresh run its deadlines q,q+1,...,2q−1. Until the first attachment
these predictions are exact. At the all-one return there can be no
pending deadlines, and the final site is occupied precisely at
H_(n−1)=0. Thus a successful trial proves the period and pulse count.

## Maximum depth seen by the two rotations

Assume every site is occupied somewhere in the cycle, as on the
packed lap. Each of the following maxima, with the same empty
convention, equals J.

* H_i at a positive site i>0 immediately following an empty one.
* H_i at a pile x_i≥2 with a positive left and empty right neighbor.

A site i>0 cannot stay positive forever. Otherwise once its left
neighbor became positive the pair would stay positive, increasing
H_i by one each tick. Every stretch with x_i>0 and x_(i−1)=0
therefore starts at a birth. Indeed a positive pair cannot lose
its left member in one inverse tick. During that stretch H_i stays
fixed. By the [support rule](ring-support.md#counting-and-composing),
a birth of this type comes exactly from a pile of at least two at
i−1 with a positive left and empty right neighbor. The new H_i
is the old H_(i−1). This proves equality of the two displayed
maxima.

For any other x_i≥2 the left neighbor is positive. As long as the
right neighbor is positive too, the pile stays the same and H_i
increases by one. It must eventually see an empty right neighbor.
Thus one of the displayed cases attains at least its original height.

In the [two rotations](necklace-rotations.md) each nonboundary
visit to 001W is an empty site followed by a positive site i.
The two zeros end at H_i and the depth of W is H_i+2, by the
cyclic minimum rule. Consequently the greatest depth visited on
the packed cycle at n≥3 is **J+2**. There is at least one such
visit since I(root) starts with (1,n−1) and the second pile
discharges. This bounds visits to the product. Intermediate
marks of the separate rotations can go deeper.

## A clock at every level

Sum over a full period. For each h let R_h count horizontal high
runs, N_h count individual cuts rising from h to h+1, and D_h
count high runs of width one. Let W_h be the sum of x_i−1 at
all attachments at h. Then

    R_h = 2 N_h − D_h + W_h.                                 (2)

Use the decreasing value above. An unattached birth of q cells
adds 2q−1. An attachment of q cells resets the first excess
of an old run from x_i to one after that run's tick, adding
2q+x_i−1. The number of unattached births equals the number of
disappearances, which is D_h. The net change is zero, giving (2).

In ordinary occupancy coordinates let M count adjacent positive
pairs and S count positive sites with both neighbors empty. Use
empty neighbors at the boundaries. Then

    n p = 3 M + S + sum_h W_h.                              (3)

Indeed summing R_h counts spatial rises with multiplicity,
equal to the number of empty sites by the height balance. Summing
N_h gives M. Summing D_h counts piles of size at least two
followed by a zero, as each makes one isolated top cut. These
are exactly the births of occupied sites in inverse time.
Deaths are positive sites with a positive left and an empty
right neighbor. Their count is the number of positive runs
minus S. The number of positive sites is M plus the number
of positive runs. Substitution proves (3). These are identities
on arbitrary cycles. An efficient method of aggregating the
events remains open.

## The sixteen-site section

For n≥23 the packed lap satisfies

    4 ≤ J ≤ n−18,
    J ≤ n−19 if n is even or p is even.

The lower bound follows from the autonomous prefix in the
[section theorem](section-prefix-recognizer.md). In the first
sixteen sites its 436 rows have maximum four. So do those rows
combined with all responses. To verify the latter bound, use
the [affine certificate](sixteen_section.py) at c=1. The only
variable entry is already at least two and every later entry
in the prefix is zero or one, so larger c gives no increase.
The drain has no nonhead pile there. The finite checks are
included in [the tests](test_height_excursions.py).

At i≥16 the mass bound gives H_i ≤ n−i−2 for x_i≥2.
Equality at n−18 requires i=16, all later sites empty and a
drain prefix. The unique candidate is

    (n−17,1^15,2,0,...).

It is excluded by [pairing](defect-front.md) for even n. It is
also A^16 y for y=(n−1,0^16,1,0,...). The tail of y consists
of a single isolated particle, so D y=A^(n−2)y by the same
[creation calculation](reflection-packets.md#symmetry) as for
the paired construction. Hence K y = I y for the reflection
K=D A^(n−1) fixing the packed root. If y has packed forward
phase t then 2t=1 modulo p. This excludes every even p.

The bound n−18 is attained on the section even with erodibility
required. From y the marked head moves sixteen times. The prefix
left behind is the [inverse ramp](canonical-ramp-simplex.md)
U_16, ending in zero. The mark waits once and gains the isolated
particle, then advances until reaching the terminal site at
time n. For the even paired section the example with one pair at
17,18 in [the same family](reflection-packets.md) attains n−19
by the first alternative maximum. These examples establish
sharpness for the indicated larger domains only.
