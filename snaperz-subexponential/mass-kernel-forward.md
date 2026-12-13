# Forward wall intervals from arbitrary free rank cuts

A low digit in the [ordinary wall counter](mass-kernel-units.md) can
be used with only a forward clock test. This allows a larger interval
even if the positive reflection would require different initial data.
On the diagonal there is an exact characterization by first contacts.
The possible independent components include **every free cut** through
the required part of the next marked descent.

Use ordinary units. At site h an active departure has address x with
h-1 digits. Its stopped prefix code is

    C_x = 1 0^x_1 1 ... 0^x_(h-1) 1.

Fix total mass M through site h and begin just before the active
pull. Write one step of [QW](wall-stacks.md) as x to x' with
duration t. A step ends just before the following active pull
through h. Write B,g for birth mass and initial duration.

## Forward test

At a split x=(p,w,u), put q=1+len(p), so w is the digit at
position q. Set

    j = M-B(p)+1,       r = w+|C_u|.

Here |C_u|=1+len(u)+sum(u), even if u has no digits. Test

    r <= g(p).                                                (1)

Then u is a valid name at mass j, and B(x)=B(p)+B(u)-1.
Compute the smaller QW step on u at j. Denote its time by a,
its output by v and its [debit](mass-kernel-lift.md) by

    d = a+sum(v)-sum(u).

Whenever d<=w, the larger step is exactly

    x'=(p,w-d,v),     t=a,

with the same number of visits to the positive terminal. This
output satisfies (1) with r reduced by a. In particular every
such step has zero debit in the full problem. Unlike the
two-sided lift this test does not promise that g(x)=g(u).

**Proof.** Write D for [decoding](peak-gap-code.md). Then

    D(C_x) = D(C_p 0^r) || D(C_u).                           (2)

Indeed start the remaining |C_u| inverse steps at D(C_p 0^w).
Through these steps the left block receives only free zeros.
Its terminal is zero before each inverse step, because the number
of zeros already accepted is strictly less than g(p). The inverse
boundary gate thus fixes both cells, regardless of the right
block. This proves (2), and the birth identity follows by adding
masses. The wall state at x appends a terminal pile M-B(x)+1,
exactly the pile for u at j.

The left block evolves independently for r sweeps and the right
head at site q stays positive. The next sweep after those r
pulls the head left. The time |C_u| is precisely the time for
the marker from h to arrive at q. The consumption test is

    a+|C_v| <= r.

Thus the next reduced departure and the entire remaining marker
route to q fit before that boundary pull. The next departure is
the true one with unchanged terminal observations, and (2) in
reverse gives the output address, with r-a-|C_v|=w-d.

## An exact test with two marked departures

Use relative phases starting at zero. At each site visited by the
marker from the initial departure, take the next active pull
moving the marker left. For q<h the marker's pull through q
starts at phase r above, whether or not (1) holds. This is simply
the time until the final one of C_p becomes the next bit to remove.
Call this phase R_q. Put R_h=0. For the marker from the following
departure at t write R'_q, in the same absolute phase numbering,
so R'_h=t.

At an eligible q, affordability is equivalent to

    R'_q = R_q.                                               (3)

The forward test proves one direction. For the other, (3) means
the next marker reaches q by phase r. The physical left boundary
remains independent through r, so both marker paths are available
in the projected problem. This proves the consumption test above.
Once two markers share a pull, their remaining routes agree.
Consequently (3) at q implies (3) at every smaller site.

In terms of the physical sites, (1) says that outputs of ticks
1 through R_q leave the q-1 cell empty and the q cell positive.
Indeed D(C_p 0^r) has precisely that idle schedule. Conversely
if these outputs hold, the left prefix at phase R_q has code C_p.
Each boundary operation in the preceding r sweeps was idle since
a positive effective count at q-1 would leave positive output there.
Undoing those r steps therefore takes r free zeros, proving (1).

## The diagonal contact criterion

Let M=n and h=n-1. Number particles from one. Put N_i equal to
the first positive tick whose output has gap at most one between
ranks i and i+1. Starting at the second departure t, use the
[descending scan](mass-kernel-cover.md) through cuts n-1 down to
i+1. Write F_(i+1)(t) for its absolute end time, with F_n(t)=t.

**Criterion.** An affordable forward lift of reduced mass n-i
exists exactly when

    N_i > F_(i+1)(t).                                        (4)

For the forward implication take i=B(p)-1. The right first
particle is fixed at site q and the gap is free throughout the
certified interval. When the second marker reaches q, the mass
strictly before it first falls below i+1. Its travel from n-1
takes at least n-1-q ticks, at least n-1-i by q<=i. The exact
descending clock therefore places F_(i+1)(t) at this arrival.
It occurs by R_q, giving (4).

Conversely, while the cut is free its right head stays fixed
at some q and the output at site q-1 is always zero. The initial
active pull implies q<h, since a particle at h could not stay
there. The descending scan finishes with its marker on the head
at q. The original marker from h reaches q no later than that,
by monotonicity of the one-site descent rule. Neither can leave
q while the cut remains free. Once q-1 is empty the next positive
effective value there must be one, and it pulls the still positive
head. Thus the free stretch lasts through R_q, giving (1) and
(3). Its left mass is B(p)-1=i, as claimed.

At cap k the direct outer steps are therefore exactly the departures
with N_i <= F_(i+1)(t) at every i satisfying n-i<=k. This is an
offline characterization, independent of any recursive table.

## Earlier cuts can appear

Choose the leftmost admissible digit at reduced mass at most k.
If any eligible digit can pay, this one can too, by (3). Continue
to the end of its affordable interval, clipping at a lower birth
mass in an internal search as in the
[maximal lift counter](mass-kernel-counter.md). Without such a
stop the same digit is still eligible. Because the next step
cannot be paid for there, (3) excludes every later digit too.
An additional successful choice must be strictly earlier.

For example, at width twelve take the address

    (0,1,2,0,7,0,15,0,1,2).

Initially only digit ten is eligible. Its one-step lift takes
two ticks and lowers that digit to zero. Now digit seven is
eligible. It pays for two steps taking eleven ticks and falls
from 15 to 4. In general at most n consecutive lifted intervals
are used per direct step. The bit bound of the preceding counter
remains poly(n) (D+S+exp(O(k))), including the additional label
lookups. This does not bound D+S on long packed laps.

## Computation

The [forward counter](mass_kernel_forward.py) uses the ordinary
recurrence on both parities.

    from mass_kernel_forward import ForwardWall
    table = ForwardWall(14)
    print(table.count(35))
    print(table.work, table.reduced.power.cache_info())

These cold runs use ordinary mass cap 14. The last column charges
the separate reduced powers. It excludes labels and short edges
of the reduced table, included in the theoretical bound.

| n | Positive runs | Direct outer steps | D | S | Intervals lifted | Reduced powers |
|---:|---:|---:|---:|---:|---:|---:|
| 25 | 649 | 31 | 325 | 225 | 41 | 199 |
| 27 | 1290 | 23 | 539 | 482 | 86 | 473 |
| 29 | 173 | 16 | 1221 | 1284 | 181 | 970 |
| 31 | 7168 | 361 | 18006 | 22680 | 3938 | 7879 |
| 35 | 19586 | 141 | 31133 | 45125 | 6117 | 8893 |

Run `python -m unittest mass_kernel_forward_test`. Tests include
every raw name through mass eleven, all diagonal contact masks
there, the two successive lifts above, and cold packed counts.
