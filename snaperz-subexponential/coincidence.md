# Recovering a cycle from adjacent equality times

Take the [Fuss sweep](fuss-sweep.md) on m positions with threshold
k>=1. Let q be any supplied period in these coordinates. For the
ordinary and paired packed roots it suffices to find the least q
at k=1 or 2 respectively and multiply by k.

**Theorem.** A q-periodic diagram in which every rank i reaches
its bound ki is determined by the m-1 binary words

    T_i(s) = [w_i(s) = w_(i+1)(s)],       s mod q.

All these words are nonempty as sets of marked times. There is a
linear-time check in mq small-integer operations, using only two
adjacent words and one current position column at a time. For k=1
there is also a rule by simultaneous replacements of primitive
balanced words. At k=2 the bits are exactly the paired stays in
the [native walks](native-arch.md), after a change of time.

These tests allow arbitrary simultaneous time rotations. To
require a packed root at time zero impose T_i(0)=1 throughout.
The number of passing records with this origin is one if the
packed period divides q and zero otherwise. The root reaches
all bounds since the inverse of the packed state has w_i=ki.
Thus there is no all-contact hypothesis to check separately
on that orbit. The size of q and the cost of *finding* the record
remain uncontrolled.

## 1. One transfer

Use x=w_i, z=w_(i+1), T=T_i and S=T_(i+1). The exterior S is
empty. In the increasing scan, a copy is equivalent to an output
tie. In particular x advances by at most one, and cannot advance
on T. If T is empty, z never copies, hence by periodicity it is
constant with z>max x+k. This is impossible when x reaches ki.

Start with x identically zero at rank zero. For consecutive marks
t<r of T, unroll the time circle and take

    v = first s>t with (s-x(s)) - (t-x(t)) >= k,
        truncated at r.

The candidate on this interval is

    z(s) = x(t) + min(s-t, v-t),               t <= s < r.       (1)

There are two cases.

* If v=r, the only mark of S on this interval must be r-1.
* If v<r, put L=x(t)+v-t-k. Require x(s)<L for v<=s<r-1
  and x(r-1)=L. Allow S to be any subset of [v,r).

In either case check that x(t+1)<=x(t) and continue with z as
the new input. For all-contact histories require max z=k(i+1).

Indeed z starts together with x. Before v the proposed gap is
less than k. Until the last tick a copy is forbidden, so S must
be absent and z advances. The gap stays positive after the first
advance by the bound on x. At v<r the gap is at least k. It
must stay strictly above k until the last tick and must equal k
on that tick. A larger gap would freeze z again. The gap cannot
skip k on the way down. This is precisely the level test. If
v=r a mark is needed on the last tick to force the copy. In
both cases the copy gives the stipulated z(r)=x(r).

Conversely these conditions check each update of the actual
scan including the last tick of every block. The computed positions
are ordered and an increment before the threshold gives z<=ki+k.
Thus no additional global consistency test is needed.

## 2. Ranks as simultaneous replacements at k=1

Define H_i(s)=i-w_i(s) and a_i(s)=1+H_i(s+1)-H_i(s).
Each a_i is a cyclic word of nonnegative integers of mean one.
A nonempty word P is primitive balanced when its total equals its
length and each proper nonempty prefix has mass larger than length.
A single 1 is allowed.

Each T_i is exactly the set of starts of a cyclic tiling of a_i
by the following two kinds of blocks. Start with a_0 all ones.

| Input | Output in a_(i+1) | Constraint on T_(i+1) |
| --- | --- | --- |
| one positive entry b | b | compulsory here |
| P b with P primitive balanced and b>=0 | 0, then length(P)-1 ones, then b+1 | forbidden at start, free elsewhere |

The first case is a singleton. In the other case call the block
an arch. For all-contact histories at least one arch per row must
start at a minimum of H_i. This minimum is read from the partial
sums of a_i-1. The last tiling must consist entirely of arches
since the exterior marker set is empty.

To prove this rule, v=t+1 at every mark, so an interval of
length at least two must satisfy

    H_i(t) = H_i(r-1) = h,     H_i(s)>h for t<s<r-1.

This says exactly that the first r-t-1 entries make up P.
The output heights there and on the extra entry are h+1 at t
and h everywhere else up to r. At r the height is H_i(r)+1.
Taking differences proves the table. On a singleton H_i(t)
increases by one and the nonadvance test is b>0.
A zero output height requires an arch with h=0. Conversely
these tilings obey (1) with all necessary permissions at the
next row. The two convenient local identities are

    a_(i+1)(s) = 1-T_i(s) + T_i(s+1) a_i(s),
    T_i(s)=1  implies  T_(i+1)(s)=T_i(s+1).                       (2)

The local identities alone omit the level test. In particular
the zero entries of a_(i+1) are exactly the ends of runs of T_i.

At a packed origin, the second identity forces T_i to start
with m-1-i consecutive ones, followed by a zero. Conversely
m-1 consecutive ones of T_0 force the packed origin. For m>=2,
the primitive period of this one marker word on the packed cycle
is therefore the whole period.

## 3. Returning to physical time

To relate this to scalar trajectories use the [triangle code](orbit-lift-diagonal.md)
Y_k, starting in the staggered sector at k=2. Put n=km. Let
z(t) be the ordinary position of the particle of one-based rank
k(i+1) after t scalar sweeps. Put c=n-2+[k=1]. The value at
diagonal time s is j exactly when

    t=ks+c-j,     z(t)<=j<=z(t+1).                              (3)

Indeed the prefix mass through j in the triangle applied to a
state equals the physical prefix mass there after n-2-j sweeps.
This follows by taking j+1 inverse sweeps from the (n-1)st
forward sweep, as in the triangle proof. The preceding prefix
uses one later time. Comparing the two with the particle rank
gives (3), including the exterior cuts by total mass and the
empty prefix.

For k=1, a unit physical fall gives no sample, a stay gives
one and an advance gives two successive samples increasing by
one. Conversely every unit increase in the diagonal samples
comes from one advance since the two sample times t agree.
Read the last sample j of each group at physical time t,
starting the particle at j minus the indicator of a double
sample. Fill in any missing ticks before the next group by
unit falls.

At k=2, moves of this particle start when t+z(t) is even by the
[native parity rule](native-arch.md#1-one-walk-for-each-pair-of-particles)
with the origin shifted to the staggered sector. A stay at odd
parity is forced and stays come in pairs. A stationary particle
also has this pairing. Thus (3) picks precisely the start of
each advance and of each paired stay, at the departing position.
The intermediate ordinary diagonal, one scalar tick later, has
that same value on a paired stay, one more on an advance. By
the duplication identity F_1 D(w)=E(w) in the triangle proof,
the former case is exactly T_i(s)=1. This includes the final
particle with its exterior zero mark. Fill intervening ticks by
unit falls as before. The odd particle in each pair is one site
behind immediately after each advance, and together otherwise.

## Checks

Run `python3 -m unittest test_coincidence`. The [implementation](coincidence.py)
is checked on every orbit through m=10,8,6,6 at k=1,2,3,4.
At k=1 and 2 every reconstructed physical column is compared
with ordinary sweeps, including cycles outside the all-contact
set. The [tests](test_coincidence.py) also enumerate all binary
records through q=7 on small strips and check exact multiplicity
against the state permutation.
