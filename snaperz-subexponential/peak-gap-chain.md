# Completion times at all ranks and both sweep schedules

Consider a periodic ordinary trajectory x_t of width n in the
[stopped basin](peak-gap-stopped.md). This includes every erodible
trajectory. Number particles from one and sites from zero. Denote
positions by p_i and gaps by z_i=p_(i+1)-p_i, including the fixed
sentinel p_(n+1)=n.

At each rank m<=n take the [shortest projection time](peak-gap-fibre.md)
from the first m particles to their packed root. The resulting
**completion times** are

    f_m(t) = t + T(Pi_m x_t),

where Pi_m is projection and T is the stopped root time. At the
sentinel put f_(n+1)(t)=t+H(x_t) with H the ordinary erasure time.
The sentinel clock can be infinite on a nonerodible cycle.

These lifts admit three descriptions.

1. Their images are nested. The step from rank i to i+1 uses only
   the times when gap i is zero or one.
2. On reversal, the shortest times from the packed fibre are exactly
   [site ages](docs/notes/pulses/pulse-lift-signals.md) with an additive correction.
   This implies that the controlled distance weights for the
   decreasing sweep group the stopped weights of the increasing
   sweep over consecutive falls.
3. At width n>=17 on the packed trajectory, every rank m>=17 has
   an explicit image outside the sixteen-zero section. This gives
   the exact list of all small increments at the last particle,
   including four increments that the decreasing-sweep sampling
   always combines with others.

The algorithms use supplied laps or literal discovery of their
events. No subexponential construction bound is proved here.

## 1. Composition by gap times

Define g_i on integer times by

    g_i(t) = t                                 if z_i(t)=0,
           = min {s>t : z_i(s)<=1}              otherwise.

A missing time gives infinity. The rule is

    f_1(t)=t,              f_(i+1) = f_i composed with g_i.    (1)

Consequently all the finite lifts are nondecreasing and commute
with translation by a period. Each image lies in the preceding
one. The increments on the later lap combine consecutive increments
on the earlier one. Equivalently a jump from v to w under g_i adds
the increments of f_i over (v,w]. Every positive increment of f_m
is a distance between successive image times, and their sum over
a lap is its length.

To prove (1) use the stopped marker, starting at the position of
the chosen particle and decreasing by one when the preceding site
has effective occupancy one. For the sentinel this is the eraser
of a balanced prefix. If z_i(t)=0 the markers for i and i+1 start
together. Otherwise set

    r=p_(i+1)(t),          a=p_i(t+1),           D=r-a.

In fact the following calculation applies whenever r>0, including
an initial tie. One has D>=0 by the rank sweep. At D=0 an ordinary
right move is possible, with suppression if another particle still
shares r. The marker stays at r=a. At D=1 the particle and marker
both fall to a. For D>=2 they both stay at r. These are precisely
the [rank update cases](controlled_peak.py). Thus

    f_(i+1)(t) = f_i(t+1)          if D<=1,
               = f_(i+1)(t+1)      otherwise.                 (2)

The first case is exactly z_i(t+1)<=1. At i=n, D=1 means the new
terminal bit is one and just the marker falls. Iterating proves
(1). Infinite waiting at an internal rank would keep a particle
fixed at a positive site with a permanent empty predecessor,
excluded by the basin hypothesis.

## 2. Rank origins and the two distances

Use the contact reflection K. On a trajectory y_t put

    beta_i(t) = t+i-1-T(K_i Pi_i y_t),        i<=n.

The subtracted term is the shortest distance *from* a packed
projection to the indicated row, with the same value for free A/P
choices and for a fixed sufficiently large completion. At the
sentinel put beta_(n+1)(t)=t-w(y_t), the ordinary
[reverse erasure origin](reverse-erasure.md).

These origins have a simple forward update. Use the positions and
gaps of the current row y_t.

    beta_i(t) = t+i-1            if p_i=0,
              = beta_(i-1)(t)    if p_i>0 and z_(i-1)<=1,
              = beta_i(t-1)      otherwise.                    (3)

Indeed take x_s=A^s K_n y_0. By the
[shared-particle reflection](peak-gap-reflect.md),

    beta_i(t)=n-1-f_i(n-i-t).

For the sentinel use H(A^(-1) K y_t)=n+w(y_t). At s=n-i-1-t
the quantity D of (2) is precisely z_i(y_t), and (2) gives the
last two lines of (3). The packed case is immediate.

Recall the reverse age W on any nonempty positive-headed prefix.
At width one W((a))=1-a. Otherwise drop a positive final cell
for free, and at a zero final cell apply the inverse sweep at
cost one. For every basin row y and each m with r=p_m(y)>0,

    T(K_m Pi_m y) = m-1 + W(y[:r]).                            (4)

In particular this evaluates a distance by a reverse age without
constructing a reflection. For a proof place the label t+y_t[0]-1
at the head, copy the left label into each further occupied site
in order, and leave all empty sites unchanged. The label at site
j is t-W(y_t[:j+1]) by the inverse rule. The ages are finite
through the last occupied site since all those sites are occupied
somewhere on the lap. While a last cell is zero the inverse acts
autonomously on that prefix.

The last particle in the head has the head label by (3). Every
particle at a positive site has its site's label. For a gap of
zero or one this follows by copying the preceding particle. For a
larger gap the particle was at that site on the previous row and
the site immediately to its left is now empty. Its site's label
has therefore stayed the same, just as in (3). Tracing back until
a copy occurs terminates by the absence of permanent empty sites
before the last particle. Finally the occupied cell at r may be
dropped for free in W, proving (4).

This identifies the decreasing-sweep sampling in
[equation (4) of the signal theorem](docs/notes/pulses/pulse-lift-signals.md#2-the-exact-change-of-time).
On the packed lap with y_t=A^t R_n the emitted label is beta_n(t).
It is emitted twice on a rise of the last site, once on a stay,
and never on a fall. The differences beta_n(t)-beta_n(t-1) are
the stopped weights on the reflected lap, in reverse order.
For n>1 they can be positive only on falls, since forward stopped
weights occur only on rises. Thus each run of falls gives a
single combined increment at the following nonfall. Terminal
sampling combines those increments further into erasure weights.

## 3. First shortcut from the packed root

Let j(n) be the first positive t for which A^t R_n can be reached
from R_n in fewer than t A/P steps. Both endpoints may equivalently
be interpreted as projections, with the hidden particles free.
Then j(n)<=p_n by the ordinary return. The initial ramp is shortest
through n-1 because its last particle advances once per step.
Starting at O_n at time s=0 with all labels zero, iterate (3).
At the first s with beta_n(s)>0 one has

    j(n)=n-1+s,       shortest distance=j(n)-beta_n(s).

The saving beta_n(s) is also the gap from the strictly preceding
image of f_n to the packed phase. Indeed on the packed lap starting
at the root it equals -f_n(-j(n)), and all times strictly between
-j(n) and zero have image zero.

The [common cutoff](prefix-ages.md) C_(n-1) supplies an all-width
lower bound for n>=2,

    j(n) >= n+C_(n-1).                                       (5)

For 0<=s<=C_(n-1) the ordinary row from O_n still has a nonempty
balanced prefix of width k<=n-1 with reverse age s, by coupling
to the eroder of O_(n-1). Site k is occupied by the Catalan bound.
Its label is zero by (4). Site labels are nonnegative on this
trajectory and nonincreasing from left to right, because the head
loses at most one unit per step and occupied sites copy from the
left. Hence the last label is zero too. For example j(17)=452
with saving 428, attaining (5), while j(34)=1927 with saving 1872.

## 4. Every nonsection image above rank sixteen

Now assume n>=17 on the packed cycle. Call a time s a section
start if the row is (H,0^16,v) with H>=17. The next start is
s+H+450 by the [unimodal kernel](unimodal-return-kernels.md).
At each rank 17<=m<=n+1 the image of f_m strictly between these
two starts is given by the following rule.

* For H<m the interval has no images.
* For H>=m it contains precisely

      s+1,...,s+H-m        and        s+H+{0,2,8,22}.           (6)

  The first list is empty for H=m. The start s itself is then
  always in the image.

To check the rule follow the descending marker starting at p_m.
Use the [section description](section-prefix-recognizer.md).
A marker starting below 16 during a negative ramp lands at the
section start, since the rank is above 16 and lies in the moving
pile. During the expansion and drain at offset j after s the
first sixteen cells begin with H-j followed by min(j,15) ones.
A rank m>=17 in these cells requires m<=H. If m<=H-j it already
lies in the head. Otherwise it is at r=m-H+j in 1 through 15.
Its projection is the ramp with head H-j followed by r ones.
The [stopped ramp formula](peak-gap-stopped.md) gives completion
time s+H-1+H_G(O_r), with H_G denoting ordinary erasure time.
All r=1 through 15 occur and the distinct small erasure times
are 1,3,9,23. This gives (6).

For a marker initialized at 16 or farther right, consider its
first crossing from 16 to 15. A pull at site 15 occurs only in
the step to offset 15 after a section start, or to offset -15
before one. In the first case the ramp fills its last singleton.
In the second case the negative ramp begins. To see the exhaustion,
during the balanced part the isolated terminal is zero until the
single initiating contact. During the drain it sees an incoming
push onto a positive cell, and during the other ramp steps there
is no effective singleton there.

The first case cannot be the marker's crossing. Site 16 is empty
throughout offsets -15 through 15. A marker cannot start there
or descend to it during this interval, since reaching it from
above requires positive output there. A marker previously at 16
would already have crossed to 15 at offset -15. Thus the crossing
begins the negative ramp and the remaining falls lead exactly to
a section start. This proves exhaustion, leaving the choice of
which starts with H<m are images open.

At m=17 the image size per lap is consequently p_n minus 462
times the number of section starts. At m=n only the root can have
H>=m. The next start s+n+450 is also an image, from starting its
marker at phase s+16 of the root ramp. Hence the positive stopped
weights comprise

    n, 2, 6, 14, 428

and a remaining multiset of sums of whole section lengths, each
at least 467. At the sentinel all images are section starts.

## Checks

[peak_gap_chain.py](peak_gap_chain.py) gives (1) on an explicit
lap, (3) as a streaming update, and the first shortcut search.
The first costs O(np) position operations, the last O(n j(n)).
Run `python -m unittest peak_gap_chain_test` to compare with
direct descending markers and reverse ages through width eight,
and to check the sampling, shortcut and small-weight identities
on packed laps through width 30.
