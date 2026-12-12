# One canonical lap by jumps through increasing prefix widths

Let q_n be the number of steps on the
[synchronized completion cycle](erasure-completion-counter.md). There
is another exact forward counter taking **exactly q_n jumps**, each made
of at most n first-terminal queries on strictly increasing prefix widths.
Its initial and stopping state is O_n. It needs neither a seed completion
nor a [root gap certificate](clock-lift.md), at any width. The endpoints
are reflections of positive erasure marginals.

At width 69, for example, the lap needs three jumps and 28 such queries.
Only 145 of the 1125011 elapsed sweeps occur in the full-width waits.
This last feature varies greatly with width. At width 42 the corresponding
fraction is 179662 out of 185444. The [implementation](clock_lift_dual.py)
still pays for every sweep of each requested wait. No subexponential bound
on those queries or their number is proved.

## 1. Propagating the oldest cuts from an arbitrary state

Let y_s be an ordinary erodible trajectory of width n>=1. Write w for
[reverse erasure cost](reverse-erasure.md) and

    g(s) = s-w(y_s).

This is a nondecreasing integer lift, with g(s+p)=g(s)+p for ordinary
period p. At any balanced cut k let its origin be s-w(y_s[:k]). For a
chosen starting time a, mark every positive balanced cut at that time
as old. Exactly those cuts with origin at most a are old among the
positive cuts. Keep the same definition in subsequent rows.

The [age rule](prefix-ages.md) carries over directly. A cut ending in
zero inherits its own old status from the preceding row. One ending in
one copies its left neighbor in the new row. The empty cut in the new
row is never old. Origins decrease weakly with k. Thus the first old
cut k, initially the width of the first prime, moves as follows.

* Hold k when the isolated sweep of the k-prefix ends in zero.
* Otherwise absorb the first prime on its right. If there is none,
  all old cuts are lost.

Indeed the next first old cut must be the first contact ending in zero
at or beyond k. For the absorption step let u be the k-prefix, let z
be the suffix and suppose A u ends in one. If z begins with prime P,
then A(1||z) has a first prime of width 1+|P|, by the
[prime identity](prime-slices.md). The full output is

    (A u)[:-1] || A(1||z),

so that new prime ends at exactly the required cut. Each stage has
finite waiting time since a balanced prefix of an erodible state is
erodible.

For 0<=b<n define a jump from y_t as follows. Advance b sweeps,
initialize old cuts at a=t+b, then stop at first loss. The endpoint
time is

    Phi_b(t) = min { s : g(s)>t+b }.                       (1)

Indeed a full cut is old exactly when any old cut exists, and g(s)<=s.
The loss step is a terminal-one visit because loss requires a full-width
prefix that sweeps to a final one. Earlier sections can also have
terminal visits and their counts must be included.

## 2. Exactly one lap from all ones

Take y_0=O_n and p=p_n. We have g(p)=p. Starting at time zero, every
jump starts at a terminal-one state. Such a time t strictly before p
satisfies t<=p-n. For n>=2 the preceding n-1 steps of the root ramp
beginning at y_(p-n+1)=R_n all have terminal zero. The width-one case
is immediate. Therefore g(p)>t+b, and t<Phi_b(t)<=p. Iterating must
hit p without passing it, even with adaptive offsets in the given
range.

Summing elapsed times gives the primitive period p_n. Sum terminal
visits over the intervals (source, destination], take the parity for
n>=2 and use zero for n=1. The physical result follows from
T_n=(1+epsilon_n)p_n-n+1.

## 3. Which part of the positive support is visited?

On the reflected orbit set x_u=A^u K y_0, with K the
[contact reflection](reflection-bridge.md). Put f(u)=u+H(x_u), with
H the ordinary forward erasure time. The erasure involution E=I K
satisfies w(E x)=H(x)-n and E x_u=y_(-1-u). Hence

    f(u) = n-1-g(-1-u).                                    (2)

The time s=Phi_b(t) has g(s)>g(s-1), so f(-s)>f(-s-1). This says
exactly that K y_s=x_(-s) has positive
[erasure marginal](erasure-marginal-clock.md). Conversely every strict
increase of g is selected by (1) at some integer t, by choosing
t+b=g(s)-1. A single lap may visit only a subset of these endpoints.

For the default b=n-1, write Phi=Phi_(n-1). Define the integer maps

    f*(z) = max { u : f(u)<=z },        J(t) = -1-t.

Both f and f* are nondecreasing and commute with translation by p.
By (1) and (2),

    Phi = J f* J,       f^k(u)<=z  iff  u<=(f*)^k(z).      (3)

The last identity follows by composing the defining inequalities.
This proves the exact jump count by an elementary argument. Suppose
it takes d jumps to reach p from zero. Then (f*)^d(-1)=-1-p. On the
synchronized completion cycle take any lifted coordinate u in
[-p,-1]. We have f^q(u)=u+p for q=q_n, since K preserves the canonical
orbit and the completion cycle makes one lap. Take k=dq and z=-1
in (3), testing the inputs u+l p for all integers l. The left
inequality is equivalent to l<=-d, the right to l<=-q. Thus d=q.

All smaller allowed offsets give at least q jumps, since each Phi_b is
nondecreasing and pointwise bounded above by Phi. Every lap uses at most
the positive marginal support size by the endpoint property. For
example at width 31 the zero offset takes 44 jumps, the default 42,
and the support size is 45.

Another consequence, requiring no image-gap assumption, is

    q_n=1   iff   p_n-H(R_n)<n.                             (4)

Indeed Phi(0)=p iff g(p-1)<=n-1. From (2) we have
g(-1)=n-1-H(K O_n)= -H(R_n), since K O_n=I^(n-1) R_n and the next
n-1 sweeps are free of terminal ones. Equivalently use
w(I O_n)=H(R_n)-1. Apply periodicity to get g(p-1)=p-H(R_n).
With a gap certificate one can strengthen the right side of (4)
to equality p_n=H(R_n).

## 4. Work and verification

In each stage ask for the first positive terminal time h of u and
the endpoint A^h u. If z is nonempty, use a power query on z of
length h-1 including its terminal count. Prepend one to the updated z and
sweep it once to get the new suffix part at absorption, including
the final physical bit. If z is empty the wait contributes exactly
one terminal visit. For d jumps with a fixed offset b, the sum
of all waits is p_n-bd. The initial ordinary sweeps of the jumps
account for the remaining bd ticks.

The implementation skips only discovered cycles in the suffix powers.
A first wait on width m takes at most Catalan(m) sweeps and the suffix
period is at most Catalan(n-m). The corresponding explicit suffix power
therefore costs at most min(Catalan(m),2 Catalan(n-m)) suffix sweeps.
There is at most one stage per m in a jump. Using Catalan(m)<=4^m
and summing from each end gives O(2^n) suffix sweeps per jump. This
bound excludes the prefix queries. Clock and count values in a completed
canonical lap have O(n) bits.

| n | Period | Terminal visits | Jumps | Waits | Time in width-n waits | Explicit suffix power sweeps |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 24 | 942 | 58 | 2 | 7 | 46 | 101 |
| 31 | 115318 | 45826 | 42 | 257 | 52301 | 13569 |
| 35 | 201661 | 56320 | 30 | 193 | 109037 | 9555 |
| 42 | 185444 | 524 | 3 | 21 | 179662 | 1835 |
| 50 | 439822 | 71672 | 3 | 19 | 295008 | 2997 |
| 69 | 1125011 | 791548 | 3 | 28 | 145 | 20401 |

The table omits one absorption sweep per nonfinal stage. At width 69
the three default jumps have durations 369355, 320170, 435486 and
full-width waits 7, 7, 131. Their shorter prefix queries still include
large waits at widths 42, 56 and 68.

Run `python -m unittest test_clock_lift_dual`. This checks the adjunction
against explicit erasure on every erodible state through width eight,
canonical periods and completion cycle sizes through 32 and all allowed
offsets through 22. For the table run

    python -c 'from clock_lift_dual import lap
    for n in (24,31,35,42,50,69):
        print(n, lap(n,1500000))'
