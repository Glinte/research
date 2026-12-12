# One-way flow of native pairs and its temporal packets

In the [inverse ring rule](ring-predecessors.md), take an aligned ring
of 2d cells. Compress each good pair to a box (u,v) by

    (a,b) = (2u-[u>0], 2v+[u>0]).

Call sum(u+v) over the d boxes M, so the physical mass is 2M.
Label boxes cyclically from zero. The [flow](orbit_lift_flow.py)
moves mass one way, from i+1 to i. Here are two exact consequences.

* If M<d, the entire ring state is equivalent to stationary holes
  and independent 2-Dyck position words. The positions can be read
  from the temporal output of **one box**, in at most 4d updates.
  Each packet shifts by two ticks and undergoes F_2^(-1) on reaching
  the next box. The squared physical inverse likewise acts by F_2^(-1)
  on every packet without changing the holes.
* If M=d, the branching part of the graph contracts to a map on
  d-bit words. Its image is precisely the words of even weight,
  with two preimages each. The first return from a nonconstant
  word takes an even number of steps. Every box outputs exactly
  half that number of units by the return.

The same F_2 is used in the [even counter](fuss-sweep.md). The
subcritical theorem is a temporal representation of the
[stationary spatial decomposition](ring-predecessors.md), not a
shorter clock for its largest component. The critical return time
can still be large.

## 1. One queue and a one-bit inverse

Let F be one physical inverse step and S the one-cell left shift.
The action of S F in boxes is

    r = u_(i+1),       (u,v) = box i,
    a = 0              if u+v=0,
        v+1            if u+v>0 and r>0,
        [u=0<v]        otherwise,
    new box i = (a,v+r-a).                                (1)

Thus u moves out at this tick, r arrives, and the next tick sends a.
To verify (1), the flux inside pair i is -[u>0] and the outgoing
flux from its second site is (2v+[u>0])[r=0]-[u+v>0]. Substitute
in the physical rule and decode the pair starting one cell later.

Given the output (a,b) and a guess p=[u>0], the incoming r must be

    (1-p)b if a=0,    p(b+1) if a=1,    b+1 if a>1.

Then v=a+b-r. These equations suffice on a closed circuit. The
positive bit of r carries the guess into the next box. Each of the
two initial guesses therefore gives exactly one predecessor when
the final bit matches, and none otherwise. If M<d there is a vacant
box, which resets the bit. The same holds for M=d unless all boxes
have mass one.

## 2. Temporal transfer through a box

Put a unit at each time in a weakly increasing list w, allowing
coincident times. Suppose w_j<=2j for j from zero to m-1. Supply
these arrivals to an empty box and then leave it undriven. The
list of output times, with the same multiplicity convention, is

    2 + F_2^(-1)(w)                                        (2)

with 2 added componentwise. In particular at time 2m+1 the box
is empty again.

To prove this, consider a run of r positive units all arriving
together at time t. Let e indicate a nonempty box at that time,
including its outgoing u. On the arrival tick a waiting group
and one incoming unit are scheduled together for the next tick
if e=1. If e=0 all r units wait. Without any later arrival
these r units would leave at times

    t+2-e+2j,          0<=j<r.

This follows directly from the alternating service on a quiet
input. For a next arrival t' let e' denote the corresponding
nonempty bit. Then e'=[t'-t<=2r-e]. If e'=1 any waiting remainder
leaves with the first unit of that next arrival. Thus the listed
times are clipped above by t'+2-e'. When e'=0 the same bound is
inactive. The first bit is zero. After subtracting two these are
exactly the run-start decrement and the intermediate minimum in
the [inverse position scan](fuss-sweep.md#1-inverting-the-scan).
This proves (2). The bound on the final output time follows from
the 2-Dyck inequalities on the inverse.

## 3. Identical holes in space and time

Assume M<d. Write x(t)=F^t x(0) for the physical unshifted
trajectory and z(t) for the boxes of S^t x(t). Write P for the
fixed parked binary word and h_j(t) for the
[parking odometer](ring-parking.md). In particular

    x_j(t) = P_j + h_j(t)-h_(j-1)(t),
    h_j(t+1) = h_j(t)-f_j(t).

Here f is the inverse flux. Fix a box i and put j=t+2i modulo 2d.
By the intra-pair flux in (1),

    2u_i(t) = x_j(t)-f_j(t)
            = P_j + h_j(t+1)-h_(j-1)(t).                  (3)

This is the parking identity for the temporal sequence 2u_i(t).
At a physical hole P_j=0 both odometers on the right vanish.
Consequently temporal holes occur at precisely the ticks where
j is a physical hole. Between them there are even numbers of
ticks. On each interval of length 2m the stream u_i has m units,
and their time offsets w form a 2-Dyck word. The upper bound
w_k<=2k follows by summing (3) on the first 2k+1 ticks.

For box i-1 the corresponding intervals start two ticks later.
The shift and packet change are precisely (2). At the interval
start t for box i, the preceding site j-1 is a physical hole.
Box i-1 is then completely empty, since the second coordinate
of its good pair is zero. Its response is the isolated response
because the interval is followed by at least one unused tick.

Use box zero to store a packet for each start index a between
zero and 2d-1 immediately following a hole. Continue past 2d for
a wrapping interval. This costs at most 4d ticks. The stationary
holes can be found directly by parking the initial ring. Even
without that ring, they can be located from the observed stream.
In a time interval with both endpoints at holes the unreflected
walk of increments 2u_0(t)-1 makes strict descending records at
the holes and nowhere else. For arbitrary starting time, once
the next hole is reached, such records continue correctly.
Hence the second 2d ticks suffice to determine the hole set.

## 4. Inversion and the closed action

Between successive stationary holes the physical word is an
independent Catalan state x of length 2m. If the component starts
at a, its packet from box zero is obtained by halving the
occupancies of

    U_(2m)^(-1) I^a x,

and taking the ordered positions. Here U is the suffix triangle
of the [diagonal theorem](orbit-lift-diagonal.md). Indeed I^a x
is aligned. At index j of this triangle calculation one reads
the local mass minus the outgoing flux after j additional inverse
steps, exactly the left side of (3). This continues to hold at
the last index by the inert hole.

Conversely, prescribe any nonempty hole set with all intervening
lengths even and any independent 2-Dyck packets on the positive
intervals. Double each position, convert to ordinary occupancies,
and apply U, then A^a. This constructs x on the indicated interval.
It is aligned for a even and staggered for a odd. In the latter
case the even head pairs with the preceding hole and its terminal
zero pairs with the following hole. The entire ring is therefore
aligned, with exactly the designated holes. This gives a bijection
including the empty-mass case.

The [diagonal identities](orbit-lift-diagonal.md) now give F_2^(-1)
independently on every packet under F^2. The same packet read 2d
ticks later at the original box therefore undergoes F_2^(-d).
As a check, the aligned component A R_(2m) separated by two
holes has packet (0,...,0) at its first start and a single
canonical F_2 orbit. Its size may still be exponential in m.

## 5. The critical binary return

Suppose M=d. Let A_e denote the box row (1-e_i,e_i) for any
d-bit word e. All other states have a unique predecessor. At
A_e the inverse carry flips at each one of e and is unchanged
elsewhere. Thus the indegree is two at even weight and zero at
odd weight. Follow (1) from A_e up to and including the first
positive visit to any binary row. Such a return exists, since
a forward path avoiding the section forever would enter a
cycle of indegree-one vertices from outside. Likewise each
incoming edge at an even binary word traces back uniquely to
a binary source. The induced map is therefore exactly two-to-one
onto the even words.

The two constant binary words go to the zero word in one step.
For a nonconstant source the initial parking heights just before
all pairs equal one. Formula (3) holds with P identically one
until first return, since the exceptional all-one physical state
is itself a binary row. At the return the heights before pairs
must again equal one. Indeed the only binary row with different
heights is the zero word, and its two immediate predecessors are
the constant binary words.

Hence for every box i and every t through the first return T,

    2 sum_(0<=s<t) u_i(s) = t-1+h_(t+2i-1)(t).             (4)

At T this equals T, proving even duration and the common current
count. In particular each partial output list contains at least
floor(t/2) units by the end of the first t ticks.

Run `python -m unittest test_orbit_lift_flow`. The tests cover
ordinary flux and inverse scans including supercritical controls,
the isolated temporal identity, both directions of the subcritical
coding, the packet action and time shift, and all labelled critical
first returns through six boxes.
