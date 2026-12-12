# Two involutions on terminal visits and peaks of the last-prime width

At a descent the last prime grows by one cell. Mark such a destination
if a rise occurs before the next descent. Call this a **peak**. Also
mark every terminal visit. Starting at the packed root, these events
admit a weighted walk by two involutions J and H. One acts on a
prefix and a schedule independently. The other tests the schedule
until its first failure and splits there.

The rules below include failed [long-tail tests](tail-clock.md).
They decide a larger class of exact gaps directly and give an
[exact counter](cut_time_peaks.py) for every n. Its work is quadratic
per visited event. The number of events remains unbounded by this
argument beyond ordinary finite state space bounds.

## 1. A schedule for a right prime

Write A for a sweep, I for its inverse, D for
[particle retiming](family-reversal.md), F for the
[contact reflection](reflection-bridge.md) and E for the
[reverse-erasure dual](reverse-erasure.md). At width n,

    F = I^(n-1) D,    E = I^n D = F A,    F(x || 1) = E(x) || 1.

Each is an involution reversing A. Include the empty word with all
three maps trivial. Use the [tail triangle](frontier-retention.md)

    K(a || w) = a || I K(w),       rho_d = K^(-1) A^d D K.
    rho = rho_1.

All rho_d are involutions. A word is parked if every suffix has mass
at most its width. It is strictly parked if every nonempty suffix
has mass strictly less than its width. A, I, K, K^(-1) preserve both
conditions by the individual gate inequalities. D does too. For
example, factor a parked word by taking a Catalan block up to the
first strict prefix deficit, then a separating zero, then repeat.
The final block may lack a separator. Strict parking is exactly the
case of a final separator, or the empty word. Apply the
[forest formula](family-reversal.md#6-what-this-transformation-does-and-does-not-reduce)
for D.

A schedule q is a word of nonnegative waits. Define

    b = |q|,   s = sum(q),   t = b-1-s.

Use the following domain for peaks. Require b>=2 and q=h || 0 || 0
with h strictly parked. Equivalently, every suffix starting at a
positive entry of q has width minus mass at least three. In particular
t>=1. All rho_d preserve this domain, as a parked word commutes with
appending zeros through A, I, D and K. The prime associated to q is

    Gamma(q) = (t+1, 0) || K(h).

This gives exactly the primes of width b whose second entry is
zero. Indeed a Catalan word is prime if all proper nonempty suffixes
are strictly parked in the sense of their total masses. Inverting K
on the tail of such a prime recovers the admissible h and hence q.
By the [last-prime split](prime-slices.md) these primes occur exactly
after descents. Directly,

    I Gamma(q) = (1, t) || I K(h),

with a prime of width b-1 after the one. In a larger word that one
is swept back into the left prefix.

For 0<=d<t the right word still has prime width b and

    A^d Gamma(q)
      = (t+1-d) || (1+q_1,...,1+q_d) || 0 || K(h[d:]).       (1)

Here h[d:] drops d entries. The head pushes through the positive run,
and the next one resets against the head of the remaining triangle.
This proves (1) by induction. Strict parking of the remaining tail
and head at least two prove primeness. At time t the word starts
with one. More precisely, define

    V(()) = (),         V(a || beta) = 1 || I^a V(beta).
    A^t Gamma(q) = V(q).                                      (2)

For s=0 this is the packed root ramp. Otherwise write q=a || beta
and take the last step of (1). Its suffix after the first one is
A^(t-1) Gamma(beta) by (1), with the time-t step included when a=0.
Indeed t(beta)=t-1+a. Induction on the width proves (2). Equivalently,
for s>0 the right side of (1) still holds at d=t. The same formula
for beta at d=t-1 gives equality of the two suffixes. A beta of
mass zero reaches all ones only at its own final step.

## 2. Peaks, schedules and the first failure

Our events are

    P(z,q) = I^t z || Gamma(q),
    T(u)   = u || 1.

The prefix z is Catalan, possibly empty. Require it to be quiet,
meaning that z,I z,...,I^(t-1) z all end in zero or are empty.
This is exactly the peak condition. During t forward sweeps on P
the boundary is idle and the physical word reaches z || V(q).
A rise has just occurred. Any earlier descent after the initial
one precludes that rise by (1). Thus a post-descent state is a peak
precisely when this idle interval succeeds. In the converse direction
the first descent before or at time t starts a new prime by the
reset in section 3.

To extend a prefix z by a schedule, append a one, then apply as many
forward sweeps as indicated by the first wait. Continue this way
through the waits. Every one of these sweeps must end in zero.
Write U(z,q) for the result when all waits are **valid**. Reversing
this construction is exactly reverse erasure up to the given cut.

Now try the waits of q from the peak. With q=a || beta, (2) places
the one at the end of the left prefix and I^a V(beta) on the right.
A zero wait takes no step. For a>0, the suffix has length at least
three and t(beta)>=a+1. The right word is

    A^(t(beta)-a) Gamma(beta).

It evolves independently while the tested sweeps on the left end
in zero. At times 0 through a-1 of this test it is prime with
positive second entry by (1). Thus no new event occurs. When all a
sweeps pass, the right word becomes V(beta), as wanted. If all
remaining waits are zero the terminal word is already present.

If q is valid, the next event is therefore U(z,q), terminal, after
exactly t+s=b-1 steps. Otherwise write

    q = alpha || a || beta,
    u = U(z,alpha),      A^j (u || 1) = v || 1,              (3)

at the first invalid wait, with 1<=j<=a the first positive terminal
visit there. At this step, t+sum(alpha)+j from the peak, a descent
occurs. It may take further descents to reach the next peak.

## 3. A descent becomes one prepended wait

Suppose a prefix sweeps to v || 1 and the current right prime is
W=A^d Gamma(q), 0<=d<t. Then the new state is

    v || Gamma(q_new),       rho(q_new) = d || rho(q).         (4)

Indeed the new prime is (1+W_0,0) || A(W[1:]) by the boundary reset.
Its tail is strictly parked by primeness of W. Write L(x)=A(x+e_0)
for a left injection. By (1),

    W[1:] = L^d (0 || K(h)).

Each injection appends the next 1+q_i to the positive run and
exposes the next zero. Thus D(W[1:]) = d || D K(h) by the
[creation identity](family-reversal.md#2-creation-and-injection-are-exchanged).
Applying K to rho(q_new) gives

    A D (A(W[1:]) || 0 || 0)
      = D(W[1:]) || 0 || 0
      = d || D K(q) = K(d || rho(q)),

proving (4). In particular t(q_new)=t+1-d.

Use the following greedy operation grow(w,p) for an admissible p.
Look at w,I w,...,I^(t(p)-1) w. If none ends in one, return
(w,p). Otherwise take the first index d ending in one, remove that
one from I^d w, prepend d to p, and repeat on the smaller prefix.
The new t is t(p)+1-d, so the new schedule is admissible. If the
output is (z,alpha || p), then U(z,alpha)=w. Conversely, admissibility
of alpha || p, validity through alpha and quietness of z force
this same greedy output. In fact each prepended wait d satisfies
d<t of the remaining suffix by the slack condition, and the zero
wait also satisfies it.

From any post-descent state v || Gamma(q), compute

    (z', alpha' || rho(q)) = grow(E(v),rho(q)).               (5)

The additional time to the next peak is |alpha'|+sum(alpha').
Indeed I^d E(v) = F A^(d+1) v ends in one exactly when that prefix
sweeps to a terminal word on step d+1. Removing that one gives E
of the next smaller prefix, and (4) gives the prepended wait.
Each such descent reduces the prefix length. At the final quiet
prefix the actual peak data are related to the output of (5)
by the reflection proved next.

## 4. Two involutions and the elapsed time

For peaks and terminals define

    J(P(z,q)) = P(E I^t z, rho(q)),        J(T(u)) = T(E u).

This preserves the quiet condition, since E I^t z = F I^(t-1) z
reverses the t quiet tests. It is an involution. If s=0 on terminals,
its physical meaning in either case is

    J(x) = A^s F(x).                                          (6)

Here are details. At a balanced cut of width k one has

    I^k D(x || y) = E(x) || D(y),         k=|x|.              (7)

For one-based ranks j<=k, the particle formula on the left uses
A^(k-j+1) on x || y. The site equals that on x alone by
[balanced-prefix coupling](reverse-erasure.md#1-reflection-of-an-erasure).
For j=k+i it uses I^(i-1). The inverse rank rule depends only on
the preceding rank and ranks at or to the right of the particle.
At most one rank of the suffix is lost per step, proving (7).

The creation identity gives

    I^t D Gamma(q) = Gamma(rho(q)).

Indeed D Gamma(q) applies t+1 injections to (0,0) || D K(h).
The first produces (1,0) || A D K(h). Applying t more is the
same as starting with head t+1 there and sweeping t times, since
each head still pushes. Use (7) on P, then apply I^t. The left word
E I^t z is quiet, so those t sweeps factor. This proves (6).
In particular (5) gives the J-image of the next peak.

Define H and a positive forward weight Delta by the following rules.
They satisfy

    next(x) = J H(x) = A^Delta(x) x.

* At a terminal T(u), if A u is empty or ends in zero, take
  H=T(E A u) and Delta=1. If A u=v || 1, the first step descends
  to v || Gamma(0,0). Use (z',q')=grow(E(v),(0,0)). Take
  H=P(z',q') and Delta=|q'|-1+sum(q').
* At a peak with valid q write U(z,q)=w || 1. Take H=T(E w)
  and Delta=b-1.
* At a peak with failure (3), set

      a' = |beta|-2-sum(beta)+j-a,
      (z', alpha' || a' || rho(beta)) = grow(E(v),a' || rho(beta)).
      H = P(z', alpha' || a' || rho(beta)),
      Delta = t+sum(alpha)+j+|alpha'|+sum(alpha').             (8)

Indeed the right prime immediately before failure has d=a' in
(1) for beta. Apply (4) then (5). In particular a'>=j, a'<t(beta).
Steps through any failed earlier quiet test are included in Delta.
Section 2 and (1) show that the identified event really is the next
one, including when a rise releases several ones.

The map H is an involution. The two terminal cases follow from
reversal and the greedy uniqueness after (4). In particular, when
U(z,q)=w || 1, the final two zero waits give w=w' || 1 and
A E w = F w = E w' || 1. Greedy growth from w' and (0,0) recovers
the whole peak. In (8) the new prefix extends through alpha' to
E(v). By applying F to (3), its first failed visit at a' takes
exactly j steps and reaches E(u) || 1. The next formula for a
recovers a, and the new final suffix is beta. Greedy uniqueness
recovers the initial peak. In all cases the reverse weight is

    Delta(H x) = Delta(x) + s(x) - s(H x).                   (9)

## 5. Counting to the opposite fixed point

For n>=2 start at P((),0^n), the physical root R_n. It is fixed
by J. The section cycle is a permutation orbit under J H and
includes the all-one terminal after n-1 steps. Since J reverses
J H, section index i goes to -i under J and to -i-1 under H.
Thus the opposite side is the first positive J-fixed vertex or the
first H-fixed edge, whichever comes first.

With L the elapsed physical time to the current event x, the
primitive physical period is

    p = 2L-s(x)             for a J-fixed vertex,
    p = 2L+Delta(x)-s(x)    for an H-fixed edge.              (10)

Both expressions are multiples of p by (6) and F(R_n)=R_n.
Since L>=n-1 and s<=n-2 there, they are positive. Each is less
than 2p, since in the edge case the destination is also before the
end of the lap. This proves (10).

Terminal parity equals one exactly for a J-fixed **terminal**
opposite the root. All other terminals pair by J. Thus there is no
midpoint replay. The physical count is (1+epsilon)p-n+1, with the
width-one case handled separately. The [counter](cut_time_peaks.py)
charges O(n^2) coordinate operations per event, including all
triangles and prefix tests. In grow the successful tests consume
at most n prepends and O(n) inverse sweeps in total by the t update.
The single final unsuccessful test adds at most n more. There are
O(n log(n+1)) working bits. This is a different section from the
[family counter](family-reversal.md), with the same limitation that
its half-orbit can still be large.

## 6. Direct tests for terminal gaps

Take a terminal y ending in two ones. Set (z,q)=grow(y[:-2],(0,0)).
Then U(z,q)=y and the preceding peak is P(z,q), exactly b-1 ticks
back. Apply J. Write z*=E I^t z and q*=rho(q). The first **positive**
inverse terminal wait from y is

    g >= 2b+s-2,     with equality iff q* is valid over z*.    (11)

On equality the contact reflection of the endpoint is U(z*,q*).
Indeed the reflected peak occurs b-1+s ticks forward from F(y) by
(6). It is the next event there by H involutivity. From that peak
the first possible terminal is b-1 ticks later by the moving zero
in (1). More explicitly, on the full word just before its marker
the swept prefix either pushes a one into the marker or leaves
it zero. A push moves the marker right one cell by resetting
against the next entry. A wait keeps it fixed. The remaining
suffix stays strictly parked under either update, hence its final
zero persists until the marker itself reaches it. The initial
marker is the second site of Gamma. Its last push therefore takes
at least b-1 sweeps. A failure at (3) creates a fresh marker in
a prime of width |beta|+1. Only a-j+sum(beta) ticks then remain
before the putative terminal, fewer than |beta| by slack. Hence
equality is impossible after failure. The valid case follows from
section 2.

For y=u || 1^L with complete reverse-erasure cost s=w(u) and
L>=s+2, growth reaches the empty prefix. Here b=n and q is exactly
the vector of inverse waits at increasing widths, padded by L
zeros. Equation (11) gives the [long-tail clock](tail-clock.md)
and an involutive test in terms of **both** erasure schedules.
For example y=(1,2,0,1,1,1) already has q=(0,1,1,0,0,0), q*=q.
Its first wait is 12 despite L=3<s+2 for the maximal trailing run.

Finally the schedule reflections respect all parked separators.
For x Catalan of width r and any parked w,

    rho_d(x || 0 || w) = rho_d(x) || 0 || rho_(d+3r+2)(w).    (12)

Indeed K acts on the suffix by I^(r+1) K since the zero remains
inert in all rows. D acts there by A^r D and K^(-1) by
K^(-1) A^(r+1). This proves (12), also for r=0. Thus the failure
rule (8) transforms its untouched right packets independently.
The next J may rotate them by a different power, and a later
failure can reach them. No bound on those interactions is assumed.

Run `python -m unittest test_cut_time_peaks` for direct section,
reflection, weight and first-return checks on all Catalan words
through width nine. The tests also compare the half-orbit count
with literal root laps through width 25 and the long-tail formulas
with [tail_clock.py](tail_clock.py).
