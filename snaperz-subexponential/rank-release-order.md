# Ordered contacts and coalescing markers

On the packed lap, the number of [optimal jumps](rank-release-adaptive.md)
across a band of cuts is within a factor 2n of a simple image size.
The image is obtained by passing packets of time backwards through
successive ranks. Packets at the same time merge. On the full band
the surviving times have an equivalent test using two stopped clocks.
The proofs also give an ordered variant of the [recursive
counter](rank-release-images.md).

Use one-based ranks and zero-based sites. Write \(x_t=A^t R_n\) and
\(p_j(t)\) for the site of particle j. Take a nonempty band of cuts
\(a,\ldots,b\) with \(1\le a\le b<n\), of size \(h=b-a+1\).
At cut i let \(g_i(t)=p_{i+1}(t)-p_i(t)\). Consider two events
on the output of tick t.

* A contact means \(g_i(t)\le1\).
* A rise means \(g_i(t)=1\), exactly when particle i+1 moved one
  site right.

Both occur on the all-one phase. For either choice of event let
\(N_i(t)\) be the next event time strictly after t and \(P_i(t)\)
the previous time strictly before t. Use unwrapped integer time.
Put

\[
 F=N_a\circ\cdots\circ N_b,\qquad
 H=P_b\circ\cdots\circ P_a.
\]

Thus F uses decreasing cuts forwards and H increasing cuts backwards.
Let Q denote the size of the image of H modulo the period p.

## What survives in the image

For either choice, \(F(t)<s\) if and only if \(t<H(s)\). Indeed this
is the one-event test that some occurrence is strictly between t and s,
composed in opposite orders. Consequently

\[
 H(s)=t\quad\Longleftrightarrow\quad F(t-1)<s\le F(t).
\]

Both maps are nondecreasing and commute with adding p, so Q counts the
positive increments of F over a lap. It is also the size of the image
of F modulo p, since its constant intervals partition the cyclic input
and each new value begins one interval. The same statements hold
for any equal powers of F and H.

Begin with duration one and terminal count \((x_{s-1})_{n-1}\) at
each phase s. At each cut i in increasing order move every current
packet at s to \(P_i(s)\), adding their weights on coincidences.
The final packet at t contains exactly the duration and pre-sweep
terminal count over \([F(t-1),F(t))\). Their totals are p and the
full visit count. This is a counting identity. The [offline
calculator](rank_release_order.py) uses the entire supplied lap.

The same file includes a reverse scan generating the final packets
with O(n) integer registers and p+O(n) inverse sweeps. On the initial
packed ramp, \(F(0)=h\) for contacts and \(F(0)=n-a\) for rises.
Indeed every cut is initially in contact, and the first rise across
i is on tick n-i. Start at \(x_{F(0)}\), found directly on the ramp,
and run backwards one lap. Before each inverse step place a unit at
the first cut, carrying as its observation the terminal bit just
after the inverse step. Move packets at that new phase, simultaneously
at all cuts. The injected phases s range from \(p+F(0)\) down to
\(1+F(0)\), so their outputs H(s) all lie in 1 through p. Stop
injecting on the first return to the start, then continue backwards
to the root to flush the remaining packets.

## Comparison with arbitrary free jumps

Write B for the minimum number of jumps on this band. Each jump
uses only free ticks at one cut, followed by one unrestricted tick.
For contact events and rise events respectively,

\[
 Q_{\rm contact}\le hB,\qquad B\le hQ_{\rm contact},
\]
\[
 Q_{\rm rise}\le hB,\qquad B\le(h+n-1)Q_{\rm rise}.
\]

For the first inequality of each pair, start F anywhere in the
input interval \([u,v)\) of one jump. At least one required cut
has no contact on ticks \(u+1,\ldots,v-1\). So some step of F
reaches v or later. At the first such step, its value is the first
event on that cut at or after v. There are at most h possibilities,
and subsequent steps depend only on this value and the cut.

Conversely split the input phases into the Q intervals of constancy
of F. If such an interval starts at u and ends just before v, then
\(F(u)=F(v-1)\ge v\). The path from u to \(F(u)\) for contacts gives
h legal jumps, which may be clipped at v. For rises it gives at most
h+n-1 jumps by the marker argument below. Use cyclic intervals here.
A legal jump cannot contain a root tick strictly before its final
tick, since the root has every cut in contact. The partition therefore
also works from root to root.

## Following the same marker in two orders of service

Start a [stopped marker](peak-gap-stopped.md) on the site of rank
j=b+1. It stays there on a push and follows its entire pile one site
left on a pull. Track a current rank on the marker. When this rank
takes D, decrease it by one. Indeed the preceding particle now sits
at the marker's site. When the current particle has joined its
predecessor, hence has output gap zero, it follows the marker, and
one may also decrease the rank by one. On a free tick the current
particle is stationary.

Always taking the optional decrease gives descending contacts until
the tracked rank reaches a. Never taking it gives descending rises.
Both rules follow the **same physical marker**. The first finishes
no later than the second because every rise is a contact. At that
first finish, if the second rank still exceeds a, every particle
from a through the second rank is at the same site. The gap across
a must stay zero until the second rank reaches a, which happens
exactly on a rise across a. Otherwise both rules finish together
with gap one. In formulas,

\[
 F_{\rm rise}(t)=\min\{s\ge F_{\rm contact}(t):g_a(s)=1\}.
\]

While ranks a and a+1 are joined, a step preserving the join either
pulls the pile left or removes one particle to the right. There can
be at most a-1 pulls. Including the step detaching particle a+1,
there are at most n-a removals. A pull carries the pile without
adding further particles on the right. A removal sends one to the
right and cannot bring another back on the same tick. This proves
the extra bound n-1 and \(Q_{\rm rise}\le Q_{\rm contact}\).

The same argument applies from the first time the marker meets
rank a. Until the tracked rank reaches a, all intervening ranks are
joined from that meeting onwards. If the meeting is the final D,
the gap is already one. In particular with a=1, put
\(f_j(t)=t+T_j(x_t)\), where \(T_j\) is the time for the marker of
rank j to reach the head. Starting at the head costs zero. For
b=j-1, the first time after the meeting at which the head pile
equals one is explicit, counting the meeting itself if possible.

\[
 F_{\rm rise}(t)= f_j(t) + (x_{f_j(t)})_0 - 1.
\]

## The full-band stopped-clock test

The marker time \(T_j\) is the stopped clock of the first j particles.
Write \(\delta_i(t)=T_{i+1}(x_t)-T_i(x_t)\) and
\(d_i(t)=[g_i(t)=1]\). The differences are nonnegative by marker
order. For \(j\ge2\) a step gives

\[
 f_j(t)-f_j(t-1)
   = [(x_{t-1})_0\ge j] + d_{j-1}(t)\delta_{j-1}(t).
\]

If the earlier marker already sits on the head, account for the
one tick explicitly. Otherwise follow the same rank until the
output, changing it to its predecessor just on D. For j=1 the
increment is always one. Subtracting consecutive formulas gives

\[
 \delta_i(t-1)=[(x_{t-1})_0=i]+
 d_{i-1}(t)\delta_{i-1}(t)+(1-d_i(t))\delta_i(t)
\]

with the missing term zero. Thus in reverse time each positive
amount moves to the next cut on a rise, or stays until a rise.
At cut 1 new amounts start exactly at gap one. At cut i>1 every
new amount arrives together with a positive transmission from
cut i-1. Indeed a head of size i pushes, sending particle i to
site one and separating its marker from the head.

It follows inductively that the support of \(d_i\delta_i\) is
exactly the packet image after cuts 1 through i with rise events.
Every cut has a rise, so no mass can persist forever without moving.
On an even native row every odd cut has gap zero or one. At such
a cut a positive amount must transmit immediately, preserving the
support size from the preceding cut. At the final cut

\[
 \sum_{t=1}^p d_{n-1}(t)\delta_{n-1}(t) = p-1
\]

since the packed root is the only phase with head n. In particular
the full-band image test involves only two stopped clocks per
candidate phase. These clock weights and the packet weights above
have the same support but different totals.

## Recursive use and measurements

For the descending rule in [repeated isolated covers](rank-release-images.md)
one may require rises throughout. The implementation uses the contact
rule and waits for the last rise across the lowest cut. Once joined
the two particles cannot become free before this rise. The extra
literal steps take polynomial work, use no new recursive splits
and are clipped at a horizon or event. The repeated-cover bound
therefore holds with the new rule's own N(b,r). In a proper slice
the same proof uses a-1 pulls replaced by at most the initial site
of particle a, still at most n on a packed projection.

    from rank_release_images import Descending, Lap
    from rank_release_order import packets, reverse_packets
    lap = Lap(40)
    print(packets(lap)[0])
    print(lap.maxima(3, (1, 2, 4, 8, 16, 32), descending=True, rises=True))
    print(Descending(3, rises=True).packed(40))
    print(list(reverse_packets(69)))

These are full-band measurements except for the final column, which
uses **all** slices eligible at b=3 with the descending rise rule.

| n | Period | B | Contact image | Rise image | N(3,4) |
|---:|---:|---:|---:|---:|---:|
| 28 | 7520 | 91 | 62 | 20 | 23 |
| 31 | 115318 | 295 | 159 | 129 | |
| 34 | 8920 | 44 | 41 | 8 | 10 |
| 35 | 201661 | 270 | 145 | 111 | |
| 40 | 21606 | 95 | 69 | 30 | 24 |
| 50 | 439822 | 158 | 104 | 55 | |
| 69 | 1125011 | 80 | 77 | 9 | |

Run `python -m unittest test_rank_release_order` to check packet
weights and visits on every band through width 13, the stopped-clock
test through width 22, clipped recursive requests on all Catalan
rows through width seven and literal rise links through width 16.
No subexponential growth bound for the images is known here.
