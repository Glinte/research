# Extending a terminal delay to every longer tail

Let q(y) be the first positive inverse return of a Catalan terminal
target y to the last cell. The [tail test](tail-clock.md) can give
an exact affine clock on a family u||O_L. When it fails on all long
tails, a different eraser gives **monotone lower bounds** on
q(u||O_L)-3L. For example,

    q((3,0,0) || O_L)   >= 3L + 332       for every L>=27,
    q((2,0,3,0,0)||O_L) >= 3L + 23480     for every L>=59.

Only one small starting length needs to be examined for each line.
The second line applies to the irregular R_2||R_3 family of the
[driven-sweep probe](forced-clock-latch.md). These are lower bounds.
The actual clocks need not be monotone.

## 1. An eraser on words with excess mass

Take any nonnegative word x with mass greater than width. Until its
last cell exceeds one, repeat these steps, denoted M.

* If the last cell is zero, apply I and count one.
* If the last cell is one, drop it and count **two**.

Write W(x) for the weighted cost to stop. If it never stops, set
W(x)=infinity. Write d(x) for the number of steps without weights.
After p paid sweeps and b drops, the cost is p+2b and the number of
steps is p+b. Capped versions give lower bounds.

Suppose x||v is Catalan, v is nonempty and each nonempty suffix of
v has mass **strictly** less than its width. Then the first inverse
terminal-one time is at least

    W(x) + |v| + mass(v).                                  (1)

Indeed at a drop prepend the dropped one to v without advancing
time. At a paid step the boundary gate sees zero on its left, so
the suffix simply undergoes I. The strict bounds persist under both
operations. For an inverse gate the only possible increase in a
suffix is from (a,0) -> (1,a-1), covered by the strict bound one
site farther left. No terminal visit can occur during this process.
After p sweeps and b drops, the suffix has grown in both width and
mass by b. It still lies strictly inside the last prime. In a prime
of width l with head a, the inverse potential of the
[tail test](tail-clock.md) is 2l-a-1, precisely the width plus mass
of the part after the head. This proves (1), including for a capped
run. In particular W is finite whenever this input eventually visits
the terminal section.

## 2. A forward version and its zero barrier

On a word y with excess mass, sweep A. If the last output exceeds
one, stop **without counting this sweep**. Otherwise drop a terminal
one if present and count one for the sweep plus one for the drop.
Write C(y) for the total or infinity. The legal update is G.
Suppose the first sweep of y is legal. For any Catalan z,

    C(y||z) >= C(y) + |z|.                                  (2)

The [queue composition](queue-cycles.md) works before each legal
prefix update with no balance requirement on y. The last output of
A y just needs to be a bit. Thus infinite C is immediate. Otherwise
run the prefix until one step before its last legal step. Write the
current state as u||v where v is the resulting Catalan queue.
If k and k' are the numbers of drops so far on the prefix and full
words respectively, then

    |v| = |z| + k - k'.

The last legal step on u has to drop a one, since a last zero cannot
become greater than one at the next sweep. With v empty the two
calculations already agree. With e=|v|>0 we show C(u||v)>=e+2.
This suffices by the displayed length identity.

On that last legal step the isolated terminal one of A u pulls
from the head of v and puts a **zero** at the first of the e extra
sites. The remaining suffix still satisfies the weak mass capacity
bounds on all its suffixes, as these are preserved by every forward
gate. On subsequent sweeps follow this zero. An incoming carry of
zero or one leaves it in place. A larger carry puts a one there
which immediately pulls from the next site, moving the zero one
step right. The cells farther right continue to satisfy their suffix
bounds. At the final site a push onto the zero instead gives a one
which is dropped.

While the zero exists, no terminal overflow is possible. Count the
remaining sites starting with that zero, initially e before the
first possible drop. Each subsequent sweep reduces this count by
at most one plus its drop bit. It can reach zero only on a push
onto the **last** zero, reducing the count by one at cost two.
There is one further unit of cost for the initial sweep creating
the zero. This proves the claimed e+2.

## 3. Conjugating the two costs

The [contact reflection](reflection-bridge.md) K has a version at
arbitrary mass N and width m. With one-based particle ranks write

    p_j(K x) = p_j(A^(N-j) x),    E = I K.

The final sentinel for the [rank gates](facilitated-sweep.md) is m-1
because an unrestricted word has only m-1 separators. The forward
scan and its backward scan still apply. The diagonal is ordered
since p_j(A x)<=p_(j+1)(x). The same neighbor times as in the
rank reordering proof show K A=I K. In particular K^2 is the identity
by substituting the particle formula twice, and so is E^2. The last
particle stays put under K. The penultimate particle stays put under
A K=K I. Hence for our excess-mass words

    x ends positively  iff  K x ends positively,
    x ends above one   iff  A K x ends above one.           (3)

Define B(x)=I(x||1). Then K B(x) consists of K x with one more
particle at the last site if that site is positive, or one site
farther right if it is zero, using width m+1 in both cases.
For the old ranks j the exponent after canceling the initial I
is N-j. That many updates of rank j can only need the old N
particles by the one-rank dependence bound. The new final rank
is determined by the last inverse gate on x||1.

Say x is normalized when K x ends in zero or one. Every B(x) is
normalized. For normalized x, applying I to the formula for K B(x)
gives E B(x)=E(x)||1. Moreover

    W(x) = C(E x) - 2,      d(x) = #legal forward steps - 1.   (4)

To prove this, put a=K x=A E x. When x ends in zero, a ends in
zero. Then E M x = a = G E x, and K M x=A a still ends at most
in one. When x ends positively, a ends in one. Let c be the last
output of A(a[:-1]). By (3), x ends above one exactly when c>=2,
since A a then ends in two. In this case G E x=a[:-1] and the next
forward sweep overflows, giving the offsets in (4).

Otherwise x=u||1 and c<=1. In A a the final gate is on (c,1).
By K B(u)=A a the old ranks in A a form K u. Removing the last
particle from A a gives just A(a[:-1]) on those ranks for either
c. Thus K M x=A(a[:-1]) is normalized and E M x=a[:-1]=G E x.
Both erasers charge the same costs until the stop above. Excess
mass ensures they never run out of sites during legal erasure.

Applying (2) to E(B^g x) gives, for **every** excess-mass x,

    W(B^(g+r) x) >= W(B^g x)+r,       g>=1, r>=0.            (5)

## 4. A single certificate

For an erodible prefix u of width m, use the fixed-tail walk of the
[tail test](tail-clock.md). Let s be the paid reverse erasure time
of u, X the resulting left word, and D>0 its excess mass. For
L>=s+D+2 put g=L-s-D-1. The formula there gives the state

    B^g X || 1 || 0^D    after 2L+2m+s-D-2 sweeps.

There is no earlier positive terminal visit. Apply (1) with
v=(1)||0^D and then (5). For every L'>=L,

    q(u||O_(L')) >= 3L' + 2m+s + W(B^g X) - L.             (6)

The same conclusion holds when W is replaced by any partial
calculation of its cost. Constructing the walk, g extensions and
a capped erasure of h steps takes O((m+L)^2+h(m+L)) coordinate
operations after erodibility within the stated range is established.
The [implementation](overflow_clock.py) charges that test too.

Run `python -m unittest test_overflow_clock` for reflection at
nonstandard masses, both erasure identities, the guard bound,
all strictly deficient suffixes on small Catalan words and longer
family checks. Run `python overflow_clock.py` for the two examples.
For the first one s=3, D=2, g=21, d=344 with 6 drops. For the
second s=7, D=3, g=48, d=23500 with 22 drops. These costs can be
large, and the computation has yet to resolve the remaining wait
after the first overflow.

## 5. Bands of lengths with a single offset

Let a_g be the offset on the right of (6), indexing it by g
so L=g+s+D+1. A universal 64-cell band law holds for these
offsets. For some phase j in 0,...,63, a_(K+r) depends on r>=0
only through floor((j+r)/64), where

    K = 1 + 2*336991 + 10775540 = 11449523.

Take y=E(B X)||O_(2*336991). By (2) its first 336991 forward steps
are legal, since each step costs at most two and E(B X) starts
with a legal step. The output during that interval is a bit
stream which can be fed through any number of extra singletons.
The [uniform queue window](queue-windows.md) for arbitrary drives
therefore applies after 10775540 further singletons. This yields
identical eroded states at the same time within each asserted band.
The total legal step counts coincide. The drop counts differ by
exactly the difference in initial lengths. Equations (4) and (6)
give the claim. In particular these bands require no assumption on
the period of the individual overfull word.

For much smaller starting lengths, a [simultaneous calculation](overflow_window.cpp)
uses one forward trajectory from the longest E(B X)||O_r. Track
each shorter prefix by its remaining width j. Before the gate
from site j-1 to j, read the isolated terminal carry. On zero,
leave the marker. On one, decrement it. On a larger carry, record
the first overflow and remove the marker. The queue proof of (2)
ensures that a live marker always has the correct prefix, until
and including this read. Ordered markers can merge on equality.
An overflow of a later marker implies that every earlier marker
also overflows or has already stopped. The same algorithm stops at
a specified time cap. If h legal steps with k drops are known,
C>=h+k gives a valid offset using W>=h+k-2 in (6). The output flag
`exact` refers only to the overflow clock C.

Run

    g++ -O3 -std=c++17 overflow_window.cpp -o /tmp/snaperz-overflow
    for i in 0 1 2; do /tmp/snaperz-overflow "$i" 200 50000000; done
    python -m unittest test_overflow_window

Here are stronger bounds. Each row asserts q(u||O_L)>=3L+offset
for **all** L at least the displayed initial length by (5).
Use the initial words E(B X) given in the code, independently
reconstructed in the Python test.

| u | First L | Legal steps | Remaining width | Offset |
| --- | ---: | ---: | ---: | ---: |
| 300 | 43 | 194018 | 22 | 194003 |
| 300 | 107 | >=50000000 | 99 at cap | 49999908 |
| 20300 | 45 | 23501 | 37 | 23480 |
| 20300 | 109 | 864767 | 84 | 864699 |
| 210 | 44 | 40423 | 26 | 40405 |
| 210 | 108 | >=50000000 | 100 at cap | 49999908 |

This computation shares work across initial lengths and extends
each bound indefinitely. It still uses one sweep per legal step
of the longest input. The offsets concern section targets, without
a proof of membership on the canonical cycle.
