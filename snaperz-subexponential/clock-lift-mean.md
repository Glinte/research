# Mean erasure time and two successive completions

Let Q be **any** erodible ordinary orbit of width n>=1 and period p.
Use the erasure time H and the [completion map](erasure-completion-counter.md)
B(x)=A^H(x) x. Take e=1 except e=0 at n=2,4.

**Theorem.** On Q,

    2 sum_(x in Q) H(x) >= (4n-3+e) p,                         (1)
    2 H(x) + H(B x) >= 4n-2+e               for every x in Q. (2)

Consequently the canonical number q_n of synchronized completion
steps, equivalently the [dual jump count](clock-lift-dual.md), obeys

    (4n-2+e) q_n <= 3 p_n.                                    (3)

For a general B cycle of q steps winding w times around Q, the
corresponding bound has 3wp on the right. In the native even
sectors at n>=6 one can use **e>=2 growing without bound** in
(1)-(3). The improvement applies in particular to even canonical
widths. These are restrictions on the clock, with no faster
evaluation of a completion or its first-return queries.

## 1. Removing the sector restriction on the two-clock relation

For n>=2 let z=u||(1) be any erodible word with a
[positive marginal](erasure-marginal-clock.md), that is, H(z)>H(u).
Put m=n-1, t=H(u), and let Y be the residual queue at time t of
the last singleton, driven by the deletion bits of u. We claim

    S := H(z)+H(u)-4m >= e.                                   (4)

The [two-clock argument](clock-lift-density.md#1-two-clocks-at-a-positive-marginal)
works at individual ticks without pairing. The singleton survives,
so its first input must be one. Each arrival raises the current
head by one. An idle input decreases it by one unless the head is
one, in which case a nonempty continuation restarts with a head
of at least two by the first gate. Write R for the sum of those
restart heads. Counting m arrivals gives the final head h and slack

    h = 2m+1-t+R,       S = 2R + d,
    d = H(Y)-(2h-2) >= l-h >= 0,

where l is the length of the first prime of Y. Indeed the final
arrival gives h>=2 and h-2 idle ticks preserve the first prime.
This proves S>=0.

If S=0 then l=h, R=0 and the first prime is the packed root R_h.
Its [erasure time](deletion-code-counting.md) is h-1+H(O_(h-1))
and is at most H(Y)=2h-2 by prefix coupling. Thus O_(h-1)
deletes at every tick. This requires h=2 or 4. In fact the first
four deletion bits, starting with the empty input and appending
singletons, cycle through 0000,1000,0110,1110. Hence no width at
least four deletes in every tick, and widths one and three do.

Let r be the final run length of arrivals into Y. If the run
is the whole input, m=r and h=m+1, giving only n=2,4. Otherwise
r<=h-1 by head growth. Moreover r cannot be one or three. At
the start of that final run the eroder of u has width r and
erases in r steps, forcing U_r by the
[minimum erasure property](erasure-marginal-clock.md). But this
state was reached by a tick without deletion and therefore
ends in zero, whereas U_1 and U_3 end in one.

Only h=4, r=2 remains. Before these two arrivals the singleton
queue has head two, just reached by an idle tick. With R=0
this tick came from head three, preserving a first prime of
length at least three. Each of the two arrivals lengthens this
prime by one, contradicting l=h. This proves (4).

## 2. Extra slack for the native even sectors

Suppose now that z is in the [native even sectors](paired-layers.md)
and n>=6. It is aligned since it ends in one. The paired head
calculation makes H(u), H(z) odd, so S is even and at least two.

Use the function F from the
[positive prefix theorem](clock-lift-positive.md). We will show

    n <= 4 F^(S+1)(1).                                        (5)

One can thus take e to be the least even integer at least two
satisfying (5) with e in place of S. In particular

    e >= log*(ceil(n/4)+24)-5

by F(v)+24<=2^(v+24).

For the first h-1 idle sweeps from Y, just before sweep i
the first i sites are positive, with head at least two. The
positive run grows by at least one before the possible terminal
deletion, since the incoming carry stays at least two while
consuming positive sites. For i<h-1 the first prime still has
length at least h after deletion. Consequently G^(h-1) Y
starts with at least h-1 positive sites. Its erasure time is
h-1+d, so the positive prefix bound gives

    h+d <= F^(d+1)(1).

At time t let L=|Y|. After tick one the queue started at (2,0)
and received n-2 further ones in pairs. By the
[finite capacity inequality](clock-lift-records.md#how-many-arrivals-can-one-queue-accept)
and L<=H(Y)=2h-2+d,

    n-2 <= 2^(R/2)(2L+4)-R-L-4,
    n <= 4 * 2^(R/2)(h+d).

Since F(v)>=2v, the 2R extra iterations from d to S more than
suffice for (5).

## 3. Averaging over a lap and over two steps

For any ordinary trajectory x_i on Q, write H_i=H(x_i) and
f(i)=i+H_i. This is a nondecreasing integer lift. Its increments
a_i=1+H_i-H_(i-1) are exactly the erasure marginals. At a positive
increment x_i=u||(1) and H_(i-1)=1+H(u). Thus

    H_i+H_(i-1) >= 4n-3+e       when a_i>0.                    (6)

At n=1 this is true directly. Sum a_i times (6) over a lap.
The difference of squares telescopes, leaving 2 sum H_i on
the left. The increments sum to p. This proves (1).

Put b=f(i). Since f(b)>b there is a first s in (i,b] with a_s>0,
and f(s-1)=b. Equation (6) gives

    f(b)+b-2i >= f(s)+b-2i
                = H_s+H_(s-1)+2(s-i)-1
                >= 4n-2+e.

The left side is 2H_i+H_b, proving (2). Summing (2) over a B
cycle yields three times the elapsed time on the left. The
canonical synchronized cycle winds once, proving (3).

The [integer bounds](clock_lift_mean.py) take polynomial work in
the bit lengths of the supplied n and period. Run
`python -m unittest test_clock_lift_mean test_clock_lift_positive`
for all erodible orbits through width ten, canonical jump counts
through width 29 and the larger-width arithmetic.
