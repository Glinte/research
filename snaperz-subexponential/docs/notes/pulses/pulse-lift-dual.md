# Reflecting a shortest controlled path at any row

Take the threshold-two [position sweep](pulse-lift-extension.md) F
on m particles. Write a=m-1 for the last rank, p(x)=x_a for its
position and R for the packed root. The [forward clamp](pulse-lift-clock.md)
H and [inverse clamp](pulse-lift-reverse.md) L use the current
p(x) as the wall at each step. Their first packing times h and g are
the shortest controlled distances to and from R, respectively.

For **any** admissible word x, let q=p(x) and define D by

    [(D x)_j <= i] = [(F^(a-j+i-q) x)_j <= i],       0 <= i <= 2j.  (1)

This is the [corner reflection](pulse-lift.md#2-a-reflection-through-the-sum-of-rank-and-site)
of the ordinary trajectory at a phase chosen using q. In particular
it defines an admissible row. [Computing D](../../../pulse_lift_dual.py)
uses only O(m) ordinary sweeps or inverses. This D does not denote
duplication of ranks.

**Theorem.** A step of L that lowers the last position leaves D
unchanged. Every other step of L becomes one step of H under D.

    D(L x) = H^(1+p(L x)-q) D(x).                                  (2)

For 0 <= i <= q let T_i denote first time at last position i or
below, counting time zero. Then

    T_i^H(D x) = T_i^L(x) - q + i,       h(D x) = g(x) - q.         (3)

The identities include infinite waits. They extend the
[reflection at the ramp](pulse-lift-reverse.md#2-a-moving-right-wall-in-the-threshold-two-reflection)
to every starting word. On the packed orbit x_t=F^t R one has

    D(x_t) = x_(p(x_t)-t).                                          (4)

Indeed the packed root is fixed by the corner reflection before
the site diagonal, and (1) samples the reflected trajectory at
time q-a. Equivalently the packed tests satisfy

    [(x_t)_j <= i] = [(x_(a-j+i-t))_j <= i].

## Independence of the extension

Use ordinary dynamics on a larger word with the first m ranks at
phase zero equal to x. Take X(s) to mean its row in **backward**
time s. Choose the [suffix witness](pulse-lift-reverse.md#1-backward-comparison-and-a-suffix-realizing-equality)
so for s >= 0 its first m ranks equal L^s x and for s >= 1 its
rank a+1 equals p(L^(s-1) x). Any finite horizon needed below
can be realized with a sufficiently long suffix. For negative s
use the ordinary continuation of this same larger word. After
reflection write Y(r) in forward time, with origin chosen so

    [Y_j(r) <= i] = [X_j(r+j-i) <= i].                             (5)

This is the corner formula with the site diagonal on each side.

We claim Y(q-a) restricted through rank a is exactly D x.
For rank j and level i let d=a-j and s=q-d-i. We must show the
test at X_j(s) agrees with that at rank j of F^(-s) x, even
though the suffix can change the prefix trajectory.

* For s=-v <= 0 with v <= d the suffix cannot affect the rank
  yet. Each forward update reads at most one old rank farther
  right. For v>d both tests hold. Each rank after a step is at
  most its old right neighbor, and the last position of the
  prefix advances by at most one. After v steps this bounds the
  rank by q+v-d=i.
* For s>0 the two backward rows agree when capped coordinatewise
  at q-s+1, enough because i<=q-s. To see the cap rule, take two
  outputs agreeing after capping at c>=1. Their inverses agree
  after capping at c-1 provided both walls are at least c-1.
  In the [inverse run rule](pulse-lift-extension.md#1-the-input-and-the-wall)
  runs below c have identical boundaries. A run followed by an
  output at least c has its next strict predecessor value at
  least c-1, as that rank advances by at most one. The final
  wall also meets this bound. Filling the run by successive
  increments capped at that value gives identical results up
  to c-1, and all later ranks are at least c-1. Begin with
  identical outputs capped at q+1. On inverse step s the L wall
  is at least q-s+1, since L lowers the end by at most one.
  Induction gives the stated agreement.

## The moving wall and the hitting times

Put q_s=p(L^s x) and r_s=s+q_s-a. Applying the same argument
shifted to backward phase s gives

    Y(r_s)[:m] = D(L^s x).

At this time ranks a and a+1 are tied. Indeed at each i<=q_s,
their tests in (5) use X_a(s+q_s-i) and X_(a+1)(s+q_s-i+1),
which coincide by the witness. At i=q_s both tests hold.
Since r_(s+1)-r_s is zero or one and r_s tends to infinity,
Y on these first m ranks follows H at every tick from r_0
onwards. This proves (2). For i<=q, (5) at r_0+t now reads

    [p(H^t D x) <= i] = [p(L^(q-i+t) x) <= i],      t >= 0.

The L trajectory cannot reach that level before q-i steps.
This proves (3).

Run `python -m unittest pulse_lift_dual_tests` for direct checks of
(2) through seven particles, all levels in (3) through six including
nonpackable words, and (4) on packed laps through twelve.

## The excess over packed erasure

Use even physical width n=2m and let P be the F period of R at
threshold two. The physical blockless period is 2P. On this lap set

    A(t) = t-g(x_t),       B(t) = t+h(x_t),       f(t) = p(x_t)-t.

Both clocks are nondecreasing, since one F step is an allowed
control, and both gain P over one lap. By (3) and (4),

    A(t) = -B(f(t)).                                                  (6)

The map f is nonincreasing by the unit advance bound. Thus an
increment A(t)-A(t-1) is precisely the sum of the increments
B(s+1)-B(s) for f(t) <= s < f(t-1). This works across the lap
boundary without reducing the times modulo P.

Write E for the ordinary erasure time of the packed physical
root. By the [shortest return theorem](pulse-lift-reverse.md)
and [doubling of g](pulse-lift-jumps.md#3-suffix-powers-and-visit-counting),
E/2=1+g(x_(-1)). The predecessor x_(-1) is the ramp ending at 2a.
Consequently

    E/2 = -A(-1) = B(2a+1),
    (2P-E)/2 = sum_(s=2a+1..P-1) (B(s+1)-B(s)).                     (7)

Indeed A(P-1)>=0 so B(2a+1)<=P. On this last summation interval
a positive term requires a rise of the last rank. Otherwise F
agrees with clamping, reducing h by one at every nonpacked input.

## One jump for erasure and one per further contribution

There is a way to count this excess by whole spans, without
evaluating the clocks along the lap. From a phase r, perform the
following steps on the ordinary F orbit.

1. Advance one tick.
2. Advance until the first q>=0 with p(x_(r+1+q))<=q.
3. Starting there at y=x_(r+1+q), advance by h(y) ordinary ticks.

The packed reflection test at the final rank gives
q=p(x_(-r-1))<=2a. Hence y=D(x_(-r-1)) and (3) gives the length
and endpoint time of the jump,

    length = 1+g(x_(-r-1)),
    Z(r) = r+length = -A(-r-1) = P-A(P-1-r).                        (8)

At every r in [0,P) the jump has positive length and ends by P
since A(P-1-r)>=0. Starting at r_0=0 and iterating r_(i+1)=Z(r_i)
therefore reaches exactly P. The first jump accounts for E/2.
Twice the sum of **all further jump lengths** is the excess 2P-E.
The jumps from the second onwards group the terms of (7). Indeed,
r_(i+1)=B(f(-r_i-1)), so each length after the first is a difference
of B at successive nondecreasing arguments. At the final argument
B has reached P, and terms up to phase P still outside the groups
vanish.

For physical n>=18 **each** of these jumps accounts for at least
468 physical ticks. The first takes twice the increment A(0)-A(-1).
Each later length in paired ticks is a positive sum of increments of
A by (8). Under duplication twice each increment is a single
unit-threshold clock increment, as the intervening split step has
zero weight. The [section bound](pulse-lift-signals.md#4-every-emitted-label-is-a-section-time)
puts every positive physical increment at 467 or more, and these
increments are even. Thus the number of jumps after the first is
at most floor((2P-E)/468).

**Jump count.** It is exactly the number of
[increasing-rank jumps](pulse-lift-jumps.md) at the same width.
For that method the next phase from t is

    C(t) = min {u : A(u)>t}.

Write V(u)=A(u)-1. Monotonicity and integrality give

    C(t)>u   iff   t>V(u).

Iterating the equivalence gives C^k(0)>P-1 iff V^k(P-1)<0. By
(8) the latter iterate is P-1-r_k up to termination. Both methods
therefore finish at the same k, even though their intermediate
phases can differ.

## Strictly decreasing first-hit queries

The third step of a jump works for any positive threshold tuple k.
Let h_j(x) be the clamped packing time of the prefix through rank j
and let z=F x. Whenever x_j=0, h_j(x)=0. Otherwise

    h_j(x) = 1+h_j(z)         if x_j-x_(j-1)>k_j,
             1+h_(j-1)(z)     otherwise.

In the first case the clamped and ordinary steps agree through
rank j. In the second the clamped last rank copies its updated
predecessor and stays tied forever. The shorter prefix at that
first update agrees with z even if the full sweep raises rank j.

Start at j=a. During the first case the rank stays fixed and the
prefix strictly before it runs independently. Use the
[wait and suffix powers](pulse-lift-jumps.md#3-suffix-powers-and-visit-counting)
until the preceding rank first reaches x_j-k_j. Then take one full
step and decrease j by one. Stop when the current rank is zero.
The recurrence proves that the elapsed time equals h(y) and the
output is the ordinary iterate F^h(y) y. There are at most a
waits, with strictly decreasing prefix sizes, and at most a full
steps here. Including steps 1 and 2, the entire jump uses at
most 3a+1 full sweeps. The terminal count includes visits on
the waits and on all full steps.

The [counter](../../../pulse_lift_dual.py) reuses the first-hit
memo and work counters of the increasing method. Measurements
start from an empty table. Durations in the work columns use
paired ticks.

| n | 2P | E | Jumps | Wait calls | Longest wait | Full | Prefix | Cached | Suffix |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 28 | 7520 | 478 | 16 | 23 | 209 | 464 | 1859 | 1437 | 496 |
| 34 | 8920 | 2356 | 3 | 9 | 2108 | 126 | 4124 | 210 | 347 |
| 42 | 185444 | 2364 | 173 | 698 | 12913 | 8319 | 69014 | 15389 | 30955 |
| 50 | 439822 | 2372 | 43 | 266 | 35452 | 2627 | 215282 | 2002 | 10627 |

    from pulse_lift_dual import Work, count, jumps
    work = Work()
    print(count(50, work=work))
    print(work)
    print([2*e.steps for e in jumps(50)])

At width 50 the decreasing method makes fewer wait calls than the
536 of the increasing method, but spends more prefix sweeps since
it reuses fewer cached steps. The number of jumps and the work of
the smaller queries still lack subexponential bounds.

The same test module checks every packed phase through twelve
particles against (8), arbitrary positive threshold profiles of
length three with entries through three against literal clamping,
and paired counts, erasure and equality of jump counts at even
physical widths through 36.
