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
