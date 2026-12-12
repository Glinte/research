# Erasing one unit per sweep detects exact head retention

An arithmetic step with a saturated input and a matching clock has
a partial return map on its tail. In suitable coordinates this map
is an involution. One algorithm constructs it by appending cells
under inverse sweeps. The opposite algorithm erases a single terminal
unit after each forward sweep. The two algorithms agree, including on
rejection.

Head retention requires either a single tail cell or a number of
tail cells congruent to three modulo four. Up through tail width ten an explicit formula runs in
polynomial time even on binary masses and clocks. One subfamily at
arbitrary width is exactly the previously classified unimodal kernel
test. This describes a branch of the arithmetic maps. It does not put
general canonical states on that branch.

## Coordinates

Use the ordinary sweep A, its inverse I, the left injection
J(x)=A(x+e_0), and the [retiming involution](family-reversal.md) D.
Words are nonnegative and finite, without a parking or mass constraint.
Define the tail triangle K and the drain code C by

    K(())=(),       K(a || v) = a || I K(v),
    C(z) = K^(-1) D(z).

The inverse triangle reads the head and applies A to the remaining
word, recursively. Both triangles take quadratic gate work.
[Binary-mass retiming](binary-mass-retiming.md) therefore computes
C on width k and mass e in O(k^3 log(k+e+2)) bit work.

A [drain](tail-clock.md) acts on a nonempty right residual z.
At a positive head its hold action replaces z by I(z)-e_0.
At a zero head its advance action replaces z by I(z[1:]).
The code C(z) lists the numbers of holds before each successive
advance. To see this, write d=D(z). The creation identity gives

    z = D(d) = J^(d_0)(0 || D(d[1:])).

Each hold undoes one J. The first advance leaves
I D(d[1:])=D A(d[1:]). Reading d_0 and continuing on A(d[1:])
gives precisely the inverse triangle.

Fix a nonempty schedule v of length k and mass e. Put

    M >= 0,    a=k+M,    q=k+e,
    X(v) = (1+v) || M,             Y(v) = a || D K(v),

where 1+v adds one to every entry. Then

    E(a || K(v)) = X(v) = D Y(v).                           (1)

Indeed E applies J^a to 0 || K(v). The first injection produces
(1+v_0) || 0 || K(v[1:]). Further injections pass unchanged
through the positive prefix. After k injections only the last
coordinate can grow, giving X(v). The creation identity proves
the second equality.

## Walking a distinguished coordinate

Start a left word x empty and a gain counter g at zero. For
j=0,...,k-1, do v_j holds followed by one advance.

* A hold with a positive last entry of x replaces x by I(x+e_last).
* A hold with an empty x or a zero last entry increases g by one
  and replaces x by I(x).
* An advance replaces x by B(x)=I(x || 1).

Write y for the final x. The full answer to the ordinary power is

    A^q X(v) = D(y || (M+g)).                               (2)

To prove this, follow the initial head of Y(v) through q inverse
sweeps. At location j it has value a-j+g, positive before each
scheduled action even when M=0. The residual to its right starts
at D K(v) and hence has code v. At a hold, the inverse gate draws
one unit from the residual. The next gate passes the unit to the
left exactly when x ends positively. At an advance the zero head
of the residual receives all but one unit of the distinguished
value. The left word now takes B, and the distinguished location
moves right by one. This proves I^q Y(v)=y || (M+g). Retiming gives
(2). This walk uses the same local gates as the long-tail calculation
in [tail-clock.md](tail-clock.md), here with an arbitrary schedule
and no lower bound on the final value.

The output head in (2) is exact even when retention fails. It is
the index of the first zero in y if any, and otherwise a+g. Indeed
D(0 || z) starts with zero, D(b || z) for b>0 and nonempty z starts
with 1+D(z)_0 by creation, and D on one coordinate is the identity.

## A partial involution

Define T(v)=y-1 if g=0 and y is positive throughout. In every other
case T is undefined. Equations (1) and (2) prove

    head(A^q X(v))=a    iff    T(v) is defined,
    A^q X(v) = Y(T(v))          on this domain.              (3)

On success T preserves mass by (3), so q is unchanged. The map
D A^q is an involution, and it sends X(v) to X(T(v)). Applying
it back proves that T(T(v)) exists and equals v.

For the [weighted family](arithmetic-induction-closure.md)
F_(d,q)=P_d A^q E, the output on success is

    a || A^d D K(T(v)).

In triangle coordinates the new tail is obtained by composing T
with the total involution K^(-1) A^d D K. The evaluation of A^d
still has its ordinary cost.

There is an independent forward algorithm for T(v). Start from
1+v and an all-zero length-k output. Until the word is empty,
take one A and inspect its last entry.

* If zero, reject.
* If one, drop this final cell.
* If larger, reject at width k. Otherwise decrement the final
  entry and increase the output at index equal to the current width.

This reverses a successful walk. After undoing the I, a final one
came from an advance and a larger entry came from a hold. There
are no holds at width k. Conversely a complete erasure recovers
a schedule w with T(w)=v. The involution proves that the algorithm
returns T(v). Each step removes exactly one unit, so there are at
most q steps. Both literal algorithms cost O(kq) local operations.

## Width restriction and a last-coordinate clock

During a successful walk, a hold preserves positivity at the end.
An advance toggles it, counting the empty word as ending in zero.
Consequently all even-index entries of v vanish and k is odd.
If k=4r+1>1, the first forward erasure produces r consecutive
blocks (b,0,c,0), with b,c>=2, after dropping its terminal one.
The next sweep sends each block to (b-1,c+1,0,0). Their intervening
gates see zero on the left. The terminal zero rejects this width.

At odd k=2s+1 write h_i=v_(2i-1), 1<=i<=s. Let U_i be the walk
after 2i+1 advances with its last one removed. With L(x)=I(x+e_last),

    U_0=(),    U_i=I(L^(h_i+1)(U_(i-1) || 1) || 0).          (4)

Indeed the first of each pair of advances gives one more L and
appends zero. The second applies I and appends one. In particular
U_1=(1,h_1+1).

For s>=2 put u=U_(s-1), h=h_s and let t be the first time at
which the last entry of I^t u is positive, allowing t=0 or infinity.
Then the walk succeeds exactly when

    t = h+2   and   I^t u is positive throughout.              (5)

In this case U_s=I^t u || 1 || (h+1), so the last odd-index hold
count h is fixed by T. For the proof, during L iterations on
u || 1, the prefix evolves by plain I until its first positive
terminal. From then on the terminal of the prefix stays positive
by the [clock latch](forced-clock-latch.md). If t<=h+1 the final I
in (4) creates a zero just before the last cell. Otherwise the
prefix after h+1 iterations ends in zero and the appended value is
h+2. The final I gives I^(h+2) u || 1 || (h+1), proving (5).

This computes every case of k<11 without a long power. Widths one
and three give the identity when the even counts vanish. For width
seven write (a,b,c) for the three odd counts, locally reusing a.
Equation (4) gives U_2=(b+3,a+1,0,0). Direct inverse gates give

| a | t | I^t U_2 | required c | output odd counts |
|---|---|---|---|---|
| 0,1 | a+4 | (1,a+1,1,b+1) | a+2 | (a,b,c) |
| >=2 | 2 | (1,b+3,1,a-1) | 0 | (b+2,a-2,0) |

Any other c fails. This needs only additions and comparisons on
the supplied binary entries.

## The single late hold and canonical kernels

Suppose n>=4 is divisible by four, k=n+3, and v vanishes except
possibly at index n+1, with value h. Now u in (5) is I B^n(()).
Indeed B^n(()) ends in zero at even n and the next B appends a
one after acting by I. The mass of u is n, so the positive endpoint
in (5) must be O_n=1^n. Equivalently

    A^(h+3) O_n = B^n(()),
    A^j O_n ends in zero for 1<=j<=h+3.                       (6)

The next sweep gives B^(n-1)(()) || 1. Contact with a suffix
of positive head c starts a strict fall, as A B(x)=x || 1 draws
the pile left one site on each step. Conversely, undoing a strict
fall of n-1 steps uniquely gives B^(n-1)(()) as the prefix
preceding that pile, and undoing the first contact gives B^n(()).
Thus (6) is the [unimodal kernel](unimodal-return-kernels.md)
criterion with first terminal time h+4. Its existing classification
gives exactly (n,h)=(4,2),(8,12),(16,432). Each schedule is fixed
by T. Allowing many holds is essential to obtain further examples.

## Scope and replay

On a Catalan input to F the saturation a>=k forces e<=1. Also the
clock here is tied to k+e. These restrictions prevent iterating (3)
as a general canonical period algorithm. Formula (5) still involves
an ordinary first-hit problem at general width.

Run `python -m unittest test_frontier_retention`. The tests compare
the two algorithms, direct arithmetic steps, failed-branch outputs,
the short binary formula, drain codes, and the three single-hold
kernels. The [implementation](frontier_retention.py) keeps the
literal and short algorithms separate.
