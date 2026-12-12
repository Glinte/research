# Reflecting critical travelling waves and counting the steep directions

Write F for inverse time on the full line, S for a **left** spatial
shift. Work with nonconstant critical rings, or more generally with
two-sided trajectories whose parking heights are bounded, normalized
and evolve by the [current identity](ring-parking.md). Suppose

    F^p x = S^(-r) x,        p >= 1.                            (1)

Thus r is the displacement to the right. For a full-line trajectory
require the same relation at every time.

**Theorem.** A rank reflection transforms every spacetime translation
(u,v) into (u,u-v). In particular a wave moving right by r cells in
p>r steps has a dual moving left by r in p-r steps. They have the same
temporal period, if finite. Their spatial periods may differ.

For r/p outside the open interval **(-1, 1/2)** there are at most
**64^|r|** distinct labelled periodic rows satisfying (1), counting
each at its primitive spatial width and including distinct rotations.
The [algorithm](orbit_lift_waves.py) enumerates them all in
exp(O(|r|)) bit operations, with no supplied width or height cap.
Strictly outside the closed interval, even the bounded full-line
waves are periodic. At the two endpoints there are at most countably
many full-line waves. In particular any stationary probability law
on waves in one such direction has zero temporal entropy.

The two endpoint counts for small shifts are as follows.

| a | Count for either direction | Widths at (p,r)=(a,-a) | Widths at (2a,a) |
| ---: | ---: | --- | --- |
| 1 | 3 | 3 | 3 |
| 2 | 13 | 3, 5 | 3, 10 |
| 3 | 39 | 3, 36 | 3, 18 |

These are restrictions on travelling solutions. In particular they
do not cover r=0, nor do we know small steep displacements for the
[ring embedding](critical-canonical-embedding.md) of ordinary periods.
The all-one fixed point, excluded throughout, can simply be counted
separately. The supplied time p need not be primitive.

## 1. A two-sided version of particle reflection

Use heights H_j(t) in [0,B] with minimum zero at every t, satisfying

    x_j = 1+H_j-H_(j-1),        H_j(t+1) = H_j(t)-f_j(t),
    f_j = x_j [x_(j+1)=0] - [x_j>0].

These are automatic for a nonconstant critical ring satisfying (1).
The all-one state cannot occur on a nonconstant returning orbit.
Label the particles by the integers. Their sites P_i(t) satisfy

    P_i = j   iff   j-1+H_(j-1) < i <= j+H_j.

Thus i-B <= P_i <= i. Write a=P_(i-1)(t), b=P_i(t),
c=P_(i+1)(t+1). The inverse rank gate toggles b between a and a+1
when b is in that pair and c>a. Otherwise it leaves b fixed.

Indeed in a pile at j the first particle moves left exactly when
the preceding cell is occupied. Every other particle moves right
exactly when the following cell is empty. This gives exactly the
stated fluxes, and also the rank gate. The first particle in the
next pile cannot move to the left of j. It lands at j precisely
when that pile started at j+1. Hence the final member of a multiple
pile tests the following cell, and all other nonfirst members copy
its decision. The rule determines a unique update even on the full
line among ordered updates satisfying P_i(t+1)>=P_(i-1)(t). Each
first member has a distinct old site from its predecessor, hence
its decision is forced, and each pile is finite.

Reflect by setting

    Q_i(t) = P_i(i-t).                                          (2)

The sites are still ordered by the preceding inequality, with the
same displacement bound. In the update for Q_i the old left neighbor
and the new right neighbor are exactly the two controls in the
P update run backwards. The toggle is an involution. Thus Q obeys
the same rank gate, including Q_i(t+1)>=Q_(i-1)(t).

The corresponding heights, max{i : Q_i(t)<=j}-j, lie in [0,B]
and obey the raw flux update. A translation means
P_(i+u)(t+v)=P_i(t)+u, equivalently H_(j+u)(t+v)=H_j(t).
Equation (2) takes this identity to (u,u-v). In particular (1)
gives the reflected translation (r,r-p). If r differs from p the
reflected height minimum is periodic in time. It is nondecreasing,
since the update either copies a neighbor, keeps the height or
increases it. Thus it is constant, and equals zero since some
P_i(s)=i also occurs in the reflected diagram. If r=p the reflected
rows instead have spatial period p. In that case the minimum cannot
increase either. A nonconstant periodic row has a descent into its
minimum, preserved by zero occupancy there. A constant row would
increase all heights forever, contradicting boundedness.

Consequently (2) is an involution on these normalized diagrams,
and the entire translation lattice is transformed as claimed.
In a travelling diagram the occupancy at time zero determines all
positive and negative times by (1). For r=p one uses instead that
a two-sided trajectory in a finite functional graph lies on a cycle.
In particular on spatially periodic solutions the bijection is on
labelled rows, with no multiplicity from a choice of origin.

For input width n, the reflected spatial period divides lcm(n,p).
Indeed (n,0) and (r,p) imply a temporal period dividing lcm(n,p),
and spacetime translation by the same multiple in both directions
becomes a spatial period. The implementation tabulates site minus
rank for the n residue classes at times 0 through p-1. Writing
i=kp+t, 0<=t<p, the offset Q_i(0)-i is the offset of rank i-kr
at time t. This constructs a complete spatial period without first
finding the primitive temporal period.

For example, the [critical code](critical-shift.md) with direction
(11,3) reflects to (8,-3), and the [native code](native-window.md)
with (14,4) reflects to (10,-4). Conversely, the constructions with
(8,-3) or (10,-4) need not lie in these specific code families.

## 2. Strict inequalities by finite spatial recurrences

Write a=|r|. For r<=-p keep the wave. For p/2<=r<p reflect, obtaining
a leftward displacement a in k=p-r steps. For r>p take the original
or reflected wave with the smaller positive time k=min(p,r-p).
It moves right by a, with a>=2k. Finally for r=p reflect to a ring
of width a. The latter case has fewer than 4^a states by weak
composition, and we simply enumerate its nonconstant cycles and
reflect them back.

Consider first a leftward wave with a>k. Its entry at i+a is the
center output of k steps on the initial interval [i-k,i+k].
Thus its spatial sequence follows a deterministic recurrence on
windows of length a+k. The mass of any a consecutive cells is

    a+H_(i+a)(0)-H_i(0) = a+H_i(k)-H_i(0) <= a+k.

Each window therefore has mass at most 4a.

In the rightward case a>=2k the recurrence goes the other way.
The entry at i-a is determined by [i-k,i+k]. Since each particle
moves at most one per step and P_(i+a)(k)=P_i(0)+a, we have

    P_(i+a)(0) - P_i(0) >= a-k.

In particular ranks i and i+3a have separation at least
3(a-k)>=a+k, so each window of length a+k has mass at most 3a.

Either way we have at most binom(6a,2a)<=64^a possible windows.
The two-sided walks in this partial functional graph are cycles.
Conversely a cycle gives a spatially periodic solution of the
occupancy relation by construction. Check mass equal to width and
exclude the constant row. The wave extends to all integer times
by (1). This proves the claimed finite count and enumeration in
the strict cases, since any labelled solution is fixed by its
window starting at zero.

## 3. Left speed one and the other endpoint

After reflection if needed, take p=a and r=-a. In the moving frame
let C_i(t)=x_(i-t)(t), Z_i(t)=H_(i-t)(t), both periodic in t
with period a. The column cost at i is

    sum_t (C_i(t)+f_(i-t-1)(t)) = a.                          (3)

Indeed the summand equals 1+Z_i(t)-Z_i(t+1). It is nonnegative
and at least C_i(t)-1. Thus each column has mass at most 2a,
giving at most binom(3a,a)<=8^a columns.

For three successive columns u,v,w the local update forces

    w(t+1) = A(t) + v(t)[w(t)>0],
    A(t) = 1-[u(t)>0]   if v(t)>0,   else max(0,u(t)-1).       (4)

If some A(t)>0 it fixes the next positivity bit, hence determines
all bits and all values in one circuit. If A vanishes identically
and v contains a zero, only w=0 works. Otherwise u,v are both
positive throughout, and the possibilities are w=0 and the
**positive continuation** w(t+1)=v(t). We show the latter can
only occur finitely often over the full line.

Use a graph on pairs (u,v) of columns satisfying (3) for v. For
this argument alone take the following quotient. Where v(t)>0
retain only the positivity bit of u(t), since neither (3) nor
(4) needs more. Also identify simultaneous time rotations of the
two columns. A positive continuation is now a self-loop. Give
each edge the weight sum_t v(t)-a. At a positive continuation
this is a, by (3).

Every cycle of this graph has nonnegative weight. To see this,
lift it by starting with any representative, retaining the actual
v as the next first column and using (4) at every edge. After one
circuit the reduced pair returns up to a time rotation. Repeat
with that rotation, at most a circuits, to close in temporal phase.
The forgotten entries of the first column are supplied by the
preceding vertex's full second column. This gives a spatially
periodic occupancy diagram satisfying (4) and (3), without an
assumption of critical total mass. A negative-weight cycle would
give mean density below one. Its unshifted ring evolution is
temporally periodic, so every edge has zero total flux over a
period by the [subcritical parking identity](ring-parking.md).
Averaging (3) over the spatial ring would then give density one,
a contradiction.

In a genuine bounded-height diagram the weight of any spatial
segment is at most aB by telescoping the heights. Remove all the
positive continuation loops and then remove cycles until only a
simple path remains. With at most N=64^a vertices this path has
weight at least -aN, and the other removed cycles have nonnegative
weight. Hence at most B+N positive continuations can occur on
**any** segment, and therefore on the whole line.

A spatially periodic wave thus uses only the deterministic choices
in (4). The enumerator uses full column pairs without the quotient,
keeps the cost constraint, and checks the same critical mass and
nonconstant conditions as before. Each labelled periodic row is
determined by two consecutive columns, proving the 64^a bound.
In the full-line case each deterministic tail is eventually periodic
away from the finitely many exceptional steps. There are only
countably many such diagrams. A stationary law on a countable
system is concentrated on finite cycles, hence has zero entropy.

All catalogues use exp(O(a)) vertices or fewer, polynomial work per
step of a finite recurrence, and at most exp(O(a)) additional work
per returned word, including reflection and primitive-period trimming.
In particular this bounds the bit complexity of writing the explicit
answer. Under the promise of such a steep relation with a=o(n) on
a width-n ring, one can also find the full temporal period and visit
counts in subexponential time, since each phase still satisfies that
same relation. This promise is separate from knowing the input height.

Run `python3 -m unittest test_orbit_lift_waves`. The tests check
reflection in both directions, the endpoint table, direct evolution
of every returned word for small parameters and agreement with
exhaustive critical rings through width six.
