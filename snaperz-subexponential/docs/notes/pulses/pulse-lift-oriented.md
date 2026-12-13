# Oriented rank cycles and two level queries

Every [delayed corner permutation](pulse-lift.md) G(k,s) admits
an O(m) rank sweep after O(k) preprocessing. One may use **any**
periodic binary sequence of period k with s-1 ones per period.
The last particle can then be added by two level queries on smaller
orbits. They run in opposite directions and use complementary
subsets of the sites. The clock and terminal count come from those
same crossings.

In particular this supplies two-sided first returns for the paired
k=s=2 problem as well as a one-sided specialization for k=1.
Literal level waits and the number of returns remain obstacles to
subexponential canonical counting. There is also a [closed solution
for three particles](pulse-lift-three.md) at arbitrary k,s.

## 1. Cyclic orders on intervals

Use sites starting at zero. Let E(i) be a k-periodic bit pattern
with h=s-1 ones per period. Call its one-sites increasing and its
zero-sites decreasing. Define

    C(a) = number of increasing sites among 1,...,a.

For any a<=b the cycle on [a,b] has this order, skipping empty parts.

1. The lower endpoint a.
2. The increasing sites strictly inside, in increasing order.
3. The upper endpoint b, when different from a.
4. The decreasing sites strictly inside, in decreasing order.

Fix any positions outside that interval. Complementing the bits
inverts the cycle. Notice C(a+k)=C(a)+h.

Take a k-Dyck position word x with x_0=0 and x_j<=kj. To compute
F(x), set y_0=0 then process ranks j=1,...,m-1. Set

    a = y_(j-1),     b = min(a+k, x_(j+1)),

using a wall k(m-1) as the last right neighbor. Set y_j to the
successor of x_j on this interval, leaving it fixed above b.
For F_w use a wall w on the domain x_(m-1)<=w. In either case
the domain is preserved and the inverse ranks run in decreasing
order with the complementary motif. Indeed the fixed neighboring
ranks determine the interval and the cycle stays between those
neighbors. Also a+k<=kj. Precomputing the distances to the next
increasing or previous decreasing site gives constant arithmetic
work per rank, even for the constant patterns with one type absent.

**Conjugacy.** Write M for the corner bits of G(k,s). Sample

    N(i,j,t) = M(i,j,t-C(i)).

This is again a monotone path. Whenever the lag increases by one,
use the right-neighbor test of the corner equation. The rank order
is unchanged. The guard now uses output time at the preceding rank
since C(i)-C(i-k)=h, extending C periodically by differences.
Thus a rank uses the new left neighbor and old right neighbor.

Within a rank, a corner toggle at i exchanges positions i and
i+1 exactly when both are in [a,b]. The left neighbor and the guard
give a<=i<a+k and the old next rank gives i<x_(j+1). The two
remaining free-corner tests select a current position i or i+1.
At adjacent toggles i-1,i the former acts first if E(i)=0 and
last if E(i)=1. This follows by substituting the lag into the
left and right site tests. All more distant transpositions commute.
Starting at a, or at an interior increasing site, the particle moves
right to the next increasing site or b. From b or a decreasing
site it moves left to the previous decreasing site or a. This is
exactly the cyclic order above.

The map of time-zero rows is injective since all N rows recover
all M rows by reversing the lag. The finite domains have the
same cardinality. The packed root is fixed because C(0)=0.
The terminal bit is merely shifted by C(k(m-1)-1) when m>=2.

## 2. Two staggered sections

In an extension by one particle use x for the m-particle parent,
p(x) for its final position, B=k(m-1), and y for the new particle.
One tick consists of a parent update by F_y followed by a child
update on [p,p+k] with p the newly updated final parent position.

For a **bottom** section take y=p. Observe this before the parent
update at increasing sites y and just after the parent update at
decreasing sites y. For a **top** section take y=p+k. Observe
this just after the parent update at increasing sites y and before
the parent update at decreasing sites y. Both sections can be
indexed by the parent state alone. Every index is valid since
parent and child updates are separately invertible.

Counting one unit at each parent update and zero at child updates
gives the exact full clock on a section lap. Each bottom visit has
a unique tick since y is constant across the parent update and its
bit selects just one side of that update. The packed row lies in
the section in the selected phase. At y=0 the zero-wall parent
update fixes the packed parent.

Reverse the direction of time. The order of substeps reverses and
all cycles use complementary bits. With the new bit convention the
same staggered sections are obtained. Hence the full bottom return
is the upward leg to the top, then the **inverse of the reverse
upward leg**. Both upward legs have the same formula, using F and
C in the chosen direction. In reverse take F^(-1), F_w^(-1),
1-E, a-C(a) and k-h in place of F, F_w, E, C and h.

## 3. A formula for each upward leg

Start with x at the bottom, a=p(x), f=E(a). Put

    v = F_a^f x,
    z = F^(h-C(a)) v.

On the parent trajectory from z find the crossing and the end
of its wait,

    d = min {j>=0 : C(p(F^j z)) <= j},
    u = min {j>=d : C(p(F^j z)) = d}.

Then the top parent, number of parent updates and allocated terminal
visits are

    w = F^u z,     ticks = f+h-C(a)+u,
    visits = [p(w)=B] E(B) (1+u-d).                             (1)

Here allocation assigns a terminal plateau to the direction in
which the terminal is an increasing site. Only the sum of the legs
is used for a lap count.

**Proof.** The final parent level C(p) rises by at most one during
a parent step, in either of the two indicated orientations. This
is the successor rule in the appropriate direction. Thus the
[level crossing](pulse-lift-extension.md#2-a-single-level-query)
exists and acts as the product of first returns to C(p)>=i
over positive levels i in increasing order.

At departure make the first parent update exactly when f=1.
Immediately before the first child update the parent is v. Then
each child ascent below the top moves to the next increasing site,
or straight into a decreasing top site if no increasing site is
available through that endpoint. Before a further parent update
the ascending child is at an increasing site y strictly above p.
The parent update there equals its unrestricted step. Indeed
an increasing site strictly above the current final parent blocks
a larger advance even without a wall. Shortening a candidate
interval at y has no effect on that successor. In the reverse
rank order the last particle is processed first, so once its
update agrees the remaining ranks agree too.

At the i-th such comparison, starting i=0 at v, the child on
the climb has level C(a)+i. The top has level h+C(p(F^i v)).
Continue increasing while the former is smaller. On equality
the top is reached at once, either before a child update at an
increasing top or after that update at a decreasing top. If the
child level exceeds the top level, the child is strictly above
the upper endpoint and stays there until equality. The parent
still evolves freely. During this leg there is no intervening
bottom section. After the initial move the child is strictly above
the parent and increasing up to a possible top landing. A parent
catching it at such an increasing site uses the other phase.

The crossing index in these comparisons is j=i+C(a)-h. Negative
indices cannot cross. To check a positive starting index, note

    C(p(F^(-1) v)) >= C(a).                                    (2)

When f=0, an advance to the decreasing site a could not have
passed any increasing site. When f=1, undo the final rank update
with the unrestricted wall. Under the finite wall the previous
position a was either frozen or at the upper endpoint. Extending
the upper endpoint in the inverse interval cannot reduce an output
that reached the old upper endpoint. In the reverse rank order the
same argument applies since the final rank is last to be undone,
and its earlier neighbors agree up to that update. This proves
(2). The bound on upward steps now rules out earlier crossings
and proves the tick formula.

If the terminal site B+k is increasing, the climb first reaches
it only at a crossing with d=C(B) and p(w)=B. In this direction
B is increasing too, so no smaller parent position has that level.
The terminal stays occupied for the landing and u-d waiting steps.
In the opposite direction the identical plateau is counted from
its other end. This proves the allocation in (1).

## 4. Inverting the leg

The inverse in the code needs no cycle list. At a top parent w
put d=C(p(w)). Walk backwards through the immediately preceding
run of levels below d, of length b. In the forward leg this was
exactly the wait u-d. The phase before the first crossing had
level at least d by the definition of the first crossing. The
crossing table proves that this recovers the input z by going
back a total of d+b steps from w.

Set y=F^(-h)z=F^(-C(a))v. To recover v, take the first index
e>=0 with C(p(F^e y))<=e. It equals C(a), by (2) and p(v)<=a.
If C(p(v))=e and p(v) is decreasing then f=0 and x=v.
Otherwise f=1 and a is the e-th increasing site, with a=0
for e=0. Indeed for an increasing a>0, all smaller positions
have strictly smaller level. Recover x by F_a^(-1)v.
This proves the inverse formula for either orientation.

The unrestricted powers before the level waits have exponents
bounded by O(km). The two waits can be long. If a parent cycle
has already been constructed, the linear level table can be used
in both directions with its own level list. The code instead uses
a literal low-storage walk. It gives no general fast evaluator of
the remaining return iterations.

Run `python -m unittest pulse_lift_oriented_tests`. The checks
include corner conjugacy on arbitrary three-particle inputs,
both legs and their inverses, and a literal comparison on every
bottom section with up to four parent particles and every motif
of lengths one through four.
