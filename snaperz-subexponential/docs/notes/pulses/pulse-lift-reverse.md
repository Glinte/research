# Shortest controlled returns have the packed erasure clock

Let F be the [position sweep](../../../fuss-sweep.md) on n particles,
p its last position, R the all-zero position word, and

    H x = F_(p(x)) x,       L y = F_(p(y))^(-1) y.

Take uniform threshold one for the physical application. Allow any
choice of F or H at each step. The [forward minimum](pulse-lift-clock.md)
gave the distance to R. The backward minimum below gives the
distance from R.

**Theorem.** The shortest return to R whose final step is F has
length exactly the time to erase the packed ordinary root R_n.
More precisely let W_n=(0,1,...,n-1). For j=1,...,n-1 put

    g_j = min { t >= 0 : p(L^t W_n) <= n-1-j }.

The times d_1,...,d_n at which the ordinary eroder G deletes from
R_n satisfy, when n>=2,

    d_1 = n-1,          d_(j+1) = g_j + n-j.                (1)

These identities relate two different initial-value problems.
The target of the controlled path is W_n, the unique F-predecessor
of R. On the ordinary eroder the input is packed, and the final
state is empty. The proof uses the reflection of the threshold-two
sweep. It identifies *all* deletions in the ordinary problem with
unit steps in one backward trajectory at fixed width.

The shortest controlled return can be strictly shorter than the
physical blockless period. For example its length is 15 at n=7
and the ordinary period is 28. The [implementation](../../../pulse_lift_reverse.py)
uses literal inverse steps. Neither (1) nor the distance formulas
give a subexponential period counter.

## 1. Backward comparison and a suffix realizing equality

More generally use the [variable thresholds](pulse-lift-extension.md).
In this section assume any unit thresholds come first, followed by
thresholds at least two in arbitrary order. All uniform systems are
included.

**Backward minimum.** If y is reached in t steps of F,H from x, then
L^t y is coordinatewise at most x. Equality is possible at every t,
even on the ordinary sweep with a suitable suffix.

For an output with a strict final gap, the only possible previous
word is the usual F inverse. Indeed H can produce such a gap only
by leaving an inactive last position fixed, in which case it agrees
with F. This inverse is also L by the inverse run formula, since a
wall affects only the interior of a final run of equal positions.
When the final gap is zero, the same formula gives

    L(u,p(u)) = (L u,p(u)).                               (2)

In all cases p(L u) lies in {p(u),p(u)-1}. It cannot fall twice
in a row if the last threshold of u is one. A fall means that
the forward step raised the final rank by one. This requires a
tie in the input at threshold one, and (2) then forbids the next
fall under L.

For any last threshold k allowed here,

    L^t(u,p(u)) = (L^t u,p(L^(t-1) u)),       t >= 1.       (3)

To check the induction, take v=L^t u. The last coordinate at
step t is p(v) or p(v)+1. In the first case use (2), and
H(L v,p(v))=(v,p(v)) since the incoming gap is at most 1<=k.
In the second case the proposed predecessor (L v,p(v)) has
incoming gap strictly below k. For k=1 this follows from the
no-consecutive-falls property, or constancy of a one-rank v.
Thus F takes it to (v,p(v)+1), whose predecessor is unique.
This proves (3) and realizes its backward steps.

Now induct on the number of ranks, with one rank trivial. Until
the first tie in backward time, all predecessors are forced. From
a tie (u,p(u)), every competing prefix at backward time t is at
least L^t u by induction. Its last coordinate is at least the
preceding rank's value one tick later in forward time. This is
because the preceding rank can advance by at most one, and cannot
advance out of a tie to its right. Applying induction at backward
time t-1 gives the last bound p(L^(t-1) u). Together these are
exactly (3).

For a literal realization define a_j=p(L^(t-j) y) for 0<=j<=t.
Start an ordinary larger sweep from

    (L^t y, a_1,...,a_t),

continuing with the final threshold, or one if y has length one.
Its prefix successively visits L^(t-1) y,...,y. Indeed on the
first step the prefix sees wall a_1, so it updates as required.
The next t-1 appended ranks update to a_2,...,a_t. At each of
them a repeated value forces a copy and a rise by one is possible
because the incoming gap is strictly less than its threshold.
For threshold one this again uses no consecutive falls under L.
The final appended rank can be ignored from then on. This proves
the realization by induction.

Consequently g(y)=min {t:L^t y=R} is exactly directed distance
from R. By [the common basin theorem](pulse-lift-basins.md)
this is finite on exactly the class also having finite directed
distance to R. There is no monotonicity assumption on L in its
input.

The threshold restriction matters. At thresholds (1,2,1) take
x=(0,0,3,4), y=H x. Then L^7 x=(0,0,1,3) is a possible start
of eight steps ending at y, while L^8 y=(0,1,1,1) exceeds it at
the second rank.

## 2. A moving right wall in the threshold-two reflection

Here use m ranks of threshold two, starting at their ramp
W=(0,2,...,2m-2). Write x(s)=L^s W for s>=0 and x(s)=F^(-s) W
for s<=0. Let

    Z = (0,1,...,m-1,2m),        z(r)=H^r Z.

The following identity is the link between the two shortest paths.
For t>=-1, ranks 0<=j<m and 0<=i<=2j,

    [z_j(t+1)<=i] = [x_j(t+j-i)<=i].                     (4)

To prove it, extend x(s) by a sufficiently long suffix. Time s
runs backwards. For s>=0 take the first m ranks to be x(s)
followed by

    p(x(s-1)),...,p(x(0)), 2m-1,2m,2m+1,...

where the list through p(x(0)) is empty at s=0. Only a finite
initial piece is needed for any fixed horizon. As in Section 1,
one ordinary F step gives the preceding row, losing at most its
last appended rank. For full precision, start at a backward
horizon beyond every required sample and append enough ranks that
one extra remains after all these steps. The first m ranks and
their right neighbor are then prescribed through s=0.

For negative s continue the ordinary larger sweep. Its first
step from W sends those m ranks to R and raises their right
neighbor from 2m-1 to 2m. Through s=-m the neighbor stays there,
since the prefix end is at most -s-1 and advances at most one
per tick. For m=1 only the first step is needed. Thus all the
negative samples required for ranks through m agree with ordinary
continuation of x.

The [corner reflection](pulse-lift.md#2-a-reflection-through-the-sum-of-rank-and-site)
at k=s_offset=2, with its site diagonal on both sides, sends the
larger ordinary history X to another ordinary history Y by

    [Y_j(t)<=i] = [X_j(t+j-i)<=i],

where X uses backward time. Indeed the corner history at time u
is the threshold test of the ordinary forward history at u+i.
Substituting this on both sides of the reflection and translating
the time origin gives the displayed formula.

Initially Y_j(-1)=j for j<m. At i=j the test uses the packed
row x(-1). At i<j it fails by x_j(s)>=2j-s for s>=0, the
unit-advance bound read backwards. The new neighbor behaves as
follows.

* For -1<=t<=m-2 it equals 2m. For i<2m let s=t+m-i.
  If s<0 this is the negative continuation just proved. Otherwise
  X_m(s)>=2m-1-s>i by the suffix prescription.
* For t>=m-1 it is tied to rank m-1. For i<=2m-2 one has
  s=t+m-i>=1 and X_m(s)=X_(m-1)(s-1), so both reflected tests
  agree, including at the upper bound of rank m-1.

These are precisely the boundary conditions for z. From Z the
first m ranks see a stationary neighbor 2m until the prefix end
first reaches 2m-2 at t=m-2, as follows also from the reflected
tests above. Explicitly at t=m-2 every test i<2m-2 on rank m-1
fails by x_(m-1)(s)>=2m-2-s, and at earlier times the test at
i=t+m succeeds using x(-1). Thus the clamped neighbor copies at
the next step and stays tied thereafter. This proves (4), also
for m=1 where the first boundary interval has just t=-1.

For 0<=i<=2m-2 put

    b_i = min {s>=0 : p(x(s))<=i},
    tau_i = min {r>=0 : p(z(r))<=i}.

The neighbor of z stays at 2m until r=m and then copies the prefix
end. The backward bound b_i>=2m-2-i places the first reflected
hit with nonnegative s at r>=m. By (4),

    tau_i = b_i - m + 2 + i.                              (5)

## 3. Unfolding every level

Use subscripts 1 and 2 on L for the two uniform thresholds.
Let D duplicate every rank and E_a split it with wall a as in
[the wall identities](../../../wall-returns.md). Inverting those identities
gives

    L_1 W_(2m) = D W,
    L_1 D v = E_(p(v)) L_2 v,
    L_1^2 D v = D L_2 v.

Here W_(2m)=E_(2m-1) W. In the second line the end of the split
word is p(v) because L_2 lowers the end by zero or one, so the
same wall is used in the third line. Thus at n=2m and i=n-1-j,

    g_j = 2 b_i + 1.

The [paired erasure formula](pulse-lift-clock.md#4-folding-the-even-sectors)
gives d_(j+1)=j-1+2 tau_i on this root. Substitution of (5)
proves (1) for even n.

For odd n>=3, L_1 W_(n+1) has a final tie, and its prefix of
length n equals L_1 W_n. Indeed the inverse rule truncates at
the last singleton rank without modifying earlier ranks. Hence
(3) implies p(L_1^t W_n)=p(L_1^(t+1) W_(n+1)) for t>=1.
The odd g_j equals the even g_(j+1) minus one. For the ordinary
eroder the first n-1 sweeps from R_n give the all-one word
with its last cell removed. The next step agrees with the result
of erasing R_(n+1) for n+1 steps, since
G(O_n)=G(O_(n-1)) for odd n by [pairing](../../../paired-erasure-clocks.md).
Thus each odd d_(j+1) equals the even d_(j+2) minus one.
This proves the remaining instances of (1). Finally d_n=g_(n-1)+1
is the shortest time to W_n followed by F. At width one that
return and the ordinary erasure both take one tick.

Run `python -m unittest pulse_lift_reverse_tests`. The tests
use exhaustive predecessor sets, independent breadth-first
distances, literal suffixes, the mixed-threshold failure,
the threshold-two reflected trajectories and direct erasure
comparisons through width 37.
