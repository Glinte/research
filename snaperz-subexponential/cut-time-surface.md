# Independent times for every site and particle threshold

Let p_j be the position of particle j in a width-n Catalan state x.
Number sites and particles from zero. Consider the triangle of bits

    M(i,j,t) = [p_j(A^t x)<=i],      0<=i<j<n.

Take an integer d(i,j) at each such cell with

    |d(i+1,j)-d(i,j)| <= 1,
     d(i,j+1)-d(i,j) in {-1,0},                               (1)

whenever the adjacent cell exists.

**Theorem.** The sampled bits M(i,j,d(i,j)) form the triangle
of a single Catalan state y. The map x to y is a permutation.
With d(0,n-1)=0 it fixes the packed root, and the [algorithm](cut_time_surface.py) takes O(n²) coordinate work in the forward
direction and O(n³) in reverse. For n>=2 the terminal bit of y
is exactly the terminal bit of A^d(n-2,n-1) x.

This includes arbitrary mixtures of [signed site profiles](cut-time.md), [particle profiles](facilitated-sweep.md) and
the two-dimensional diagonal used in [delayed corner reflection](docs/notes/pulses/pulse-lift.md). Here the decision to change time with site can be
different at every rank. There is a polynomial counting algorithm
for partial observations, including many sample sets having no
single time for one site or one rank. In particular adjacent times
for balanced contacts can have **any increment from -2 to +1**.

## 1. Why the bits give a legal path

Extend M as a constant one for i>=j within the square, and zero
when i<0 or j>=n at the exterior cells needed below. Each particle
moves at most one site per step by the [rank gate](facilitated-sweep.md).
Thus each sampled column is nondecreasing in i. A particle cannot
advance beyond the old next particle, so p_j(t+1)<=p_(j+1)(t).
This and ordinary rank order make each sampled row nonincreasing
in j. Consequently the sampled bits encode a Catalan state. The
number of ones in row i, including the fixed ones j<=i, is the
mass through site i. The claims for the root and terminal follow
because M(0,n-1)=1 characterizes the root and 1-M(n-2,n-1) is
the terminal coordinate.

Anchored times lie in [-(n-2),n-2], by a path first to (0,j)
and then to (i,j). Compute all ordinary rows in this time range
and their prefix sums, then read one bit per cell. For an
unanchored profile a common shift is paid literally by both the
forward and reverse implementations. Width one uses the identity.

## 2. A two-way corner equation

To go between a and b=a+1, the rank gate for particle j has
already updated particle j-1 and has yet to update j+1. Therefore

    M(i,j,a) XOR M(i,j,b)
       = M(i,j-1,b) AND NOT M(i-1,j-1,b)
         AND NOT M(i,j+1,a) AND M(i+1,j,r),                (2)

where **either r=a or r=b works**. Indeed the first three tests
say the updated previous particle is at i and the old next particle
is beyond i. Subject to them the rank gate exchanges positions i
and i+1, fixing positions above i+1. Thus the last test has the
same effect using either time. This is the ordinary special case
of the [delayed corner recurrence](docs/notes/pulses/pulse-lift.md) with a choice
of time on the last input.

To reconstruct the triangle at one common time, compute any
missing M(i,j,t) as follows.

* For t>d(i,j), call this a forward request and use b=t in (2).
* For t<d(i,j), call this a backward request and use a=t.
* Use the r among a,b nearest to the known sample time at
  (i+1,j). Constant exterior cells need no choice.

All requests stay within the least and greatest profile times.
A naive argument using the direction of time alone fails. For
example the guard (i-1,j-1) of a forward request at t can have
sample time t+1 and require a backward request. Whole chains
of direction changes are possible.

### Each change confines the next segment

Draw arrows from a request to its unknown arguments. The known
sample and constant boundary cells need no arrows. By (1) and the
choice of r the **only** arrow that can change direction is the
guard, at (i-1,j-1). For example in a forward request the previous
rank has sample time at most t and the next rank at most t-1,
and the right site has sample time at most t. If that last time
is t we read the known value. The backward check is the same
with inequalities reversed and the argument times a,b as in (2).

Suppose an arrow from (i,j,t) changes direction. Until and
including the source of the next such change, every request has
both site <i and rank <j.

* **Forward to backward.** Necessarily d(i,j)=t-1 and
  d(i-1,j-1)=t+1. The other two corners (i-1,j),(i,j-1)
  have time t. The backward segment starts at (i-1,j-1,t).
  In a backward segment a move to the right costs one time
  increase, and a move to a smaller rank costs a separate
  increase. A move to the left is always a guard and also costs
  one increase. Thus first reaching (i,l) with l<=j-1 would
  take time at least t+1+(j-1-l), while d(i,l)<=t+(j-1-l).
  First reaching (k,j) with k<=i-1 would take time at least
  t+(i-1-k), while d(k,j)<=t+(i-1-k). Neither can be a
  backward request.

* **Backward to forward.** Here d(i,j)=t+1 and
  d(i-1,j-1)=t, with d(i-1,j)=t and d(i,j-1)=t+1.
  The forward segment starts at (i-1,j-1,t+1). A move to
  the right or to a larger rank costs one time decrease. A move
  to the left always decreases rank by one. First reaching (i,l)
  with l<=j-1 would have time at most t, with d(i,l)>=t+1.
  To reach (k,j) with k<=i-1 at least 1+(i-1-k) increases of
  rank are needed. The time would be at most t-(i-1-k),
  with d(k,j)>=t-(i-1-k). Neither can be a forward request.

These first exits cover all possibilities since a move changes
each index by at most one, and only the guard changes both,
decreasing them.

It follows that a dependency cycle cannot change direction. At
constant direction, time is monotone. For arrows at the same time,
rank decreases in a forward segment and increases in a backward
segment. Thus there are no cycles. Memoized evaluation reads
O(n³) possible cells and times with constant work per request.
Every actual source history must agree with this reconstructed
one. Hence the sampling map is injective and, by finite cardinality,
bijective.

## 3. Count partial observations

Take any list of requirements M(i,j,t)=v on the proper triangle.
The following condition on the **times alone** is necessary and
sufficient to extend those times to (1). For every ordered pair
(i,j,t),(k,l,s) require

    s - t <= |k-i| + max(j-l,0).                             (3)

Necessity follows on a shortest path using site and rank steps
within the triangle. For sufficiency, at each (k,l) take the
minimum over the supplied points of

    t + |k-i| + max(j-l,0).

Each function and hence the minimum obey (1), and (3) recovers
every prescribed time. With no points, use zero. Four linear
passes over the square suffice for this minimum, first along rank
in both directions with costs zero and one, then along site in
both directions with cost one. Finally compare with the supplied
times. Failure of (3) rejects this sampling method, without
asserting infeasibility of the original queries.

When (3) holds, the theorem reduces the answer to an ordinary
static count. Let s_i be mass through site i. A required one
imposes s_i>=j+1, a required zero imposes s_i<=j. Collect these
bounds with i+1<=s_i<=n. Starting with f_(-1)(0)=1 and all
other entries zero, compute

    f_i(s) = [s satisfies the bounds at i] sum_(r<=s) f_(i-1)(r).

The answer is f_(n-1)(n). Running prefix sums use O(n²) additions
of O(n)-bit integers. Arbitrarily large shared shifts in binary
times only incur comparison and input arithmetic costs in this
count. For example, a balanced cut after cell i is M(i,i+1)=0.
For successive such cells (3) allows increments -2 through +1.
When all specified cuts are balanced the answer is the product
of Catalan numbers of the intervening widths.

There is also an adaptive interpretation. For a uniform Catalan
seed, query one threshold at a time, keeping (3) on the questions
seen so far. The distribution of the whole transcript is exactly
as if all queries used a single static uniform Catalan word.
Indeed each fixed answer transcript determines its own list of
queries, so its probability follows from this same static count.
Internal random choices of the questioner can be fixed first.

Neither the static count nor the time changes identify which of
the counted states are on the packed orbit. Each anchored surface
conjugates the physical counting instance to another presentation
with the same packed period and terminal parity.

Run `python -m unittest test_cut_time_surface` for every anchored
surface through n=5, inverse recovery with alternating guard
directions through width 64, the interpolation inequalities and
direct partial-observation counts.
