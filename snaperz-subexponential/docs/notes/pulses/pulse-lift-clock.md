# Erasure times are shortest prefix motions

Use the [clamped sweep](pulse-lift-basins.md) H(x)=F_(p(x)) x
on particle positions. At every horizon t, repeated clamping gives
the coordinatewise minimum among **all** ordinary motions of this
prefix under arbitrary appended particles. For the physical eroder
there is an explicit initial prefix Y of n+1 particles, with

    d_j = j-1 + min {t : p(H^t Y) <= n-j},                     (1)

where d_j is its j-th deletion time. Thus the delay over j-1 is
the earliest achievable arrival over all suffixes, simultaneously
for all those levels. The final position when clamping stabilizes
gives the exact undeleted core. For the packed ordinary root,

    Y = (0,1,1,2,2,3,3,...,ceil((n-1)/2),n),

where the first n positions have values ceil(j/2) for 0<=j<n.
At even width n=2m a smaller initial prefix

    Z = (0,1,2,...,m-1,2m)

suffices with threshold two. The [code](../../../pulse_lift_clock.py)
computes the full deletion list for any Catalan state. It uses
no precomputed period, though it still pays for the waiting steps.

## 1. The minimum over controlled motions

Allow arbitrary positive thresholds at each rank as in the
[particle extension](pulse-lift-extension.md). Fix a prefix x.
An ordinary sweep on a larger word changes this prefix by F or H
according as the next particle is strictly above or tied with its
last position. Either case preserves admissibility of the prefix.

**Theorem.** For any length-t word of choices F,H applied to
x, its output is at least H^t x in every coordinate.

Prove this by induction on the number of ranks. One rank is
constant. For a longer input write (u,y) with last threshold k.
Until the first step starting at y-p(u)<=k the two rules agree,
keeping y fixed. At that step the prefix u still updates identically
for both choices, by H if y=p(u) and F otherwise. The clamped
choice makes y copy that updated prefix end. Either choice gives
an ordered list.

From this point on the clamped trajectory keeps the tie and its
shorter prefix repeatedly clamps. Every competing shorter prefix
follows some sequence of F,H steps from the same starting point,
so it dominates the clamped shorter one by induction. Its last
particle is at least the end of that prefix, proving the comparison
for every coordinate. If the first step in question never occurs,
the two rules agree for the entire horizon.

Appending t copies of p(x) realizes exactly the first t clamped
steps, by the [packing witness](pulse-lift-basins.md#2-arbitrary-suffixes-and-a-packing-witness).
Hence the minimum is attained for ordinary larger systems as well.
This is a comparison between schedules from one input. It requires
no order-preservation of F or H as a function of its input.

The last position under clamping never increases. Its first
arrival at any level or below is the shortest possible, including
the possibility of infinity. The first clamped packing time h(x)
on the packable class therefore satisfies

    h(Fx) >= h(x)-1.

In particular it lower bounds the remaining time to the packed
root on an ordinary packed cycle. Computing h may still involve
long ordinary trajectories at smaller ranks.

## 2. Turning ordinary erasure into a rank deletion

For a width-n Catalan state X write S_i for mass through site i,
using zero-based indices. Define J_n by the positions w with

    number of w_j <= i = S_i(A^(n-1-i) X),      0<=i<n.

This is the [site diagonal](pulse-lift.md#3-recovering-the-position-and-pulse-sweeps)
for k=1 shifted by n-1 ticks. Hence it is a bijection satisfying
J_n A = F J_n with threshold one. Its inverse uses the same
counts at times i+1-n under F. The empty state gives the empty
list. At the packed ordinary root R_n the state after n-1-i
sweeps has head i+1 followed by n-1-i ones and trailing zeros.
Consequently S_i is min(n,2i+1), giving the announced ceil(j/2)
positions.

Take G to sweep X and erase a final one if present. In the new
coordinates it acts by the following rule K.

* If p(w)=n-1, delete the final rank, with no particle sweep.
* Otherwise take one F step at the same width.

Indeed for n>=2 the terminal of A X is one exactly when
S_(n-2)(A X)=n-1. In that case A X=V||1. In a calculation started
from V||1, the suffix cannot affect the first i+1 cells in
n-2-i sweeps since a left-to-right sweep reads at most one
additional old cell to the right. Thus

    S_i(A^(n-1-i) X) = S_i(A^(n-2-i) V),       0<=i<=n-2.

These are precisely the diagonal counts of J_(n-1) V, proving
the deletion rule. At n=1 the single particle always deletes.

## 3. Grouping consecutive deletions by clamping

For arbitrary positive thresholds k_1,...,k_n put
B_0=0, B_i=sum_(j=1)^i k_j. Allow K to delete an end rank at its
own maximum B_(r-1) when the current length is r. Start from any
admissible n-particle word w and append the maximum B_n, forming

    Y = (w,B_n).

Every last position along the clamped trajectory from Y belongs
to the list B_0,...,B_n. More precisely, for each unit t>=1 of
the clamped clock, delete every consecutive available maximum
under K and then take one F step if the word remains nonempty.
The remaining rank count r is characterized by

    p(H^t Y) = B_r.

Here is the induction. Just before this procedure, the clamped
row is the current K word of length l followed by n+1-l copies
of B_l. Let the maximal suffix of consecutive ranks at their
bounds have length l-r. The earlier r ranks follow F. Their
right neighbor is B_r, strictly beyond every earlier admissible
position. If r>0 their old last rank was strictly below its own
bound B_(r-1), so the particle at B_r has incoming gap strictly
greater than k_r and stays fixed. At r=0 it is the fixed first
particle. The subsequent maximal ranks have incoming gap exactly
their threshold, hence copy. Final duplicates copy too, using the
clamped wall for the last one. This produces precisely the next
row. No subsequent step can change an all-zero row.

If the j-th deletion occurs at clamped tick t, the number of
ordinary nondeletion steps before it was t-1. The total deletion
time is therefore t+j-1. Taking every threshold equal to one
and w=J_n X proves (1). In particular X is erodible exactly when
Y belongs to the packable basin. When erodible, its time to empty
is n-1+h(Y). In the other case the final clamped position equals
the ordinary core length, and the barrier label identifies its
stationary prefix cycle.

## 4. Folding the even sectors

Set n=2m. Let D duplicate each position. Let E_b replace position
x_j by the pair x_j, x_j+[x_(j+1)>x_j], using b as the final
right neighbor. By the [wall duplication identities](../../../wall-returns.md),
with b=p(v),

    H_1 D v = E_b v,           H_1^2 D v = D H_2 v.

The subscripts on H here denote thresholds. The two clamped
steps use the same wall because E_b v still ends at b.

Suppose J_n X=D x or J_n X=E_n x. The former holds on the aligned
even sector and the latter on the staggered sector. In fact in
the aligned sector the ordinary head is odd. At time n-1-i,
site i thus ends a complete pair when the sweep is aligned and
ends a staggered pair or is the unpaired even head otherwise.
The defining sector parities give even cumulative mass through i.
This gives a duplicated J_n word. A sweep from the staggered
sector is aligned. Since F exchanges the duplicated and split
images by the wall identities and is invertible, this gives the
other claimed shape.

Set sigma=1 for the duplicated case and zero for the split case.
This equals the head parity in the sectors. For Z=(x,n) the
word Y with one further copy of its last particle is D Z or
E_n Z respectively. A trailing copy stays tied under H and its
omission leaves exactly the shorter clamped trajectory. Thus

    p(H_1^t Y) = p(H_2^floor((t+1-sigma)/2) Z).

By Section 3 the right side is always even. Write tau_j for the
first H_2 time reaching n-j or below. The deletion times are

    d_j = j+2(tau_j-1)+sigma.

This yields d_(2i)=d_(2i-1)+1 whenever that pair is erased.
For the packed ordinary root the split form has x=(0,1,...,m-1).
The threshold-two computation uses the clamped waits alone,
accounting for all deleted pairs arithmetically.

Run `python -m unittest pulse_lift_clock_tests`. The checks cover
the coordinatewise minima over all schedules, arbitrary thresholds,
every Catalan state through width eight including ones with a
nonempty core, and the two root formulas through width 31.
