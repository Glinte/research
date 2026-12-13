# A rotation inside every value carry

The [opening-site scan](carry-return-values.md) B has a simple
correction across the first digit that fails to reset. It is a
binary rotation, alongside independent ordinary sweeps in the
intervals between the rotated labels. Keeping the rotation at all
widths gives a different tractable family of modified scans.

## 1. Splitting the actual correction

Use the one-based digits of the opening-site scan. After the colex
increment, let b be the first index with l_b < b and put s = l_b.
If there is no such b the scan is complete. List

    c_1 < ... < c_k                 all c > b with l_c <= s,
    t_j = l_(c_j),                 s >= t_1 >= ... >= t_k >= 1.

The inequalities follow from the opening rule

    l_c <= a < c  implies  l_a >= l_c.

Between consecutive indices in b,c_1,...,c_k,n+1 lie k+1 possibly
empty gaps. Each gap is a free smaller opening word, translated
by its left endpoint. Indeed every digit in it must exceed that
endpoint by the opening rule. Conversely these words impose no
further constraints on each other or on the t_j.

The remaining gates R_(b+1),...,R_n act as full B on each gap,
independently, and change the t_j by

    t'_0 = s,   t_(k+1) = 1,
    t'_j = t_j−1       if t_j > t_(j+1),
           t'_(j−1)    otherwise.                               (1)

To see this, a gap digit can never cross its left endpoint, whose
digit is strictly smaller than its index. The earlier and later
digits outside the gap then have no effect on its gates. Each
t_j can vary from t_(j+1) to t'_(j−1) at its update. Every
intermediate choice works since the digits below s have reset.
It cannot cross s because l_b = s. Thus the increasing adjacent
toggles give exactly the cyclic decrement (1).

Write M=s−1, h_j=t_j−1 and h_(k+1)=0. Record

    R = {j : h_j > h_(j+1)},    C = {h_j : j in R}.

These are equal-size subsets of [1,k] and [1,M]. Conversely
pair the increasing rows in R with the decreasing heights in C.
Extend each height backwards to the preceding selected row,
excluding that row, and fill the final tail with zeroes.

Encode the subsets by concatenating the indicator of R with the
indicator of the complement of C. **Equation (1) rotates the
resulting length k+M binary word one place to the left.** For
k,M positive, a strict drop in the output at j<k occurs exactly
when j+1 is in R. The final output height is positive exactly when
1 is absent from C. The positive output heights are the selected
heights above 1 decreased by one, together with M if 1 is absent
from R. This gives both joins of the rotation. For k=0 or M=0
there is just one possible word.

## 2. A modified scan with all the rotations

Define F_m for any integer m >= 0. Keep the colex increment and the
whole rotation in every step. Inside each gap keep exactly the
gates R_c with original label c <= m. This is a permutation since,
after the increment, the first failure b,s and the selected labels
are fixed by the correction, and each factor is invertible.
Equivalently scan c upwards as in B, skipping R_c only if

* c > m,
* some lower digit has failed to reset, and
* l_c exceeds the index of the first such failure.

In fact above the failure every digit is either at most s or
strictly above b.

Write P_m(n), V_m(n) for the primitive period and terminal visits
from the all-one occupancy O_n. For n <= m this is the ordinary
packed count. For n > m and n >= 2,

    V_m(n) = P_m(n−1).                                           (2)

For n >= max(2,m+1,2m−2),

    P_m(n) = n−1 + sum_(j=1..n−1) P_m(j).                        (3)

In particular P_m(n+1)=2P_m(n)+1 in that range. With no gap
gates, P_0(1)=1 and P_0(n)=3·2^(n−2)−1 for n>=2.

### Proof

Use the level t = l_n−1. At t>0 the first t labels form a free
word and the labels t+1,...,n−1 form another. The first t evolve
by F_m independently. If they do not finish the step at O_t,
then R_n is skipped, by the skip rule. If they do, R_n decreases
the level by one since the digit at t has reset and no later
label can block the decrement. At level n−1 we therefore spend
P_m(n−1) ticks from O_n. Conversely, to arrive at level n−1
from a lower level, R_n must advance all the way to n. This
requires every smaller digit to be reset if starting at level
zero, and positive levels cannot increase. Thus the only entry
from outside is O_n. This proves (2).

For (3), define W_k by digits w_j=min(j,k+1−j), with occupancy
consisting of floor(k/2) twos, a singleton for odd k, and
floor(k/2) zeroes. We claim the first visit to each successive
level t, descending from n−1 to 0, is

    O_t || W_(n−t).

Here concatenation translates the second block of digits by t.
The claim starts at O_n. Suppose it holds at t>0. Until the
last tick at this level, all the digits above t stay unchanged.
Indeed the first failure lies at or below t, so above t only
gates with c <= m can be performed. For t=1 there are no such
intermediate ticks. For t>=2 the bound n >= 2m−2 gives
2m <= n+t. Each c with t<c<=m has digit c and an equal later
digit at n+t+1−c. Hence its decrement is blocked.

On the last tick the first t digits reset. The result above t−1
is obtained by scanning B on the occupancy 1 || W_(n−t), giving
W_(n−t+1) directly by the inverse physical gate rule. The prefix
before this singleton cannot interfere since all digits above t
start above t. No gate needed for this B step is skipped by F_m.
Indeed after the first failed digit in the output W_(n−t+1)
the digits are weakly decreasing, so there are no nonempty gaps
by the invariant splitting in Section 1. This proves the claim,
and each positive level t has taken P_m(t) ticks.

At level zero start at W_n. For j=2,...,n let Z_j have head j,
followed by floor((n−j)/2) twos, a singleton if n−j is odd,
and zeroes to width n. Thus Z_2=W_n. By the same physical rule
B sends Z_j to Z_(j+1) for j<n and sends Z_n to O_n. The digits
of each Z_j are those of W_(n−j+2) with j−2 extra ones appended,
so again the outputs have no nonempty gaps after a failure.
These n−1 ticks are unchanged by F_m, proving (3).

The [counter](carry_return_rotation.py) uses literal discovery
only through width 2m+O(1). This first phase followed by the
doubling rule costs poly(n) exp(O(m)) bit operations including
construction. For m=o(n) this is subexponential even though the
rotations may span the full width. The ordinary case m=n still
requires counting the effects of unrestricted gap sweeps.
