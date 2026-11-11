# Exact reflection counts and ranks at binary total mass

Let W_(N,M) be all nonnegative words of width N and mass M. This is the
full mass shell, **not the Catalan subset**. Write f_N(M) for its D-fixed
states and h_N(M) for its H=A^-1D-fixed states. The retiming involution
and reversal identity hold on this domain.

There are positive binomial formulas for both counts. For N>=1 and k>=0,

    f_N(2k)   = sum_j binom(k,j) binom(N-1,2j),
    f_N(2k+1) = h_N(2k+1)
               = sum_j binom(k,j) binom(N,2j+1).         (1)

For k>=1,

    h_N(2k)-f_N(2k)
       = 2 sum_j binom(k-1,j) binom(N-1,2j+1).          (2)

Only terms with valid lower binomial indices are included. At mass zero
both counts are one. At width zero they are one for mass zero and zero
otherwise. Thus the sums have O(min(N,M)+1) terms and can be evaluated
without expanding the mass into particles. At fixed width they are
eventually quasipolynomial in M, of period at most two and degree at
most floor((N-1)/2).

The same recursion gives exact fixed-point membership, ranking and
unranking in polynomial work in N and log(M+1). It also counts precisely
the ordinary cycles preserved by D:

    reversible_cycles(W_(N,M)) = (f_N(M)+h_N(M))/2.      (3)

The total number of cycles can be larger because D can exchange two
different cycles. Its parity, however, has a binary arithmetic formula
below. No claim about an individual canonical period follows.

Implementation: [mass_shell_reflections.py](mass_shell_reflections.py),
using [binary-mass retiming](binary-mass-retiming.md) for membership and
coordinate construction.

## 1. Every D-fixed word has a bounded peeling step

The creation identities give D(a,z)=J^a(0,Dz). At width at least two,
if a>0, the first injection makes the new head 1+head(Dz); later
injections preserve it. Leading zero heads remain zero. Consequently

    head(Dx) = index of the first zero in x, if there is a zero;
             = N-1+x_(N-1),                 otherwise. (4)

For a positive-head D-fixed word x, there are two cases.

If its head a is at most N-1, its first zero is at position a. On
positive-head words L and J commute, so K=LJ commutes with D. Peeling
K exactly a-1 times gives

    (1,0,z),       width(z)=N-2,
    mass(z)=M-2a+1.                                    (5)

The inverse peeling is legal: the head and initial positive tail remain
positive until the last peel. The identity
D(1,0,z)=(1,0,ADz) says that z must be AD-fixed. Conversely every such
nonnegative z reconstructs a fixed word

    x=(a,J^(a-1)(0,z)).                                (6)

No Catalan or parked-forest restriction is needed here.

If the head a is at least N, (4) forces every coordinate positive and
x_(N-1)=a-N+1. On a positive word K^-1 decreases the head and last
coordinate by one and leaves all middle coordinates unchanged: inverse
sweep transfers a unit from the last tail coordinate to the first, and
inverse injection removes that first unit. Thus a-N+1 peels reduce x
to a fixed word with head N-1 and final coordinate zero. Construct that
bounded-head word by (6), then add a-N+1 to each end in one arithmetic
operation.

Therefore every positive-head D-fixed word, of head a>=1, corresponds
bijectively to an AD-fixed word of width N-2 and mass M-2a+1. For large
a only min(a,N-1)-1 injections are evaluated. The construction is unique.
The phase-AD fixed set is A applied to the H-fixed set, by conjugacy.

## 2. Count without enumerating the unbounded head

Let F_N(t)=sum_M f_N(M)t^M and H_N(t)=sum_M h_N(M)t^M. The preceding
bijection, including the zero-head branch, gives

    F_N = F_(N-1) + t/(1-t^2) H_(N-2),       N>=2.      (7)

For H-fixed words, a zero head reduces the width. A positive head can
be written Lz, and H L=L D, giving

    H_N = H_(N-1) + t F_N,                   N>=1.      (8)

The initial values are F_0=H_0=1 and F_1=H_1=1/(1-t). These recurrences
are well founded: an H step can retain width only when it changes to
D, and the next nontrivial D step reduces width.

For completeness, the joint width/mass generating functions are rational.
Set B(z)=(1-z)^2+z^2 and Delta=(1-z)^2-t^2 B(z). Summing (7)--(8) gives

    sum_N F_N(t) z^N = 1 + z(1-z+t)/Delta,
    sum_N (H_N(t)-F_N(t)) z^N = 2t^2 z^2/Delta.         (9)

Expand 1/Delta geometrically in t^2 and use
B(z)^k=(1-z)^(2k)(1+z^2/(1-z)^2)^k. The even part of the first line
has, at positive mass 2k, coefficient

    z/(1-z) * (1+z^2/(1-z)^2)^k;

its odd mass 2k+1 coefficient is

    z/(1-z)^2 * (1+z^2/(1-z)^2)^k.

Coefficient extraction in z yields (1). The second line of (9) gives
(2) in exactly the same way. These are derived identities, not fitted
recurrences.

Alternatively, (7)--(8) show that each F_N and H_N has denominator
dividing (1-t^2)^ceil(N/2) and a numerator of degree at most 2ceil(N/2).
The implementation also constructs those integer numerators as an
independent coefficient evaluator. This proves the eventual period-two
quasipolynomial statement, with the stated degree bound.

## 3. Polynomial ranking despite an arbitrarily large head

Order zero-head branches first. For D, then order positive heads
a=1,2,... and use the recursively ranked H-fixed residual after undoing
the single A conjugacy. For H, the positive branch is L applied to the
D-fixed ordering at mass M-1.

Put b_N(M)=f_N(M)-f_(N-1)(M), setting b_N(M)=0 for negative M. The
number of positive-head D-fixed states with head at most a is exactly

    b_N(M)-b_N(M-2a).                                  (10)

This follows by shifting the tail of the sum in (7). Thus an unranking
query selects its head by binary search over 1,...,floor((M+1)/2), with
O(log(M+1)) exact count queries. It does not scan all possible heads.
Equation (6), followed by the paired-end addition when needed, constructs
the word using only O(N) explicit injections at that recursion level.

Ranking reads the head directly, uses (10) to count preceding branches,
and applies the inverse bounded peeling. Initial membership is checked
by the polynomial binary-mass D constructor (and one inverse sweep for
H). The recursion has O(N) levels. Every count has at most
O(N log(M+N+1)) bits, bounded by the full mass-shell size. Binomial
evaluation, binary searches and bounded coordinate operations therefore
give polynomial bit work in N and log(M+1).

A uniformly supplied integer rank produces a uniform fixed point. This
does not give the rank of the endpoint on the canonical cycle, or the
clock reaching it.

## 4. Exact reversible-cycle counts and a binary sign formula

On an ordinary cycle preserved by D, the two involutions D and H act
as consecutive reflections. An odd cycle has one fixed point of each;
an even cycle has two of one type and none of the other. Exchanged cycle
pairs have no fixed points. Therefore their total fixed-point count is
two per preserved cycle, proving (3) on every mass shell.

Because the other cycles occur in pairs, (3) also gives the parity of
the total number of cycles. It simplifies to bit tests. For positive
width and mass, let k=floor(M/2). If N is odd,

    all_cycles = [k & floor(N/2) = 0]              (mod 2). (11)

If N is even and M is odd, the parity is zero. If both are even, put
b=N/2-1. Then

    all_cycles = [k & b = 0] + [(k-1) & b = 0]     (mod 2). (12)

Here & denotes bitwise AND. To verify this, binom(a,j) is odd precisely
when every one-bit of j is a one-bit of a. This follows by factoring
(1+x)^a over F_2 into its factors 1+x^(2^r). In each sum in (1)--(2),
the surviving j are subsets of the intersection of two masks. Their
number is odd exactly when that intersection is empty.

The mass-shell size binom(M+N-1,N-1) is odd iff M & (N-1)=0. Combining
this with sign=(-1)^(number of states minus number of cycles) gives

    A on W_(N,M) is odd iff
       N and M are positive even integers, and
       (M/2-1) & (N/2-1) = 0.                          (13)

At mass zero there is one fixed zero word. Width zero is the separately
handled empty-word domain. These parity queries use O(log(N+1)+log(M+1))
bit work even when both dimensions are huge. Formula (13) concerns the
full composition domain; it is different from the earlier Catalan-domain
power-of-two sign theorem.

## 5. Scope for the counting objective

This is a new exact count of a specified class of cycles, and a uniform
fixed-point constructor when occupancies are binary encoded. It removes
mass-proportional work from retiming and can evaluate reflection endpoints
inside bounded-width high-mass calculations. It does not identify the
root's partner endpoint among all candidates, and it does not count all
cycles exactly or determine their individual periods.

The canonical counter benefits from the faster retiming evaluator, but
still traverses half its induced orbit. Its asymptotic counting problem
remains unresolved.

## 6. Verification

Seven dedicated tests check exhaustive small membership/count/rank
bijections against particle retiming, the rational and positive-binomial
coefficient evaluators, explicit finite mass recurrences, complete cycle
censuses, huge binary inputs, polynomial finite differences, and invalid
inputs. The [combined audit](binary_mass_reflection_audit.py) records:

* 100947 nonnegative words through width six and mass sixteen;
* all 6830 fixed-rank round trips and all 5249 cycles in those domains;
* 20 large count queries, including independently matched positive and
  rational formulas for a 48750-bit answer;
* 36 supplied ranks at widths 8,16,32 and masses 10^100 and 10^100+1;
* binary-width parity/count controls at width 2^10000.

Large counts are recorded with bit lengths and hashes; supplied ranks
are reproducible as the first, middle and last ranks of their specified
sets. No large-mass orbit is traversed. All ten code-source hashes in
[the result](results/binary-mass-reflections.json) verify.

The combined 50-test suite also passes across binary-mass retiming,
mass-shell reflections, family reversal, crossing duality, Catalan fixed
points, reflection orders and independent reflection products.

```sh
python -m unittest test_mass_shell_reflections -q
python -m unittest test_binary_mass_retiming test_mass_shell_reflections test_family_reversal test_crossing_duality test_reflection_fixed_points test_reflection_order test_reflection_products -q
python binary_mass_reflection_audit.py
```
