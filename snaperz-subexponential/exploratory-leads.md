# Playground: controlled changes to the canonical dynamics

The user requested exploratory experiments, with the research kept internal.
The original target remains exact canonical pulse counting in exp(o(L)) time.
These experiments seek useful patterns and counterexamples; a modified map's
short period is not a counting result for the original map.

## Initial experiments

1. Switch the zero-freezing rule on at selected gate positions, keeping
   ordinary inverse whirling elsewhere. Measure complete root cycles and
   the effect of adding or removing one guarded position.
2. Explore small parameters in the arithmetic family F_(d,q)=P_d A^q E.
   Look for exact relations between neighboring parameter choices, while
   checking any apparent simple period pattern at larger widths.
3. Change gate order and gate directions. Separate conjugate reschedulings
   from genuinely different dynamics, and examine whether a convenient
   schedule exposes a useful exact identity.

All enumerative discovery work will be charged and recorded. Tests of
modified dynamics will be labelled separately from canonical counts.
Interesting finite patterns will be stated as observations until proved.

## Outcome

Three experiments produced two exact algebraic identities, one useful
rescheduling theorem, and several counterexamples to tempting patterns.
The negative-exponent portion of the modified arithmetic family admits a
variable-width reduction with a real counting consequence. It does not
currently transfer to the original positive-exponent canonical maps.

This batch supplies exploratory leads and controls, not an advance in the
proved asymptotic complexity of the original Snaperz count.

## 1. Guard and direction atlases

A guarded gate is the original Snaperz gate. An unguarded gate is ordinary
inverse whirling on its legal Catalan fibre, including a legal zero.
The known factorization of guarded whirling is an input to this experiment,
not a newly recognized connection.

We exhaustively tested all 510 guard subsets at widths 3 through 10.
Guarding gate zero makes no difference, so that redundant choice is omitted.
Separately, all 1,020 forward/inverse direction patterns were tested for
the original guarded gates. Every map remains a permutation of the
mass-equals-width Catalan domain.

| Width | Original period | Guard-subset period range | Direction-pattern period range |
|---:|---:|---:|---:|
| 6 | 14 | 6–33 | 8–73 |
| 7 | 28 | 7–90 | 15–268 |
| 8 | 30 | 8–153 | 8–1,008 |
| 9 | 31 | 9–397 | 31–3,949 |
| 10 | 32 | 10–870 | 12–14,831 |

At width 9, the original period is the minimum among all 256 direction
patterns. At width 10, only 32 of 512 patterns have a shorter period;
four have the same period. Thus the unmodified update is often unusually
short in these finite comparisons. This is evidence worth investigating,
not an asymptotic theorem or proof of an integrable structure.

The number of guards is not a monotone difficulty measure. At width 12,
guarding only position 1 gives period 1,115, while guarding every position
gives the original period 34. One interior defect can already produce
irregular long cycles; adding the remaining guards can shorten them.
In contrast, guarding only the last position gives period \(2L-1\) in
the sampled widths through 16. That last formula is an observation here.

All atlases explicitly construct Catalan state tables. Their total orbit
work is 25,174,093 table lookups, with construction costs recorded separately.
They are diagnostic enumerations and are not fast counting algorithms.

### A short-cycle pattern that failed

Reversing only gate 1 gives period 4 at width 4 and period 8 at width 8.
The extrapolation to successive powers of two fails: at width 16 this
map has not returned after 100,000 sweeps. The capped record reports
no period.

For a more detailed control, inject one unit per step into a zero suffix,
apply the inverse first gate, and forward gates thereafter. An exact
finite-support implementation represents an infinite zero suffix. All
mass is concentrated back at the head at times 1, 3, and 7, but never
again through time 10,000. At time 15 the head is only 3. By time 10,000
the active prefix has length 1,910.

That experiment rejects the apparent \(2^k-1\) pattern. It does not prove
that a future consolidation is impossible. Fixed-width exploratory runs
were discarded when their right boundary became active; the saved audit
uses an expanding active prefix and charges 10,042,571 gate evaluations.

## 2. Gate order is a free coordinate choice

Let \(T_\sigma\) apply every original gate once, in an arbitrary fixed
order \(\sigma\), and let \(A\) apply them in increasing order.

**Theorem.** There is an explicitly constructed word \(C_\sigma\) of
at most \((L-1)(L-2)/2\) gates such that

\[
 A=C_\sigma T_\sigma C_\sigma^{-1},
 \qquad C_\sigma R_L=R_L.
\]

Thus every fixed ordering has the same canonical period. Moreover,
\[
 A^tR_L=C_\sigma T_\sigma^tR_L,
\]
so physical midpoint information can be recovered after changing the order.

**Proof.** Assume the current word begins with the sorted prefix
\(0,\ldots,k-1\). Let \(B\) be the block before the next occurrence of
\(k\). Every index in \(B\) exceeds \(k\), hence its gate is disjoint from
every gate in the sorted prefix and commutes across that prefix.
Move \(B\) to the front, then cyclically rotate it to the end.
The rotation conjugates the permutation by the action of \(B\).
All indices in \(B\) are positive, so that action fixes \(R_L\).
Repeat until the word is sorted. Concatenating the conjugating blocks
gives \(C_\sigma\); the sum of their lengths has the displayed bound.

This uses only invertibility, disjoint-gate commutation and the fact that
nonzero-index gates fix the root. It is an elementary conjugacy argument,
not a claim of a new general result about permutation products.

The finite order audit covers 1,172 schedules, all agreeing. Tests also
check the constructed conjugacy on every Catalan state for every order
through width 6.

The midpoint correction matters. At width 4, the reverse-order map has
midpoint \((1,2,1,0)\), whereas the physical map has midpoint
\((1,1,1,1)\). Applying the three-gate conjugator \(G_2,G_1,G_2\)
recovers the latter. Its terminal occupancy cannot simply be read from
the reordered state.

Reordering alone gives no time bound improvement. It makes alternative
schedules available for searching for identities without changing the
period target.

## 3. Parameter-uniform reductions

Use the arithmetic family
\[
 F_{d,q,m}=P_{d,m}A_m^qE_m,\qquad
 E_m(a,z)=J_m^a(0,z),\quad P_{d,m}(a,z)=(a,A_{m-1}^dz).
\]
For this experiment the powers may also be negative, interpreted using
the exact inverse sweep. Negative parameters do not automatically give
physical return maps.

### Two laws valid for every nonnegative \(d\)

On the section \((a+1,0,z)\), with the same tail normalization as in the
previous induction attempt,
\[
 \boxed{F_{d,0}\ \text{after two returns}\ \rightsquigarrow F_{d+2,d}},
 \qquad
 \boxed{F_{d,1}\ \text{after one return}\ \rightsquigarrow F_{d+2,0}}.
\]
Each removes one coordinate and preserves the weight \(a+d+q\) after
adding the elapsed weights of the old steps.

For the first law, write
\[
 E(a+1,0,z)=(1,E(a,Az)).
\]
After \(P_d\), the head is still one and the second coordinate is positive.
On a head-one state, \(E=A\). The next step therefore returns to a zero
second coordinate. With \(v=A^dE(a,Az)\), the raw reduced endpoint is
\((v_0,A^{d+1}v_{\rm tail})\). Conjugation by one tail sweep yields
\(F_{d+2,d}\), with accumulated weight \(a+2d+2\).

For the second law, the extra full sweep already sends
\((1,E(a,Az))\) to a state with zero second coordinate. The same calculation
gives \(F_{d+2,0}\) and weight \(a+d+2\).

This generalizes the previously certified special parameter values.
It does not give a reduction for arbitrary positive \(q\).

Let \(N_m(d,q)\) denote the unweighted root period of the family. The
observed exact relation
\[
 N_m(0,0)=2N_m(0,1)\qquad(m\geq2)
\]
also follows directly: \(E\) alternates the disjoint sections
second-coordinate-zero and head-one, and on the former \(E^2=AE\).
The first section is invariant under \(AE\).

A different apparent pattern was false. The periods of \(F_{1,0}\)
are powers of two in the initial scan, but at dimension 13 the period
is 48. The complete parameter scan has 237 finished cycles and eleven
honest operation-limit records.

## 4. Inverse powers admit variable-width cancellation

Define the embedding
\[
 \iota_r(a,z)=(a+r,z,0^r),\qquad r\geq0.
\]
It maps \(C_m\) into \(C_{m+r}\) and sends root to root. Unlike the old
zero-prefix sections, its padding is at the **right** end.

**Theorem.** For every \(m\geq1\), \(r\geq0\), and integer \(d\),
\[
 \boxed{
 F_{d,-r,m+r}\,\iota_r
   =\iota_r F_{d,0,m}.}
\]

This is a whole-domain identity on the lifted copy of \(C_m\), not an
identity fitted to the root trajectory.

### Proof

Two elementary facts account for the padding.

1. During the construction \(J_m^s(0,z)\), \(0\leq s\leq a\), the mass
   is \(m-a+s\) and prefix sums have deficit at most \(a-s\). Hence the
   terminal coordinate is at most one, including after each injection
   sweep. Adding trailing zeros does not change any of these sweeps:
   a terminal zero or one is unchanged by meeting another zero.
   Consequently
   \[
   J_{m+r}^a(0,z,0^r)=(E_m(a,z),0^r).
   \]

2. For a positive-head vector \(v\), adding \(r\) head units at once
   and then sweeping \(r\) times has the same result as \(r\) injections:
   \[
   A^r(v+r e_0)=J^r(v).
   \]
   In both computations the first gate always uses its forward branch;
   the remaining suffix receives the same \(r\) injections.

Combining these facts gives
\[
 E_{m+r}\iota_r=A_{m+r}^r\iota_r E_m.
\]
Cancel the \(r\) forward sweeps with \(A^{-r}\).
Finally \(P_{d,m+r}\iota_r=\iota_rP_{d,m}\): tail sweeps preserve \(C_m\),
whose terminal coordinate is at most one, and therefore preserve the
trailing zeros. The statement for inverse tail sweeps follows from
bijectivity on this finite invariant embedded domain. This proves the
theorem. For \(m=1\), the same calculation is the elementary head-drain
identity and the reduced tail is empty.

The formal weights also match:
\[
 (a+r)+d-r=a+d.
\]
For \(d\geq0\) they are positive on this lifted domain. They are weights
of the modified family, not certified physical Snaperz return times.

### A real asymptotic consequence for this modified family

Take original width and mass \(n\geq3\), set \(m=\lceil\sqrt n\rceil\), and
choose \(r=n-m\). A weighted root cycle of \(F_{d,-r,n}\) can be counted
by constructing the explicit permutation tables for \(F_{d,0,m}\).
There are only \(C_m=\exp(O(\sqrt n))\) states. Binary permutation
powering handles \(d\) with cost polynomial in its bit length.
If that bit length is polynomial in \(n\), the whole construction and
exact weighted count take \(\exp(O(\sqrt n))\) bit operations.

This is a genuine subexponential algorithm for the **modified family**.
Its large input width is eliminated before state enumeration, and no
long sweep-power oracle is assumed.

Examples from the implemented reduction:

| Original width and mass | \(d\) | \(q\) | Reduced width | Explicit states | Exact weighted family period |
|---:|---:|---:|---:|---:|---:|
| 64 | 64 | -56 | 8 | 1,430 | 1,060 |
| 100 | 100 | -90 | 10 | 16,796 | 2,871 |

Full-width literal evaluation independently reproduces both of these
modified-map periods and weights. With \(n=100,d=2^{100},q=-90\),
the same reduction computes the weighted period
\(54\cdot2^{100}+111\), using 16,796 states and 1,713,192 permutation
entry updates. Thus the control also handles an exponentially large
formal sweep factor without expanding it.

At width and mass 1,000,000, the parameters \(d=10^{80}+31\),
\(q=-999,992\) also reduce to 1,430 states. The audit charges 42,607
transition-construction gates and 539,110 permutation entry updates.
No million-coordinate orbit is constructed.

### The attempted transfer to positive powers fails

A natural conjecture was equality of root periods under
\[
 (d,q)\longmapsto(d+2q,-q),
\]
which preserves the weight constant \(d+q\). It works for the special
one-coordinate reduction but fails already at dimension three:
\[
 N_3(0,2)=3,\qquad N_3(4,-2)=1.
\]
Thus we cannot use that reflection to move the original positive-power
family into the easy inverse-power region.

A time reversor cannot simply fix this: it also conjugates \(E\), \(P_d\)
and the embedding. Replacing the sign of \(q\) alone is unjustified.
The original canonical family \(F_{31,435}\) remains on the unresolved
side of this calculation.

## 5. Direct positive-power padding is obstructed

The continuation on 6 November 2026 checks the simplest way to transfer
the successful inverse-power embedding to the canonical positive powers.
It fails uniformly, even allowing an arbitrary reduced map.

Let S_k(x) be the mass in the first k coordinates. One forward sweep
satisfies S_k(Ax) <= S_(min(n,k+1))(x): gates inside the prefix conserve
its mass, and its only incoming gate can import at most the original
next coordinate. Subsequent gates cannot change the prefix. Iteration
therefore gives

    (A_n^q 1^n)_0 <= min(n,q+1),   q >= 0.

Also E_n(R_n)=1^n. Indeed J_n^t(0^n)=(1^t,0^(n-t)) for 0<=t<=n:
injection followed by a sweep passes one unit along the occupied prefix
and fills its next zero. P_d never changes the head. Consequently

    (F_(d,q,n) R_n)_0 <= min(n,q+1).

Every state in iota_r(C_(n-r)) has head at least r+1, and this image
contains R_n. Thus if r>q, the image is not invariant under F_(d,q,n).
No identity F_(d,q,n) iota_r = iota_r H is possible for any self-map H
of the smaller Catalan domain. This is a one-step invariance obstruction,
not a lower bound for arbitrary algorithms or first-return maps.

For the actual canonical family the conclusion is substantially stronger.
The first k output coordinates of a sweep depend only on the first k+1
input coordinates. Hence (A_n^q 1^n)_0 is independent of n once n>=q+1.
An exact triangular gate calculation at q=435 gives head 2, so

    (F_(31,435,n) R_n)_0 = 2,   n >= 436.

Therefore **direct right padding cannot remove even two coordinates**
from this map at any n>=436. The cutoff refers to the reduced-family
dimension n; the corresponding physical length is n+16. Removing one
coordinate is not established by this necessary condition.

The proof of the general bound is mathematical. The stronger numerical
constant 2 has a finite certificate: 94,830 local gate evaluations in a
shrinking triangular cone. The [standalone audit](padding_obstruction_audit.py)
uses an independent gate implementation for that cone and compares it with
literal full-width family evaluation at four widths. It also checks prefix
mass inequalities exhaustively on small Catalan domains and cone locality
for smaller exponents. Run:

    python3 padding_obstruction_audit.py

### An exact way to expose the missing correction

The existing padding proof also gives, with all large-width operators on
the right evaluated at n=m+r,

    F_(d,q,n) iota_r
      = (P_(d,n) A_n^(q+r) P_(-d,n)) iota_r F_(d,0,m).

This follows from E_n iota_r=A_n^r iota_r E_m and
P_(d,n) iota_r=iota_r P_(d,m). It is an algebraic restatement of those
identities, not another reduction theorem. At q=-r the parenthesized
correction is the identity. At canonical q=435 it is precisely what
remains to handle, and the root obstruction shows that it cannot simply
be absorbed into a map on the same padded image.

A successor must change the embedding or allow excursions outside that
image, with exact elapsed weights and midpoint access. Explicitly
iterating the correction along the canonical orbit would retain the old
counting bottleneck. No small closed representation for it is known.

## What to keep playing with

Two observations seem worth following within an exploratory scope:

- The padding identity is an explicit example of the required mechanism:
  a large amount of formal evolution cancels before evaluation, and the
  remaining dimension can become sublinear. The direct positive-power
  transfer is now excluded above. Search for other embeddings
  that allow such cancellation in a map containing the actual canonical
  problem. The failed parameter reflection is a concrete constraint.
- The finite direction atlas suggests substantial structure in the
  uniform forward update. Modified directions provide useful controls
  when testing proposed identities. Gate order can be chosen freely
  through a cheap root-preserving coordinate change.

Neither observation proves that a successful transfer exists. Further
experiments should test explicit identities, not promote these observations
to a claim that the canonical counting problem has been simplified.

## Files and validation

- [Experiment implementation](exploratory_leads.py).
- [Reproducible audit](exploratory_leads_audit.py).
- [Saved records](results/exploratory-leads.jsonl).
- [Focused tests](test_exploratory_leads.py).

The focused suite passes 30 tests. It includes exhaustive small-state and
gate-order checks, arbitrary-head/suffix tests of the unit reductions,
complete small-domain checks of the variable-padding identity, independent
literal weighted counts, a midpoint-coordinate counterexample, and finite
boundary checks for the expanding driven process.
The integrated run with the arithmetic-family and whirling tests passes
all 91 tests.

Reproduce:

    .venv/bin/python -m pytest -q test_exploratory_leads.py
    .venv/bin/python exploratory_leads_audit.py > results/exploratory-leads.jsonl
