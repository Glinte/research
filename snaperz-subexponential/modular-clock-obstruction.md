# A canonical test of single-floor modular trajectory charts

This continuation tried a concrete branch-changing representation outside
the sparse-rational class: each physical occupancy is a modular affine
clock, optionally with a scale, offset, and affine drift. The canonical
reset pattern rules it out as an asymptotic acceleration of long orbits.

**Theorem.** At physical width L>=3, a contiguous chart whose first
coordinate has the form

    h(t) = a t + b + c floor(d t + e)

with fixed real coefficients can cover at most L+2 consecutive distinct
canonical states. Consequently an explicit cover of one primitive lap
by K such charts satisfies

    K >= ceil(p_L/(L+2)).

Different coordinates and different charts may have different coefficients.
In particular the theorem includes b+c*((u t+v) mod m), and that expression
plus an affine trend, for any fixed positive modulus m. Moduli and slopes
may be enormous and binary encoded. Construction and fitting are granted
for free; the final explicit chart count already has this lower bound.

This is a bound for **one floor per physical coordinate per chart**.
It is not a theorem about arbitrary modular arithmetic, sums of multiple
clocks, nested floors, or a nonlinear decoding of clock registers.
It does not prove exponential growth of p_L. As in the preceding bounds,
it excludes changing the subexponential classification of direct simulation
within the specified representation when p_L is not subexponential.

## 1. Canonical reset heights alternate

Use the proved first-return section from
[weighted-return-variants.md](weighted-return-variants.md): physical states
(u+2,0,c,z) are encoded by y=(u,c,z), and their next section endpoint is

    Q(u,c,z) = (c, A J^u(0,A z)),   duration = u+2.

Every intervening first occupancy descends by one until it reaches one,
then resets to the next section height. The canonical root starts in
this section at (u,c,z)=(L-2,0,0,...).

The canonical Catalan constraint on the first three physical cells is

    u+c >= 1.

If u=0, then J^u is the identity and the leading zero is unchanged by
the following sweep. Thus

    Q(0,c,z) = (c,0,A^2 z),   c>=1.

If instead u>=1 and c=0, the next first section coordinate is zero.
The Catalan constraint then forces its second coordinate to be positive.
It follows inductively that the canonical section states alternate

    (positive,0,...)  <->  (0,positive,...).

Their physical heights therefore alternate between H>=3 and exactly 2.
All heights are at most L by mass conservation. The argument covers the
terminal L=3 case as well; empty suffix sweeps are identities.

This alternating section structure was already proved in
[root-flux-relations.md](root-flux-relations.md). It is an input here,
not a newly discovered canonical invariant.

## 2. A single floor has at most two increments

For every real d and x,

    floor(x+d)-floor(x) is either floor(d) or ceil(d).

To see this, write d=k+r with integer k and 0<=r<1. The difference
is k plus either zero or one, according to the fractional part of x.
This includes negative d; if d is integral the two possibilities coincide.

Hence the successive differences of h(t) belong to

    {a+c floor(d), a+c ceil(d)}.

The statement is elementary and does not depend on finite precision,
coefficient bit lengths, a bound on the modulus, or the method of fitting
the chart.

If a canonical chart contains two reset transitions, it contains two
consecutive resets somewhere inside it. By section 1 their target heights
are 2 and H>=3, in one order or the other. Their increments are therefore
1 and H-1>=2. Between them is a forward descent, since every section
height is at least two, giving increment -1. These are three different
values, contradicting the two-increment property.

Thus a valid chart contains at most one reset transition. Without a reset
it contains at most L states. With one reset it covers part of two
consecutive descents of heights h and k, which satisfy

    h+k <= L+2.

It therefore contains at most L+2 states. Covering p_L distinct states
with K such charts proves the theorem, even if charts overlap at endpoints.
For a program counting transitions rather than sampled states, a single
chart has at most L+1 internal transitions; transitions between charts
must also be accounted for.

## 3. A sharp head-only example, not a full-state constructor

Immediately before returning to the root, the first occupancy is 2,1.
From the root it descends as L,L-1,...,1. The resulting cyclic window
has L+2 head samples and the formula

    h(j) = 1 + ((1-j) mod L),   0<=j<=L+1.

This attains the head bound. Those states are distinct: the first root
section has duration L and the next has duration two, so p_L>=L+2.
The window may cross the chosen start of the primitive lap. It need not
be one chart in a partition anchored at the root.

The formula specifies the head only. It makes no assertion that all
remaining coordinates have compatible single-floor formulas. Its purpose
is to show that the L+2 bound cannot be improved using only the necessary
head condition employed in this proof.

## 4. What was tried, and what remains

The closest earlier construction was the flat affine-loop accelerator,
which never changed branches within a parameterized motif. The proposed
replacement here allowed modular wraps and arbitrary affine drift. Unlike
the earlier modular-face formula, its validity was tested against the
actual canonical orbit and its Catalan reset invariant.

The new obstruction is also distinct from the sparse-rational theorem:
floor/mod functions can repeatedly take bounded integer values at many
times and do not satisfy that theorem's root-count hypothesis. Here the
limitation comes from the allowed *successive differences* and a specific
canonical invariant.

This attempt did not produce a new canonical acceleration. Do not expand
a fitting search for this one-floor-per-coordinate model; the final
description already needs orbit-scale size up to a linear factor.
The proof does not justify discarding multi-clock arithmetic, floor
composition, recursive weighted transactions, nonlinear coordinate
decoders, noncontiguous residue charts, or direct aggregate counting.
Those require their own concrete construction and cost analysis.

## 5. Bounded two-floor extension and exact audits

The natural short-cycle extension

    h_L(t) = L-t + 2 floor((t+2)/(L+2)) + L floor(t/(L+2))

has period L+2 and alternates descents from L and two. It agrees with
the actual head stream at L=3,4. At L=5 its first failure is time 7:
it predicts head 5, whereas the actual head is 4. The actual period is
13, not 7. Thus merely adding the second floor to repeat the first two
canonical descents does not give a width-uniform formula. This is an
explicit counterexample to that candidate, not to all two-floor formulas.

The [audit](modular_clock_audit.py) and
[saved results](results/modular-clock-obstruction.json) record 25 complete
canonical laps: L=3 through 24 and L=31,35,50. They charge 766,048 literal
sweeps, check alternating reset heights, and compute the longest cyclic
window having at most two distinct increments. Every measured maximum
equals L+2, as the theorem and sharp head example predict.

| Physical width | Verified period | Chart-count lower bound |
|---:|---:|---:|
| 31 | 115,318 | 3,495 |
| 35 | 201,661 | 5,451 |
| 50 | 439,822 | 8,459 |

These are necessary chart counts; the audit does not claim to construct
full-state charts attaining them. The longest-window test is a relaxation
of fitting a single floor, so it can safely bound that stricter class.

The audit also checks 1,000 rational-coefficient floor formulas, including
negative slopes and offsets, with exact fractions. Six unit tests check
the window algorithm against exhaustive intervals, negative-floor semantics,
canonical windows, the two-floor failure, a 100-digit modulus, and rejected
inputs. The real-coefficient statement is proved above, not inferred from
the rational finite audit.

    python3 -m unittest -q test_modular_clock
    python3 modular_clock_audit.py > results/modular-clock-obstruction.json
