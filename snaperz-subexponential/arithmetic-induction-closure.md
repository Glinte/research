# Arithmetic induction: a reusable family, with an unresolved cost

**Outcome:** one two-parameter formula represents the canonical return
maps after removing 2, 3, 4, 8, or 16 coordinates. Finite symbolic
certificates prove several successive reductions for every admissible
remaining width, including the terminal case. This goes beyond identifying
one isolated section. It does **not** give an indefinitely repeatable
reduction or a subexponential counting algorithm.

The evaluation audit is particularly restrictive: at remaining dimension
at least three, the implemented canonical period calculation executes
**exactly \(p_L-1\) sweeps**, although on shorter vectors. A state-dependent
exponent extension fails exact endpoint checks. Explicit permutation
tables handle enormous exponents but enumerate an exponential state space.
These are limits of the tested constructions, not lower bounds for every
possible counting algorithm.

The [unimodal-kernel follow-up](unimodal-return-kernels.md) now supplies
one all-suffix proof of these physical formulas and exhausts that kernel
construction: only removed widths 1,2,3,4,8,16 occur. This does not rule
out other physical realizations of the algebraic family or other return
sections; it rules out an unbounded hierarchy through the proved
independent-prefix and descending-pile mechanism.

The target is an explicit family of return maps that contains the
canonical problem and remains in the same manageable family after a
further reduction. The earlier eight-zero section and two canonical
five-sweep windows are inputs to this attempt, not its desired outcome.

## Work and acceptance criteria

1. Eliminate the fixed eight-cell prefix symbolically, retaining the full
   suffix and exact sweep weight. Obtain a formula rather than eight
   calls to the old return map.
2. Induce on that new map itself. Allow arithmetic parameters and reset
   branches to change; try a materially different family if the initial
   candidate does not close.
3. Count ordinary sweep powers explicitly. Writing A^t in a formula does
   not make its evaluation fast when t grows.
4. A successful family must admit its own next reduction, with size and
   arithmetic-cost control, and preserve canonical admissibility, first
   returns, and midpoint information.

One more isolated section, a constant-factor implementation gain, or an
unproved long-power oracle does not meet the subexponential target.
The following records the completed attempt against those criteria.

## 1. One normal form

Write \(A_m\) for the usual left-to-right sweep on \(m\) coordinates,
and \(J_m(x)=A_m(x+e_0)\). Composition is read from right to left.
For a nonnegative vector \(x=(a,z)\) with \(a\geq1\), define

\[
 E_m(a,z)=J_m^a(0,z),\qquad
 P_{d,m}(a,z)=(a,A_{m-1}^{d}z).
\]

The proposed family and its weight are

\[
 \boxed{F_{d,q,m}=P_{d,m}A_m^qE_m},\qquad
 \boxed{w_{d,q}(a,z)=a+d+q},\qquad d,q\geq0.
\]

The weight has a physical interpretation only for a certified reduction
of the original dynamics. Arbitrary parameters define a weighted
permutation, not automatically a physical Snaperz first return.

### Domain and invertibility

Let \(C_m\) denote the nonnegative mass-\(m\) vectors whose first \(i\)
coordinates sum to at least \(i\).

First, a gate preserves common shifted prefix bounds
\(\sum_{j<i}x_j\geq i-c\) for \(c\geq0\). A forward branch decreases one prefix sum by
one, but its left entry was at least two, so the preceding prefix bound
provides the necessary slack. A reset increases that sum; a zero branch
leaves it unchanged.

Starting from \((0,z)\), the bounds have deficit at most \(a\).
Each injection raises every prefix sum by one, and the following sweep
preserves the improved bounds. Thus \(E_m\) preserves \(C_m\).

It is also injective on all positive-head vectors of a fixed mass:
the inverse injection is \(A_m^{-1}y-e_0\), which is nonnegative whenever
\(y\) has positive head. Repeated inverse injections reduce the mass
until the first head-zero state. That stopping state and the number of
inverse injections uniquely recover \(z\) and \(a\).
Hence \(E_m\) restricts to a permutation of the finite set \(C_m\).

For a fixed head \(a\), the suffix satisfies the same shifted bounds
with deficit \(a-1\). Consequently \(P_{d,m}\) also preserves \(C_m\);
its bijectivity follows from that of the suffix sweep and finiteness.
Both \(A_m\) and \(F_{d,q,m}\) are therefore permutations of \(C_m\).
This argument also shows that inverse tail conjugacies preserve this
domain.

### Canonical normalization

For the certified numbers \(R\) of removed coordinates, decode by

\[
 D_R(a,z)=(a+R,\;0^R,\;A_{m-1}^{-(R-1)}z),\qquad m=L-R.
\]

The inverse tail power is part of the coordinate change; omitting it
would generally give the wrong physical midpoint.

| Removed coordinates \(R\) | \(d\) | \(q\) | Physical weight |
|---:|---:|---:|---:|
| 2 | 3 | 1 | \(a+4\) |
| 3 | 5 | 0 | \(a+5\) |
| 4 | 7 | 5 | \(a+12\) |
| 8 | 15 | 15 | \(a+30\) |
| 16 | 31 | 435 | \(a+466\) |

The root is always \((m,0^{m-1})\), and \(D_R\) sends it to the original
root \((L,0^{L-1})\). The seed \(R=2\) follows from the previously proved
paired return \(P_2AE P_1\), conjugated by \(P_1\).
The other entries follow from the certificates below.

In particular, the old eight-return implementation can be replaced by
an explicit suffix formula. In the **unconjugated** coordinates
corresponding to physical \((a+8,0^8,z)\), put

\[
 v=A_m^{15}J_m^a(0,A_{m-1}^{7}z).
\]

Then its next reduced state and duration are

\[
 \boxed{(v_0,A_{m-1}^{8}v_{\rm tail})},\qquad a+30.
\]

This is \(P_8A^{15}EP_7\); conjugation by \(P_7\) gives \(F_{15,15}\).
Its two fixed powers still require evaluation.

## 2. A certifiable reduction rule

Induce \(F_{d,q}\) on the zero-prefix section

\[
 (a+k,0^k,z),\qquad a\geq1.
\]

Suppose a sound interval calculation proves its first return takes
\(j\) family steps, with constant intermediate heads
\(h_1,\ldots,h_{j-1}\). Define

\[
 S=\sum_{i=1}^{j-1}h_i+j(d+q),\qquad b=S-d-k.
\]

Constant intermediate heads alone are **not** assumed to imply closure.
We additionally verify the following full-suffix identity.

The initial injection peels the prefix:

\[
 E_{m+k}(a+k,0^k,z)
   =(1^k,E_m(a,A_{m-1}^{k}z)).
\]

Indeed, its first \(k\) injections build \(k\) leading ones and apply
\(k\) sweeps to \(z\); every later injection passes through these ones
and becomes one injection into the remaining vector.

After this initial injection, a finite residual program remains:
\(q\) full sweeps and \(d\) tail sweeps, followed, for each known head
\(h_i\), by clearing that head, making \(h_i\) injections, and again
applying \(q\) full and \(d\) tail sweeps.
Its total sweep length is \(S\).

Our certificate verifies that for every positive-head suffix \(v\)
this residual program sends

\[
 (1^k,v)\longmapsto
 \big((A_m^b v)_0+k,\;0^k,\;
       A_{m-1}^{d+k}(A_m^b v)_{\rm tail}\big).
\]

Whenever \(b\geq0\) and this identity is certified, the raw reduced
map is \(P_{d+k}A^bEP_k\). Conjugating by \(P_k\) proves

\[
 \boxed{F_{d,q}\rightsquigarrow F_{d+2k,\;S-d-k}}.
\]

The accumulated weight is
\[
 a+k+\sum_i h_i+j(d+q)
   =a+(d+2k)+(S-d-k),
\]
so it retains the same weight formula. The tail conjugacies compose
with \(D_R\) to give \(D_{R+k}\): inverse sweeps preserve a leading
zero block. Since the old map is a physical first return and the
new section is a subset, the certified first-return property also
preserves primitive root returns.

### Why a finite calculation covers arbitrary suffixes

The certificate does not enumerate suffix states or unknown gate phases.
It tracks the fixed prefix and just one arbitrary positive suffix head.
At **every** residual sweep it attaches the same fresh arbitrary right
occupancy to the proposed and reference computations.

Gate outputs are represented by interned exact expressions. The only
simplifications use the proved cases left entry zero, exactly one, or
at least two. All other gate outputs remain exact symbolic expressions.
Equal expression identifiers therefore imply equal values for every
assignment satisfying the lower bounds.

The certificate checks equality of the updated right occupancy at each
step, then equality of the final tracked prefix. The actual remainder
of any longer suffix consequently receives the same input at each
sweep and evolves identically. A separate calculation with no external
coordinate covers the terminal suffix of length one.

This is a finite computer-assisted universal identity, using the
previous sound interval rules to exclude earlier section hits. A
symbolic mismatch can mean insufficient simplification; it is not by
itself a counterexample.

### Successful reductions

| Old family | Additional cells \(k\) | Old returns \(j\) | New family |
|---|---:|---:|---|
| \(F_{3,1}\) | 1 | 1 | \(F_{5,0}\) |
| \(F_{5,0}\) | 1 | 2 | \(F_{7,5}\) |
| \(F_{5,0}\) | 5 | 4 | \(F_{15,15}\) |
| \(F_{15,15}\) | 8 | 14 | \(F_{31,435}\) |
| \(F_{5,0}\) | 13 | 56 | \(F_{31,435}\) |

For the five-cell reduction the intermediate heads are \(1,3,1\).
For the eight-cell reduction they are
\[
 2,2,2,4,2,4,6,4,2,4,2,2,2.
\]
The direct thirteen-cell reduction provides a consistency check of the
two routes. All schedules and certificate operation counts are in the
saved audit. The largest displayed open-suffix certificate uses 6,497
symbolic gate evaluations. Its work depends on the finite residual
schedule, not on the remaining width or suffix values.

The parameters 31 and 435 already appear in the supplied
[sixteen-cell renormalization](notes.md#38-the-16-cell-renormalization).
They are not a newly discovered standalone sixteen-cell phenomenon.
The result here is a common normal form, a generic certificate procedure,
successive verified reductions inside that form, and explicit accounting
of what their evaluator costs.

## 3. The next step fails two natural extensions

For \(F_{31,435}\), the reproducible search tested additional zero
prefixes \(1\leq k\leq64\), at most 128 returns and 500,000 interval
gate evaluations per prefix. It produced:

- 47 cases with an unresolved variable intermediate head;
- 17 cases reaching the interval operation cap;
- no new certified reduction.

An interval failure does not exclude a true identity. There are,
however, exact counterexamples to two specified extensions.

### A single new weight constant fails

For \(k=1\), take the admissible reduced inputs
\((1,1,1)\) and \((1,2,0)\), lifted to
\((2,0,1,1)\) and \((2,0,2,0)\).
Both first-return after two \(F_{31,435}\) steps, but their elapsed
weights are 936 and 935. Their reduced heads are equal.
Thus this whole section cannot have a uniform weight \(a+c\), whatever
constant \(c\) is selected.

These are counterexamples on the full Catalan domain. Their membership
in the particular canonical root cycle is not asserted.

### Letting the exponent depend on the state also fails

Keep the proposed new \(d'=d+2k\), but choose
\[
 q'(x)=\text{actual elapsed weight}-a-d'
\]
to match the weight exactly. Even with elapsed time supplied for free,
this does not give the right endpoint:

| \(k\) | Raw reduced input | \(q'\) | Actual normalized output | Predicted \(F_{d',q'}\) output |
|---:|---|---:|---|---|
| 1 | \((2,0,1)\) | 1368 | \((2,0,1)\) | \((1,2,0)\) |
| 2 | \((1,1,1)\) | 900 | \((3,0,0)\) | \((2,0,1)\) |
| 3 | \((1,1)\) | 2304 | \((1,1)\) | \((2,0)\) |

Inputs and outputs are conjugated by \(P_k\) when testing the proposed
family. These examples reject this particular state-dependent exponent
rule; they do not exclude richer parameters or other sections.

## 4. Exact work identity: the sweep cost survives

The injection shortcut executes
\(\min(a,m-1)\) injection sweeps and adds the remaining mass directly
to the terminal cell. The implementation executes every ordinary
sweep in \(A_m^q\) and every suffix sweep in \(P_{d,m}\).

For \(m\geq3\), one family step therefore uses exactly
\[
 q+d+\min(a,m-1)
\]
sweep calls. Over a primitive root lap in \(C_m\), the head equals
\(m\) exactly once: only the root has that head. Every other head is
at most \(m-1\). Since the physical period is
\(p_L=\sum(a+d+q)\), this proves

\[
 \boxed{\text{period-pass sweep calls}=p_L-1}.
\]

If the lap has \(N\) family steps, the exact number of gate evaluations is
\[
 \boxed{(m-1)(p_L-1)-dN\ \geq\ (m-2)(p_L-1)}.
\]

The inequality uses \(dN\leq p_L-1\).
It excludes the separately charged midpoint pass, inverse decoding,
and physical sweeps within the selected midpoint block.
It also does not claim that \(p_L\) has been proved exponentially large
on an infinite canonical family.

The completed sixteen-cell reductions illustrate the issue:

| \(L\) | Remaining \(m\) | Family steps | Sweeps inside \(A^{435}\) | Total period-pass sweeps | Exact pulses |
|---:|---:|---:|---:|---:|---:|
| 31 | 15 | 246 | 107,010 | 115,317 | 115,288 |
| 35 | 19 | 430 | 187,050 | 201,660 | 201,627 |
| 50 | 34 | 936 | 407,160 | 439,821 | 439,773 |

All periods, midpoints where required, and pulse counts agree with
independent literal physical sweeps. The dramatic reduction in family
steps moves the work into sweep powers. Shorter vectors provide a
constant-depth implementation benefit, without a proved asymptotic
counting improvement.

## 5. A different evaluator: explicit permutation tables

The table variant constructs the actions of \(A_m,P_{1,m},E_m\) on every
state of \(C_m\), then computes \(A_m^q\) and \(P_{1,m}^{d}\) by binary
permutation powering. This handles large \(d,q\) without running that
many sweeps.

Let \(c_m=|C_m|=\frac{1}{m+1}\binom{2m}{m}\).
Construction uses \(O(c_m m^2)\) gate evaluations, plus state generation,
storage and indexing. Powering uses
\(O(c_m(1+\log(d+1)+\log(q+1)))\) table entry updates. State coordinates,
indices and weighted sums also carry their usual integer bit costs.
The ledger records construction gates, table entry updates, state count,
exponent bits and visited family states; it is not a bit-operation
simulator.

At \(m=8\), the variant exactly evaluates parameters
\(d=10^{80}+31,\ q=10^{100}+435\) on 1,430 states using 1,172,600
permutation entry updates. This is a generic weighted-family example.
It has no certified canonical physical interpretation.

For the canonical \(R=16\) examples, a 100,000-state cap correctly
refuses the required tables:

| Remaining \(m\) | Required Catalan states |
|---:|---:|
| 15 | 9,694,845 |
| 19 | 1,767,263,190 |
| 34 | 812,944,042,149,730,764 |

At fixed \(R=16\), this construction remains exponential in \(L\).
Reducing to \(m=o(L)\) with controlled parameter size and certificate
construction could make this an interesting terminal solver; no such
reduction sequence has been obtained. A complete pulse algorithm would
also need affordable midpoint access through that sequence.

## 6. Decision and reproducibility

The attempt partially meets the algebraic target: a branch-changing
family supports several certified reductions on the canonical domain,
and the certificates apply to their own output family. It fails the
required asymptotic target: neither indefinite reduction nor cheap
construction/evaluation has been established.

Further zero-prefix scans alone would repeat the same limitation.
A continuation must preserve more endpoint information than elapsed
weight and one variable exponent, or find another section with a
provably shrinking reduction. It must also compress the residual
ordinary sweep powers or reduce the remaining dimension enough to
pay for an explicit terminal solver. No theorem here guarantees that
either approach will work.

Implementation:

- [arithmetic_return_family.py](arithmetic_return_family.py): family
  evaluator, canonical decoding, exact pulse counter and work ledger.
- [return_family_certificate.py](return_family_certificate.py):
  interval first-return checks and exact arbitrary-suffix identities.
- [return_family_table.py](return_family_table.py): budgeted table variant.
- [return_family_audit.py](return_family_audit.py) and
  [saved audit](results/arithmetic-induction-closure.jsonl): five universal
  certificates, 64 bounded searches, five diagnostic examples, nine
  independently checked canonical counts, and four table experiments.

The 37 focused tests exhaust small Catalan domains against independent
older return maps, check the universal certificates and arbitrary-tail
numeric examples, compare full canonical counts, reproduce the concrete
counterexamples, and check the evaluation ledgers and resource caps.
The integrated run with the prefix, root-flux, weighted-return and older
sixteen-cell tests passes all 191 tests.

Reproduce with:

    .venv/bin/python -m pytest -q test_arithmetic_return_family.py
    .venv/bin/python return_family_audit.py > results/arithmetic-induction-closure.jsonl
