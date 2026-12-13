# Exact program discovery for a further return reduction

The transformation search gives an unconditional obstruction to a specific
arithmetic program family, together with short endpoint programs outside
that family. It does not give a subexponential counter or an exponential
canonical period bound.

The later [total-clock obstruction](return-clock-lattice.md) rules out
the full straight-line signed A/P/E language, without any length or
power bound, if its natural clock must represent the five- or
seventeen-zero return on every reduced Catalan input. This is a weighted
all-input obstruction; the endpoint-only and canonical-only possibilities
considered below are not excluded by that argument.

**Main result.** The canonical return after removing 17 coordinates cannot
be represented by at most one exchange, in either direction, and at most
three arbitrary integer powers of ordinary or tail sweeps, in any order.
The powers may depend arbitrarily on the entire input and its width. The
counterexample is the first root return at physical width 30. Four power
blocks suffice for this particular endpoint, so the block bound is sharp
for this witness. There is no growing-width depth lower bound here.

This excludes more than choosing the wrong parameters in F_(d,q): it
allows arbitrary parameters, changes their order, adds a third power
block, permits inverse powers and inverse exchange, and places no
restriction on the elapsed-time formula.

## 1. Operators and exact target

Let A be the ordinary sweep, P(a,z)=(a,A(z)), and

    E(a,z) = J^a(0,z),  J(x)=A(x+e0).

All three are permutations of the Catalan domain, as established in the
[arithmetic-family construction](../../../arithmetic-induction-closure.md).
The inverse E is obtained by applying A^-1 and subtracting e0 until the
head first becomes zero. If the starting state is E(a,z), this takes
exactly a inverse injections: every positive forward injection count has
positive head. The recovered state is (a,z).

Inside the certified F_(31,435) map, induce on `(a+1,0,z)`. Normalize the
retained state by P, as in the previous zero-prefix reductions. This is
the physical 17-zero section with decoding

    D17(a,z) = (a+17, 0^17, A^-16(z)).

The root of residual dimension m therefore decodes to the physical root
at width m+17. At m=13 the exact first return is

    input:  (13,0,0,0,0,0,0,0,0,0,0,0,0)
    output: (1,2,1,3,0,0,0,2,1,3,0,0,0)
    elapsed physical sweeps: 480.

An independent literal replay of the width-30 physical system verifies
the endpoint, normalization, and absence of any earlier 17-zero visit.
The normalized return is one F_(31,435) step followed by the prescribed
coordinate reduction; it is an actual canonical transition.

## 2. Why the integer-exponent search is exhaustive

A program contains exactly one E or E^-1, with zero through three power
blocks chosen from A and P. Adjacent blocks may coincide and powers may
be zero or negative. For each exchange orientation there are

    1 + 4 + 12 + 32 = 49

syntactic possibilities. Redundant possibilities are harmless.

For a reachable-state set S, appending A^t for arbitrary integer t means
taking the union of complete A cycles through S. Appending P^t means the
same operation with P cycles. Appending E or E^-1 takes the exact image.
Because A and P are permutations, a complete forward cycle contains all
positive and negative powers. These operations therefore compute the
entire endpoint set for each syntax, not a bounded sample of exponents.

The [checker](../../../return_program_search.py) constructs these finite sets.
None of the 98 endpoint sets contains the displayed width-30 target.
For the forward orientation it constructs 316,864 A-orbit states and
298,181 P-orbit states; for the inverse orientation, 238,667 and 298,175.
All cycles close and the state budgets are respected. A budget failure
raises an incomplete-search exception; it is never reported as absence.

This also excludes programs with no exchange and at most three power
blocks on this root. Initial P blocks fix the root, and

    E(R_m) = (1,...,1) = A^(m-1)(R_m).

Thus a program whose first effective block is A^r can insert E and replace
that block by A^(r-m+1), without adding a power block. A program containing
only P blocks fixes the root and cannot give the target.

At physical width 24, the analogous calculation already rules out at
most two power blocks, in either exchange orientation. Its residual
input is R_7, output `(1,4,0,0,1,1,0)`, and physical return time 474.

These are computer-verified finite counterexamples to universally valid
short normal forms. They use no ETH assumption, period-growth hypothesis,
or restriction on how a learner chooses the exponents. Multiple exchanges,
longer programs, and different coordinates remain possible.

## 3. A short endpoint program does not supply its physical clock

At width 30, a four-block witness is

    A^-3 P^2 A^70 E A^33(R_13),

where composition is read right to left. Literal evaluation reproduces
the exact target using 1,318 local gates. The reference family step and
coordinate normalizations use 6,218 gates. The discovered word is not
claimed to minimize gate work; it establishes that four power blocks
suffice for this endpoint.

Discovering that word by the implemented orbit search uses over ten
million local gate evaluations. The final word's execution cost must not
be substituted for its construction cost, and the physical duration 480
was supplied by the reference transition.

An even shorter example separates the two clocks more plainly. At width
29, the root R_12 returns after 479 physical sweeps to

    (3,0,0,1,5,0,0,0,2,0,0,1).

The endpoint is exactly `P^6 A P E(R_12)`, using 202 local gates once its
parameters are supplied. Its head-plus-exponent-sum is only 20. The
search uses 104,163 gate evaluations and 1,984 phase-pair comparisons,
before treating this as a supplied program. It is not a fast constructor.

The natural extension

    P^u A^v P^w E(x),  physical duration = head(x)+u+v+w,

fails at this very input even if u,v,w are arbitrary nonnegative
input-dependent integers and the correct physical duration is given
for free. Here u+v+w must equal 467. All 109,746 possibilities for
(u,w), with v=467-u-w, fail the endpoint test. This is an obstruction to
that clock law, not to independently weighted endpoint programs.

A preliminary version-space test allows u,w to be uniform constants and
sets v separately from each supplied true duration. The one-dimensional
root forces u+w<=467, so the candidate triangle is complete, not an
arbitrary cutoff. Root dimensions 1 through 6 leave respectively

    109746, 54990, 10857, 721, 47, 0

candidate pairs. The later width-29 test strengthens this to fully
input-dependent parameters under the same nonnegative clock law.

## 4. Can one fixed four-block rule explain the data?

We next learn constants r,s,t,u in the topology

    A^u P^t A^s E A^r.

Training comprises every canonical 17-zero return at physical widths
18--29: 39 transitions from twelve complete laps. The exponent library is

    {-128,...,128} union {-467,-466,-435,435,466,467}.

Its 263 values include the known large canonical parameters. There are
4,784,350,561 assignments. An exact meet-in-the-middle search computes
the two signatures

    ( A^s E A^r(x_i) )_i,
    ( P^-t A^-u(y_i) )_i.

Each signature contains the complete output state for every training
case. A match is equivalent to the proposed program matching every
endpoint. Python dictionary hashing still compares exact tuples; no
probabilistic fingerprint or floating-point score is used. The search
uses 69,169 half-programs per side rather than evaluating every full
assignment. It finds **no match**.

This negative result is confined to that fixed topology, fixed parameters,
and the explicitly listed finite exponent library. It says nothing about
unbounded constants or input-dependent four-block programs. In particular,
the individual width-30 witness remains valid.

## 5. Controls, validation, and next consequence

The [audit](../../../return_program_audit.py) rechecks universal certificates for
the known successive removals of 2, 3, 4, 8, and 16 coordinates. The
test suite checks their direct programs on all Catalan inputs through
residual dimension four. It also checks signed power evaluation,
inverse exchange, literal physical returns at widths 24/29/30, supplied
program execution costs, and the signature learner against exhaustive
enumeration on small exponent libraries. The focused suite passes 15 tests.

This is exact program discovery and elimination, not another trained
scalar predictor. It establishes which grammar cannot contain the desired
next reduction, and exhibits the distinction between short evaluation and
cheap construction. A continued synthesis effort must allow more exchange
operations or more power blocks, retain an independent physical weight,
and discover a rule for constructing and composing those programs from
the input. A list of endpoint-specific programs does not meet the counting
objective. No such recursive constructor or midpoint decoder is supplied.

Reproduce the [recorded results](../../../results/return-program-search.json):

```sh
python return_program_audit.py > results/return-program-search.json
python -m unittest test_return_program_search test_return_learning -v
```
