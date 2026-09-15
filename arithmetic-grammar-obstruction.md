# Nested fixed-guard arithmetic return grammars still have large size

This rules out one proposed canonical constructor, including arbitrary
nesting. It does **not** rule out arithmetic programs that change their
internal branch choices with their parameters. It does not prove an
exponential lower bound for Snaperz counting itself.

## Representation being tested

The exact weighted return uses section coordinates

    y=(u,c,z),  sum y=L-2,
    Q(y)=(c, A J^u(0,A z)),  duration=u+2.

Here J acts on L-2 cells. A leaf records the finite gate branches in the
arithmetic implementation of Q. If u<L-3, it fixes u as an integer and
executes u injections. If u>=L-3, it executes L-3 injections and adds the
remaining u-(L-3) to the last coordinate. The latter is a genuinely
variable-length arithmetic leaf, stronger than a literal branch word.

Concatenation may share any previously constructed block, at arbitrary
depth. A reused block must use the same ordered leaf labels; each label
has the same guards but can accept different states. Squaring and powers
are allowed, with their binary composition cost counted. Endpoint,
duration, and root-marker summaries do not change the argument.

## Sparse variable-length leaves

A saturated canonical section state has u>=L-3 and total mass L-2. Thus
either u=L-2 and every other coordinate is zero, or u=L-3 and exactly one
of the other L-2 coordinates is one. There are exactly L-1 such states,
and all decode to Catalan states. A primitive canonical lap visits each
at most once.

At mass M=L+d the corresponding nonnegative-state count is

    binom(L+d-1,d+1).

For fixed d this is polynomial in L. At fixed width and unbounded mass,
however, it grows with mass: the canonical obstruction cannot simply be
applied to the successful large-mass arithmetic examples.

## Separation between the exceptional visits

Every nonsaturated label determines a fixed number of physical sweeps
and their complete gate-branch itinerary. In the physical excursion the
first two gates have fixed branches: forward/reset at its start,
forward/forward during the injections, and reset/zero at its end. The
recorded suffix branches determine all remaining gates.

Set K=L-1. A window of K nonsaturated labels expands to at least
2K=2L-2 complete sweeps. The [proved itinerary separation
theorem](round42.md) says distinct Catalan states disagree within 2L-3
sweeps. Therefore two distinct canonical phases cannot have the same
length-K nonsaturated label window.

Let N be the number of section returns in one primitive lap and S its
number of saturated visits. For N>=K there are N cyclic windows, and
at most KS of them contain a saturated visit. Consequently at least

    max(0,N-KS)

distinct length-K substrings occur in the doubled lap word WW.

A binary word grammar with g concatenation rules has at most g(K-1)
distinct length-K substrings: assign each substring to the lowest split
it crosses and one of the K-1 crossing positions. A grammar for WW adds
one rule to a grammar for W. Hence every such grammar of size s obeys

    s >= ceil(max(0,N-KS)/(K-1)) - 1.

Using S<=L-1 and p_L<=L N gives, up to integer roundings,

    s >= p_L/[L(L-2)] - (L-1)^2/(L-2) - 1.

For N<K the weaker nonnegative lower bound is zero. In particular, if
canonical periods are exponential along a family, these nested
fixed-guard arithmetic grammars remain exponential along that family.
Existence of such a family is not asserted by this theorem.

## What a surviving successor must change

Adding deeper concatenations or better guard lookup cannot remove this
obstruction. A node must select different reset branches internally as
its input or iteration changes, and perform that selection and the
weighted iteration arithmetically. Merely storing an if/else program for
one sweep gives a small program whose iteration can still expand into
the whole orbit. A cost bound for that iteration remains essential.

The proof concerns the Q implementation with saturation at L-3. A
different arithmetic primitive that handles variable reset behavior is
outside its scope and must be analyzed separately.

## Reproduction

`arithmetic_grammar_obstruction.py` records exact arithmetic labels and
audits their nonsaturated windows. Tests compare every small section
state with physical sweeps, check equality of label itineraries, and
verify separation independently over all small section states. Capped
canonical traces are marked incomplete and produce no period claim.

    .venv/bin/python -m pytest -q test_arithmetic_grammar_obstruction.py
    .venv/bin/python arithmetic_grammar_obstruction.py > results/arithmetic-grammar-audit.jsonl

The separate complete audit at L=31,35,50 records N=27552,48160,104832
returns and exactly one saturated visit in each lap. All nonsaturated
length-(L-1) windows are distinct. Using those exact visit counts, the
proved binary grammar lower bounds are respectively 949,1458,2182 rules.
These are representation lower bounds, not period bounds or lower bounds
for every possible counting algorithm.

    .venv/bin/python arithmetic_grammar_obstruction.py --widths 31 35 50 --max-returns 120000 > results/arithmetic-grammar-complete.jsonl
