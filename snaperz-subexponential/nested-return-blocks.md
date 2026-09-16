# Nested arithmetic return summaries and a failed canonical constructor

## Outcome

There is an exact, composable arithmetic summary for a return block:

- a permutation of input coordinates followed by integer shifts;
- coordinate interval guards;
- an affine sweep-duration formula;
- a maximum formula detecting every internal canonical-root encounter.

All four parts compose in O(L) integer operations. Repeated squaring
composes a block R times in O(L log R) integer operations, including the
guards and root marker. Midpoint access and first-root extraction use the
resulting shared tree, without expanding its internal phases.

This is a stronger representation than the flat affine-ray accelerator.
The prototype reconstructs the known width-12, mass-10^12 period using
**55 leaf constructions and 421 summary compositions**. Its largest reused
block contains 549,755,813,888 section returns.

**Its proposed constructor fails on the canonical problem.** At width 33
it constructs 8,717 leaves and 8,728 compositions for just 8,736 actual
section returns. Completing width 50 requires 104,786 leaves and 104,819
compositions for 104,832 actual returns, with no reused block longer than
one return. A separate
[fixed-guard grammar obstruction](arithmetic-grammar-obstruction.md)
explains this failure even with unlimited nesting and ideal guard lookup.

We also prove a local modular loop that changes branches across a wrap.
It lies entirely outside the canonical Catalan state space, so it supplies
a valid arithmetic control but no canonical acceleration.

## 1. One Q branch has an affine-permutation extension

Write the section state as y=(u,c,z), of dimension d=L-1. The exact map is

\[
Q(y)=(c,A J^u(0,A z)),\qquad w(y)=u+2.
\]

During symbolic evaluation, keep an expression x_i+b on each coordinate.
For a gate whose first input a equals one, use

\[
(a,b)\mapsto(b+1,a-1)
\]

and retain the equality guard a=1. Although a-1 is identically zero on
the guard, keeping its coordinate label makes the branch a permutation
plus a translation. The a=0 and a>=2 branches likewise only impose a
coordinate interval and preserve this form.

The variable injection count needs special care. Put c_0=d-2=L-3.

- If u<c_0, impose u=u_sample and represent the initial zero as
  x_0-u_sample. Execute exactly u_sample injections. This keeps the
  omitted input label while preserving the exact zero on the guard.
- If u>=c_0, use an independent zero placeholder. After c_0 injections
  it is the last coordinate and still equals zero. Replace that
  placeholder by x_0-c_0. This is exactly the saturated-injection formula.

To justify the placeholder statement, the first injection swaps the
leading zero, after adding one, into the second position. Subsequent
injections pass through the already positive prefix and move this zero
one further position. After d-2 injections it is at the end. All other
coordinates retain their input labels.

The resulting output uses each input coordinate exactly once. Every
branch test becomes an interval on one input coordinate. Thus a leaf is
valid throughout a box, not just at the discovery sample.

## 2. Closed summary algebra

A block summary consists of

\[
F(x)_i=x_{\pi(i)}+b_i,
\qquad
\ell_i\le x_i\le r_i,
\qquad
W(x)=a\cdot x+c.
\]

An upper bound r_i can be infinite. W is the total number of sweeps, and
F is the section state at the endpoint. The number of section returns is
stored separately as an integer.

For blocks B then C,

\[
F_{BC}=F_C\circ F_B,
\qquad
W_{BC}=W_B+W_C\circ F_B.
\]

The input domain is the intersection of B's box with the inverse image
of C's box under F_B. A permutation with translations takes a coordinate
box to another coordinate box, so this intersection remains a box. No
phase enumeration is needed for the composed guard.

### Internal root encounters need no list of phases

On the section simplex, sum x=M-2. A nonnegative section state is the
canonical root exactly when its first coordinate equals M-2.

Every internal endpoint's first coordinate is some x_i+offset. Store

\[
H_B(x)=\max_i(x_i+h_i),
\]

where h_i is the largest offset from any endpoint using input coordinate
i, and is omitted if there is no such endpoint. Then

\[
H_{BC}=\max(H_B,H_C\circ F_B).
\]

This is another O(L)-size summary. On a guarded nonnegative input, B
contains a canonical-root encounter if and only if H_B(x)=sum x.
The marker includes section endpoints and excludes the initial state,
so starting at the root does not falsely report time zero.

The weighted first-return identity ensures that the canonical root
cannot occur strictly inside one section excursion. Thus this marker
also excludes hidden physical-sweep returns between section endpoints.

### Powers and random access

Binary powering builds B^R with O(log R) compositions, retaining shared
children. To locate the first root, descend into the left child if its
marker reports a hit. Otherwise add its duration, update the state, and
descend into the right child. The same procedure, using duration
comparisons, locates a requested sweep time. At a leaf, the previously
proved `within_return` formula supplies the physical state.

These costs count integer arithmetic, with operand lengths depending on
log M and the logarithm of the represented duration. They do not bound
the work needed to discover which block is useful.

## 3. Proposed constructor and its full cost

`nested_return_blocks.py` builds dyadic blocks recursively. At each
level it first checks a bounded cache of existing summaries. A summary
whose box contains the current state can be reused exactly. Otherwise it
constructs two half-blocks and composes them. The newly built first half
can already be reused as the second half, so construction genuinely
supports nested repetition instead of requiring every inner phase to be
executed anew.

The budgets count leaf constructions, summary compositions, and guard
checks separately. Guard lookup is linear in the retained cache size.
The audit retains 64 summaries per level, permits 20,000 leaf
constructions, 40,000 compositions, and two million guard checks, and
uses a maximum dyadic level of 160. Exhaustion reports the exact partial
state and elapsed sweeps; it never reports a guessed period.

The maximum requested level is not evidence that the constructor found
deeply reusable structure. The largest block actually reused is reported
separately, and usage statistics truncate a cached block if the first root
appears before its end.

## 4. Experiments

[Raw audit: 48 records](results/nested-return-blocks.jsonl).

### Large-mass controls

| Width | Mass | Leaf constructions | Compositions | Largest reused return block |
|---:|---:|---:|---:|---:|
| 12 | 1,000 | 35 | 130 | 1,024 |
| 12 | 10^6 | 55 | 262 | 1,048,576 |
| 12 | 10^12 | 55 | 421 | 549,755,813,888 |
| 12 | 10^30 | 55 | 899 | 633,825,300,114,114,700,748,351,602,688 |

All four primitive periods and midpoint states agree with the independent
guarded-ray accelerator. The width-12, mass-10^12 run uses 6,968 guard
checks. These finite experiments do not prove that all masses share this
construction cost or that another width does.

Widths 15 at masses 1,000 and 10^6, and width 16 at mass 10^6 still hit
the guard-check budget. They do skip many returns, but none supplies a
completed period in this audit.

### Original mass=width instances

Of 41 canonical widths (3 through 40, then 44, 50, 64), 35 complete and
six hit the guard-check budget. Every completed period and midpoint
agrees with the independent counter.

| Width | Status | Section returns reached | Leaves | Compositions | Largest reused block |
|---:|---|---:|---:|---:|---:|
| 31 | Work limit | 15,800 | 15,772 | 15,791 | 1 |
| 33 | Exact | 8,736 | 8,717 | 8,728 | 1 |
| 35 | Work limit | 15,796 | 15,788 | 15,787 | 1 |
| 50 | Work limit | 15,801 | 15,780 | 15,791 | 1 |

The many failed guard checks make this constructor slower than direct
weighted execution here. Increasing cache depth or search effort does
not address the following obstruction.

To distinguish a failed constructor from merely an insufficient initial
budget, we then completed widths 31, 35, and 50 with budgets of 150,000
leaves, 200,000 compositions, and 25 million guard checks.
[Complete-run records](results/nested-return-canonical-complete.jsonl):

| Width | Exact sweep period | Section returns | Leaves | Compositions | Guard checks |
|---:|---:|---:|---:|---:|---:|
| 31 | 115,318 | 27,552 | 27,507 | 27,540 | 3,502,048 |
| 35 | 201,661 | 48,160 | 48,137 | 48,149 | 6,138,804 |
| 50 | 439,822 | 104,832 | 104,786 | 104,819 | 13,389,384 |

All three completed runs agree with the independent weighted counter,
including midpoint states. Their physical pulse counts are respectively
115,288, 201,627, and 439,773. The largest reused block in each entire lap
still has exactly one section return. Recorded construction times are
about 5.2, 10.1, and 28.0 seconds on this machine; the operation counts
explain the absence of useful compression independently of timing.

## 5. Why fixed guards still fail with arbitrary nesting

Each reused leaf fixes its Q branch label. Nonsaturated leaves also fix
u, so their physical sweep lengths and all reset branches are fixed.
Saturated leaves allow u to vary, but a primitive canonical lap visits
at most L-1 saturated section states.

The [separate proof](arithmetic-grammar-obstruction.md) combines this
sparsity with itinerary separation. A grammar built from these labels,
even with arbitrary nesting, requires

\[
\Omega(p_L/L^2)-O(L)
\]

binary composition rules. The present constructor is precisely such a
grammar. Its affine-permutation maps, duration formulas, and compact root
markers do not change the sequence of labels represented by a node.

This rules out the proposed constructor as a way to compress an
exponential-period canonical family to subexponential work. It does not
assert that such a period-growth family has been proved, nor does it rule
out a block that chooses different internal branches arithmetically.

## 6. A branch-changing modular rule, rejected for its domain

There is a concrete modular identity within Q. For dimension d>=4, take

\[
y=(0,\ldots,0,a,S-a),\qquad1\le a\le S.
\]

Since u=c=0, Q executes two suffix sweeps with no injection. All earlier
zeros remain zero, so the only active suffix gate is applied twice.
For that gate, on the active pair a>=1,

\[
G^r(a,S-a)
=\left(1+((a-1-r)\bmod S),\ S-1-((a-1-r)\bmod S)\right).
\]

Consequently Q^t is given by the same formula with r=2t, its duration is
2t, and its primitive section period is S/gcd(S,2). This loop crosses
the a=1 reset and genuinely changes its internal gate branches. The
function `modular_face_power` evaluates it using one remainder operation.

However, decoding any such state begins with (2,0,0). Its first three
coordinates sum to 2, violating the canonical Catalan requirement that
they sum to at least 3. The entire invariant face is therefore absent
from every canonical orbit. In particular it is unavailable at canonical
widths 31, 35, and 50. No admissible embedding of a comparable modular
counter has been proved here.

This illustrates the extra requirement on a successor: merely introducing
an if/else node does not yield a fast repeated block. Without an arithmetic
rule such as the modular identity, evaluating the repeated conditional
program still chooses and executes its branches one iteration at a time.

## Verification

The focused suite passes 47 tests. It checks:

- leaf guards on 7,040 additional inputs, including masses different from
  the discovery samples;
- composition, guards, durations, root markers, and random access against
  literal Q returns and physical sweeps;
- powers of 10^60-scale length and first-root truncation inside a much
  larger cached block;
- canonical periods and midpoint states through width 30;
- four large-mass controls against the independent accelerator;
- every budget type against exact partial execution;
- modular wraps against literal Q iterations and the Catalan-domain
  failure, including section dimensions corresponding to widths 31,35,50.

```sh
.venv/bin/python -m pytest -q test_nested_return_blocks.py
.venv/bin/python nested_return_blocks.py
.venv/bin/python nested_return_blocks.py --complete-canonical --output results/nested-return-canonical-complete.jsonl
```

No claim of a faster canonical counting algorithm follows from this work.
