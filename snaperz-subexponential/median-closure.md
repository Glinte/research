# Median closure and the scheduled sweep force every Catalan state

**Theorem.** Suppose a set S of Catalan states of width n contains
the root and is closed under the ordinary scheduled sweep A and under
the [graph median](rank-geometry.md) of any three members. Then S=C_n.

This is stronger than the immediate convexity argument. A geodesically
convex invariant set would contain every intermediate gate result
of each sweep, since each sweep is shortest. It would therefore be
closed under H_1, then H_2 by invertibility of H_1, and so on. The
individual gates connect every state to all ones. Median closure
alone does not require either intermediate sweep states or all
shortest paths. The proof below never assumes independent gates.

**Counting consequence.** Allow arbitrary constraints on one or two
binary label indicators each, anywhere in the exponential family
from [the distance theorem](rank-geometry.md). Also allow auxiliary
Boolean variables under the same constraints, accepting if they
have a satisfying assignment. If the accepted Catalan states contain
the root and are forward invariant under A, they accept every
Catalan state.

Indeed take satisfying extensions of three accepted states and use
coordinatewise majority including the auxiliary variables. Each pair
of majority bits occurs together in at least one of the three inputs.
Every constraint is preserved and the resulting label set is exactly
the graph median. This includes any 2-CNF formula on these variables.
It is an information obstruction, independent of formula size, number
of tests, or constructor. It applies to the invariant accepted set.
It does not cover filters that accept the orbit while also admitting
false positives that later leave the set, or constraints on arbitrary
other coordinates.

## 1. Induction on the head and first positive run

At n=1 the claim is immediate. Otherwise let l be the length of the
initial positive run of x, and set

    W(x) = x_0 + l - 1.

Then 2<=W<=n. Equality W=n forces all positive cells after the head
to be ones and everything after that run to be zero. These states
are precisely the root expansion, so lie in S.

Each state belongs to a [column](boundary-word-induction.md) with
peak X=(M,0,z), where M=W(x). For a direct proof, while l>1 apply
I, the inverse sweep. The head increases by one and the initial run
shortens by one. Indeed the last positive cell of the run passes
its excess to the following zero (or is a terminal singleton).
Each preceding positive then takes a unit from the next, leaving
a zero only at the end of the run. Thus after l-1 steps the head
is M and the second cell is zero. Membership in S holds throughout
a full cycle or nowhere, since A is a finite permutation.

Suppose M<n is **maximal** among the missing states. Use a missing
peak X. Its first further nonzero cell has index c+1, with

    1<=c<=M-1.

Indeed the prefix of width M+1 needs more than M particles. The
first c sweeps move units through the empty gap. The remote suffix
keeps a positive head until the injected singleton pulls it on the
c-th step. Thus with H=M-c, some b>=1 and some tail v,

    x = A^c X = (H, 1^(c-1), b+1, 0, v).

This is the only missing state needed for the contradiction.

## 2. Three witnesses from higher columns

Write j=M+b. Define

    x_plus  = (H+1, 1^(c-1), b, 0, v),
    x_minus = (H,   1^(c-1), b, 1, v),
    Z       = (j, 0^(c+1), A^c v),
    y       = I^c Z = (U_c, H+b, 0, v),

where U_0 is empty and U_(t+1)=I(U_t||1). The last equality is the
ordinary [inverse ramp](canonical-loop-markers.md).

Both x_plus and x_minus are Catalan. The former moves one unit left
to the head, the latter moves one into the first zero, keeping the
prefix inequality since b>=1. Z is Catalan as well. Up through the
zero gap it has mass j>=c+2. Its remaining suffix satisfies the
suffix-capacity inequalities since v does, and each gate preserves
them. Explicitly, a nonzero transfer to the right only occurs from
a cell of mass at least two, so the receiving suffix had slack.

Now W(x_plus)=M+1, W(x_minus)>=M+1 and W(Z)=j>M. All three are in
S by maximality, and so is y. We claim

    median(x_plus,x_minus,y) = x.                          (1)

## 3. Checking every label of (1)

Use one-based particle ranks. The depths of x start with the ramp
0 through H-1. The next c values are H-1 at ranks H+1 through M.
They are followed by H,H+1,...,H+b-1 ending at j. The next depth,
if present, is strictly lower since the first gap follows this pile.

- x_plus raises the plateau at ranks H+1 through M from H-1 to H.
  It adds exactly one label at each such rank, starting at H and
  staying at H through rank M. All earlier labels start at most H-1,
  so none of their running minima changes.
- x_minus lowers just the depth at j by one. It removes exactly the
  label there starting at H+b-1, since earlier depths are smaller.
- In y, the depth at M is H-1 because ranks c+1 through j all
  occupy site c. Therefore none of the labels added by x_plus is
  present. The depth at j and the entire remaining tail coincide
  with x, so the label removed by x_minus is present.

These are the only disagreements between the first two witnesses.
Label majority gives (1), contradicting that x is missing. This
proves the theorem.

The proof also bounds closure depth. Begin with the root expansion
and in each stage take signed shifts by up to n ordinary sweeps,
then medians, then signed shifts by up to n ordinary sweeps again. Each stage
suffices for one more value of M in decreasing order, since y can
be obtained by first shifting Z back c steps, and the missing peak
and its whole column are within n more steps of x. The depth
bound gives no small enumeration, since the final set has Catalan
size.

`median_step` in [rank_geometry.py](rank_geometry.py) constructs
the witnesses. Run `python -m unittest test_rank_geometry` to check
the descending step on every nonroot peak through width ten, as
well as the column heights and coverage counts.
