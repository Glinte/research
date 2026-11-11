# The first prefix/tail clocks and the next unresolved interaction

Use the explicit 36-cell X and 24-cell Y from the
[witness reduction](terminal-three-erasure.md). A capped literal
continuation now gives

    H(X)=237197,    H(Y)=2555,
    first positive terminal time of X = 227259.          (1)

The input X is not on the width-36 canonical orbit. That orbit has
period 37586 and contains a terminal-one state, whereas X has no such
visit in its first 227258 positive sweeps. This rules out the proposed
same-width canonical identification. It does not rule out X occurring
as an auxiliary job inside a larger canonical computation; no such
entrance is established here.

These are exact computations from explicit fixed inputs, with all work
charged. They are not a faster method for computing arbitrary clocks.

## 1. One tail erases before the prefix can interact with it

The quiet-prefix product identity applies through time 2555 because
that time is smaller than X's first terminal visit. The boundary gate
therefore remains idle while Y erases, giving

    G^2555(X||Y) = A^2555 X = G^2555 X.

Both trajectories remain nonempty and coincide at the same elapsed
time, so H(X||Y)=H(X)=237197. Substituting this and (1) into the
previous all-width reduction proves

    H(x_n)=n+247185,    95<=n<=190.                     (2)

The displayed interval contains the two cases
floor((n+1)/48)=2 and 3. It does not assert a uniform 96-width plateau
law for all later widths. In particular, distinct endpoints at the
earlier checkpoint did not imply distinct eventual erasure clocks.

## 2. The next two tails coalesce, but leave a larger job

Literal gates also give the exact common endpoint

    G^6324(Y^2) = G^6324(Y^3) = Z,

where

    Z=(3,0,0,2,6,0,1,2,0,0,0,0,5,0,1,0,0,0,
       0,0,1,2,1,0,3,1,0,4,1,1,2,0,0,0,0,0).

The prefix X is still quiet throughout this interval, so both
X||Y^2 and X||Y^3 reach

    W = A^6324(X) || Z                                  (3)

at time 6324. This 72-cell word is stored explicitly in the
[audit](results/terminal-three-residual.json). Hence

    G^(n+16312)(x_n)=W,    191<=n<=286,
    H(x_n)=n+16312+H(W)    on the same interval.          (4)

The clock H(W) is not computed. The isolated Z has no terminal visit
in the next 1,000,000 sweeps, but this finite check neither proves that
Z is silent forever nor establishes its erodibility. W is erodible
because it is a reached erasure state of the proved witness family.
Erasing the isolated tail and evolving it with an interacting prefix
must not be identified once the quiet-prefix interval ends.

## 3. The long prefix wait is itself a smaller foreign-orbit job

The balanced split of X is

    X = U || (2,2,0,0),    |U|=32.

The four-cell suffix has a silent three-cycle. Fresh ordinary traversal
of U gives primitive period 409369, 2980 terminal-one visits, and first
positive terminal time 227250. It never visits its same-width root.
Thus the product split stays independent through time 227249; the
first interaction occurs on the next sweep. X then reaches its first
terminal-one state nine sweeps later, at 227259.

At time 227294 the erasure of X has removed twelve coordinates and
equals A_24^4(D_3), where D_3 is the earlier 24-cell pair block. Since
H(D_3)=9907 and no deletion occurs during its first four sweeps, its
remaining clock is 9903. This checks the total independently:

    227294 + 9903 = 237197.

The standalone Y has ordinary period 36592, 2816 terminal visits, and
never reaches its same-width root. These are useful identifications,
but neither small foreign cycle is supplied as a free clock oracle.
The same-width canonical connection was unsuccessful, and searching
more phases would not by itself reduce the construction cost.

## 4. Research consequence

The previously unknown fixed X clock is now resolved and the next
interaction is explicit. The surviving problem is not just choosing
the right multiple of a smaller period: the remaining Z boundary
event is unknown, and the prefix begins interacting before it has
erased independently. A further shortcut must preserve that interaction.

The accompanying [dyadic spatial-period theorem](unary-dyadic-periods.md)
explains a structure shared by all fixed-time repeated-block certificates.
It is a theorem about varying the number of input copies at a fixed
time, and remains compatible with these irregular first-erasure clocks.
It does not justify extrapolating an indefinitely iterable pairing rule.

The new tests use independent tuple gates for both merges and check
first-empty times, the exact canonical exclusion, and the silent suffix.
The audit also reproduces the original witness clocks at widths 95 and
190, and both endpoints in (4) at widths 191 and 286. All literal work
and source hashes are retained. The canonical subexponential counting
goal remains open.

The audit charges 2,022,653 erasure sweeps and 74,075,948 gates, plus
492,433 ordinary sweeps and 15,158,431 gates. This includes the complete
small-orbit identifications, repeated independent endpoint controls,
and the explicit million-step quiet cap. Constructing the witness
inputs through width 286 uses another 40,660 inverse gates. These
costs must not be omitted when using the results as future fixtures.
