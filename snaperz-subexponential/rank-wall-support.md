# Adaptive support queries beside an arbitrary moving wall

Keep an internal rank Y of a width-n trajectory. Choose either the
m particles strictly to its left or the m particles strictly to its
right. On this page read **both** sides in inverse time, so that
undoing a sweep on either side uses inverse cell gates. Suppose the
positions of Y are known for \(L=n+m\) inverse ticks including the
initial and final rows.

**Reconstruction.** At most L binary queries recover the entire
initial occupancy row of the chosen particles. A query specifies
a site and a time in this interval and asks whether any of these
m particles is there. The sites and times can depend on previous
answers. The [decoder](rank_wall_support.py) uses \(O(nL)\)
operations and \(O(n)\) scratch words.

**Consequence for repetitions.** On a d-periodic interval of Y,
take every complete L-tick window starting at one phase modulo d.
Predict the answers separately at each offset and site, using a
common prediction across these windows. If the **mean number
of wrong answers per window** on one side is \(o(n)\), the
whole history of that side has period \(qd\) for subexponential q.
The predictions can be chosen after observing the run. There is
also a quantitative bound below by mean log loss.

This criterion uses only supports queried by the decoder.
The [ordered response criterion](rank-wall.md) instead compares
occupancy values across repeated phases. Both are sufficient for
[one-mask repetition](rank-repeat.md). No general estimate of
the prediction errors on packed intervals is established here.

## Two inverse operations

Write \(x(t)\) for the chosen occupancy row in inverse time.
In the transition from t to \(t+1\) use the
[two wall constructions](rank-wall.md#why-these-two-orders-work).

* For the left side apply the inverse cell sweep from site
  \(Y(t+1)\) back to site zero. All higher sites are empty.
* For the right side place one extra particle at \(Y(t)\),
  apply the inverse cell sweep on sites \(Y(t)\) through
  \(n-1\), and subtract the added unit at \(Y(t)\). This
  undoes the forward operation with a virtual first rank.

Each operation is injective on its domain. Reversing the full
sequence of rows on either side preserves word periods.

## Decoding

First query all n initial supports. Set each positive site to
one and give it a distinct label for an unknown extra amount
\(u\ge0\). Record the same lower bounds for the initial row.
Under an inverse gate with inputs a,b there are three cases.

| Condition | New left | New right |
|---|---:|---:|
| \(a=0\) | 0 | b |
| \(a>0,\ b=0\) | 1 | \(a-1\) |
| \(a,b>0\) | \(a+1\) | \(b-1\) |

Each labelled value stays a known positive lower bound plus
its own extra, except when the decrement takes the lower
bound to zero. Then the right coordinate is already final,
so ask its output support. A negative answer sets the extra
to zero and removes the label. A positive answer raises the
original site's lower bound by one and the current bound to
one, retaining a label for the remainder. Thus every input
support needed by the next gate is known. The virtual unit at
the leftmost site of the right-side sweep causes no further
query. A labelled value retained there is still positive
after the subtraction, and a label moving right has already
left that coordinate.

If there are c initially positive sites, at most c negative
answers can remove labels. At most \(m-c\) positive answers
can raise their initial lower bounds. This gives at most m
queries beyond the initial n. Once only one label is left,
assign the entire remaining mass to its original site.

## Why one label suffices by time L

Use the [support characteristic](support-history.md#1-differences-move-along-nonmerging-characteristics)
in the presence of the moving wall. Labels surviving an inverse
tick stay at their site or move one site right into a previously
empty cell. They preserve strict order. Indeed at the gate
immediately to the right of a label, the right input is
positive exactly when the original right neighbor was positive.
The earlier inverse gates have preserved that test. At a terminal
site a surviving label stays there.

Suppose two labels survive all L ticks. Follow the left one,
at site i, and write M for the true current mass through i.
It never reaches the terminal site of a sweep since the other
label survives strictly to its right. At a stay its right
neighbor is positive, so the pair gate increases M by one.
At a move the old next cell was empty. Its gate with the site
farther right did nothing, so the mass through the new site
is M. The virtual particle on the right-side calculation is
both added and removed within the counted prefix. Thus \(i+M\)
increases by exactly one on every tick. Its maximum \(n-1+m\)
is smaller than L, a contradiction.

## A bound by prediction errors

Now let Y have period d on times \(0,\ldots,T\). Choose a
phase \(0\le a<d\), and use all complete windows starting at
\(a+rd\) for \(r\ge0\). If none fit, \(T<L+d\) already bounds
the needed multiplier. Otherwise let M be their number and
P the number of different starting rows on the chosen side.
All windows use the same wall positions.

Give each query a predicted probability for a positive answer.
Predictions can depend on the offset, site, wall path and
answers already supplied, using the same rule for every
window. Define the loss on a window by adding
\(-\log_2 p\) for each actual answer of predicted probability
p. Write E for the mean loss across windows. Then
\[
                  P\le 2^{1+E},\qquad
                  q\le 1+\lceil L/d\rceil + 2^{1+E}
\]
for a period \(qd\) of the entire chosen side.

Indeed a starting row determines all the replies and, by
reconstruction, the replies determine the row. The transcript
ends at a leaf of a common binary decision tree. The products
\(p_x\) of predicted probabilities along distinct observed
leaves therefore sum to at most one. Consecutive starts follow
a fixed partial injection given by d ticks. They either all
differ or run around one cycle, so no starting row has
frequency \(f_x>2/P\). By the weighted arithmetic-geometric
mean inequality,
\[
           2^{-E}=\prod_x p_x^{f_x}
             \le\sum_x f_x p_x\le 2/P .
\]
On a cycle injectivity extends the period \(Pd\) in both
directions through the whole interval. With distinct starts
\(T<L+a+Pd\), which gives the displayed bound.

For binary predictions with mean error count e, give an error
probability \(e/L\) on each query when \(0<e<L/2\).
A window asks at most L questions, so
\(E\le L H_2(e/L)\), where \(H_2\) is binary entropy.
Zero errors give zero loss by deterministic prediction.
Hence \(e=o(n)\) implies \(E=o(n)\) and the desired
subexponential multiplier. In particular exponentially many
different rows at a phase require a linear mean number of
mistakes even from the best common prediction by offset and site.

## Literal measurements

The routine named profile in the [decoder](rank_wall_support.py)
uses the empirical positive fraction at each queried offset
and site. It reports total queries, total minority answers
and the mean loss in bits. On rank 23 of the
[silent example](rank-alignment-orbits.md), use 32 laps,
period six, and phase zero in inverse time.

| Side | Windows | Different starts | Queries | Minority answers | Bits per window |
|---|---:|---:|---:|---:|---:|
| Left | 87 | 3 | 4930 | 145 | 4.5915 |
| Right | 88 | 3 | 4107 | 236 | 7.1164 |

The [tests](rank_wall_support_tests.py) replay both sides of
every internal rank on every Catalan input through width eight,
checking exact reconstruction and the query bound. Run them
from the project directory.

    python3 -m unittest rank_wall_support_tests
