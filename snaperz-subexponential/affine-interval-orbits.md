# Polynomial orbit sums with piecewise affine weights

The interval-pairing counter now supports integer-vector weights that
are affine on each input interval. It computes compressed orbit sums,
or the sum on a specified orbit, in polynomial work in the pairing count,
weight-description size, coefficient bit lengths and binary interval
length. It never enumerates the interval or an orbit.

This supplies the weight operation used by the completed
[six-cell interval counter](six-cell-interval-counter.md). The present
theorem does not itself give a growing-width Snaperz counter.

Implementation: [affine_interval_orbits.py](affine_interval_orbits.py).

The subsequent [polynomial-weight extension](polynomial-interval-orbits.md)
preserves the same piece bound and pairing schedule while allowing any
explicitly supplied dense polynomial degree. Affine callers retain their
original interface; both implementations share the pairing engine.

## 1. Source algorithm and the extension

Agol, Hass and Thurston prove polynomial-time orbit counting for explicitly
given interval isometries, and a weighted version for piecewise constant
weights ([primary paper, Sections 4 and 6](https://arxiv.org/pdf/math/0205057)).
The implementation follows their pairing operations and extends the weight
transfer. It does not claim their theorem already covers affine weights.

Let the integer interval be [1,N]. A pairing identifies equal-length
subintervals by translation or reflection. Initial weights have d integer
coordinates and are specified on m intervals as

    w(x)=alpha*x+beta.

The desired value of an orbit is the sum of w over its distinct points.
Output intervals represent consecutive internal orbit labels, with an
affine weight vector at each label. These labels need not be original
input points. Thus even N distinct singleton orbits have a short output
when their weights are given by one affine formula.

## 2. Exact transfer through a periodic pairing

The only additional calculation needed is to fold a weighted interval
[l,r] onto representatives x in [a,a+t-1] by congruence modulo t. Set

    k0=ceil((l-x)/t),  k1=floor((r-x)/t),
    q=max(0,k1-k0+1).

For q>0 its contribution is exactly

    q*(alpha*x+beta) + alpha*t*q*(k0+k1)/2.             (1)

This is the sum of an arithmetic progression, componentwise. The final
division is exact. Across the representative interval, k0 and k1 change
only at the residue cuts of l and r+1. On each resulting integer interval,
q,k0,k1 are constant, so (1) is affine in x. Three pieces suffice for
one source interval, regardless of its length or number of repetitions.

The crucial bound concerns a *contiguous list* of source intervals. Their
adjacent endpoints are shared. For n source pieces, only their n+1
endpoints can produce residue cuts; there are not two independent cuts
per piece. Overlay their affine contributions by sorting the cuts and
adding coefficient changes, without visiting any representative point.

**Transfer bound.** Transferring a pairing's range weights to its smaller
representatives, and setting the range weights to zero, increases the
number of affine pieces in the full live weight function by at most four.

For a translation or reflection with disjoint domain and range, interior
source cuts are removed and transported to the domain; only boundary
cuts can be new. For an overlapping translation, fold onto [a,c-1], where
t=c-a. Every interior source cut is removed and can introduce at most
one residue cut. The source endpoints and the destination boundaries
contribute at most four additional cuts in total. Existing cuts in the
destination can only lower this upper bound. This proves the bound for
affine coefficients just as a cut-count statement; it does not depend
on weights being constant. The implementation checks it on every transfer.

All transfers preserve orbit sums: each removed point contributes exactly
once to a smaller point in the same orbit. Translations and reflections
recoordinate an affine function directly. Formula (1) handles every
repeated application of an overlapping translation at once.

## 3. Full algorithm and cost

The pairing operations are unchanged by the weights. Their polynomial
termination bound therefore still applies. After s transfers there are
at most m+4s live weight pieces. Contracting static intervals records their
orbit weights and shifts the surviving coordinates, preserving affineness.
The number of recorded output pieces is polynomial as well.

Every fold uses integer divisions and arithmetic-progression sums on
binary integers. With initial coefficient length B, a conservative bound
on coefficient length after s rounds is

    O(B+s*(log(N+1)+log(m+4s+1))).

Indeed one transfer multiplies coefficients by integers of magnitude
polynomial in N and adds polynomially many such terms. This argument also
handles signed weights and singleton pieces whose slope/offset may cancel.
Together with the polynomial round and piece bounds, this proves polynomial
bit complexity in k,m,d,B,log(N+1), where k is the input pairing count.

The code uses a conservative polynomial round ceiling derived from the
source algorithm's complexity decrease. A caller may supply a smaller
operational cap; exhaustion raises an exception rather than returning
partial orbit weights. Reflections, overlapping translations, periodic
gcd mergers, static contractions and maximal transmissions are all included.

## 4. Selecting an orbit without expanding the output

Append a weight coordinate which is one at the requested input point
and zero elsewhere. It adds at most two weight cuts. Exactly one output
orbit has marker one. On each output piece, solve its affine marker
equation for value one; there is no scan through the represented labels.
The other coordinates at that label are the requested orbit sums.

The marked API additionally removes pairings outside a necessary coarse
component. Treat each pairing as an edge joining its domain and range,
and merge edges whose integer intervals overlap. A sorted endpoint pass
and disjoint-set structure find the component containing the marked point.
Any actual orbit path lies in that component. This pruning preserves the
marked orbit only; the unpruned `orbit_sums` API computes the full census.
The marked algorithm repeats this check as pairings shrink. Once no
pairing touches the marked point, its entire orbit weight has accumulated
there and can be returned immediately. Removing other components cannot
change the marked sum; it also cannot increase the pairing complexity.

Two singleton marker coordinates can similarly decide membership in one
orbit. This does not supply time-ordered random access for a generating
permutation, which is not needed to sum complete return clocks.

## 5. Checks

Five tests compare all single pairings on intervals of length at most
twelve and 2000 seeded arbitrary pairing systems against explicit
disjoint-set orbits. They check signed affine sums, cardinalities, marked
selection and periodic folds. A preceding 10000-system probe also passed.

Large controls include a 5001-bit interval with overlapping translation
periods of hundreds of bits, an interval reflection with its fixed midpoint,
and a rotation whose consecutive Fibonacci parameters force a long
Euclidean reduction. The reference answers use gcd, arithmetic-progression
sums and the reflection identity; they do not enumerate these intervals.

```sh
python -m unittest test_affine_interval_orbits -q
```
