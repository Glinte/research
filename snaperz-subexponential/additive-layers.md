# Reusing the result of an addition in a later equation

Suppose three words have short binary concatenation grammars.
We can use [addition](additive-history.md) to synchronize
three projections whose sum is zero. What if the next three
projections sum to an arbitrary **function of that joint
answer**? Simply adjoining the answer to an input can destroy
compression. The following extension lets us use the answer
directly.

## Statement

Let the three input words have equal length and grammars of
size at most g each, with \(g\ge2\). Read each letter as a
list of b rational vectors. The number b of layers is fixed.
There is no bound on vector dimension. Write the three
projections in layer i as \(A_i,B_i,C_i\). Suppose
\[
             A_i(t)+B_i(t)+C_i(t)=f_i(V_{i-1}(t)),
\]
where \(V_{i-1}\) contains all three projections through layer
\(i-1\). Take \(f_1=0\). The functions may be arbitrary.
We can also include in V a fixed number of running totals
of functions of the projections already recovered. Each
running total is a rational vector with at most g distinct
values. Use either \(T(t+1)-T(t)=F(V(t))\) or
\(T(t)-T(t-1)=F(V(t))\) for the projections V recovered
by that stage.

**Theorem.** The joint word of all the projections and
running totals has at most \(\operatorname{poly}_b(g)k\)
different factors of length k. The exponent may also depend
on the fixed number of totals.

This is a size theorem on true words. Only the displayed
projections are in the conclusion. Unused information in an
input letter need not compress jointly with the other words.
The [multiple discharge application](rank-multiple.md) uses
three layers to place some unobserved one-tick episodes.

## A phase argument for one layer

We spell out the parts of the [addition proof](additive-history.md#templates-and-relative-shifts)
needed for iteration. On three fixed templates consider a
set of relative translations \((d,e)\), including \((0,0)\),
giving
\[
              A(t)+B(t+d)+C(t+e)=0.
\]
Use any input as origin. All translation differences are
bounded by \(2H\) in each pair of coordinates. The equations
hold on a common interval containing the targets with
margins much larger than H. A constant number of margins of
size \(O(H)\) can be discarded. We need the following
repetition property with parameter D.

* For any scalar constant-coefficient linear recurrence
  of order \(1\le r\le 8H\) with
  nonzero extreme coefficients satisfied by one of the
  templates on the interior, at most Dr different r-words
  occur there.

The interior in this property can be any of the successive
common intervals used below, all of length much greater than
\(DH\). In the first layer take \(D=g\) by the grammar
seam count. Later we prove the property only for lengths
that are recurrence orders.

If there are at most two relative translations, or if one
pair of inputs has constant relative translation, we can
count the final targets immediately. Two input substrings
then have only \(O(H)\) possible pairs of starts. They
determine all three words of projections one layer at a
time, with at most g choices per total for its initial
value. This argument uses the original inputs, even if a
later equation has been adjusted.

Otherwise the following hold.

1. On the common interior the templates extend to periodic
   sequences satisfying all the translation equations.
2. There is a partition into \(\operatorname{poly}(D)\)
   classes. After recentering on any member of a class
   there are moduli \(p_{AB},p_{AC},p_{BC}\) dividing every
   displacement of the indicated pair. If a pair now has
   constant displacement use the preceding shortcut. In
   the remaining classes put \(u=\max p_{ij}\), so
   \(u\le2H\). The three sequences have a common period P
   at most \(4D^2u\). Each endpoint of a pair attaining u
   has primitive period divisible by u.
3. All aligned triples in a class are translations of one
   common periodic triple. If we insist on measuring t in
   the coordinates of **one specified endpoint of the
   maximizing pair**, there are at most \(4D^2\) possible
   triples as functions of t.

For 1, use the [two-shift elimination](additive-history.md#all-remaining-templates-are-locally-periodic)
componentwise. Its nonzero Laurent polynomial has exponent
spread at most \(8H\) and vanishes at 1. Extend by the
resulting recurrence in both directions. Repetition of an
r-word within \(Dr+1\) starts gives a period at most Dr,
since a recurrence determines its entire extension from
r consecutive letters. This also applies to any shorter
recurrence on that extension.

For 2, the [frequency split argument](additive-history.md#bounding-the-number-of-phase-choices)
uses precisely that last estimate. It works for rational
vectors by projecting to a scalar with a rational linear
functional preserving every nonzero Fourier coefficient of
the three extensions. There are finitely many coefficients
and a finite union of proper linear subspaces cannot cover
the rational choices. The recurrence and repetition
estimates apply to the vectors themselves. In particular
a recurrence obtained by partitioning frequencies holds
on the vectors since no frequency was lost.

After the splits, the moduli are the least common multiples
of orders of the shared frequencies for each pair, counting
triple frequencies in all pairs. The primitive period of
each input is the lcm of its two incident moduli. It has a
recurrence of order at most their sum. The two primitive
periods incident to u therefore divide the common period
and are each multiples of u of size at most \(2Du\).
Their lcm P works for all three.

For 3, use the [simultaneous congruences](additive-history.md#counting-the-remaining-phases)
to put the three readings at one common translate. For
example, with A fixed choose a translation zero modulo
\(p_{AB},p_{AC}\) and d modulo \(p_{BC}\). The divisibilities
in 2 guarantee compatibility. If A is the specified
endpoint then its primitive period divides this translation
and is at least u. This leaves at most \(P/u\) translates
modulo P.


## Passing to the next equation

Keep all coordinates from the homogeneous equations already
used. At each new layer we will subtract its right side
from just one input. Call this the correction on that input.
Thus a prefix of each adjusted vector is exactly the adjusted
vector of any earlier stage.

After applying 1–3 to the current adjusted vectors, choose
one of the two indicated endpoints. Refine the class by the
aligned triple in that endpoint's coordinates. The original
projections so far are recovered in layer order. At the
first layer they are unchanged. Whenever a total is needed,
choose its value at a common interior position, then
integrate its differences both ways. This costs at most g
choices. The differences are P-periodic, so the total is
also P-periodic on the interior. Otherwise a nonzero change
per period gives more than g values in \(g+1\) full periods.
We leave that much room. Now add back the correction for
the next previously processed layer, which is a function
of the recovered data and is therefore P-periodic too.
This proves by induction that we can refine into polynomially
many classes on each of which the next right side is a
**single P-periodic template** in the chosen coordinates.

Append the new projections, subtracting this template on
the chosen input. We now have homogeneous sums on all
coordinates for all retained starts. In particular we have
not required a global grammar for an input paired with the
correction.

Here is why the repetition property persists. Fix any one
input and any recurrence of order r on its new adjusted
vector. The same recurrence holds on every prefix of its
coordinates. There are at most gr original length-r blocks.
Starting from one such block, restore its adjusted block
in chronological order of the corrections on this input.

Just before each correction, equal adjusted r-blocks force
the corresponding **old adjusted input** to agree under
translation throughout its periodic extension. Indeed the
new recurrence holds on that prefix on the common interior.
It holds on the old extension as well since the interior
contains a full old period plus r positions. Thus equality
of r successive letters suffices. The two starts agree
modulo the old primitive period of this input. It was an
endpoint of the maximizing pair when the correction was
installed. Consequently the correction, of period P at
that step, has at most \(4D_{\rm old}^2\) possible phases
on the block. Appending it costs only that factor. Repeating
this for all earlier corrections proves the property with
\[
           D_{\rm new}=g\prod_{\rm earlier\ stages}
                                (4D_{\rm old}^2).
\]
Using factors even for unmodified inputs only enlarges the
bound. This is polynomial for a fixed number of layers.
At the final stage the same refinement by phases and
initial totals recovers all original outputs. Each class
then contains at most \(O(H)\) targets by the choice of
start at the specified endpoint.

## Margins and counts

For clarity take \(D_*\) to be the largest of the preceding
recursive bounds, and
\[
         H=\left\lfloor
             k/(10^5(b+1)(g+1)D_*^2)
           \right\rfloor .
\]
When H is zero, multiplying the three individual factor
counts and the choices for the initial totals suffices.
Otherwise ignore the \(O(k)\) boundary starts lacking a
margin k on both sides. Use the grammar seams and bins of
H starts as in the [template proof](additive-history.md#templates-and-relative-shifts).
There are at most \(O((gk/H)^3)\) groups. Within each
group, changing the reference occurrence moves each input
origin by less than H. Pairwise changes in displacement
are less than \(2H\).

One may discard \(100H\) ticks at each end per stage for
recentering, taking the common interval, the shifted
equations and the recurrence extension. In detail the
equations in the coordinates of any one input lose at
most \(4H\) at either end, elimination translates them by
at most \(2H\), and all recurrence arguments have offsets
at most \(8H\) after shifting to the first argument.
Recenterings of the three origins and restriction to their
overlap cost at most another \(4H\). The remaining common
interval always contains the central targets, has length at
least k and leaves room for \(D_*r+1\) starts, a period plus
r letters and \(g+1\) complete periods since
\(P\le8D_*^2H\). This verifies the uses of interior margins.
The number of refinements is polynomial in g at each of a
fixed number of stages. Summing proves the theorem.

