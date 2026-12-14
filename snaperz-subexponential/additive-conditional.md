# A final addition with coefficients chosen after alignment

In the [layered addition bound](additive-layers.md), three
separately compressed words determine some jointly compressed
data V by addition. We can retain **an extra field of one
input** if it is the sum of functions of the two others
conditional on V. This permits dropping a field of an input
at positions chosen by the other two. We will apply it to
a pile count needed only when a sender discharges twice or
more.

## Statement

Let A, B and C be equal-length words with binary concatenation
grammars of size at most \(g\ge2\) each. Let V be the joint
projections and running totals of any fixed number of layers
as in the [layer theorem](additive-layers.md#statement).
Suppose pointwise
\[
             X(A_t)=F(B_t,V_t)+G(C_t,V_t)
\]
for arbitrary functions with values in a rational vector
space of finite dimension. Then \((V_t,X(A_t))\) has at most
\(\operatorname{poly}(g)k\) different factors of length k.
The exponent may depend on the numbers of layers and totals.

In particular either function may use a coordinate of V
to decide whether its input contributes anything. The result
concerns only the displayed output. There is no assertion about
unused fields of the input letters.

## Proof

Use the [template proof](additive-layers.md#a-phase-argument-for-one-layer)
with one extra stage. Recall that for length k it groups
occurrences into polynomially many triples of templates.
In each template there are at most H starts in a bin.
The [margin calculation](additive-layers.md#margins-and-counts)
covers the extra stage and handles \(H=0\) and starts near
the ends.

Whenever the argument stops with one pair at fixed relative
translation, that pair has \(O(H)\) possible pairs of starts.
Any two original input factors determine V in layer order
with at most g choices per initial total. They determine
X as well, directly if A is among them, otherwise by the
new equation. The same shortcut works for at most two
relative translations.

In the other cases apply the phase argument through the
last ordinary layer. In each remaining class let D be the
repetition parameter at that layer and u the maximum of
its three pair moduli. We use these consequences of that
argument.

* There is a common period \(P\le4D^2u\) of the aligned
  old projections on the common interior.
* At either endpoint of a pair attaining u the old adjusted
  input has primitive period divisible by u. In that input's
  coordinates the aligned old triple has at most \(4D^2\)
  possible phases. Recover all of V in those coordinates
  by undoing earlier corrections and choosing the initial
  totals. This leaves polynomially many possibilities,
  all P-periodic. A nonzero drift of a total per period
  would give too many distinct values.

If A is such an endpoint, refine by V in its coordinates
and stop. The start in A now specifies both V and X, with
at most H choices. This step is the reason for asking only
for X.

Otherwise B and C are the two endpoints. Refine by V in
**both** coordinate systems. This costs at most the product
of the two polynomial bounds. Keep the old adjusted vectors
and append one coordinate block to each. In A append
\(-X(A_t)\). In B append \(F(B_t,V_t)\) with V fixed in B's
coordinates, and likewise append \(G(C_t,V_t)\) in C.
These are three fixed templates. The new vectors sum to zero
at every retained alignment.

For the last phase argument the adjusted vectors must still
have the repetition property. Consider a recurrence of order
\(1\le r\le8H\) satisfied on the common interior by an
augmented vector. As in the
[proof for ordinary corrections](additive-layers.md#passing-to-the-next-equation),
an original input r-block specifies its old adjusted r-block
up to the polynomial factors for the previous corrections.
The recurrence holds on the old prefix as well. In B or C
equal old adjusted r-blocks determine the same phase modulo
the old primitive period by extending that recurrence in
both directions. The interior contains at least one full
old period plus r positions. Thus the V block to be used in
the new function has at most \(P/u\le4D^2\) possibilities.
The original block and that V block suffice, even for an
arbitrary function. In A there is no extra cost. This is
precisely the repetition estimate for one further layer.

The final homogeneous sum now admits the same phase argument.
Its joint adjusted vectors give the old data and X, using
the bounded choices of totals as before. Together with the
early stops this gives \(\operatorname{poly}(g)k\) factors.
