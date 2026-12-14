# Can several nested repetitions hit the same tick?

For one copy of a symbol, follow the path to it in a nested
list of repetitions. If it can occur anywhere among \(r_i\)
copies of a word of length \(p_i\) at level i, its possible
locations are
\[
              a+\sum_i p_i x_i,\qquad 0\le x_i<r_i.
\]
To test whether several such expressions can agree, use a
separate variable per repetition and equate all the locations.
A required time range adds at most one more variable, representing
the displacement from its start.

Here is the bound for the [implemented solver](rank_power_box.py).
For D variables, O(D+1) equations and at most B bits per integer,
it finds a common tick or proves absence in
\[
                         2^{O(D^2)}(1+B)^{O(1)}
\]
bit work. All exponents on B are independent of D. The proof
below specializes [Lenstra's integer programming method](https://pub.math.leidenuniv.nl/~lenstrahw/PUBLICATIONS/1983i/art.pdf)
to a box cut by equalities. Only feasibility is needed.

## Reducing equations

Use inclusive bounds \([0,b_i]\). Keep the integer solutions of
the processed equations as \(x=v+\sum_{j=1}^m y_j u_j\), with
an integer origin v, independent integer vectors \(u_j\) and
arbitrary integer coefficients y. Initially use the standard
basis. Substituting into a further equation, make its coefficient
row zero except in one place. For a pair of nonzero entries a,b
put \(g=\gcd(a,b)>0\) and find \(sa+tb=g\) by extended Euclid.
Replace the corresponding columns u,w by
\[
                         su+tw,\qquad (aw-bu)/g .
\]
This change has determinant one. Solve for the last nonzero
coefficient, rejecting a divisibility failure. Absorb the fixed
multiple into v and delete that column. A zero row merely tests
consistency.

## Rounding in each real slice

At a search node first return v if it fits. With no remaining
columns there is no other choice. Otherwise intersect the real
affine space of the parametrization with the box. Find all
vertices by making m independent coordinate bounds tight,
trying both endpoints. These choices cover every vertex.
If the tight coordinates had smaller rank, a short line
segment through the point in a free direction would fit.
An empty vertex list thus means the bounded slice is empty.

Use the actual coordinate ranges on this slice, obtained at
vertices. For a coordinate of width zero that still varies
on the affine space, impose its exact value as another
equation and recurse. Reject nonintegral values. Ignore
coordinates constant on the affine space in what follows.

Take the center c to be the average of one minimizing and
one maximizing vertex per coordinate, including ties. Divide
each varying coordinate by its width. In this Euclidean metric
every feasible point has distance at most \(\sqrt D\) from c.
Every point in the affine space within \(1/(2D)\) of c fits,
since the two extrema each have weight at least \(1/(2D)\)
in their coordinate. This inner radius is renewed after each
branch, even on slices close to a corner.

Use LLL reduction in this metric with parameter \(3/4\).
Write \(u_i^*\) for the Gram-Schmidt vectors and
\(s_i=\|u_i^*\|^2\). Each coefficient on an earlier star is
reduced to absolute value at most \(1/2\) by subtracting
integer multiples in reverse order. Swap consecutive columns
when \(s_i+\mu_{i,i-1}^2s_{i-1}<3s_{i-1}/4\), then redo
the affected reductions. Thus at completion
\(s_i\ge s_{i-1}/2\).

Round c to a lattice point by choosing the last coefficient
nearest to the projection of \(c-v\) on the last star, in
units of the star. Subtract the chosen multiple of the
**original reduced column**, and continue in reverse order.
The squared error is at most \(\sum_i s_i/4\) by orthogonality.
If the result fails to fit, some \(s_i>1/D^3\), hence
\(s_m>2^{-D}/D^3\). All feasible last coefficients t satisfy
\[
        (t-\langle c-v,u_m^*\rangle/s_m)^2 s_m\le D.
\]
Enumerate just these integers, fix each in turn and recurse.
The projection uses this single coefficient because the earlier
columns are orthogonal to the last star. There are at most
\(1+2D^2 2^{D/2}\) branches.

## Bit costs

For clarity, let B' bound the bit lengths on entry to a node,
including the current origin and columns. Vertex enumeration
takes at most \(3^D\) linear systems. Rational elimination has
bit lengths \(\operatorname{poly}(D)(1+B')\) by the minor
formulas, as do the extrema, center and diagonal weights.
Use only the selected vertices in the average.

To see the reduction cost, multiply the metric by a common
denominator for this argument. All prefix Gram determinants
are positive integers. Their product starts with
\(\operatorname{poly}(D)(1+B')\) bits by the determinant
expansion. Size reduction preserves them and each swap reduces
one by a factor less than \(3/4\) while preserving the others.
This bounds the number of passes. The squared star lengths
are ratios of consecutive determinants and hence lie between
the reciprocal of the initial product and the product. A
fully size-reduced vector has squared length at most D times
that product. Thus every column entering a pass has controlled
length, being either an input or a previously reduced vector.
During the at most D subtractions its length plus one grows
by at most a factor polynomial in D and that product per
subtraction, by the projection formula. This bounds all
integer column bit lengths by \(\operatorname{poly}(D)(1+B')\).
The rational projections also have this bound by Gram minors.
The same reasoning applies to nearest-plane rounding and the
branch coefficients.

Each equation elimination uses at most D Euclidean updates.
The pivot coefficient is a gcd of original row entries, so
the bit lengths of the column combinations grow additively
by \(O(D(1+B'))\) per update. Consequently at each descent
and each initial equation the bit bound increases by at most
a factor polynomial in \(2+D\). There are \(O(D+1)\) such
steps on any path. This gives \(2^{O(D\log(2+D))}(1+B)\)
bits per integer, absorbed by the tree bound of \(2^{O(D^2)}\).
The [tests](test_rank_power_box.py) include a unique intersection
of three long clocks and the instance missing it by one.
