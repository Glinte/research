# Fixed-width invertible scores from tests on erodible ramps

Fix **one** width \(n\), any field, any two invertible \(d\times d\)
matrices \(U,V\), and any linear functional \(f\) on matrices. All of
them can depend on \(n\). Score a row by
\[
 P(x)=\prod_i U^{x_i}V,\qquad h(x)=f(P(x)).
\]
Write \(E\) for the [erodible rows](eroding-prefix-invariant.md).
Require both known root colors to vanish, and require the lap to hit
the [section](filtered-power-rank.md) with head at least \(R+1\)
followed by \(R\) zeros. Call the intersection with \(E\) the promise.
One may take \(R=16\), or let \(R\ge0\) grow with width.

**Theorem.** Set \(D=d^2\) and
\[
 B=3+\max(4,R+1)+(2D-1)(D+5).
\]

* If \(n\ge B\), sweep invariance of \(h\) on the promise forces
  \(h=f((UV)^n)\) on **every** Catalan row of width \(n\).
* If \(n=2N\) with \(N\ge B\), it suffices to assume invariance only
  on promised rows in the [two even sectors](defect-front.md) to force
  the same conclusion on **every aligned** Catalan row and every
  promised staggered row. Aligned pairs start at zero and staggered
  pairs start at one after a positive even head. Each pair is
  \((0,\text{even})\) or (odd, odd), with a virtual trailing zero.

In fact the very small class of sweep identities below suffices for
the conclusions on all Catalan or all aligned rows. For fixed \(R\),
even an exact indicator of the packed orbit required only on promised
paired inputs needs \(d=\Omega(n^{1/4})\). [Reflection witnesses](#foreign-rows)
show that the domain contains other cycles.

This strengthens the [uniform score theorem](uniform-invertible-score-obstruction.md)
and the [one-width finite-group theorem](fixed-width-reversible-obstruction.md)
for exact invariance. A reversible deterministic automaton with \(d\)
states and arbitrary scalar output is included via permutation
matrices. Polynomial readouts of degree \(l\) work after replacing \(d\)
by \(\sum_{i=0}^l d^i\), using the direct sum of tensor powers. The
theorem leaves singular matrices, position dependence, general
nonlinear readouts and invariance only on the packed lap open. A
polynomial dimension obstruction by itself does not preclude
subexponential counting.

## The physical tests

Use weight in cells in the ordinary case and in pairs in the paired
case. Write \(b=1,2\) respectively and \(N=n/b\). Use \(W=UV\) and
\[
 T(t,k)=U^t W^k V^t.
\]
At \(t\ge2,\ k\ge1\) this encodes the row
\((t+1,1^{k-1},0^t)=A^{k-1}R_{t+k}\) with \(R_m=(m,0^{m-1})\).
Its sweep is \(T(t-1,k+1)\). We also use formal integer arguments
when doing algebra.

The ordinary direction has a single type
\[
 O(j,s)=T(j,s)\longrightarrow O(j-1,s+1).
\]
In the paired case use two directions, one per input sector
\[
 L(j,s)=T(2j,2s)\longrightarrow R(j,s)=T(2j-1,2s+1),
 \qquad
 R(j,s)\longrightarrow L(j-1,s+1).
\]
Each ramp has weight \(j+s\). Also allow a special test of weight
\(j+1\) in each paired direction, written here as physical rows
\[
 \begin{array}{c|c|c}
 \text{direction}&\text{input}&\text{output}\\ \hline
 L\to R&J(j)=R_1\Vert R_{2j+1}&R_{2j+2}\\
 R\to L&B(j)=R_2\Vert R_{2j}&J(j).
 \end{array}
\]
These follow by the first two gates. The integer subscript on
\(R_m\) denotes a root and the two arguments of \(R(j,s)\) denote
the staggered ramp.

Choose a single direction. Concatenate a first ramp with \(j=3\)
and a tail of at most \(2D-1\) tests of that same direction. Each
tail test uses \(3\le j\le D+3\) and either \(s=1,2\) or an allowed
special. If the total tail weight is \(v\), use \(s=N-3-v\) in the
first ramp. This is at least \(\max(4,R+1)\) since every tail letter
costs at most \(D+5\). Every output block ends in zero, so sweeping
the concatenation sweeps the blocks independently. All paired tests
lie in their indicated sector. At a staggered join the zero at the
end pairs with the next even head.

All these inputs are promised. For erodibility, a root can be
[appended to any erodible prefix](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core).
One can append \(A^h R_\ell\) to \(y\in E\) if \(y\) has at least
\(h\) trailing zeros. Indeed \(I^h y\Vert R_\ell\) is erodible, and
its next \(h\) sweeps act separately. The terminal bit of \(I^i y\)
is zero for \(0\le i<h\), by the unit propagation speed of the
inverse \(I=A^{-1}\). The largest \(h\) in an ordinary tail is one,
in a paired tail four. There are at least three trailing zeros on
ordinary input blocks and at least five on paired blocks. The specials
are two root appends. Finally the initial ramp can run back to its
root independently of the entire tail. Each inverse gate at its right
boundary has left input zero through those steps. That root prefix
certifies the section and the two root colors.

## From bounded tests to arbitrary products

Fix one direction throughout this step. Represent a test by the
triple \((M,M',v)\) of input product, output product and weight.
Multiply corresponding matrices, adding weights. In each direction
the first compensating ramp of weight \(N-v\) has matrix
\(A_0 W^{-bv} B_0\) on the input and the same form with different
constants on the output. The constants stay fixed as the tail varies.

Thus the test equalities say that a linear observation is zero after
reading any word of length at most \(2D-1\) in a space of dimension
\(2D\). In the input copy, start at \(B_0\), use the transitions
\[
 Z\longmapsto W^{-bv}Z M,
\]
and observe \(f(A_0 Z)\). Subtract the corresponding observation
on the output copy. The reachable span stabilizes by length \(2D-1\)
since a step with no increase makes the span invariant. The equality
holds at **all lengths**, with the first ramp interpreted formally.

We may now use any triple whose transition belongs to the unital
algebra of these transitions. In particular we may multiply, invert
and take simultaneous linear combinations of the two matrices at
equal weight. Inversion uses Cayley-Hamilton on an invertible linear
map. All operations remain valid inside arbitrary products.

In each direction the ramp triple at \(s=0\) is now available.
Indeed at fixed \(j\), if \(Y_s\) denotes the triple at \(s\), then
\(Y_1Y_2^{-1}Y_1=Y_0\) by the power formula on both sides. Prepend
\(Y_0^{-1}\) at \(j=3\) to any available product of weight \(N\).
The compensating first ramp is exactly \(Y_0\) on both sides and
cancels it. Consequently
\[
                  f(M)=f(M')\qquad (v=N)                 \tag{1}
\]
for every available triple, without a first ramp left over.

One more rule will be used repeatedly. If both matrices in a family
of weight-one triples are fixed linear images of powers of the
operator \(Z\mapsto U^b Z U^{-b}\), the family satisfies a common
invertible recurrence of order \(D\). The starting matrices and
constant left or right factors can differ. This includes constant
terms by using the identity. Thus \(D\) consecutive indices give
all integer indices. This is a linear span argument at weight one.

## The ordinary conclusion

Put \(w_j=U^j W U^{-j}\) for all integers \(j\). Ratios of triples,
always multiplying the inverse on the **right**, give
\[
 \begin{array}{c|c}
 O(j,1)/O(j,0)& w_j\to w_{j-1}\\
 O(j+1,0)/O(j,0)& w_j\to w_j .
 \end{array}
\]
For the second output use \(O(j-1,1)=O(j,0)\). Both ratios are
available at \(j=3,\dots,D+2\), hence at every integer \(j\) by
the conjugation recurrence. By (1), a product of \(n\) letters
\(w_j\) can have any single index lowered while preserving its
score. Use the identity triples at all other positions.

For a Catalan input, \(P(x)=\prod_i w_{h_i}\), where
\(h_i=\sum_{a=0}^i (x_a-1)\) is the height just after cell \(i\).
The intervening powers of \(U\) telescope and \(h_{n-1}=0\).
All indices can therefore be lowered to zero.

## The paired conclusion

For integers \(j\) write
\[
 a_j=w_{2j},\quad b_j=w_{2j+1},\quad
 P_j=a_j^2,\quad Q_j=b_j^2,\quad C_j=b_j a_j,\quad G_j=a_0 a_j,
 \qquad X_j=U^{2j}V^{2j}.
\]
All four capital letters other than \(X\) have weight one.
Direct multiplication gives
\[
 C_j=X_{j+1}X_j^{-1},\quad L(j,s)=P_j^s X_j,\quad
 R(j,s)=Q_{j-1}^s X_j,\quad J(j)=G_j X_j,\quad B(j)=X_1 X_j.
\]
In each direction take the ratios of the ramp at \((j,1)\), the
ramp at \((j+1,0)\), and the special at \(j\), all divided on the
right by the ramp at \((j,0)\). These give
\[
 \begin{array}{c|c}
 L\to R&R\to L\\ \hline
 P_j\to Q_{j-1} & Q_{j-1}\to P_{j-1}\\
 C_j\to C_j & C_j\to P_j C_{j-1}P_{j-1}^{-1}\\
 G_j\to C_j & C_0\to G_j C_{j-1}P_{j-1}^{-1}.
 \end{array}                                             \tag{2}
\]
Again they hold at every integer index. For the last entry the
leftmost \(a_0\) in \(G_j\) stays outside the conjugation, and the
remaining product is conjugated as a whole.

There is also a triple \(C_0\to P_0\) in the second direction. For
\(j=3\) the zero-parameter staggered ramp gives
\(X_j\to P_{j-1}X_{j-1}\). Multiplying the second row in the right
column of (2) down from \(j-1\) through zero gives the same input
and output \(P_{j-1}X_{j-1}C_{-1}P_{-1}^{-1}\). Divide on the
**left** by the ramp to get the weight-zero triple
\(1\to C_{-1}P_{-1}^{-1}\). Cancel this last factor at \(j=0\)
in the right column's second row.

Write \(F\sim_L F'\) for same-weight words giving equal \(f\) values
inside every left and right context of \(P_i,C_i,G_i\) and their
inverses making total weight \(N\). Define \(\sim_R\) with \(Q_i,C_i\).
These equivalences respect multiplication on both sides and taking
inverses. For example, multiply \(F\sim F'\) on the left by
\(F^{-1}\) and on the right by \((F')^{-1}\).

Both equivalences transfer across (2) in either direction by (1).
Indeed each column covers all its input context generators, and its
outputs generate all target contexts at their proper weights. In
the right column we obtain \(P_j\) directly, then \(C_j\) as the
image of \(Q_{j+1}^{-1} C_{j+1} Q_j\), then \(G_j\) from the last
row by cancellation. Thus for any desired contexts on one side,
choose corresponding contexts on the other and apply (1) twice.

The left column gives \(G_j\sim_L C_j\). The two images of \(C_0\)
give \(G_j C_{j-1}P_{j-1}^{-1}\sim_L P_0\).
Since \(G_0=P_0\) this starts the induction with \(C_0\sim_L P_0\).
If \(C_{j-1}\sim_L P_{j-1}\sim_L P_0\), then \(C_j\sim_L G_j\sim_L P_0\).
Transfer \(C_j\sim_L C_0\) first to \(C_j\sim_R C_0\), then back
to \(P_j C_{j-1}P_{j-1}^{-1}\sim_L P_0\). This gives \(P_j\sim_L P_0\)
and completes the induction.

For an aligned row the two heights at each (odd, odd) pair are both
even, so its contribution is \(a_i a_j=P_i G_i^{-1}G_j\).
A \((0,\text{even})\) pair contributes
\(b_i a_j=C_i G_i^{-1}G_j\). The indices are nonnegative by the
Catalan condition. Each pair reduces to \(P_0\). The value on every
aligned row is \(f(P_0^N)=f(W^n)\). Each promised staggered input
sweeps to an aligned row, finishing the proof.

## Foreign rows

The [reflection](reflection-fixed-points.md) \(H=I D=D A\) here
uses particle retiming \(D\), unrelated to the dimension \(d^2\)
above. Let \(u=A^{a-1} R_{2a}=(a+1,1^{a-1},0^a)\), with \(a\ge2\).
This is fixed by \(H\) since \(D R_m=A^{m-1}R_m\).

For every Catalan suffix \(v\),
\[
             H(u\Vert A^a v)=u\Vert A^a H(v).             \tag{3}
\]
The prefix \(u\) has terminal zero through inverse time \(3a-3\).
It takes \(a-1\) ticks to reach its root and at least \(2a-1\)
more to reach the last site. Apply \(I^{2a-1}\) separately to
the two blocks, then \(D A^{2a}\) by the
[balanced-cut formula](peak-gap-reflect.md#two-words-sharing-one-particle).
On the prefix this gives \(H u\), and on the suffix
\(D I^{a-1}v=A^a H v\).

As a general embedding, if \(v\) is aligned and \(H\)-fixed then
the result is paired and \(H\)-fixed. If its
[reverse erasure cost](reverse-erasure.md) satisfies \(w(v)\le2a-2\),
the result is also erodible. Indeed after \(a\) inverse steps we have
\(I R_{2a}\Vert v\). The left side has \(2a-2\) trailing zeros, so
the inverse steps during reverse erasure of \(v\) stay independent
until that suffix is gone. The remaining prefix is on its root lap.
The section and colors hold for \(2a\ge\max(4,R+1)\) by the root
prefix after \(a-1\) inverse ticks.

For an explicit family at width \(2m\), take \(a+b=m\), \(b\)
even and \(a\le b\le2a-1\). Choose \(v=A^{b-1}R_{2b}\). This
gives the two ramps
\[
           (a+1,1^{a-1},0^a)\ \Vert\ (b-a+1,1^{m-1},0^{b-a}).
\]
Erodibility here follows directly by running the first \(m-1\)
inverse ticks separately. The suffix becomes a root and
\(m-1\le 3a-2\). Apply root append. For \(m\ge\max(30,R+10)\)
both \(b=2\lceil m/4\rceil\) and \(b+2\) work. The distinct heads
also distinguish the rows from the single ramp \(A^{m-1}R_{2m}\).

At most one of the two-ramp rows can be on the packed cycle. Its
\(H\)-fixed phases satisfy \(2t=2m-2\bmod p_{2m}\), and one of
the at most two solutions is the single ramp. Thus there are
foreign rows even after all the promises and this reflection test.
Since invariance is imposed on the whole promised domain, both the
packed and foreign scores coincide there. This yields the claimed
dimension lower bound.

The [constructors](ramp_invariants.py) implement the width threshold,
tests and witnesses. Run the literal sweeps, reflection checks and
free-group identities with

    python3 -m unittest test_ramp_invariants
