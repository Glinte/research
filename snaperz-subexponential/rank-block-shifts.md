# Four intervals across one site

Choose two cuts on each side of a site, all within a short
spatial interval. Consider the four **crossing**
intervals joining cuts on opposite sides. We need no measurement of
an interval lying wholly to one side.

**Theorem.** If the four individual mass histories have factor ratio
at most Q, the site's occupancy history has factor ratio at most
\[
                        \binom{n+w}{w}\operatorname{poly}(n,Q),       \tag{1}
\]
where w is the distance from the leftmost to the rightmost chosen
cut. The polynomial is absolute. Spatial wrap is allowed as in the
[typical mass theorem](rank-block-mass.md), using one common ordering
of the cuts in a proper cyclic interval. Use inverse packed time
starting with the root, with no wrap in time.

Consequently, if an individual site score is at least
\(2^{\epsilon n}\) for fixed \(\epsilon>0\), then for some constants
\(\delta,\eta>0\), **almost every interval** crossing that site
within distance \(\delta n\) on each side has mass score at least
\(2^{\eta n}\). Only \(O(n^{3/2})\) exceptions among these
\(\Theta(n^2)\) intervals are possible. Even within smaller growing
neighborhoods the fraction of exceptions tends to zero.
This holds at every width, including odd widths, and separately for
intervals of either parity of length. Actual growth remains open.

First we prove a six-interval version, with two cuts on one side
and three on the other. The [four-interval argument](#four-crossing-intervals-already-suffice)
then uses an extra reconstruction specific to the spatial geometry.
The main step is a generalization of the
[three-word addition theorem](additive-history.md). We cannot
simply synchronize all six words. Independent signals on three
different cuts could make the whole tuple expensive. Instead we
find **some two words sharing an endpoint**, varying the choice
between occurrences.

## A lemma on three representations of a difference

Let six equal-length integer words \(W_{ij}\), indexed by
\(1\le i\le2\) and \(1\le j\le3\), satisfy
\[
          W_{11}-W_{21}=W_{12}-W_{22}=W_{13}-W_{23}
\]
pointwise. Call cells incident if they are distinct and in the same
row or column. Suppose each word has a binary concatenation grammar
of size at most g, counting terminals. Let U be a word of the same
length such that for each incident pair, fixing their two length-k
factors at the same start leaves at most c possible U factors there,
for every k. Take \(g,c\ge1\).

**Lemma.** The factor ratio of U is \(O(cg^{14})\).

We give the proof in detail. It uses offsets within a grammar rule
as in the addition theorem. The extra issue here is that four terms
can cancel in opposite pairs. A second rectangle through the same
cell will resolve this ambiguity.

### Group the occurrences

Fix k. Each input has at most \(gk\) different k-factors by descending
to a rule whose seam the factor crosses. For \(k<100g\) use any
incident pair to bound the U factor count by \(c(gk)^2\).
Otherwise take \(H=\lfloor k/(100g)\rfloor\). Discard at most
\(2k\) starts without k positions of margin on each side.

In each grammar descend to a rule whose seam the enlarged length-\(3k\)
factor crosses. Record the rule and the bin of the central factor start
inside this rule, using bins of H positions. There are \(O(g)\) possible
bins per rule since the start is within \(2k\) of the seam. Group starts
by all six records, giving \(O(g^{12})\) groups.

Within one group write \(Z_e\) for the rule word in cell e measured from
its bin origin, and write \(s_e\in[0,H)\) for the offset of a particular
occurrence. Denote the set of six-tuples of offsets by S. For each s in S
and each rectangle of four cells (both rows and two columns) we have
\[
            \sum_{e\text{ in rectangle}}\sigma_e Z_e(t+s_e)=0,
                 \qquad -k+H\le t<2k-H,                         \tag{2}
\]
where the signs alternate around the rectangle. All letters in use are
within the selected rules. It suffices to bound the number of U factors
in the group by \(O(cg^2 k)\).

### A column test on the shifts

For a fixed rectangle consider the matrix with rows \(s\in S\),
four columns and entries \(X^{s_e}\) over the rational function
field in X. For now call a cell dependent in this rectangle if its
column is in the span of the other three.

Suppose e is dependent. Select a basis of m of the other columns,
and m fixed rows on which that basis has nonzero determinant.
Append column e and an arbitrary row s. The resulting determinant
is zero. Some monomial involving the entry \(X^{s_e}\) survives
combination within that part of the expansion, by the nonzero basis
minor. Therefore it must cancel against a monomial involving
\(X^{s_f}\) at another cell f of the rectangle. Thus for every s
there is such an f with
\[
                         s_e-s_f\in L_f ,
\]
where the lists have absolute constant size, consisting of differences
of sums of entries of the fixed rows' offsets. There are at most
\(4!\) determinant terms before combining.

If one cell e is dependent in **both** its rectangles, apply this
argument twice. When either f is incident with e, an incident pair
has a prescribed offset difference from a bounded list. Otherwise
the two f cells are the opposite corners from e in the two different
rectangles. They share a row, and subtracting the two differences
gives the same conclusion for this pair. For each s we can therefore
specify an incident pair and one of constantly many differences.
One more offset in \([0,H)\) fixes both factors. This costs \(O(cH)\)
U factors.

### The remaining templates are periodic

Otherwise each e has a rectangle in which its column is independent
of the other three. Select a basis of those others and append e,
taking a nonzero minor on this set of columns. Its determinant D
has degree at most \(4H\). Use the cofactors of column e as
polynomials in the forward shift E to combine the selected rows of
(2). They annihilate all other columns, since each is in the span of
the basis, and give
\[
                    D(E)Z_e(t)=0,\qquad -k+H\le t<2k-4H .
\]
Indeed the cofactor degrees are at most \(3H\). Remove the common
monomial from D. On \(I=[-k+5H,2k-4H)\) this gives a recurrence of
order \(r\le4H\), with nonzero coefficients at both ends, wherever
all its arguments lie in I.

If \(r=0\) the template is zero on I. Otherwise extend bilaterally
by the recurrence. Among \(gr+1\) consecutive length-r factors in
I two agree by the grammar bound. They fit since
\((g+1)r\le8gH\). The distance between these starts is a period
by recurrence in both directions. Each template thus has an
extension of primitive period \(P_e\le4gH\), also for a zero or
constant template.

All identities (2) hold on the entire extensions. Each holds on the
central k positions by construction. The left side satisfies a
recurrence of order at most \(16gH<k\), using the product of the
four operators \(E^{P_e}-1\). This proves the claim.

### Column tests at roots of unity

We use a small fact about roots of unity. Let \(\lambda\) have order q.
In a vanishing sum of at most 24 signed powers of \(\lambda\), group
the terms by their exponents modulo
\[
           q/\gcd(q,J),\qquad J=\prod_{p\le24,\ p\text{ prime}}p.
\]
Then each group vanishes separately.

To verify it, take an exact prime power \(p^a\) in q, write
\(\lambda=\xi\zeta\) with \(\xi,\zeta\) of respective orders
\(p^a,q/p^a\), and collect coefficients in \(\mathbb Q(\zeta)\)
by exponents of \(\xi\) in \([0,p^a)\). Over this field the minimal
polynomial of \(\xi\) is
\(\sum_{j=0}^{p-1} X^{jp^{a-1}}\), by the cyclotomic degree formula
and coprimality. Thus for each fixed residue modulo \(p^{a-1}\)
the p coefficients agree, so the part in that residue vanishes.
If \(p>24\) one coefficient in each such group is absent and all p
are zero. In that case even the groups modulo \(p^a\) vanish. Repeat
within the resulting subsums for the other primes to get the claim.

For completeness the degree formula follows by taking a primitive
m-th root z with monic irreducible polynomial f over the rationals.
For a prime p not dividing m the corresponding polynomial h of
\(z^p\) must equal f. Otherwise \(fh\) divides \(X^m-1\) and f
divides \(h(X^p)\), in the integers by monicity and Gauss's lemma.
Modulo p we get a common factor of f and h since
\(h(X^p)=h(X)^p\), impossible because \(X^m-1\) is squarefree
there. Iteration includes every primitive root among the roots of f.
All its roots have order m by irreducibility. Thus the degree is
\(\varphi(m)\), giving the asserted relative degree
\(\varphi(q)/\varphi(q/p^a)=\varphi(p^a)\).

Expand the periodic templates in Fourier modes \(\lambda^t\) on a
common period. Say a cell is active at \(\lambda\) if its coefficient
is nonzero. Its period is then a multiple of the order q. For each
active e, the column \((\lambda^{s_e})_{s\in S}\) in each of its
rectangles lies in the span of the **other active columns** by the
Fourier coefficient of (2).

The column test above now works modulo q, with a larger absolute
constant. Select basis rows and columns over the complex numbers and
expand the vanishing determinant. Each summand is a signed power of
\(\lambda\). The part involving \(\lambda^{s_e}\) has nonzero sum by
the nonzero basis minor. In at least one group of exponents modulo
\(q/\gcd(q,J)\) this part still has nonzero sum. The fact just proved
forces the same group to contain a term involving \(\lambda^{s_f}\)
for another active cell f. As before this gives an offset difference
from a bounded list, now modulo \(q/\gcd(q,J)\). Lifting to residues
modulo q costs at most J possibilities.

As in the formal column test, using both rectangles gives an incident
pair, with both cells active. For a fixed frequency and e there are
therefore at most an absolute constant M of labels
\[
                        (f,h,\ (s_f-s_h)\bmod q)
\]
sufficient to cover all s. Here f and h are incident and active, in
a fixed ordering. The list may depend on the frequency.

### Packing the shifts

Choose a cell e of maximal period \(P=\max P_f\). If its extension
is zero then \(P=1\) and all words in the group are constant on the
central interval, which suffices. Otherwise its number d of active
frequencies satisfies
\[
                             d\ge P/g .
\]
Indeed the product of \(E-\lambda\) over these d frequencies gives
a recurrence of order d. Since \(d\le P\le4gH\), the interval I
contains all P starts modulo P with room for d letters. Their
length-d factors must be distinct by bilateral recurrence and
primitivity. The grammar gives at most \(gd\) such factors.

Fix any \(M+1\) members of S. At each of the d frequencies some
two members have an equal label. This pair may depend on the
frequency. There are only nine incident pairs and
\(\binom{M+1}2\) member pairs. Hence some two members \(s,s'\) and
one incident pair \(f,h\) have an equal label at at least \(P/(Cg)\)
frequencies for an absolute C. All these distinct roots of unity
have orders dividing
\[
      m=\gcd\big(P,P_f,P_h,\ (s_f-s_h)-(s'_f-s'_h)\big).
\]
Thus \(m\ge P/(Cg)\).

Call two members close if this last bound holds for some incident
pair. Take a maximal subset of pairwise nonclose members. It has at
most M members. Each nonanchor s is close to one of these anchors
\(s'\). The anchors themselves cost at most Mc U factors by taking any
incident pair. Fix the anchor, the pair and m. There are at most
\(Cg\) choices for m since \(P/m\) is a positive integer at most
\(Cg\). The phases of the two words must satisfy
\[
                s_f-s_h\equiv s'_f-s'_h\pmod m .
\]
As m divides both periods there are at most \(P_fP_h/m\le CgP\)
phase pairs. They specify the incident factors. This proves at most
\(O(cg^2P)\) U factors in the group. Summing over the groups proves
the lemma.

## Back to spatial cuts

For the six-interval version use the crossing masses as a two-by-three
array indexed by endpoints, transposing when needed. Differences down columns
agree by subtraction of interval sums. Any incident pair consists
of two nested intervals. Their difference gives the mass of the
remaining part of the larger one. We therefore have two adjacent
mass factors, which determine the full history on their union given
its first row by the [internal flux argument](rank-block-mass.md#three-scalar-observations).
The union contains the chosen site. Thus we can take
\(c=\binom{n+w}{w}\). The [phrase bound](local-history.md#4-bounding-the-number-of-phrases)
gives \(g=\operatorname{poly}(n,Q)\). This proves the bound in
(1) under the six-interval hypothesis.

Take w at most \(2\delta n\), with \(\delta>0\) small enough to
make the logarithm of the binomial cost less than \(\epsilon n/3\).
Choose \(\eta>0\) small enough that \(Q=2^{\eta n}\) keeps the
polynomial factor below \(2^{\epsilon n/2}\) for large n. For a
site of score at least \(2^{\epsilon n}\) take any L left cuts and R
right cuts in this neighborhood, including the two cuts immediately
beside the site as options on their respective sides.

Put an edge between cuts when the crossing mass ratio is at most Q.
No two left cuts share three right neighbors by the six-interval bound.
Writing \(d_r\)
for degrees on the right, we get
\[
             \sum_r \binom{d_r}2\le 2\binom L2 .
\]
Hence the number of edges is at most \(R+\sqrt{2R}L\), by summing
\((d_r-1)_+^2\le d_r(d_r-1)\) and using Cauchy–Schwarz. This gives
the stated exception count. The inequality is uniform over subsets
of the cuts. Restricting the two sides to prescribed parities proves
the parity assertion.

In particular it suffices to find, for every site, just two nearby
cuts on one side and three on the other with all six crossing scores
subexponential, uniformly within distance \(o(n)\). Or it suffices
to find a positive fraction of such low scores in each growing
sublinear neighborhood. The [site counter](local_history.py)
still starts from n alone.

## Four crossing intervals already suffice

The additional observation needed for (1) is that one diagonal of
the rectangle also suffices to recover the site. The graph in the last
argument then has no complete two-by-two subgraph. Two left cuts
have at most **one** common right neighbor, and the bound on edges
improves to \(R+\sqrt{R}L\).

### A four-word lemma with one missing pair

Take four integer words satisfying \(A+B=C+D\), with grammars of
size at most g. Suppose each pair **except possibly C,D** leaves
at most c choices of a U factor of the same length at the same
positions. Then the factor ratio of U is \(O(cg^{10})\).

Use the same proof through (2), with four templates, \(O(g^8)\)
groups and a single equation with signs \(+,+,-,-\). If the formal
column of A or B is dependent, the column test gives the conclusion
immediately. Every pair involving that cell is useful. Otherwise
each of A and B has a bilateral periodic extension by the recurrence
argument. For C and D there are two cases.

* If the two remaining columns are linearly independent of each
  other, all four columns are independent because any relation
  has zero coefficients on A and B. Use periodic extensions of
  all four templates and extend the identity to the whole line.
* Otherwise the C and D columns are proportional over the rational
  function field. Their offset difference is fixed on S. Fix
  \(s^0\in S\) and define
  \[
                 V(t)=Z_A(t+s^0_A)+Z_B(t+s^0_B)
  \]
  using the periodic extensions. For each s, with
  \(u=s_C-s_C^0=s_D-s_D^0\), the identity
  \[
                Z_A(t+s_A)+Z_B(t+s_B)=V(t+u)
  \]
  holds at least for \(H\le t<k-H\), by using the original C
  and D template letters in both occurrences. It extends to
  the line since \( (E^{P_A}-1)(E^{P_B}-1) \) annihilates both
  sides. In the frequency tests use the three columns A, B and
  V, absorbing the fixed offset \(-s_C^0\) into the template of
  V so its shift is \(s_C\). No periodicity of C or D is assumed.

In both cases choose A for the target of the frequency tests.
If its extension is constant, its one central factor and the H
choices of B offset suffice. Otherwise put \(P=P_A\), which
need not be maximal. Again A has at least \(P/g\) active
frequencies. At each frequency of A the vanishing-minor argument
gives a bounded list of labels
\[
                        (f,\ (s_A-s_f)\bmod q)
\]
covering S, with \(f\in\{B,C,D\}\). For V use \(f=C\).
Use the same packing argument, now setting
\[
               m=\gcd(P,(s_A-s_f)-(s'_A-s'_f)).
\]
There are constantly many anchors, and for each nonanchor some
f and anchor give \(m\ge P/(C_0g)\) with an absolute constant
\(C_0\). For any of the at most \(C_0g\) possible m, specify the
actual offset \(s_f\) in \([0,H)\). Then
\(s_A\bmod P\) has at most \(P/m\le C_0g\) possibilities.
This gives \(O(cg^2 H)\) U factors per group. It allows arbitrary
period sizes on the other cells, including an uncompressed
sum V. Summation gives the lemma.

### Why the extra pair works for masses

Put four cuts in order \(l_1<l_2<r_1<r_2\) in the cyclic lift
and let \(S_{ij}\) measure the interval from \(l_i\) to \(r_j\).
Use
\[
                  A=S_{11},\quad B=S_{22},\quad
                  C=S_{12},\quad D=S_{21}.
\]
The two nested intervals C and D have no common endpoint.
They are the one pair that we do not need to use.

Pairs sharing an endpoint work as before. For A and B take the
initial piles throughout \([l_1,r_2)\). The fluxes at \(r_1\) and
\(l_2\) are both internal and are known, taking zero at the physical
seam. The two mass changes give
\[
         F_{l_1}=A'-A+F_{r_1},\qquad
         F_{r_2}=F_{l_2}-(B'-B).
\]
Thus every step in the union is determined. This proves the
four-interval assertion for every site between \(l_2\) and
\(r_1\). The [checks](test_rank_block_shifts.py) verify all five
reconstructions on actual packed laps, including wrapped intervals.
