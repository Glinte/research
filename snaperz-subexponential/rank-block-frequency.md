# Hard intervals at one length and the same starts

The [crossing](rank-block-grid-shifts.md) and
[three-delay](rank-block-grid.md) bounds allow each observation
its own maximizing length and its own witnesses. Here we can
synchronize both. We also allow a match anywhere in a long
time neighborhood of another witness, on any of the observations.

Use inverse packed time on a lap of period \(p<4^n\). Write
\(P_i(t)\) for the mass before cut i, with
\(P_{i+n}=n+P_i\) and periodic time. A reading is
\[
             W_{lrh}(t)=P_r(t+h)-P_l(t).
\]
Use the [site score](local-history.md) given by the maximum number
of different nonwrapping k-factors of the site's occupancy after
omitting the root, divided
by k.

**Theorem.** Fix \(0<\epsilon<1\). Suppose a site has score
at least \(2^{\epsilon n}\). For all sufficiently large n there
are constants \(c,\beta>0\) depending only on \(\epsilon\), two
bands of \(s=\lfloor\beta n\rfloor\) consecutive cuts each,
one on either side of the site within distance \(O_\epsilon(s)\),
a length L, and at least \(L2^{cn}\) different starts in the lap
with the following property.

Use every l in the left band, r in the right band and
\(|h|\le s\). At each chosen start z flag a reading if its
L-factor occurs on **any** of these readings at any tick within
\(2^{cn}\) of **another** chosen start. All comparisons fit
inside the lap, including the delays.

* For each fixed interval at z at most two delays are flagged.
* For each fixed delay at z the flagged intervals contain no
  complete rectangle on two left and two right cuts. In particular
  there are at most \(s+s^{3/2}\) flagged intervals at this delay.

The same two restrictions hold for readings with fewer than
\(L2^{cn}/4\) different nonwrapping L-factors. Indeed for any
three delays on one interval or four corners of a rectangle
at one delay, at least one of the readings is unflagged at
each start. One reading is therefore unflagged at a quarter
or more of the starts, with pairwise distinct factors. The
rectangle bound follows by counting pairs of left neighbors
at each right cut and using Cauchy-Schwarz.

Thus a bound excluding such synchronized occurrences would suffice
for [subexponential counting](local-history.md). Whether packed
laps actually exclude them is open.

## Choosing the scale

Put \(Q=2^{\lfloor\epsilon n/128\rfloor}\) and
\(K=\lceil1024/\epsilon\rceil\). Choose \(\beta\) so small that
\(w=1+(4K+12)s<n\) and
\[
                    c_0=(n+1)\binom{n+w}{w}\le Q^{1/4}
\]
for large n. This is possible by the elementary upper bound
\((e(n+w)/w)^w\) for the binomial coefficient.

Start with the single site as a strip \(I=[a,b)\). Let U record
the list of all piles in I as one letter. Let \(N_U(k)\) count
different **cyclic** factors of length k and take
\[
                  D=\max_{k\ge n}N_U(k)/k
\]
with a maximizing k. Initially \(D\ge 2^{\epsilon n}/n\ge Q^{126}\)
by extending short factors to length n. Let \(I^+=[a-2s,b+2s)\)
with corresponding word \(U^+\).

If \(k\ge1000 Qn\), set \(m=\lfloor k/Q\rfloor\),
\(d=\lceil64 k/Q\rceil\). Whenever
\[
                    N_{U^+}(d)>dQ^{1/2}D,
\]
replace I by \(I^+\) and start again. Each replacement increases
D by a factor exceeding \(Q^{1/2}\), since \(d\ge n\). There are
fewer than K replacements by \(D\le p<4^n\). Keep the final strip,
including when \(k<1000 Qn\). Use cuts
\(a-2s\le l<a-s\) and \(b+s<r\le b+2s\).

Take the earliest start of every distinct cyclic k-factor of U.
From these \(kD\) ticks omit those less than \(5k+J+s\) from
the beginning or less than \(8k+J+s\) from the end, where
\(J=\lfloor Q^{1/8}\rfloor\). The remaining set T has size
\((1-o(1))kD\). Put \(L=12k\) and
\[
            Z=\{t-4k-j:t\in T,\quad 0\le j<k\}.
\]
Then \(|Z|\le 12kD\). Each L-factor of U at a start in Z
is itself a first occurrence, since an earlier one would
move the contained first k-factor to an earlier start. Use
\(N_U(12k)\le12kD\). The omitted margins ensure that all
readings at starts in Z, even translated by up to J, stay
inside the lap.

## Which pairs suffice

Consider two types of families of readings.

1. For a rectangle at one delay, number the left cuts and
   the right cuts in increasing order and use
   \(A=W_{11}, B=W_{22}, C=W_{12}, F=W_{21}\), suppressing h.
   Then \(A+B-C-F=0\). Call A and B the targets.
2. For one interval and three delays \(u<v<y\), suppress
   both endpoints. With E denoting forward time shift,
   \[
        (E^v-E^u)W_y+(E^y-E^v)W_u-(E^y-E^u)W_v=0.
   \]
   All three readings are targets. The identity follows by
   substituting \(W_h=E^hP_r-P_l\).

Call any pair containing a target useful. Given the two readings
on \([-k,2k)\) relative to t, there are at most \(c_0\) possibilities
for the k-factor of U at t. To see this, supply one prefix mass
and the list of piles on \(I^+\) extended by \(3s\) on each side
at time \(-3s\). The width is at most w. The
[radius-one rule](local-history.md#1-enough-local-information)
\(P_i'=P_i-F_i\) recovers all prefix masses in \(I^+\)
through tick zero, with the physical seam fixed.

For a rectangle use the [causal recovery](rank-block-grid-shifts.md#recovering-a-short-block-by-causality)
at every site of I with offsets zero on the left and h on
the right. The strict slope condition holds since the opposite
bands are separated by more than s. Normalizing the offsets
shifts the readings by at most s, well within the margins.
For two delays \(u<v\), use
\[
       P_r(q+v-u)=P_r(q)+W_v(q-u)-W_u(q-u).
\]
The first \(v-u\) masses starting at \(q=-2s\) are supplied.
Iterate to recover \(P_r\) through tick \(k-1+s\), then use
\(W_u\) to recover \(P_l\) from 0 through \(k-1\).
Advance the interior by the local rule. The same argument
works for any two of the three delays.

## Filtering a dictionary

Fix any dictionary of at most kQ words of length L. At \(t\in T\)
mark a reading if at least \(k/Q\) of the k choices of j give
a dictionary word at \(t-4k-j\).

**Claim.** Outside \(o(kD)\) ticks of T no family has every
reading marked. All estimates below save a fixed power of Q,
so we can sum over the polynomially many families.

For \(k<1000 Qn\), two useful marked readings have at most
\((k^2 Q)^2\) possible pairs of central factors on \([-k,2k)\)
by specifying dictionary words and displacements. Multiply by
\(c_0\) and use distinctness of the k-factors at T.

Assume now \(k\ge1000 Qn\). On \([-k,2k)\) call a reading
recurrent if annihilated wherever the arguments fit by some
nonzero polynomial in E of degree at most \(16m\) with nonzero
constant term. Two such factors agreeing in their first \(32m\)
entries agree throughout. The product of the two operators
annihilates their difference on the common interval and gives
forward recurrence of order at most \(32m\).

For each useful pair discard all t where both readings are
recurrent. Their two prefixes of length \(32m\) are given by
the d-factor of \(U^+\) starting at relative time \(-k-s\)
and one prefix mass at an interior cut of \(I^+\) there.
Indeed the flux at that cut follows from the neighboring piles,
so the one prefix can be advanced and all others obtained by
spatial sums. We have \(32m+2s\le d\). The prefixes determine
both factors by recurrence. Thus the number discarded per pair
is at most
\[
         c_0(n+1)N_{U^+}(d)\le c_0(n+1)dQ^{1/2}D=o(kD).
\]
This bound is applied once per pair before any subdivisions.

## Few templates or a short period

Every marked reading at t either matches at least
\(k/(4Q^2)\) **distinct** dictionary words or has period at
most m on \([-4k,7k)\) relative to t. Indeed, if no equal
matches have displacements within m of each other then each
word appears at most \(1+k/(m+1)\le1+Q\) times. Equal matches
at displacements differing by at most m give the stated period
on the common interval.

For each reading choose at most \(Q^4\) dictionary words, called
templates, so that every occurrence in the first case matches
one of them. For a nonempty dictionary take
\(\lceil8nQ^3\rceil\) independent uniform draws. The probability
of missing any specified occurrence in the first case is at
most \(\exp(-2n)\), and \(p<4^n\). Fix one successful choice
and one hit per such occurrence. Use the short period for the
remaining marked occurrences.

Fix a family. Group the remaining ticks where every reading
in the family is marked according to its template or periodic
status for each reading, the chosen templates and the bins
\(\lfloor j/m\rfloor\) of their displacements. There are
\(O(Q^{20})\) groups since there are at most four readings
and \(\lceil k/m\rceil\le 2Q\) bins. No choice of period is
part of a group.

In one nonempty group, for each template reading i write
\(j=b_i+u_{ti}\), where \(b_i\) is the bin start and
\(0\le u_{ti}<m\). Measure its template \(Z_i\) from position
\(4k+b_i\). Then on \([-4k,7k)\) at tick t its reading is
\(E^{u_{ti}}Z_i\). Write the family identity as
\(\sum_i C_i(E)W_i=0\) with nonzero Laurent polynomials
supported in \([-s,s]\). Form the matrix
\[
              M_{ti}=X^{u_{ti}}
\]
over \(\mathbb Q(X)\) using only template columns.

Suppose a target template column is in the span of the other
columns. Choose a basis among the others and fix rows giving
a nonzero square minor of the basis. Append the target column
and an arbitrary row t. The enlarged determinant vanishes.
In the expansion along row t the target term has a nonzero
cofactor, so some surviving monomial of that term must cancel
against a term from another column. As in the
[column test](rank-block-shifts.md#a-column-test-on-the-shifts),
this fixes \(u_{ti}-u_{tj}\) for the target i and some other
template j up to a bounded list independent of k. The possible
differences come from the exponents in the fixed cofactors.
There are therefore \(O(m)\) possible central pairs of template
factors, each useful. This gives \(O(c_0 k)\) ticks per group,
hence \(O(Q^{20}c_0 k)=o(kD)\) overall.

Otherwise every target template column is independent of the
others. Take one such target i, a column basis including it,
and a nonzero square minor on that basis. Combine the family
identities at its rows by the cofactors for column i, evaluated
at E. Every other template column vanishes, including those
outside the basis since they are in the span of the basis
without i. The target contributes
\[
                  \det(M_{\rm minor})(E)\, C_i(E) Z_i .
\]
Other contributions come only from the periodic readings of
these fixed rows. There are at most two periodic columns,
since otherwise a useful recurrent pair was already discarded.
Multiply by \(E^q-1\) for each of the at most eight periodic
entries in the fixed rows, with q its own period. This kills
all such contributions.

The resulting nonzero Laurent polynomial on \(Z_i\) has exponent
span at most \(4m+2s+8m\le16m\). Remove its smallest power of E
and translate to any member's shift \(u_{ti}\). This gives a
recurrence on \([-k,2k)\). In detail the cofactors shift by
at most \(3m\), the period operators by at most \(8m\), and
the identity by at most s in either direction. Removing the
lowest power and translating adds at most \(12m+s+m\) more.
All these operations stay within \([-4k,7k)\). Thus every
target is recurrent, including targets already periodic.
This contradicts the earlier discard of useful recurrent pairs
and proves the claim.

## Selecting the starts

Label each \(z\in Z\) with the L-factors of every reading
at each tick \(z-J,\ldots,z+J\). This gives at most \(Q^{1/4}\)
labels per z for large n. Use the dictionary of labels occurring
at more than \(D/Q^{1/2}\) different z. Its size is at most
\(12kQ^{3/4}\le kQ\).

Apply the claim. At any retained t, fewer than
\(s^2(2s+1)k/Q\) displacements can give a dictionary hit
for even one unmarked reading. By averaging, fix a common
displacement j avoiding all such hits at at least \(kD/2\)
retained ticks. Take their distinct starts \(z=t-4k-j\).
Join two such starts if they share any label outside the
dictionary. The maximum degree is at most \(DQ^{-1/4}\).
Greedy independent selection gives at least
\(kQ^{1/4}/4\ge LQ^{1/8}\) starts for large n.

At each selected start an unmarked reading has a label outside
the dictionary at displacement zero. No other selected start
carries that label, even with the allowed translations and
changes of reading. Every flagged reading is thus marked,
so the claim supplies both restrictions. Take
\(c=\epsilon/2048\) to absorb rounding.
