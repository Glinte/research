# One opening predictor for both ends of a packed source

The [one-site transfer](rank-factor-transfer.md) can drop the
right prediction requirement on long 01 intervals. A predictor
of radius R at their **openings alone** gives both directions at
radius \(R+n\), with at most twice as many exceptions. Keep the
two-sided short-interval rule at the original radius. Consequently
the [individual profile bound](rank-transfer-seeds.md) applies
with this weaker hypothesis as well. This does not yet bound the
opening exceptions or the head and profile ratios.

The same reflection pairs entire isolated suffix orbits. This
excludes the [native feedback construction](frontier-native.md)
from a class of packed intervals, even when just one tick of the
isolated orbit is observed.

## Pairing the actual intervals

Use the inverse packed lap \(X(t)=I^t R_n\) of period p. At a cut
before site \(i>0\) put \(M(t)=\sum_{j<i}X_j(t)\) and write
\(W(t)=(X_{i-1}(t),[X_i(t)>0])\). A source is a maximal run
\([a,c)\) of \(W=(0,1)\). On its ticks and the following tick
the prefix mass is a constant M. The suffix \(y(t)=X(t)[i:]\)
then evolves by its closed inverse sweep from a through c.

**Pairing.** The source has a partner at the same site, mass
and length, given by
\[
     [a^*,c^*)=[p+M-n+1-c,\ p+M-n+1-a).
\]
Throughout the source, for \(t^*=p+M-n-t\),
\[
        y(t^*)=D I y(t),\qquad y(a^*)=D y(c) .              \tag{1}
\]
Here D is [retiming on the actual mass shell](family-reversal.md).
The profiles \(1-[X_{i+1}>0]\) are reversals of one another.

Indeed the [packed rank symmetry](peak-gap-reflect.md) in
inverse time reads
\[
     r_j(X(t^*))=r_j(X(t+j-M))
\]
for one-based particle rank j. Rank M stays at or before site
\(i-2\), and rank \(M+1\) is at i since it is at i one inverse
tick later. For rank \(M+h\) the sample is h ticks later. The
first tick is autonomous on the suffix. During the following
\(h-1\) ticks the sample agrees with the closed suffix computation
by [inverse rank causality](family-reversal.md#2-creation-and-injection-are-exchanged).
This gives (1) without needing h ticks of isolation.

Thus t maps to another 01 with the same M. This map is an
involution taking consecutive 01 ticks to consecutive 01 ticks
in reverse, proving maximality. There is no wrap because
\(M(t+1)-M(t)\le1\), \(M(p)=n\), and on the source the increment
is zero, so \(0<t^*<p\). For the profile, the bit at t is the
singleton test at the next suffix tick. By (1) the corresponding
test at \(t^*\) is on \(I D I y(t)=D y(t)\), which gives the same
answer by the rank-two sample in D. With one suffix particle both
bits are one.

At each site **at most one source is its own partner**. Its center
\((a+c-1)/2\) must equal \((p+M-n)/2\). The function
\(2t+n-M(t)\) increases strictly, also under linear interpolation
between ticks. At the center of every fixed source it equals p.

## Computing an opening key looking only to the right

The [constructor](rank_source_reflection.py) recovers
\(W[a^*-R,a^*)\) from \(W[c,c+R+n)\). All contexts are cyclic.
It needs neither p nor M. For \(d\ge0\) put
\[
   e_d=d+M-M(c+d),\qquad (L_d,S_d)=W(c+d).
\]
Starting from zero the successive increments of e are 1 for
\(L_d=0\), zero for \(L_d S_d>0\), and \(L_d\) otherwise. Fill
the reflected key in order of increasing k at times \(a^*-k\),
\(1\le k\le R\).

* The pile \(L_d\) adds one unit at each \(e_d<k\le e_d+L_d\).
  Different piles can contribute to the same letter.
* The support bit at i on \(e_d<k\le e_{d+1}\) is \(S_d\) if
  \(L_d=0\). For a positive pile with \(S_d=0\) emit zero then
  \(L_d-1\) ones. The remaining case emits nothing.

For the first rule a particle j at time \(c+d\) is sampled at
time \(a^*-k\) precisely for \(j=M+1+d-k\), allowing arbitrary
integer d in the cyclic history. Membership of j in the pile
at \(i-1\) gives the displayed range. For negative d the upper
endpoint \(e_d+L_d\) is at most \(-1\), since it equals \(-1\)
at \(d=-1\) and is nondecreasing by the same increment bound
one site earlier. The second rule is the [support emission
table](support-mirror.md#what-one-edge-sees) in these coordinates.
Since \(e_{R+n}\ge R\), no further ticks are needed for either
rule. Truncating all contributions at R costs \(O(n(R+n))\)
elementary operations.

Now discard the original exceptional sources and their partners.
For lengths above \(R+n\), a closing key determines the partner's
opening key of radius R. Its forward predictions give the required
suffix agreements by (1). Opening keys still work by truncation.
For lengths between R and \(R+n\), exclusive of R, equal lengths
and original opening keys already determine the entire profile.
At lengths up to R truncate both keys and apply the original short
rule. This proves the claimed transfer. In particular a separate
closing predictor never needs to be constructed or analyzed for
this method. The proof uses the unaugmented observations W and
the original packed sources.

## An obstruction to isolated native scanners

Continue the suffix at either opening **as a closed word**,
even past the observed interval. Writing \(\ell=c-a\) and
\(H(z)=[z_0=1]\), equation (1) gives for every integer u
\[
      H(I^u y(a^*)) = H(I^{\ell+1-u} y(a)).
\]
Indeed \(H(Dz)=H(Iz)\) on these positive-headed words.
The entire cyclic singleton histories reverse up to phase.
In particular a fixed source requires a reversible singleton
history, and even a nonfixed pair cannot have both histories in
any class disjoint from its reversals.

For the native feedback program the successive singleton gaps
in ordinary time are \(4+x\), with tape letters \(x=0,2,4\).
Read the zero-run lengths between successive positive letters.
For every ordered pair of instruction delay tuples U,V from
SWAP, XOR and EXCHANGE, form the list
\[
       U[1:-1]\ \Vert\ (U[-1]+V[0])\ \Vert\ V[1:-1].
\]
Every adjacent pair of zero-run lengths occurs in one of these
lists, since every instruction has internal runs. The union
contains 31 distinct ordered pairs and is disjoint from its
transpose, by the [finite check](rank_source_reflection_tests.py).
This works for all tapes constructed from the instructions,
independently of feedback coefficients and bits. Reversing the
singleton history reverses the order of zero-run lengths.

Consequently **no self-paired packed source**, however short,
can have a suffix starting with an autonomous native feedback
scanner at any phase. In a distinct pair at most one side can
do so. This includes arbitrary material appended after a silent
scanner, since its terminal zero keeps the scanner autonomous.
It leaves open whether the construction occurs on one side of
a distinct pair and whether other reversible constructions can
produce exponential head complexity.

The [tests](rank_source_reflection_tests.py) also compare (1),
the reflected profiles, the fixed-source bound and reconstructed
keys against every packed source through width 19.

    python3 -m unittest rank_source_reflection_tests
