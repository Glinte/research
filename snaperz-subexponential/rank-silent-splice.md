# Exchanging the two sides of a silent gap

The [singleton test](rank-singletons.md) uses two bits B and r
at each selected drop. There is a physical interpretation of
their disjointness. For two intervals with the same visible
episodes and boundary mass, one can take the strict left part
of one and the strict right part of the other **if and only if**
the first B word avoids the second r word. The same exchange
then works on the two reflected intervals.

Consequently, if the sole-discharge marked ratios \(E_s\) are
small but the joint ratios \(g(B,r)\) are large, there must be
many **constant tick delays** of a physical suffix on a single
stretch. This needs no assumption on the ratios of the cut
masses. The individual collision readings in both time directions
can be aligned by using the two palindromes separately.

## What stays fixed

Use the even-width packed inverse lap X. Fix \(1\le j<n-1\).
Write \(S,U\) for the supports at j and \(j+1\), and \(A,C\)
for the collision masks immediately left and right of j.
An episode is a positive run of S. It has birth mass h, a
initial ticks with no A hit and b final ticks with A one.
It is selected if \(a>0\). All others are ordinary.

Call an ordinary episode with \(h=b=1\) **silent**. All other
episodes are visible. Equivalently a visible episode has some
nonzero outgoing flux, by the
[even-width flux rule](rank-column-flux.md#the-outgoing-reading).

Use one record between consecutive selected drops. If the drops
are at e and f, the record is \([e+1,f+1)\), including the
second selected episode. Omit the final incomplete gap. Both
endpoint rows at \(e+1,f+1\) have site j empty. The gap inside
the record ends just before the second selected birth.

* B indicates a nonempty gap of episodes all of which are silent.
* r indicates that the first drop sends a positive amount and
  there are no intervening episodes.
* The key K consists of the starting mass strictly before j,
  the record length in ticks and the list of **visible** episodes
  with their birth offsets and triples \((a,b,h)\).

The restriction to \(j<n-1\) costs nothing for the pair
criterion since r is zero at the last site.

## The exchange

Take two intervals of records with the same K word. Align their
ticks in order and include the empty endpoint after the last
record. Keep sites strictly before j from the first trajectory
and strictly after j from the second. Fill j to give total mass n.

**Claim.** All rows are Catalan and retain S from the first
trajectory. Every inverse update is correct exactly when
\[
                 B_{\rm first}(i)\,r_{\rm second}(i)=0
                       \quad\text{for all records }i.             \tag{1}
\]
This claim concerns legal motion. Membership of the new rows in
the packed orbit is an additional question.

Write \(P\) for mass strictly before j and \(Q=P+X_j\).
Across an episode, from the empty tick before birth to the empty
tick after the drop, P changes by \(b-h\). Inside, it loses h at
the birth step and gains one on each A hit. Thus between visible
episodes Q stays fixed, even through silent episodes, and agrees
in the two sources. On visible episodes P agrees. The inserted
pile \(Q_{\rm second}-P_{\rm first}\) is therefore the second
pile on visible episodes and the first pile everywhere else.
All prefix inequalities follow from the first prefix or the
second suffix.

The left flux is correct since S is preserved. The right flux
is also correct on visible episodes. Elsewhere the required right
flux is zero. It fails exactly at a silent singleton in the first
source facing an occupied right neighbor in the second. Both
fluxes suffice for the update, by conservation at j.

Between visible episodes U stays constant in each source. A
visible ordinary episode fixes U on both adjacent stretches,
since \(U=[b>1]\) at its birth and \(U=[h>1]\) just after
its drop. Thus a disagreement on a stretch containing a silent
singleton requires two selected ends with no visible episode
between them. There U in the second source is one exactly when
its r is one. Indeed a silent episode requires U zero. This
proves (1).

### The reflected exchange

At an empty endpoint t put \(p=P(t)=Q(t)\). Its mate on the
packed lap is the inverse row at
\[
                      t^*=p-n-t\pmod{\text{period}} .
\]
For \(t=e+1\) it is the empty tick **just before the birth**
of the reflected selected episode. Indeed a selected run starting
at g reflects, in increasing ordinary time, to the run starting
at \(g+n-P(g-1)\) of length \(a+h\), by the
[reflected endpoints](rank-clock-opposite.md#a-tick-inside-the-reflected-run).
Its first subsequent empty tick is \(t+n-p\).
The reflected path between endpoints consequently runs in reverse
record order, from just before one selected birth to just before
the next. Its length for a record \([t,v)\) is
\[
                     v-t+P(t)-P(v),                            \tag{2}
\]
the same in both sources.

The [particle reflection](peak-gap-reflect.md#two-words-sharing-one-particle)
\(C_p=D_n A_n^{p-1}\), using the ordinary sweep \(A_n\), sends
the filled row to the filled row of the reflected sources.
Indeed the first p particles of its image use only those particles
of the input. If any particles remain, their first site is at
least two beyond the site of rank p since j is empty. In the
[gap formula](peak-gap-reflect.md#proof-of-the-gap-rule) for
the suffix starting at rank p, the initial pile is a singleton,
so the case \(1<g\) applies. The remaining particles transform
independently, by applying the ordinary sweep after D to the
positive-headed remaining word at its own origin. This leaves j
empty and separates the two sides even when p exceeds j.

For the whole reflected interval, visible episodes keep a and
interchange h and b. Both B and r on the internal gaps are
[preserved in reverse order](rank-singletons.md#why-the-shorter-test-reads-the-same-backwards).
The reflected visible times match since empty lengths are
reversed with the episodes, and silent episodes have the same
length one in both directions. The exchange proof applies
unchanged with the bounding selected episode now at the beginning
of the record. In particular (1) is still exact. The two
solutions are related by full particle reflection throughout.
In fact, h ticks into the filled path let q be the current mass
strictly before j. Applying \(C_q\) lands \(h+p-q\) ordinary
ticks from the reflected starting row, since D reverses the
dynamics. This clock is nondecreasing because the mass can grow
by at most one per tick, with final value (2).

## A physical delay criterion

Take \(2k\) consecutive records with \(k\ge32\) dyadic. Number
them from zero and set
\[
        J=[k/4,7k/4),\qquad J'=[3k/8,13k/8).
\]
Require both B and r on \(J'\) to have least period greater than
\(k/8\). Count the integers \(0\le s\le k/16\) satisfying
\[
             K_i=K_{i+s},\qquad B_i r_{i+s}=0
                      \qquad(i\in J).                           \tag{3}
\]
Let T be the largest count, with minimum one. The tick delay of
the suffix is constant throughout J since the lengths agree.
The reflected exchange has a constant delay in the opposite
direction by (2). In fact the two delay magnitudes agree since
the paired starts have equal p.

For a stronger test also require that the combined
\((K_i,B_i,r_{i+s})_{i\in J}\) occur somewhere on the packed lap
at the same site. Call the resulting maximum \(T_*\).

**Theorem.** For \(G=\max_j g(B,r)\), using ordinary factors
on the record clock,
\[
       T_* = O(G),\qquad
       G\le \operatorname{poly}(n,E_s)\,T_*
        \le \operatorname{poly}(n,E_s)\,T .                    \tag{4}
\]
Adding the final incomplete gap increases the ratio by at most
one. Thus the [counter](rank_singletons.py) works in deterministic
\(\operatorname{poly}(n,E_s,T_*)\) bit work. The disjointness
scanner can cost less than the full joint ratio. A large value
of T by itself gives no lower bound for that cost.

For the first inequality use a witness per shift and the
length-\(11k/8\) factors starting at offsets 0 through \(k/32\)
from the beginning of J. If two factors coincide, their B parts
force equal offsets, since both intervals contain \(J'\).
Then their r parts force equal shifts for the same reason.
This gives at least \(k/32\) different factors per shift.

### Four annotations with no joint compression assumption

The [prediction bound](rank-singletons.md#three-predictions-without-the-incoming-marks)
gives separate grammars of size polynomial in \(n,E_s\) for the
X and Y tapes at j. Denote these tapes here by L and R to
distinguish them from the packed rows. L contains \(S,S',A\),
selection and ordinary transfers. R contains selection, selected
A hits, C and selected transfers. Take four separate record
readings.

* Read L and R on each original record, retaining the preceding
  selected transfer with R.
* In each reflected record read L and R **from** the selected
  birth **through** the tick before the next selected birth,
  in reverse tick order. Put these records in reverse order.

Each is a small grammar over names of whole tick strings.
Distinguish the delimiters by finite scans. In a grammar rule
store the partial end strings and the list of completed records
between them. A join creates at most one new whole record, and
one preceding letter costs only a bounded extra context.
The forward and reflected L readings separately give B, and
both R readings separately give r, by the two palindromes.

Either pair of same-side readings gives K with one starting
mass. In the L pair every h is the corresponding reflected A
run length, including on ordinary episodes. For the R pair we
already know the selected times and their a and b, and recover
h on them from the reflected selected hits. To find the
visible ordinary episodes, recover the **entire outgoing flux**
from the two C words in that record.

Indeed the [edge clock](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
at each endpoint t is \(t+n-Q(t)=t+n-p\), exactly the start
of the matching reversed reading. A collision consumes nothing
and has flux \(-1\). Each other tick consumes a zero and all
following ones, whose count is its flux. There is a zero just
beyond the consumed interval. On ordinary episodes the flux is
\(-1\) for the first \(b-1\) ticks and \(h-1\) on the drop.
The nonzero positions together with the tick after each negative
one give the visible intervals exactly. Finally the starting
mass propagates by the sum of \(b-h\) over visible episodes.

### From offsets to one actual stretch

Apply the [offset bound with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
to B and r, separately small by the readings above. Up to the
polynomial factor it suffices to bound the number of different
offsets \(d=y-x,\ |d|\le k/32\) between two fixed length-\(2k\)
patterns beginning at x and y, whose middle k-words both
have least period greater than \(k/8\). Smaller k contribute
only one offset.

Over the fixed B pattern, each L reading has only polynomially
many annotated windows. Descend to the lowest grammar rule
containing a window. All positions within one rule straddle its
seam, and two starts at distance at most \(k/8\) would give a
forbidden period on the middle anchor. Thus each rule gives at
most 17 windows. The same holds separately over the r pattern
for each R reading. Fix one occurrence per offset and group by
these four annotations and the two initial masses. There are
only polynomially many groups. K is now fixed on each side.

In a group choose the occurrence with largest offset \(d_0\)
and take its x window as the stretch. For each d let
\(s=d_0-d\). On J the i-th left record of the d occurrence
meets the right record at index \(i-d\) relative to y. In the
chosen stretch this same right record is at \(i+s\). Hence (3)
holds with the required packed witness. Both middle anchor
windows fit inside \(J'\). This bounds the group by \(T_*\)
and proves (4).

## What many delays require

Suppose one stretch has t allowed shifts. At record
\(q=5k/16\) the strict prefixes at the starts \(q-s\) are all
distinct, and the strict suffixes at \(q+s\) are all distinct.
All have the same respective masses by K. For suffixes, splice
to the common prefix at q. Two equal starting suffixes would
give the same entire row, hence identical motion and identical
shifted r words to the end of J. Their spacing would be a
period of r on \(J'\). For prefixes start the exchange at
\(q-s\) with the common suffix at q. Equality of two prefixes
would force identical B words through the common interval,
giving a period of B on \(J'\). The margins include all these
comparisons since \(q\pm s\) range from \(k/4\) to \(3k/8\).
Exponential t therefore requires linearly many particles and
sites on **each** side by weak composition counting.

There is a further restriction on the selected episodes.
Within J call a gap free of visible ordinary episodes a blank.
Join consecutive blanks if the separating selected episode
has \(a=1\). The r bit is constant within each connected
group. Indeed for \(a=1\) the selected birth faces U and the
last discharge sends a positive amount exactly when this U
was one. A positive U at birth gives a gain, and zero U resets
the pile to one. The remaining A hits preserve that pile up
to the drop. Within a blank U stays fixed.

Outside blanks r is zero. A group touching a nonblank through
another \(a=1\) episode has its r fixed by K, since the nearest
visible ordinary episode fixes the adjacent U. If c groups
are left, the shifted r words on J have at most \(2^c\)
possibilities. They are distinct by the period condition, so
\(t\le2^c\). Except for groups at the ends, each such group
requires selected episodes with \(a\ge3\) on **both** sides.

## Checks

The [checker](rank-silent-splice.py) tests the two clock
decodings, both directions of the exchange and the full
endpoint reflection on 10,272 ordered pairs of records
through width 20. No pair there violates (1).

At width 38, site 26, inverse record starts 13,641 and 8,809
have the same starting mass 28 and length 26. Their sole visible
episode starts at offset 21 with \((a,b,h)=(1,4,2)\). The
first record has B one, the second has r one. Of the four
ordered exchanges exactly the first-left, second-right
exchange fails, in both directions of time. The reflected
records have length 24.

    python3 rank-silent-splice.py
