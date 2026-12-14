# Synchronizing the next ranks at repeated excursions

The [spacing bound](rank-strip-density.md) gives many nearby
copies of the same complete free excursion. Consider the ranks
just **beyond** the strip that distinguishes those copies.
They impose a further test.

* Either the same motion of these extra ranks occurs on
  exponentially many copies, so only the narrow strip changes
  anywhere in the enlarged prefix.
* Or we can distinguish exponentially many returns by looking
  at just \(O(d/\log d)\) **individual collision edges** on
  the extra ranks. The motions there are periodic and the
  returns have many different residues even after fixing time
  modulo every integer up to a small multiple of d.

Here d is an adjustable bound on the width of the changing
strip. Exponential in this statement means exponential in d.
The extra ranks can have any prescribed constant multiple
of this width. Their intervals for the different strips can
be made disjoint. The result uses one fixed packed trajectory.

## An observation on isolated periods

Take ordinary outputs. For a finite connected autonomous piece
of r particles on a time interval of length at least \(4^r\),
write P for its isolated period. Connectivity means each internal
rank cut meets on the interval. Use absolute sites and pad the
piece by empty sites outside. For each internal site edge e
let \(p_e\) be the primitive period of the collision bit there,
one if both adjacent sites are never simultaneously occupied.
Then
\[
             P=\mathop{\rm lcm}_e p_e\le4^r.                 \tag{1}
\]
Indeed the piece is Catalan relative to its first site by the
[maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
It completes at least one full period. If two cyclic shifts have
the same entire collision history, their excesses agree by the
[mask decoder](rank-strip-entropy.md#recovering-pile-excesses).
Any remaining difference would be a permanently isolated
singleton, impossible in a connected nonsingleton piece.
Singletons have period one. This proves (1), including at odd
ambient widths.

We use a small common clock
\[
             L=\mathop{\rm lcm}(1,\ldots,\lfloor\beta d\rfloor)
             \le 2^{4\beta d}
\]
for a constant \(\beta>0\). An empty list gives one. For the
elementary bound, when passing from k to \(2k\) the quotient
of the two least common multiples divides
\(\binom{2k}{k}\). Each newly crossed prime power gives one
factor of its prime by the factorial formula, and at most one
power per prime is crossed. Sum the log bounds \(2k\) along
powers of two, rounding up the target once.

## What must happen at most marked outputs

Let M count the [productive types](rank-gap-root.md).
Suppose \(\log M=o(n)\), and let A be any selection of
\(m\ge 2^{\epsilon n}\) ordinary outputs on the packed lap.
As in the spacing bound we may also restrict all the ranks
and intervals to the forest below a single vertex occurrence v
when A is inside its leaf interval. In that case the outer
rank limit is the cut of v. Otherwise it is n.

Fix \(0<\theta<1\), a positive integer K and any sequence
with
\[
            \log(2+M/n)=o(d),\qquad d=o(n).
\]
There are positive constants \(c,\beta,C\) depending only
on \(\epsilon,\theta,K\). At all but \(o(m)\) marked outputs
t one of the following two alternatives holds on at least
\(c n/d\) disjoint intervals of ranks \((a,u]\). On each,
use a split b with
\[
       c d\le b-a\le d,\qquad Kd\le u-b\le Cd.
\]
We call \((b,u]\) the buffer. All rank bounds below refer to
the same choice of t. Constants may be decreased or increased
to apply uniformly.

Each interval has at least \(2^{cd}\) copies of the same
**complete** free excursion at cut a. They lie inside an
interval Z where both b and u stay free if present, with
all rows through b distinct. On all these excursions

* the positions through a agree on all aligned outputs,
* the rows on ranks \((a,b]\) differ at **every** aligned
  output, and this strip has isolated period at most \(4^d\),
* each excursion contains a subinterval X at a common offset,
  with one of these X containing t. Each X has between H
  and \(2H\) marks for some \(H\ge m^{1-\theta}\),
* the starts of X agree modulo L, and the interval from the
  earliest X start through the latest X end contains at most
  \(H2^{Cd}\) marks and at most \(|X|2^{Cd}\) outputs.

The additional conclusions are as follows.

**A. The buffer agrees.** The full history through rank u
on the complete excursions agrees everywhere outside
\((a,b]\). In particular there are at least \(2^{cd}\)
distinct local changes with both sides fixed, including
the history at the chosen mark. No agreement beyond u is
asserted.

**B. Few edges distinguish the returns.** The buffer is a
list of connected isolated pieces throughout Z. Some of them,
of total mass at least \(cd\), have widths
\[
              \tfrac12\log(\beta d)< r\le Cd.
\]
Each of these pieces has
\[
                 P/\gcd(P,L)\ \ge\ 2^{c r}.                 \tag{2}
\]
Only \(Cd/\log d\) individual site edges in the buffer are
needed to obtain at least \(2^{cd}\) different tuples
of collision words on the X copies. Each selected edge
has at least \(d^c\) different words there and some
prime power exceeding \(\beta d\) in its primitive
period. These prime powers are pairwise coprime
**within each buffer**.

In fact the edges can be chosen on the indicated pieces,
each of which shows at least \(2^{cr}\) different tuples.
One period of the particular piece, starting at each X start,
suffices to read all its words. Each X is much longer than
all these periods. Thus in alternative B the varying strip
can be distinguished using only the motions of a few edges
outside it, even after imposing the common congruences.

At different rank intervals for t, the Z intervals are nested
as in the [marked spacing theorem](rank-strip-density.md#statement).
In B the measured site edges are disjoint between buffers as
well. Both alternatives are necessary-pattern tests. We have
no estimate excluding either one on the packed trajectories.

## Making room for the buffers

Use the proof of the spacing theorem, with constants there
written \(\gamma,\rho,C_0\). At a marked output t descending
in the forest, a visited bin has a top Z of width b and a
bottom X of width a. The retained bins number at least
\(\gamma n/d\), with at least \(2^{3\gamma d}\) members in
each of the groups before removing the two end members.

On the same path going upward from Z take the first vertex
of width at least \(b+Kd\), using its width u. Omit the
bin if no such vertex exists or if \(u-b>C_1 d\). The
first reason costs at most \(K+2\) bins. For the second,
the crossing edge increases the width by more than
\((C_1-K)d\). There are at most \(n/((C_1-K)d)\) such
edges on a path. Each edge can be charged from at most
\(K+2\) bins, since its lower width is still below \(b+Kd\).
Taking \(C_1\) sufficiently large retains a positive
multiple of \(n/d\) bins.

This choice above Z is common to **every** member of the
same Z occurrence. On Z every edge from its type up to
width u contributes the
[right pieces](rank-gap-tapes.md) of its parent. All those
pieces are autonomous and separated at their exteriors.
Each has width \(r\le C_1 d\) and was connected on the
parent leaf interval. Since
\[
              |Z|\ge |X|\ge m^{1-\theta}>4^{C_1d},
\]
it is still connected on Z. Indeed its periodic orbit
ran throughout the parent leaf interval and it completes
at least one full lap on Z. The pieces partition the
buffer, their histories in Z are fixed, and their periods
satisfy (1). The site coordinates used by the pieces are
the actual ones. This step uses small **increment widths**
only on the path through the buffer. It places no bound
on periods elsewhere on this path.

## Nearby copies with one common clock

Put \(\lambda=\gamma/10\). Choose \(\beta\) so that
\(4\beta\le\lambda\). We explain the selection of nearby
members carefully, to retain the actual mark t.

Use each group of \(k\ge2^{3\gamma d}\) members in a
bin, before any deletions depending on t. Drop its two end
members as in the spacing proof. In chronological order
partition the remainder into blocks of
\[
                        N=2^{\lfloor7\lambda d\rfloor}
\]
members, dropping a final incomplete block. The discarded
fraction is \(o(1)\). Now work with a block and a buffer
as above. The buffer has period
\(P_*=\mathop{\rm lcm}_{\text{pieces}} P\) on Z.

Group the X starts by residue modulo L. Within one residue
call two starts equivalent if they agree modulo \(P_*\).
On all complete excursions at equivalent starts the entire
buffer agrees, since Z contains the complete excursions and
the offset of X is fixed.

If a residue of L has at least \(2^{3\lambda d}\)
equivalence classes, keep the residue for the argument below.
Otherwise retain in that residue only classes of at least
\(2^{2\lambda d}\) members. These classes give A. There
are at most \(2^{6\lambda d}\) discarded members in a
block since \(L\le2^{\lambda d}\). Again the discarded
fraction is \(o(1)\).

In each bin the top occurrences are disjoint, and the
groups inside each top partition its marks. The counts
of marks in the members of a group are within a factor
two of one another. Hence the number of discarded pairs
of a mark and a bin is \(o(mn/d)\). At all but \(o(m)\)
marks we lose only \(o(n/d)\) bins. On the other retained
bins the block containing the chosen X fits within the
N preceding and N following copies around that X. This
uses \(N\le2^{\gamma d}\), so both spacing bounds apply.

## Assigning the large prime powers to collision edges

Consider a residue with at least \(2^{3\lambda d}\)
classes. Write its starts as \(s_0+Lh\) with integer h.
Equality of the buffer histories is precisely equality of h
modulo
\[
           Q=P_*/\gcd(P_*,L).
\]
In fact equality on X gives a full period comparison on
every piece. The least common multiple of the reduced
edge periods \(p_e/\gcd(p_e,L)\) is Q by (1).

For each prime dividing Q take its maximal power in Q
and assign that factor to **one** edge attaining it in
its reduced period. Write \(q_e\) for the product assigned
to e. These products are pairwise coprime, divide the
corresponding reduced periods and multiply to Q. For
each prime assigned, the corresponding full power in
\(P_*\) exceeds \(\beta d\) and divides \(p_e\).
Consequently there are at most
\[
           \frac{\log P_*}{\log(\beta d)}
            \ \le\ \frac{2C_1 d}{\log(\beta d)}               \tag{3}
\]
edges with \(q_e>1\), once \(\beta d>1\).
The projections \(h\bmod q_e\) together take at least
\(2^{3\lambda d}\) values on the starts, by the
Chinese remainder theorem.

We can impose the claimed spread on both individual edges
and pieces without losing all this information. First drop
edges whose projections take fewer than \(d^\delta\)
values, using a fixed \(\delta>0\) small enough.
By (3) the product of their alphabet sizes is at most
\(2^{\lambda d}\). Next drop pieces where the joint
projection to the surviving edges of that piece takes
fewer than \(2^{\delta r}\) values. For smaller
\(\delta\) if necessary this costs at most
\(2^{\delta C_1 d}\le2^{\lambda d}\). Thus the remaining
tuple takes at least \(2^{\lambda d}\) values.

On one surviving piece the product of the assigned
\(q_e\) divides \(P/\gcd(P,L)\). Hence (2) holds there
with \(\delta\) in place of c. Also \(4^r\ge P>\beta d\).
By \(P\le 4^r\) again the surviving pieces have total
mass at least \(\lambda d/2\). At each edge a full period
of its collision word at a start identifies the start
modulo \(p_e\), so it identifies \(h\bmod q_e\).
This gives every assertion about actual observations,
without requiring different primes on the same edge to
be independent observations.

Finally thin the remaining bins to disjoint intervals
\((a,u]\). Each extends from a position inside its bin
by at most \((C_1+1)d\), so a fixed fraction suffices.
At least half have the same alternative. Their buffer
site intervals are disjoint by spatial order and the
free cuts on the common output t. Adjusting constants
gives the assertion.

## Consequences for a growth bound

Suppose \(d=d(n)\) satisfies the two scale assumptions
and M is subexponential. The following two exclusions
together would imply subexponential p.

1. For some fixed K, rule out A with the stated number
   and size of excursions, for all choices of positive
   constants. Use all outputs as marks.
2. On the occurrence path of an output, take the right
   pieces of the parents of its successive edges. Bound
   the sum
   \[
        \sum_{\substack{\text{such pieces}\\
           \frac12\log(\beta d)< r\le Cd}}
                    \log\big(P/\gcd(P,L)\big)=o(n)            \tag{4}
   \]
   for each fixed \(\beta,C>0\). It suffices that both
   exclusions hold on the same positive fraction of the
   outputs, with (4) uniform there.

Indeed on B the disjoint buffers alone supply a linear
lower bound in (4). The rank ranges of all pieces on
one path are disjoint. In particular (4) would follow
from a uniform \(o(r)\) bound on the log periods of just
these intermediate widths. Very large isolated components
and all prime powers up to \(\beta d\) can be ignored in
this test.

There is also a version for the [two-mask counter](rank-local-pairs.md).
As in the [marked application](rank-strip-density.md#a-test-using-a-site-beyond-all-the-selected-strips),
one need only check sets of disjoint fresh starts at a single
site in the right part of one nonleaf vertex occurrence.
Use that vertex's children as roots. Then both the buffers
and the varying strips are **strictly to the left** of
the source of the fresh words, and no periods on the path
above those roots enter (4). The corresponding exclusions
for every exponential marked set would imply subexponential
factor ratio and hence subexponential counting under the same
M assumption. These exclusions remain open.

## Finite checks

The [period audit](rank_strip_clocks.py) measures a buffer by
literal isolated iteration and assigns the reduced prime powers
to edges. The [checks](test_rank_strip_clocks.py) verify (1)
and the assignment on all Catalan rows through width eight,
including disconnected rows. They also replay two packed
examples using all the indicated free outputs and checking
both flanking contacts.

| Width | Cuts a, b | Z start | Z length | Excursion starts | Duration | Buffer period |
|---:|:---|---:|---:|:---|---:|---:|
| 34 | 16, 30 | 2372 | 1878 | 2376, 2846, 3314, 3784 | 435 | 2 |
| 33 | 12, 22 | 25781 | 428 | 25957, 26027 | 17 | 453 |

Use \(u=n\) in both rows. At width 34 the final four ranks
agree throughout the four excursions. At width 33 the starts
agree modulo two but differ modulo 453. The collision on
sites 22 and 23 distinguishes them on the second output.
The isolated period here exceeds the whole length of Z.
These examples check the two effects of timing. They do
not illustrate the asymptotic size or length guarantees.

    uv run --locked pytest -q test_rank_strip_clocks.py
