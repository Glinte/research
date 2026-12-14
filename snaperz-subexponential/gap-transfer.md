# An all-width transfer on prefix increments

For a supplied positive integer p, the erodible rows fixed by
\(A^p\) admit a spatial transfer graph constructible in
\(\operatorname{poly}(p)\,2.58^p\) bit work, including all its
edges. This also decides whether the accepted widths are
unbounded. Counting through width n takes
\(\operatorname{poly}(n,p)\,2.58^p\) bit work.

The [particle construction](particle-contact-transfer.md) gives
an earlier bound of \(\operatorname{poly}(p)\,8^p\). Both count
time-zero states, including shorter orbits when their period divides p.
In the packed problem the period itself is unknown and can be very
large compared with n. The graph does not supply a subexponential
counter from n.

## A single cyclic word per cut

Number cells from zero and use inverse time. At cut i put
\[
  M_i(t)=\sum_{j<i} x_j(t),\quad D_i=M_i-i,\quad
  w_i(t)=M_i(t+1)-M_i(t),\quad s_i(t)=[x_i(t)>0].
\]
By the [contact theorem](periodic-contact-transfer.md), erodibility
on a closed orbit is exactly \(\min_t D_i=0\) at every cut.
Each word w therefore fixes its surplus profile by partial sums.
By the [local rule](local-history.md), at site i with left, own
and right support \(L,S,U\), writing \(x=x_i(t)\),
\[
  w_{i+1}= S-x(1-U),\qquad x_i(t+1)=xU+S-w_i .
\]
The exterior supports are zero. At an active site \(w_i=L\).
When the site is empty, \(-w_i\) is the amount received on that tick.

Every site is active sometime, since otherwise
\(D_i=D_{i+1}+1\) throughout. At each internal cut i the
site i is also empty sometime, since otherwise \(w_i=L\) would
sum to a strictly positive number. Within a run of activity
the left support, once positive, stays positive through the
first empty tick of i. The run ends exactly on an active tick
with \(L=1,U=0\). Thus each internal word has unique cyclic blocks
\[
     (-h)\ 0^a\ 1^b\ 0^{k-1},\qquad h,b,k\ge1,\quad a\ge0 .
\]
The first tick creates a pile of h on the next tick. The site
is then positive for \(a+b\) ticks, first with L zero and then
with L one, and empty for k ticks, the last of which starts the
next block. This recovers S from w alone. In particular no
separate right requirements are stored.

## All choices on one block

On the last b active ticks U must be \(1^{b-1}0\).
On the first a mark a set T of positions with U zero. These
are the T choices among the [peaks](gap-walks.md) with L zero
and S one. At any tick with U zero it becomes positive exactly
if \(x>1\). During a run with S zero the bit U is unchanged,
including the step to the next active tick.

Let c say that U is zero on the first active tick and d that
it is zero just after the last active tick. Match d to the next
block's c. The allowed choices are as follows.

* For \(a=0\), take \(c=[b=1]\) and \(d=[h=1]\).
* For \(a>0\), one special choice at \(h=b=1\) marks all a
  positions and gives \(c=d=1\).
* Otherwise, including the other choices when \(h=b=1\),
  mark any subset with no consecutive positions. Forbid the
  first position if \(h=1\) and the last if \(b=1\). The flags
  c and d indicate whether the first and last are marked.

Indeed during the first a ticks x increases by one at every
unmarked tick and resets to one at a mark. A mark with x one
forces another zero U on the next tick. This persists through
the first tick with L one and ends the run there. Working
backwards, x one at a mark requires either a previous mark
with the same value or the initial unit pile. This gives
exactly the special choice. In the remaining case each mark
has x at least two and forces the next U positive. The final
b ticks hold x fixed until the last discharge. For \(a>0\)
in this case x there is one exactly when the last of the a
ticks was marked. This proves necessity and sufficiency of the
list for the local rules.

Compute \(w_{i+1}\) by the displayed recurrence. Test contact
by starting partial sums of both words at the same negative tick
of \(w_i\). Since x is zero there, the minimum outgoing partial
sum must equal the incoming minimum plus one. If the test passes,
the normalized profiles satisfy \(D_{i+1}=D_i+x-1\) everywhere.
The right support, if nonzero, has the block form just proved for S.
In fact while U is positive it persists through ticks with S zero,
and once S is positive it stays so until U first becomes zero.
A birth of U produces a negative outgoing increment. The final
active tick of each S run forces some zero of U. Thus an
identically zero outgoing word means U is identically zero,
and the path ends. A nonzero word determines U uniquely.

At the head \(s_0=1\) and \(x_0'=1+x_0 s_1\). At width one
go straight to the zero word. At larger widths consecutive
empty ticks of site one would trap it empty forever, so
\(k=1,a=0\) at cut one. Moreover \(h_{\rm next}=b\).
All first words are thus cyclic compositions of p into parts
\(b+1\ge2\), with the time origin specified. These are valid head
choices and have contact since the head resets to one.

This proves that accepting paths correspond bijectively to the
desired time-zero states. On a path the differences of successive
prefixes recover the entire trajectory with its total mass equal
to its width. Conversely the trajectory fixes every choice. Use
a separate width-zero source and include the empty row once.
As in the [contact transfer](periodic-contact-transfer.md), time
rotation gives an exact weighted quotient by keeping multiplicities
of raw choices into each orbit. At the head one can simply use
each linear composition once with weight equal to its first part.
Indeed its first block contains time zero, with that many choices
of position, even for a repeated composition.

## Restrictions from the preceding cell

These hold on **all reached internal words**, even before testing
whether they can ever reach the terminal. The partial path already
includes the site to the left of the current one and a consistent
support history of the current site.

Neither k nor a equals 2 or 4. To see it first consider \(k>1\).
At the first empty tick the left site is positive and has pile one,
since otherwise it creates a new pile immediately. On the preceding
tick it must therefore already have pile one with its own left
neighbor positive. This neighbor stays positive into the first
empty tick, so the left site vanishes on the second empty tick.
It must be positive with pile at least two on the last empty tick.
This excludes \(k=2\). The penultimate empty tick must also have
left support zero, since an active left site facing an empty site
resets to at most one. For \(k=4\) this gives a zero run of length
two on the left, already excluded. The head has no empty ticks.
Every positive a is a full zero run of that left site, proving
the same exclusions.

Write \(r=0\) if \(a>0\). If \(a=0\), let r count the consecutive
active ticks of the left site up to and including the tick \(-h\),
capped at five. Use five for perpetual activity. Let \(f,r\)
denote the next and current values respectively, and write H
for the next h. The restrictions needed are

| Gap | Next r | Conditions |
|---|---|---|
| \(k>1\) | \(f=0\) or \(1\) | \(r\notin\{2,4\}\) |
| \(k=1\) | \(f=0\) | if \(r>0\), then \(H\le b\) and \(r+H\notin\{2,4\}\) |
| \(k=1\) | \(f=\min(5,r+b+1)\) | \(H\ge b\), with equality if \(r>0\) |

Here is the proof. In an active run of the left site its own
left neighbor is absent initially and then present, as above.
For \(r>0\), at the current birth tick this neighbor is still
absent, since the left site resets to one. Hence all r ticks
counted so far belong to that absence. For \(r=0\) the left
site starts a new active run on the first of the b ticks.
During those b ticks its pile increases by exactly the number
of absences of its own left neighbor.

If \(k>1\) its pile at the end must be one, so there were no
such absences and a positive r is the whole initial absence,
up to the cap. The penultimate empty tick gives \(f\le1\).
If \(k=1\) the pile at the end is \(1+H\). For \(f=0\)
the neighbor is present at the next birth, so when \(r>0\)
exactly H more ticks of absence occurred and the total duration
cannot be 2 or 4. For \(f>0\) the neighbor is still absent at
that birth, so all b ticks increase the pile and the left site
continues without a break. The head case has \(r=f=5\) and
satisfies the last line directly.

## Counting the generated edges

Give each block with its marks the weight \(t^{2a+b+h+2k}\),
where \(t=6226/10000\), and set \(z=t^2\). The cyclic total
weight is exactly \(t^{2p}\) since \(\sum h=\sum b\).
In forming an upper bound we allow any lengths satisfying the
restrictions, without enforcing this equality or contact.

Use 24 states \((r,v,c)\) where \(v=[h=1]\). For the next
state write \((f,w,d)\) where \(w=[H=1]\). Split the transition
weight as follows, summing over positive b and H compatible with w.

1. Sum \(z^a\) over marked choices with \(u=[b=1]\) and the
   specified flags. For \(r>0\) the sum is \([c=u,d=v]\).
   Otherwise put
   \[
        K=\frac{z}{1-z}-z^2-z^4,\qquad
        C=\begin{pmatrix}1&1\\1&0\end{pmatrix},\qquad
        P=z(I-zC)^{-1}-z^2 C-z^4 C^3 .
   \]
   The sum is \(P_{cd}[cv=du=0]+K[u=v=c=d=1]\).
   Indeed the number of independent mark lists of length a with
   those endpoints before the pile restrictions is
   \((C^{a-1})_{cd}\). The K term is the extra all-marked choice.
2. Multiply by \(t^{b+H}\) and sum over k with weight \(z^k\)
   under the table. The unit gap has weight z, all longer
   allowed gaps have combined weight \(K-z\).
   This counts H at the **next** block, so on the circle each
   h contributes once.

For the resulting nonnegative matrix B the
[exact check](gap_transfer_bound.py) gives a positive integer
vector y with \(By<y\) coordinatewise. It buckets b and H at
\(1,2,3,\ge4\). For two values in the last bucket the diagonal
weight is \(t^8/(1-t^2)\), and strict inequalities split the
remaining weight equally. The other comparisons are fixed in
their buckets. All series converge since \(z+z^2<1\).

Consequently \(\sum_{m\ge1}\operatorname{tr}(B^m)\) converges,
by scaling coordinates by y and bounding the resulting maximum
row sum strictly below one. This series includes every marked
cyclic source with a distinguished block. There are at most p
choices for its time offset. The total number of complete local
choices before contact tests is therefore
\(O(p\,t^{-2p})\), with \(t^{-2}<2.58\).

To achieve this bound, generate only reachable words. At each
word try the two initial flags. Scan the blocks backwards to
compute which entrance flags can close to that initial flag.
Each allowed pair of flags has a nonempty family of marks,
testable in constant time from a and the two pile comparisons.
Generate the independent subsets with those endpoints by
increasing positions, with polynomial delay. During the forward
search visit only prefixes with feasible remaining flags. This
costs polynomial work per complete choice plus polynomial work
per source, including sources with no choices. Each reached
source comes either from a choice or from the at most \(2^p\)
head patterns. Words and arithmetic use polynomially many bits
per edge, and a trie suffices for deterministic indexing.

Reachability and cycle detection on the trimmed graph settle
bounded width. Dynamic programming through width n uses integers
of polynomial bit length in n and p, since even partial paths
have at most exponentially many choices in p per step. No claim
is made that writing all coefficients of a finite series of
unknown degree fits the graph construction bound.

## Checks

Run `python3 -m unittest test_gap_transfer`. The
[tests](test_gap_transfer.py) compare the [generator](gap_transfer.py)
against all right supports through period ten, both versions of
the graph against the independent particle polynomials through
period fifteen, and the extra restrictions on every reachable
profile in the period-21 quotient.

| p | Rotation classes including source and sink | Classes reaching acceptance | Maximum width |
|---:|---:|---:|---|
| 21 | 15,811 | 146 | Unbounded |
| 22 | 11,088 | 26 | 19 |
| 23 | 3,022 | 2 | 1 |
| 24 | 7,604 | 22 | 17 |
| 25 | 13,078 | 6 | 5 |
| 26 | 178,002 | 240 | Unbounded |

Reproduce each line with
`gap_graph(p, max_frontiers=300000).all_width_summary()`.
A budget result is inconclusive. The [particle audit](particle-arch.md)
has the same finite versus infinite classifications with different
graphs. The corresponding examples include the
[period-21 family](period21-erodible-family.md) and
[period-26 code](period26-code.md).
