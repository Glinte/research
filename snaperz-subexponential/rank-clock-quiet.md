# Seven cuts with no change of adjusted mass

An occupied episode begins with pile h and ends with b
consecutive ticks of collision with the left neighbor.
Call the transition into the episode **charged** when
\(h\ne b\). We use the [adjusted terminal](rank-prefix-input.md)
to see an effect across a fixed number of consecutive sites.

**Local bound.** Take any width n, any receiving site
\(7\le r<n\), and any k consecutive rows of the inverse
packed lap. Suppose sites \(r-6,\ldots,r\) have no charge
on the transitions between these rows. There are only
\(\operatorname{poly}(n)\) possible k-words of
\[
           P_r=\sum_{i<r}x_i,\qquad
           M_r=[x_{r-1}>0][x_r>0] .
\]
The bound is independent of k and applies even when pooling
such intervals from all Catalan cycles at width n. After
trimming \(4(n+2)\) rows at each end, \(P_r\) has a period
at most \(n+2\) whenever the remaining length is at least
\(4(n+2)\).

In particular, for either word on one lap its factor ratio
is at most
\[
             \operatorname{poly}(n)+\sum_{i=r-6}^r A_i ,
\]
where \(A_i\) counts charges at i. Indeed each charge can
occur inside at most k windows of length k. The seven-cut
bound itself places no condition on how many particles can
cross a cut, nor on the incoming motion to the left of the
seven cuts.

## Two adjacent cuts

Number sites from zero. Write \(S_i=[x_i>0]\). At a receiving
site i put \(y_i=0\) on empty ticks and use the number of
remaining left collisions, including the current tick, on
occupied ticks. Use \(y_i=1\) if permanently occupied on a
cycle. Then \(S_i=[y_i>0]\). Indeed an occupied pile empties
only on a left collision with its right neighbor absent.
Once present, its left neighbor persists through this drop.
Permanent occupancy forces a permanently empty left neighbor
since collisions increase \(P_i\) without bound otherwise.

On an interval \([A,B]\) with no charge at i, the adjusted
mass \(m_i=P_i+y_i\) is constant and at most n. On occupied
ticks \(P_i\) increases by the collision bit and \(y_i\)
decreases by that bit. At a birth the decrease of \(P_i\)
is h and the new \(y_i\) is b. The upper bound follows by
following the remaining collisions to the drop on the full
cycle.

On consecutive uncharged sites set \(c_i=m_{i+1}-m_i\).
At every tick
\[
              x_i=c_i+y_i-y_{i+1}.                         \tag{1}
\]
On a tick with \(S_i=1\), the next \(y_{i+1}\) equals
\(y_{i+1}-1\) if positive, and \(x_i-1\) if zero.
An empty i has \(y_{i+1}=c_i\). Also at a birth at i
inside the interval we have \(x_i=y_i=h=b\), hence
\(y_{i+1}=c_i\).

Here are the consequences for a complete episode at i.
Include the empty ticks immediately before and after the
episode in the interval. Let a count initial ticks with
\(S_{i-1}=0\), let \(m=a+b\) be its length, and let q
count **nonfinal** discharges, meaning ticks with
\(S_{i+1}=0\) before the drop.

* During the a initial ticks \(y_i=b\), so \(y_{i+1}\)
  counts down modulo \(c_i+b\) starting at \(c_i\).
  On the first collision it equals \(b-1\). Indeed the
  remaining b ticks must have the right neighbor present
  except at their last tick.
* Consequently
  \[
                   m=c_i+1+q(c_i+b).                      \tag{2}
  \]
  The first discharge is at offset \(c_i\), and every
  nonfinal one resets the countdown to \(c_i+b-1\).
  In particular an **ordinary** episode, with \(a=0\),
  has \(h=b=m=c_i+1\).

If \(c_i>0\), empty ticks at \(i+1\) are isolated. At such
a tick (1) gives \(x_i=c_i+y_i>0\), so \(y_i\ge1\) and
the next tick receives at least one particle. Each drop
at i sends \(c_i\) since \(y_i=1,\ y_{i+1}=0\) there.
This creates a **selected** episode at \(i+1\), meaning
its initial left absence a is positive. Its b and h equal
\(c_i\), and its a is the following empty stretch at i.
Conversely a birth at \(i+1\) with its left neighbor
absent must come from such a drop.

## How a simple history travels to the right

Knowing a \(P_i\) word suffices to continue through the
uncharged strip to \(P_r\) with only the initial row on
\([i,r)\) and \(y_r\). Indeed the incoming flux is
\(P_i-P_i'\), with prime denoting the next tick. All the
other data follow by the [strip update](rank-prefix-input.md#exact-evolution-on-a-strip).
This costs only polynomially many choices for bounded width.
Also \(M_r=[P_r'=P_r+1]\), apart from one final bit.

For periodicity the continuation works one site at a time,
even on a long strip. Suppose \(P_i\) has period p on an
interval of length at least \(2p+1\).

* If i is sometimes empty, the word \(y_i=m_i-P_i\) has
  a zero among its first p ticks. There and p ticks later
  the two entries \((x_i,y_{i+1})\) are both \((0,c_i)\).
  The update on these two piles is the isolated inverse
  sweep plus the incoming flux on the first pile. It is
  injective for given flux. Thus the agreement propagates
  forwards and backwards over the entire overlap, giving
  period p for \(P_{i+1}\).
* Otherwise \(P_i\) is nondecreasing and periodic, hence
  constant. The same two piles evolve in isolation with
  constant total \(\lambda=m_{i+1}-P_i\le n\). The first
  pile runs through \(1,2,\ldots,\lambda\) cyclically.
  Thus \(P_{i+1}\) has period \(\lambda\).

This proves the continuation of a short period on the
same interval with no further trimming.

## The list of six differences

Use \(c_i\) from \(i=r-6\) through \(r-1\). The following
cases exhaust the list. We exhibit a \(P_i\) with polynomially
many possible words and a short period on the trimmed interval,
then use continuation.

**Negative or vanishing differences.** If \(c_i<0\), site i
never empties by (1). Thus \(P_i\) is constant followed by
at most n increments by one. If \(c_i\in\{0,1\}\) and
\(c_{i+1}=0\), site \(i+2\) can have no birth. Indeed at
a putative transfer into empty \(i+2\) we must have
\(x_{i+1}=y_{i+1}>1\). Then \(x_i=c_i+y_i-y_{i+1}\ge0\)
forces \(y_i>0\). Site \(i+1\) must drop on this tick,
contradicting \(y_{i+1}>1\). Whenever \(i+2\) is occupied,
\(i+1\) must be occupied too by (1). Hence \(P_{i+2}\)
has at most n initial increments followed by a constant.

**Two positives with a successor.** Write
\(c_{j-2}>0,\ c_{j-1}=d>0,\ c_j=e\ge0\). Empty ticks at
\(j-1\) and j are isolated. A zero at \(j-1\) strictly
after A starts a selected episode at j with \(a=1,\ b=d\)
if the next tick is observed. In fact its left neighbor
returns immediately and then persists through the episode.
If the drop and following tick are observed, (2) gives
\[
                       d=e+q(e+d).
\]
Thus \(e=d\) or \(e=0\).

If neither holds, such a zero can only occur in the final
\(n+2\) ticks and can occur at most once after A. A second
zero would require the first selected episode to have ended
since its left neighbor cannot drop during that episode.
This bounds the possibilities for \(P_{j-1}\) by a polynomial.
Specify the zero locations, including a possible zero at A,
the mass on entering each positive run and the length of
its final collision segment, at most n. The mass is constant
on the trimmed interval.

Otherwise we need only consider \(e=d\), or \(e=0,d>1\)
since \(d=1,e=0\) was already handled. Each complete
episode at j is either selected of length \(d+1\) or
ordinary of length \(e+1\). In the second case \(e=0,d>1\)
ordinary episodes are impossible, since every birth has
pile at least d by (1) applied at the preceding empty tick.
So **all complete episodes have length \(d+1\)** and their
gaps have length one.

For \(e=d\), \(y_{j+1}\) reads \(d,d-1,\ldots,0\) in
each episode, and d in the empty gap. Use \(P_{j+1}\).
For \(e=0,d>1\), \(y_j\) reads \(d,d,d-1,\ldots,1\)
in each episode and zero in the gap. Use \(P_j\).
These periods are \(d+2\). An end portion of an episode
uses at most \(n+1\) ticks since \(j-1\) can be absent
only on its first tick and the hit suffix is bounded by n.
Such portions have only polynomially many readings of
\(P_j\) by the same run description, and therefore of
\(P_{j+1}\) by continuation. These choices and the
lengths of the end portions suffice even on short intervals.

**Alternation.** If none of these cases occurs, the first
five differences alternate between positive and zero.
Since two consecutive zeros are excluded, somewhere there
are five consecutive entries
\[
                        c,\ 0,\ e,\ 0,\ g
              \quad(c,e\ge2,\ g>0).                       \tag{3}
\]
Let c be at i. We show that site \(i+1\) has at most one
drop strictly after A, and only within \(n+5\) ticks of B.
Since its empty ticks are isolated, \(P_{i+1}\) again has
polynomially many words and is constant on the trimmed
interval.

Suppose such a drop occurs at t, with enough time either
to see \(n+5\) more steps or to see another drop at this
site. The following events are forced.

1. Site \(i+2\) is occupied at \(t-1\). Indeed site \(i+1\)
   could not have been born at t with \(y_{i+1}=1\), since
   the birth amount is at least c. Its previous \(y_{i+1}\)
   is two, since if it stayed one then i would be empty
   at \(t-1\) and \(y_{i+1}=c\) there. Thus the previous
   tick was a left hit without a drop.
2. Site \(i+2\) is empty at \(t,t+1,t+2\). The first
   zero gives the drop. The drop sends zero and no further
   transfer can come through the empty tick \(t+1\) at
   \(i+1\). Site \(i+1\) is reborn at \(t+2\) with pile
   at least c. It must be selected. An ordinary birth
   facing empty \(i+2\) would drop at once, impossible
   with birth pile greater than one. Thus its pile is c.
3. At \(t+3\) site \(i+2\) begins an ordinary episode
   with \(h=c-1\). This gives \(e=c-2\). Meanwhile
   \(i+3\) started a selected episode at t with \(h=e\)
   and exactly three ticks of initial left absence.
   Its first tick sends \(e-1\) to \(i+4\), giving
   an ordinary episode there with \(g=e-2\).
4. Apply (2) at \(i+3\). We get
   \(3+e=1+qe\), so e divides two. Thus \(e=2\) and
   \(g=0\), a contradiction.

For the shorter observation ending at another drop,
the birth at \(t+2\) cannot immediately drop. The new
episode at \(i+2\) then prevents a drop at \(i+1\) until
it ends. Likewise \(i+2\) cannot drop during the remaining
e hits at \(i+3\). Thus the episodes used above are
complete in this case too. This proves the claimed bound
on drops and finishes the local proof.

## A common subexponential period on most of a row

Let z count the **different sites** charged anywhere on
the transitions of an interval of L rows. This count can
be much smaller than the number of charges. Suppose
\(L\ge12(n+2)\). Trim \(4(n+2)\) rows on either side as
before, calling the result the core.

There is a period
\[
                        D=\exp(O(\sqrt{n\log n}))
\]
shared by all but at most \(8(z+1)\) of the physical pile
histories on the core. More precisely, for each maximal
uncharged run of sites \([l,r]\), all \(P_i\) for
\(l+6\le i\le r\) can use D. The core is allowed to be
shorter than D.

**Proof.** In each such run start with the local proof on
the first seven sites. Use its constant source or its
period \(d+2\) in the two-positive case, then continue
one site at a time all the way to r. At each step the
period stays the same or can be replaced by a rotation
period \(\lambda\le n\). Every individual period in this
construction is at most \(n+2\), so continuation always
has enough ticks.

The sum of all the periods introduced, counting each
only at its introduction, is \(O(n)\). Indeed charge
a rotation period \(\lambda\) to the mean of \(x_i\)
over the core, where i is the site undergoing the
rotation. That mean is at least \(\lambda/4\) by the
complete traversals of \(1,\ldots,\lambda\). Each i
is used at most once.

For an initial period \(d+2\) at j or \(j+1\), use the
mean of \(x_{j-1}\). At every tick (1) gives
\[
                     x_{j-1}\ge\max(0,d-y_j).
\]
On each full episode and following gap, \(y_j\) includes
\(d,d-1,\ldots,0\), whether the episode is ordinary or
selected. Thus \(x_{j-1}\) contributes at least
\(d(d+1)/2\) per \(d+2\) ticks in such a block. Complete
blocks cover at least half the core, giving a mean at
least \(d/6\). These sites too are distinct. The means
of all the piles sum to n. Constant sources cost at
most n in total.

Take D to be the least common multiple of the introduced
periods. For \(h=\lceil\sqrt{n\log(2n)}\rceil\), periods
above h contribute at most \(O((n/h)\log(2n))\) to its
logarithm. The others contribute \(O(h)\). Indeed for
\(U(b)=\operatorname{lcm}(1,\ldots,b)\) one has
\[
                   U(2b)/U(b)\ \mid\ {2b\choose b}.
\]
Each prime power newly appearing in \((b,2b]\) adds
one copy of its prime, present in the binomial by the
factorial valuations at that power. Iterate over powers
of two to bound \(\log U(h)\).

Finally \(x_i=P_{i+1}-P_i\) gives the claimed physical
histories. Site zero and the z charged sites are exempt,
as are at most seven sites per uncharged run. This gives
the stated exception count.

### How many sites must change on the packed lap?

Take any L consecutive rows of the packed orbit without
a repeated phase, in particular any interval through the
tick before the first return. Set \(s=\min(n,8(z+1))\).
Then
\[
 \begin{split}
        L&\le 12(n+2)+\exp(O(\sqrt{n\log n})){n+s\choose s},\\
   \log L&=O\left(\sqrt{n\log n}
                 +(z+1)\log\frac{2n}{z+1}\right).
 \end{split}
\]
Indeed at a fixed residue modulo D all nonexempt piles
agree across the core. The exempt piles have total at
most n. There are at most the displayed binomial number
of choices for them, and every full row is distinct.

Thus **every interval with charges confined to \(o(n)\)
sites has subexponential length**, however often these sites
are charged. In any interval of length \(2^{\epsilon n}\)
or more, linearly many sites must each be charged on
exponentially many separate subintervals. Split into
blocks of length \(\lfloor 2^{\epsilon n/2}\rfloor\).
Each complete block needs at least \(c_\epsilon n\)
different charged sites by the bound. Counting incidences
gives at least \(c_\epsilon n/2\) sites each charged on
at least a \(c_\epsilon/2\) fraction of the blocks.

The common period statement uses only the local motion.
The length estimate uses the actual orbit through its
lack of repetitions. Neither controls how complicated
the charges can be when many sites receive them.

## Why six cuts are different with an external input

The local proof allows an arbitrary driver to the left of the
uncharged strip. For six cuts this freedom allows arbitrarily
many different output histories, even with Catalan rows in the
[alternating sectors](support-alphabet.md#two-ticks-at-even-width).
This example concerns a driven strip. It gives no lower bound
on a packed lap.

At width 14 start at
\[
                        (2,0,6,0,4,0,2,0,0,0,0,0,0,0).
\]
Use either of two instructions.

* X takes ten inverse steps, a complete true cycle.
* Y takes fourteen inverse steps. On steps from times 8
  and 10 only, change the output of the final gate on
  sites 0 and 1 from \((1,7)\) to \((7,1)\).

Both return to the same start. The inverse updates on all
sites from 2 onward are exact throughout any concatenation.
For sites 2 through 7 the adjusted masses are always
\[
                        8,\ 8,\ 12,\ 12,\ 14,\ 14 .
\]
Thus the differences are \(0,4,0,2,0\), just short of
the alternating obstruction in (3). Each site empties in
each instruction, so checking the four pairs of instructions
covers every episode in any cyclic concatenation. The
\(M_7\) outputs are respectively

    0100010100
    01000101000100

They do not commute. Choosing XY or YX independently
therefore transmits a bit every 24 ticks. Concatenating
the encodings of all b-bit strings gives a single driven
trajectory with at least \(2^b\) distinct length-\(24b\)
mask words. The construction reuses full rows and changes
the gate rule on the left when instructed.

## Finite checks

The [checker](rank-clock-quiet.py) verifies the two driven
instructions and (2) on all applicable complete episodes in
826 Catalan cycles through width 10 and the packed laps at
widths 21, 22, 27, 28, 30, 32, 34, 36, 38 and 40. The two
samples give 11,135 and 163,526 such episodes. The checker
also measures the least periods after trimming maximal
uncharged intervals of at least \(12(n+2)\) rows on seven
cuts. If no charge ever appears it repeats the full cycle.
Of the 66 tested packed windows, 21 have nonconstant
output mass after trimming. At width 28, for example,
the 470 rows starting at inverse time 3302 have no charges
on sites 16 through 22. The six differences are
\(0,2,2,2,2,0\) and \(P_{22}\) has least period four
on the core.

    python3 rank-clock-quiet.py
