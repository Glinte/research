# Seven charge histories determine the output

Take any interval \([A,B]\) of inverse rows, and seven consecutive
receiving sites \(l,\ldots,r=l+6\). Write \(P_i\) for the mass
strictly before i. On a positive run of i let h be the birth pile
and b the number of collisions with the left neighbor. Record
\(u_i(t)=b-h\) if the run starts on row \(t+1\), and zero
on every other transition. This is the [signed charge](rank-prefix-input.md).
It specifies neither the amount received nor the duration. Even
the birth itself is invisible in this record if \(b=h\).

**Theorem.** On the seven sites give the initial adjusted masses
\(m_i(A)\), the initial counts \(y_i(A)\) defined below, and the
seven simultaneous charge histories on the transitions in
\([A,B]\). These data determine the whole word \(P_r[A,B]\).
In particular **no new initial states at charges** are needed
in the [quiet predictor bound](rank-clock-predict.md). The result
allows an arbitrary left driver obeying the local rules below.
[Six sites fail](rank-clock-quiet.md#why-six-cuts-are-different-with-an-external-input)
even when the charges vanish.

For the packed lap let \(U_r=(u_{r-6},\ldots,u_r)\) and let g be
the maximum number of distinct nonwrapping k-factors divided by k,
with minimum one. Then
\[
                        g(P_r)\le(n+1)^{14}g(U_r).                 \tag{1}
\]
Indeed a k-factor of the input supplies all its internal transitions,
and there are at most \((n+1)^{14}\) initial lists. This also applies
jointly to two cuts at cost \((n+1)^{28}\). Thus take any partition
of maximum block width \(o(n)\) whose interior cuts are at least
seven. Put a constant word on either exterior. It suffices that
each **pair of consecutive cuts** have joint U score \(\exp(o(n))\),
uniformly. [Strip replay](rank-block-paths.md#propagating-a-bound)
and the site counter then give subexponential bit work from n alone.
The growth of these scores is open. The proof below is for
uniqueness, so no search for a compatible driver is part of that
counter.

## Local rules

Set \(y_i=0\) when i is empty. Otherwise count the collisions
remaining in this run including the current tick. Use one on a
permanently occupied site of a cycle. Thus \(S_i=[y_i>0]\)
indicates occupancy. Put
\[
 m_i=P_i+y_i,\qquad c_i=m_{i+1}-m_i,\qquad
 x_i=c_i+y_i-y_{i+1}.
\]
We compare two histories with the same initial data and charges.
The masses and c's agree at every tick because \(m_i'=m_i+u_i\),
where prime advances one tick. We use these rules.

1. When i is empty, \(y_{i+1}=c_i\). If \(c_i>0\), an empty
   \(i+1\) forces \(x_i=c_i+y_i>1\), so \(i+1\) is occupied
   next tick.
2. On occupied ticks the count decreases by one if the left
   neighbor is present and stays fixed otherwise. In particular
   \[
         y_{i-1},y_i>0\quad\Longrightarrow\quad y_{i+1}=y_i-1.
                                                                    \tag{2}
   \]
   The left neighbor then persists through the drop. The right
   neighbor must stay occupied up to, but excluding, the drop.
   It takes a collision on each such tick. This proves (2)
   even if the drop is outside the observation.
3. When \(i+1\) is empty and i positive the transfer is
   \(h=x_i-1=c_i+y_i-1\). If positive it starts the new count
   \(h+u_{i+1}\). If i drops on this transition then \(y_i=1\)
   and \(h=c_i\). If i stays occupied it must have its left
   neighbor absent, so \(y_i=c_{i-1}\). In this last case a
   positive transfer starts an **ordinary** run. The newborn
   immediately collides and has count \(c_{i+1}+1\), using
   \(c_{i+1}\) **before** the transfer. Indeed the count farther
   right stays fixed across the empty tick.
4. A nonzero charge requires a birth in **both** histories.
   Equal counts on \([i,r]\) give equal counts next tick on
   \([i+1,r]\), since \(y_j'=y_j+F_j+u_j\) with
   \(F_j=x_{j-1}(1-S_j)-S_{j-1}\).

## Two rows of agreement

If any output differs, truncate at a differing row B.
Then \(y_r\) differs there. Rule 4 forces \(B\ge A+7\).
For \(l<i\le r\) let \(T_i\) be
the last end of **two consecutive rows** agreeing throughout
\([i,r]\). These times exist by rule 4 and satisfy
\[
                 A+1\le T_{l+1}<\cdots<T_r<B.
\]
At \(t=T_i\) the next tick must differ at i and agree farther
right. We give two ways in which differences cannot persist.

**Unequal positive births.** Suppose \(i\ge l+2,\ i<r\),
the two histories agree throughout \([i,r]\) at a tick v,
and at i they receive two different positive piles differing
by a. The counts at i on the next row differ by a. In the
larger transfer the donor stays occupied and in the smaller
it drops. Indeed two drops send identical piles, and two
ordinary births would have identical new counts. Hence the
donor counts at v are \(a+1,1\), with \(c_{i-2}=a+1\).
Neither \(m_{i-2}\) nor \(m_{i-1}\) changes on this transition,
since the dropping donor has its left neighbor present.
The empty donor therefore returns at \(v+2\).

At \(v+2\) both counts at i are positive. The larger one
started at least at two, the smaller waited one tick.
Counts farther right agree since both i's were occupied.
Now (2) forces the two counts at i to agree as well. They
agree again at \(v+3\), since both take a collision. If
the observation ends sooner, the output at r still agrees
through its end. Thus such births at \(v\ge T_i\) are
impossible.

**A pair of differences stopping transmission.** Suppose
\(l+2\le i\le r-2\). At some \(s\ge T_i\) assume
\[
        c_i\in\{0,1\},\qquad c_{i+1}=0,\qquad y_{i+2}=0
                                                                    \tag{3}
\]
and agreement from \(i+2\) to r. This is impossible.
Indeed \(i+2\) cannot be born under these conditions. A
positive transfer would require \(y_{i+1}>1\), forcing
\(y_i>0\) by nonnegativity of \(x_i\), contradicting (2).
Thus the output stays equal until a first charge at i or
\(i+1\).

* A charge at i requires \(y_i=0,\ y_{i+1}=c_i\) on both sides.
  Equal new counts would give two consecutive rows of agreement
  from i onward. Unequal positive births have just been excluded.
* A charge at \(i+1\) requires \(y_{i+1}=0\) and positive i on
  both sides. A drop sends \(h=c_i\le1\), so a positive such
  birth has nonnegative charge. An ordinary birth has new count
  one since \(y_{i+2}=0\), hence nonpositive charge. The common
  nonzero charge forces the same kind on both sides, giving
  equal \(y_i\) before and after the transfer and two rows of
  agreement from i.

Both contradict \(T_i\). This proves the exclusion (3).

## The possible delays

Here is a local comparison used twice below. At v suppose
the suffix from k agrees, \(y_k=0\), and the next tick
\(s=v+1\) brings a birth of size d in just one copy. Assume
\(k-2\ge l,\ k+2\le r\). Call the two copies early and late.
There is no charge at k. Then
\[
           c_{k-2}=d+1,\qquad c_{k-1}=0,\qquad c_k=d-1
                         \quad\text{at v}.                       \tag{4}
\]
Indeed if the late donor is empty then \(c_{k-1}=0\).
If positive its pile is one, forcing \(c_{k-1}\le0\).
A negative value would make both donor counts greater than
one. Both would need their left neighbors absent by (2),
giving equal donor counts, impossible. Thus the early donor
has count \(d+1\), its left neighbor is absent and it makes
an ordinary transfer. This gives (4).

The late donor has count zero or one at v. Its left neighbor
is present in either case by \(c_{k-2}=d+1\). Hence neither
of the first two differences in (4) changes on that step.
If the count is one the donor drops, so its empty tick is
s. Otherwise its empty tick is v. In both cases the rebound
pile is at least \(d+1\). The rebound is uncharged since
the early donor is occupied. Facing empty k it must have
its own left neighbor absent by (2), and so its count is
exactly \(d+1\). In the second step of the drop case the
difference \(c_{k-2}\) still holds since the empty donor
has its left neighbor present.

For \(d\ge2\) the late copy therefore gives k an ordinary
birth exactly L ticks after the early one, with \(L=1\)
or 2 according as its donor was empty or positive at v.
There is no charge at this late birth since the early k
is positive on the preceding tick.

Write \(q=d-1>0\). At s, in both copies
\[
                    y_{k+1}=q,\qquad y_{k+2}=q-1.
\]
The second equality follows from the immediate collision
at \(k+1\) in the early copy. In the late copy \(y_{k+1}\)
waits at q for L ticks, then collides. Thus \(y_{k+2}\)
must return to \(q-1\) in L ticks. While positive it
decreases every tick. Consequently \(q\le L\). The
following alternatives exhaust the possibilities when
the required ticks are observed.

* If \(q=1\) and \(y_{k+2}(s+1)=0\), (3) holds at \(i=k\)
  at \(s+1\), apart from the time requirement. Indeed
  \(c_k=1,\ c_{k+1}=0\). No charge at \(k+1\) occurs on
  the transition from s, and \(k+2\) stays empty.
* Otherwise \(L=2\). For \(q=1\), the count at \(k+2\)
  in the late copy goes \(0,1,0\). For \(q=2\) it goes
  \(1,0,1\). If \(k+3\le r\), then at \(s+1\)
  \[
       c_{k+1}=2-q,\quad c_{k+2}=0,\quad y_{k+3}=0,               \tag{5}
  \]
  with agreement from \(k+2\) onward. For \(q=1\), both
  counts at \(k+2\) are one there and the late copy takes
  a collision, giving \(y_{k+3}=0\). The early copy has
  \(y_{k+1}=0\), giving \(c_{k+1}=1\). It returns at
  \(s+2\) since \(c_k=1\). Thus the early count at \(k+2\)
  stays one and then collides, forcing \(y_{k+3}=0\) at
  \(s+2\) too. There was no transfer to \(k+3\) from
  \(s+1\), so \(c_{k+2}=0\) at \(s+1\).

  For \(q=2\) the
  counts at \(k+1\) are one and two facing an empty
  \(k+2\). The next counts at \(k+2\) differ by one
  and the late one is one, so the early one is zero.
  There can be no charge and \(c_{k+1}=0\). The late
  count at \(k+2\) collides immediately at \(s+2\),
  giving \(y_{k+3}=0\) there and hence at \(s+1\) too.
  This gives \(c_{k+2}=0\) on that empty tick.

## Applying the comparison in the middle

Put \(j=l+3\) and \(t=T_j\). We have \(t+4\le B\).
If \(y_j(t)>0\), its next values can differ only because
of different left supports.

* If \(y_j(t-1)=0\), both received the same positive pile,
  since their counts at t agree. One donor dropped and the
  other stayed, so both donor counts were one. Hence
  \(c_{j-2}=1\) at \(t-1\) and at t (the dropping donor
  had its left neighbor present). The absent donor returns
  at \(t+1\). With \(q=y_j(t)\), we have \(y_{j+1}(t)=q-1\)
  by the immediate collision in one copy. At \(t+1\) it
  must again be \(q-1\) in the other, impossible unless
  \(q=1\). Then \(y_{j+1}=0\) in both at \(t+1\), and
  \(y_j=0\) in one, giving \(c_j=0\). Also \(c_{j-1}=1\)
  since the other j still has count one and its left
  neighbor was absent at t with no charge at either site.
  This is (3) at \(i=j-1\).
* If \(y_j(t-1)>0\), both left neighbors were absent then.
  Otherwise both were present by agreement on the counts
  at j on two successive rows, and both would persist to t.
  Apply the delay comparison at \(k=j-1,\ v=t-1\).
  The birth is ordinary with \(d=y_j(t)+1\). The two
  alternatives give (3) at \(i=j-1\) or \(i=j\), since
  \(s+1=t+1\) exceeds both required times.

It remains that \(y_j(t)=0\). Unequal positive births
were excluded, so use the comparison at \(k=j,\ v=t\).
If \(d=1\), (4) gives (3) at \(i=j-1\) at t itself.
For \(d\ge2\) the first alternative gives (3) at \(i=j\).
Only (5) remains. Its position is \(i=j+1\), and we cannot
assume \(T_{j+1}\) is already past.

## A delay of two at the middle site

At \(a=t+2\) the five differences from \(j-2\) to \(j+2\) are
\[
                        q+2,\ 0,\ q,\ 2-q,\ 0,
                        \qquad q\in\{1,2\}.                      \tag{6}
\]
The first three have held since t by (4) and the two-tick
delay. The last two follow from (5). The output \(y_{j+3}\)
is zero in both copies. With these differences it cannot
be born, by the no-birth argument in (3).

We exclude the first charge on any of the six sites
\(j-2,\ldots,j+3\) at a transition from a row \(v\ge a\).
Until that transition, whenever \(y_j=0\) we have
\(y_{j+1}=q\) and \(x_{j+1}=2-y_{j+2}>0\). Thus
\(y_{j+2}\in\{0,1\}\) and the next tick toggles this bit
unless \(j+2\) is charged. Whenever \(y_j>0\), site \(j-1\)
is present by \(c_{j-1}=0\), so \(y_j=1+y_{j+1}\).

* A charge at \(j-2\) needs \(y_{j-2}=0\) in both copies,
  hence \(y_{j-1}=q+2\). The latter count stays fixed
  and starts colliding next tick. Thus \(y'_j=q+1\).
  This requires \(y_j=0\), since \(x_{j-1}>0\) gives
  \(y_j<q+2\) and a positive j would decrement.
  A charge at j also gives \(y_j=0,\ y'_j=q+1\),
  since any positive birth there is ordinary and faces
  \(y'_{j+1}=q\). In either case \(y'_{j+2}=q-1\)
  by (2). There is no charge at \(j+2\) on this step.
  Indeed for \(q=1\) a positive birth there would
  contradict the required zero, and for \(q=2\) a
  positive birth there sends one and gives count one.
  Thus \(y_{j+2}=2-q\) in both copies and the suffix
  from j agrees on two consecutive rows.
* A charge at \(j-1\) requires \(y_{j-1}=0\) in both
  copies. Both dropped on the previous step by
  \(c_{j-2}=q+2\), with count one facing an empty j.
  That preceding tick was the **first** empty tick at j
  after a drop. Indeed on the tick before it, an empty
  j would either have allowed a rebound at \(j-1\)
  with count at least \(q+2\), or a surviving positive
  \(j-1\) would have needed its left neighbor absent,
  also giving count \(q+2\). Here \(v\ge a+2\) since
  the early copy has positive \(j-1\) on a and \(a+1\)
  (j is positive on a). So these steps are within (6).
  On the drop at j, \(y_{j+1}=0\) and \(y_{j+2}=2-q\)
  in both. The suffix from j therefore agrees on two
  rows already.
* A charge at \(j+1\) requires \(y_{j+1}=0\), hence
  \(y_j=1\) in both by \(c_j=q>0\) and (2). Both j's
  drop and agreement from j lasts two ticks.
* A charge at \(j+2\) needs a positive transfer into an
  empty site. If \(y_j=0\) this sends
  \((2-q)+q-1=1\) and the new count is one by
  \(y_{j+3}=0\), giving no charge. Hence both j's are
  positive and both \(j+1\)'s drop with count one.
  Thus \(y_j=2\) in both and both decrease to one.
  Again there are two rows of agreement from j.

Each pair of agreeing rows contradicts \(T_j=t\). With no
such charge, the output stays zero through B. This is the
final contradiction, proving the theorem.

## Checking all interval lengths on finite samples

The [tests](test_rank_clock_charges.py) compare all starts, pooling
the Catalan cycles at each width 8 through 10, and also check the
packed laps at widths 16, 21, 22, 27 and 28. Group starts by
their initial c and y lists. Partition a group by the next
seven charges and advance each part one tick, verifying equality
at r. Continue until a set of positions repeats or is a singleton.
This checks all lengths, including arbitrarily many laps. In both
samples some sets after nonzero charges have different counts
inside the strip even as their last counts agree. The tests also
check failure with six sites on the driven example.

## Decoding directly on a compressed input

The [decoder](rank_charge_decode.py) takes an initial seven-cut
state and a [binary concatenation grammar](local_history_words.py)
of simultaneous charge vectors. Its output grammar gives \(P_r\)
after each transition. It can therefore operate on a much longer
interval than a row-by-row simulation. This is a conversion given
the input grammar. Producing the input from n is a separate issue.

Use a state consisting of the seven masses and seven counts,
all in \([0,n]\). Require \(P_i=m_i-y_i\ge0\), nonnegative
piles with support given by the counts, and (2) wherever all
three counts are available. For one input letter increment
the masses and apply rule 4 to update every count except the
first. Reject a charge without a positive transfer or a
transfer without a positive newborn count. For the leftmost
count allow the following choices and require the new state
to be valid.

* An occupied site with zero charge can hold its count or
  decrement it. Decrement requires (2) at that site with
  the left support taken to be present.
* An empty site can remain empty with no charge or take
  any positive transfer at most n yielding a positive count.

Every true trajectory supplies a path. Conversely these tests
imply all local rules used in the proof. In particular rule 3
uses only a donor whose left neighbor is inside the seven sites.
The proof forces identical outputs on any two paths from the
same state with the same input. It does not require the paths
to extend to a packed lap.

For each grammar node and possible starting state, store all
possible ending states and one common output node if the set is
nonempty. At a concatenation use each attainable middle state,
discarding those with no continuation. All surviving outputs
agree and use the same tree shape as the input. The implementation
checks agreement by comparing interned node identifiers.
With \(D=(n+1)^{14}\) and G input nodes, the table uses
\(O(GD^2)\) state entries and \(O(GD^3)\) elementary operations
suffice, with polynomial bit costs. The implementation visits
only requested entries.

In the [test](test_rank_charge_decode.py) at width 21, the
charge grammar at cut 15 is doubled 60 times after building
one 1,874-tick lap. The decoder uses 8,882 distinct calls
after memoization. It retains 23 possible final count lists
and gives exactly the grammar of the true prefix mass repeated
\(2^{60}\) times. This checks the conversion on a known input,
without making a prediction about compression of an unknown lap.
