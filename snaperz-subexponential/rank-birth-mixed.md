# Positive births suffice on both sides of a strip

Use the [maximum of the two masses](rank-birth-positive.md#two-clocks-with-strict-records)
at receiving site i. In inverse time write \(P_i\) for the mass
strictly before i. At an empty tick put \(R_i=P_i\). During an
occupied run put \(R_i=\max(p,p')\), where p and \(p'\) are
the prefix masses just before and just after the run. Use
\[
          Y_i=R_i-P_i,\qquad V_i(t)=R_i(t+1)-R_i(t).
\]
Thus a positive charge is recorded at birth and a negative
charge at the drop. When occupied, \(Y_i\) is the remaining
number of left collisions plus the magnitude of the negative
charge, if any. On a permanently occupied site of a finite
cycle take \(Y_i=1\). Such a site never collides from the left,
since its prefix mass cannot increase forever.

**Theorem.** On inverse Catalan trajectories of width n take
seven consecutive receiving sites \(l,\ldots,r=l+6\), with
\(1\le l\) and \(r<n\). The following data determine
\(P_r\) on rows \(0,\ldots,K\).

* Give the initial R and Y on these sites.
* Give their seven simultaneous V words on transitions
  \(0,\ldots,K+n-1\).

In particular for the packed lap we only need **positive birth
charges**, in both time directions. Write
\[
 B_i(t)=\max(0,u_i(t)),\qquad \bar B_i(t)=B_i(-1-t)
\]
for the [signed birth input](rank-clock-charges.md) clipped
at zero and its reflection at the packed root. The
[record clock](rank-birth-positive.md#two-clocks-with-strict-records)
recovers the required V words from \(K+2n\) letters of
\((B_i,\bar B_i)\) and polynomially many initial choices.
This improves the left input of the
[eight-charge bound](rank-charge-bands.md#a-strip-costs-eight-charge-words).

### Counting consequence

For a partition of maximum width \(o(n)\) whose interior cuts
are at least seven, consider each strip \([a,b)\). Use the seven
sites ending at a and the one site b, omitting either exterior.
Take the **joint** word of the B and \(\bar B\) readings at
these sites. If the maximum factor ratio of these joint words
is \(\exp(o(n))\), then the packed period and physical pulse
count can be computed in \(\exp(o(n))\) bit work from n alone.
The growth of these ratios remains open.

Indeed the left flux is given by differences of the recovered
\(P_a\). The [right terminal](rank-birth-positive.md) uses
\(Y_b\) in place of its physical pile, with adjustment \(V_b\).
From the initial physical strip and terminal count we obtain
the whole strip history. This costs at most
\(\binom{n+b-a}{b-a}\operatorname{poly}(n)\) initial choices,
including the seven-site data and previous clock records.
Cyclic factors at length \(K+2n\) cost at most
\((K+2n)(g+1)\) choices for nonwrapping ratio g when that
length fits in the period. For a longer request use at most
one period of starts. Divide by K and use the
[site counter](local-history.md).

## Comparing two histories

Suppose two copies agree on the supplied data. Use \(c_i=R_{i+1}-R_i\)
and a prime for one tick. The c's are common. Write \(S_i=[Y_i>0]\).
By [conservation](rank-prefix-input.md#exact-evolution-on-a-strip),
\[
 x_i=c_i+Y_i-Y_{i+1},\qquad
 Y'_i=Y_i+V_i+x_{i-1}(1-S_i)-S_{i-1}.                          \tag{1}
\]
An empty i forces \(Y_{i+1}=c_i\). When \(c_i>0\) and
\(i+1\) is empty, the pile at i exceeds one and sends a
positive transfer. A rise of R requires a birth in both
copies. A fall by d requires both copies to drop from
\(Y_i=1+d\), with a positive left and empty right neighbor.
A drop without a fall has \(Y_i=1\).

The following comparison replaces the collision rule for
[charges timed only at births](rank-clock-charges.md#local-rules).

1. On a collision at i, the left neighbor persists until i
   drops. Thus i decrements at every step up to and including
   its drop, with the possible extra decrease recorded in V.
   The remaining duration D, counting this tick, is determined
   by \(Y_i\) and future V. Conversely D determines \(Y_i\)
   by adding the magnitude of any fall at the last tick.
   All these durations are at most n, by the prefix mass bound.
2. On that same collision the right neighbor must be present
   for exactly the next \(D-1\) ticks starting now, then absent
   on the drop tick. It collides throughout these \(D-1\)
   ticks. Hence when **both copies collide** at i, equality
   of \(Y_i\) is equivalent to equality of \(Y_{i+1}\) if
   both sites are supplied. For \(D=1\) the latter is zero.
3. If both copies have the same positive Y at a site but only
   one collides, the immediate collider has **no fall** in
   this run. At its putative fall the other count would be
   strictly larger, having missed at least one decrement and
   having seen no intervening fall. This contradicts the
   common pre-drop count. The same argument applies when one
   copy starts colliding with count d and the other starts
   later with that same count, provided no fall was possible
   before the later start.

Suppose the output differs on some row \(B\le K\). Let \(T_i\)
be the last end of two consecutive rows through B on which the
copies agree in Y from i to r. By (1), agreement propagates
one site to the right each step, so
\[
              1\le T_{l+1}<\cdots<T_r<B.
\]
At \(T_i+1\) the difference must be at i with agreement
farther right. All collision comparisons at or before B have
the stated n extra transitions available.

### Unequal transfers

At \(T_i\le v<B\), \(l+2\le i<r\), with agreement from i onward,
a birth at i in both copies cannot use two different positive
transfers. Indeed two dropping donors have equal counts.
Two surviving donors make both newborns collide immediately,
so their counts agree by comparison 2 and agreement farther
right. In the remaining case only one donor drops, from one.
The surviving donor has count \(1+d\) where d is the positive
difference of the transfers. Its own left neighbor is absent
since it faces empty i. Thus \(c_{i-2}=1+d\), unchanged on
this transition since the dropping donor has its left neighbor
present and neither donor has a fall. The empty donor returns
on row \(v+2\).

At \(v+2\) both newborns are still present. The larger started
at two or more and could not fall while the other waited.
The counts farther right agree by (1), since both newborns
were present. Now both collide, so their counts agree and
agree again at \(v+3\), contradicting \(T_i\). If B comes
sooner the output agrees through B.

### A configuration that stops a difference

For \(l+2\le i\le r-2\) the following is impossible on a row
\(v\in[T_i,B]\) with agreement from \(i+2\) onward:
\[
  c_i\in\{0,1\},\quad c_{i+1}=0,\quad Y_{i+2}=0,\quad
                       Y_{i+1}\le1\text{ in both copies}.       \tag{2}
\]
Until a change of R at i or \(i+1\), site \(i+2\) stays empty
and \(Y_{i+1}\le1\). Indeed a birth giving count above one
would face an empty right neighbor. A dropping donor with no
fall sends at most one. A surviving donor causes an immediate
drop of the newborn, which would require a common fall on the
next step. Both newborns must then have the same count above
one and both donors survived with identical counts. This
gives two consecutive agreeing rows from i. The argument
only needs this test for births by row B.

At the first change, a fall at i fixes its count, with
\(Y_{i+1}=0\) in both copies. A fall at \(i+1\) is impossible.
A rise at i gives \(Y_i=0,\ Y_{i+1}=c_i\) in both, and
unequal transfers have just been excluded. For a rise at
\(i+1\), a surviving donor would cause an immediate collision
and drop facing empty \(i+2\), impossible for a positive
charge. Thus both donors drop and their counts agree. In all
cases agreement from i lasts two rows, contradicting \(T_i\).
Without any change the output stays equal.

## A birth in only one copy

Assume agreement from k on row v with \(Y_k=0\). Suppose
just one copy receives d particles there, \(d>0\). Call it
early and the other late. Here \(k-2\ge l,\ k+3\le r\)
and \(s=v+1\le B-2\). There is no rise at k. We show
\[
           c_{k-2}=d+1,\qquad c_{k-1}=0,\qquad c_k=d-1
                          \quad\text{at v}.                     \tag{3}
\]

An empty late donor forces \(c_{k-1}=0\). A positive one
has physical pile one, forcing \(c_{k-1}\le0\). A negative
value would give both donors counts above one. Neither
can have a fall since that would force equal counts. Thus
both would have their left neighbor absent, giving equal
counts again. So \(c_{k-1}=0\). The early donor has count
\(d+1\), stays occupied and has its left neighbor absent.
This gives \(c_{k-2}=d+1\). The late donor has count zero
or one, with left neighbor present. It is empty on row v
or drops to become empty on s respectively.

For \(d=1\) the early newborn collides immediately and
drops from one, forcing \(Y_{k+1}=0\) at s and at v.
This gives (3). Assume now \(d\ge2\). Early k is positive
at s and \(s+1\), since a fall at s would require late k
to be occupied too. Write L as one or two according as the
late donor was empty or positive at v. Its rebound on row
\(s+L-1\) gives count at least \(d+1\). Indeed \(c_{k-2}\)
stays fixed through its empty tick. A rise at \(k-2\)
is excluded by late presence there and a fall by early
presence at \(k-1\). The donor has no rise since the early
donor stays occupied. At rebound the late donor faces
empty k, but cannot fall since early k is occupied. Its
left neighbor must be absent, forcing its count to be
exactly \(d+1\). As \(c_{k-1}=0\) still, the late birth at
\(s+L\) gives exactly d and collides immediately.

By comparison 3 the early k therefore has d collisions.
On s both counts at \(k+1\) agree, since k was empty.
The early one collides and the late one waits. Again the
early count has no fall, so both counts are \(q=d-1\).
This proves (3). The late count stays at q until it starts
colliding at \(s+L\). It too has q collisions. Otherwise
its fall must occur by \(s+L+q-2\le s+q\), whereas early
\(k+1\) drops without a fall at \(s+q-1\) and is empty
on \(s+q\).

Consequently site \(k+2\) in the late copy must begin
\(q-1\) consecutive collisions followed by absence both
at s and at \(s+L\). For the first such stretch it agrees
with the early copy, since both \(k+1\)'s stay positive
through \(s+q-1\). Hence \(q\le L\). There are just
three cases.

* For \(q=1\) with \(Y_{k+2}(s+1)=0\), on row \(s+1\)
  we have \(c_k=1,\ c_{k+1}=0\) and \(Y_{k+1}\le1\)
  in both. The early \(k+1\) dropped and neither
  transferred to \(k+2\). This gives (2) at i equal to k,
  subject to its time condition.
* For \(q=1\) with \(Y_{k+2}(s+1)>0\), we must have
  \(L=2\). Late \(k+2\) must drop on \(s+1\) while early
  \(k+2\) waits, so both have count one. Thus \(Y_{k+3}=0\)
  and \(c_{k+1}=1\) there. Early \(k+1\) returns on
  \(s+2\) since \(c_k=1\). Early \(k+2\) therefore
  collides from one, so \(k+3\) is still empty on \(s+2\).
  The absence of transfer gives \(c_{k+2}=0\) at \(s+1\).
* For \(q=2\), again \(L=2\). On \(s+1\) site \(k+2\)
  is empty and the two counts at \(k+1\) are one and two.
  Late \(k+2\) on \(s+2\) must drop immediately. A fall
  there is impossible since early \(k+1\) is then empty.
  Thus the late newborn has count one. The early transfer
  is zero, so \(c_{k+1}=0\) on \(s+1\). Site \(k+3\)
  is empty on \(s+2\), hence on \(s+1\) too since it
  waited behind empty \(k+2\). Thus \(c_{k+2}=0\).

In the last two cases on row \(s+1\) we therefore have
\[
      c_{k+1}=2-q,\quad c_{k+2}=0,\quad Y_{k+3}=0,\quad
      Y_{k+2}=2-q,                                             \tag{4}
\]
with agreement from \(k+2\) onward.

## The last agreement in the middle

Put \(j=l+3\), \(t=T_j\), so \(t+4\le B\).
If \(Y_j(t)>0\) the next difference needs different left
supports.

* If \(Y_j(t-1)=0\), equal transfers reached j. One donor
  dropped and the other stayed, so both had count one.
  Thus \(c_{j-2}=1\) at \(t-1\) and t, since one donor
  had its left neighbor absent and the other had it present.
  The empty donor returns on \(t+1\). With \(h=Y_j(t)\)
  the immediate collider gets h collisions by comparison 3.
  The delayed one also gets h since no fall is possible
  through \(t+h-1\). Thus the common \(j+1\) would have
  to give \(h-1\) collisions and then absence starting at
  both t and \(t+1\), forcing \(h=1\). Site \(j+1\) is
  empty at \(t+1\) in both copies and early j has dropped.
  Hence \(c_j=0\) there. Also \(c_{j-1}=1\) there by
  the waiting copy at t and absence of changes at these
  two sites. This gives (2) at \(i=j-1\).
* If \(Y_j(t-1)>0\), both left neighbors were absent on
  \(t-1\). Equal decrements require equal left supports,
  and two positive neighbors would both have persisted.
  Use the preceding birth comparison with \(k=j-1\),
  \(v=t-1\). Its d must exceed one since \(Y_j(t)>0\).
  The first case gives (2) at \(i=j-1\) and (4) gives
  (2) at \(i=j\). Both time conditions hold.

It remains that \(Y_j(t)=0\). Unequal positive transfers
are excluded, so take \(k=j,\ v=t\). If \(d=1\), (3)
gives (2) at \(i=j-1\) on t itself. For \(d\ge2\) the
first case gives (2) at \(i=j\). This leaves only (4),
since \(T_{j+1}\) could be later than \(t+2\).

## The two-tick delay

On row \(a=t+2\) the five differences from \(j-2\)
through \(j+2\) are
\[
                        q+2,\ 0,\ q,\ 2-q,\ 0.                 \tag{5}
\]
Indeed the first three have persisted since t and the
last two are (4). The output \(Y_{j+3}\) is zero.
Use \(A,b,c,e\) for the four counts from \(j-1\) through
\(j+2\). Until the first change of R among the six sites
from \(j-2\) through \(j+3\), each copy stays in this table
with the output zero. Plus means positive.

| q | A | b | c | e |
|---|---|---|---|---|
| 1 | + | 0 | 1 | 1 |
| 1 | 0 | 0 | 1 | 0 |
| 1 | + | 1 | 0 | 1 |
| 1 | + | 2 | 1 | 0 |
| 2 | + | 0 | 2 | 0 |
| 2 | 0 | 0 | 2 | 1 |
| 2 | + | 1 | 0 | 0 |
| 2 | + | 2 | 1 | 0 |
| 2 | + | 3 | 2 | 1 |

On a the early and late values of b are q and zero, both
A's are positive and \(e=2-q\). For the induction, e
never sends to the output since \(e\le1\) and \(c_{j+2}=0\).
At positive b the donor stays and b decrements. At zero b
and zero A the donor returns with b still zero. At zero b
and positive A the donor either drops from one, leaving b
zero, or has its left neighbor absent, giving \(A=q+2\)
and \(b'=q+1\). For every row of the table the other two
updates with no change are
\[
 c'=\begin{cases}c-[b>0]&c>0,\\q+b-1&c=0,\end{cases}
 \qquad
 e'=\begin{cases}1-[c>0]&e=1,\\
                 \max(0,1-q+c)&e=0 .
     \end{cases}
\]
These give exactly the asserted rows.

Consider the first change, on a transition before B.
Agreement of \(b,c,e\) before the transition and of b
afterward suffices for a contradiction to \(T_j\) by (1).

* A fall at \(j-2\) or rise at \(j-1\) forces \(A=0\)
  in both, hence the same row and \(b'=0\). A fall at
  \(j-1\) fixes positive A with \(b=0\), again giving
  the same row and the same transfer.
* A rise at j requires \(b=0\) and positive A in both.
  This fixes the row. The unequal transfer comparison
  gives equal new counts.
* A rise at \(j+1\) requires \(c=0\), hence \(b=1\) in
  both. A rise at \(j+2\) needs \(e=0\) and a positive
  transfer. With \(b=0\) the transfer would be one and
  the newborn would immediately collide facing an empty
  output, ruling out a positive charge. The remaining
  possibility is \(b=2,\ c=1\) in both copies. In both
  cases b decrements equally. Falls at j through \(j+2\)
  are all impossible in the table, since a count above
  one either waits or faces a positive right neighbor.
  There can be no change at the output.
* Finally a rise at \(j-2\) requires \(A=q+2\) in both.
  The donor retains that count and starts colliding
  on the next row. By comparison 2 the two new b's agree.
  In the absence of the changes already discussed, b maps
  to \(b-1\) when positive and to \(q+1\) when zero.
  This is injective, so the two old b's agree as well and
  the table gives the same row.

If there is no change the output remains zero through B.
This proves the theorem.

The [tests](test_rank_birth_mixed.py) compare all window lengths
by refinement of cyclic histories, pooling all Catalan starts
through width ten and packed starts through width 22. They also
verify the adjusted strip recurrence directly.

    python3 -m pytest -q test_rank_birth_mixed.py
