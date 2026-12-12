# Paired lifetimes of all ordinary mass projections in the even sectors

Suppose the **upper** Catalan source x of width n lies in one of
the two alternating even sectors. This includes every phase of every
even-width packed-root orbit. Let L_m be the first positive tick at
which the first m particles of the full orbit disagree with the
isolated ordinary orbit on those m particles, or infinity if none.

For every 2<=m<n the [single first-passage algorithm](native-projection.md)
now applies with at most 2m preliminary full sweeps, even if m is odd
or its isolated initial state fails the sector tests. There is only
one query and its width is 2 floor(m/2). Each h-step agreement
window contains an independent interval across one fixed spatial cut
of length at least h-2m. An infinite window requires independence
from the start. In particular no proper mass m>=2 works forever on
an erodible native orbit. For m=1 agreement is automatic.

There is also a comparison of the two consecutive masses. Use
one-based ranks and zero-based spatial positions p_i. For even k
with 2<=k<=n-2 define

    g = p_(k+1)-p_k,         d = p_(k+2)-p_(k+1).

Then d is zero or one and

| Initial gaps | Lifetimes |
| --- | --- |
| g>=2 | L_k=L_(k+1), possibly infinite |
| g=1 | L_(k+1) <= L_k <= L_(k+1)+k, both finite |
| g=0, d=0 | L_k=L_(k+1)<=k |
| g=0, d=1 | L_k=1 and 1<L_(k+1)<infinity |

The difference k in the second row is sharp for every even k.

## Local rules

Recall the [sector test](defect-front.md). Group consecutive cells
in pairs starting at zero for an odd head, at one for an even head.
Every pair is (0, even) or (odd, odd), using a final virtual zero
if needed. Each tested pair holds even mass, so the two consecutive
particles of any rank pair (2i-1,2i) lie either together or in
adjacent cells. This proves d<=1 throughout.

If g>0, the prefix through particle k ends at a pile boundary after
even mass. In particular it cannot end at the first positive site
of an odd-odd pair. The isolated lower word at k is in the even
sectors by zero padding. Its last position alternates parity and
moves by exactly one. This remains true for the **next step** even
when g=0. Indeed if particles k-1 and k coincide, the isolated last
particle must rise or fall by the
[particle rule](controlled-peak-recursion.md). Otherwise particle k
is first in the second site of an odd-odd pair, so truncating there
to one preserves the sector test.

A projection to rank i fails on the next step exactly when its
isolated last particle rises and p_i=p_(i+1). For g=d=0 an isolated
fall of k pulls the whole pile, keeping both projections correct
with the same gaps. On an isolated rise of k, its actual motion
stalls. The isolated (k+1)-st particle then rises while its full
motion stalls as well. This gives simultaneous failure after at
most k steps including the rising step.

For g=0,d=1 the isolated (k+1)-st particle shares the old position
of k, so it must move. Its fall would leave particle k+2 fixed,
contradicting d<=1 in the next row. It therefore rises, while k
stalls. This forces an isolated rise at k and failure there. The
odd projection agrees and the new g is one. More generally, for
the even projection alone g=0 always forces failure within k steps,
since each preceding step pulls the shared pile.

## A single independent interval

At g=1 the even projection agrees. If k falls, particle k+1 stays
and g becomes two. If k rises and d=1, particle k+1 rises too, with
g still one. If k rises and d=0, the odd projection fails, while
the even one joins at g=0 and fails at most k ticks later. Thus a
stay at g=1 consumes a rise of k, of which there are at most k-1
consecutively. Only one such phase precedes either failure or a
gap of at least two.

At g>=2 let j=p_(k+1), so j<=k. Until the isolated k-orbit first
reaches j-1, the full sweep splits at the fixed cut before j.
The left terminal gate sees zero, and the head at j stays positive
on its own suffix. Both projections agree since the (k+1)-st
particle stays at j even in its isolated orbit. If the hit occurs,
it is a rise from j-2. The singleton at j-1 pulls the pile at j.
Just before this hit d must be zero, since with d=1 particle k+2
would stay, giving a gap of two within its rank pair. Hence
g=d=0 on the hit, with both projections still correct. Their
first failure now occurs on exactly the same rising step of the
isolated k-orbit. This proves the claimed equality and provides the
[algorithm](cut_time_pairs.py), which reuses the even first-passage
query and its short final descent. The tail is never swept during
the long interval for a lifetime-only query.

If the hit never occurs, the gap stays at least two forever.
By periodicity of the full upper trajectory this property, and the
same independent cut, held from time zero. In particular infinite
agreement is impossible from g<=1. This proves the finiteness claims
and the table. The fixed product is impossible on an erodible cycle
by the [permanent cut criterion](inert-cut-clocks.md).

For m=k or k+1 there are at most m preliminary steps to the gap
of two, including a possible initial step from g=0,d=1 for the odd
projection. The agreeing final part from the hit has length at
most k, including the hit and falls from j-1. If no independent
interval is reached, the initial phase and the ending descent
already bound agreement by 2m. Truncating at any earlier horizon
gives the claimed h-2m bound.

## Sharp delay

Let R_k=(k,0,...,0), I=A^(-1), u=I^k R_k. The usual inverse ramp
I^t R_k for 0<=t<k ends its occupied part at t with occupancy k-t.
This follows directly by applying one inverse sweep at the rightmost
pile. Thus u has last occupied site k-2 since its next step reaches
k-1 and the position must move. Its head is even by sector alternation.
Take the native state

    x = u[:-1] || (3,1,0,0,0),        n=k+4.

The new (3,1) starts at k-1 in the odd alignment. The prefix and
suffix conditions are immediate, with projection u and g=1,d=0.
The next sweep raises k and joins the pile, failing at k+1. The
even projection now follows k-1 falls back to R_k, and fails on
the following rise. Thus L_k=k+1 and L_(k+1)=1.

Run `python -m unittest test_cut_time_pairs`. The tests cover all
proper masses at least two on every native state through width ten,
including the fixed-cut products, and the sharp family through k=64.
The ordinary lower first-passage query is still charged by its full
search in the implementation. No subexponential bound on that
search or on the number of agreement windows in a lap follows.
