# Keeping only collisions beyond repayment

On a positive run of site i, let h be the entering pile and
b the number of left collisions. On inverse tick t write
\(W_i(t)=1\) if there is a collision **and at least h earlier
collisions in this same run**. Otherwise write zero. Thus
each positive charge d contributes its last d collisions and
every other charge contributes nothing. This is a causal
subsequence of hits in the collision mask, with zeros in
the original time positions. It requires no prediction of
when an occupied run will end.

**Theorem.** On the packed inverse lap rooted at time zero set
\(\bar W_i(t)=W_i(-1-t)\). For a strip of sites \([a,b)\),
with \(a=0\) or \(a\ge7\), give the direct and reflected
bits at the seven sites ending at a and the one site b.
Omit either exterior. For any \(k\ge1\) each simultaneous
\((k+2n+2)\)-word permits at most
\[
                  \operatorname{poly}(n)\binom{n+b-a}{b-a}
\]
k-words of the **entire strip** at its starts. Thus for
strips of maximum width \(o(n)\) a uniform subexponential
factor ratio of these joint readings suffices for deterministic
subexponential counting from n alone by the
[site counter](local-history.md).

The new timing differs from [positive birth labels](rank-birth-mixed.md).
A string of d ones locates the drop and gives d. The birth
may have occurred much earlier. The proof uses a monotone clock
and a modification of the seven-site prediction.

## A clock without backward steps

Use any cyclic Catalan trajectory for the definitions. Suppress
the site index. Write P for the mass before the site. On empty
ticks set \(Q=P\). On a run bracketed by the prefix masses p
and \(p'=p+b-h\) put
\[
           Q=\min(p',\max(P,p)),\qquad R=Q+W,\qquad Y=R-P.
\]
Use \(R=Q\) on empty ticks. On permanent occupation set \(W=0\)
and \(Q=R=P+1\), since no left collisions are possible.
With D equal to \((h-b)_+\) on the birth transition and zero
elsewhere,
\[
                 \Delta Q(t)=W(t)-D(t),\qquad
                 \Delta R(t)=W(t+1)-D(t).                      \tag{1}
\]
Indeed P drops by h, waits and then increases by one per
collision. Q drops only by the negative charge magnitude.
During the run Q stays fixed until the first excess collision,
then follows P. In particular \(0\le Q,R\le n\). Y starts
at \(\min(h,b)\), always has the true support and is exactly
one throughout the marked tail.

On the packed lap put \(w(t)=t+n-Q(t)\). This is nondecreasing.
Write \(\ell(u)\) for the one-run length starting at u in
\(\bar W\), taking zero at a zero. Then
\[
                D(t)=(1-W(t))\,\ell(w(t)).                      \tag{2}
\]
To prove this, a negative birth at t of magnitude d has
\(Q(t)=P(t)\). Its [reflected episode](rank-birth-positive.md#reflecting-an-episode)
ends at \(-w(t)-1\), with positive charge d. It supplies
the ones at levels \(w(t),\ldots,w(t)+d-1\) in \(\bar W\).
These are whole runs separated by zeros, since an empty tick
and at least one collision precede every marked tail. Every
run is obtained this way by reflection. The clock skips the
remaining marked levels after its jump by \(1+d\). A tick
earlier on the same initial level necessarily has W one,
which explains the factor in (2).

An initial Q and direct and reflected words now determine Q
by (1) and (2). For k steps the first \(k+n\) reflected bits
suffice, even if the last run meets the end of the observation:
at a jump \(w(t)+d=t+n-Q(t+1)\le t+n\). With one extra
direct bit this also gives R through the final row.

## The seven-site prediction

On any inverse Catalan orbit take \(l,\ldots,r=l+6\), \(l\ge1\),
\(r<n\). The initial R,Y there and their simultaneous R
increments for \(K+n+1\) transitions determine \(P_r\)
on rows zero through K. We use the
[proof for charges at births and drops](rank-birth-mixed.md#comparing-two-histories)
and give the changes below. In this proof R,Y always denote
the quantities defined here.

Compare two copies. Set \(c_i=R_{i+1}-R_i\) and \(S_i=[Y_i>0]\).
As before \(x_i=c_i+Y_i-Y_{i+1}\) and
\[
     Y'_i=Y_i+x_{i-1}(1-S_i)-S_{i-1}+\Delta R_i .
\]
The following are the new rules for a common change.

* A fall means a birth in both copies, with the same subtraction
  from each entering pile. A drop of an occupied site always
  occurs from one.
* A rise at i means that both copies collide there from one
  and stay at one. Thus both right neighbors are present too.
  Indeed \(W_i(t+1)=1\) requires a previous collision already
  on t, and Y equals one just before as well as during the tail.
* On an immediate collision, the remaining duration through
  the drop is determined by the count and future increments.
  Conversely the count is that duration **minus** the number
  of intervening rises. The duration is at most n. The right
  neighbor collides throughout the same duration less one
  and is then absent. Thus equality of counts at i when both
  collide is equivalent to equality at \(i+1\).
* From the same count, if one copy starts colliding while
  the other waits, the early one sees no rise before dropping.
  At a first rise the other count would still exceed one.
  This applies also to equal initial counts with staggered
  births if no rise is possible before the later birth.

Assume disagreement at r on row \(B\le K\). Use the same
last ends \(T_i\) of two agreeing rows on \([i,r]\) through
B. They increase strictly for \(l+1\le i\le r\). At \(T_i+1\)
there must be disagreement at i and agreement farther right.

**Unequal transfers.** With suffix agreement from i at
\(T_i\le v<B\), \(l+2\le i<r\), two positive transfers to i
must be equal. Two dropping donors have equal count one.
Two surviving donors make both newborns collide with a common
right count, forcing equal new counts and hence equal transfers.
Otherwise the donor sending d more has count \(1+d\) and
its left neighbor absent. The other drops. Thus \(c_{i-2}=1+d\)
and stays fixed on this transition: the two left neighbors
differ in support, and both donors face empty i. The absent
donor returns at \(v+2\). Both newborns are then positive as
the larger started at two or more and the smaller waited.
Site \(i+1\) was occupied in both on \(v+1\) since otherwise
the larger would have dropped from at least two. Thus its
update ignored the difference in pile sizes. Farther right
agreement persists, so both new collisions
force equal counts, still equal at \(v+3\). This contradicts
\(T_i\), or gives output agreement through B if B is earlier.

**Stopped differences.** For \(l+2\le i\le r-2\) it is
impossible at \(T_i\le v\le B\) to have agreement from
\(i+2\) and
\[
              c_i\in\{0,1\},\quad c_{i+1}=0,\quad Y_{i+2}=0.    \tag{3}
\]
Indeed \(Y_{i+1}\le1\): a larger count would require positive
i and hence a drop facing empty \(i+2\), impossible. Thus
\(i+2\) stays empty until a change at i or \(i+1\).
A fall at i gives agreement from i and equal transfers by
the preceding paragraph. A fall at \(i+1\) requires both
donors to send at least two, so both counts at i exceed one.
Both left neighbors must be absent and both counts equal
\(c_{i-1}\). A rise at i forces both counts at i and
\(i+1\) to be one. A rise at \(i+1\) is impossible. In
all possible cases agreement from i lasts two rows, giving
the required contradiction.

## Comparing delayed births

Use the [same notation](rank-birth-mixed.md#a-birth-in-only-one-copy)
for a birth at k in just one copy after agreement from k on
row v. Set \(s=v+1\le B-2\). Assume \(k-2\ge l,\ k+3\le r\).
The early copy sends \(d>0\). There is no fall at k. An
empty late donor forces \(c_{k-1}=0\) and a positive one
has physical pile one, forcing \(c_{k-1}\le0\). A negative
value would require both donor counts above one, hence
both left neighbors absent and equal donor counts. Thus
\[
             c_{k-1}=0,\qquad c_{k-2}=d+1
\]
since the early donor has count \(d+1\) and its left
neighbor absent. Late donor count is zero or one and its
left neighbor is present. If \(d=1\), early k immediately
collides from one, cannot rise since late k is empty, and
drops. Thus \(c_k=0\) at v.

For \(d\ge2\) let L be one or two according as the late donor
was empty or positive. Its rebound on \(s+L-1\) has count at
least \(d+1\). Indeed \(c_{k-2}\) remains fixed through the
empty tick. At v site \(k-2\) has different supports. On the
extra step if needed in the late copy it faces an empty donor
while positive, so can neither rise nor fall. The donor
cannot have a fall since the early one stays occupied. It
also cannot have a rise on v facing empty k or while empty.
The rebounding donor faces empty k, so it must have its
left neighbor absent and count exactly \(d+1\). As
\(c_{k-1}=0\) still, the late birth at k on \(s+L\) gives
exactly d: early k is still positive at \(s+L-1\).
Both births collide immediately.

Hence early k takes d collisions without a rise. At s the
two counts at \(k+1\) agree and the early one collides while
the other waits. Thus it too takes its collisions without
a rise, so both counts start at \(q=d-1\). This gives
\(c_k=q\) at v. The late count at \(k+1\) starts colliding
at \(s+L\) and also takes exactly q collisions. Its first
possible rise would be on \(s+L+q-1\). For \(L=1\) early
\(k+1\) is then empty after dropping on \(s+q-1\). For
\(L=2\) early k itself is empty after dropping on \(s+q\).
Either excludes the common rise.

The late \(k+2\) must give \(q-1\) successive collisions
and then absence starting both at s and at \(s+L\).
The first such stretch is inherited from the early copy
because both \(k+1\)'s stay present through \(s+q-1\).
Hence \(q\le L\). On row \(s+1\) one gets the same three
cases as in the earlier proof.

* If \(q=1\) and \(Y_{k+2}=0\) on this row, then
  \(c_k=1,\ c_{k+1}=0\) there. Early \(k+1\) dropped and
  neither copy transferred to \(k+2\). This supplies (3)
  at i equal to k whenever its time condition holds.
* If \(q=1\) and \(Y_{k+2}>0\) there, then \(L=2\).
  Late \(k+2\) drops from one on this row while early
  \(k+2\) waits. Thus \(Y_{k+3}=0,\ c_{k+1}=1\).
  Early \(k+1\) returns on \(s+2\) by \(c_k=1\).
  Early \(k+2\) then collides from one without a rise
  since late \(k+2\) is empty. Hence \(k+3\) is still
  empty, giving \(c_{k+2}=0\) on \(s+1\).
* If \(q=2\), then \(L=2\). On \(s+1\) both \(k+2\)'s
  are empty, facing counts one and two on their left.
  Late \(k+2\) on \(s+2\) drops immediately from one.
  Two positive transfers would give new counts differing
  by one, impossible. Thus the early transfer is zero,
  giving \(c_{k+1}=0\) on \(s+1\). Site \(k+3\) is
  empty on \(s+2\), so was already empty on \(s+1\)
  behind empty \(k+2\). Thus \(c_{k+2}=0\) there.

The latter two cases give agreement from \(k+2\) onward
on \(s+1\), with
\[
       c_{k+1}=2-q,\quad c_{k+2}=0,\quad Y_{k+3}=0,\quad
                       Y_{k+2}=2-q.                           \tag{4}
\]

## Finishing the prediction

Take \(j=l+3,\ t=T_j\), so \(t+4\le B\). With \(Y_j(t)>0\)
the left supports must differ there.

* If j was empty at \(t-1\), equal transfers reached it.
  One donor dropped and the other stayed, both from one,
  giving \(c_{j-2}=1\) at \(t-1\) and t. The empty donor
  returns on \(t+1\). With \(h=Y_j(t)\) the immediate
  collider gets h collisions. So does the delayed one since
  its first possible rise on \(t+h\) faces an empty j in
  the early copy. Thus \(j+1\) has to give \(h-1\) collisions
  and then absence starting at t and at \(t+1\), forcing
  \(h=1\). Early j drops with \(j+1\) still empty in
  both, giving \(c_j=0\) on \(t+1\). Also \(c_{j-1}=1\)
  there from the waiting copy at t, since neither site
  changed R. This gives (3) at \(i=j-1\).
* If j was positive at \(t-1\), both left neighbors were
  absent then, by equal decrements and persistence. Use the
  delayed birth comparison at \(k=j-1,\ v=t-1\). Here
  \(d>1\) by positivity at j. The three cases give (3)
  at \(i=j-1\) or \(i=j\), in time.

For \(Y_j(t)=0\), unequal transfers into two births have
already been excluded. Use \(k=j,\ v=t\). The case \(d=1\)
gives (3) at \(i=j-1\) on t. The first case with \(d>1\)
gives (3) at \(i=j\). For (4), use the
[nine-row table](rank-birth-mixed.md#the-two-tick-delay)
from \(a=t+2\). Indeed the same five differences
\(q+2,0,q,2-q,0\) hold then, with \(A,b,c,e\) denoting
the counts at \(j-1,\ldots,j+2\). Both A's are positive,
b is q and zero respectively, \(e=2-q\) and the output
is zero. The same induction works until a first change
of R on \(j-2,\ldots,j+3\), since the unchanged equations
and the ordinary drop from one are identical.

We list what happens on such a first change before B.
As in that argument, equality of \(b,c,e\) before and of b
afterward contradicts \(T_j\).

* A fall at \(j-2\) forces \(A=q+2\) in both copies.
  The donor retains A and collides next tick. Thus the
  two new b's agree. At zero b it transfers \(q+1\),
  whereas a positive b decrements. If there is no fall
  at j the map on b is injective, so the two old b's
  agree too. A fall at j itself is covered below.
* A fall at \(j-1\) forces \(A=0\), fixing the row and
  giving \(b'=0\). A fall at j requires \(b=0\) and
  positive A. Use the unequal transfer comparison. A fall
  at \(j+1\) requires \(c=0,\ b=1\). A fall at \(j+2\)
  would need a transfer above one but with \(e=0\)
  the table gives at most one. No output transfer is possible.
* A rise at \(j-2\) fixes its count at one on a collision,
  hence fixes A by the right-neighbor comparison. A is
  itself colliding, so b agrees. Thus the row and the next
  b agree. A rise at \(j-1\) would need \(A=1,\ b>0\),
  impossible since \(A>b\) on positive b. A rise at j
  would need \(b=1,\ c>0\), and a rise at \(j+1\) would
  need \(b>0,\ c=1,\ e>0\). Neither occurs in the table.
  The zero output precludes the remaining rises.

Without a change the output remains zero. This completes
the prediction. The strip theorem follows by using (1) and
(2) at the indicated sites, taking \(P_a\) differences as
left fluxes and using Y for the adjusted right terminal.
The [ordinary strip recurrence](rank-prefix-input.md#exact-evolution-on-a-strip)
uses only terminal support and the increments of R. The
initial data cost a polynomial for the adjusted sites and
the indicated binomial for the strip.

The [clock](rank_birth_tail.py) and [tests](test_rank_birth_tail.py)
check the reflected scan on packed laps through width 28.
They verify the prediction for all window lengths by cyclic
refinement on all Catalan starts through width ten and packed
starts from width eight through 22, including every placement
of the seven sites.

    python3 -m pytest -q test_rank_birth_tail.py test_rank_birth_mixed.py
