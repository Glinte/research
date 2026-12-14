# A burst of charges on a sublinear time scale

Take the packed lap at width n in inverse time. At each
birth mark the receiving site if its initial pile h differs
from its final number of left collisions. A chain of width b
in a window consists of b consecutive receiving sites such
that every seven successive sites among them include one
marked by a birth in the transitions of the window.

The [whole-window result](rank-clock-return.md#the-linear-time-scale)
forces growing chains in every sufficiently long linear
window. We can force the charges to occur **much closer
together in time** inside such a window.

**Theorem.** Let \(K=K(n)\to\infty\) with \(K\le n\). In
every interval of \(40n\) consecutive packed rows with no
repeated phase, some K consecutive rows contain a chain
of width at least
\[
                   (1-o(1))\frac{\log K}{\log\log K}.
\]
In particular one can take \(K=\lceil n^\alpha\rceil\)
for any fixed \(0<\alpha<1\). That gives coefficient
\(\alpha-o(1)\) on the \(\log n/\log\log n\) scale.
More locally, **every** sufficiently large K-row window
without a repeated phase either has such a chain or includes
a row with at least \(\lfloor K/12\rfloor\) consecutive
occupied sites. We also obtain a different way of forcing
chains from a single pile.

Number the sites \(0,\ldots,n-1\). Fix \(b\ge7\), set
\(m=b^2,\ A=16m,\ W=2A+1\). At any time t, a pile
\(x_i(t)>3b\) forces a chain of width b **strictly to
the right of i in a W-row window**, somewhere between
times \(t-A\lceil(n-i)/m\rceil\) and
\(t+A\lceil(n-i)/m\rceil\). For \(b=o(\sqrt n)\) this
localizes a burst to sublinear time. This conclusion
allows wrapping and repeated phases.

## The local period needs only a collision bound

Use the [seven-cut argument](rank-clock-quiet.md) on any
seven consecutive unmarked sites. Write \(P_i\) for the
mass strictly before i, \(S_i=[x_i>0]\) and
\(F_i=P_i-P_i'\), with prime denoting the next inverse
tick. A left collision at i means \(F_i=-1\).

Suppose every uninterrupted run of collisions on these
seven cuts, intersected with the observed ticks, has length
at most B. On an interval of at least \(12(B+2)\) rows
trim \(4(B+2)\) rows at each end. At some cut in the seven,
\(P_i,S_i\) have a common period \(p\le B+2\) on the rest,
with one of the following shapes.

* The mass is constant and \(p=1\).
* Up to rotation the flux repeats a positive pulse of size
  \(p-2\), a zero and \(p-2\) copies of \(-1\), with \(p\ge3\).

This uses just the initial source in the
[list of six differences](rank-clock-quiet.md#the-list-of-six-differences).
For clarity, the following are all the time bounds needed to
replace n in that argument.

* A collision portion on a single occupied run is a suffix
  and takes at most B observed ticks. This handles the
  monotone and constant cases.
* In the case of two positive differences with a successor,
  an episode at j has at most one observed tick before its
  collisions, since the preceding site's empty ticks are
  isolated. Thus the end portions take at most \(B+1\)
  ticks each. In the incompatible case a zero at \(j-1\)
  after the first row can only lie in the final \(B+2\)
  ticks. Otherwise the forced episode at j would complete.
  In the periodic case every complete episode has length
  \(d+1\) and at least d collisions there, so \(d\le B\).
* In the alternating case the forced ordinary births at
  \(i+2,i+4\) and the selected birth at \(i+3\) begin
  their final collision runs by tick \(t+3\). All three
  episodes must complete within \(B+5\) ticks of the
  putative drop. The same contradiction excludes that
  drop away from the end. Isolated empty ticks and the
  collision cap then give a constant mass in the core.

Support follows from the constant adjusted mass as in the
original proof. No bound on a pile before the observed
interval is needed.

## Two consequences of a source on the right

Use cuts \(0,n\) with constant masses and supports as in
the [strip theorem](rank-clock-return.md#observation-cuts).
Let \(\ell_i(t)\) count consecutive collisions beginning
at t on cut i. Write \(\ell_0=\ell_n=0\). For \(i<r\),
\[
                         \ell_i(t)\le r-i+\ell_r(t).         \tag{1}
\]
Indeed two consecutive collisions at i require its right
neighbor present at the first one, since otherwise i would
drop. Thus a run at i forces a run at \(i+1\) at the same
time, losing at most its final tick.

Suppose r is a source with period q. Put \(u=0\) for
\(q=1\), and \(u=q-2\) otherwise. Its collisions have
length at most u. Use (1) on intervals with at least
\(r-i+u+1\) observed transitions remaining. If
\(d=r-i\le b\) and \(q\le2b+2\), then
\[
                  \ell_i(t)\le3b,\qquad x_i(t)\le3b        \tag{2}
\]
with \(4m\) later source ticks available. For the second
inequality, follow any pile larger than d along its
[characteristic](rank-clock-return.md#a-large-pile-must-reach-the-right-cut).
A stay with the next site occupied requires a collision
on that next cut, so there are at most \(u+d-1\) consecutive
stays by (1). Each move into an empty site costs one unit
and a stay cannot decrease the pile. Within \(d(u+d)\le3m\)
ticks the pile must send at least \(x_i(t)-d\) at r. The
largest positive flux there is at most u. This proves (2),
including the impossibility of such a crossing for a
constant source.

Now suppose i is itself a source, of period p. On a
common interval of at least \(2p+4m+2\) ticks, still with
\(d\le b,\ q\le2b+2\), one necessarily has
\[
                             p\le2b+2.                     \tag{3}
\]
Otherwise take the first two pulses at i. Both must reach
r by the same stay and move argument, as each injects
\(p-2>d\). If a pulse at s reaches r on tick v, then
\[
                        v-s=d+P_r(v)-P_i(s).
\]
This follows from the unit increase of the characteristic
coordinate (site plus mass through that site) on each step.
The right source must be nonconstant. The two masses
on the right are fixed at positive pulses
of the respective sources, so the two crossings are p
ticks apart. Hence \(q\mid p\). Since each crossing sends
at least \(p-2-d\), one also has \(q\ge p-d>p/2\),
contradicting the bound on q.

## Work left from the exterior in chunks

Take an interval I and a starting site a. Suppose there
is no chain of width b among the receiving sites strictly
after a in **any W consecutive rows** of I. For
\(J=\lceil(n-a)/m\rceil\), we claim
\[
           x_i(t),\ell_i(t)\le3b \quad(a\le i<n)
            \quad\text{after trimming } JA
            \text{ rows from both ends of I}.              \tag{4}
\]
We can take \(a=0\). The single-pile assertion follows by
taking a to be the site of that pile.

Begin with just cut n, whose collision count vanishes.
Add at most m sites on the left per step, trimming A
rows at each end. Suppose c is the first previously
bounded cut. Fix a time t on the newly trimmed interval.
On the W rows centered at t, every old cut has collision
length at most \(3b\) at every start. Every newly added
cut has collision length at most \(B=m+3b\) by (1)
with \(r=c\). This estimate uses no bound on the new
piles.

Select one source from each unmarked seven strictly to
the right of the new starting site in these W rows, and
append n. Every b consecutive sites in this range contain
such a seven, so successive sources are at distance at
most b, and the first is within b of the new starting site.
They all apply on the central \(2\cdot10m+1\) rows since
\(4(B+2)\le6m\). They initially have periods at most
\(B+2\). Starting at n and moving left, (3) bounds
**every** such period by \(2b+2\) on this same core.
There is ample room since \(2(B+2)+4m+2<20m\). Each
new site can now use (2) with the next strictly later
source in space. This proves (4).

The chunk width matters. Processing just one site at a
time with the same window would lose a factor \(b^2\)
in the outer time bound. The coarse collision estimate
across a whole chunk keeps \(JA\le16(n-a+m)\).

## Forcing the burst

Here is a finite form of the first theorem. Set
\[
  D=(2b+2)^2(3b+1)^b,\qquad K_b=W+4D.
\]
First take just K rows without a repeated phase, with
\(K\ge K_b\). Assume no chain of width b. If the longest
observed collision run has length \(B\le K/12-2\), use
the local source lemma and trim \(4(B+2)\) rows at each
end. The core has at least \(K/3\) rows. Include the two
exteriors. There is a source every b sites, and (3)
bounds all their periods by \(2b+2\), since
\(2(B+2)+4m+2\le K/3-1\). Discard the last \(4m+2\)
core rows so that (2) bounds all piles by \(3b\).

Between any two successive sources the strip row and time
modulo the least common multiple of the boundary periods
admit at most D possibilities. The remaining core has
more than D rows since \(D>32m\). This contradicts the
[strip injection](rank-clock-return.md#why-independent-repetitions-suffice).
Indeed every strip would have a repeated key, possibly at
different dates. Repeating each strip at its own recurrence
distance would give a legal continuation of the whole
packed motion, as the boundary readings are already
periodic. The head would have a period smaller than K,
yet takes the value n just once per packed lap.

Thus in the absence of the chain we must have
\(B>K/12-2\). A run of B collisions beginning at i
forces the \(B+1\) sites from \(i-1\) through
\(i+B-1\) to be occupied on its first tick by (1).

Now let \(K\ge K_b\) and
\(L\ge 2A\lceil n/m\rceil+K\). Then every L rows without
a repeated phase contain a K-row window with a chain
of width b.

Suppose otherwise. Use (4) with \(a=0\) and call the
trimmed interval J. Take any K-row window inside J. Its
longest collision run has length at most \(3b\), so the
first argument applies and gives the contradiction.

Finally \(\log K_b=b\log b+O(b)\). For \(K\to\infty\)
take the largest b with \(K_b\le K\). Then
\(b=(1-o(1))\log K/\log\log K\) and \(b^2=o(n)\) for
\(K\le n\), giving the stated \(40n\) bound. This forces
a burst but places no upper bound on the number of
different patterns that a long succession of bursts
can produce.

## Checks

The [checker](rank-clock-bursts.py) uses the packed laps
at widths 21, 22, 27, 28, 30, 32, 34, 36, 38 and 40.
It tests (1) at 3,901,900 adjacent pairs of collision
counts. On the maximal intervals unmarked at seven cuts,
287 windows meet the local period hypothesis, 221 too
short for the old threshold \(12(n+2)\). Each yielded a
source with the required shape.

On each of 309 piles above 21 it also finds an explicit
chain strictly to the right for the largest eligible
\(b=\lfloor(x_i-1)/3\rfloor\). On these samples the first
19 subsequent transitions always suffice. The largest b
tested was 13. This small-window observation is empirical.
The asymptotic K-row conclusion uses the proof above.

    python3 rank-clock-bursts.py

## Birth times along consecutive occupied sites

There is a way to control the second outcome of the local
dichotomy. At time t suppose sites \(j-1,\ldots,j+R-1\)
are all occupied. Use \(j-1\ge1\) for the moment.
At each of these sites i let \(g_i\le t\) be the start
of its present occupied episode. Adjacent starts are
different, since a birth requires an occupied sender on
the preceding tick.

On \(j,\ldots,j+R-2\) retain i when \(g_i>g_{i+1}\).
The following properties hold.

1. No two consecutive sites are omitted.
2. On the retained subsequence, start times are
   nonincreasing to the right. Across any subinterval
   their total decrease is at most the sum of the
   current piles in that subinterval.
3. At each retained i, its birth pile \(h_i\) is at most
   \(x_i(t)\) and \(g_i>t-2n\).

Indeed if \(g_i<g_{i+1}\) then i remained positive while
sending into \(i+1\), so \(i-1\) was empty at
\(g_{i+1}-1\). Hence \(g_{i-1}\ge g_{i+1}\), proving
the first claim. For two neighboring retained entries
u and v in the subsequence there are only two possibilities.

* If \(v=u+1\), then \(g_u>g_v\). Until the start of u
  it must have been empty from \(g_v\) onward. A positive
  u could not drop while v was occupied. Also \(v+1\)
  is positive from \(g_v\) onward by retention. Hence
  \(x_v(t)=h_v+g_u-g_v\).
* If \(v=u+2\), the skipped site w sent into v while
  remaining occupied, as above. It held one at \(g_v\).
  The same absence and persistence argument gives
  \(x_w(t)=1+g_u-g_v\).

These bounds on decreases use distinct sites. A retained i
never faced a vacant right neighbor before t in this
episode. Its pile has therefore never decreased. Its
collisions began at \(\max(g_{i-1},g_i)\) and have
numbered at most n, since each increases \(P_i\). If its
left neighbor arrived later, the difference
\(g_{i-1}-g_i\) is at most \(x_i(t)-1\), by the same
gain calculation. This proves the third claim.

When the left end \(j-1\) is the permanently occupied
head, take its start to be \(-\infty\). The same
arguments hold since the head cannot be absent.

On the packed samples above the checker compared 158,231
successive retained starts. Of 387,312 retained sites
it verified 319,994 forced marks using just the current
pile and the remaining number of collisions.

### A mass test for a chain

Let U be b consecutive sites among \(j,\ldots,j+R-2\)
with last site u. Write \(\mu=\sum_{i\in U}x_i(t)\).
If
\[
                  \mu<\min(K-1,j+R-u),                    \tag{5}
\]
then U is a chain in some K-row window containing births
between \(t-2n\) and t. Indeed each retained site in U has
at least \(j+R-u\) collisions in its current episode.
The consecutive positive block to its right shortens by
at most one site per tick while the left hits persist.
In particular its birth pile is strictly below its
collision count. All the retained starts fit in at most
\(\mu+1\) successive ticks, and one preceding row suffices
to include the birth transitions. There is a retained
entry in every two successive sites.

The last observation also works for a block larger than b.
For instance any row containing \(\Omega(n)\) consecutive
occupied sites forces a chain of **linear width** with
a charge in every two successive sites somewhere in the
preceding \(2n+1\) rows. Partition the first half of the
occupied block into a sufficiently large constant number
of equal pieces and choose the one of smallest mass. Its
mass is less than the half-length for large n.

## Reaching a linear range in sublinear time

Take a packed interval I with at least \(2^{\epsilon n}\)
rows without a repeated phase, for fixed \(\epsilon>0\).
Choose any \(K=K(n)\to\infty\) with \(K\le n\) and
constants \(0<\lambda<1,\ 0<c<1-\lambda\). Set
\[
 H=\lceil n/K^\lambda\rceil,\qquad
 b=\left\lfloor c\,\frac{\log K}{\log\log K}\right\rfloor .
\]
There are \(\Omega_\epsilon(n)\) consecutive sites i such
that for each i a b-chain meets \([i,i+H]\) in a single
K-row window inside I. The window and the chain may
vary with i. Thus the
[linear range result](rank-clock-return.md#short-windows-must-reach-a-whole-linear-range-of-sites)
extends to sublinear windows. The same region can serve
in exponentially many disjoint subintervals by applying
the result at rate \(\epsilon/2\) and pigeonholing the
endpoints.

For example, with \(K=\lceil n^\alpha\rceil\) for
\(0<\alpha\le1\), every stretch of
\(\lceil n^\beta\rceil+1\) sites in this region meets
such a chain for any \(1-\alpha<\beta<1\). Its width
can be any constant below \(\alpha+\beta-1\) times
\(\log n/\log\log n\), rounded down. The main statement
allows K to grow more slowly than any power of n.

### Bounding collision runs in an uncovered region

Call i uncovered when no chain as above meets \([i,i+H]\).
We only need cuts with \(R=i+H<n\). Put
\[
  U=\lfloor K^\eta\rfloor,\qquad
             \max(1/2,\lambda)<\eta<1 .
\]
Then \(bU=o(K)\), \(Kb^2=o(U^2)\) and
\(nb^2/U=o(H)\). After trimming \(5n\) rows from
both ends of I we claim that
\[
 \ell_j(t)\le B=2U
 \quad\text{for all receiving cuts }
         i-b\le j\le i+\lfloor H/2\rfloor .                \tag{6}
\]
The problem is that a single collision run of length U
may occupy much less than H space, even with the mass
cost (5). We will follow long runs to the right, choosing
their times in **decreasing or equal order** so that the
mass costs add.

A useful identity is that whenever \(\ell_j(t)>0\)
it equals the number of consecutive occupied sites
beginning at j at time t. In fact (1) is then an equality
for \(r=j+1\), since the right neighbor must be absent
on the final collision. Iterate to the first vacancy.
In particular, on an interval of sites in the uncovered
region all having \(\ell_j(t)\ge U/2\), every b
consecutive sites have total mass at least \(U/2\).
This follows from (5) using the whole occupied run. Our
times will have at least \(2n+K\) rows on either side in
I, so the resulting windows are available.

Suppose (6) fails. Moving at most b sites to the right
we get a cut \(j\in[i,i+\lfloor H/2\rfloor]\) with
\(\ell_j(t)\ge U\). Advance until the first a where
\(\ell_a(t)=U\). We can do so before reaching R, since
the preceding sites of this run in the region use at
least \(U/2\) mass per b sites. In fact
\(a-j=O(nb/U+b)=o(H)\).

Also \(U=o(H)\) is now necessary. The first
\(\min(\lfloor U/2\rfloor,\lfloor H/2\rfloor)\) sites
from j have at least \(U/2\) mass per b sites. Hence
\(\min(U,H)=O(nb/U)=o(H)\), so the entire U-site run
starting at a fits in the region.

### From one run to the next

Use a pair \((a,t)\) with \(\ell_a(t)=U\) and
\(a+U-1\le R\). Let W now denote the K rows ending
at t. Use a cut l in the first b sites of this run
unmarked on the transitions of W. There is even an
unmarked seven there. The adjusted mass
\(P_l+y_l\) is constant throughout W, with
\(y_l(t)=\ell_l(t)\le U\). Thus on all of W
\[
                        P_l(s)\le P_l(t)+U.                 \tag{7}
\]
On the first half of the run the mass test gives
\[
           P_{a+U}(t)-P_l(t)=\Omega(U^2/b).
\]
This much mass, up to \(K+U\), remains on these sites
at **every** earlier row in W by (7) and the upper bound
of one on a single increase of \(P_{a+U}\).

Find the first site \(z\in[a+U,R]\) with
\(\ell_z(t')\ge U\) at some \(t'\in W\). If none exists,
put \(z=R+1\) and stop after this step. Otherwise choose
any such \(t'\) and use the final U occupied sites of
this run as the next pair \((a',t')\), with
\[
                         a'=z+\ell_z(t')-U .
\]
If its last site exceeds R, also stop after this step.
When continuing, choose the next l, denoted by \(l'\),
by the same unmarked-cut rule. Put
\[
 (E,V)=
 \begin{cases}
    (l',P_{l'}(t'))&\text{when continuing},\\
    (R+1,n)&\text{when stopping}.
 \end{cases}
\]
At every time s in W we have
\[
                     P_E(s)\le V+K+U.                      \tag{8}
\]
When continuing, use (7) for the next pair if \(s\le t'\)
and the unit increase bound if \(s>t'\).

### Paying for the entire spatial advance

We claim
\[
                 V-P_l(t)=\Omega((E-l)U/b^2).            \tag{9}
\]
First, \(V-P_l(t)=\Omega(U^2/b)\) by the mass of the
first half-run and (8) at time t. In particular this pays
for \(O(U)\) sites. Next, if z supplies a new run,
every site from z up to \(a'-1\), truncated at R, has
at least U remaining hits at \(t'\). This pays for all
but at most \(U+b\) of the sites from z to \(E-1\), by
the mass test in blocks of b at that time, (7) and (8).

It remains to pay for \([a+U,z)\) when its length is
at least \(4b\). Throughout W the collision lengths
there are below U by choice of z. By (1) these lengths
on \([a,z)\) are at most \(2U\). Thus every unmarked
seven in \([a,z)\) supplies a source after trimming
\(4(2U+2)=o(K)\) rows on either side of W. Select one
per such seven. Every b sites contain a source and all
periods are at most \(2U+2\).

At the midpoint of W there is a pile of size
\(\Omega(U/b)\) in \([l,a+U)\) by the persistent mass
bound. The next source strictly to its right has period
\(p=\Omega(U/b)\). Indeed the crossing proof of (2)
gives a pile bound of \(b+p\) since the crossing takes
at most \(b(2U+b)=o(K)\) ticks. This large period
continues unchanged across all the following sources
in \([a,z)\). The proof of (3) still applies with this
same bound on crossing time. There is room for the first
two pulses, and \(p>2b+2\).

Consequently every disjoint block of b sites in
\([a+U+b,z)\) contains an unmarked seven with this
large source period. By the
[mean pile bound](rank-clock-quiet.md#a-common-subexponential-period-on-most-of-a-row)
the mean mass in each such block on the common trimmed
window is \(\Omega(U/b)\). Thus at some time s in W
the mass in \([l,E)\) is at least
\(\Omega((z-a-U)U/b^2)\). Equations (7) and (8) convert
this into a bound on \(V-P_l(t)\), with additive error
\(O(K)\) absorbed by the first half-run bound. Combining
the three estimates gives (9).

Summing (9) telescopes, since the V at one step is the
next \(P_{l'}(t')\). There is enough room in time for
this construction. Each completed step also increases
this mass by \(\Omega(U^2/b)\), so any partial sequence
has at most \(O(nb/U^2)\) completed steps. The total
backward time displacement so far is \(O(nbK/U^2)=o(n)\).
The initial trim therefore allows the next step whenever
needed. Each continuation advances a by at least U sites.
At termination (9) gives
\[
        R+1-l_{\rm initial}=O(nb^2/U)=o(H).
\]
But the starting cut was at most \(i+H/2+o(H)\).
This contradiction proves (6).

### Periodic readings on uncovered cuts

Take any K consecutive rows inside the trimmed interval.
On the cuts of (6), each unmarked seven supplies a source
after trimming \(4(B+2)=o(K)\) rows on either side.
Use these cuts and both exteriors. Near i there is one
at least every b sites. More precisely, every block of b
receiving cuts in the range of (6) that meets \([i,i+H]\)
contains a source, since it cannot be a chain. If i is
not itself a source, the strip enclosing it therefore has
width at most b.

Any source period \(p>2b+2\) bounding that strip must
continue unchanged across successive strips to the right
while still in the range of (6). In fact the same argument
as in (3) works when both source periods are at most \(B+2\).
A crossing takes only \(b(B+b)=o(K)\) ticks by (1), so two
pulses still reach the next source inside the common core.
If the period reaches cut n this is impossible, as the exterior
has period one. Otherwise there are \(\Omega(H/b)\) copies
of p before leaving the range of (6).

The sum of these periods is \(O(n)\). Indeed the
[mean pile bound](rank-clock-quiet.md#a-common-subexponential-period-on-most-of-a-row)
pays for each source at a site in its seven, and each
site belongs to at most seven selected blocks. There is
room for many complete cycles since \(B=o(K)\). Thus
both periods bounding the strip are at most \(O(nb/H)\).
For their least common multiple Q the
[two-phase alignment](rank-clock-return.md#the-two-phases-cost-just-one-large-period)
now gives
\[
                    Q\le (b+2)O(nb/H)=K^{\lambda+o(1)} .
\]
Here alignment only requires the same two short crossings
when the left period exceeds the strip width by more
than two. The [pulse encoding](rank-clock-return.md#encoding-a-row-by-the-pulses-it-reaches)
uses these same local bounds. All large piles on the
first half of the core reach the right cut in at most
\(b(B+b)\) ticks. It costs at most
\(2^{2b+1}(b+2)!=K^{c+o(1)}\) possible strip rows per phase.
The number of keys is \(K^{\lambda+c+o(1)}=o(K)\). By
repetition, \(P_i,S_i\) therefore have a period at most
a quarter of the core length. For i itself a source its
bound \(B+2\) suffices directly.

Slide the K-row window through the trimmed interval.
The [overlap argument](rank-clock-return.md#keeping-one-set-of-cuts-in-time)
gives a single period at most K at each uncovered cut
on the common long core. Include all uncovered cuts with
\(i+H<n\) and both exteriors. By the strip injection one strip
must distinguish exponentially many times with at most
\(K^2\) phases. The mass binomial bound in that theorem
forces this strip to have linear width. Dropping
the final H sites if necessary leaves a linear interval
consisting entirely of covered sites, as claimed.

### An interval bound from the chain locations

Only the last application of strip injection used the
exponential size of I. For any length L without repeated
phases, let d be the largest distance between successive
uncovered cuts with \(i+H<n\), including the exterior
cuts 0 and n. For all sufficiently large n we obtain
\[
             L \le 12n+K^2{n+d-1\choose d-1}.
\]
Indeed for \(L>12n\) the initial trim leaves room for
sliding K-row windows. Their cores cover all but at
most another \(2K\le2n\) rows. Apply the mass binomial
bound on that union. Thus if d is sublinear the whole
interval has subexponential length. To conclude this
for the packed period one would need such a bound on d
for a sufficiently long interval, or another way to
bound its length when the chain locations are dense.
No such bound follows here.
