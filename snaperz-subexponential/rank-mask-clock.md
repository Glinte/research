# Predicting only single collision bits in both directions

Use inverse time on the packed lap of width n from the root,
including time zero and omitting the return. For \(1\le j<n\)
write
\[
 P_j=\sum_{v<j}x_v,\quad S_j=[x_j>0],\qquad
 M_j=S_{j-1}S_j,\qquad N_j(t)=M_j(-t)
\]
with cyclic extension in the last definition. The factor
ratio of a word is the maximum of one and the number of
distinct k-letter substrings divided by k over positive k,
with no wrapping. Let E be the largest ratio of a **single**
collision bit \(M_j\).

**Theorem.** From n alone the [counter](rank_mask_clock.py)
computes the first packed return time, midpoint indicator
and pulse count in deterministic \(\operatorname{poly}(n,E,L)\)
bit work. L below counts difficult substrings of four readings.
The only predictions are individual collision bits on the
two clocks. There are no predictions for supports, transfers,
mass histories or episode lists. The extra cost of checking
the clocks together matters. Both growth bounds remain open.

## A bounded clock comparison

Write \(F_j=P_j-P_j'\), with primes denoting the next tick.
The reflected clock \(b=t+n-P_j(t)\) starts at zero and
is always between t and \(t+n-j\). By the
[edge identity](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
it advances as follows.

* At \(M_j=1\) the flux is \(-1\) and b stays put.
* At \(M_j=0\) the clock consumes one zero of \(N_j\) and
  the \(F_j\) immediately following ones. It stops on the
  next zero.

For a bit word W let \(z_W(t)\) count zeros strictly before t
and \(c_W(t)\) count transitions \(10\) ending at or before t.
Use zero for the bit before time zero. We have
\[
 N_j(b)=0,\qquad z_{N_j}(b)=z_{M_j}(t),\qquad
 S_j(t)=c_{N_j}(b)-c_{M_j}(t).                               \tag{1}
\]
Indeed each positive transfer into j creates a pile on the
next step and consumes one complete nonempty run of reflected
ones, including reaching the zero beyond it. Conversely every
such reflected run consumed comes from a positive transfer.
Each occupied run at j ends with a nonempty run of collisions
on its left. Once that left neighbor is present it persists
until j drops. Thus the completed collision runs count drops.
The site starts empty. This proves the last equality even
while a collision is in progress.

Take q the smallest even integer strictly greater than n.
Use two **separate** readings of each edge at tick t, writing
residues for the counts.

| Reading | Current letter |
|---|---|
| A | \(z_{M_j}(t)\bmod q,\ c_{M_j}(t)\bmod2,\ M_j(t)\) |
| B | \(z_{N_j}(t)\bmod q,\ c_{N_j}(t)\bmod2,\ N_j[t,t+n+1)\) |

In the B window look for a zero at offset \(0\le d\le n-j\)
whose zero count matches the A count modulo q. Such a zero is
unique if present, since zeros have consecutive ranks and
there are at most n candidates. Thus \(P_j=n-d\), and (1)
gives the support by exclusive-or, advancing the B transition
parity through position d. The current mask and the next
reflected zero then give \(P_j'=P_j-F_j\). Reject a missing
match, a collision at \(d=0\), or a noncollision for which the
next zero is absent through offset \(n-j+1\). These bounds
ensure \(j\le P_j'\le n\).

This decoder also works in **proposed** histories. The
reflected word starts at a known zero. Suppose the selected
offset is d. In a collision the same zero at offset \(d-1\)
is selected on the next tick. Otherwise the next zero is
selected, since the rank increases by one. In either case
the decoded \(P_j'\) therefore equals the following mass
if another input tick is present. This induction rules out
a false match due to modular wrap.

## Checking all updates

At each site i read the four letters for cuts i and \(i+1\).
Use constants for the exteriors \(P_0=0,S_0=1,P_n=n,S_n=0\).
With \(P=P_i,S=S_i,R=P_{i+1},U=S_{i+1}\) require
\[
           R\ge P,\qquad S=[R>P],\qquad R'=S+
                      \begin{cases}R&U=1,\\P&U=0.\end{cases}   \tag{2}
\]
The two mass readings at time zero are anchored by the ramp
and (1). Thus \(R-P=x_i\) is the true pile at the first
tick. As in the [mass counter](rank-mass-cuts.md), (2)
performs the inverse mass update at every cut. Adjacent
differences give the next true row. Induction proves every
step including the endpoint. It also proves the ordinary
collision predictions since \(M_j=[P_j'=P_j+1]\). For \(n>1\)
require \(P_1<n\) on every input tick after tick zero. This
excludes an interior return. Width one has period one.

The reflected prediction needs precise endpoints. The first
n columns of N are the collision masks of the known forward
ramp from the packed root through the all-one row. At each
literal tick t emit \(M_j(t)\) and \(N_j(t+n)\). The latter
is available from the computed next inverse row by
[particle retiming](support-mirror.md#what-one-edge-sees),
since \(D X(t+1)=A^{t+1}(1,\ldots,1)=A^{t+n}R_n\) for the
ordinary sweep A and packed root \(R_n\). Thus T proposed
ticks give precisely \(T+n\) reflected columns including
the ramp. Equations (1) and (2) force the emissions through
the final clock at each cut. That clock reaches at least
T. Check the last \(\min(T,n)\) predicted reflected columns
literally by retiming the endpoint and applying inverse
sweeps backwards along the reflected list. This covers all
predictions not yet consumed. Extending an accepted proposal
never changes an earlier window of B.

At the terminal cut \(j=n-1\) the offset d is the terminal
pile, either zero or one. From (1),
\[
 d=z_{M_j}(t)-z_{N_j}(t)+N_j(t).
\]
For \(d=0\) the current reflected bit must be zero. For
\(d=1\) the count difference is \(1-N_j(t)\). Since q is
even we can thus sum terminal parity on **each grammar
separately**. This gives the [physical count](counting-results.md)
without another pass around the lap.

## Which alignments cost work?

Use the four readings at one site, replacing exterior readings
by constants. For trial scale L, call a substring easy under
the [finite alphabet test](rank-disjoint.md#arbitrary-local-constraints-on-a-fixed-number-of-words)
if it has at most 64 ticks or the following holds. Some modulus
at most L works for all four words. In each residue on each
word, choose one default letter. For each other letter the
successive gaps between its occurrences in this residue have
at most L constant runs.

Take L to be the least positive integer such that, at each
site and each power of two k, the distinct **joint** k-words
that fail this test number at most \(Lk\). The definition
applies on the actual packed lap. Each B word is evaluated
with its full right margin at every tick, including near the
return.

* The predicted N bits starting at n are a rotated reversal
  of M, so their individual factor ratio is at most \(E+1\).
  The annotated A and B have ratios \(O(n^2 E)\) separately.
  A k-word uses at most \(k+n\) bits of a single mask, plus
  the initial residues and a previous bit. Cyclic extensions
  add at most \(k+n\) starts to the factor count.
* Build annotated grammars by the finite scan for both
  residues and the preceding bit, using \(O(n)\) states.
  For the B windows retain all full windows in each rule.
  Only n more can cross its seam. These steps take polynomial
  work even on wrong proposals.
* The [relation scanner](rank_relation.py) checks (2) directly
  on the four grammars. It sums signed intersections of
  progressions on easy blocks and searches for earlier joint
  copies on the others. The [first occurrence bound](rank-disjoint.md#a-bound-for-the-whole-word)
  restricts the number of splits. Thus at scale at least L
  every genuine segment passes, with a polynomial cap even
  on false proposals.

Apply the [synchronous discovery proof](rank-mass-cuts.md#scale-and-discovery)
to these two bit streams per cut. As there, a rejected extension
that agrees on its first unaccepted literal tick causes a
scale doubling unless that tick returns to the root. The
decoder has the required extension property and
\(\log p=O(n)\). This proves the cost including discovery.

A consequence of the [four-word displacement bound](rank-disjoint-offset.md#more-than-two-words)
is that exponential L with subexponential E requires
exponentially many different shifts on **one** stretch,
all realized as joint words on the packed lap and all
difficult even at a prescribed subexponential arithmetic
budget. The two readings of one cut may shift by different
amounts. The [two-cut test](rank-disjoint-offset.md) keeps
them together at the price of bounding individual mass
histories.

## How many zeros compete with the true match?

Here we restrict to genuine packed data. Count the candidate
zeros in \([t,t+n-j]\) strictly before and strictly after
b, calling the two counts \(\ell,r\). Since ranks are
consecutive, the least modulus that singles out b on this
window is \(1+\max(\ell,r)\). A modulus of \(n-2\) suffices
uniformly for \(n\ge6\). In fact the required modulus is at
most
\[
        n-\log_4 n-\tfrac32\log_4\log n+O(1).
\]
This bound concerns the search for b. The counter keeps its
larger even modulus for the parity computation and to make
the proof on arbitrary proposals independent of this estimate.

### Runs without collisions

On a zero of \(M_j\) the capped prefix
\[
        u_i=\min(x_i,j+1-i),\quad 0\le i\le j
\]
determines its own next value. At a positive site the
[inverse update](local-history.md#1-enough-local-information)
is \(1-S_{i-1}+x_i S_{i+1}\) with \(S_{-1}=0\). At an empty
site it is \(\max(0,x_{i-1}-1)\), and the cap on its left
is one higher. The only missing neighbor is to the right
of j. If j is occupied its left neighbor is empty, so the
cap of one stays filled regardless. A capped state cannot
repeat within a zero run. It would then avoid collisions
forever, whereas the all-one row occurs on every packed lap.
There are at most \((j+2)!\) capped states and some have a
collision. This also bounds runs crossing the root.

At \(j=1\) every two consecutive ticks have a collision
since an empty site one receives from a head of size at
least two. At \(j=2\) every five ticks have one. If site
two is occupied and site one empty, the head fills one
on the next tick while two stays occupied. While two is
empty, the first two piles have total at least three, and
site one reaches at least two within two steps. Indeed
an initial singleton there drops and leaves a head of at
least three. The next step fills two. These bounds apply
to the reversal N as well. A window of length \(n-j+1\)
therefore has at most \(n-2\) zeros when \(n\ge6\), using
length alone for \(j\ge3\).

### Candidates before the match

Put \(d=n-\ell\), so \(P_j(t)\le d\). The interval
\([t,b)\) in N contains \(d-P_j(t)\) ones. Trace M backwards
from t until all \(\ell\) corresponding noncollisions have
been read. Every reflected emission visited lies in that
interval. At a visited noncollision let p be its prefix
mass and c the number of collisions traversed on the way
back. Undoing a collision reduces the mass by one. Undoing
a noncollision increases it by the number of emitted ones.
Consequently \(p+c\le d\).

For fixed c the noncollisions are in a single zero run.
In inverse time site j can change support only once in the
run, from empty to occupied, and this strictly decreases
the prefix mass. So at fixed p the extra bit for site j
is fixed. Pad the j-site prefix by zeros to length p,
giving a Catalan row. Thus there are at most \(C_p\)
possible capped states, where \(C_p\) is the Catalan number.
By nonrepetition,
\[
   n-d\le\sum_{p=j}^d(d-p+1)C_p
       \le 4 C_d=O(4^d/d^{3/2}).
\]
The second bound uses \(C_{p+1}\ge2C_p\) for \(p\ge1\).
This gives \(d\ge\log_4 n+\tfrac32\log_4\log n-O(1)\),
immediately if \(d\ge n/2\), otherwise by taking logarithms
twice in succession.

### Candidates after the match

In fact \(r<T=j(j+1)/2\). Read the interval
\((b,t+n-j]\) in inverse order, starting at ordinary time
\(t+n-j\) and ending just after the last update, at b.
Write C for its number of collisions. Its length is
\(r+C=P_j(t)-j\). The final prefix mass is at least
\(P_j(t)\) since by [particle retiming](support-mirror.md#what-one-edge-sees)
particle \(P_j(t)\) has the same position at ordinary time
b as at inverse time t.

Here is a general bound that allows collisions to interrupt
the [silent interval argument](giant-activation.md#8-transferring-both-bounds-to-a-silent-interval).
After T or more noncollisions in any inverse interval,
the final prefix mass is at most \(T+C\), where C counts
all collisions in that interval.

Start one mark on every positive pile strictly before j.
When the right neighbor is occupied, the mark stays with
its pile and its mass cannot decrease. Otherwise move the
mark one site right with all but one unit of the pile,
ending the mark if it dies or reaches j. The marks remain
distinct because moves are into empty sites.

At distance a from j a mark moves or dies within a
noncollision ticks. Indeed at the first noncollision there
is an empty site somewhere to its right through j. If the
nearest hole is h sites away with \(h\ge2\), the two piles
just before it are positive. The second empties at the
next step. Thus the nearest hole advances at least one
site closer per tick, even during intervening collisions.
At \(h=1\) the mark moves or dies.

Consequently after T noncollisions every mark has ended.
A mark initially of mass x at distance a has contributed
at least \(x-a\) to total positive flux across j, since
each move costs one and a mark dying earlier has \(x\le a\).
Summing charges at most T units against the initial prefix
mass. The only incoming mass is one unit per collision,
proving the general bound.

In our interval \(r\ge T\) would therefore give
\(j+r+C=P_j(t)\le T+C\), impossible. Combining \(r<T\)
and \(r\le n-j\) gives \(n-r=\Omega(\sqrt n)\). Together
the two estimates prove the modulus bound.

## Checks

The [independent checker](rank-mask-clock.py) verifies (1)
and the actual updated masses on 267,756 edge ticks through
width 25, plus every return endpoint. It tries all smaller
moduli in the zero search. The largest minimum modulus is
18, first at width 23, edge 4, tick 23. The implementation
uses the larger even q to also handle false proposals and
the parity calculation.

The [tests](test_rank_mask_clock.py) check every prefix
through width 12, all 8,208 proposals at the three
(width, length) pairs (2, 2), (3, 3) and (4, 2),
every one-bit perturbation on both clocks
at width eight, a prefix of \(2^{40}\) laps and discovery
from n alone. The following discovery runs also agree with
direct simulation. The scale actually reached is one in all
three runs. This does not measure L, which covers all
substrings, including ones never proposed.

| Width | Period | Copied ticks | Longest copy |
|---:|---:|---:|---:|
| 19 | 936 | 378 | 79 |
| 21 | 1,874 | 1,094 | 153 |
| 22 | 940 | 373 | 81 |

    python3 rank-mask-clock.py
    python3 -m unittest test_rank_mask_clock test_rank_relation
    python3 -c 'from rank_mask_clock import MaskClock; print(MaskClock().packed(19))'
