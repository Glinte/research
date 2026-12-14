# A single large mask forces exchanges across whole strips

A large collision ratio can propagate to many cuts. If it fails
to propagate, a *single stretch of the true packed lap* must allow
exchanges through all nearby strips bounded by simple cut masses.
The strip widths may be linear in n. Each exchange changes the
history of the original large mask, even after allowing small time
translations. In particular the exchanges carry information through
the interior of the strip.

This strengthens the spatial alternative in the
[exterior edge bound](rank-spread-edges.md) in the case of one
large mask. It also extends the [cube of legal delays](rank-delay-forcing.md#a-cube-of-legal-splices-of-linear-dimension)
to allow different cuts on different axes of the same cube.

Use the inverse packed trajectory x from the root, omitting the
first return. Take ordinary factors without wrapping and write g
for the maximum number of different length-k factors divided by k
over positive k, with minimum one. Write
\[
 P_i=\sum_{v<i} x_v,\qquad S_i=[x_i>0],\qquad M_i=S_{i-1}S_i,
 \qquad G_i=g(P_i),\quad E_i=g(M_i).
\]
Use exterior zero supports and allow cuts 0 and n, with masses
zero and n respectively.

## A test at one pair of cuts

Fix \(0\le l<j<r\le n\), and set \(d=r-l\). For a dyadic k take
an actual packed stretch at dates \(t+w\) for \(-14k\le w<14k\).
Let \(J=[-12k,12k)\). Use delays s with
\[
                           |s|\le k/(32n).
\]
A splice with delay s is the following trajectory over J. At w use

* the strict prefix \(x_{<l}(t+w)\),
* an intervening row \(Z_s(w)\) on sites \([l,r)\),
* the suffix \(x_{\ge r}(t+w+s)\).

Require Catalan rows and the exact inverse updates on this interval.
Require the entire intervening history to occur at this strip of
the packed lap, possibly at another date. In particular the internal
edge j has a genuine packed history \(W_s\) in the splice. Take
delay zero with the unchanged rows.

Require three additional agreements.

1. For some \(u,v\in[0,k)\) common to the delays,
   \[
   \begin{split}
       Z_s(a-u)&=x_{[l,r)}(t+a-u),\\
       Z_s(a-v-s)&=x_{[l,r)}(t+a-v)
   \end{split}
   \qquad(a=-6k,0,6k).
   \]
   Thus at three times the spliced row agrees with the unshifted
   row all the way through the strip. At three other, possibly
   coincident, times it agrees through the strip from the right.
2. In \(W_s\) some length-k word starting in \((-k,k)\) has
   least period greater than \(k/4\).
3. For distinct s and b and **every** \(|h|\le k\),
   \[
       W_s[-4k,4k)\ne W_b[h-4k,h+4k).
   \]

Let H be the maximum size of such a delay family, taking at least
one. With \(C_d=\binom{n+d}{d}\), at every width
\[
               H=O(E_j),\qquad
               E_j=O(n G_l G_r C_d^6 H).                 \tag{1}
\]
The lower bound on \(E_j\) uses only conditions 2 and 3 and the
packed occurrence of the intervening histories. Indeed translate
the starting position of \([-4k,4k)\) by all integers from zero
through \(\lfloor k/8\rfloor\). For one s the corresponding words
are distinct by condition 2. Across delays use instead the
length-\(10k\) extensions starting at \(-5k\) plus the translation,
so equality would contradict condition 3 on their common interior.
These give at least \(Hk/8\) different packed \(10k\)-words if
\(H>1\).

## Obtaining the witnesses

Take k maximizing the dyadic factor ratio of \(M_j\). This ratio
is at least \(E_j/2-1\), by extending to the next dyadic length
and dropping fewer than that many starts. At least half the
different k-words have least period above \(k/4\). Indeed words
with smaller or equal period are determined by their first half.
To see uniqueness for periods a and b at most \(k/4\), each next
letter after the common half equals the letter a or b positions
back respectively. Those two earlier letters agree since both
agree with the letter \(a+b\) back in the common prefix. Induct.
There are at most half as many different half-words by the
maximization. At \(k=1\) every letter qualifies.

Use one start t per qualifying word. Discard starts less than
\(33k\) from either boundary. Use the words
\[
                        X=(P_l,S_l),\qquad Y=(P_r,S_r).
\]
Their ratios are \(O(G_l),O(G_r)\). In fact adjacent mass
differences give fluxes. A positive incoming flux makes the
next support one, zero preserves it, and negative makes it one
exactly when followed by another negative. The first support
and one final bit suffice, as in the
[cut mass bound](rank-support-offset.md#reading-the-cut-masses).
At the exteriors the support is constant.

Use the [template cover](rank-offsets.md#a-linear-number-of-templates-at-one-scale)
on X and Y. This gives \(O(G_l G_r)\) groups. Within a group
the same two templates on \([-32k,32k)\) occur around each t
with centers
\[
                x=t-u,\qquad y=t-v,\qquad e=y-x=u-v,
                \qquad 0\le u,v<k .
\]
Here x without subscripts denotes a date. Subdivide by the bin
of e among \(64n\) equal bins in \([-k,k)\). Finally subdivide
by the strip rows at the six dates \(x+a,y+a\) in condition 1.
Each row has at most \(C_d\) possibilities by total mass. Thus
there are at most \(O(n G_l G_r C_d^6)\) classes.

In one class choose **any** start t as the base. For another
start \(t'\), with primed coordinates, put \(s=e-e'\). At relative
date w take the strip of the donor at \(x'+u+w\). This has
X coordinate \(u+w\) and Y coordinate \(v+w+s\). So it has
the same X as the original prefix at \(t+w\) and the same Y
as the original suffix at \(t+w+s\). This proves condition 1
by the subdivision. The donor's chosen k-word starts at \(u'-u\),
as required in condition 2.

These are legal splices. The matching cut masses transfer every
prefix inequality from the relevant donor, including total mass.
At each join the flux
\[
                F_i=P_i-P_i'=x_{i-1}(1-S_i)-S_{i-1}
\]
is the one from the donor on the left of the join, since the
support on the right matches. It is also the one required
by the donor on the right by equality of the masses through
successive dates. This suffices at both exterior cuts as well.

For one fixed e there are at most k starts in the class. In
coordinates based at x, both exterior mass words are known
and the strip state at coordinate zero is fixed. Internal
fluxes follow from the row, so these data fix the strip going
forward and hence the chosen word once u is supplied. Distinct
starts were chosen for distinct k-words.

Start with delay zero and then retain donors greedily. After
each choice discard every remaining donor whose chosen k-word
occurs anywhere in the retained \(W_s\). This costs at most
\(24k\) starts, and deleting all donors with the same delay
costs at most k more. Equality forbidden by condition 3 in
either order would put the new donor's chosen k-word inside
the retained history. Thus at most \(25kH\) starts occur
per class. Including boundary starts proves (1).

## All nearby simple pairs at once

Fix \(\epsilon>0\) and suppose \(E_j\ge2^{\epsilon n}\).
There exist constants \(\delta,\eta>0\), depending only on
\(\epsilon\), with the following property at all sufficiently
large such widths. Consider **every** pair
\[
  l<j<r,\quad d=r-l\le\delta n,\qquad
  G_l,G_r\le 2^{\delta n}.                                 \tag{2}
\]
For a single k there is a set of at least \(k2^{\eta n}\) base
dates t, each of which works for every pair in (2). For each t
and each pair one can take at least \(2^{\eta n}\) nonzero
delays as above. The donor histories for **different pairs**
can also satisfy condition 3 against one another, with the
unshifted base history counted just once.

Indeed fix the common starts of the qualifying words before
the partitions. Their number is at least \(k2^{3\epsilon n/4}\).
For small enough \(\delta\), each partition has at most
\(2^{\epsilon n/8}\) classes since
\(\log_2 C_d\le d\log_2(\mathrm{e}(n+d)/d)\).
For each pair discard from consideration as *bases* all starts
in classes of size below \(k2^{\epsilon n/2}\). Even summed over
\(n^2\) partitions these exclusions leave the stated number.
The donors may still use the full original classes. For a
retained t carry out the greedy choice for the pairs in any
order, also excluding k-words in every previously retained
history at a cost of \(24k\) per history. Taking
\(\eta=\epsilon/4\) leaves ample room. Whenever (2) has a pair,
k itself is exponential by the number of delays.

This gives a propagation alternative. Either linearly many
nearby edges have exponentially large mass ratios or the
exchanges are necessary for every pair from two sets of
linearly many nearby cuts, one on each side. Indeed take
\(\lfloor\delta n/2\rfloor\) cuts on each side, unless an
exterior is closer. A pair involving an exterior cannot
supply so many delays by the multiplicity bound below,
so near a boundary one already gets the mass alternative.
A large mass ratio in turn requires a large individual
mask ratio or many offsets of a mask against its reflection
by the [exterior edge and clock bounds](rank-spread-edges.md).
Neither alternative is ruled out here.

## Multiplicity on both exterior regions

Take one of the families at a fixed t and pair. For each
\(|w|\le 8k\), neither map
\[
        s\longmapsto x_{\ge r}(t+w+s),\qquad
        s\longmapsto x_{<l}(t+w-s)
\]
has a fiber larger than \(C_d\). For the first map the unshifted
prefix is common. If the suffix and the inserted strip agree at
w, the entire splice row agrees. Invertibility forces the same
central history throughout J, contradicting condition 3.
For the second map compare each splice at \(w-s\), where all
use the same suffix. Agreement of the prefix and strip again
identifies whole rows. Now the two central histories would
agree up to a translation by the difference of the delays on
the interval of condition 3. Thus either kind of coincidence
requires different inserted rows. There are at most \(C_d\)
such rows. This works even if a given delay is legal in only
one direction.

## One cube with different strips on its axes

In fact at each retained base date t pick **any** sequence
of \(q=\lfloor cn\rfloor\) pairs \((l_i,r_i)\) from (2), allowing
repetitions. Here \(c>0\) is sufficiently small depending only
on \(\epsilon\). Choose one delay \(s_i\) for each pair so
that the subset sums
\[
             a_H=\sum_{i\in H}s_i,\qquad H\subseteq\{1,\ldots,q\}
\]
have all the properties below. Write \(T=\lfloor2^{cn}\rfloor\).

* The sums are mutually separated by at least T ticks. Each
  lies between \(-k/32\) and \(k/32\).
* At vertex H take the true packed row at \(t+w+a_H\).
  Throughout \([-8k,8k)\), every directed edge from H to
  \(H\cup\{i\}\), \(i\notin H\), gives a legal splice. Take
  its prefix before \(l_i\) from H and its suffix from
  \(r_i\) onward from the other vertex. The intervening
  strip is the donor history for axis i at offset \(w+a_H\).
* Even the **single mask** \(M_j\) on this interval
  distinguishes all \(2^q+q2^{q-1}\) vertex and edge histories.
  Each such mask word occurs on the original packed lap.
* Except for at most a \(2^{-cn}\) fraction of integer w in
  \([-2k,2k]\), the following holds for all distinct H,K
  simultaneously. Compare the packed rows at *any* ticks
  from their respective T-tick windows beginning at
  \(t+w+a_H\) and \(t+w+a_K\). For **each** i in their
  symmetric difference, they differ at cn or more sites
  strictly before \(l_i\), and also at cn or more sites from
  \(r_i\) onward.

For legality translate the corresponding splice by \(a_H\).
For distinction use condition 3 for different donors, treating
the unchanged trajectory as a donor too. For two translations
of the same donor use condition 2 and the different sums.
The translated interval contains the designated k-word in
both copies and the translation difference is at most \(k/16\).
Only the intervening histories on edges need to be genuine
packed histories. Whole edge rows need not occur on the lap.

Here is the sampling argument for the other properties.
Decrease \(\delta\) so \(C_d\le 2^{\eta n/8}\) in (2).
For repeated uses of one pair partition its family into
disjoint lists, one per use. Each list has at least
\(L=\lfloor 2^{\eta n}/n\rfloor\) choices. Take independent
uniform choices on these lists. Condition on all but one
delay \(s_i\) with \(i\in H\setminus K\), interchanging
H and K as needed. Put \(a_H=A+s_i,\ a_K=B\). The chance
of distance below T between these sums is at most \(2T/L\).

For a fixed row the number of possible side rows at
Hamming distance below cn from its restriction is at most
\[
                W=\sum_{h\le cn}\binom nh\binom{n+h}h
                 \le 2^{O(cn\log(2/c)+1)}.
\]
Choose changed places, then new occupancies of total at most n.
Fix offsets \(\tau,\sigma\) in the two windows. For the right
side and each w apply the first multiplicity bound at
\(w+A+\tau\), comparing against the fixed row at
\(t+w+B+\sigma\). At most \(C_d W\) choices of delay fail.

For the left side use the average over w. Group the pairs
\((w,s_i)\) by \(z=w+s_i\), which has at most \(5k\) possible
values. At fixed z the H row is fixed at \(t+z+A+\tau\).
The K row is at \(t+z+B+\sigma-s_i\), so use the **second**
multiplicity bound at \(z+B+\sigma\). All offsets used are
within its margins since \(T=o(k)\). At most \(C_d W\)
choices fail for each z, each determining w. Thus the
expected fraction of failing w for this comparison is at
most \(2 C_d W/L\). Averaging is useful because the two
multiplicity bounds apply with opposite signs.

Summing over pairs, axes and offsets, the expected fraction
of bad w plus the probability of any separation failure is
at most
\[
               4^q q\,(2T+3T^2 C_d W)/L < 2^{-cn}
\]
for sufficiently small c. Some choice works as claimed.
The argument uses the one invertible packed trajectory for
all axes. It does not impose any rule for composing
splices whose intervening strips are different.

## The head and moving observation cuts

There is a different strengthening at the head. One common
collection of windows can be distinguished on **every**
nonincreasing choice of observed edge, using one collision
bit per tick. The edge can change at every tick and the
reader can decide where to split the work between the two
directions of time.

Fix \(1\le j\le b<n\). Take N distinct k-words on \(M_j\)
and a packed occurrence t of each. Put \(m=n-j\) and
\[
                 t^*=1-t-k-m\pmod p ,
\]
where p is the period. There is a subcollection of size
at least \(N/C_b^2\) on which all the following readings
are injective. For any \(0\le h\le k\) choose two
nonincreasing schedules of edges in \([j,b]\). Read

* h ticks from t on the first schedule,
* \(k-h+m\) ticks from \(t^*\) on the second.

Both scans advance in inverse time, cyclically. The second
starts on the reflected side. Recover the initial k-word
from their bits. This works even if each next edge and the
split are decided from the bits read so far, using a common
deterministic rule and respecting the schedules.

Indeed retain common strict prefix rows on the first b
sites at t and separately at \(t^*\). These choices cost
at most \(C_b^2\). At each step with current edge i, the
strict prefix through site \(i-1\) advances from its own
row and the bit \(M_i\). The positive-pile term depending
on the exterior is precisely \(x_{i-1} M_i\) and an empty
pile needs no right data. Truncate the next row to the
next requested prefix. In particular we know \(M_j\)
on every input tick and \(P_j\) through its update.

The first scan gives the first h letters directly. The
second scan emits the [reflected mask](rank-mask-clock.md#a-bounded-clock-comparison)
\(N_j(v)=M_j(-v)\) from clock \(v+n-P_j(v)\) at each
input tick v. The offset is between zero and m. Hence
on integer lifts with \(t^*=1-t-k-m\), the emissions
cover
\[
                      [1-t-k,1-t-h).
\]
Reversing the result gives the last \(k-h\) target bits.
For a deterministic adaptive reader with fixed total
length the same transcript must lead to the same choices,
proving injectivity as well.

For two different retained occurrences let \(f_i,g_i\)
be the first offsets of disagreement on \(M_i\), on
the first and second scan respectively, taking full
lengths k and \(k+m\). Then
\[
 \begin{split}
       f_b<\cdots<f_j,\qquad g_b<\cdots<g_j,\\
       f_i+g_i\le k+m-1-2(i-j).
 \end{split}
\]
Indeed at the first discrepancy on \(M_i\) the first
\(i+1\) sites already differ. This requires an earlier
discrepancy on \(M_{i+1}\) if \(i<b\). At j the first
disagreements exist by the all-forward and all-reflected
decodings. Splitting at \(h=f_j\) forces
\(g_j<k-f_j+m\), proving the estimate.

Consequently if \(E_j\ge2^{\epsilon n}\) and j is
sufficiently near the head, one can take \(b-j=\Omega(n)\)
and at least \(k2^{\Omega(n)}\) distinct starts, by taking
a maximizing k and b a sufficiently small fixed fraction
of n. They work for all these schedules simultaneously.
The stated factor ratio uses no wrap. For constant forward
schedules its distinct k-words are ordinary factors, and
at most \(k+m\) starts of the reflected readings can cross
the seam. This conclusion requires neither a bound on
other masks nor an assumption on the occupied run lengths.

## Finite checks

The [checker](rank-clock-global.py) gives a small example of
the joining step at width 22. Take the prefix before site 7
from time 374, sites 7 through 9 from time 672 and the suffix
from site 10 onward from time 378. Advance all three in
parallel for 12 rows, using inverse time. Both cut readings
match, and the three initial strip rows are identical. The
joined row lies outside the packed lap but the motion is
exact. On edge 9 the original, joined and delayed words are
respectively

    011101111101
    011111011101
    011111011100

This checks the local exchange mechanism only. It does not
realize the asymptotic margins or a whole cube.

For the moving scans use \(b=8,\ k=4n\), at widths
16, 21, 22, 27 and 28. Group occurrences by both starting
prefixes and take one per distinct target in the group,
for all \(1\le j\le8\). The checker verifies the disagreement
inequalities and all splits and schedules for 11,331 pairs.
In either direction the longest possible match on a
nonincreasing schedule is obtained by always choosing
the largest matching edge still available. This choice
keeps every option that would follow a smaller edge.
Two windows could still agree at some split only if the
two maximum matching lengths summed to at least \(k+n-j\).

    python3 rank-clock-global.py
