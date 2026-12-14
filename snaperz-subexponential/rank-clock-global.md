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
