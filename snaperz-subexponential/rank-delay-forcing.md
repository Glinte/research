# Distinct rows at both signs of a legal delay

The [legal shift test](rank-support-offset.md) requires many
different states on both sides of one site. We can demand
these differences **at every tick of a common interval, at
both signs of the same shift**. This applies even when only
one sign gives legal splices. The [single-mask counter](rank-mask-clock.md)
also leaves a second possibility, where a collision word
drifts relative to its own reflection. In that case the
prefixes at two reflected sets of dates must both be
injective.

Use the inverse packed trajectory with initial root and
without wrapping. Number sites from zero. At a receiving
site j write
\[
        P=P_j=\sum_{v<j}x_v,\quad R=P_{j+1},\qquad
        S=[x_j>0],\qquad U=[x_{j+1}>0].
\]
Exterior supports are zero. Strict prefixes and suffixes
exclude the site j itself.

## Physical shifts

Take the [cut or support test](rank-support-offset.md#the-legal-shifts-of-one-stretch)
with stretch \([0,2k)\), tested interval
\(J=[k/4,7k/4)\) and core \(I=[3k/8,13k/8)\).
The set D of accepted shifts, including zero, lies in
\([0,k/16]\). For each \(s\in D\) the common surplus words
agree at v and \(v+s\) on J. The strict prefix at v and
strict suffix at \(v+s\) combine by total mass into a legal
trajectory throughout J. On I neither P nor R has a period
equal to any positive difference in D, or the analogous
condition holds on S and U.

**Claim.** For every \(t\in[3k/4,5k/4]\), all four maps
\[
     s\mapsto x_{<j}(t+s),\quad s\mapsto x_{>j}(t+s),
     \quad s\mapsto x_{<j}(t-s),\quad s\mapsto x_{>j}(t-s)
\]
are injective separately. More generally, at any fixed
\(v\in J\) the two positive-shift maps are injective.

Compare two shifts s and r at \(v+s,v+r\). Suppose the
strict prefixes agree. The [modified prefix](rank-prefix-input.md)
stores these same sites and the terminal pile \(j+B_j-P\),
where \(B_j\) is the common surplus changing only at births.
Thus the modified states agree. On the two shifted copies
of J their entire inputs agree since each input is the first
difference of \(B_j\). The evolution for any fixed input
is a partial injection. Consequently these states agree both
forwards and backwards throughout the shifted copies. This
would give \(|s-r|\) as a period on I of both P and S,
since \(I\subseteq (J+s)\cap(J+r)\).

If the strict suffixes agree instead, join them to the
same prefix at v. The resulting rows coincide there, since
total mass fixes the remaining site. By invertibility of
the sweep they coincide throughout J. Hence R and U both
have the forbidden period. Finally for the negative-shift
comparison take \(v=t-s-r\in J\), so that the two times
are \(v+r,v+s\). This last argument is pairwise. It
does not assume that D is closed under differences.

The same claim holds for the [difficult binary test](rank-disjoint-offset.md#what-to-count),
using \(t\in[-2k,2k]\) there and its own J and I. The two
comparisons would identify the left and right query masks
respectively, since even the next-tick fields are supplied
throughout I.

## Shifts against the reflection of one edge

Let \(M_j=S_{j-1}S_j\) and \(N_j(t)=M_j(-t\bmod p)\), where
p is the packed period. Take two fixed length-\(2k\) patterns,
in M and N respectively, with middle k-words of least period
greater than \(k/8\). For each distinct \(d=y-x\) with
\(|d|\le k/32\) choose one pair of starts x and y. Require
\(k\ge 8(n-j)\). Discard any pairs with either start zero, losing
at most two by the period restrictions. Write
\[
           z=p-y-2k+1,\qquad z'=p-x-2k+1 .
\]
Then \(z'-z=d\), and the M and N patterns at z and
\(z'\) respectively are the reversals of the original N
and M patterns. In particular **the sums of the two dates**
\(x+z=p-2k+1-d\) are all different.

**Claim.** At every \(0\le t\le k/4\) both maps
\[
               d\mapsto x_{<j}(x+t),\qquad
               d\mapsto x_{<j}(z+t)
\]
are injective. Here x in an argument is a start date and
\(x_{<j}\) denotes the strict prefix row.

Indeed the strict prefix evolves deterministically from
its initial state and **just M**. At the final site of this
prefix the term \(x_{j-1} S_j\) in the positive-pile
update equals \(x_{j-1} M_j\). An empty site needs no
right data. Thus equal prefix states at the indicated
offset t in two M occurrences give equal P from t through
offset \(2k\). Hence their emissions to the
[reflected clock](rank-mask-clock.md#a-bounded-clock-comparison)
coincide from \(t+n-P(t)\) until \(2k+n-P(2k)\), using
relative coordinates and corresponding mass readings.
This covers \([k/2-k/32,3k/2+k/32)\) since
\(0\le n-P\le n-j\le k/8\).
In particular both copies of the middle N pattern occur
in the same relative word, at displacement at most \(k/16\).
This is impossible for different d. Apply the same argument
to the reversed patterns for the z dates.

## Small examples

The [checker](rank-delay-forcing.py) uses \(k=32\) in
both tests, starting the packed inverse lap at time zero.

* At width 24 and site 16, start the stretch at 869.
  The core mass periods are 40 and 30. The surplus words
  match on J at all shifts from \(-2\) through 2. Exactly
  0, 1 and 2 give legal splices. The strict rows distinguish
  these three choices at **both** signs.
* At width 29 and cut 25, the pairs of starts \((x,y)\)
  are \((3371,3370)\) and \((3857,3858)\). The middle
  periods are 26 and 28. The z dates are 7846 and 7358.
  The strict prefixes distinguish both pairs of dates
  at each offset from 0 through 10.

The checker also verifies the update from the strict prefix
and one collision bit and the resulting reflected emission
at all 267756 interior cut and tick combinations on full
packed laps of widths 2 through 25.

## Which cases must occur?

Write E for the largest individual M factor ratio, G for
the largest individual P ratio, and B for the largest ratio
of adjacent collision masks together. Suppose E grows
subexponentially and \(B\ge2^{\epsilon n}\) on a subsequence.
Then at each sufficiently large such width one of the
two claims above applies to a family of \(2^{\Omega(n)}\)
parameters, and k is itself exponential.

Indeed the ratio of adjacent masses is at least \((B-1)/2\),
since \(M_j=[P_j'=P_j+1]\). The [witnessed delay bound](rank-support-offset.md#requiring-witnesses)
therefore gives the first case unless G exceeds an exponential
threshold with sufficiently small fixed positive exponent.
In that event the [equivalence of mass and reflected mask
ratios](rank-support-offset.md#reading-the-cut-masses) up to
polynomial factors in n and the [offset test with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
give the second case. The length bound follows from the
number of different offsets. This is a necessary condition
for exponential B. A general growth estimate remains open.

## Independent assignments at prescribed times

The injectivity on every interior tick allows **any fixed
number of sampling times chosen in advance**. In the first
case we can use both signs and both strict sides at every
chosen time. Thus the four states associated to a single
delay have independent choices on large disjoint sets of
sites, even if a long strip around the join and the outer
ends is held fixed through exponentially many ticks.

More precisely, take either exponential family just obtained.
Call its parameter a, meaning s or d as appropriate. For
each of a fixed number r of observations choose **one map
from either applicable claim**, including its t. These
choices may depend on n. Let \(u_i(a)\) be the actual
sample date and \(V_i(a)\) the specified side of its row.
Take any integer \(b\ge 1\) satisfying
\[
                       b\log_2(2nE)=o(n).
\]
There is a constant \(c>0\), independent of b, and
\(T=\lfloor 2^{cn/b}\rfloor\) with the following properties.

* At each observation prescribe up to b intervals of sites
  totaling at most cn sites. One can retain parameters with
  the **entire motion** on those intervals fixed through
  \([u_i(a),u_i(a)+T)\), separately for each observation.
  Windows belonging to different retained parameters are
  disjoint, even across observation indices.
* Within observation i, compare **any tick** of one retained
  parameter's window with **any tick** of another retained
  parameter's window. The rows differ on at least cn sites
  of the specified side, even when comparing unequal offsets.
* On observation i there is a set of at least cn sites in
  its indicated side, with two distinct pile sizes specified
  per site. The selected sets are pairwise disjoint in
  space. **Every assignment at every observation together**
  occurs for at least \(2^{cn}\) different retained parameters
  on the actual packed lap. In particular this uses one
  common delay or offset per realization, even for many
  different choices of t.

The proof works also if one chooses an arbitrary family of
exponentially many legal delays satisfying the difficult
binary test, provided E is subexponential.

### Keeping complete strips fixed

Suppose initially there are at least \(2^{\eta n}\) parameters.
Each observation's dates are distinct as its parameter
varies. For x or z this follows from the middle-word period
tests on the opposite pattern, and for shifts it is immediate.
Select disjoint windows greedily, losing a factor at most
\(1+2r^2 T\), since each conflicting date lies within T
of one of the r selected dates.

The injectivity also holds separately at every fixed offset
through these windows. Indeed \(T=o(k)\) for small enough c.
In the shift tests the proof still applies if we extend
the allowed t interval on the right by \(k/16\). In the
reflection test \(t\le 5k/16\) works by the same emission
bound. For a fixed row the number of possible side rows
differing on fewer than cn sites is at most
\[
               \sum_{j\le cn}\binom nj\binom{n+j}j .
\]
Choose differing positions and then their new occupancies
of total mass at most n. Thus enforcing the claimed distance
greedily costs at most one plus \(r T^2\) times this bound
in family size, by considering all offset pairs and using
injectivity at the second offset. Its logarithm is
\(O_r(cn\log(2/c)+1)\).

At any fixed cut there are at most
\[
                     \operatorname{poly}(n)(T E)^2
\]
possible mass histories of length \(T+1\). Indeed the
[two-clock decoder](rank-mask-clock.md#a-bounded-clock-comparison)
needs length at most \(T+n+1\) on each mask, two initial
ranks modulo a number \(O(n)\) and constant additional bits.
A reversal or cyclic continuation costs at most length
many extra factors. The estimate uses E even when G is
exponential.

For each prescribed strip of sites \([l,h)\) freeze the
two endpoint mass histories \(P_l,P_h\). Also freeze the
initial piles on all prescribed strips. They determine
every interior pile on the entire window. Internal fluxes
are given by the pile update and both exterior fluxes by
the mass differences. For each observation the initial
rows cost at most \(\binom{n+\lfloor cn\rfloor}{n}\)
possibilities. The logarithm of the cost for all histories
at both ends of all strips is \(O(rb\log(2nE)+r cn)\).
With c sufficiently small, a largest class after these
choices retains \(2^{\eta n/2}\) parameters.

### Making the assignments simultaneous

Here are details of the extension of the
[two-sample argument](rank-spread-visit.md#keeping-choices-independent).
Regard each side as an n-vector by padding with zeros.
Freeze the quotients of all entries by a large constant K.
The cost is at most \(\binom{n+\lfloor n/K\rfloor}n^r\),
so we retain \(2^{\eta n/3}\) parameters. Each vector of
remainders is still injective separately. It is enough to
find the choices for these remainders.

Induct on r for any family of at least \(2^{\alpha n}\)
parameters and r such injective maps to words over K letters,
using at most n positions. By the
[shattering count](rank-spread-tail.md#comparing-the-midpoint-suffixes),
any \(2^{\alpha n/2}\) first vectors admit two independent
letters at each of \(m=\lfloor\delta n\rfloor\) sites,
for sufficiently small fixed \(\delta>0\). Before applying
this, discard every parameter belonging to a fiber of
size below \(2^{\alpha n/2}\) on **any** m positions of
the first vector. At most
\[
                 \binom nm K^m\,2^{\alpha n/2}
\]
are lost. Thus every assignment obtained on those sites
has the asserted multiplicity in the original family. This
proves the base case.

For each assignment take its original fiber. Freeze the
remaining r−1 vectors on those m sites, separately in each
fiber. This loses at most \(K^{(r-1)m}\), so decreasing
\(\delta\) leaves \(2^{\alpha n/3}\) parameters. Apply the
induction hypothesis outside the m sites, where the r−1
maps are still injective. Reduce the sizes of the resulting
sets to \(l=\lfloor\gamma n\rfloor\) for sufficiently small
positive \(\gamma\). Their prescriptions have at most
\[
                     \bigg(\binom nl K^{2l}\bigg)^{r-1}
                       \le 2^{m/2}
\]
possibilities. At least \(2^{m/2}\) first assignments now
share a single prescription. Shatter these binary assignments
again to retain a positive fraction of the m sites. The
common prescription supplies every combination on the
remaining r−1 vectors with exponential multiplicity for
each surviving first assignment. This proves the induction.
Finally reduce c to accommodate the resulting constants.

### Independent strips of sublinear width

For example, take any allowed \(b\to\infty\) and partition
the n sites as evenly as possible into b strips. Freeze
the first site of each strip and its incident masses at
each observation. In each observation at least
\(\Omega(b)\) strips have \(\Omega(n/b)\) selected sites
apiece, by the total number of selected sites. Thus each
offers \(2^{\Omega(n/b)}\) choices on its selected sites.
These assignments are simultaneous over all such strips
and all observations on the packed trajectory.

Moreover at **one** observation, take a complete realized
strip history for each of its choices. Replace strips in
any combination over all T ticks. This gives a valid
finite Catalan trajectory. Every joining flux agrees since
the first site of the strip on the right is fixed and the
mass at the joining cut has the same history on every
donor. Prefix inequalities within each strip follow from
its donor since the mass to its left is fixed. The resulting
rows need not be packed phases. The assignments of the
selected pile sizes are the part guaranteed to occur
together on the packed lap.
