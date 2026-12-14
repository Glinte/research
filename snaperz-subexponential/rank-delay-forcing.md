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

## A cube of legal splices of linear dimension

Suppose the *physical* alternative is forced by exponential
B with \(G=2^{o(n)}\). Then even a single stretch must
support a cube of dimension \(q=\lfloor cn\rfloor\) for
some fixed \(c>0\). There are q positive shifts
\(s_1,\ldots,s_q\) of total at most \(k/16\). Label each
vertex H, a subset of the q indices, by
\[
                      a_H=\sum_{i\in H}s_i .
\]
Throughout the common interval \(k/2\le t<3k/2\) take the
row at \(t+a_H\) for vertex H. These vertices have all of
the following properties.

* Their surplus words C are identical throughout the
  interval. Every directed edge from H to \(H\cup\{i\}\)
  for \(i\notin H\) gives a legal splice throughout it.
  Keep the first vertex's strict prefix and center support
  and the second vertex's strict suffix.
* The \(2^q\) dates are separated by at least
  \(T=\lfloor 2^{cn}\rfloor\) ticks at each fixed t.
* Except for at most a \(2^{-cn}\) fraction of integer
  \(t\in[3k/4,5k/4]\), all vertices have strongly separated
  rows. Compare the row at **any** tick of
  \([t+a_H,t+a_H+T)\) with the row at **any** tick of the
  analogous interval for a different vertex. On each
  strict side they differ at cn or more sites.

In particular there are \(2^q+q2^{q-1}\) distinct
trajectories from the vertices and edges. Their strict
prefixes all follow the modified-prefix evolution with
identical inputs. They differ already at a single good t,
since two distinct ordered pairs
of endpoints differ in at least one endpoint. An edge
trajectory might be outside the packed lap. The vertices
themselves are all on that lap.

To prove this, use the [group of offset witnesses](rank-support-offset.md#counting-theorem)
before choosing its largest offset. The adjacent cut
ratio is exponential, and the losses in passing to this
group are polynomial in n and G. Partition the offset
range into n intervals of length \(k/(16n)\) and keep
a largest class. Now choose the largest remaining offset
as in that proof. This gives one stretch with a set D
of at least \(2^{\eta n}\) positive legal shifts at most
\(k/(16n)\) for some fixed \(\eta>0\). In particular
\(k\ge 2^{\eta n}\).

Sample q shifts from D independently with replacement.
All sums stay in \([0,k/16]\). At a directed edge the
earlier vertex satisfies \(t+a_H\in J\) for every t
in the common interval.
The single shift \(s_i\) therefore witnesses legality
and equality of C along this edge. Equality propagates
over the connected cube. We make no assumption that
the sums themselves are accepted shifts.

For any distinct H and K condition on all shifts except
one with index in \(H\setminus K\), interchanging the
vertices if needed. The probability of date separation
below T is at most \(2T/|D|\). For the row comparison,
fix t and both offsets inside the T windows. The K row
is fixed, and on either strict side the H row is injective
as a function of the remaining shift by the first claim.
Here \(T=o(k)\) ensures that the unshifted time in that
claim is in J. The number of side rows differing in
fewer than cn places from a fixed one is at most
\[
            W=\sum_{j\le cn}\binom nj\binom{n+j}j
                \le 2^{O(cn\log(2/c)+1)} .
\]
Choose the changed positions and their new occupancies
of total mass at most n. The expected fraction of failing
t, plus the probability of any date failure, is at most
\[
                 4^q(2T+2T^2 W)/|D| < 2^{-cn}
\]
for sufficiently small c. Some choice works as claimed.
The same bound works with any prescribed probability
distribution on the test times. Mixing the uniform
distribution equally with the uniform distribution on
up to \(2^{cn/2}\) nominated times ensures separation
at all nominated times as well, after reducing c.

One can also choose any \(1\le m\le q\) and replace the
cube by an m-dimensional grid. Distribute the q bits as
evenly as possible among the axes. For an axis with l bits
offer zero and \(2^l-1\) independent samples from D,
joining zero to every nonzero option on that axis. Vertex
dates use the sum of the chosen options. There are still
\(2^q\) vertices. Two distinct vertices use some nonzero
option in just one of the two, so conditioning on every
other sample gives the identical proof. In particular with
any fixed m the number of legal choices on *each* axis
is exponential, uniformly for all settings of the others.

The [checker](rank-delay-forcing.py) gives a small square
at width 28, site 16, \(k=64\), starting at 7391. Shifts
1 and 2 give all four directed edges. Their sum 3 fails
the original test on J. For every integer test time t
the four vertices differ pairwise at four or more sites
on the left and at one or more on the right.

Thus a sublinear bound on this cube dimension would
suffice for subexponential counting under the individual
mass hypothesis \(G=2^{o(n)}\). The proof uses the freedom
to choose the stretch after grouping the small shifts.

### A difficult query on every edge

The [binary mass test](rank-disjoint-offset.md#what-to-count)
allows a stronger requirement. Suppose its difficult-word
ratio F at a given budget is exponential and G remains
subexponential. A single query at one site and scale k
then gives the same cubes and grids with every edge and
vertex **difficult on the same interval**. Use that test's
centered coordinates. The common interval of legal splices
is now \([-6k,6k)\), sample t in \([-2k,2k]\), and require
difficulty on \([-k,2k)\). Every joint reading of the
annotated words on the common interval has a witness on
the packed lap.

Indeed the [restriction to small shifts](rank-disjoint-offset.md#additional-restrictions-in-the-mass-test)
with \(M=2n\) gives exponentially many choices at most
\(k/n\), so the total per vertex is at most k. Apply the
same sampling proof using injectivity for the binary test.
At vertex H the query for an outgoing edge with shift s
is \((X(t+a_H),Y(t+a_H+s))\). This pair is difficult on
\([-a_H,2k-a_H)\), since the individual shift is difficult
on \([0,2k)\). The stated interval contains that one and
difficulty persists on extension. The argument includes
s zero for the vertex itself. All readings just restrict
and translate the individual witnesses on \([-8k,8k)\).
The proof uses only heredity of the direct arithmetic test.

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
