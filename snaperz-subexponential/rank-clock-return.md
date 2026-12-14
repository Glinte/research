# A single interval needs a long chain of charged sites

Take L consecutive rows in inverse time on the packed lap with
no repeated phase. Call a receiving site charged if a birth
inside these transitions has pile h different from the number b
of left collisions in its episode. Count sites, regardless of
the number of charges at a site. The
[seven-cut result](rank-clock-quiet.md) requires linearly many
charged sites in every exponentially long interval.

In fact **one contiguous spatial interval of linear width**
must have a charge in every seven successive sites. Moreover
the piles across this interval, together with the site just
to its left, have almost no repetitions after trimming the
two ends of the time window. The result uses one
window at a time. Individual charged sites can change between
windows.

## Observation cuts

Index sites from zero. Write \(P_i=\sum_{v<i}x_v\) for the
mass before i, \(S_i=[x_i>0]\), and \(F_i=P_i-P_i'\) for the
flux, with a prime denoting one inverse tick. Include the
exteriors \(P_0=0,P_n=n,S_0=1,S_n=0\).

Suppose \(L\ge12(n+2)\). Trim \(4(n+2)\) rows on either side
to leave a core of \(T=L-8(n+2)\) rows. Use cuts 0 and n,
and every cut \(7\le i<n\) for which \(i-6,\ldots,i\) have
no charge in the original window. The seven-cut theorem
gives \(P_i\) a period \(q_i\le n+2\) on the core.
The same period works for \(S_i\) since
\(S_i=[m_i>P_i]\) with constant adjusted mass \(m_i\).
Use \(q_0=q_n=1\).

**Theorem.** For some consecutive observation cuts \(l<r\),
the following data distinguish all T times t on the core,
using \(Q=\operatorname{lcm}(q_l,q_r)\).
\[
                     \left(t\bmod Q,\ x_{[l,r)}(t)\right).       \tag{1}
\]
In particular each fixed strip row occurs at most
\(Q\le(n+2)^2\) times. Put \(d=r-l\) and let M be the
maximum strip mass on the core. Then
\[
           T\le Q{M+d-1\choose d-1}
             \le(n+2)^2{n+d-1\choose d-1}.                      \tag{2}
\]
At each fixed residue the strip mass \(P_r-P_l\) is fixed,
giving the first binomial. Every seven consecutive sites
strictly between l and r contain a charged site by the cut
selection.

### Why independent repetitions suffice

Suppose instead **every** strip has a repeated key (1).
The two occurrences need not be at the same times for
different strips.

Extend each boundary word \((P_i,S_i)\) periodically in both
directions, using the given period. Derive \(F_i\) by
differencing. For fixed boundary fluxes the strip update is
a partial injection. Subtract \(F_r\) at the last pile,
apply the inverse sweep to the strip alone and add \(F_l\)
at the first pile. This is the order of the gates on the
full row. It works also for a single site.

On each strip repeat the path from the earlier occurrence
of (1) up to but excluding the later one. Its length is a
multiple of both boundary periods. It obeys every strip
transition for the extended fluxes. It agrees with the
original strip throughout the core by determinism forward
and injectivity backward.

The leftmost support of this repeated strip agrees with the
prescribed \(S_l\) for all time. Likewise at its right end
\[
            x_{r-1}(1-S_r)-[x_{r-1}>0]=F_r .
\]
Both tests hold on the repeated path, hence everywhere.
Consequently **every join works at every time**, even with
different periods on the two participating strips. The
assembled trajectory follows the exact inverse sweep.
It agrees with the packed orbit at a core time, so it
coincides with that orbit forever.

Now look only at the strip containing site zero. Its
repetition length is less than T. The head therefore has
that same period, yet its value n occurs just once per
packed lap. This contradicts \(T\le L\le p\), where p is
the first packed return time. This proves (1).

## Time and width

For any positive integer b, if
\[
     L\ge12(n+2),\qquad
     L>8(n+2)+(n+2)^2{n+b-1\choose b-1},
\]
one needs at least b consecutive interior sites with
no run of seven uncharged sites. This gives bounds at
several time scales.

* If \(L\ge2^{\epsilon n}\) one can take
  \(b=\lfloor c_\epsilon n\rfloor\), since the logarithm
  of the binomial is \(O(b\log(2n/b))\).
* For \(b=\lceil\log_2 n\rceil\) it suffices to take
  \(L=\exp(O(\log^2 n))\). Each such window requires a
  logarithmic number of charged sites within one interval
  of logarithmic width.
* For every fixed b the displayed threshold is polynomial.
  A sharper local test uses the actual strip masses and
  boundary periods in (2).

The proof says more than a bound on the joint period of
many independent strips. Even if their least common multiple
would be exponential, the packed head rules out their local
repetitions occurring together. The condition places no upper
bound on how long a genuinely active strip can keep producing
new rows.

## A growing chain in every polynomial window longer than linear

We can improve the time scale considerably. Write \(\log\)
for natural logarithm in asymptotic statements. Under the
same hypotheses there is a spatial interval of \(d-1\)
consecutive interior sites containing no seven consecutive
uncharged sites and satisfying
\[
  \frac{T}{2}
    \le (d+2)(n+2)\,2^{2d+1}(d+2)! .                       \tag{3}
\]
One can still require (1) and (2) for the corresponding
strip of width d, with the modified cuts below. This gives
a quantitative conclusion at smaller scales.

**For every fixed \(\alpha>0\), every interval of at least
\(n^{1+\alpha}\) rows without a repeated phase has such
a chain of width at least**
\[
                (\alpha-o(1))\frac{\log n}{\log\log n}.
\]
In particular at least one seventh of this many sites, up
to rounding, must each be charged within that same time
window. More generally if \(L/n\to\infty\), replace this
width by \((1-o(1))\log(L/n)/\log\log(L/n)\). This follows
by taking logarithms in (3). For large widths of the strip
one can also use the mass binomial (2).

### Use the source of each short period

For every seven consecutive uncharged sites, take just
one cut **among those seven** at which the short period is
first supplied by the [six differences](rank-clock-quiet.md#the-list-of-six-differences)
argument, before continuation to the last cut. Collect
these cuts and the two exteriors. All still have periodic
\(P_i,S_i\) on the same core. Each now has one of two forms.

* \(P_i\) is constant and \(q_i=1\).
* \(q_i=b+2\) with \(b\ge1\). There is **one positive
  flux per period**, of amount b, at a fixed mass \(P_i\).
  The remaining fluxes are b copies of \(-1\) and one zero.

Indeed the nonconstant starting words in that proof have
\(m_i-P_i\) equal to \(b,b,b-1,\ldots,1,0\) up to cyclic
shift. In either form the range of \(P_i\) is at most
\(q_i-1\) and every flux to the right is at most \(q_i-1\).
Keep only one description per cut. Every seven uncharged
sites still contribute a cut inside themselves, so the
same interior condition holds for consecutive cuts.
Use the proof of (1) with this collection. Fix its strip
and write \(p=q_l,\ q=q_r\) locally.

### A large pile must reach the right cut

At a time t on the core, consider a site \(i\in[l,r)\)
with \(x_i(t)>D_i=r-i\). Follow the pile forward in
inverse time. When its right neighbor is occupied, stay
at the same site. Otherwise move one site right. A stay
cannot decrease the pile since
\(x_i'=x_i+1-S_{i-1}\) on such a tick, with exterior
support zero at site \(-1\). A move brings the pile
minus one into the empty next site. Thus the crossing
at r must be a positive transfer. For \(r=n\) it would
be impossible, so in that case such a pile cannot exist.

On the path, the integer
\[
                             i+P_{i+1}
\]
increases by exactly one per step, updating i with the
path. On a stay the mass increases by a collision. On
a move the next site was empty so \(P_{i+2}'=P_{i+1}\).
This is the [support characteristic](support-history.md#1-differences-move-along-nonmerging-characteristics)
applied until the pile crosses the cut. Before crossing
the displayed integer is at most \(r-1+n\), so the
crossing occurs on a tick v with \(v-t\le n+D_i-1\).
We use starting times with at least \(2n+2\) later
core rows. The exact equality at the crossing is
\[
          v-t=r-1-i+P_r(v)-P_{i+1}(t).                     \tag{4}
\]
Since the amount transferred is at least \(x_i(t)-D_i\),
we obtain the cap
\[
                  x_i(t)\le q-1+D_i                        \tag{5}
\]
for every i, including the small piles directly.

### The two phases cost just one large period

If \(p\le d+2\), then \(Q\le(d+2)(n+2)\) already.
Otherwise take two successive positive fluxes at l
on ticks \(s,s+p\) among the first \(2p\) core ticks.
There is room to follow both, since \(T\ge4(n+2)\).
At s the pile at l is empty. At \(s+1\) it is
\(p-2>d\) and \(P_{l+1}(s+1)=P_l(s)\). Applying (4)
gives its crossing tick v at r by
\[
                       v-s=d+P_r(v)-P_l(s).
\]
The right cut must have a positive pulse. Both masses
on the right hand side take the same values for the
next input and its corresponding crossing, so the two
crossings are exactly p ticks apart. Hence \(q\mid p\).
In both cases
\[
                         Q\le(d+2)(n+2).
\]
This alignment uses the actual motion of the piles,
independently of the total mass on the strip.

### Encoding a row by the pulses it reaches

At a fixed residue of t modulo Q, both \(P_l(t)\) and
the entire periodic right boundary in coordinates relative
to t are known. If \(q<d\), multiplying the
individual caps in (5), allowing zero as well, gives
at most
\[
             \prod_{a=1}^d(d+a)=(2d)!/d!\le 4^d d!
\]
possible rows.

For \(q\ge d\), the pulse times in (4) have a short
range relative to q. Indeed
\[
 \begin{split}
 v-t
    &\le D_i-1+(q-1)+\sum_{j=i+1}^{r-1}x_j(t)\\
    &\le d q+d(d-1)/2 .
 \end{split}
\]
The first bound uses the range of \(P_r\), the second
uses (5). Thus at most \(2d+1\) possible positive pulses
are needed. Distinct large piles correspond to different
pulses in strictly decreasing order of v as i increases.
Indeed \(i+P_{i+1}(t)\) increases strictly in i, whereas
\(v-P_r(v)\) is nondecreasing in v. Use (4).

Specify the subset of pulses reached. Then for each site i
give its value if at most \(D_i\), or a large-pile flag.
This costs at most
\[
             2^{2d+1}\prod_{a=1}^d(a+2)
                    \le 2^{2d+1}(d+2)!
\]
choices. Read from left to right, starting with \(P_l(t)\).
At a flag use the next pulse in decreasing order and obtain
\(P_{i+1}(t)\) by (4). This determines the pile exactly.

These counts hold on the first \(T-2n-2\ge T/2\) rows of
the core. Multiplying by the phase bound and using the
injectivity of (1) proves (3).

## The linear time scale

In fact the ratio \(L/n\) need not grow. Under the same
hypothesis \(L\ge12(n+2)\), let D be the **largest** distance
between consecutive source cuts. Then
\[
                  T/2\le (2D+2)^2(3D+2)^D .                \tag{6}
\]
Thus there are \(D-1\) successive interior sites with
no seven consecutive uncharged sites, where
\[
                 D\ \ge\ (1-o(1))\frac{\log L}{\log\log L}.
\]
For \(L=12(n+2)\) this forces a growing number of charged
sites inside a single interval of logarithmic width.
When L is exponential the mass binomial (2) gives the
stronger linear conclusion.

**Proof.** The divisibility argument applies to **each**
pair of consecutive source cuts. If some source period p
exceeds \(2D+2\), the pulse \(p-2\) reaches the next cut,
with amount at least \(p-2-D\) since every move costs one
and stays cannot decrease the pile. Hence the next period
q satisfies \(q\ge p-D>p/2\). But \(q\mid p\), forcing
equality. This continues all the way to the exterior n,
where the period is one, a contradiction.

Thus every period is at most \(2D+2\). By (5) every pile
in the first half of the core is at most \(3D+1\).
Use the strip satisfying (1). Its number of phases is
at most \((2D+2)^2\) and its width at most D, giving (6).

Some dependence on n in the time threshold is necessary.
The packed lap reaches the all-one row. The next \(n-1\)
inverse steps move from that row to the root, growing the
head and emptying one site at a time from the right. No
birth occurs on any of those steps.

## Where a tall pile forces large charges

There is a spatial version of (6) for any
\(x_i(t)=h\) in the first half of the core. Start the list
of cuts at i, followed by all source cuts strictly to its
right, ending at n. If the largest gap in this list is
\(D_i^+\), the same period propagation bounds each
source period strictly to the right by \(2D_i^++2\).
Use (5) at i with the next cut. Its proof needs only the
right boundary and gives
\[
                        h\le 3D_i^++1 .
\]
Thus somewhere strictly to the right of i, at least
\((h-1)/3-1\) consecutive sites have no seven consecutive
uncharged ones. This holds regardless of the total mass
to the right.

The characteristic (4) also gives a direct bound with a
specified starting row. It uses no source cuts. At any
time t start with a pile \(x_i(t)=h\ge2\) and let
\(R=n-P_{i+1}(t)\) be the number of particles strictly
to its right. Follow it through its first \(h-1\) moves.
On landing j, at site \(i+j\) and time \(t_j\), write
\(h_j\) for the birth pile and \(b_j\) for the number
of left collisions in this episode. The landings have
\[
 t<t_1<\cdots<t_{h-1}\le t+h-1+R\le t+n-i-1,\qquad
 h_j\ge h-j .
\]
Indeed each move enters an empty site and costs one unit
or less counting gains on stays. The same increasing
integer as in (4) proves that each required move happens.
Applying the identity through the last landing gives
\[
             t_{h-1}-t-(h-1)
               =P_{i+h}(t_{h-1})-P_{i+1}(t)\le R .
\]
The final time bound uses \(P_i(t)\ge i\).

Let \(a_j=(h_j-b_j)_+\) be the negative part of the signed
charge at this birth. **The following bounds hold at every
width.**
\[
 \begin{split}
     \sum_{j=1}^{h-2}a_j
         &\ge\left\lfloor (h-2)^2/4\right\rfloor-R,\\
     \#\{1\le j\le h-2:a_j\ge H\}
         &\ge \left\lfloor\frac{h-1-2H}{2}\right\rfloor
                                  -\left\lfloor\frac{R}{H+1}\right\rfloor
               \qquad(H\ge1\text{ integral}).
 \end{split}                                                \tag{7}
\]
Thus as \(h\to\infty\) with \(R=o(h^2)\), a positive fraction of the
following \(h-1\) sites must each receive a negative charge
of magnitude at least \(\lfloor h/8\rfloor\) on this
single passage. The times in the claim are the birth times,
even if the episode used to compute b ends later.

To prove (7), write \(w_j=t_{j+1}-t_j-1\) for the stays
before the next move. Their sum is at most R. If this
move is a final discharge then \(b_j\le1+w_j\), giving
\[
                  a_j+w_j\ge h-j-1 .
\]
If it is nonfinal, the old site is still occupied at the
next landing. Thus this landing is ordinary, and its own
first discharge is final. In every pair \(2u-1,2u\)
among the first \(h-2\) landings one can use the displayed
bound with right side at least \(h-2u-1\).
Summing these bounds proves the first inequality.
For the second use the pairs with \(h-2u-1\ge2H\).
Each pair failing to supply the required charge uses
at least \(H+1\) stays.

One may sum these inequalities over different starting
piles in **one row** without counting any birth twice.
Indeed at any fixed tick a characteristic's site determines
the initial value of \(i+P_{i+1}(t)\) by subtracting elapsed
time. These values increase strictly with starting site i.
Different characteristics therefore cannot use the same
site at the same tick.

## How many strips can fail to repeat?

Keep the source cuts used in (3). Look for a repeated
key (1) on each strip in the first
\(U=\lfloor T/2\rfloor\) core rows. A repetition gives
a periodic description of **the entire core** on that
strip by the strip update and its inverse. Call a strip
unresolved if there is no such repetition. At least one
has to remain unresolved.

* There are at most \(O(n/\log L)\) unresolved strips.
  In particular their number is bounded by a constant
  depending on \(\epsilon\) when \(L\ge2^{\epsilon n}\).
* For fixed \(0<c<1\), put
  \(b=\lfloor c\log n/\log\log n\rfloor\).
  Among strips of width at most b, the unresolved ones
  cover at most \(n^{1+c+o(1)}/L\) sites in total.
  The others all share a single period on the core of
  size at most
  \[
                 \exp\big(O(\sqrt{n\log n})+n^{c+o(1)}\big).
  \]
  In particular for \(L\ge n^{1+\alpha}\) and \(c<\alpha\)
  **all** strips of width at most b use this common period.
  For short windows the joint period may exceed the
  window length.

Indeed the sum of the source periods is \(O(n)\).
Each nonconstant starting period is paid for by a constant
times the [mean of a pile](rank-clock-quiet.md#a-common-subexponential-period-on-most-of-a-row)
in its seven sites. Each site lies in at most seven such
blocks. The sum of \(\log Q\) over all strips is therefore
\(O(n)\), since each boundary is used at most twice.

Let \(\mu\) be the mean strip mass on the first U rows. On
at least half of these rows the mass is at most \(2\mu\).
For an unresolved strip
\[
           U/2\le Q{\lfloor2\mu\rfloor+d\choose d}
                 \le Q\,2^{2\mu+d}.
\]
Sum logarithms using \(\sum\mu=\sum d=n\) over all strips.
Since \(U=\Theta(L)\), this proves the first assertion.

On a strip of width at most b the pulse encoding costs
at most \(K=2^{2b+1}(b+2)!\,=n^{c+o(1)}\) choices per phase.
For an unresolved strip \(U\le QK\), while the alignment
argument gives \(Q\le(b+2)(p+q)\). Summing this bound
over unresolved strips of width at most b and allowing
b sites apiece proves the claimed site count.

For the other strips of width at most b, one can take
the repetition distance at most QK by using the first
duplicate key. The distance is a multiple of Q, so
the common period can be taken to be the least common
multiple of all source periods times
\(\operatorname{lcm}(1,\ldots,K)\). Their logarithms are
\(O(\sqrt{n\log n})\) and \(O(K)\) respectively by the
same [least common multiple estimate](rank-clock-quiet.md#a-common-subexponential-period-on-most-of-a-row).
This argument does not require the sites on a repeating
strip to avoid charges.

## Finite checks

The [checker](rank-clock-return.py) uses the packed laps
at widths 21, 22, 27, 28, 30, 32, 34, 36, 38 and 40.
It tests (7) from 823,923 piles of size at least two,
following 2,014,042 landings with no duplicate birth
from any one row.

For (1) it uses the full lap and the maximal windows
without charges on seven consecutive sites, discarding
windows shorter than \(12(n+2)\) rows and repeated choices
of the same interval. Inside the quiet sevens it retains
all cuts directly exhibiting the required pulse shape
and support period on the core. Among 467 strips in the
71 windows, 396 have a repeated key on the full core.
The checker verifies agreement at the repetition distance
over the entire available overlap. Each window has an
injective strip. It also checks the fixed-delay alignment
in 27 cases and the pulse ordering and crossing-time
bounds on 39,514 large piles.

    python3 rank-clock-return.py

## Short windows must reach a whole linear range of sites

The charged chains in short windows cannot always occur
in the same small part of the row. Fix \(\epsilon>0\).
Take any interval I of at least \(2^{\epsilon n}\) rows
of the packed lap with no repeated phase. Fix constants
\[
  \alpha\ge0,\qquad 0\le\beta<1,\qquad 0<c<\alpha+\beta,
\]
and put
\[
  K=\lceil12(n+2)n^\alpha\rceil,\qquad
  b=\lfloor c\log n/\log\log n\rfloor,\qquad
  H=\begin{cases}0&\beta=0,\\ \lceil n^\beta\rceil&\beta>0.\end{cases}
\]
Call a chain b consecutive receiving sites with at least
one charge in every seven consecutive sites, using only
the transitions in **one K-row window** inside I.

For all sufficiently large n there are \(\Omega_\epsilon(n)\)
consecutive sites i with the following property. **For
each i some chain meets \([i,i+H]\).** The window and the
chain may depend on i.

* With \(\beta=0\), every site in this linear region lies
  in such a chain. One can use any positive \(\alpha\).
* With \(\alpha=0\), use windows of only \(12(n+2)\)
  rows. Every stretch of \(\lceil n^\beta\rceil+1\)
  sites in the region meets such a chain, for any fixed
  positive \(\beta<1\).

The same linear region can even work in exponentially many
disjoint subintervals of I, with all windows required
to fit in the relevant subinterval. Use disjoint blocks of
\(\lceil2^{\epsilon n/2}\rceil\) rows and the result for
rate \(\epsilon/2\). Pigeonhole the endpoints of the region,
costing at most \(n^2\) choices.

### Periodic readings in the absence of a chain

Call a cut i uncovered if **no** K-row window in I
has a chain meeting \([i,i+H]\). In any such window W
form the source cuts on its core as above. We show that
\(P_i,S_i\) on this core have a common period at most a
quarter of the core length whenever i is uncovered.

If i is itself a source cut, its period bound \(n+2\)
suffices. Otherwise i is strictly inside a strip of
width \(d\le b\). Indeed if its interior included b or
more sites we could choose b of them consecutively to
include i. There are at most \(n^{c+o(1)}\) possible strip
states per phase on the first half of the core by the
pulse encoding. The phase count Q satisfies
\[
                         Q\le n^{1-\beta+o(1)} .           \tag{8}
\]
For \(\beta=0\) this follows directly from alignment.

For \(\beta>0\), consider either source period bounding
the strip. If it exceeds \(2b+2\) then it must continue
unchanged to the right across every strip of width at
most b, by the proof of (6). No strip of greater width
can start to the right of i and strictly before \(i+H\),
since its first b interior sites would be a chain meeting
the prohibited interval. The high period cannot continue
up to the exterior period one. Thus it occurs at least
\(H/b-O(1)\) times among the source periods in W.
Their sum is \(O(n)\), so each such period is \(O(nb/H)\).
For the two boundary periods p and q, the alignment
\(Q\le(b+2)(p+q)\) proves (8).

Consequently the number of keys on this strip is at most
\(n^{1-\beta+c+o(1)}=o(K)\). The first repetition gives
a period this short on the whole core of W. It includes
the phase of the left mass and the entire strip state,
so gives \(P_i,S_i\) as required.

### Keeping one set of cuts in time

Slide W one row at a time through I. The two periodic
extensions of the readings of an uncovered cut from
successive cores agree everywhere. Indeed if their periods
are a and b, they agree on at least \(a+b\) rows. The
first extension therefore agrees with its shift by b
through a full period a. Hence both have period b, and
the common b rows suffice. This gives a **single period**
of size at most K at this cut on all of I apart from the
original \(4(n+2)\) rows on either end.

Use **all** uncovered cuts and the two exteriors for (1)
on this long core. The repetition proof only needs periodic
mass and support words. The phase cost is now at most
\(K^2\), polynomial in n. By (2) one strip must therefore
have linear width with a constant depending only on
\(\epsilon\). Every site strictly between these two cuts
has the desired short-window chain nearby.
