# Forward cuts and an exact reverse adjoint

Any occupied site can serve as the right side of a moving cut. Its
earlier prefix need not be balanced. This gives a closed recursion
using only two kinds of smaller-width query, an ordinary power and
a first positive terminal event. It also gives an inverse jump that
answers a different question about the same trajectory.

Let $T(y)$ be the [stopped-marker clock](peak-gap-stopped.md) from
the last occupied site. For the packed canonical orbit $x_t=A^tR_n$
of period p write $f(t)=t+T(x_t)$ on $0\le t\le p$. The new reverse
clock $G(y)$ below gives its right adjoint $h(s)=s-G(x_s)$, in the
sense

$$
 f(t)\le s\quad\Longleftrightarrow\quad t\le h(s).
$$

Thus the two clocks even have the same distribution over a lap.
Both jumps can be assembled by at most n calls of each kind at
strictly smaller widths. Those calls can be costly. The resulting
exact algorithms do not establish subexponential work.

## 1. Assemble a forward jump without a profile

Write the current word as $q\Vert z$ with z starting positive.
Sweep q in isolation. Write r for the last value obtained. The
ordinary result, cut again at the moving marker, is given by

| r | new prefix | new suffix |
|---|---|---|
| 0 | $Aq$ | $A z$ |
| 1 | $Aq$ without the last cell | $A(1\Vert z)$ |
| at least 2 | $Aq-e_{\rm last}$ | $A(z+e_0)$ |

The boundary gate proves the rule. In the middle row the moving
cut goes one place left, and in every case the new suffix begins
with a positive site. In [particle retiming](family-reversal.md)
coordinates $r'=Dz$ the three suffix operations are respectively
$A^{-1}r'$, $1\Vert r'$ and $r'+e_0$. Indeed the last two are
injection into $0\Vert z$ and into z. The forward implementation
can work on z itself.

The first row contains the only potentially long waits. Each other
row consumes exactly one unit of q. Thus a cut can be followed to
the head by repeating the following procedure at most $\sum q$
times, provided its stopped clock is finite.

1. Find the first positive terminal time of q and its state at that
   time. Call the time d.
2. Run z for $d-1$ ordinary sweeps.
3. Apply the applicable positive row to the two results. The last
   value r comes from step 1, so only the suffix needs a new sweep.

Every first-event or power query has strictly smaller width than
the input, since both parts are nonempty until the last transfer.
The final transfer itself can use a full-width sweep. This extends
the [proper balanced prefix rule](prefix-completion-jumps.md) to
surplus, and works even for a prime word.

For a nonroot canonical phase, mark the last occupied site. Its
clock is finite since a positive site after a nonempty prefix
precludes the packed root, which the ordinary orbit eventually
visits. This also proves that the jumps cannot miss an earlier
root. [The forward counter](orbit_method_cut.py) begins after the
known $n-1$ expansion sweeps at $1^n$ and takes these jumps until
return to the root. When p is even it reads the midpoint by a
power from the latest retained checkpoint at or before $p/2$.
The odd case has midpoint bit zero.

## 2. Closing the two subqueries

A power has a finite horizon. A first-event query can have a finite
horizon or ask for proof of no future positive terminal. All events
refer to the post-sweep terminal and exclude time zero. Use the same
moving cut as in Section 1 at any positive site of index above zero.

* Pass any remaining horizon to the left event query. If it expires
  without an event, advance the right part independently up to that
  horizon. This ends the query.
* When watching for the first event of the whole word, also watch
  the right part throughout every independent interval. If it hits,
  take a left power up to the exact hit time and concatenate.
  On the actual transfer tick the right part is driven, so the event
  is checked on the new suffix. If the right part has a known first
  event, the left search can be capped there, inclusive.
* If the unbounded left search proves no future event, both sides
  stay independent forever. Ask the right side for its first event.
  A miss proves a miss for the whole word. On a hit, reconstruct
  the left part by one power.

At a completed cut the whole state has been reconstructed. Continue
from it unless the query has ended. If a state repeats at such
boundaries, the measured positive time difference is an ordinary
period. In a watched interval it has no terminal hit, so it proves
a permanent miss. For a finite horizon skip whole copies by integer
division. All repeated-state detection here is inside paid queries.

An initial zero can be factored out. For a packed head of mass M
in width w with $M<w$, the last $w-M$ sites stay zero by the
Catalan inequalities on the first M sites. Reduce powers to that
shorter width. For $M\ge w>1$ the first terminal event is at $w-1$
and expansion through $M-1$ is explicit. Width one is immediate.
These rules, with the strictly smaller recursive widths and finite
mass shells, prove termination. No membership oracle for a silent
cycle or a stopped basin is used.

## 3. The inverse clock

Given a state y of positive head, start a threshold at site $m=0$.
Until the last occupied site is at most m, use the following tick
with a simultaneous update, indexing sites from zero.

    m <- m + [y_m > 0 and y_(m+1) = 0]
    y <- I y,                                     I = A^-1.

The number of ticks is G, allowed to be infinite on other orbits.
This threshold need not itself be occupied.

To prove adjunction, consider one ordinary sweep from x to y. A
marker at j changes to $j-[j>0, c_{j-1}=1]$, where $c_i$ is the
effective input at gate i. This formula extends to all j, including
initially empty sites, and is nondecreasing. Its largest preimage
of the interval $[0,m]$ is $m+[c_m=1]$ if a successor exists.
The gate test $c_m=1$ is equivalent to $y_m>0=y_{m+1}$. A pull
leaves positive then zero, a push leaves both positive and an idle
gate leaves the first zero. The inverse clock is therefore tracking
the **largest** site at the earlier time whose marker can reach the
head by the prescribed deadline.

On the packed lap the inverse walk from s succeeds by time zero.
The first success while moving backwards is the latest t such that
$f(t)\le s$. Earlier t qualify as well. Indeed the marker one step
from the actual last occupied site still occupies a positive site
and hence cannot exceed the new last occupied site. Marker order
then preserves the comparison. This proves the claimed adjunction.

There is also a one-rank test. Let j denote the mass through m, and
$g_j$ the gap from the j-th particle to the next. Before termination,

    j <- j + [g_j = 1].

If the threshold advances, the inverse undoes a pull and preserves
the mass through the enlarged threshold. At a stationary threshold
an inverse gate adds one to the prefix exactly when both boundary
sites are positive. That means $g_j=1$, including when the threshold
site is empty since then the gap is larger.

For every positive integer r we obtain the sharper shifted identity

$$
 T(x_t)\ge r \quad\Longleftrightarrow\quad G(x_{t+r-1})\ge r.
$$

With both indices on the lap, this is $f(t)>t+r-1$ iff
$t>h(t+r-1)$. For an interval crossing the root both tests fail.
This proves equality of the two histograms. Iterating adjunction
also proves that the number of forward jumps from phase one to p
equals the number of reverse jumps from phase $p-1$ to zero.
Specifically $f^d(1)=p$ iff $h^d(p-1)=0$. Starting the forward
algorithm after the full expansion can shorten its list of jumps.

## 4. Assemble an inverse jump with forward queries only

Split the inverse state after threshold m as $u\Vert z$. Apply
different reflections to the two parts,

$$
 v=K u,\qquad r=D z,\qquad K=D A^{M-1}
$$

where M is the current mass of u. The [contact reflection](peak-gap-reflect.md)
samples rank i after $M-i$ forward sweeps, so v ends positive exactly
when u does. Retiming D preserves the first occupied position. The
three inverse cases take this form.

| condition | new v | new r |
|---|---|---|
| v ends in zero | $A v$ | $A r$ |
| v ends positive and $r_0>0$ | $v+e_{\rm last}$ | $r-e_0$ |
| v ends positive and $r_0=0$ | $A(v\Vert0)$ | $A(r[1:])$ |

In the first case the inverse boundary is idle. Both reflections
reverse ordinary sweeps. In the second case the inverse acts by
$I(u+e_{\rm last})$ and $I z-e_0$ on the two parts. On the right
this is inverse injection and hence a head decrement after D. On
the left the first M ranks of $K_{M+1} I(u+e_{\rm last})$ agree
with $K_M u$ by forward rank causality. They sample $M-i$ steps,
during which rank i can depend on at most the first M particles.
The added rank stays at the terminal site in the initial inverse
sweep since it started in a pile of at least two. This proves the
second case. In the third case the inverse moves the cut and gives
$I(u\Vert0)$ and $I(z[1:])$. Padding by a zero commutes with K by
the same rank bound. A changed right wall can affect rank M on
step one and rank i no sooner than step $M-i+1$.

Start with $v=(y_0)$ and $r=D(y[1:])$. Whenever v ends positive,
consume all $r_0$ units in one addition, charging $r_0$ ticks.
If r has no remaining mass, apply K to v and pad by zeros for the
actual endpoint. Otherwise remove the new leading zero of r and
append zero to v. Advance both by ordinary sweeps to the **first
positive terminal** of this enlarged v, including at least one
sweep. The right part still has positive mass, so both widths are
strictly smaller than the original. This batches the last row of
the table and all subsequent first rows. A failed left search proves
nontermination. The cut increases by one per such extension and
there are at most $n-1$ stages, including the final absorption.

[The reverse counter](orbit_method_adjoint.py) begins at $I R_n$,
takes these jumps to the packed root and obtains the even midpoint
by a forward power from an inverse checkpoint. The final reflection
uses the actual mass. Its quadratic cost on the diagonal is counted.

## 5. Checks and limits

Run `python3 -m unittest test_orbit_method_cut test_orbit_method_adjoint`.
Tests include all words over 0 through 3 up to width five, with the
positive-head restriction for the inverse threshold. They compare
first events, powers and shifted endpoints with literal sweeps.
The adjunction and iteration counts are checked on every phase of
canonical laps through width fourteen. The complete canonical
counters are compared to independent direct simulation through
width 26 forward and 27 in reverse.

These additional cold runs use `Counter(middle=True)` and
`Adjoint(middle=True)` separately for each n, including midpoint
readout. The internal cuts are chosen near the middle. The forward
outer cut is always the last occupied site.

| n | p | forward jumps | forward requests | reverse jumps | reverse stages | reverse requests |
|--:|--:|--:|--:|--:|--:|--:|
| 31 | 115318 | 118 | 106732 | 119 | 3231 | 115601 |
| 35 | 201661 | 94 | 188543 | 95 | 2910 | 199935 |
| 50 | 439822 | 45 | 496921 | 46 | 1933 | 487591 |
| 69 | 1125011 | 3 | 1391396 | 4 | 201 | 1228715 |

Requests count calls including cache hits. They exclude arithmetic,
hashing, retiming and actual gates inside each call. At width 69
the reverse calculation still uses 12456325 recursive local gates
plus 31880 initial and reflection gates. A small number of jumps
can hide extensive repeated work on smaller systems. Neither that
number nor the number of smaller requests has a proved
subexponential bound.
