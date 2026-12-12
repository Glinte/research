# Release at every proper rank

The [native release construction](cut-time-releases.md) extends to
every width and rank. The modifications account for an isolated
particle staying freely. Both the release and the intermediate
deposit have independent coordinates. The two half-steps between
these sections are bijections. At the final cut they act on two
equally large subsets of the width-one-smaller Catalan space.

## Section

Fix positive m,k and n=m+k. Use one-based particle ranks, zero-based
sites. Write r=p_m, q=p_(m+1). A release is a phase immediately after
the particle at rank m+1 detached from rank m. Its exact test is

    q = r+1,          p_m - p_(m-1) != 1.                       (1)

At m=1 omit the second condition. Write y for the first m particles
padded to width m, delta=m-1-r, and z for the k remaining particles
in the k+delta sites after r. Arbitrary choices are allowed subject to

* y is Catalan with final particle gap other than one.
* z has positive head and every suffix has mass at most its width.

For fixed y the number of these z equals

    [t^k] (C-1) C^delta,           C=1+t C².

Indeed a word with the suffix property and deficit c (width minus
mass) consists of c+1 Catalan factors, possibly empty, separated by
c zeros. Split at successive strict deficits of the prefix. A positive
head means the first factor is nonempty.

To prove (1), use the [rank gate](controlled-peak-recursion.md).
The gap q-r after a step is one exactly when q moved to the right,
called D. For this q step to occur the old q had to equal the new r.
If r took D the ranks were already separated. Otherwise r stayed
and the ranks detached. Again r took D exactly when its new gap
from rank m-1 is one. Consecutive q steps D can only continue as
long as q is increasing, so every nonconstant q trajectory has a
release (at the beginning of each D run). Conversely every release
has just increased q.

## First return

Use the ordinary sweep A, the sweep P stopping just before the last
occupied site of y, and L(z)=A(z+e_0). Denote motion to the left by U
and an isolated stay by F.

**Advances.** While r takes D on its isolated step, use

    y <- A y,     e = z_0-1,     z <- L(z[1:]).

At positive e go to the joined part immediately. Otherwise continue
with the first k upper particles again starting at the new r+1.
Indeed the last lower particle reaches the old z head, the combined
pile sends one unit onward, and z_0 units remain there. The injection
is well-defined since a D needs delta>=1.

**One arc.** At the first isolated non-D, follow the lower trajectory
through that step to the first return of r to its current position.
This is either a single F or a primitive U ... D excursion. The arc
length ell is finite by periodicity. Put

    y <- A^ell y,     w = A^(ell-1) z,     e = w_0,
    z <- 0 || A(w[1:]).

The upper head is positive throughout. The upper word evolves
independently until the final gate across the fixed boundary. There
the lower singleton pulls in the whole pile at the head of w. In
particular e>0. The number of terminal visits, read on the input
of each step of the arc, is exactly the corresponding count on z
for ell ordinary steps.

**Joined part.** At this point e>0 extra particles share the site
of rank m. In either case above this first such phase is called a
deposit. Follow these rules until e=0.

| Isolated motion of r | Lower update | Right update | New shared mass |
|---|---|---|---|
| U | A y | 0 followed by A z | e |
| F or D | P y | L(z) | e-1 |

A fall carries every shared particle with it. Otherwise a single
one is pushed to the right. For an isolated F the lower P and A
updates coincide, and on an isolated D the push is suppressed
for the lower state. The rules end at the next release by definition,
since q detaches on the last removal. There are at most m-1 advances,
m-1 joined falls and k removals. Each of these short steps contributes
the old z terminal entry to the pre-sweep visit count. This proves
first return using at most one independent interval. The
[code](peak_gap_release.py) allows callers to supply solvers for the
two ordinary computations on that interval.

## Bijections and counts

Use R for the y domain in (1). Let S be all Catalan y whose last
occupied pile is a singleton. Let d be the isolated initial D run
length from y in R. The map

    rho(y) = A^(d+ell) y

is a bijection R -> S. In fact R consists of phases immediately
after U or F, and S of phases immediately after D or F. On each
ordinary cycle starting at the former phases and skipping the D run
gives every phase just before U or F once. Pair each U with the
first D returning to its original site, and pair each F with itself.
This matches every D, as seen also by scanning the cycle backwards.
Taking the phase after the match proves the claim. It includes
constant trajectories with only F.

On any deposit, the lower coordinate s lies in S. Write c=m-1-p_m(s).
Besides s, a deposit has a positive e<=k and a parked right word b
of mass k-e and deficit c+e. Its one further restriction is

    b_0>0   implies   the final gap of s is one.                 (2)

The advance branch yields b_0>0 and the arc branch b_0=0. In fact
every triple satisfying the description occurs exactly once.

For the arc branch recover y by inverting rho. Remove the initial
zero of b and undo one ordinary sweep on the rest. Prepending e
recovers w. Indeed the remaining word is parked of deficit c+e-1
and ordinary inverse sweeps preserve its parked property by the
factor decomposition. Apply ell-1 inverse sweeps to recover z at
the start of the arc. For a depositing advance the gap condition
allows undoing an isolated D from s. Recover the previous right
word by inverting A on b, subtracting one from its positive head
and prepending e+1. In either case all earlier no-deposit advances
are reversed the same way, using e=0. Stop at the first lower row
in R. At a gap of one the preceding step must have been D, so the
backward search is forced. The inverse right operations preserve
the required suffix bounds. Thus release to deposit is bijective.
Deposit to release is bijective too, because their composite is
the first-return permutation.

For fixed y in R count the right inputs by the number a of
advances and the size e of the deposit.

| Branch | Range | Number |
|---|---|---|
| Depositing advance | 1<=a<=d, 1<=e<k | [t^(k-e-1)] C^(delta-a+e+2) |
| Arc | a=d, 1<=e<=k | [t^(k-e)] C^(delta-d+e) |

Indeed c=delta-a. In the first line the right factor count is
[t^(k-e)] (C-1) C^(c+e), in the second line it is just the count
after dropping the forced zero. For positive i,

    [t^j] C^i = i binom(2j+i,j)/(2j+i).

The counts take polynomial time in n including finding d, even
when ell is large. They cannot be applied independently to count
successive releases, whose right endpoints are prescribed.

## Final cut

At k=1 each y in R has exactly one right input. Only the arc
branch is possible, and every s in S has exactly one deposit.
The release permutation at width m+1 becomes

    R --rho--> S --sigma--> R.

To compute sigma(s), follow the isolated initial U run, say a
steps, then take one P step. For each such return

    elapsed = d + ell + a + 1,
    visits  = ell [p_m(s) = m-1].

During the arc alone q may occupy the terminal site. Its final U
and the joined part end the interval. Over a cycle the total a
equals the total d by net displacement, giving the period as a sum
of 2d+ell+1. At all k the packed root reaches the release with
y=R_m and z=1^k || 0^(m-1) after k steps.

Run `python -m unittest peak_gap_release_test` to check (1),
first returns, deposits and counts through width eight and the
last-cut bijections through m=9. The literal arc cost remains
charged in these calculations.
