# What the two incident fluxes tell us separately

Use the inverse sweep and number sites from zero. At a receiving
site \(j>0\) put \(S=S_j=[x_j>0]\), \(L=S_{j-1}\), \(U=S_{j+1}\)
with exterior zeros. Write
\[
 D_i(t)=\sum_{v<i}(x_v(t)-1),\qquad
 F_i(t)=x_{i-1}(t)(1-S_i(t))-S_{i-1}(t)
\]
for the prefix surplus and the flux to the right, with
\(F_0=F_n=0\). Then \(D_i(t+1)=D_i(t)-F_i(t)\). On the
packed lap each flux has a [two-mask description](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
using one edge and its reflection.

There are **two common words** \(A_j,B_j\) determined by
\(F_j\) alone and also by \(F_{j+1}\) alone, using the initial
surplus at the packed root. They retain the surplus on every
empty tick at j. In particular many alignments of two fixed
flux patterns require local periodicity of these words. This
works at every width, including with long isolated waits.

## Values before and after each run

An episode is a complete positive run \([g,e]\) of S. Let
\(m=e-g+1\), \(h=x_j(g)\), and let b be the number of ticks
with L present in this episode. The inverse rule at a positive
pile is \(x'_j=1-L+x_j U\). At an empty pile the next value
is \(\max(0,x_{j-1}-1)\). Once L is present it persists as long
as S is present, and the final tick of an episode requires
\(L=1,U=0\). Thus the b ticks are a nonempty suffix.

Set
\[
 d=D_j(g-1),\qquad d'=D_j(e+1),\qquad
 \Delta=d'-d=b-h.
\]
Indeed \(F_j(g-1)=h\), and the only nonzero \(F_j\) inside
the episode are b copies of \(-1\). On all empty ticks define
\(A_j(t)=B_j(t)=D_j(t)\). Inside an episode define
\[
              A_j(t)=d,\qquad B_j(t)=d'.
\]
The A word changes across \(e\to e+1\), the drop. The B word
changes across \(g-1\to g\), the birth. Each change is by
\(\Delta\), with no other changes. The incoming flux \(F_j\)
determines these words. It gives S by a two-state scan.
At \(F_j>0\) the next S is one, at \(F_j=0\) it stays the
same, and at \(F_j=-1\) it is one exactly when the next flux
is again \(-1\). The packed root starts empty.

## The outgoing reading

Put \(Z=F_{j+1}\). At an empty tick Z is zero. Inside an
episode \(Z=-1\) if U is present and \(Z=x_j-1\) otherwise.
Consequently one of the following holds.

* **Invisible.** Z is identically zero throughout the episode.
  Then \(h=b=1\). The pile is one throughout and the right
  neighbor is always empty. All ticks before the last have
  L absent.
* **Visible.** There is one nonempty contiguous block of
  nonzero Z starting at g. If its last value is positive,
  this block ends at e. If its last value is negative, it
  ends at \(e-1\) and \(Z(e)=0\).

To see this consider any tick inside with \(Z=0\). A unit pile
faces an empty right neighbor. If it is the first tick of the
episode this situation persists to the end, because the right
neighbor receives nothing and the center can only keep one
or vanish. Otherwise a first zero is preceded by a nonzero.
That preceding value cannot be positive since a positive
transfer makes U present. It must be \(-1\). The unit pile
therefore came from a unit pile with L present. L is still
present at the first zero so it ends the episode. Finally no
episode can end with negative Z. Distinct blocks have at least
one separating zero on an empty tick of S.

Thus Z locates all visible intervals exactly. At any empty
tick \(D_{j+1}=D_j-1\). Summing the increments of \(D_{j+1}\)
between the empty ticks bracketing an episode gives
\[
                          \Delta=-\sum_{t=g}^e Z(t).
\]
In particular invisible episodes have no effect on either word.
Therefore \(A_j,B_j\) are recovered starting with \(n-j\) and
using just the nonzero blocks of Z, their signs and their sums.
More locally, off visible intervals the common value is
\(D_{j+1}(t)+1\). Inside a visible interval keep the value from
the preceding empty tick for A, and the value from the following
empty tick for B.

The missing support cannot in general be restored from the
outgoing flux this way. In particular a length-one episode
with \(h=1\) leaves no trace in Z. But at **even widths**
in the [alternating sectors](support-alphabet.md#two-ticks-at-even-width)
the invisible episodes are exactly those with \(h=b=1\).
In fact b is even if the initial absence of L is positive,
and b equals m otherwise. Hence \(b=1\) forces \(m=1\).
Both individual fluxes then determine the complete visible
schedule, including the endpoints of every visible interval.

## Comparisons on finite windows

The assumed initial surplus can be replaced by small boundary
data when comparing substrings. For a k-tick word of either
flux, its matching common word \((A_j,B_j)\) has at most
\(O((n+1)^3)\) possibilities. On the incoming reading supply
the starting S and surplus, plus the ending decisions of the
two-state scan. On the outgoing reading supply the starting
surplus at \(j+1\) and whether a first zero ends a visible
interval. Complete interior episodes or blocks are handled as
above. For the episode or visible interval meeting the left
edge, supply its d if it began earlier. For one meeting the
right edge, supply its \(d'\) if the next empty tick is beyond
the word. All surplus values lie in \([0,n]\). This also covers
one run spanning the word. At even widths the visible schedule
on the incoming reading needs only two more bits to classify
the possibly truncated episodes.

It follows directly that the factor ratio of the common word
is at most \(O((n+1)^3)\) times the **smaller** of the two flux
ratios. For fixed long words of both fluxes meeting at a set
of offsets, fix the two sets of boundary data at a cost of
\(O((n+1)^6)\) choices. Every difference of two retained offsets
is a period on the common overlap of the two decoded words.
Indeed the positions differing by that amount read the same
position on the opposite word. At even widths include the
visible schedule in this conclusion. A constant common word
gives no restriction on the offsets.

## Checks

The [cycle checker](rank-column-flux.py) reads fluxes by
differencing prefix masses on reversed ordinary sweeps. It
starts each column on an empty tick, skipping permanently
occupied columns on general cycles. It checks both readings
of A and B against the actual surplus and the inferred visible
intervals against the actual support.

| Sample | Episodes | \(d\ne d'\) | Invisible | Visible with \(h=b=1\) |
|---|---:|---:|---:|---:|
| All 826 cycles through width 10 | 33,098 | 18,350 | 8,789 | 2,167 |
| Packed even widths through 30 | 64,009 | 37,594 | 13,358 | 0 |
| Packed odd widths through 30 | 83,294 | 53,418 | 17,155 | 2,148 |

    python3 rank-column-flux.py
