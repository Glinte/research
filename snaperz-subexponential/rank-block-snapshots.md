# Counting from interval masses at sparse times

Take the inverse packed trajectory of width n and period P.
Choose any nonempty set of sample times on a lap, in cyclic
order. Let \(d_j\) be the number of ticks from sample j to
the next sample, including the last gap back to the first.
Assume \(1\le d_j\le B\). The choice may depend on the
trajectory.

For each nonempty proper spatial interval I, read just
\[
               Z_I(j)=\left(d_j,\ \sum_{i\in I}x_i(t_j)\right).
\]
Use ordinary nonwrapping spatial intervals. Score the readings
**separately** by cyclic factor score E on the sample index,
the maximum distinct k-word count divided by k. Set
\[
 \mu=\mathbb E_I \log_2(2E(Z_I)),\qquad D=\max_i E(x_i)
\]
where the average is uniform over intervals and D still uses
**every physical tick**.

**Theorem.** For \(4(B+1)\le u\le n/16\),
\[
             \log_2 D=O\left(u\log(2n/u)
                      +B^2(n/u)^2\mu\right).                 \tag{1}
\]
The constant is absolute. In particular
\[
                              B^2\mu=o(n)                     \tag{2}
\]
suffices for deterministic subexponential counting from n alone.
Indeed take \(u=\lceil n(B^2\mu/n)^{1/3}\rceil\) at large n.
The [site counter](local-history.md) needs neither B nor
the samples. A sparse version below uses only interval masses
near selected boundaries. The growth estimate remains open.
The [row-average refinement](rank-block-snapshot-rows.md)
improves (2) when the costs at nearby cuts are comparable.

For example, use the [sixteen-zero visits](rank-mask-head.md)
and subdivide any gap longer than 932 into pieces of length
932 and one possible remainder. The sample count is at most
\(P/467+P/932\), since visit gaps are at least 467.
Through width 482 the visits alone suffice for this choice
of B. Unlike storing collision strings between visits, a
single letter always has at most \(932(n+1)\) possibilities.
The theorem needs no bound on head repetitions and allows
every interval shorter than \(o(n)\) to be omitted for fixed
B, as made precise below.
In a [rooted prefix with a free right boundary](rank-block-snapshot-gaps.md)
the gaps alone can have bounded score even when the interval
measurements beyond site 16 have exponential scores.

Another choice is to sample every B ticks, starting at zero.
Here the length field can be dropped entirely. Only the last
gap can be shorter, so tagging it adds at most one to each
score. At each length k up to the sample count only k starts
are affected.

## Advancing the unobserved part of an interval

Use the n cyclic spatial cuts labelled \(0,\ldots,n-1\).
When crossing the spatial seam keep the two physical ends
separate. Missing neighbor piles are zero. The [inverse rule](local-history.md#1-enough-local-information)
is
\[
 x'_i=\begin{cases}
 (x_{i-1}-1)_+&x_i=0,\\
 1-[x_{i-1}>0]+x_i[x_{i+1}>0]&x_i>0 .
 \end{cases}
\]
Thus one update loses at most one site of known data at
each end of a spatial interval. At the physical seam the
neighbor across it is ignored.

Take a strip \([l,r)\) containing a target site h.
At every sample give the B piles immediately **outside**
each end, on \([l-B,l)\) and \([r,r+B)\), together with
the next gap. Give the strip row just at the initial sample.
Then we can recover every strip pile on every tick until
the final gap ends. Indeed at a sample the combined row is
known from \(l-B\) to \(r+B-1\). Update its interior,
removing one site per side each time, for the prescribed
number of ticks. At the next sample at least the entire
strip remains known. Refresh the two outside lists and repeat.
The [implementation](rank_block_snapshots.py) uses only
the \(d_j\) nearest piles on each side for gap j. The
[tests](test_rank_block_snapshots.py) compare all recovered
ticks with the reversed forward sweep on small laps, including
irregular sampling and strips crossing the seam.

For strip width at most w, the cost of the initial row is
at most \(\binom{n+w}w\). A k-tick word starts within B
ticks of its preceding sample, and k consecutive samples
with their gaps always suffice to reach its end. Thus if
there are at most kG possible length-k sample readings
supplying the two lists and gaps, then the target score
is at most \(BG\binom{n+w}w\). We may also choose between
several strips according to the readings, counting the
possibilities with their chosen strip.

## Two alternatives for the outside lists

For each of two alternative strips around h, take the
\(B+1\) successive cuts bracketing the B outside piles on
each side. Call the two resulting sets of \(b=2(B+1)\)
cuts U and V. Require all these cuts distinct. Take one
further cut z. Only these scalar measurements are used.

* Measure the interval between z and each cut in \(U\cup V\).
* Measure the interval between each cut in U and each cut in V.

Always use the ordinary interval between the smaller and
larger labels. No pair **within** U or within V is needed.
Write \(L_{ij}=\log_2(2E(Z_{[i,j)}))\) for \(i<j\) and
use the same notation in reverse order. Define
\[
     T=\sum_{i\in U,\ j\in V}(L_{ij}+L_{iz}+L_{jz}).
\]
For the two strips of width at most w we claim
\[
       \log_2 E(x_h)\le
          \log_2\left(B\binom{n+w}w\right)+O(T).               \tag{3}
\]

Let \(P_i(t)=\sum_{v<i}x_v(t)\). Put the following words at
the vertices of the complete bipartite graph on U and V,
\[
                     X_i(j)=(d_j,P_i(t_j)-P_z(t_j)).
\]
From every crossing pair of vertices i and a we have
\[
                \log_2 E(X_i,X_a)=O(L_{ia}+L_{iz}+L_{az}).     \tag{4}
\]
In fact the three interval readings give the two signed
differences from z and their difference, each tagged with
the gap. Any two recover all three. At a first disagreement
at least two change, including if the gap differs. Use the
[first disagreement bound](rank-block-breaks.md#counting-first-disagreements)
with zero delay.

By the [bound per neighbor](rank-charge-star.md), assign
each start of a k-word on the sample clock to a center.
The number of possible readings on the center and its
neighbors, counting all centers, is at most
\[
       3k\sum_i E(X_i)\prod_{a\sim i}4E(X_i,X_a)
                              \le k\,2^{O(T)}
\]
by (4). In every case the neighbors give one complete
alternative. Differences at consecutive cuts give all
the outside piles for that strip. At the seam add n to
the difference when passing from cut \(n-1\) to cut 0.
The preceding reconstruction proves (3).

For a sparse test, take \(u=o(n)\) with \(4(B+1)\le u\).
One can cover the row with \(O(n/u)\) intervals of length
at most u. Use the same two choices of strips for all h
in each interval, placing the two left lists just beyond
its left end and the two right lists just beyond its right
end. The widths are \(O(u)\). This uses \(O(n B^2/u)\)
individual interval scores. It suffices that their maximum
log score times \(B^2\) is \(o(n)\). With fixed B and
\(u=\lceil\sqrt n\rceil\) this uses \(O(\sqrt n)\) scores.

## Choosing the cuts from an average

Fix h and work with cyclic coordinates relative to it.
Choose independent uniform starts for the four cut lists
and the additional cut z from the following five ranges of
offsets, respectively.
\[
      [-5u,-4u),\quad [-3u,-2u),\quad
      [u,2u),\quad [3u,4u),\quad [6u,7u).
\]
Use the first and third lists for U, the others for V.
Each list is obtained by adding \(0,\ldots,B\) to its
start. The spacing ensures distinct cuts, strips around
h of width at most \(10u\), and cyclic distance at least
\(u-B\ge u/2\) for every measured pair. Each pair is distributed with
point probabilities at most \(2/u^2\) after sorting.
Since there are fewer than \(n^2\) intervals, the expected
T is \(O(B^2(n/u)^2\mu)\). Choose a realization at most
this large and apply (3), proving (1).

In fact in the sum defining \(\mu\) one may replace every
term of spatial length below \(u/2\) or above \(n-u/2\) by zero.
If a prescribed sublinear distance is to be ignored for
fixed B, increase u in the choice following (2) to at
least twice that distance. This does not affect the conclusion.

## Measurements at sixteen-zero visits

The [scanner](rank_block_snapshots.cpp) follows the whole
inverse lap, saving prefix masses at each sample. It numbers
the observed gaps and uses a cyclic suffix scan on each interval
separately. The [small checks](test_rank_block_snapshot_scan.py)
compare every score with direct factor enumeration. For example,

```sh
g++ -std=c++17 -O3 rank_block_snapshots.cpp -o /tmp/snapshots
/tmp/snapshots 42 932
```

Here B = 932 throughout. The interval shown maximizes E.
The last column gives the number of distinct factors and
their length k as the unreduced ratio defining that score.

| n | Period | Samples | Mean log₂(2E) | Interval | E |
|--:|--:|--:|--:|:--|--:|
| 31 | 115318 | 246 | 7.277 | [19,24) | 223/2 |
| 37 | 386156 | 824 | 8.863 | [18,25) | 678/2 |
| 42 | 185444 | 395 | 7.490 | [20,32) | 322/2 |
| 45 | 729889 | 1557 | 9.780 | [18,26) | 1205/2 |
| 49 | 94695837 | 201981 | 16.231 | [22,37) | 196051/4 |
| 50 | 439822 | 936 | 8.646 | [24,42) | 712/2 |
| 52 | 1527300 | 3250 | 10.382 | [26,46) | 3069/3 |
| 56 | 926640 | 1972 | 9.245 | [24,46) | 1911/3 |
| 63 | 209109131 | 445970 | 17.403 | [24,42) | 434217/4 |
| 69 | 1125011 | 2394 | 9.782 | [24,57) | 1600/2 |
| 72 | 3778640 | 8042 | 11.550 | [26,68) | 7355/3 |

At width 63 the [full collision strings](rank-mask-head.md#how-many-strings-occur-between-visits)
distinguish 401,821 letters on edge 24. The smaller alphabet
here still distinguishes 434,217 four-sample records on one
interval. The table measures the observations only. All these
widths are below the range \(n\ge64(B+1)\) of (1), and the
measurements do not settle the asymptotic growth in (2).
