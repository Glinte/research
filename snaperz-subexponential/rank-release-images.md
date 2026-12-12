# Repeated covers of one isolated particle range

The [recursive cover bound](rank-cover.md) permits a stronger
restriction on the rows that need a sparsity estimate. It is enough
to count the rows that can occur **between two long sequences of
covers**, and only at actual cover boundaries. The number of required
covers on either side can grow with the width.

Use the same band parameter b as in that bound. Consider a range of
w >= 2b adjacent particles and the internal cuts leaving at least b
particles on each side inside this range. Use either of two cover
rules consistently for all requests.

* The original greedy cover takes the shortest nonempty interval
  containing a contact at every cut of the band.
* The descending cover requires the cuts in decreasing order, each
  at the first contact strictly after the previous one. Thus two
  different cuts use different ticks.

For either rule draw a link from phase t to phase s>t on the first
packed lap when the cover from t ends at s and **both exterior
cuts** of the range, when present, are free on ticks t+1 through s.
Do not wrap links around the lap boundary. One interior cut may
have many contacts on a link.

For an integer r >= 0 count the distinct normalized rows at origins
t having a chain of at least r links ending there and at least r+1
links starting there. Normalize by subtracting the first particle
position. Let N(b,r) be the largest count over all ranges, zero
when there are none. Each row is counted once for its range, even
when the witnesses are in different exterior-free intervals.

**Theorem.** For either rule the corresponding recursive counter
has bit cost at most

    poly(n) exp(O((n/b) log((b+1)(r+1))))
        (1 + binom(n+2b,2b) + min(M_b, N(b,r))).

Here M_b is the original packing bound. In particular a sufficient
condition for subexponential work is N(b,r) = exp(o(n)) for some
b tending to infinity with b=o(n) and log(r+1)=o(b). The algorithm
does not need r as input. Computing N offline from a literal lap
is a measurement only. The theorem leaves its growth open.

## Proof

For the descending rule keep the [same two searches](rank-cover.md)
at a split. Choose the next prescribed cut, testing the next ordinary
sweep for an immediate contact. If it is free and the request has
not ended, the split finds that cut's first contact, possibly clipped
by the request's end. Increment the cut index in the prescribed list
only once, even when the last tick has other contacts. This is the
only change to the recursive algorithm. Each cut can still contribute
at most one split during a cover attempt. A full cover from a given
row is unique. The proof for cached powers, races and paths coded by
at most three child labels applies unchanged.

In every charged request distinguish the first r and final r+1
attempts to compute a cover, whether those attempts end up clipped
or completed. All other new covers have the following properties.

1. At least r complete covers precede them within this request.
2. Counting the current cover, at least r+1 complete covers start
   here or later and end strictly before the request's last tick.
   The last distinguished attempt allows for a clipped cover or an
   inexact final isolated tick.
3. There is no gap between the covers in these chains. Every cached
   replay, including a binary power, is itself a sequence of complete
   covers. The r immediately preceding and r+1 immediately following
   covers thus give the link chains in the definition, even when some
   came entirely from the cache.

Consequently their starts count toward N(b,r). For one fixed range
and code in the charged tree they are distinct. As in the original
proof these requests are time-disjoint and sequential. A previously
computed full cover would fit and be replayed. Their intervals also
give the original packing witnesses for M_b.

Charge the distinguished attempts separately. In a chain following
only such attempts after a start, each child width occurs at most
6(2r+1) ways per parent request. Indeed there are at most 2r+1
distinguished attempts, at most two cuts giving that width per
attempt, and at most three charged children per split. Widths drop
by at least b. There are thus at most

    (6(2r+1))^l binom(n,l)

choices at depth l <= n/b. Start these charges at the root and at
each already counted nondistinguished attempt. Summing and absorbing
the constant factors per ancestor, including the code multiplicity
and interleaving work, gives the stated bound. When 2b>n, no split
is possible and the original small-width count applies directly.

## A restriction on the isolated rows

For a fixed range split the normalized particle list y into
independently evolving blocks by starting at its first rank a and
taking the longest consecutive prefix with

    y_i - y_a <= i-a.

Restart this rule at the next rank. Each block gives a Catalan row
after translation. No block boundary can ever have a contact in the
isolated evolution. Indeed the first particle of a block is fixed
under its own evolution, while the last particle of the preceding
block stays at most its starting site plus its block size minus one.
The failed inequality leaves a gap at least two. The rank gate then
preserves the independent evolutions, including on the separating
cuts. As a result every row counted by N(b,r) has one Catalan block
containing all ranks b through w-b+1 in the range. There are fewer
than b other particles at either end.

## Measurements

The [implementation](rank_release_images.py) uses a reverse scan for
the link endpoints. In the descending case an entry for cut j reads
the previous value for j-1 before the latter is updated. This enforces
strict time order. Forward and backward scans of the resulting acyclic
graph give the longest incoming and outgoing chains. These literal
measurements charge the whole packed lap.

    from rank_release_images import Descending, Lap
    print(Descending(3).packed(40))
    print(Lap(40).maxima(3, (1, 2, 4, 8, 16, 32), descending=True))

With b=3 the entries below are N(b,r) over **all** eligible ranges.
The cache and sweep columns are separate cold runs of the counters
including speculative work. Changing the required order can reduce
row counts while increasing the number of trial sweeps.

| n | Rule | r=1 | r=2 | r=4 | r=8 | r=16 | r=32 | Cache rows | Sweeps |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 28 | Greedy | 151 | 132 | 132 | 132 | 132 | 132 | 645 | 1803 |
| 28 | Descending | 122 | 74 | 34 | 31 | 30 | 0 | 183 | 2130 |
| 34 | Greedy | 112 | 74 | 66 | 54 | 54 | 54 | 796 | 2360 |
| 34 | Descending | 44 | 32 | 25 | 23 | 22 | 10 | 245 | 3207 |
| 40 | Greedy | 920 | 615 | 500 | 373 | 184 | 117 | 4783 | 15805 |
| 40 | Descending | 221 | 96 | 61 | 46 | 32 | 16 | 736 | 20721 |

Run `python -m unittest test_rank_release_images`. Tests include all
four-tick words on three contact bits, clipped queries from all
Catalan rows through seven particles, and packed counts through
width 24.
