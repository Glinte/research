# Summing gains from gaps of different sizes

In [reverse erasure](rank-erasure-scales.md), let \(R_m(x,h)\)
count growth-first records from any word x with m growths and
duration exactly h. Take \(\lambda=4\) or \(27/4\) in ordinary
or paired units. Write
\[
 a=\frac1{4\log 2},\qquad
 B(u)=C\exp\!\left(\sqrt{\log(2+u)/a}\right)\log^C(2+u)
 \quad(u\ge1)
\]
with natural logarithms and a sufficiently large absolute C.

**Theorem.** For \(T\ge m\ge B(T/m)\),
\[
            \sum_{h\le T}R_m(x,h)
                 \le\lambda^m \exp(-m/B(T/m)).                 \tag{1}
\]
For fresh records from empty this holds up to an absolute
multiplier for all \(T\ge m\ge1\). This gives the leading
coefficient \(2\sqrt{\log 2}\) in the square root scale of the
[renewal bound](rank-release-renewal.md). It works uniformly
when the margin between the horizon and the
[pruning bound](rank-completion-pruning.md) shrinks.

A long gap permits rounding a cut time to a coarse grid.
Successive cuts can use **different** grids. The savings
then depend on the largest gap between cuts as well as the
gap at the next cut. We first show how to pick good cuts.

## A weighted subsequence

Take N weights \(w_i\in[W,A]\) with \(W>0\). Select increasing
indices at distance at least two from one another. Score a
nonempty selection by
\[
  -w_{\rm first}+\sum_{i,j}
      \left(2\min_{i\le r\le j}w_r-w_j\right),                 \tag{2}
\]
where i,j range over successive selections. The empty selection
scores zero. One can obtain a score \(S\ge0\) satisfying
\[
                 N\le24(A/W)^6(1+S/W).                        \tag{3}
\]

Greedily mark k indices with weight below \(3W/2\), skipping
neighbors of marked indices. Discard these neighbors. At most
\(2k\) indices are discarded. The remaining at most \(k+1\)
runs between and outside the marks have weights at least
\(3W/2\). Apply the procedure recursively with that lower
bound, stopping on empty runs. Combine their selections and
the marks in order, falling back to the empty selection if
the score is negative.

Each run already paid for its first selected weight and can
only gain on entering from outside it. Each mark contributes
at least \(W/2\), allowing a single loss of \(2W\) if the first
selection is a mark. Hence
\[
 S\ge kW/2-2W+\sum_{\rm runs} S_i.
\]
Writing \(s=S/W\), we have \(k\le2s+4\) and
\(\sum_i(1+S_i/(3W/2))\le2s+5\).
Induction bounds N by
\[
 3k+24(A/W)^6(2/3)^6(2s+5)\le24(A/W)^6(1+s),
\]
as claimed.

## Cost between two cuts

Take a sufficiently large integer b. Write \(v=\log b\),
\(N=\lceil v^{10}\rceil\), and set
\[
 H=\lfloor\exp(a v^2-Kv\log v)\rfloor .
\]
We show that uniformly in the initial word, for \(Nb\le m\le 2Nb\),
\[
               \sum_{h\le H} R_m(x,h)
                       \le\lambda^m\exp(-v^2).                \tag{4}
\]
Choose K below. A piece at a specified duration d with r
growths costs its record count divided by \(\lambda^r\).
By the [initial wait estimate](rank-erasure-scales.md#fixed-duration-including-initial-waits)
this cost is bounded by an absolute constant, also for zero
growths. For \(b\le r\le2Nb\) it is at most
\[
                    (d+1)e^{-A_0},\qquad
             A_0=a v^2-C_0 v\log v,
\]
with an absolute \(C_0\), by taking the horizon equal to d.

As in [the single grid argument](rank-erasure-scales.md#rounding-times-inside-gaps),
a gap consists of a growth and the waits following it.
Partition the first Nb gaps into N bundles of b. Let \(G_i\)
be the greatest power of two at most the largest gap of
bundle i. Put
\[
 z_i=\log G_i,\qquad A=A_0-Dv,\qquad w_i=A-z_i.
\]
Take D a sufficiently large fixed constant and \(K>C_0+2\).
Then \(v\log v\le w_i\le A\) for large b. By (3) we can
select a subsequence of score \(S>4v^2\), since a smaller
score would allow only \(O((v/\log v)^7)\) bundles.

In every selected bundle i cut at an **absolute** time
divisible by \(G_i\) inside a largest gap, just after its
growth or after one of its waits. For two successive chosen
bundles i,j put \(Z=\max_{i\le r\le j} z_r\). There is at
least one full intervening bundle. Thus the piece between
the cuts has at least b growths and duration at most
\(2Nb e^Z\). Given its start time, its duration has at most
\(1+2Nb e^{Z-z_j}\) choices by the grid at j. Combining with
the fixed-duration cost, its normalized log cost is at most
\[
  2Z-z_j-A_0+O(v)
     =-\left(2\min_{i\le r\le j} w_r-w_j\right)-Dv+O(v).
\]

## Combining the pieces

With l selected cuts, specify l and each piece's growth
count, the grid exponents at the cuts and the maximum grid
exponent on each intervening span. This costs \(O(lv)\)
bits since \(m\le2Nb\) and the exponents are \(O(v^2)\).
The two outside pieces together cost \(O((H+1)^2)\) after
normalization, including the choices of their durations.
Decode in order so the starting word and time are known for
every piece. The interior gains in parentheses sum to
\(S+w_{\rm first}\). In particular \(l\ge2\). Choosing D
large enough absorbs all \(O(lv)\) terms in \((l-1)Dv\).
The resulting normalized log cost is at most
\[
                         2\log(H+1)-S+O(1)<-v^2.
\]
All estimates count possible records, with no need for the
decoder to reconstruct the choice of cuts. This proves (4).

## Time per growth

For \(\mu=T/m\ge1\) set \(y=\sqrt{\log(2+\mu)/a}\). Choose
\[
 b=\left\lceil e^y(2+y)^F\right\rceil,\qquad q=Nb,
\]
with F a sufficiently large absolute constant. Then b exceeds
the threshold in (4), \(q\le B(\mu)\), and \(H\ge \mu q^2\).
Indeed \(v=y+F\log(2+y)+o(1)\) as y tends to infinity,
so \(av^2-Kv\log v-ay^2=(2aF-K+o(1))y\log y\).
This dominates \(2\log q=O(y)\) for large y. Increasing F
also handles bounded y since \(av^2-Kv\log v-2\log q\)
eventually increases with v up to rounding of N, or one
can use \(q\le2v^{10}e^v\) throughout.

For \(q\le r\le2q\), weight a record of duration h by
\(e^{-h/(q\mu)}\). Its total normalized weight over all
records with r growths is at most
\[
        e^{-v^2}+O\left(q\mu\, e^{-H/(q\mu)}\right)\le e^{-4}.
\]
The first term uses (4), the second uses the absolute bound
per specified duration. Here \(H/(q\mu)\ge q\) and
\(\log(q\mu)=O(v^2)\). Split the m growths into
\(\lfloor m/q\rfloor\) pieces of sizes q through \(2q\),
attaching waits to their growths. Multiplying the bounds and
removing the weight costs at most
\(\exp(-4\lfloor m/q\rfloor+m/q)\le e^{-m/q}\) when \(m\ge q\).
This proves (1). From empty, the containing Catalan or staggered
class has size at most \(\lambda^m\) and covers the smaller
values of m up to a constant multiplier.

The [finite checks](test_rank_erasure_weights.py) exercise
the weighted selection and the grid bounds. The
[fixed-duration checks](test_rank_erasure_scales.py) cover
the record decomposition used for the pieces.
