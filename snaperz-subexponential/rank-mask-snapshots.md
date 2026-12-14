# One-bit tests on clipped snapshots

Use the [sample times](rank-block-snapshots.md) on the
inverse packed lap, with the root at time zero. Extend them
periodically so \(d_j=t_{j+1}-t_j\) is always between
one and B. Use ordinary spatial intervals I and cyclic
factor score E on sample indices.

On each gap use the rows at \(t_j\) and \(1-t_{j+1}\).
These are the first ticks in increasing inverse time of
the ordinary and negated intervals of that gap. Put
\(s=\lceil\log_2(B+1)\rceil\). For a nonnegative integer a
write \(b_j(a)\) for the s-bit encoding of \(\min(a,d_j)\).
For every nonempty proper spatial interval I put
\[
  Z_I(j)=\left(b_j(d_j),\
    \bigoplus_{i\in I} b_j(x_i(t_j)),\
    \bigoplus_{i\in I} b_j(x_i(1-t_{j+1}))\right).             \tag{1}
\]
The two sums are bitwise XOR. Test separate binary words
\(r\cdot Z_I\) over the field of two elements. Each r stays
fixed throughout its word. Define
\[
                \nu=\mathbb E_{I,r}\log_2(2E(r\cdot Z_I))
\]
for uniform I and uniform \(r\in\mathbb F_2^{3s}\).
Alternatively for each I choose any \(Q_I\ge1\) bounding
the score on **more than three quarters** of its probes
and take \(\nu=\mathbb E_I\log_2(2Q_I)\).

**Theorem.** With either convention,
\[
                         B^2 s \nu=o(n)                       \tag{2}
\]
suffices for deterministic subexponential counting from n
alone. In particular with any fixed B it is enough to get
a sublinear mean log score of binary observations. The
condition allows all intervals of length below any fixed
sublinear cutoff to be omitted. It also works when B grows,
with \(O(B^3)\) probes available per interval. For the mean
test one can use only \(384s\) probes per interval by applying
the [short-list bound](rank-charge-star.md#exactly-which-lists-of-binary-probes-work)
in (3) below. The counter needs no scores or samples as input. Establishing
(2) on packed laps is open.

For example, one can take the sixteen-zero visits and split
gaps longer than 932 as in the
[ordinary mass test](rank-block-snapshots.md). The present
test works on clipped values and uses both time directions.
The ordinary test uses exact sums in just one direction.

## Enough information for one gap

On one inverse tick, equal piles after clipping at \(q\ge2\)
give equal updated piles after clipping at \(q-1\), provided
the three input sites agree after clipping. Indeed the
[inverse rule](local-history.md#1-enough-local-information)
tests only positivity, keeps or increases a pile, replaces
it by zero or one, or subtracts one from a neighboring
positive pile. This works also at the physical ends with
zero exterior piles.

Hence at an internal edge l, d consecutive mask bits
\(M_l=[x_{l-1}>0][x_l>0]\) are determined by the row at
their start clipped at d on \([l-d,l+d)\). Ignore sites
outside the row. Each step discards a site on either side
and lowers the clipping threshold by one. The final two
sites need only their supports. For \(d=d_j\) apply this
once starting at \(t_j\), once at \(1-t_{j+1}\). Reverse
the second output. We now have **both**
\[
                         M_l(t),\quad N_l(t)=M_l(-t)
             \qquad(t_j\le t<t_{j+1}).
\]
No pile amounts need to be propagated between samples.

For direct replay from the clipped row, the threshold d is
sharp for every \(d\ge2\). Set \(n=d+(d\bmod2)\) and take
the packed root for even d or its first inverse successor
for odd d. Thus the row is \((d,0^{d-1})\) or
\((1,d,0^{d-1})\). The moving pile advances right for
\(d-1\) ticks, losing one each time. Its immediate left
support starts at \(d\bmod2\) and flips on each advance,
since the vacated site retains a singleton exactly when
its left neighbor was empty. On the final tick of the gap
the last two sites are occupied. Starting with \(d-1\)
in place of d instead leaves the last site empty. This
example allows a decoder with extra information such as
the total mass to distinguish the inputs.

The [implementation](rank_mask_snapshots.py) works from
interval readings against a common reference. Its
[tests](test_rank_mask_snapshots.py) include both orientations,
gaps across the time seam and this example through d = 100.

## From interval projections to strips

Write \(L_{ia}=\log_2(2 E(Z_{[i,a)}))\) for distinct cuts,
sorting them first. The [binary observation bound](rank-charge-star.md#a-sharp-fraction-of-binary-linear-observations)
implies
\[
                    \mathbb E_{i<a} L_{ia}=O(s\nu),            \tag{3}
\]
where the full interval is excluded and both endpoints
0 and n may be used. The same bound in summed form holds
after deleting any set of intervals on both sides.

Fix a target site h and \(8(B+1)\le u\le n/32\).
Use two alternatives \((l,r)\) for \(l\le h<r\).
If \(h\ge6u\), choose the two l independently at uniform
offsets from h in
\([-5u,-4u)\) and \([-3u,-2u)\). Otherwise take the
constant left edge 0 in both alternatives. If \(n-h\ge6u\)
use \([2u,3u)\) and \([4u,5u)\) for the two r. Otherwise
use the constant right edge n. At least one side is
nonconstant and \(r-l\le12u\).

For each nonconstant boundary i in an alternative, take
the \(2B+1\) consecutive cuts \([i-B,i+B]\). Let U and
V be the cut sets of the first and second alternatives.
They are disjoint, each of size \(O(B)\). Choose a further
reference cut z uniformly in \([h+8u,h+9u)\) if \(h\le n/2\),
or in \([h-9u,h-8u)\) otherwise.

At any cut a, form an observation \(X_a\) consisting of
the gap field in (1) and the two XORs **between a and z**.
Then for \(i\in U,a\in V\) we have
\[
      \log_2(2E(X_i,X_a))=O(L_{ia}+L_{iz}+L_{az}).
\]
Indeed in the three measured words any two determine all
three by cancellation, and a first disagreement changes
at least two. Apply [first disagreements](rank-block-breaks.md#counting-first-disagreements)
as for [interval masses](rank-block-snapshots.md#two-alternatives-for-the-outside-lists).
Use the complete bipartite graph on U and V. Write
\[
                  T=\sum_{i\in U,a\in V}
                                (L_{ia}+L_{iz}+L_{az}).
\]
The [center bound](rank-charge-star.md) supplies a whole
alternative on k consecutive samples in at most \(k2^{O(T)}\)
ways. The alternative can depend on the start. Taking
differences by XOR at consecutive cuts gives the clipped
rows in the required boundary neighborhoods. The gaps
are included. These data give the masks in both directions
at l and r on all the corresponding ticks.

To count ordinary k-words of \((M_h,M_{h+1})\), start at the
preceding sample, with at most B choices of offset, and
use \(k+n+1\) samples. This supplies at least \(k+n+1\)
ticks. With one initial prefix mass at l, the
[emission rule and strip replay](rank-spread-edges.md#the-two-exterior-edges-of-a-strip)
give the left currents for k ticks, using \(M_l,N_l\)
starting at the desired tick. The strip row there and
\(M_r\) then give both target masks. Thus
\[
             E(M_h,M_{h+1})\le B(n+2)(n+1)
               \binom{n+12u}{12u}\,2^{O(T)}.                  \tag{4}
\]

All measured pairs involve independently chosen lists or
the independent reference cut. Each sorted pair has
probability at most \(2/u^2\) and length at least \(u-2B\ge u/2\).
Using (3) we can choose the cuts so that
\(T=O(B^2(n/u)^2s\nu)\). Taking
\(u=\lceil n(B^2s\nu/n)^{1/3}\rceil\), increased to twice
the cutoff for omitted short intervals if needed, gives a
subexponential bound on (4) under (2). Apply the
[two-edge algorithm](rank-local-pairs.md).
