# How many histories can be seen outside a hidden interval?

Fix \(0<\delta<1\). Hide any one interval of at least \(\delta n\)
sites. Count the distinct movies of the **entire remaining row**
at times \(0,\ldots,T\), pooling all Catalan starts of width n.
Allow either direction of time. Use \(\alpha=4\) for the full
class or \(\alpha=\sqrt{27/4}\) for the
[two even sectors](paired-layers.md).

**Theorem.** Write \(\mu=1+T/n\) and
\(B_s=\exp(C\sqrt{\log(s+2)})\). The number of movies is at most
\[
             C_\delta\alpha^n
               \exp\left(-\frac{c_\delta n}{\mu B_\mu}\right).    \tag{1}
\]
Constants in B can increase between estimates. In particular every
fixed linear time allowance yields a **strictly smaller exponential
base**. This applies to occupancy histories on any fixed number
of sites on a packed lap, even with arbitrary separations. It also
applies to collision words on a fixed number of edges. Choose a long
gap in the observed sites. One may include cyclic windows and pool
the site choices at polynomial cost.

The issue with using the [finite cover bound](rank-gap-capacity.md)
once at time T is its loss \(B_T\), which grows with n even when
\(T=n\). We apply it at a time scale depending only on \(\mu\)
and \(\delta\). Large active components are rare at that scale.
On the remaining rows two cheap current histories suffice to
omit a linear number of sites from the description.

## The mass in large components

Use q inverse updates, including both endpoint rows. Take the
maximal intervals of sites occupied at least once, with a
permanently empty site separating consecutive intervals. Equivalently
these are the rank components joined across every cut with a contact
in the window. Indeed an always free cut has fixed right head and
leaves the preceding site empty, and particles cannot cross an
always empty site. Each component of mass w occupies an interval
of length \(s\le w\). It evolves in isolation, has constant mass
and becomes Catalan when translated and padded with zeros to w.
This is the [maximum argument](mass-kernel-rank.md#two-simultaneous-maxima).
In the paired case it stays in the two sectors by the
[free exterior argument](rank-gap-capacity.md#summing-the-recursion).

Let L be the total mass in components of mass at least r. For
\(D>0\), the number of initial rows with \(L\ge D\) is at most
\[
 C\alpha^n\exp\left(-cD/B_q+C n B_q^2 e^{-c r/B_q}\right).       \tag{2}
\]
We give the weight calculation since one can lose the saving by
counting unused sites as if they were unused particles.

Use a pile weight \(z^a\) at occupancy a, with z and per-site
normalization b given by
\[
 (z,b)=(1/2,2)\quad\text{or}\quad (1/\sqrt3,3/2),
 \qquad b/z=\alpha .
\]
An unrestricted interval of s sites has weight at most \(Cb^s\).
For a fixed pairing, a whole pair has series
\((1-z^2)^{-2}\), and up to two partial pairs cost a constant.
We may fix the ambient pairing once and sum both choices at the end.

For a prescribed component with span s and mass w, its initial
words have total weight divided by \(b^s\) at most
\[
             C b^{w-s}\exp(-c w/B_q)
\]
by [finite cover capacity](rank-gap-capacity.md). This suffices
when \(w-s\le c_0 w/B_q\) for sufficiently small \(c_0\).
Otherwise change the pile weight on that interval to \(ze^u\),
with \(u=c_1/B_q\) small. The logarithm of the per-site series
at this weight is \(\log b+u+O(u^2)\), since both series have
mean one per site. The same normalized weight is at most
\[
             C\exp(-u(w-s)+O(su^2)).
\]
Choose \(c_1\) small relative to \(c_0\). Enlarging C in B now
gives \(C\exp(-cw/B_q)\) in both cases.

Mark all components of mass at least r. For each disjoint placement
bound the intervening intervals freely. Their constant factors cost
at most a constant per mark and one overall. Weight each mark
additionally by \(\exp(cw/(2B_q))\). Summing w and the at most w
choices of s now costs at most \(C B_q^2 e^{-c' r/B_q}\) per
possible starting site. After this bound we may drop disjointness
and take the product over n sites, with an unmarked option of
weight one. Every original row had normalized weight
\(z^n/b^n=\alpha^{-n}\) and the marked rows of interest gained
at least \(\exp(cD/(2B_q))\). This proves (2).

## Encoding two currents

Assume \(1\le\mu\le n\), since for larger \(\mu\) the saving
in (1) is bounded. We can increase T to at least one.
Use \(m=\lceil T/q\rceil\) consecutive chunks of q updates,
extending the last chunk if needed. Let \(L_j\) be L on chunk j.
The same bound (2) holds for the event
\[
                        \frac1m\sum_j L_j\ge D.                 \tag{3}
\]
Indeed the proof bounded the sum of an exponential weight on L.
Convexity bounds the corresponding weight of the average by the
average of these weights. Each chunk starts at a permutation
of the original rows. This avoids paying for the choice of a
chunk, even over long movies.

On a row outside (3), describe the inverse currents at every
cut separately. For the cut after site i its current is
\(f_i=x_i[x_{i+1}=0]-[x_i>0]\), with zero exterior currents.
A cut between components or next to a permanently empty site
has zero current throughout. For an internal cut of a component
of mass below r, give its initial padded row and the relative
cut position. This takes \(O(r)\) bits, for example in unary
for each occupancy with an end marker. Replay the isolated
trajectory for q ticks. Otherwise give the q currents explicitly
in signed unary. Use fixed tags to distinguish the cases.

On all cuts inside a large component of mass w the last code
costs \(O(qw)\) in total. Indeed there are at most w cuts and
\(|f_i|\le x_i\) at each tick. Thus the sum of all individual
code lengths over cuts and chunks is at most
\[
                         C m(nr+qD).                           \tag{4}
\]
The codes are self-delimiting given q and m.

Choose a cut in the first quarter of the hidden interval and
another in the last quarter. For sufficiently large n there are
at least \(\delta n/8\) choices in each quarter. By averaging
we can give the two indices and their histories using at most
\[
             O(\log n)+ C_\delta m(r+qD/n)                    \tag{5}
\]
bits. The omitted middle has length at least \(\delta n/3\).
For each pair of cuts the two outside pieces of the initial
row have at most
\[
             C z^{-n} b^{n-\delta n/3}
                = C\alpha^n b^{-\delta n/3}
\]
possibilities, by the pile series and total mass at most n.
Together with the two current histories they determine the
outside pieces at all subsequent times by
[local conservation](local-history.md#1-enough-local-information),
including every observed site. Time reversal gives the same
bound in ordinary time.

## Choosing the scale

Take
\[
          q=\lceil K\mu^2\rceil,\qquad
          r=\lceil q^{1/4}\rceil,\qquad
          D=\eta n/(K\mu)
\]
for a small \(\eta>0\) and a large K depending on \(\delta\).
Since \(m\le1+n/(K\mu)\) and \(\mu\le n\),
\[
 mr=O(K^{1/4}\sqrt n+K^{-3/4}n),\qquad
 mqD/n=O(\eta n).
\]
Choose \(\eta\) small and K large enough that for all large n
(5) costs at most \((\delta n/6)\log_2 b\). This gives a saving
exponential in n outside (3). For (3), increasing K if necessary,
\(C n B_q^2 e^{-c r/B_q}\le cD/(2B_q)\) uniformly since
\(B_q=q^{o(1)}\). Finally \(B_q\le C_K B_\mu\) with an enlarged
constant in the exponent. This proves (1).

The [history counter](local-history.md) needs control of the
largest factor count **divided by its length**, over all lengths.
Equation (1) leaves an exponential bound even for linear lengths
and its saving weakens with the time allowance. The growth needed
for subexponential counting remains open.

## Checks

The [encoder and decoder](rank_trace_capacity.py) use a zero
tag, a padded component row or signed unary currents. The
[tests](test_rank_trace_capacity.py) check all Catalan starts
through width nine at three chunk sizes for component isolation,
full coverage, sector inheritance, current reconstruction and
the aggregate length bound. They replay exterior movies through
width eight, including truncated final chunks and hidden intervals
touching either end.

    python3 -m unittest test_rank_trace_capacity
