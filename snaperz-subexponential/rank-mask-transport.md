# An exponential tail for pile lifetimes and mask decoding

Work in inverse ticks. Call a positive pile at site i a path of age zero.
At each tick the path stays if the pile immediately on its right is
positive. Otherwise it moves one site right if its size is at least two,
and dies if its size is one. A singleton left behind on a move or a death
starts a new path. Paths never merge. This is the transport in the
[support comparison](support-history.md#1-differences-move-along-nonmerging-characteristics).

**Theorem.** For a fixed starting site i and any \(T\ge1\), the number of
width-n Catalan rows from which a path at i survives T transitions is
at most
\[
                        C\alpha^n e^{-cT}.                       \tag{1}
\]
Use either all rows with \(\alpha=4\), or the [two even sectors](paired-layers.md)
with \(\alpha=\sqrt{27/4}\). Constants are absolute. On the infinite line
the probability is at most \(Ce^{-cT}\) for the corresponding critical
product law, and uniformly for a neighborhood of its parameter.
The result includes paths that pass through size one.

A second theorem below gives a stopping test **using only collision
masks**. Failure of that test also satisfies (1). Thus a short past
usually certifies the current local flux under these laws. We give
the explicit loss for transferring this statement to a packed lap.

## Following a pile

Let \(S_j=[x_j>0]\), \(P_j=\sum_{v<j}x_v\), \(e_j=P_j-j\), and
\(M_j=S_{j-1}S_j\). Sites start at zero. Missing supports vanish.
By [local conservation](local-history.md#1-enough-local-information),
\[
 F_{j+1}=x_j(1-S_{j+1})-S_j,\qquad P_{j+1}'=P_{j+1}-F_{j+1}.
\]
The end flux is zero since \(x_{n-1}\le1\). Along the path,
\(j+P_{j+1}\) increases by exactly one on every tick. On a stay the
flux is \(-1\), and on a move the old mass through j becomes the new
mass through \(j+1\). In particular no lifetime exceeds \(2n-2\).
If the path finishes at \(r=i+d\) after T ticks, then
\[
                     T=2d+e_{r+1}(T)-e_{i+1}(0).                \tag{2}
\]

Save the initial prefix strictly before i and the final suffix starting
at r. During the path, the prefix v strictly before the current pile
has only three possible updates, with I the inverse sweep **on the given
word length**.

* On a move, append a one and apply I.
* On a stay with empty or absent left neighbor, apply I. Call this a wait.
* On a stay with positive left neighbor, add one to the last cell of v
  and apply I. Call this an injection.

Indeed on a move the outgoing inverse gate leaves a one at the old site
before the gates to its left. On a stay the pile remains positive for
the incoming gate. An empty prefix may wait. Only an injection changes
the excess of the prefix, so the injection count is
\[
                        p=e_r(T)-e_i(0).
\]
The two saved pieces and this instruction record recover the entire
final row, hence also the initial row. In particular we need no list of
the successive sizes of the pile.

## A bounded window

First let \(n\le6T\). Write \(z=1/2,\ b=2\) in the ordinary case and
\(z=1/\sqrt3,\ b=3/2\) in the paired case. Then \(\alpha=b/z\).
Give a word of length K and mass m weight \(b^{-K}z^m\).
Ordinary cells are independent geometrics at this normalization.
For [aligned good pairs](mass-kernel-launch.md#the-paired-sectors),
the allowed words of length two are \((0,2d)\) or \((2a-1,2d+1)\)
with \(a>0,\ d\ge0\). Their series is \((1-z^2)^{-2}=b^2\).
Thus complete pairs are independent, with mean mass two.
A bounded number of incomplete pairs costs a bounded factor even if we
allow arbitrary end cells. All these variables have exponential tails.

Fix a small constant \(\eta>0\). Discard final rows with any
\(e_j(T)>\eta T\). By the exponential moment bound for centered sums
of at most \(6T\) cells or pairs, and a union bound, these cost at most
\(C_\eta\alpha^n e^{-c_\eta T}\). Here each row weighs \(\alpha^{-n}\)
and the sweep permutes the allowed rows. The remaining records have
\[
                  d\ge(1-\eta)T/2,\qquad p\le\eta T
\]
by (2) and the Catalan inequalities. For given i, d and p the two saved
pieces together have length \(n-d\) and mass \(n-d-p\). Their total
number is bounded by
\[
                Cb^{n-d}z^{-(n-d-p)}\le C\alpha^{n-d}.           \tag{3}
\]
The pieces may use different alignments.

For each fixed saved prefix the number of instruction records is at
most \(C\alpha^d e^{-cT}\). Here are details of the uniformity needed
in this estimate. Split at injections into \(p+1\) runs. Use ordinary
units or pairs of ticks, with \(\lambda=\alpha\) or \(\alpha^2\)
respectively. In the paired case use the [pairing of runs](rank-ordered-capacity.md#pairing-the-runs).
Read in the forward direction the moves undo pulls, the waits undo
waits and there are no pushes inside a run. The prefix excess is
constant. At rows where the alignment parity differs from that excess
modulo two the prefix mass is even. Between two such rows there are
either two pulls or two waits. Thus trimming at most one instruction
at either end gives identical bits in pairs. In either system allow an
initial string of waits in each run, even from the empty prefix.

Give each unit of time weight \(e^{-1/L}\), with L a large fixed
integer. Leave trims and injections unweighted. For s growths in a
record starting with growth the sum of weights divided by
\(\lambda^s\), uniformly in the initial word, is at most
\[
                     C L^2 e^{-c\log^2(s+1)}
\]
by summing [the renewal bound (4)](rank-release-renewal.md#the-cost-of-a-long-block)
over durations. For \(L\le s\le2L\) this is at most \(e^{-40}\).
For \(s\ge L\) partition the growths together with their following
waits into \(\lfloor s/L\rfloor\) blocks of such sizes in a fixed way.
Each block starts at a word known from its predecessors, so the
normalized bounds multiply.

There are at least \(d/2-(p+1)\ge T/5\) growth units after trimming
for small enough \(\eta\) and large T. Hence there are at least
\(T/(5L)-(p+1)\ge T/(8L)\) large blocks. Short runs, trim codes and
initial waits cost at most \((CL)^{C(p+1)}\) in normalized weight,
using a geometric sum for the waits. Lists of growth counts cost at
most \(\binom{T+p+1}{p+1}\). Choose \(\eta\) small after L so these
costs together are at most \(e^{T/L}\) for large T. Restoring time
weights costs at most \(e^{T/L}\), and restoring growth factors at
most \(\alpha^d\). The large blocks save at least \(e^{5T/L}\).
Combining with (3), summing over d and p and including the discarded
rows proves (1) when \(n\le6T\).

## Removing the width restriction

The inverse rule has radius one. Survival from i through T is decided
by the input on \([i-T,i+2T]\), clipped to real sites. Enlarge the
interval to complete aligned pairs at internal ends. Its length
\(K\le3T+3\) suffices also on the line. At a real end keep the original
end condition. We bound the sum of weights of these local words,
restricting at physical ends to words arising in the stated Catalan
family.

Except for weight \(C_\delta e^{-c_\delta T}\), the mass of **each**
prefix of the word differs from its length by at most \(\delta T\).
This follows from the same centered exponential moment bound. For
each remaining word make a Catalan input as follows.

* If the word starts at the true left end, preserve that end. Its
  prefixes already satisfy the Catalan inequalities.
* Otherwise prepend a pair \((1,2h-1)\) of even mass in
  \([\delta T+4,\delta T+6]\). This covers all prefix deficits and
  preserves the chosen alignment on the observed cells.
* Append zeros to bring length up to the new mass. In the paired case
  this mass is even. A real unpaired head is even and a real trailing
  first cell of an incomplete pair is zero, so the padded input is in
  an even sector.

The new cells lie outside the required interval, except possibly zeros
beyond a physical right end. Those zeros stay inert in the original
Catalan evolution. Therefore the path survives in the new input.
The construction is injective for fixed margins and K, since we know
where to read the old word. The new width N is at most
\(K+2\delta T+6\le6T\) for large T. Sum the bounded-window estimate
over N. Each original word weighs at most \(\alpha^{-K}z^{-\delta T}\).
The total weight of surviving words is therefore at most
\[
           C_\delta e^{-c_\delta T}
                + C T\alpha^{2\delta T+6}z^{-\delta T}e^{-cT}.
\]
Here c is fixed **before** choosing \(\delta\), so the bound is
exponentially small. Summing the freely allowed exterior weights and
multiplying by \(\alpha^n\) gives (1) at all widths.

On the line this weight bound is the claimed probability estimate.
Replace z in the normalized product law by q close to z, with cell
normalizer \((1-q)^{-1}\) or pair normalizer \((1-q^2)^{-2}\).
The second moment of the new density relative to the old one per
independent draw is finite and continuous at \(q=z\), where it is one.
Cauchy-Schwarz over at most \(3T+3\) draws preserves exponential decay
in a fixed neighborhood. No stationarity assumption on later rows
is needed for this change of law.

## Certifying a flux from the masks alone

Let \(a_j=(x_j-1)_+\). There is a deterministic procedure using masks
on ticks \(0,\ldots,T\) which either gives \(a_i(T)\) exactly or asks for
more history. For fixed i, the latter event satisfies (1) with adjusted
constants, also in the product versions. At \(T\ge2n+1\) every Catalan
row succeeds. In particular this recovers
\[
                        F_{i+1}=a_i(1-M_{i+1})-M_{i+1}.
\]
It does not require resolving invisible isolated singletons.

Use superscripts minus and plus for the preceding and following masks.
Consider the bit
\[
 W_j=M_j\lor M_{j+1}\lor M_{j+1}^-
       \lor \big(M_{j-1}^-(1-M_j^-)M_{j+1}^+\big).
\]
It satisfies
\[
                         [x_j\ge2]\le W_j\le S_j.                \tag{4}
\]
Indeed the first two bits force occupancy, and the third forces a
stay into this row. In the last term the left neighbor was positive
with a positive predecessor and an empty right neighbor, so has become
empty. Site j is occupied in the following row, which now requires
occupancy in this row.

Conversely, suppose j has size at least two with both neighbors empty.
Then \(M_{j+1}^+=1\) since the move leaves a singleton and sends at
least one right. This cannot occur at a physical last site. If j was
positive in the preceding row it must have stayed, giving the third
bit. If j was empty, the left pile sent mass into j and became empty.
That requires a positive predecessor, giving the fourth bit.

Now use [the excess update](rank-strip-entropy.md#recovering-pile-excesses)
backwards as an expression for the requested value. For each
\(t=T-1,\ldots,1\), writing the masks at t, replace \(a_j(t+1)\) by
\[
 \begin{cases}
  a_j(t)+1-M_j & M_{j+1}=1,\\
  0 & M_{j+1}=0,\ M_j=1,\\
  (a_{j-1}(t)-1)_+ & M_{j+1}=M_j=0.
 \end{cases}
\]
A constant, an absent predecessor, or a required variable with
\(W=0\) ends the search. In the last case substitute zero by (4).
Otherwise the remaining variable is at a genuinely occupied site.
There is just one variable and the accumulated expression always
has the form \(\max(f,a+u)\), starting with \(f=u=0\).

If the search is still unresolved, the sites used from times 1
through \(T-1\) follow a positive path. For a backward move left,
the earlier required site was positive with zero collision bit on
its right. Hence its right neighbor was empty. That neighbor became
positive on the next tick, so the move really took place. Stays are
forced by a collision. Thus a path survived \(T-2\) steps from one
of at most T possible sites. This proves the claimed finite bound.
For the probability estimate apply (1) at time 1 using the permutation
of rows, or use the product estimate for a path started at time zero
instead by shifting the observation window under the stationary
[product laws](mass-kernel-launch.md#the-paired-sectors). Equivalently
one can use the padded Catalan argument for this event with one extra
tick in its input interval and sum over the possible starting sites.
The factor T is absorbed into the exponential.

## What this gives on a packed lap

Let \(p_n\) be the packed period. On a uniformly sampled packed phase,
the probability that any site requests more history at any of h
consecutive query times is at most
\[
                     C n h\,\alpha^n e^{-cT}/p_n.               \tag{5}
\]
This follows by counting distinct rows and taking a union bound.
If \(p_n=\alpha^n e^{-o(n)}\) and \(h=e^{o(n)}\), a history length
\(o(n)\) therefore suffices simultaneously with probability tending
to one. For example take a sufficiently large constant times
\(1+\log(nh)+\log(\alpha^n/p_n)\), rounded up.

Small period relative to the sector size can make (5) vacuous.
The [local counter](rank-local-pairs.md) also needs control of
**distinct** long factors, including rare ones. This is a tail
estimate for the decoder, not a bound on that factor count.

[Implementation](rank_mask_transport.py) and [tests](test_rank_mask_transport.py)
check the path records in both systems, the two clocks, the age of
an error under zero initialization, and the stopping test on all
Catalan rows through width eight.
