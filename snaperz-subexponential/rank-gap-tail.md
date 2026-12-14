# Large endpoint counts require every small isolated phase

Use \(\alpha=4\) for ordinary Catalan rows and
\(\alpha=\sqrt{27/4}\) for the [two even sectors](paired-layers.md).
At even packed widths use the latter throughout.
For each n fix
\[
                        H=\lfloor\exp(c_0\log^2 n)\rfloor
\]
with a sufficiently small absolute \(c_0>0\).

**Theorem.** Apart from \(C\alpha^n\exp(-c n^{1/4})\) distinct
normalized [merge endpoints](rank-merge.md), all endpoints at
widths up to n have the following property. Pool over every
trajectory in the chosen class. For **every** witness,

* the rank range has width \(w\ge n-O(n^{1/4})\) and its duration
  exceeds \(H+1\) outputs,
* in **every** window of \(H+1\) consecutive outputs of the witness,
  cut its rank range at gaps staying free throughout that window,
* within **each** interval of \(\lceil n^{3/4}\rceil\) ranks,
  the resulting isolated components include **every connected
  periodic Catalan row of width at most \(c_1\log n\)** in the
  chosen class, for an absolute \(c_1>0\). The prescribed row
  occurs at the first output of the window, after translating
  the first particle to zero.

Here connected means that every cut meets somewhere on the
isolated cycle. Every phase of every such cycle is required.
The whole component follows the stated phase for the duration
of the window. Several consecutive components and their extra
spacings may also be prescribed, subject to the budget below.

In particular, one omitted phase of this size in **each**
candidate witness would give the stronger stretched exponential
saving on J. The omitted phase, rank interval and window can
depend on the witness. We do not know such an omission for the
packed trajectory. The theorem isolates a requirement for
saturating the [existing bound](mass-kernel-rank.md#a-uniform-upper-bound-for-first-cover-endpoints).
It leaves the unconditional global exponent open.

## A probability law on one component

Fix a horizon h, with outputs \(0,\ldots,h\). For any row y
of r particles whose cuts all meet during these outputs let
\(D(y)\) be the number of trailing sites never occupied, among
the r sites of its Catalan representation. Put
\[
      b=2\ \text{in ordinary units},\qquad
      b=3/2\ \text{in the paired class},\qquad
      \pi_h(y)=\alpha^{-r} b^{D(y)} .
\]
This is a probability law. In ordinary units it is the
[law of the first free cut](mass-kernel-launch.md#a-critical-block-from-successive-launches).
In the paired class each of the two starting alignments has
total mass \(1/2\). Indeed in the
[paired stopping words](mass-kernel-launch.md#the-paired-sectors)
the empty single zero has probability \(2/3\), and each positive
word has probability \((2/3)\pi_h(y)\) in its indicated alignment.
Those words use inverse time. Switching to forward time by
taking the other endpoint of the window preserves D and changes
the alignment by the fixed parity of h.

By [finite capacity](rank-gap-capacity.md), in both cases
\[
 \Pr_{\pi_h}(|y|\ge r)\le C\exp(-c r/B_h),\qquad
 B_h=\exp(C\sqrt{\log(h+2)}).                                 \tag{1}
\]
Here and below the absolute C in \(B_h\) may increase. To see
the weighted estimate directly at width r, split at
\(D=\epsilon r/B_h\). Below the split use the unweighted
capacity bound and absorb \(b^D\) with small \(\epsilon\).
Above it use the stopping-word representation. In ordinary
units a positive stopping word of \(r+1-D\) sites has mass r
and probability \(\pi_h(y)/2\). Its sites are sampled from
independent geometric variables of mean one. In paired units
the mass through that many sites is the doubled sum of
independent geometric letters of mean \(1/2\), with the
probability above. Either case costs at most
\(C\exp(-c r/B_h^2)\) since that mass must already fit in
the first \(\lfloor r+1-\epsilon r/B_h\rfloor\) sites. This
uses the quadratic centered log moment bound near zero. Summing
over widths and enlarging C in \(B_h\) gives (1), using the
trivial probability bound one below \(O(B_h^2\log(2+B_h))\).
Conditioning on either paired alignment costs at most two.

## Exact weight for an ordered list

Take a Catalan row of width w in the chosen class and split at
the cuts staying free throughout the h sweeps. Each resulting
component is autonomous, connected in these outputs, and Catalan
after translation by its initial site. In the paired case
the free exteriors cut off even masses and translation preserves
the sector condition as in the
[endpoint argument](rank-gap-capacity.md#summing-the-recursion).

Write \(y_i,r_i,D_i,q_i\) for the normalized initial row, width,
missed sites and first site of each component in order, from
i equal to 1 through l. Then \(q_1=0\) and
\[
       q_{i+1}=q_i+r_i+1-D_i+x_i,\qquad x_i\ge0.
\]
Indeed \(q_i+r_i-1-D_i\) is the highest position reached by
the last particle of component i, and the next head remains
at least two sites farther right. The final slack is
\[
       d=w-1-(q_l+r_l-1-D_l)
         =\sum_i D_i-\sum_{i<l}(1+x_i)\ge0.                   \tag{2}
\]

Consider the following infinite list model. Draw \(y_1\) from
\(\pi_h\). After each \(y_i\) draw a fresh spacing x with law
\[
             \Pr(x=j)=(b-1)b^{-1-j},\qquad j\ge0 .
\]
In ordinary units draw \(y_{i+1}\) independently from
\(\pi_h\). In the paired case use \(\pi_h\) conditioned on
the alignment at \(q_{i+1}\) specified by the initial alignment
and the spacing rule. In a finite row this is mandatory since
the pairs continue across all the gaps.

The probability of the indicated first l components and their
\(l-1\) intervening spacings is exactly
\[
        \prod_{i=1}^l\pi_h(y_i)\prod_{i<l} b^{-1-x_i}
             =\alpha^{-w} b^d.                              \tag{3}
\]
In the paired case the conditioning factor two cancels
\(b-1=1/2\). Different rows of width w have disjoint events in
this model since the list recovers the row and its lengths sum
to w. Therefore any bad list event of probability p permits
at most \(p\alpha^w\) such rows. This works even if the
infinite list itself need not satisfy the Catalan inequalities.

## Simultaneous estimates on the witness

Write \(G=n^{1/4}\). With the same exceptional count as in the
theorem, the following estimates hold simultaneously on every
window of \(h+1\) outputs of every witness, for \(0\le h\le H\).

1. For any k consecutive components the sum of widths is at most
   \(C B_h(k+G)\). More precisely, subtract from each width its
   conditional expectation given the preceding components and
   the spacing that fixes its alignment. The absolute value of
   any consecutive k-term sum after subtraction is at most
   \(C B_h(\sqrt{kG}+G)\).
2. The k largest components together have at most
   \(C B_h(G+k\log(e n/k))\) particles.

Indeed (1) gives a bounded conditional exponential moment at
\(c/B_h\) at every draw. For the centered variable the conditional
log moment generating function is at most \(C s^2 B_h^2\)
for \(|s|\le c/(2B_h)\) by Taylor expansion and the same tail.
Iterate and optimize s through this interval, using either
sign, for the first estimate. For the second, multiply the
uncentered moment bound at \(c/B_h\) on any prescribed k draws
and take a union bound over at most \((e n/k)^k\) subsets of
the first n draws. Both failure probabilities are at most
\(C\exp(-cG)\) including choices of k and starting index.

To apply (3), take the normalized row at the **start** of
the bad window. There is no charge for the window's time
in the witness. Give just one internal cut whose first contact
ends the witness. From this row evolve the isolated system to
the first contact at that cut, including the supplied output,
to recover the endpoint. Thus the same failure estimate costs
only a polynomial factor in n times \(H+1\) for all widths,
cuts and horizons. This is absorbed by reducing c.
Widths below \(n-G\) already have the required saving by
the Catalan or sector estimate. Finally choose \(c_0\) small
enough that \(B_H\le n^{1/8}\) for large n. A witness of
length at most \(H+1\) would consist of a single connected
component over its whole interval, which violates estimate 1
at the remaining widths.

One immediate consequence is that traversing any \(n^\delta\)
ranks by a connected contact union takes
\(\exp(\Omega_\delta(\log^2 n))\) ticks for fixed \(\delta>1/4\)
inside these witnesses. The same holds for a single particle
moving that many sites. Indeed its component on the interval
is Catalan at every output with fixed first position.
Replacing G by \(n^\epsilon\) throughout permits any fixed
\(0<\epsilon<\delta\), with a corresponding exceptional count.

## Required short patterns

Every interval of \(\lceil n^{3/4}\rceil\) ranks contains
at least \(\lfloor n^{1/2}\rfloor\) consecutive whole components
at horizon H. Otherwise estimate 1, applied also to the at most
two partial components, gives only \(O(n^{5/8})\) ranks.

Prescribe a nonempty list of connected rows and spacings as
in (3), of cost
\[
                         s=\sum_i r_i+\sum_{i<l}(1+x_i)
                                  \le c_1\log n .
\]
Require compatibility with the relative paired alignments if
appropriate. Each row has cycle length at most \(4^{r_i}\)
and therefore meets every required cut by H. In the list model,
after any observed component the conditional probability of
starting this pattern at the next component is at least
\(c\exp(-C s)\). Indeed the first alignment in paired units is
obtained with probability at least \(2/5\) by the next spacing
parity. The remaining factors follow from (3) and \(D_i\ge0\).
For this estimate (3) is used in product form with no condition
on the final slack.

Choose \(c_1\) so this lower bound is at least \(n^{-1/8}\)
for large n. Test disjoint groups of l components, exposing
the spacing before each group only as the test begins. Skip
the first component of the run if needed. The probability of
missing the pattern in \(\lfloor n^{1/2}\rfloor\) draws is at
most
\[
                       \exp(-c n^{3/8}/\log n).
\]
There are only \(\exp(O(s))\) possible patterns since each
width-r row costs \(O(r)\) bits and all sizes and spacings
can be written in unary. Take the union over patterns and
starting indices and use the same endpoint replay. This
proves the theorem.

The [component code](rank_gap_tail.py) computes (2) and (3).
The [tests](rank_gap_tail_tests.py) check every Catalan start
through width nine at four horizons and every replay location
of every packed witness through width fourteen.

    python3 -m unittest rank_gap_tail_tests rank_gap_capacity_tests
