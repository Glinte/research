# A mass bound for consecutive large section heads

Use inverse time on a width-n Catalan cycle through the
[sixteen-zero section](rank-mask-head.md). At visits \(S_j\)
write \(H_j=x_0(S_j)=16+c_j\), using cyclic indices even for
blocks longer than a lap. Put \(B=451\).

**Window bound.** For every j and \(k\ge1\),
\[
 \begin{split}
 D_r&=B(2^r-1),\\
 W_j&=H_j+\sum_{r\ge1}(H_{j-r}-D_r-1)_+\ \le n,             \tag{1}\\
 \sum_{r=0}^{k-1} H_{j-r}
     &\le n+B(2^k-k-1)+k-1.                               \tag{2}
 \end{split}
\]
Only \(O(\log n)\) terms in (1) can be positive. Taking
\(k=\lfloor\log_2 n-\log_2\log_2 n\rfloor\) in (2) bounds the
mean head in **every** such window by
\((1+o(1))n/\log_2 n\). In particular this bounds the mean
time per visit, since it is the mean head plus \(B-1\).
The [single-visit examples](rank-mask-head-cycle.md) have
mean of order \(\sqrt n\).

**Counting on one packed lap.** For \(0\le d\le n\), the number
of visits with \(W_j\ge n-d\) is at most
\[
           2^{O(\log^2 n)}
               \binom{n+\lfloor d/m\rfloor}{\lfloor d/m\rfloor},
 \qquad
 m=\begin{cases}2& n\text{ even},\\1& n\text{ odd}.\end{cases}       \tag{3}
\]
Thus visits ending a block of the displayed logarithmic length
with head sum at least \(n-o(n)\) occur only \(\exp(o(n))\)
times. This also bounds the factor ratio contribution of any
tick factors meeting one of those blocks, even when reading the
full rows. If the mean head over a packed lap is asymptotic to
\(n/\log_2 n\) along a subsequence, its period is subexponential
there. There is no general period bound from this argument when
the mean is smaller.

## Other sections

The same results hold through each of the following sections.
Use visits with R zeros immediately after the head, allowing
more zeros. Require \(n>R\) and a cycle meeting that section.

| R | 1 | 2 | 3 | 4 | 8 | 16 |
|---:|---:|---:|---:|---:|---:|---:|
| B | 1 | 3 | 3 | 9 | 23 | 451 |

In all cases \(S_j-S_{j-1}=B+H_j-1\), by the
[unimodal kernel formula](unimodal-return-kernels.md#3-a-canonical-first-return-with-the-full-endpoint-and-clock)
read in reverse. For \(R=1\) these are all the peaks of the
[first gap walk](gap-walks.md#which-ordinary-phases-are-peaks).
Only the return duration and the empty first neighbor at visits
are used below.

## The occupied wedge

Set \(U_j=S_j-H_j+1=S_{j-1}+B\). For \(H=H_j\), the row at
\(U_j\) has head one and exactly H consecutive occupied sites
starting at zero. More precisely, for \(0\le s<H\) at tick
\(U_j+s\),
\[
 x_0=1+s,\qquad
 x_i=x_i(U_j)>0\quad(1\le i<H-s),\qquad x_{H-s}=0,           \tag{4}
\]
with a virtual exterior zero.

Indeed the head resets to one or gains one at each inverse
tick. Reading backwards from H forces this ramp since the
head stays positive. It requires site one positive until the
last tick, when site one is vacant. A positive site with
positive left neighbor remains positive exactly when its
right neighbor is occupied, and then its size stays fixed,
by the [inverse rule](local-history.md#1-enough-local-information).
Induction gives (4), including the vacancy on the moving edge.

Follow a [pile path](rank-mask-transport.md#following-a-pile)
from the head at any visit. A stay with right neighbor positive
never costs mass. A discharge sends the pile minus one to its
empty right neighbor. Continue with that transferred pile,
ending the path if the amount is zero. Count this terminal
attempt as a move for the following upper bounds. The path
therefore survives any interval with fewer moves than its
starting size. Different visits give different paths since the
head discharges at each visit and positive paths never merge.

A path at i on row \(U_j\) can make at most i moves through
row \(S_j\). For \(i\ge H-1\) the entire ramp takes at most i
steps. Otherwise its right neighbor stays positive for the first
\(H-1-i\) steps by (4), leaving only i. In either case the
position can at most double. Between \(S_j\) and \(U_{j+1}\)
there are just B further steps.

Consequently at \(U_j\) a path from \(S_{j-r}\) has made at
most \(D_r\) moves, using \(D_1=B\) and \(D_{r+1}=2D_r+B\).
If \(H_{j-r}>D_r\) its current pile has at least
\(H_{j-r}-D_r\) units. Reserve one unit in each of the first H
sites by (4). Each surviving path contributes at least its pile
minus one in addition, proving (1). Keeping ages below k and
adding back \(\sum_{1\le r<k}(D_r+1)\) gives (2).

The proof also localizes (2). At least
\[
       \sum_{r=0}^{k-1}H_{j-r}-B(2^k-k-1)-(k-1)
\]
units are in the first \(\max(H_j,D_{k-1}+1)\) sites at \(U_j\),
clipped at n. Apart from the occupied run's one unit per site,
only \(k-1\) sites are needed for this lower bound.

## A frequency estimate and the counting argument

On a cycle with J visits, summing (1) gives
\[
 \sum_j \Phi_B(H_j)\le nJ,\qquad
 \Phi_B(h)=h+\sum_{r\ge1}(h-D_r-1)_+
          =h\log_2 h+O_B(h).
\]
Thus at most \(nJ/\Phi_B(h)\) visits have head at least h.
This charges large heads even when widely separated.

For (3) record the row at \(U_j\). These rows are distinct on
one primitive packed lap, since every \(U_j\) is the same shift
of the preceding visit. Specify H and the positions and exact
sizes of the piles used for the positive summands of (1). This
costs \(O(\log^2 n)\) bits. Set aside these piles completely,
then remove one from every other site of the first H. The
remaining nonnegative entries have mass at most d, giving the
binomial count for \(m=1\).

At even packed width, \(H\) is even since it faces a vacancy.
At \(U_j\) the head is one, so the
[aligned pair rule](local-score-obstruction.md#1-a-cube-with-exactly-one-canonical-vertex)
holds. Set aside both members of every pair touched by a recorded
path and supply them exactly at the same asymptotic bit cost.
Each remaining pair in the occupied run has odd entries. Subtract
one from each and halve. Each remaining pair outside the run
is \((0,2b)\) or \((2a-1,2b+1)\) for \(a>0\). Record \((0,b)\)
or \((a,b)\) respectively. The resulting list has sum at most
\(\lfloor d/2\rfloor\), proving (3).

A flagged block of k visits covers at most \(k(n+B)\) ticks.
At most \(\ell+k(n+B)\) starts of length-\(\ell\) factors
meet that interval, giving the factor claim for logarithmic k.
For the mean claim, average the k-head sums over a lap. The
hypothesized mean gives average sum \(n-o(n)\), while (2)
bounds every sum by \(n+o(n)\). Therefore
\(\sum_j(n-W_j)=o(nJ)\). At least half the visits have deficit
at most twice its mean, and (3) makes \(J=\exp(o(n))\).
Multiplying by the maximum duration preserves that bound.

More quantitatively, suppose the mean head times \(\log_2 n/n\)
tends to \(\lambda\in[0,1]\) along widths of one parity. Then
the packed periods P there satisfy
\[
  \limsup\frac{\log_2 P}{n}
       \le (1+z)\log_2(1+z)-z\log_2 z,
               \qquad z=(1-\lambda)/m,
\]
with the continuous convention at zero. Indeed the mean deficit
is at most \((1-\lambda+o(1))n\). For any fixed \(0<\delta<\lambda\),
a positive fraction of visits have deficit at most
\((1-\lambda+\delta)n\). Use (3), take the binomial exponent
and send \(\delta\) to zero. At \(\lambda=0\) take \(d=n\)
directly.

The [tests](test_rank_mask_head_wedge.py) check all six margins,
the wedge, the tagged pile bounds, (1), (2) and the cyclic sum
on packed laps through width 30 and every Catalan cycle through
width nine where the given section occurs. A period-1830 closed
example tests two simultaneously contributing earlier heads for
the sixteen-zero section using a finite inverse cone.
