# Bounded ordinary mask scores with exponentially complex reflected diagonals

The [reflected open strip](rank-mask-open.md) can have bounded
ordinary mask scores and exponential scores on **all** its
interior reflected diagonals. The change needed is in the choice
of the stream on that strip. This also separates the growth
conditions after [discarding the most common amount](rank-mask-lag-probes.md#discarding-the-most-common-amount-for-each-diagonal-shape).

Take \(r\ge16,\ n=40r,\ p=2^r,\ q=p+1,\ k=pq\). There is
a cyclic list of \(80k\) distinct native Catalan rows with
the following properties, using cyclic factor scores E.

* The inverse update holds at sites 4 through \(8r-1\).
  The prefix masses at cuts 4 through \(8r\) have their true
  currents, zero net current, fluctuations at most eight
  and packed rank reflection at every threshold.
* Every ordinary mask pair has bounded E. Even the entire
  ordinary mask vector has \(E=O(r)\), including every edge
  of the completed rows.
* At every cut \(2r\le j\le6r\),
  \[
       E(M_j(t),M_j(-t))\ge p/10,\qquad
       E(F_j)\ge p/10,\qquad R_b(j)\ge p/4\quad(0\le b\le r).
  \]
  Here \(R_b\) is the score of the
  [diagonal minimum with its reversal](rank-mask-diagonals.md),
  indexed to preserve the reflected transfer rule. Each
  diagonal minimum **alone** has bounded score.

Consequently even bounded ordinary pair scores and exact
reflection on a linear strip do not bound the missing diagonal
score on that strip. This is a barrier for the intermediate
estimate. The adjacent mask scores in this example are small,
and the exterior need not follow the inverse update. It leaves
open the implication from average ordinary pair scores to
adjacent scores on packed laps.

## Choice of stream

Use the construction and notation of
[two readings of one stream](rank-mask-open.md#two-readings-of-one-stream),
with an \(8k\)-periodic stream given on a period by
\[
  X_a=
  \begin{cases}
    [p\mid a] & k\le a<3k,\\
    [q\mid a] & 5k\le a<7k,\\
    0 & \text{otherwise}.
  \end{cases}
\]
The hole times are \(h_{2a}=10a+1,\ h_{2a+1}=10a+5+2X_a\).
Write \(g_u=h_{u+1}-h_u\) and \(\theta=2-8r\).
The inverse updates, mass bounds and reflection there hold
for arbitrary streams. Use the
[distinct exterior completion](rank-mask-open.md#optional-distinct-exterior-rows),
which has enough digits since \(80k<4^{2r+6}\).
No argument concerning the old choice of stream is used.

At cut j, if \(j+t=h_u+d,\ 0\le d<g_u\), then
\[
       M_j(t)=[d\ge2],\qquad
       F_j(t)=
       \begin{cases}
          g_{\theta+j-u-1}-2 & d=0,\\
          0                 & d=1,\\
         -1                 & d\ge2.
       \end{cases}                                             \tag{1}
\]
Indeed the two supports see precisely the hole and its
successor. At a fixed time residue in a ten-tick frame
\(t=10a+e\), the entire mask vector therefore depends only
on the stream interval \(X[a:a+2r+2]\), with the exterior
supports fixed by parity and location.

For a factor of length m in this vector we thus need at most
\(s=\lceil m/10\rceil+2r+3\) consecutive stream bits. If
\(m\ge r\), these have \(O(s)=O(m)\) possibilities. Crossing
one of the four piece boundaries costs at most \(4s\)
starts. Inside a piece there is at most one pulse per period, so
at most \(s+1\) different s-words. For \(m<r\) this estimate
alone would lose a factor r. In that range the entire stream
interval has at most one pulse. Its position or absence costs
\(O(r)\) choices. For **two** specified edges only \(O(m)\)
positions can matter, since each tested mask uses at most
one X bit per tick. The rest give the same reading as no pulse.
This proves both ordinary upper bounds.

## Identifying the zero clock

At cut j index the two zeros belonging to hole u by
\[
             Q=2u+d-z,\quad d=0,1,\qquad z=\theta+j .
\]
This choice of origin pairs Q with \(-Q\) exactly. Indeed
the reflected time \(P_j(t)-n-t\) is \(h_v-j\) for \(d=0\)
and \(h_{v-1}+1-j\) for \(d=1\), where \(v=z-u\), by the
[clock calculation](rank-mask-open.md#reflection-at-every-cut).
There is no requirement of a simultaneous packed root on
this open strip.

At \(d=0\) the preceding run of ones has length \(g_{u-1}-2\).
Every site on the descending diagonal has the same u and d.
At \(d=1\) all those run counts are zero. Hence for **every**
allowed radius
\[
      H_{j,b}(2u-z)=g_{u-1}-2,\qquad H_{j,b}(2u+1-z)=0 .
\]
Writing each X letter as four such entries gives two possible
blocks of constant length. The single-word score is bounded
by the stream factor count above. At every positive minimum
the diagonal shape is identically zero, and each pair of
successive gaps from a frame supplies one 2 and one 4.

## Recovering both pulse phases

Let \(a\) run over the k consecutive integers from \(k+8r\)
through \(2k+8r-1\). Over the next q frames all X queries
of the form \(X_{a+e}\) for \(0\le e<q\) are in the first
pulse piece. Queries \(X_{c-a-e}\) with \(|c|<8r\)
are in the second piece modulo \(8k\). Thus the two q-bit
lists recover \(a\bmod p\) and \(a\bmod q\), and hence
all k choices of a.

* For the diagonal pair sample at \(Q=4a+2-z\) and then
  every fourth entry. The ordinary value is \(2+2X_a\).
  The reversed value is \(2+2X_{c-a}\) or \(4-2X_{c-a}\)
  according to the parity of z, with \(c=\lfloor z/2\rfloor-1\).
  This yields k distinct factors of length \(4q\). It also
  works if the two positive amounts are encoded by distinct
  bits while one of those amounts is encoded like zero.
  The two pulses remain readable. Thus at least a
  fixed fraction of any admissible parity list in the
  [probe theorem](rank-mask-lag-probes.md) still gives this
  lower bound, even after the shape-dependent deletion.
* At \(t=10a+1-j\) the current in (1) is a function taking
  distinct values on the same reflected bit \(X_{c-a}\).
  The next positive current is four or six ticks later,
  specifying \(X_a\). Thus there are k distinct factors of
  length \(10q\).
* At \(t=10a+5-j\) the mask is \(X_a\).
  For \(e=2j\bmod 10\) the reflected mask at \(t+e\) is
  \(X_{c'-a}\) where \(c'=\lfloor j/5\rfloor-1\).
  Both bits fit in the ten ticks starting at t. This gives
  the same count for the reflected mask pair.

The [checker](rank-mask-lag-open.py) uses the smaller \(r=4\)
instance with the ordinary completion. At cuts 8, 16 and 24
it checks the zero-clock indexing and minimum on every tick
and counts all 272 different factors in each lower bound.
Run it with `python rank-mask-lag-open.py`.
