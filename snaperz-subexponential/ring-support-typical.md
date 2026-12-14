# Logarithmic support horizons for random rows

Observe the support masks (the positive sites) at times
\(0,1,\ldots\) under inverse sweeps. Let \(L\) be the number of
consecutive masks needed to identify the initial row. For either
of these laws, \(L=\Theta(\log N)\) with probability at least
\(1-N^{-b}\) for any fixed \(b>0\), for all large \(N\).

* A uniform Catalan row of width \(N\) under ordinary inverse sweeps.
  At even width one may instead sample uniformly in either
  [paired sector](paired-layers.md).
* A uniform labelled ring of width \(N\) and mass \(M\), with
  \(M/N\) in a fixed compact subinterval of
  \((0,(5+\sqrt{57})/4)\). The upper bound even identifies the row
  among rings of **all masses**.

The constants may depend on \(b\) and the subinterval. This is
a distributional counterpart of the [worst-case mask counts](ring-support.md).
The argument does not give the same distribution on the packed lap
or compute its period.

On the whole line with independent geometric occupancies
\(\Pr(X_i=j)=(1-q)q^j\), \(0<q<1\), one can almost surely recover
every occupancy from a finite window of future support masks.
The required time and spatial radius at a fixed site have exponential
tails for mean \(\rho=q/(1-q)<(5+\sqrt{57})/4\). At **every**
finite mean the tails are \(O(t^{-\log q/\log(1-q)})\).

## Reading one pile

Mark a positive pile, of current height \(H\). On each inverse tick
observe \(B\), the positivity of its right neighbor. When \(B=1\)
stay and gain one if the left neighbor is empty. When \(B=0\)
advance one site right and lose one unit. Stop on reaching height
zero. These are the [inverse mark rules](giant-activation.md#1-recurrence-and-silent-schedules).
With \(A\) the positivity of the left neighbor,

\[
        \Delta H=(2-A)B-1 .
\]

Both observations are available from the current mask. The next mask
reveals death by a zero at the destination. On death the original
height is the negative sum of the increments. Thus death by tick
\(t\) reads the height from \(t+1\) masks and radius at most \(t+1\).
For a Catalan input adjoin the [extra zero](ring-support.md), which
remains empty. Reading all marks takes \(O(Nt)\) elementary updates.

### A fresh geometric tail

Give the initial mark any fixed left environment and height, with a
fresh independent geometric tail strictly to its right. Through its
lifetime it sees successive independent Bernoulli(\(q\)) choices
of \(B\). More precisely the unobserved right tail stays fresh
conditional on the history so far. The left environment up to the
mark is obtained from its old value and the observed bit.

Indeed, on a move the old zero is inert during its right gate.
The remaining tail undergoes the ordinary closed inverse rule.
On a stay apply that rule to the entire tail conditioned on a
positive head, then subtract one at the head. A closed inverse
sweep preserves geometric product by its mass-preserving gates.
It preserves positivity of the head in both directions. The
conditioned positive head minus one is fresh geometric, independent
of the rest. The argument on the half-line follows by truncation,
since a fixed output prefix uses at most one extra input.

For example, start with a pile larger than \(k\), followed by
\(k-1\) fresh sites and a zero target. The probability that the
target stays empty through time \(t\) is at most
\(\Pr(\mathrm{Bin}(t,1-q)<k)/(1-q)\). Before conditioning on the
zero, the mark makes independent advance trials up to its \(k\)-th
advance, when it must still be alive. Another pile might reach the
target earlier. Conditioning costs at most the indicated factor,
and any further tail is immaterial to first activation.

## A negative drift from three left neighbors

Write \(l,k,j\) for the heights immediately to the left of the mark,
nearest first. Classify them at the input of each tick. The two
right columns give possible next classes when the mark survives.
Use the same class at the new location on a death tick.

| Class | Test | Move | Stay |
|---|---|---|---|
| Z | \(l=0,\ k\le1\) | P | Z,U,V |
| U | \(l=0,\ k=2,\ j=0\) | B | B |
| V | \(l=0,\ k\ge2\), excluding U | B | P,R |
| B | \(l=1,\ k>0\) | Z | B |
| P | \(l=1,\ k=0\) | U,V | R |
| R | \(l\ge2\) | V | R |

For example, after a move the nearest height is \([l=0]\).
The next is \(l+[k=0]\) for positive \(l\), otherwise
\((k-1)_+\). In class R equality of the second height to two
requires \(l=2,k>0\), which makes the third height positive.
For a stay the old left neighbor has the same update as the
second height above. Applying the same inverse rule one place
farther gives the table.

Set \(d=\rho^2+7\rho+4\) and
\[
 g=\frac{2\rho^2-5\rho-4}{d},\quad
 f_U=0,\quad f_V=-\rho^3/d,\quad f_B=(g+1-\rho)/(1+\rho),
\]
\[
 f_Z=f_B+g+1,\qquad
 f_P=f_Z+g+1-\rho,\qquad f_R=f_V-g-1 .
\]

For each class \(i\) with sets of successors \(m_i,s_i\) the table
gives

\[
 -1+\rho[l=0]+\max_{a\in m_i} f_a+
       \rho\max_{a\in s_i} f_a-(1+\rho)f_i=g.
\]

Indeed \(f_Z=\rho^2(2\rho+1)/((1+\rho)d)\ge0=f_U\ge f_V\)
and \(f_P-f_R=-f_V/(1+\rho)\ge0\), so direct substitution suffices.
Thus \(H+f_i\) has conditional drift at most \(g/(1+\rho)\),
strictly negative in the stated range.

For clarity, bounded increments and negative drift give constants
\(\theta,c>0\) with conditional mean of
\(\exp(\theta\Delta(H+f))\) at most \(e^{-c}\) at every live tick,
by Taylor expansion at zero. Dropping dead terms and iterating gives
survival through \(t\) at most
\(C e^{\theta H_0-ct}\). Take \(\theta<-\log q\) and average
over the geometric initial height. All constants are uniform on the
indicated compact subintervals.

## Transfer to finite rows

On a ring the calculation through \(t\) from a marked position
\(i\) uses only initial sites in \([i-t,i+2t]\), by the unit
speed of the mark and radius one of the rule. For \(3t<N\)
one can use the whole-line bound on independent geometric inputs.
Conditioning on total mass \(M\) with mean \(\rho=M/N\) gives the
uniform shell. The conditioning probability is
\(\binom{N+M-1}{M}q^M(1-q)^N=\Theta(N^{-1/2})\)
by Stirling's formula.

For Catalan rows condition independent mean-one inputs on the
Catalan event of probability \(\Theta(N^{-3/2})\). Index from
zero. A mark starting at \(i\) can make at most \(N-1-i\)
moves while surviving, and at most that many stays. Each stay
removes one unit from its strict right suffix, while a move leaves
that mass unchanged. The suffix initially has at most \(N-1-i\)
units by the Catalan bound. Thus survival through \(4t\)
requires \(i+2t<N\). The first \(t\) ticks use only the independent
inputs before conditioning and a closed left boundary, implemented
by padding with zeros. The drift estimate allowed any left side.

In either case take \(t\) a sufficiently large multiple of
\(\log N\), union bound over the marks, and pay for conditioning.
Conversely, with the same probability guarantee two initial piles
have height at least \(2+\lfloor c_0\log N\rfloor\) for small
enough \(c_0>0\), by the binomial tail before conditioning.
Move one unit from the later pile to the earlier one. This keeps
the Catalan inequalities when relevant and preserves total mass.
Both differences follow their marks as long as all masks agree,
and neither smaller pile can die in the first
\(\lfloor c_0\log N\rfloor\) ticks. Induction therefore gives
identical masks through those ticks. This proves both orders.

There is an unconditional tradeoff for **any** Catalan orbit,
including the packed one. Before conditioning, each Catalan input
has weight \(4^{-N}\). Thus the number of phases of a period-\(p\)
lap requiring more than \(4t+1\) masks is at most
\(C N4^N e^{-ct}\). Summing the minimum of one and this bound
divided by \(p\) gives

\[
       \text{mean of } L \ \le\
       O\big(\log(N+1)+\log(\mathrm{Catalan}_N/p)\big).
\]

In particular a sequence of orbits of size \(4^N\exp(-o(N))\)
would have sublinear average mask horizon. The masks themselves
may still be expensive to construct.

## The even packed sectors

For an orbit in the paired sectors, including every even packed lap,
the preceding mean bound improves to

\[
 O\big(\log(N+1)+\log((27/4)^{N/2}/p)\big).
\]

Use the [paired product law](mass-kernel-launch.md#the-paired-sectors).
Draw independent geometric letters of parameter \(1/3\), decoding
each pair \(c,d\) to \((0,2d)\) when \(c=0\) and to
\((2c-1,2d+1)\) otherwise. The staggered alignment has a virtual
zero before the first letter. Each sector row has weight
\((2/3)^N 3^{-N/2}\) in its own alignment.
Each sector at \(N=2m\) has \(\binom{3m}{m}/(2m+1)\) states,
so conditioning again costs \(O(N^{3/2})\).

Sample a live mark whenever it is in the **second** position of
a pair. At these decisions the unexposed compressed letters to
its right are fresh. A mark starting in a positive first position
must stay once and is then in the second position. From a decision
there are two possibilities.

* With probability \(2/3\) the next letter \(e\) is zero.
  The mark moves and the shifted alignment again puts it second.
* With probability \(1/3\) the next letter is positive.
  The mark stays twice, since after the first stay it is in a
  positive first position.

For freshness, the shifted pair on the old \(d,e\) sites is
the [compressed permutation](mass-kernel-launch.md#stationarity)
of \(d,e\) given \(c\). Each such permutation preserves the
product law, and the shifted pairs farther right are fresh
conditional on every old letter through \(e\). This last claim
follows by exposing pairs from left to right, applying the
permutation given the entire old prefix before each pair.
On a move the mark lands at \(e\), so this suffices. On a
positive test the new compressed pair is \((d+1,e-1)\).
The second letter is fresh when only the positive test has been
revealed. Hence the forced stay from that positive first position
leaves a fresh right tail by the same permutation argument.
This also handles the initial forced stay.

At a decision write \(A\) for the left positivity. A move flips it,
since the old marked site keeps \(1-A\). In the two-stay case
the total gain is at most \(2(1-A)\), as a positive left neighbor
remains positive for the second input. Therefore \(H-A/3\) has
conditional drift at most \(-2/9\) if \(A=0\) and at most
\(-2/3+1/3\) otherwise. The same exponential estimate applies,
with at most two ticks per decision and one initial stay.

The Catalan right-suffix bound used above still applies. Thus the
number of sector rows surviving the \(4t\)-tick test is at most
\(C N (27/4)^{N/2} e^{-ct}\), proving the improved mean bound
and the logarithmic upper bound under sampling. For the lower
bound move **two** units from a later tall pile to an earlier one.
Both remain positive, their parities are preserved, and two such
initial piles of logarithmic height exist with the required
probability by the independent compressed letters.

## Every finite geometric mean

Return to the stationary whole line. Let \(p_t\) be the probability
that a mark from site zero is alive at time \(t\), zero contribution
if there was no initial pile. At any time the probability that
this mark is alive with height above \(h\) is at most \(q^h\).
Indeed sum over destinations, translate each destination to the
origin and use that distinct surviving marks never coincide.
Occupancy at the origin still has the geometric law by
[stationarity](bulk-stationary-law.md).

In the next \(t\) ticks after time \(t\), test at each live time
immediately following a stay and having height at most \(h\).
Each test succeeds with conditional probability \((1-q)^h\)
by requiring \(h\) consecutive moves, which kill the mark.
No new test starts before a failed test has its first stay.
Restrict starts to the first half of the interval, taking
\(h\le t/2\). On survival to \(2t\), except for probability
\(O(e^{-c t})\), there have been at least \(qt/8\) stays in this
half by the fresh-tail law (extend the bits after death if needed).
The probability of \(qt/16\) or more high positions in the
interval is \(O(q^h)\) by the expectation bound. Thus for large \(t\),

\[
 p_{2t}\le O(q^h)+O(e^{-c t})
          +p_t \exp(-c' t(1-q)^h).
\]

Here the last term bounds survival with at least \(qt/32\)
tests, allowing for rounding and the last tick of the half.
Put \(\beta=\log q/\log(1-q)\) and take
\(h=\lfloor\log(t/K)/\log(1/(1-q))\rfloor\) with \(K\)
a large fixed constant. The first term is \(O(t^{-\beta})\)
and the multiplier on \(p_t\) is below \(2^{-\beta-1}\).
Induction on powers of two and monotonicity prove the tail bound.
Intersecting the probability-one conclusions over sites proves
the claimed recovery on the whole line.

The [tests](test_ring_support_typical.py) check the transition
table and drift, the two finite tail bijections, the mark decoder
on rings and Catalan rows, and the two-pile ambiguity.
