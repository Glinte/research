# Four consecutive piles control the outgoing current

Let \(P_j(t)\) be the mass strictly before site j in a width-n
Catalan trajectory at inverse tick t. Take any cut \(4\le j\le n\).
On any time interval I of consecutive rows put
\[
     Z_j(I)=\sum_{t\in I}\sum_{a=j-4}^{j-1}(x_a(t)-B)_+ .
\]
This counts the units above a cap B at just four sites, with
repetition in time. Use one of the following parameter sets.

| Trajectory | B | Lag d | Slope c | Range h | Charge K |
|---|---:|---:|---:|---:|---:|
| Arbitrary | 2 | 6 | 1 | 2 | 69 |
| [Alternating native](support-alphabet.md#two-ticks-at-even-width) | 3 | 4 | 2 | 5 | 118 |

**Theorem.** Count positions t of I with \(t+d\in I\) and
\(P_j(t+d)\ne P_j(t)\). This count is at most
\[
                     d(h+cn)+K Z_j(I).                       \tag{1}
\]
On a whole cycle, including all wraparound comparisons, the
bound improves to **\(K Z_j(I)\)**. In particular four
sites permanently at or below B force period dividing d
at their outgoing cut. Large piles elsewhere are unrestricted.
The native result applies in particular to even packed laps.

For the stated d one cannot raise either cap by one. Ordinary
sweeps give the following exact witnesses, with sites starting
at zero.

| Initial row | Largest pile on cycle | Period | Cut failing the lag test |
|---|---:|---:|---:|
| 1210111 | 3 | 15 | 5 |
| 202110 (native) | 4 | 6 | 4 |

## Counting consequences

Suppose cuts 0 and n, together with a chosen set of cuts
\(4\le j<n\), have maximum spacing b. Take Z to be the
largest \(Z_j\) on the inverse packed lap over the chosen cuts,
or zero if none were chosen. Then the exact packed period,
midpoint bit and pulse count cost
\[
                 \operatorname{poly}\left(n,1+Z,\binom{n+b}b\right)
\]
bit work from n alone. The locations and Z are not inputs.
For example \(b=o(n)\) and \(\log(1+Z)=o(n)\) suffice.
Growth of these parameters is open.

Indeed in any strip between consecutive cuts the pair of
boundary mass words splits into at most \(1+2KZ\) pieces of
period d. Start a new piece at the later tick of any failed
comparison on either boundary. Inside each piece there are
at most d different factors of a given length. Additional
length-k factors cross a seam at one of at most \(k-1\)
offsets. Each joint mass factor and one initial list of
occupancies determine the corresponding strip history by
[inverse flux](local-history.md#1-enough-local-information).
There are at most \(\binom{n+b}b\) initial lists. This
bounds every site score as required by the
[history counter](local_history.py).

The same proof uses (1) on an individual interval, with the
additive \(O(n)\) included. For example if the maximum site
score on such an interval is exponential in n, then in some
linear stretch of consecutive cuts **each** four-site test
has exponential total excess there. To see this take
\(b=\lfloor\delta n\rfloor\) and keep all cuts with
\(Z_j(I)\le2^{\eta n}\). For small enough fixed positive
\(\eta,\delta\), spacing at most b contradicts the site
score. The inversion of the rows also allows intervals
supplied in ordinary time.

## Proof by a bounded potential

Write \(F(t)=P_j(t)-P_j(t+1)\), the signed flux to the
right. In terms of the last pile v of the four and the
support R of site j, with zero exterior,
\(F=v(1-R)-[v>0]\). Put
\[
            s(t)=\sum_{a=0}^{d-1}F(t+a)=P_j(t)-P_j(t+d).
\]
On a run of \(d+1\) cap-respecting rows the
[finite certificate](rank_native_drift.py) gives an integer
function D of the four piles and R, also using the parity
phase for native trajectories. It satisfies
\[
         0\le D\le h,\qquad
         [s(t)\ne0]+c\,s(t)\le D(t+d)-D(t).                  \tag{2}
\]
The term \(c\,s(t)\) is essential for the cancellation in
time. The graph permits nonzero current on paths much longer
than d.

### Checking (2)

Use vertices carrying four pile values between zero and B,
one support bit R, and the native parity q of the first
site plus inverse time if relevant. In that case enforce
the allowed pair forms \((0,\text{even})\) and
\((\text{odd},\text{odd})\) whenever the right member has
even site plus time. At the right boundary of the four
the pair with R only needs to admit such a completion.

Enumerate all possible left neighbors from 0 to \(B+1\),
checking the pairing there if required. Higher values do
not matter. A zero first pile would receive more than B
from such a neighbor. A positive first pile only uses
its presence, and a positive paired neighbor can be
represented by one. Update the four piles by the
[inverse rule](local-history.md#1-enough-local-information).
If v is zero the next R equals R. Otherwise if R is zero
it becomes \([v>1]\). Allow either successor bit in the
remaining case. Retain transitions ending at a vertex,
flipping q when present. This includes every genuine
cap-respecting path.

Enumerate triples \((u,w,s)\) of the start, end and sum
of fluxes on a walk of exactly d transitions. Start D at
zero and raise \(D(w)\) to at least \(D(u)+[s\ne0]+cs\)
for these triples, repeating up to the number of vertices.
The final checks cover all triples and all values of D.
The construction method for D plays no role in the bound.

| B | Vertices | Distinct triples | Maximum D |
|---|---:|---:|---:|
| 2 | 162 | 2,295 | 2 |
| 3 | 168 | 866 | 5 |

### Allowing arbitrary excursions

Set D to zero on exceptional rows. If any row from t to
\(t+d\) exceeds the cap on these sites, add to the right
of (2) the penalty
\[
       1+h+cd(B-1)+c\sum_{a=0}^{d-1}(x_{j-1}(t+a)-B)_+ .
\]
This suffices since \(F\le B-1+(v-B)_+\). Each exceptional
row can incur the fixed penalty at most \(d+1\) times,
and each excess unit in the last pile can incur c at
most d times. Thus the sum of penalties is at most
\[
            ((d+1)(1+h+cd(B-1))+cd)\,Z_j(I)=K Z_j(I).
\]
The remaining bound telescopes the differences of
\(D+cP_j\) in each of d residue classes. Their range is
at most \(h+cn\). Around the whole cycle they cancel
exactly by translation, even when d does not divide its
length. This proves (1).

## A stationary version

For a time-stationary infinite inverse law with integrable
piles and zero mean flux at the chosen cut, replace the
mass difference by the d-step flux sum. Take expectations
in (2) with the penalties, using a stationary phase when
needed. Then
\[
       \Pr(s(t)\ne0)\le K\sum_{a=j-4}^{j-1}
                           \mathbb E[(x_a-B)_+] .
\]
The [collision bit](rank-native-collision.md) at the cut
is \([F=-1]\). Since \(F(t+d)-F(t)=s(t+1)-s(t)\), its
entropy rate is at most
\[
       H_2\left(\min\left(\tfrac12,\,
                   2K\sum_{a=j-4}^{j-1}\mathbb E[(x_a-B)_+]\right)\right)
\]
where \(H_2\) is binary entropy in bits. Indeed the errors
in copying the bit from d ticks earlier and the first d
bits specify the word, and the single-error probability
is at most \(2\Pr(s(t)\ne0)\). This version assumes zero
mean current explicitly. Sampling short windows of a packed
lap need not preserve that mean.

## Reproduction

    python3 rank_native_drift.py
    python3 -m unittest test_rank_native_drift

The [checks](test_rank_native_drift.py) enumerate both
certificates and compare all local arcs and penalties
to direct packed sweeps through width 18, also verifying
the two higher-cap examples.
