# How long a large family of first covers must take

Use natural logs. Write \(a=1/(4\log 2)\), and let
\(\alpha=4\) for ordinary rows or \(\alpha=\sqrt{27/4}\)
for the two even sectors. For \(h\ge0\) put
\[
  B_h=C\exp\!\left(\sqrt{\log(3+h)/a}\right)\log^C(3+h)
\]
with a sufficiently large absolute C. Constants C can
increase between formulas.

**Finite coverage.** The number of normalized Catalan rows
of width n with every rank cut in contact at some time among
\(0,\ldots,h\) is at most
\[
                          C\alpha^n e^{-n/B_h}.                \tag{1}
\]
Either direction of time works. This also bounds the number
of distinct normalized [first cover endpoints](rank-merge.md)
on **all widths up to n together** with at least one witness
of at most \(h+1\) outputs. Witnesses may come from different
orbits and larger ambient widths in the chosen class.

**Packed lap.** Let p be the packed period. Take the smaller
base for even n. For every integer \(h\ge0\),
\[
            J(n)\le C\alpha^n e^{-n/B_h}
                          +\frac{n(n-1)p}{h+1}.               \tag{2}
\]
In particular suppose along some sequence of widths
\[
           J(n)\ge\alpha^n \exp(-a\log^2 n-O(\log n\log\log n)).
                                                                    \tag{3}
\]
Then along that sequence

* \(p\ge\alpha^n\exp(-O(\log n\log\log n))\),
* except for a vanishing fraction of these endpoints,
  **every** witnessing duration d satisfies
  \[
                 \log d=a\log^2 n+O(\log n\log\log n).         \tag{4}
  \]

Thus approaching the [pruning upper bound](rank-cover-pruning.md)
would require both a nearly full sector on this scale and a
narrow range of log durations. The duration statement holds
even for the pooled count in place of J in (3). There is no
assumption that (3) is attained.

## Using the new growth estimate

Repeat the [finite capacity induction](rank-gap-capacity.md)
with h fixed throughout. Denote the time scale of the
[weighted erasure estimate](rank-erasure-weights.md) by
\(B_*=B(h+1)\), before enlarging the power of the logarithm.
Take
\[
 L=\lceil K B_*\log(h+3)\rceil,\quad
 Q=K'(h+1)(L+2),\quad \rho=\eta/L.
\]
At a [long crossing](rank-gap-capacity.md#long-crossing)
of length \(k\ge L-2\), the reversed record has \(k-1\)
growths or \((k-2)/2\) paired growths after omitting the forced
move. Write m for this number. If \(m>h\) the crossing is
impossible. Otherwise \(m\ge B_*\ge B(h/m)\) for sufficiently
large K. The record starts with growth on a given prefix.
Hence its count over **all durations together** is at most
\[
               \lambda^m e^{-m/B_*}\le
                    \alpha^k e^{-c k/B_*},
\]
using \(\lambda=\alpha\) or \(\alpha^2\), respectively.
A paired duration is at most h even when h counts physical
ticks.

For clarity, let \(F_{s,d}\) count final rows of width s
with coverage and deficit d, the number of trailing sites
never occupied. The three terms for the induction
\(F_{s,d}\le\alpha^s e^{-\rho s}Q^d\), apart from the common
factor \(1/(1-1/Q)\), are bounded by
\[
 e^\eta(2/3),\quad
 C(h+1)(L+2)e^{2\eta}\sum_{r\ge1}(C/Q)^r,\quad
 C(h+1)\sum_{k\ge L-2} e^{-ck/B_*+\rho k}.
\]
The first two use the unchanged short balanced and level
drop removals. Choose \(\eta\) small, then K large since
\(\log B_*=O(\log(h+3))\), then \(K'\) large. Their sum
including the common factor is below one. For
\(d\le\rho s/(2\log Q)\) sum the induction bound. For larger
d the [support estimate](rank-gap-capacity.md#summing-the-recursion)
alone costs at most \(C\alpha^s e^{-c d}\) per d.
This gives (1) since
\(L\log Q=O(B_*\log^2(h+3))\).

Reversibility gives the same count for initial and final
rows. A short endpoint has coverage on its isolated inverse
orbit, extending to h if necessary. Its normalized row is
Catalan and the [sector projection](rank-gap-capacity.md#summing-the-recursion)
preserves the union of the two even sectors when applicable.
Sum the geometric bound over s through n, taking \(B_h\)
large enough that \(\alpha e^{-1/B_h}\) stays above one.

## Charging long witnesses

An endpoint with a witness of more than \(h+1\) outputs
has a cut whose first contact is on the last output.
At that cut at least \(h+1\) immediately preceding outputs
are free. On the packed lap those free stretches are disjoint
for different closing times at a fixed cut. At a closing
time the possible ranges for this cut are nested. Indeed
they are the components containing the cut after joining
all contacts since the chosen start, so an earlier start
only enlarges them. At most n possible ranges suffice.
This gives (2).

For the pooled count one instead has at most
\[
                         C n\alpha^n/(h+1)                     \tag{5}
\]
endpoints with **any** such long witness. Fix a width w and
the last cut relative to the range. On the isolated orbit,
charge the endpoint the \(h+1\) preceding normalized rows.
These are in the same ambient class. Each row recovers the
endpoint by advancing to the next contact at the specified
cut. No row repeats within the charge either, since a
repeat would keep the cut free forever. Thus each width and
cut costs at most \(C\alpha^w/(h+1)\). Sum over both.

There is a useful exact accounting at each width. Take **all**
isolated orbits in the class. Let \(S_w\) count rows on which
all cuts eventually meet, the [stopped basin](mass-kernel-launch.md).
For each possible endpoint y write \(l_y,r_y\) for the shortest
and longest witness durations in outputs. Then
\[
        \sum_y (r_y-l_y+1)=S_w,\qquad
        \sum_y (r_y-1)\le(w-1)S_w.                           \tag{5a}
\]
Indeed, extending a witness backwards preserves coverage, and
once the outputs strictly before y cover all cuts the witness
can never again be first. Thus all intermediate durations occur.
Each duration fixes a unique starting output by reversibility,
and each starting output with eventual coverage has one first
endpoint. This proves the identity. For the inequality use the
longest witness at each y and charge all its earlier outputs as
above. These outputs all lie on orbits with eventual coverage.
On the packed lap the same argument with nested ranges gives
\(\sum_y(r_y-1)\le n(n-1)p\) for the longest **packed** witnesses,
pooling all widths. These bounds pay for all durations at once.

## Locating the window

Write \(v=\log n\) and set
\(h_\pm=\lfloor\exp(a v^2\pm K v\log v)\rfloor\).
For large enough fixed K,
\[
                 n/B_{h_-}\ge v^3
\]
since the square root in \(\log B_{h_-}\) is
\(v-(K/(2a)+o(1))\log v\) and the other terms are \(O(\log v)\).
Hence (1) at \(h_-\) is negligible compared with (3).
Choose K also large enough that (5) at \(h_+\) is negligible.
This proves (4). In (2) at \(h_-\) the second term must
then supply at least half the lower bound (3), giving the
claim on p.

More generally if \(J(n)\ge\alpha^n e^{-(a+o(1))v^2}\),
then \(p\ge\alpha^n e^{-o(v^2)}\) and all but a vanishing
fraction of endpoints have \(\log d=(a+o(1))v^2\) for every
witness. Use the same lower cutoff and take the upper
cutoff with any fixed coefficient larger than a.

## Cost relative to a packed lap

Let
\[
 R=\frac{n}{1+\log(\alpha^n/p)+\log^2 n},\qquad
 u=\log(3+R).
\]
The bit cost of the [merge counter](rank-merge.md) is at most
\[
           \operatorname{poly}(n)\,p\,
                    \exp(-a u^2+O(u\log u)).                   \tag{6}
\]
The algorithm does not have to know p to achieve this.
For R large take \(h=\lfloor\exp(a u^2-Ku\log u)\rfloor\)
with fixed K large enough that \(B_h\le R/2\), as above.
The first term in (2) is then \(O(p e^{-2\log^2 n})\),
and the second gives (6). The additive one in the cost
per distinct endpoint is absorbed since for large R we have
\(p\ge\alpha^n e^{-n/R}\). Bounded R uses the packed
charging argument directly, counting also single-output
witnesses with at most \(n^2\) ranges per tick.

For instance if \(p\ge\alpha^n e^{-n^\delta}\) for fixed
\(0<\delta<1\), this gives a running time at most
\[
         p\exp\big(-a(1-\delta)^2\log^2 n
                          +O(\log n\log\log n)\big).
\]
For \(0<c<a\), taking \(h=\lfloor e^{c\log^2 n}\rfloor\)
in (1) gives at most
\(\alpha^n\exp(-n^{1-\sqrt{c/a}-o(1)})\) short endpoints.
None of these bounds forces subexponential work when the
period has exponential growth.

The [duration checks](test_rank_cover_window.py) enumerate the
isolated starts through width nine and verify (5a), including
the sector and disjointness conditions. They test the nested
range charge on packed laps through width 18.
