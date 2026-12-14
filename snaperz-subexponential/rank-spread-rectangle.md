# Every crossing pair must change its displacement

The [simultaneous test](rank-spread-simultaneous.md) supplies
many disjoint edge pairs with changing offsets. We can require
**all pairs across two sets** in the case involving distinct
edges. The key is to pass the coordinate decoded by one offset
comparison to the next comparison.

## Statement

Use the assumptions and notation of the
[simultaneous theorem](rank-spread-simultaneous.md#statement).
In particular the adjacent collision ratio D is at least
\(2^{\epsilon n}\) and all but fewer than \(\delta n\) individual
edge ratios are bounded by \(B=2^{o(n)}\), for sufficiently
small fixed \(\delta>0\). Put
\[
        w=\min\left(\sqrt n,\frac{n}{\log_2(2nB)}\right).
\]
There are exponentially many disjoint equal-length intervals
and one of the following families of pairs of words.

* \(M_l,N_l\) for each l in a set L of size \(\Omega(w)\).
  Here \(N_l\) is the reflection of \(M_l\) fixing the root.
* \(A_l,M_r\) for **every** \(l\in L,\ r\in R\), where both
  sets have size \(\Omega(w)\), all of L lies strictly to the
  left of R, and either every \(A_l=M_l\) or every \(A_l=N_l\).

For each pair choose two fixed patterns with margins as in the
[offset test](rank-offsets.md#requiring-agreement-around-the-patterns).
The patterns may depend on the pair. Every interval contains
copies of the two patterns for every pair. In **each** pair,
all chosen displacements are distinct across the list. We can
keep the same tree, residue and local row requirements as in
the simultaneous theorem. No independence of the various
displacements is claimed. They could all change together.

Both alternatives require growing sets of edges. For example,
if one bounds the individual and self-reflected offset ratios
subexponentially outside \(o(n)\) exceptional edges, only the
second alternative needs to be excluded. These hypotheses and
the exclusion are open on packed laps.

## Composing the offset comparisons

Use the [ordered templates](rank-spread-simultaneous.md#an-ordering-of-periodic-templates)
at a sample time t and dyadic k. Each template has a coordinate
\(u\in[0,k)\) at t. Order by increasing least period on
\([-16k,16k)\), with a fixed tie order. Given inner period p,
use the canonical coordinate
\[
                            u^*=u\bmod p .
\]
It determines the target of length \(2k\) from t. It equals
u for \(p\ge k\).

For an earlier template U and a later V, one offset label
determines \(u^*\) **given only** \(v^*\). As before a label
consists of one of at most 16 bins and a displacement between
the corresponding fixed patterns within \([t-128k,t+128k)\).

Indeed if the inner period of V exceeds k, we know v itself.
The ordered-template proof gives u or its residue modulo the
inner period of U, as required. Otherwise both inner periods
are at most k. Apply the periodic case of that proof with
\(r=8k\), using \(u^*,v^*\) in place of \(u,v\). To see why
these are genuine occurrences, let p be the period of U, and
take the smallest dyadic \(m\ge2p\), so \(m\le2k\). Choose the
middle m-word in V starting at a inside \([-8k,8k)\) with least
period greater than \(m/8\), as in that proof. Use the actual
start \(t+a-v^*\) for this middle word. In V it has coordinate
\(a+(v-v^*)\), shifted by a multiple of its period.

Partition the residues of \(a+u^*-v^*\) modulo p into bins
of size \(\lfloor m/32\rfloor+1\), shortening the last one.
Let i count from zero within the bin. Take the other middle
word i ticks earlier. In U it has coordinate
\[
                  (a+u^*-v^*-i)+(u-u^*).
\]
The last summand is a multiple of p, and the residue of the
parenthesis is fixed by the bin. All these words with their
two half-length margins fit in the inner intervals, since the
coordinate changes are less than \(3k\) and \(m/2\le k\).
The bin and i recover \(u^*\) from \(v^*\). This proves the
claim for every ordered pair with the **same coordinate**
used in every comparison involving a given template.

For each l take the later of \(M_l,N_l\) in the ordering as
\(A_l\). One label \(J_l\) determines the other left coordinate
given that of \(A_l\). Take another label \(K_{lr}\) comparing
\(A_l\) and \(M_r\). Always record displacements in the displayed
order, negating as necessary. Given **one** coordinate, that of
the later of \(A_l,M_r\), these two labels determine all three
targets. In particular \(J_l\) is independent of r. This also
gives the bound
\[
 g(M_l,N_l,M_r)=O\!\left(E_l^2 E_r\,
     H(M_l,N_l)\max\{H(M_l,M_r),H(N_l,M_r)\}\right)
\]
by [counting template groups](rank-spread-simultaneous.md#a-bound-for-arbitrarily-many-joint-readings).

More generally, for s equal-length words with individual
ratios \(E_i\) and pair offset counts \(H_{ij}\), one gets
\[
  g(W_1,\ldots,W_s)\le C^s\left(\prod_i E_i\right)
     \max_{\pi}\prod_{a=1}^{s-1}\min_{b>a}H_{\pi(a),\pi(b)}
\]
for an absolute C. Indeed in each template group take its
period ordering \(\pi\). For each earlier field choose the
cheapest comparison to any later one. Start from the final
coordinate and decode in descending order. Each comparison
costs at most \(16H_{\pi(a),\pi(b)}\) choices. The ordering is
known from the templates, so taking the maximum over orderings
introduces no factorial loss.

## Selecting a rectangle

Use the [sample selection](rank-spread-simultaneous.md#fixing-the-templates-and-the-local-state)
with \(\alpha=\epsilon/100\). Reduce the number s of left and
right edges there to
\[
             h=\min(s,\lfloor\sqrt{\alpha n/32}\rfloor).
\]
This is \(\Omega(w)\). Retain **all** crossing triples, using
the same constant right edge n near the terminal end. This
uses the original streams and the original union of strips.
After fixing templates and the local state we still have a
family F of at least \(2^{80\alpha n}k\) samples with distinct
central k-words. For every triple, the coordinate and the two
labels above are jointly injective on F by the strip decoder.

Call a value of a label frequent if it occurs on more than
\(|F|2^{-20\alpha n}\) samples. For any one triple at most
\(k2^{40\alpha n}\) samples have both labels frequent. Remove
them for all triples, losing \(o(|F|)\) in total. Fix which of
the h self labels have frequent values and fix all bin choices,
at cost
\[
                   2^h16^{h+h^2}\le 2^{\alpha n/2}
\]
for large n. This last cost is the reason for the square root
in w.

If at least half the self labels are nonfrequent use them.
Otherwise keep the left edges with frequent self labels. Every
cross label from them must have a nonfrequent value. At least
half those left edges have the same choice of reflection for
\(A_l\). Keep that half and all the right edges. In the case
of a constant right edge only the first outcome can survive,
since a pattern in a constant word requires \(m<8\) and has
only displacement zero. A fixed bin of nonfrequent values
with just that displacement could not contain the retained
family.

After also fixing the sample residue as in the simultaneous
proof we have \(N\ge |F|2^{-2\alpha n}\) samples. For every
selected pair each displacement occurs on at most
\(N2^{-18\alpha n}\) of them because its bin is fixed. Apply
the [tree selection](rank-spread-simultaneous.md#selection-throughout-the-tree)
unchanged. A chosen sample now excludes at most
\[
                     512k+(h+h^2)N2^{-18\alpha n}
\]
others by overlap or a repeated displacement. The polynomial
factor still leaves room for the same exponential number of
choices in every terminal part. This proves the statement.
