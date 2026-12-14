# Predicting isolated sources with one clock for the whole row

In the [site transfer](rank-factor-transfer.md), one can add
the phase \(t\bmod q\) to **every** prediction key at a factor q
in the head and isolated-source costs. There is no \(q^n\) cost.
At width 69, radius 4096, \(q=4\) removes all 10,505 short errors
and all four long exemptions, without selecting any smaller cycles.

Two extensions cost little. Each key can see the full prefix back
to the most recent spatial site which is empty for a surrounding
time interval. It can also use finite-state clocks driven by
head events, including counts modulo q of earlier visits to
a sufficiently tall head.

## The augmented keys

Use the [cycle families](rank-transfer-descent.md#setup) and
the corresponding R, head ratio A, occupancy letters
\(W_i=(x_i,s_{i+1})\) and transmitted tuples \(M_i\), including
the rule clearing \(M_i\) on deep zeros. A **deep zero** at
site z and time t means
\[
             s_z[t-R,t+R+1)=0^{2R+1}.
\]
Put \(H_i=\sum_{a=0}^i x_a\) and \(H_{-1}=0\). At each tick let
z be the last deep zero among sites \(0,\ldots,i\), taking
\(z=-1\) if there is none. For the clock \(C(t)\) below use
the augmented letter
\[
 V_i=\big(W_i,M_i,H_i,H_z,\pi_{H_z}C(t),
                         (W_a,M_a)_{z<a\le i}\big).
\]
In particular a key can read the entire row to the left when
there is no deep zero in that prefix.

A clock has at most Q states, with projections \(\pi_b\) for
\(0\le b\le n\). It scans \(W_0\) in inverse time, so that
\(C(t+1)\) is determined by \(C(t), W_0(t)\). Require

* \(\pi_0\) is the identity, and \(\pi_b\) determines \(\pi_c\)
  for \(b\le c\).
* Whenever \(x_0(t)\le b\), the next projected state
  \(\pi_b C(t+1)\) is determined by \(\pi_b C(t)\) alone,
  by a common rule for that b.

Assign clock states cyclically on each orbit. Allow arbitrary
restarts on at most B transitions in total across all the cycles
at each fixed width. The two update rules can fail there.
The rules and projections are shared at fixed width.

For example, advance modulo q independently of the input, using
identity projections. On the packed lap with \(C(t)=t\bmod q\)
there is at most one restart at the root, even if q does not
divide the period. Multiple cycles can instead use distinct
periods up to q by recording the period as part of the state,
with \(O(q^2)\) states in total and no restarts if the periods
divide the respective lap lengths.

For an input-dependent example count ticks with \(x_0\ge r\)
modulo q. Retain the counter when \(b<r\) and drop it for
\(b\ge r\). Indeed in the first case a head of size at most b
leaves this count unchanged. Several clocks can run together,
charging the product of their state counts. Components can also
run in reverse time, with both update rules applied to the
transition from \(C(t+1)\) to \(C(t)\) using \(W_0(t)\).
A factor then needs the initial states of forward components
and final states of backward components.

For a finite source \([a,c)\) at site i use the following
windows of \(V_{i-1}\).

* For a short source read \([a-R,c+R)\) and its length. If the
  source is not covered by incoming tuples this must determine
  its profile \(1-s_{i+1}\).
* For a long source use \([a-R,a+R+1)\) at entry and
  \([c-R-1,c+R)\) at exit. Keep the
  [endpoint predictions](rank-transfer-descent.md#predictions-and-heads)
  of the selected row at that end or its absence. In the
  absence case predict the profile from that end with agreement
  through the shorter length.

Permit E exceptional sources pooled per width and site, as in
the original descent. All or any of the extra information may be
ignored. For the simple phase example it suffices to add
\(a\bmod q\) to the old entry key and \((c-1)\bmod q\) to
the old exit key, using both for short sources.

**Bound.** Computing the packed period, midpoint bit and pulse
count from n alone takes deterministic bit work
\[
                    \operatorname{poly}(n,R,A,Q,1+B+E).
\]
The clocks, selected rows and prediction tables are only used
in the analysis. There is no established subexponential growth
bound on the resulting parameters.

## Why the clock cost is paid only once

Fix a width m, target j and length k as in the
[pooled proof](rank-transfer-union.md). Use
\(h=n+3R+2,\ L=k+2nh\) and the windows
\[
 I_i=[t-(j-i)h,t+k+(j-i)h).
\]
Write \(I_i^+\) for \(I_i\) enlarged by R at both ends.
Count the starts whose \(I_0\) crosses any restart separately.
There are at most \(B L\) of them modulo the respective periods,
even if a window spans several laps. The remaining initial
\(V_0\) words number at most \(Q A L\), by their heads and clock
states. Site zero is always positive.

At each site i after the head the following cases introduce
new words or allow a descent.

1. If \(s_i\) vanishes throughout \(I_i^+\), then on \(I_i\)
   the tuple is empty, the prefix list is empty, the right bit
   is constant and \(H_i=H_z\) is constant. The latter follows
   from zero flux at an empty site. Since \(x_0\le H_i\),
   the projected clock evolves autonomously. Thus all such
   windows together have at most \(2(n+1)Q\) words.
2. If \(I_i^+\) lies in a single source, its length forces a
   long or permanent source. In the unselected or permanent
   case \(M_i\) is empty and the prefix list contains only
   \((W_i,M_i)\). Indeed \(i-1\) is a deep zero throughout
   \(I_i\). Its mass \(H_{i-1}=H_z\) is constant and at least
   \(x_0\), so use its value, one clock state and the \(W_i\)
   word. This gives at most \((n+1)Q A L\) words. The mass
   \(H_i\) is recovered by adding \(x_i\).
3. For a selected source containing \(I_i^+\), use the original
   [stop or resumption](rank-transfer-descent.md#following-a-target-through-space).
   A stop transfers the actual target without a clock to a
   smaller target set. A resumption is already included in
   case 1 at the empty site e since \(I_e^+\subseteq I_i^+\).

For the remaining starts write \(I_i=[u,v)\). Charge exceptions
meeting \([u-R-n,v+R)\). Each short exception costs at most
\(L+n+3R\) starts, and each long one at most \(2L+n+4R\),
since \(I_i^+\) is not contained in it.

For all other starts the extended input \(V_{i-1}\) on \(I_{i-1}\)
determines \(V_i\) on \(I_i\). Indeed the necessary short sources
have both contexts visible, and every long source meeting
\([u-R-n,v+R)\) has at least one visible endpoint and its entire
key. The [one-site reconstruction](rank-factor-transfer.md#proof-of-the-transfer)
now supplies \(W_i\) on \(I_i^+\), using the n ticks before
that window. There is a positive tick in \(I_i^+\) because
case 1 was removed. Thus even a completely empty \(I_i\)
has its right bit determined. The tuple update gives \(M_i\)
on \(I_i\).

Add \(x_i\) to the preceding mass. At a deep zero erase the list
and project the incoming clock to this new mass, which is at
least the old projection index. At every other tick append
\((W_i,M_i)\) and copy the projected clock. This proves the
coefficient one for ordinary transfers, even with arbitrarily
many sites retained in the list.

Consequently the target words produced without a stop at this
pair \((m,j)\) number at most
\[
 (B+QA)L+j\big(2(n+1)Q+(n+1)Q A L+(2L+n+4R)E\big).
\]
Union over all pairs exactly as in the pooled proof. Dividing by
k bounds the individual factor ratios by a polynomial in the
stated parameters, so the [site counter](local-history.md)
gives the claimed cost.

## Literal phase checks

The [scanner](rank_factor_transfer.cpp) accepts an optional final
modulus. Its default 1 reproduces the earlier keys. These runs
use only the endpoint phases in addition to the earlier keys,
without a prefix list, projected counters or selected cycles.
Sum columns six and seven across all internal sites. The short
counts are optimal, and the long counts come from a maximal
matching of conflicts. A zero in either column certifies no
conflict of that type.

| Width | R | Modulus | Short errors | Long exemptions |
|---:|---:|---:|---:|---:|
| 50 | 800 | 1 | 1791 | 12 |
| 50 | 800 | 4 | 1700 | 4 |
| 69 | 1104 | 1 | 14419 | 8 |
| 69 | 1104 | 4 | 2864 | 0 |
| 69 | 4096 | 1 | 10505 | 4 |
| 69 | 4096 | 3 | 10504 | 4 |
| 69 | 4096 | 4 | 0 | 0 |

At width 69 and radius 4096 the earlier
[site 51 ambiguity](rank-transfer-components.md#all-width-69-short-errors-at-radius-4096)
alternates at spacing six. Modulo four distinguishes each
neighboring pair. At site 42 the conflicting long entry times
366714 and 1051884 differ by 685170, as do the conflicting
exclusive exit times 73101 and 758271. That difference is two
modulo four. The scanner checks all other occurrences too.

    g++ -O3 -std=c++17 rank_factor_transfer.cpp -o /tmp/transfer
    /tmp/transfer 69 4096 1200000 4
    python3 -m unittest rank_factor_transfer_tests

The [tests](rank_factor_transfer_tests.py) compare the scanner
against literal slicing with various moduli, including clocks
longer than a lap.
