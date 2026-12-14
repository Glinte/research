# Long stretches require long individual charge periods

On an interval of L inverse rows of the packed lap with no
repeated phase, use the [adjusted masses and signed charges](rank-clock-charges.md)
\(m_i=P_i+y_i,\ u_i(t)=m_i(t+1)-m_i(t)\) on receiving sites
\(1\le i<n\). The charges are measured on the \(L-1\)
internal transitions. A period here is an ordinary word
period. It need not divide the length. Different sites
can use completely different periods.

**Theorem.** Fix an integer \(q\ge1\) and put
\[
           H=n+2+q^7,\qquad L\ge 12H,\qquad T=L-8H.
\]
There are \(D-1\) consecutive interior sites such that **every
twelve consecutive sites among them include one where the
adjusted mass has least period greater than q**. Here \(1\le D\le n\)
satisfies both
\[
 \begin{split}
   \lfloor T/2\rfloor
      &\le q\max(n+2,q^7)\binom{n+D}{D},                         \tag{1}\\
   \lfloor T/2\rfloor
      &\le q(2D+2+q^7)(3D+2+q^7)^D.                             \tag{2}
 \end{split}
\]
If also \(L-1\ge(n+1)q\), the same statements hold
for the **individual charge words** themselves. Indeed a
charge period \(a\le q\) must then have sum zero over one
period. Otherwise the bounded mass in \([0,n]\) changes
by at least \(n+1\) across \(n+1\) periods.

* If \(L\ge 2^{\epsilon n}\) for fixed \(\epsilon>0\), take
  \(q=\lfloor L^\gamma\rfloor\) for any fixed \(0<\gamma<1/8\).
  The band has linear width. Indeed (1) requires a binomial of
  size \(\Omega(L^{1-8\gamma})\), and its logarithm is
  \(O(D\log(2n/D))\).
* For any fixed q, every interval of at least
  \(\max(12H,1+(n+1)q)\) rows as above has such a band of
  width at least \((1-o(1))\log L/\log\log L\) as n grows,
  by (2). The bound on width still holds for
  \(q^7\le(\log L)^{1+o(1)}\) under the two length hypotheses.

This extends the [requirement of charges](rank-clock-return.md)
to allow many charges arranged in short periodic words. That
earlier result has a stronger spatial constant in the completely
uncharged case. Large least periods alone do not prove large
factor ratios. A single isolated one in a long zero word can
already give a large least period.

## Observing one cut in twelve

Call a site good if \(m_i\) has a period at most q on these
rows. Use the middle T rows as the core. Choose one observation
cut in **each** twelve successive good sites. On the core
this cut r has a common period \(p_r\) of \(P_r,S_r\) of
one of two kinds.

1. For twelve sites \(l,\ldots,l+11\), if any i from \(l+3\)
   through \(l+9\) has a nonzero charge, use \(r=i+3\) for
   \(i=l+3\), and \(r=i+2\) otherwise. Then \(r-6,\ldots,r\)
   all lie inside the twelve. Take the least common multiple
   of the seven given periods, so \(p_r\le q^7\). The charge
   at i occurs in the first q transitions. Compare from such
   a tick to the copy shifted forward by \(p_r\). All seven
   masses agree in the overlap, so the [reset theorem](rank-charge-reset.md)
   gives agreement of \(y_r\) throughout that overlap from the
   chosen tick onward. There are at least two transitions
   available. This proves the claimed period on the core.
2. Otherwise those seven central sites are uncharged. Use a
   source from the [quiet proof](rank-clock-return.md#use-the-source-of-each-short-period).
   Here \(p_r\le n+2\). The mass is constant with period one
   or has just one positive flux per period, of size \(p_r-2\).
   The phase of this pulse fixes its pre-transfer mass.

Add the exterior cuts with period one. Retain one certificate
per cut. Let D be the largest gap between successive cuts.
The sites strictly inside that gap give the band in the
theorem. It remains to bound D from below.

## Paying for only one charge period on the right

For each consecutive pair \(l<r\) of observation cuts use
\(a_r\le q\), a period of \(m_r\), taking \(m_n=n,\ a_n=1\).
Set \(Q=\operatorname{lcm}(p_l,a_r)\). At some such pair
the keys
\[
                    \big(t\bmod Q,\ x_{[l,r)}(t)\big)             \tag{3}
\]
are all different on the first \(\lfloor T/2\rfloor\) core
rows. This saves the cost of the full period \(p_r\).

Suppose every pair has a repetition. Work separately on each
strip with repetition distance e. It is a multiple of Q. In
particular the terminal count \(y_r=m_r-P_l-\sum_{i=l}^{r-1}x_i\)
also repeats. Use the [adjusted strip recurrence](rank-prefix-input.md#exact-evolution-on-a-strip)
with incoming flux \(P_l-P_l'\) and terminal input \(u_r\)
extended periodically. For \(r=n\) use the ordinary strip with
zero exterior flux. Repeating the segment between the two
keys gives an e-periodic path under these inputs. The update
is injective for given inputs, so the repeated path agrees
with the actual strip on the **whole core**, including rows
preceding the two keys.

The path gives its own e-periodic \(P_r,S_r\) from \(P_l\),
the strip piles and the terminal count. These coincide forever
with the prescribed \(p_r\)-periodic extension. Indeed they
agree on at least \(p_r+e\) core rows since \(p_r\le H\)
and \(T\ge4H\). Thus the prescribed extension has period e
by comparing a complete \(p_r\) block with its translate.
The same reasoning, or direct repetition since \(p_l\mid e\),
gives the correct left support. The outgoing flux computed
using the prescribed right support agrees with the prescribed
flux on a complete e-period, hence forever.

The strips now assemble to the true inverse trajectory for
all time, as in the [independent repetitions argument](rank-clock-return.md#why-independent-repetitions-suffice).
They agree with a packed row on the core, yet the head would
have period less than L. This is impossible because the head
pile equals n only at the root and the packed period is at
least L. This proves (3). Counting the physical lists there
gives (1).

## Bounding pile sizes without paying for n

Use the [large-pile crossing identity](rank-clock-return.md#a-large-pile-must-reach-the-right-cut).
For consecutive observation cuts at distance d, a pile on
the first half of the core reaches the right cut if it is
larger than its distance to that cut, losing at most one unit
per site. It crosses within \(2n\) ticks. Every positive flux
at the right cut is at most \(p_r-1\), by summing fluxes over
one period with every negative flux equal to \(-1\). Thus
each pile in this strip is at most \(d+p_r-1\).

In fact **all observation periods are at most \(2D+2+q^7\)**.
Otherwise take a larger period p. It must come from a quiet
source with a pulse of size \(p-2\). Take two consecutive
pulses in the first \(2p\) core ticks. Both can be followed
to the next cut since \(T\ge4H\). They cross with remaining
amount at least \(p-2-D>q^7\), forcing that cut to be a quiet
source too. Its period w satisfies \(w\ge p-D>p/2\).

The two crossings are exactly p ticks apart. For a pulse
at s and crossing at v the identity gives
\[
                       v-s=d+P_r(v)-P_l(s).
\]
The two masses on the right are fixed at their pulse phases.
Hence \(w\mid p\), so \(w=p\). Iteration would force this
same period at the exterior n, a contradiction.

Consequently each pile on the first half of the core has
at most \(3D+2+q^7\) possible values. Apply (3) and
\(Q\le q(2D+2+q^7)\) to obtain (2).

## Finite check of the smaller key

The [strip test](test_rank_charge_periods.py) checks (3) directly
without needing a long original interval. Use each of 180 windows
from six packed laps as the core and take every cut for which
the mass with support and the adjusted mass each have period at
most a quarter of the window length. These are precisely the
local hypotheses needed by the key argument. Of 886 consecutive
pairs, 47 have a smaller phase when using the adjusted mass on
the right. In 664 cases the key repeats, always giving a period
of the full strip over the entire core and a multiple of the
minimal right boundary period. Every window has a pair without
a repetition.
