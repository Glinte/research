# Random access to cubic divider periods

This [divider clock](divider-growth-clock.md) has **four idle
pulses in every state**. That gives the following exact queries
in polynomial time in the binary lengths of the width and times.

* The primitive period and the count of terminal visits.
* Any divider digit at any signed slot.
* Any physical occupancy at any signed ordinary sweep.
* The count of terminal visits on any interval of sweeps.

The [implementation](divider_growth_access.py) uses a constant
table and \(O(k+1)\) arithmetic steps, where the divider has
\(n_k=11(8^k-1)/7\) digits. Its slot period is \(p_k=512^k\),
cubic in \(n_k\) at positive levels. The last pulse has bounded
gaps and interval discrepancy less than \(12+6/509\), uniformly
in \(k\). This family is erodible and noncanonical.

## Clock

Start from the empty digit string. At each lift, replace each
digit \(x\) by seven copies of 2 followed by \(x\), then append

    22223010101

The [same finite check](divider-growth-clock.md#finite-tail-calculation)
as for the other 64-tick clock gives these data. Each line
lists a starting state, pulse times under 64 zeros, and pulse
times under 64 ones. The zero block returns each state to
itself. The one block moves to the next line, wrapping at the
end. Offsets start at zero.

    22223010101    30 31 32 33    30 31 32 33 58
    22223013211    16 35 54 58    16 35 54 55 56 57
    22223012301     6  7  8  9     6  7  8  9
    22223011022    21 22 23 24    21 22 23 24
    22223010122    36 37 38 39    36 37 38 39
    22223013232     3 25 29 48     3 25 29 48
    22223012323     0  1  2  3     0  1  2  3
    22223011001    15 16 17 18    15 16 17 18

The total idle and active counts are 32 and 35. By the
odd-pulse lift argument, the next period is \(512p\) and
the next count is \(32p+3m\), still odd. In particular
\[
              m_k=3^k+32\frac{512^k-3^k}{509}.
\]
The [physical realization](frontier-divider.md) has width
\(12(n_k+1)\), period \(56p_k\) and \(6m_k\) terminal visits.

## Pulse prefix

Let \(f(t)\) be the current final pulse and \(M(t)\) the signed
count before time \(t\), with \(M(0)=0\) and
\(M(t+1)-M(t)=f(t)\). At the empty input take \(M(t)=t\).
In the next level write the time as \(64t+r\), \(0\le r<64\).
The table row at the start of that block is \(j=M(t)\bmod8\);
its input is \(b=f(t)\). Let \(H_{j,b}(r)\) count its hits
strictly before offset \(r\). The new pulse is the hit at \(r\),
and
\[
 M'(64t+r)=4t+3\lfloor M(t)/8\rfloor
          +[j\ge1]+2[j\ge2]+H_{j,b}(r).
\]
Every block contributes four pulses. The active blocks give
one extra pulse at index zero and two at index one during
each turn around the eight states. This proves the formula,
including negative times by running the same recurrence back
from zero. Dividing by 64 at each level and applying the formula
in reverse level order gives both the count and the pulse.
As in the [physical count formula](divider-masks.md), the
antiderivative for terminal visits at sweep \(u\) is
\[
       \sum_{a\in\{2,4,6,12,14,16\}}
       M\left(\left\lfloor\frac{u+34n_k+a-1}{56}\right\rfloor\right).
\]
Subtract its values at the ends of the interval.

## Digits and physical sites

At offset \(r\) a group of seven relays before an old digit
is either all 2s or the corresponding initial section of the
64-step active relay trajectory. This depends on the preceding
old trigger at \(t\). The data digit itself is its old value at
\(t\). For a digit inside the appended tail, start the row given
by the pulse prefix and advance by \(r\) ticks.

To pass to physical sites we also need the [age](frontier-divider.md)
after a prefix. It starts at zero and appending digit \(x\)
resets it to zero if \(x=3\), otherwise adding \(x+1\) modulo
three. Let \(\delta_r\) be the age after seven active relays
at offset \(r\), starting with age zero. An inactive relay
contributes nothing since its digit is 2. Thus after any
positive number of complete groups, the age is the old age
after the same number of data digits, plus \(\delta_r\) if
the last data digit is different from three. Indeed each
trigger resets the age, and the next group uses the active
relays. The first group also starts this way.

For a prefix ending after \(i\) complete groups and part of
the next one, ask for the old digit and age at rank \(i\),
using rank zero as a dummy 3 with age zero. Apply this correction
and then process the partial group. For the appended tail use
all complete groups followed by its known partial row. This
needs just one lower-rank query per level. The pulse prefix
follows the same time divisions, so both results can be computed
in one return pass. The physical block lookup uses a constant
number of such queries, as in the
[digit mask implementation](divider_masks.py).

## Uniform pulse discrepancy

Put \(\lambda_k=m_k/p_k\) and \(D_k(t)=M_k(t)-\lambda_k t\).
For \(k\ge1\) we have
\(32/509\le\lambda_k\le35/512\). Subtracting the linear term
from the prefix formula gives
\[
 D_k(64t+r)=\tfrac38 D_{k-1}(t)+
 [j\ge1]+2[j\ge2]-\tfrac38 j+H_{j,b}(r)-\lambda_k r.
\]
For either bit \(b\), the final five terms range from
\(-30\lambda_k\) at \((j,r)=(0,30)\) to
\(25/4-10\lambda_k\) at \((2,10)\). This can be checked
from the table at both endpoints of the density interval
since each comparison is affine. These extremes are attainable
at any old phase by shifting the phase by whole old laps. The
old count is odd, so this permits every \(j\), without changing
the old discrepancy.

The maximum absolute discrepancy over all intervals is
\(W_k=\max_t D_k(t)-\min_t D_k(t)\), as the extrema repeat.
Thus \(W_0=0\) and
\[
  W_k=\tfrac38 W_{k-1}+25/4+20\lambda_k.
\]
With \(L=12+6/509\), summing the recurrence gives
\[
 W_k=L-(3/8)^k\left(L-\frac{20\cdot477}{509}
                     \sum_{i=1}^{k}64^{-i}\right)<L.
\]
Hence \(L\) is the sharp uniform supremum. The exact largest
gap at every positive level is 76 ticks. The table bounds every
internal gap and every gap into row \(j+b\bmod8\) by 76, and
an active block at row two attains it on the next transition.
Such a block occurs since the row advances on each active block.

Run `python3 -m unittest test_divider_growth_access` for the
table, discrepancy bounds, signed physical queries and checks
through level 333.
