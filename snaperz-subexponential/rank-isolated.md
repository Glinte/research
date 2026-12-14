# Separating the isolated waits from the transfers

Use the inverse packed lap, including the initial root and excluding
its final copy. At a receiving site j, let L, S and U be support to
the left, at the site and to the right, with missing neighbors empty.
Record the two ordinary collision masks $(B,C)=(LS,SU)$.

Take one further **separate** list X, one integer per positive run
of S in order from the root. Give the run one of these values.

* Write $-1$ if U is positive at the first tick of the run.
* If U stays empty for the entire run, write the number of initial
  ticks for which L is empty.
* Otherwise write zero.

A positive value counts the time a singleton waits with both
neighbors empty. Its pile must be one since a larger pile would
fill the right neighbor while the center stays occupied. In
particular a long interval of repeated gains never needs a length
in X.

**Theorem.** For all widths the [edge counter](idle-history.md)
takes deterministic $\operatorname{poly}(n,D)$ bit work from n
alone, where D is the largest factor ratio on the two-mask word
and on X separately at any receiving site. The ratio is at least
one and counts distinct length-k substrings divided by k, without
wrapping. Neither X nor the masks need to be supplied. The general
growth bound is open.

The positive letters cannot occur at even widths. A singleton
in an alternating good pair must have a positive partner, and
any unpaired site has even size. At even widths the [two masks
alone](rank-gap-signal.md#even-widths-need-just-the-two-masks)
already suffice. The [two-mask theorem](rank-local-pairs.md)
also removes X from the cost bound at odd widths.

## Two reflection axes

Use the [positive run notation](rank-gap-odd.md). Number the r
runs from zero. Run i begins after $z_i$ zeros of S and contains
$a_i$ ticks before L arrives, then $b_i$ ticks with L present.
The first z includes the zeros at the end of the lap. Let
$R_i=z_i+a_i$ be the gap immediately before the corresponding
B run. Write $v_i$ for the U word of length $a_i$. Define

* $e_i$ as the time from the first C hit in this positive run
  through the first B hit, inclusive, or zero if no C hit occurs,
* $f_i=R_i-e_i$.

These form one word of pairs obtainable from the masks. In the B
gap read C through the first B hit, including that hit. The number
of ticks from the first one through the end is e. Indeed on the
B run C reads $1^{b_i-1}0$. The usual [gap
scan](rank-gap-odd.md#an-erased-clock) counts R and e at grammar
joins, keeping the lengths and the first one on unfinished pieces.
Each join contributes at most one new pair. Handle the cyclic seam
separately. The fields have $O(n)$ bits.

Write $l_i=\max(0,X_i)$ and $u_i=[X_i=-1]$. The following
relations use residues modulo r.
$$
 \begin{aligned}
 a_i&=e_i+l_i-u_i,& z_i&=f_i-l_i+u_i,\\
 l_i&=l_{-1-i},& u_i&=u_{-i}.
 \end{aligned}
$$

For the first line, if the right neighbor is present at the
start then $e_i=a_i+1$. If it is initially absent and appears
during the run it must appear on the second tick. Otherwise an
isolated singleton persists and no later hit is possible. This
gives $e_i=a_i$. The case with no appearance is immediate.

For the second line use [reflection on the erased
clock](rank-gap-odd.md#an-erased-clock). Erase the B ticks.
The run of $a_i$ retained positive ticks follows a birth mark
and ends at the unit before the B run. Reflection exchanges
birth and end marks and reverses the retained right bits. Thus
$a_i=a_{-1-i}$ and $v_i=\operatorname{rev}(v_{-1-i})$, while
$z_i=z_{-i}$. For $a_i>0$, a positive l requires $v_i$ all
zero and $b_i=1$. In this case the initial pile is one and
the [reflected arrival amount](rank-gain.md#a-difference-from-two-readings-of-the-same-word)
is $b_{-1-i}=1$. Conversely reflection is involutive. Thus l
has the indicated symmetry, also when a vanishes.

For u note that U persists through the preceding z zeros. It
equals the bit of a positive transfer from this site at the
end of the preceding run. The [transfer
difference](rank-gain.md#a-difference-from-two-readings-of-the-same-word)
gives $u_i-u_{i+1}=e_i-e_{-1-i}$. Equivalently, if $v_i$
contains a one, u and the next u are its first and last bits.
If $a_i=0$ they indicate $b_i>1$ and $b_{-1-i}>1$. For
nonempty all-zero v they both vanish. These cases also give
$u_i=u_{-i}$ by interchanging the ends.

## One addition with three coordinates

The obstacle to combining the two readings is the one-place
shift between the two reflection axes. Use a neighboring e as
a third coordinate. Write
$$
 \begin{aligned}
 P_i &= (f_i,e_i,e_{i-1}),\\
 Q_i &= (f_{-i},e_{-1-i},e_{-i}),\\
 P_i-Q_i &=
 (l_i-l_{i-1},u_i-u_{i+1},u_{i-1}-u_i).
 \end{aligned}
$$
The last equality follows by substitution. P and Q have small
grammars from the masks by reversal, cyclic shifts and one-letter
lookahead. The difference has a small grammar from X alone.
Encode the three coordinates with distinct powers of $4^n+2$.
The [addition theorem](additive-history.md) gives a joint
grammar polynomial in n and the source sizes. This works even
when the waiting lengths are exponential.

Integrate the first two differences from the true initial values
of l and u. Only as many different values of l occur as there
are terminal rules in the X grammar, plus zero. Thus per grammar
rule only polynomially many entering states are needed. This is
a bound on the actual histories, so the initial values can be
used in the proof without being supplied to the counter.

Read $a_i=e_i+l_i-u_i$ and the exceptional flag
$\nu_i=[e_i=1]$. To verify the flag, $e_i=1$ means there is
no gain before the first B tick but $b_i>1$. Two consecutive
initial zeros of v would preclude that hit. Thus v is empty
or a single zero, exactly the flag in the [marked length
theorem](rank-gap-odd.md). A small grammar of $(a_i,\nu_i)$
therefore follows. That theorem completes the counting bound.

## Checks

The [checker](rank-isolated-check.py) reads e and f only from
the masks, then verifies both reflection axes, the simultaneous
differences and the recovered length and flag against literal
sweeps through width 29. Counts in the table are pooled over
all receiving sites.

| Width | Runs | Minus ones | Positive letters | Largest letter |
|---:|---:|---:|---:|---:|
| 21 | 5122 | 1871 | 254 | 5 |
| 25 | 11987 | 4179 | 533 | 15 |
| 29 | 38050 | 14709 | 1897 | 5821 |
| 33 | 146555 | 59031 | 8442 | 6853 |

    python3 rank-isolated-check.py
    python3 -c "import runpy; print(runpy.run_path('rank-isolated-check.py')['check'](33))"

The length of a wait alone is inexpensive. It is the order in
which the lengths occur among transfer bits that must still be
controlled.
