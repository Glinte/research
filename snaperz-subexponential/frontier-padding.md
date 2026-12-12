# Padding defeats several finite tests for divider growth

For a periodic control word \(w\), let \(M_h(w)\) be the largest
multiplier of its lap length on appending \(h\) base-four digits.
Equivalently this is the order of the permutation \(G_w\)
induced by one lap. Indeed all orbit lengths are powers of
two, so their least common multiple is their maximum. Use the
ordinary forward, old-neighbor convention of the
[driven divider group](divider-group.md).

A prospective strategy for exponential growth is to track
finite labels of the pulse word and show that from every
word carrying a good label, some choice of added digits
sustains growth. This note gives an obstruction even to
**uniformly unbounded** growth by several such tests.

**Theorem.** Let a deterministic automaton with \(N\) states
accept a primitive binary word \(w\) of length \(p=2^a\ge2\).
At some point of its accepting path suppose a word \(Y^r\)
returns to the same automaton state, with
\[
             d=|Y|=2^b<p,\qquad 1\le r\le p/d.
\]
There are accepted primitive words \(v\) of arbitrarily large
lengths \(2^m\) for which
\[
             M_h(v)\le 2^{p+1}
             \qquad(0\le h\le m-b-2).
\]
For \(d=1\) and \(m\ge8\) the conclusion holds through
\(h=m\). For a single letter under either sufficient hypothesis
below the padding can preserve admissibility of [the physical
packet timing](divider-compiler.md).

Two sufficient hypotheses for the automaton loop are useful.

* If the test comes from **any fixed finite group** and
  \(p\ge N\), either single letter works anywhere. Indeed
  its action on the automaton states is a permutation.
  This includes the action on any fixed finite stack,
  and any fixed number of binomial moments modulo four,
  since their per-letter updates are invertible triangular maps.
* For arbitrary deterministic automata it suffices to find
  \(N\) consecutive copies of a word of dyadic length
  \(d<p\) inside \(w\). Some two of the \(N+1\) boundary
  states coincide. A constant run of length \(N\) suffices
  in particular.

Thus no finite group label class containing arbitrarily long
primitive words of power-of-two length has
\(\inf_v M_h(v)\to\infty\) as \(h\) increases over that
class. The same applies to a finite union of such good
labels. This includes a requirement of exponential growth
with a uniform bounded startup cost. The padded drives
are external controls. They need not occur as outputs of
earlier undriven digits. Extra information restricting
the class to actual outputs could matter.

## Finite support after removing elapsed time

Use \(A,B\) for the active and idle letters and
\(\sigma=AB^{-1}\), a rotation of the first digit alone.
Say a transformation has support depth at most \(j\) if
it fixes all digits after the first \(j\) for every initial
state. On stacks longer than \(j\) the permutation of the
first \(j\) digits is independent of the suffix by triangularity.

For \(t\ge0\), the conjugate
\(\sigma_t=B^t\sigma B^{-t}\) has support depth at most
\(t+1\). Indeed \(B\) updates each digit from itself and
at most its immediate left neighbor. Conjugating a change
by one such forward update increases its range by at most
one. Hence for every word \(u\) of length \(p\),
\[
       G_u B^{-p}=\prod_{t=0}^{p-1}\sigma_t^{u_{p-1-t}}
\]
has support depth at most \(p\), by multiplying in increasing
order of \(t\). For two words of the same length, it follows
that \(G_u G_{u'}^{-1}\) has support depth at most \(p\).

## Order budget

For any positive initial duration, the per-digit multipliers
are one, two or four. A four at a duration divisible by
four forces the following multiplier to be one. Indeed that
digit goes through all four residues at every fixed lower
phase on the repeated lap, hence emits exactly as many
pulses as the previous duration. This is the same argument
as in the [divider order bound](divider-order.md). At most
one four can occur before the duration is divisible by four,
and at most one final four can be unpaired thereafter.
Consequently on \(h\) digits every word has order dividing
\(2^{h+2}\), improved to \(2^{h+1}\) when its length is
divisible by four.

## The construction

Choose arbitrarily large \(m\) with
\[
                r\mid \ell=(2^m-p)/d .
\]
The power of two in \(r\) divides \(p/d\), and one may
take \(m-a\) a multiple of the order of two modulo the
odd part of \(r\), with no condition for odd part one.
Insert \(Y^\ell\) at the loop point. Acceptance is unchanged.
For a preserving choice in the single-letter case also take
\(m-a\) even, so the added length is divisible by three.
Choose the idle letter at a boundary of idle slots for a
group test. For a constant-run witness insert the repeated
letter within that run. Existing idle runs then keep
their lengths modulo three.

Rotate the resulting word to \(uY^\ell\), where \(u\)
is the corresponding rotation of \(w\). Rotation conjugates
the permutation. The new word is primitive for all sufficiently
large \(m\). Otherwise it would repeat its first half,
forcing \(u=Y^{p/d}\) by comparison with the opposite
half at the same phase of the tile. This contradicts
primitivity and \(d<p\).

On the claimed depths \(h\) one has
\(G_Y^{2^{m-b}}=1\) by the order budget. For a single
letter the sharper bound through \(h=m\) follows from
the [order theorem](divider-order.md) at depth \(m\).
For \(B\), its sections are \(A,B,B,B\), so its order
at that depth divides the order of \(A\) at depth
\(m-1\), by induction and prefix restriction.

Thus, up to conjugacy, the padded action equals
\[
               G_u G_Y^{-p/d}= G_u G_{Y^{p/d}}^{-1}.
\]
This has support depth at most \(p\). Its order is the
order on at most the first \(p\) digits, bounded by
\(2^{p+1}\) using the padded word of length divisible by
four. Prefix restriction commutes with the conjugacy.
This proves the theorem.

Run `python -m unittest test_frontier_padding` for direct
checks of finite support and the padded actions.
