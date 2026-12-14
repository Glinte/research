# The atom growth constant is a threshold for a random deletion record

Let β be the [exponential growth rate of single directed N atoms](terminal-atom-growth.md)
over all Catalan cycles. Use the [deletion polynomials](erasure-polynomials.md)
q(w), with variable z, and the singleton insertion P on infinite
binary sequences. P reads prefixes causally. On a sequence bw with
initial bit b, define the closed step

    T(bw) = P^b w.

This computes the action of an ordinary sweep on deletion records.

**Theorem.** For real z≥0 the following are equivalent.

1. z≤1/β.
2. Every q(w) is nonnegative at z.
3. There is a T-invariant probability law μ on infinite bit sequences
   satisfying μ(1B)=z μ(B) for every measurable B.

The third condition says that the first bit is one with probability
z, and conditional on a one the remaining sequence has the original
law, when z>0. Such a law is unique. Its prefix probabilities are
q(w) evaluated at z. At positive z in the range, every feasible
finite record has strictly positive probability.

In particular **β<4 is equivalent to constructing one such law
with z>1/4**. At z=1/4 a law already exists by sampling a Catalan
row of width n with probability 4^(−n)/2 per row. The theorem
does not settle whether the law can be continued past this point.
There is a [stationary realization on rows](erasure-intervals.md)
at every admissible parameter, with independent layers for
successive activation windows.

## A positive quotient for every record

Put δ_h=q(0^h), including δ₀=1. For a length-h record w let F_h(w)
be the width series of rows having that record whose sites are
all occupied at least once on the ordinary outputs 1 through h.
Allow empty. Then

    q(w) = δ_h F_h(w),       sum_w F_h(w) = 1/δ_h.              (1)

Indeed take the rightmost site missed on those outputs, with a
zero-length prefix if there is none. Its boundary gate is idle
throughout. The suffix evolves independently and is covered.
It must be balanced by the [rightmost miss argument](terminal-atom-growth.md#a-triangular-activation-condition).
The prefix makes no deletions over h steps, so the deletion record
of the concatenation is precisely that of the suffix, by
[queue composition](lazy-deletion-counting.md). Conversely every
such prefix and covered suffix concatenate freely. This includes
an empty suffix and the case h=0. Division by C proves (1).

The total series 1/δ_h is V_(h−1) in the atom count for h>0,
by reversing the order of the h ordinary observations. Each
F_h(w) has nonnegative coefficients. For z<1/β all the series
in (1) converge with δ_h>0. This proves nonnegativity in the
open interval and at its endpoints by continuity.

## Why the first failure must occur at a zero record

Suppose all q(w) are nonnegative at a fixed z>0. By the
[one-step recurrence](erasure-polynomials.md#one-step),

    δ_h − δ_(h+1) = z sum_{P(v)=0^h} q(v) ≥ z^(h+1).            (2)

Indeed 1^h is one of these v. Every arrival to the singleton
queue makes a larger packed root and emits zero, and
q(1^h)=z^h. Thus all δ_h are strictly positive. In fact (1)
and (2) give the formal identity

    1/δ_(h+1) = (1/δ_h) sum_{j≥0} (z R_h)^j,
    R_h = sum_{P(v)=0^h} F_h(v).                               (3)

Inductively 1/δ_h converges at z, starting with 1. Therefore
R_h also converges, and z R_h=1−δ_(h+1)/δ_h is less than one.
The nonnegative sum in (3) converges. Thus all common-horizon
growth rates are at most 1/z. Taking their supremum proves
z≤1/β. The same proof uses only nonnegativity of the δ_h:
if they are all nonnegative, induct on strict positivity and
convergence. At the first zero δ_j the series 1/δ_j diverges.
To exclude this endpoint directly, evaluate the next difference
from below as follows.

If j is the first zero, the induction gives q(v)≥0 for every
length j−1 at z. Equation (3) through that step gives z R_(j−1)=1.
For every smaller positive argument the same product is strictly
less than one, since R_(j−1) has nonnegative coefficients.
It follows that 1/δ_j converges at every smaller argument.
Hence (1) at length j gives nonnegativity of the q(v) there
and by continuity at z. Now (2) forces δ_(j+1)<0. This proves
that testing only the zero records is sufficient, and that
δ_h>0 even at z=1/β. Equation (1) then proves strict positivity
for every feasible record at every positive admissible z.

There is also a direct description of R_h. Take an h-covered row
x and append a singleton. An initial site retains its first
positive output time, since until that output its own right
gate is idle and the gate cannot change its positivity. Thus
R_h counts precisely the covered x for which x || 1 is **not**
covered. The appended site is missed for h ticks exactly when
the new deletion record starts with 0^h.

## Constructing and recognizing the law

For each word w the identity q(w)=q(w0)+q(w1) holds as a
polynomial by the partition of rows. With nonnegative values
one can successively sample the next bit using these two
probabilities divided by q(w). Zero denominators occur only at
unreached words. The resulting law satisfies μ(1B)=z μ(B) on
prefix cylinders by (1) of the deletion recurrence and hence
on all measurable sets. For a target prefix w, the T-preimages
are 0w and the prefixes 1v with P(v)=w. Their probabilities
sum to q(w), again by the recurrence. This proves invariance.

Conversely any invariant law with the stated conditional
property satisfies both equations of the deletion recurrence,
by using these same preimages. They determine every prefix
probability inductively. This proves uniqueness.

## The finite and infinite cases

Let E(z) be the width series of all [erodible rows](eroding-prefix-invariant.md)
including empty. For any admissible z,

    μ(0^infinity) = lim_h δ_h = 1/E(z),                       (4)

where 1/infinity means zero. Indeed the covered sets increase
to all erodible rows by the [activation characterization](peak-gap-moments.md#a-sorted-factorization-of-every-erodible-row).
Apply (1) and take a monotone limit.

* If E(z) is finite, give each erodible row x probability
  z^|x|/E(z). Its infinite deletion record realizes μ. The
  closed sweep preserves this law, and the one-predecessor
  construction x ↦ I(x || 1) gives the conditional property.
* If E(z) diverges, a sample has infinitely many ones almost
  surely. In fact the inequality q(0w)≤q(w) from the recurrence,
  together with q(1w)=z q(w), bounds the measure of any
  individually specified word followed by zeros forever by
  z^(number of ones) times the left side of (4). There are
  only countably many such sequences.

The first case holds throughout 0≤z≤1/4 by the Catalan bound.
The theorem permits a second threshold, if the erodible growth
rate exceeds β.

## A random process with the same law

Write S for deletion of the first **bit**, whether zero or one.
From the two probability identities,

    S_* μ + z P_* μ = (1+z) μ.                                (5)

So one may also act randomly, shifting with probability 1/(1+z)
and inserting with probability z/(1+z). Equation (5) alone does
not impose the full conditional property of the theorem.

In the finite case this is a queue on erodible rows. On input
one append a singleton and emit zero. On input zero perform G
and emit its deletion bit. If the starting row has the stated
erodible law and the inputs are independent Bernoulli bits of
parameter z/(1+z), the outputs have the same independent law.
After any number of steps the ending state is independent of
the outputs so far and has the starting law.

For a proof write (x,a) ↦ (y,b) for a step. On output one
recover x=I(y || 1) and a=0. On output zero recover x by
removing a terminal one from y and setting a=1 when possible,
and otherwise take x=I y and a=0. All cases preserve erodibility
in both directions. The weight z^(|x|+a) is unchanged because
|y|−|x|=a−b. This proves the claim one step at a time.
The [erasure reflection](reverse-erasure.md) E also reverses
this queue exactly, sending (E y,b) to (E x,a).

Run `python3 -m unittest test_erasure_law`. Tests verify the
covered quotients, the appended-site interpretation, reversal
on every row through width eight and stationarity through
horizon nine.
