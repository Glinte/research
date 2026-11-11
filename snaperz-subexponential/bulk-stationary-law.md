# Stationary product laws for the infinite Snaperz rule

The inverse sweep defines a radius-one map on nonnegative occupancies
on the whole integer line. Its invariant i.i.d. laws have a complete
classification:

* Every law supported on the positive integers is pointwise fixed.
* Every other invariant i.i.d. law is geometric,
  `Pr(X_i=k)=(1-q)q^k`, with `0<=q<1`.

In fact, equality of just the one-cell input and output marginals forces
this classification. Independence of all output cells then holds for
every law on the list. Under the geometric law the mean mass current is
zero at every density, and the forward sweep has an almost-sure finite
construction with an exponential tail for its lookback distance.

This is an infinite-volume detour. It does not classify finite Catalan
cycles or compute their periods. In particular, product stationarity is
not evidence of a conjugacy to an integrable model.

The [renewal follow-up](bulk-renewal.md) proves that below mean occupancy
one the bulk splits into finite independent Catalan components, and
constructs an exact sampler for the component containing a typical cell.

## 1. The existing local rule

Use the [previously proved inverse flux formula](physical-power-rank.md):

    f(a,b)=a[b=0]-[a>0],
    (I x)_i=x_i+f(x_(i-1),x_i)-f(x_i,x_(i+1)).       (1)

On a finite interval, outside fluxes are zero and this is exactly the
right-to-left inverse gate sweep on every nonnegative vector. On the
integer line use actual neighbor values, with no imposed boundary.
The interior rule is nonnegative, so it defines every iterate.

## 2. Necessity needs only one marginal

Let `p_k=Pr(X_i=k)`, `a=p_0`, and `b=1-a`. If `a=0`, all cells are
positive almost surely. Every edge flux is -1 and (1) fixes the whole
configuration. This permits arbitrary positive-support laws, even ones
without finite mean.

Suppose `a>0`. Directly separating the three cases in (1) gives

    Pr((I X)_0=0)=a(a+p_1+b^2).

If this equals `p_0=a`, then `p_1=ab`. For every `k>=2`,

    Pr((I X)_0=k)=a p_(k+1)+b^2 p_k+ab p_(k-1).

Equality with `p_k` is the recurrence

    p_(k+1)-(1+b)p_k+b p_(k-1)=0.                    (2)

For `0<b<1`, its solutions on `k>=1` are `c+d b^k`.
Summability forces `c=0`, and `p_1=ab` forces `d=a`.
Thus `p_k=(1-b)b^k` at every k. The case `b=0` is the point mass at zero.
No moment assumption or numerical fitting enters the argument.

## 3. Product sufficiency and local balance

The ordinary pair gate is a bijection of each fixed-mass shell. On the
shell of mass s, left occupancy zero is fixed and the positive left
occupancies form the cycle `1 -> s -> s-1 -> ... -> 2 -> 1` (with the
evident singleton case). Independent geometric coordinates give each
pair of mass s the same probability `(1-q)^2 q^s`. Consequently both
the gate and its inverse preserve that two-coordinate product law.

Every finite sequence of adjacent gates therefore preserves the full
finite product law. To evaluate I on an arbitrary finite window, apply
the finite inverse sweep with one extra input coordinate on each side.
Formula (1) identifies its interior output with the infinite rule.
The output window is i.i.d. geometric. This proves infinite product
stationarity, not merely equality of one marginal.

There is also a useful exact coefficient certificate. For a specified
output word y of length k and an input mass r on its k+2-cell cone,
the number of input words producing y is

    max(r-sum(y)+1, 0).                              (3)

Indeed the finite inverse sweep is a mass-preserving bijection, and
the two unrestricted output boundary coordinates have exactly that
many choices. Equation (3) verifies all geometric parameters at once.

This use of an independence-preserving local bijection is closely
related to the detailed-balance framework used by Croydon and Sasada
for [discrete KdV and Toda systems](https://arxiv.org/abs/2007.06203).
Our proof is direct; neither their ergodicity conclusions nor their
integrable-system identifications are asserted for Snaperz.

## 4. An almost-sure finite forward inverse

If c is the current carrier and x the next input cell, the outgoing
carrier under the forward gate is

    c'=x       if c=0;
       0       if c=1;
       x+1     if c>=2.

Two successive zero inputs set c to zero, whatever the incoming c.
To compute a forward output window, find a preceding 00, initialize
the carrier to zero at its second cell, and apply ordinary gates up
through the requested window's right neighbor. This is independent
of the input farther left.

Under geometric input, disjoint zero pairs have probability `(1-q)^2`.
The probability that a search over 2m preceding cells fails is at most

    (1-(1-q)^2)^m.                                   (4)

Both compositions with I are identities almost surely. For I after
the forward construction, take a finite interval starting before its
reset and ending beyond the radius-one query; the finite sweeps cancel.
For the other composition use a preceding 00 in I(x), which exists
almost surely by product stationarity, and the same finite cancellation.
Thus the two-sided geometric system is invertible modulo null sets.
This is not global invertibility on arbitrary infinite configurations:
both the all-one configuration and alternating 2,0 map to all ones.

`forward_window` implements this construction. An optional failed scan
cap raises; it never silently supplies a boundary-dependent answer.

## 5. Current and its fluctuations

For independent geometric neighbors,

    E X_i=q/(1-q),
    E f=0,
    E f^2=2q^2/(1-q).

More explicitly `Pr(f=-1)=q^2`, and for `j>=1`,
`Pr(f=j)=(1-q)^2 q^(j+1)`. The remaining probability is at zero.
Negative currents are more frequent than positive ones; the positive
currents move enough mass to balance them exactly. These are signed
spatial fluxes of the inverse bulk dynamics, not terminal-one counts.

On a mass-r pair shell, the unweighted sums are `sum f=0` and
`sum f^2=r(r-1)`, providing finite integer checks of both moments.

## Verification

`test_bulk_stationary.py` compares the radius-one rule with independent
right-to-left gates, verifies the entire cylinder coefficient identity
(3) for windows through length four and masses through eight, checks
both inverse compositions on 4096 input words, and includes nongeometric
and no-reset controls. The all-parameter classification follows from
the recurrence proof above; finite tests do not establish necessity.

The saved [independent audit](results/bulk-stationary-law.json) extends
the cylinder check to 203,385 input words, 77,506 output coefficients,
and 1,308,060 independent inverse gates, for windows through six and
masses through twelve. It also checks 1,001 complete pair-mass shells
containing 501,501 pairs. All ten bulk/renewal tests pass.
