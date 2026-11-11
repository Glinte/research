# Few shared dense clocks cannot describe a long canonical lap

**Result.** Low-dimensional rotation descriptions have a single-lap
obstruction, even with dense predicates, arbitrary real clock speeds, and
arbitrarily large moduli. The restriction is on the number of clocks and
their decoding boundaries, not on their periods. The proof uses the
established [support-history separation theorem](support-history.md).

Let H=2n-4 for n>=3, and H=1 for n=1,2. Suppose one primitive canonical
lap is covered by Q consecutive charts. Within a chart the complete
zero/nonzero mask is any fixed function of finitely many tests on clocks

    theta_j(t) = {alpha_j t + beta_j},       1<=j<=r.

Each test concerns just one clock and is constant between its finitely
many boundary points on the circle. Its accepted set can be dense, a
union of intervals, or include isolated points. Let e_j count the distinct
boundaries used on clock j, shared across all cells and tests. Boundary
values can be assigned arbitrarily. The decoder combining the test values
into a mask is unrestricted and is granted for free.

For one chart put

    C = product_j max(1, 2 H e_j).

Then its number of consecutive distinct canonical states is at most
H-1+C. In particular, if every chart has the same parameter bounds,

    p_n <= Q (H-1+C).                                      (1)

Different charts may use different clocks, phases, tests, and decoders.
More generally, sum H-1+C over the charts. No description of occupancy
magnitudes, primitive-period discovery procedure, or efficient decoder is
assumed. Empty boundary sets contribute one and can be removed.

For E=sum e_j and r nonconstant clocks, the arithmetic-geometric mean
inequality gives C<=(2HE/r)^r. Thus

    log p_n <= log Q + O(log(n+1) + r log(2+HE/r)).          (2)

For example, Q=exp(o(n)), E=poly(n), and r=o(n/log(n+1))
already imply p_n=exp(o(n)). Constant r and subexponential Q,E suffice
as well. Literal traversal would then give the complete pulse count in
subexponential time. A proof that canonical descriptions with these
parameters exist would suffice; their efficient synthesis is unnecessary
for that implication. No such existence theorem is established here.

## 1. Counting short histories in phase space

Fix one chart and consider starts of H-frame windows lying wholly inside
it. For each clock j, pull every boundary back through times
k=0,...,H-1. These are the points

    boundary - k alpha_j  (mod 1).

There are at most H e_j distinct points. Cutting a circle at b>0 points
gives b point strata and b open-arc strata. If b=0, it gives one stratum.
Every test at every one of the H times is constant on each stratum.
Consequently, the whole H-frame mask word is constant on each product
of clock strata. There are at most C such products.

Correlations between clocks, irrational speeds, and an arbitrary mask
decoder cannot increase this count: they only restrict which products
the actual phase line visits or merge products with the same word.

The support-history theorem says that equal H-frame forward mask words
on Snaperz trajectories imply equal starting states. In a primitive lap
the states are distinct. A chart of length T>=H therefore supplies
T-H+1 distinct words, so T-H+1<=C. For T<H the same bound is automatic.
Summing chart lengths proves (1). Overlapping covers can be cut into
consecutive pieces without introducing additional clocks or boundaries.

The argument uses only windows internal to the supplied first lap. It
does not extend the formulas periodically, assume they work beyond that
lap, or make queries at times of order p_n^2. This distinguishes it from
the [earlier binary-time theorem](binary-time-obstruction.md).

When rational clocks and explicit boundaries are supplied, replace H e_j
by the **exact number** b_j of distinct pulled-back points. Their union
costs O(H E) rational operations, with polynomial operand bit lengths.
The sharper capacity is product_j max(1,2 b_j); no orbit or common
clock period is enumerated. This remains only a necessary size filter.

## 2. An extension to shared-floor occupancy formulas

The same argument also covers affine trends and multiple floors. Suppose
every coordinate within a chart has the form

    x_i(t) = a_i t + b_i
             + sum_{j,l} c_(i,j,l) floor(alpha_j t + beta_(j,l)).

All coefficients may be real. The formula is only required to agree with
the integer Snaperz occupancies at the chart's sampled times. The r
distinct slopes alpha_j are shared; different coordinates may use
different subsets, coefficients, and offsets. Let k_j be the number of
distinct offsets modulo one used with slope j, across all coordinates.
Constant integer parts of offsets are absorbed into b_i.

Define

    F(N,d) = sum_{s=0}^{min(N,d)} 2^s binomial(N,s),
    C_floor = product_j max(1,2 H k_j) * F(n H,r+1).

Then the same chart-length conclusion holds with C_floor in place of C.
For K=sum k_j polynomial in n this gives

    log p_n <= log Q + O((r+1) log(n+1)).                  (3)

The constant in this O-bound may depend on the fixed polynomial bound
on K. Hence Q=exp(o(n)) and r=o(n/log(n+1)) again suffice for a
subexponential period. In particular, a fixed number of shared slopes
and subexponentially many offsets/charts cannot describe an
exponential-length canonical lap.

**Proof.** Put z_j={alpha_j t}. The identity

    floor(alpha_j(t+k)+beta)
      = alpha_j t - z_j + floor(z_j+k alpha_j+beta)

holds at every integer t,k. Partition each z_j circle at the H k_j
possible wrap points. Within one product stratum, the last floor in
this identity is constant, including on each point stratum. Every
x_i(t+k) is therefore an affine function of (t,z_1,...,z_r).
Its zero/nonzero predicate is determined by its sign. There are nH such
affine functions in dimension r+1.

An arrangement of N affine hyperplanes in dimension d has at most
F(N,d) sign patterns, counting faces of every dimension, including
boundary patterns. One elementary bound is to choose k independent
hyperplanes defining a face's affine hull and then a region of the
remaining N-k hyperplanes in dimension at most d-k. The region bound
sum_{j<=d-k} binomial(N-k,j) follows by inserting hyperplanes inductively.
Summing over k, and using

    binomial(N,k) binomial(N-k,j)
      = binomial(N,k+j) binomial(k+j,k),

gives F(N,d). Dependent or coincident hyperplanes only reduce the bound;
identically zero forms can be removed. Restricting to a phase stratum
and to the actual time/phase relation cannot add sign patterns.

Multiply by the number of phase strata and apply support separation as
in section 1. For the displayed asymptotic consequence, use
F(N,d)<=(1+2N)^d (d>=1), H=O(n), and K=poly(n).

This is different from the [single-floor theorem](modular-clock-obstruction.md),
which allows different slopes at different physical cells and gives the
stronger n+2 chart-length bound in that restricted format. The new result
allows multiple floors, coefficients of either sign, and affine drift,
but counts the total number of distinct shared slopes. It does **not**
extend the n+2 bound to two floors per cell.

## 3. Scope and the remaining escape

This closes a low-dimensional **interval-decoded rotation** approach,
including cases with large dense clocks outside the sparse-pulse mass
theorem. It does not close arbitrary dense time-bit descriptions.

For instance, at width n=2r the word

    x(t) = (2-bit_0(t),bit_0(t), ..., 2-bit_(r-1)(t),bit_(r-1)(t))

has 2^r distinct Catalan rows and mass n. Its support already determines
every bit. It uses r clocks, each with two interval boundaries. If it is
instead decoded from one phase t/2^r modulo one, the union of decoding
boundaries has 2^r points. Neither presentation meets the small-parameter
regime above. These rows are not asserted to be a Snaperz trajectory.

A short program extracting bits from a huge residue can hide those
exponentially many decoding boundaries. The theorem counts the boundaries,
not the source-code length of that program. Arbitrary arithmetic decoders,
nested floors, general ordered decision diagrams, and a growing number of
clock directions remain outside the result. Weighted section programs
are also outside it: H-frame separation concerns physical sweeps, and a
bound on the number of section states does not bound elapsed time.

No exponential growth of the actual canonical period is assumed or proved.
The result excludes the specified representations as a way to bypass a
non-subexponential lap with subexponential resources; it does not establish
an unconditional lower bound for the counting problem. ETH is not used.

## 4. Exact bounds and reproducible checks

[`dense_clock_obstruction.py`](dense_clock_obstruction.py) implements the
two conditional bounds and the optional exact rational pullback union.
The API labels successful capacity checks `not_excluded`, never accepted
or verified. A boundary-union work cap returns `inconclusive` without a
capacity. Formula evaluation uses no physical sweeps or common-period
enumeration. The bit cost is polynomial in the explicit input and output
integer lengths; the rational refinement additionally charges H E
boundary translations.

The [audit](results/dense-clock-obstruction.json) checks thirteen actual
canonical laps: widths 1--12 and 16. It verifies distinct cyclic support
windows and forms an interval description from the paid support word.
It also checks a general one-slope floor expansion of each coordinate
word. Both reference constructions consume the complete lap; their
726 discovery sweeps are charged, together with all scans, translations,
window entries, and floor evaluations. They establish implementation
controls, not a cheap canonical description constructor.

Reusing six previously verified periods with a source digest gives these
necessary one-clock parameters. Each chart in the last column has only
two circle boundaries, with arbitrary clock speed and decoder.

| Width | Reused period | Minimum boundaries for one chart | Minimum two-boundary charts |
| ---: | ---: | ---: | ---: |
| 16 | 466 | 8 | 4 |
| 28 | 7,520 | 72 | 30 |
| 35 | 201,661 | 1,528 | 613 |
| 50 | 439,822 | 2,291 | 919 |

These are necessary lower bounds, not descriptions attaining the counts.
The earlier single-floor chart theorem is stronger in its narrower model.
No new large canonical period is computed in this audit.

A clock with denominator 10^100+7 and two boundaries at width 64 has
248 distinct pulled-back boundaries for H=124. Its chart capacity is
619 states, so it cannot describe a proposed 2^64-frame primitive
canonical lap. That proposed horizon is hypothetical. The computation
uses 248 rational boundary translations, not a scan of either huge number.

The binary-counter controls use widths 8 through 256. The two smallest
are expanded and checked; the larger examples use the explicit binary
encoding proof. Both the many-clock and exponential-boundary one-clock
presentations survive the capacity bound. They are Catalan words, with
no Snaperz trajectory claim.

Six focused tests include rational clocks with negative speeds,
coincident boundaries, distinct values on point strata, multiple sample
points within each open arc, the signed floor pullback identity,
canonical support separation, the counterexample boundary accounting,
and work caps. The focused tests plus the support-history, binary-time,
single-floor, and sparse-pulse tests give **30 passing tests**. All seven
source/reference hashes in the saved audit match.

```sh
python3 dense_clock_audit.py results/dense-clock-obstruction.json
python3 -m unittest -q test_dense_clock_obstruction test_support_history \
  test_binary_time_obstruction test_modular_clock test_sparse_pulse_mass_obstruction
```
