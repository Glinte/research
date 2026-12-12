# A renewal forest for subcritical stationary Snaperz

Under the [stationary geometric bulk law](bulk-stationary-law.md), put

    Pr(X_i=k)=(1-q)q^k,  rho=q/(1-q),  z=q(1-q).

**Theorem.** If `0<=q<1/2`, there is a translation-equivariant partition
of the whole integer line into finite Catalan words, each followed by
one permanent separator zero. Its separator set is invariant under
both Snaperz directions. Every finite window therefore has a periodic
time history almost surely, although the whole infinite configuration
need not have a common period.

The partition extends the existing deterministic
[deficient-forest decomposition](reset-coupling.md) to an unconditioned
stationary bulk law. The important new distinction is between a block
sampled at a separator and the block containing a typical spatial cell.
The latter is size-biased and has an explicit exact sampler.

The [bulk entropy extension](bulk-entropy.md) removes independence from
the pathwise decomposition and zero-entropy conclusion: joint stationarity,
spatial ergodicity, and finite mean density below one suffice. It also
constructs correlated mixing laws with positive temporal entropy at every
density above one. At critical density the geometric product law has
[zero entropy](critical-records.md), while a correlated
[mixing law](height-three-shift.md) has positive entropy. The
supercritical geometric case remains open.

## 1. Descending records give the partition

Set `S_0=0` and `S_(i+1)-S_i=X_i-1` for every integer i. For `rho<1`,
the strong law gives `S_i -> +infinity` as `i -> -infinity` and
`S_i -> -infinity` as `i -> +infinity`. The strict descending records
of this two-sided walk exist in both directions. A record step is
necessarily -1, hence has occupancy zero.

Between two successive record steps the occupancies form `x||0`, where
x is Catalan: the walk stays above its previous record level until
the final step, and immediately before that step has returned to the
same level. Every coordinate belongs to one finite such interval.
The record definition is unchanged by shifting the spatial origin.

For every Catalan phase, the terminal occupancy is at most one. Its
gate against an extra zero is idle, and the gate from that zero to
the next block is idle. Thus each block evolves independently by its
finite permutation. It remains Catalan, so the record locations stay
exactly the same under I and its almost-sure forward inverse.

For finitely many observed cells, only finitely many finite blocks
are involved. The least common multiple of their periods is a period
of the joint observed history. This is local periodicity, not an
assertion that the infinite configuration lies on a finite orbit.

For `0<q<1/2` the time evolution is not ergodic under its stationary
product law: the invariant event that zero is a record separator has
probability lambda strictly between zero and one. Spatial independence
therefore must not be confused with temporal ergodicity.

## 2. The law at a separator is a Galton--Watson tree

Condition on a record separator at the preceding cell. This event
depends on that cell and its past; future occupancies remain i.i.d.
The next interval ends at the first descent by one. Consequently a
specified Catalan state x of width m has block probability

    P_sep(x)=(1-q)^(m+1) q^m=(1-q)z^m.               (1)

Successive blocks are independent by the independent increments at
these successive stopping times. Since `C(z)=1/(1-q)` for `q<1/2`,
(1) sums to one. Its mean length including the separator is

    E_sep(M+1)=(1-q)/(1-2q)=1/(1-rho).               (2)

Equivalently, x||0 is the preorder offspring sequence of a plane
Galton--Watson tree with geometric offspring of mean rho. Reading
offspring minus one until its first hit of -1 is the usual
[Lukasiewicz coding of Galton--Watson forests](https://igor-kortchemski.perso.math.cnrs.fr/articles/GWleaves.pdf).
This identifies the random trees underlying the partition; it does
not identify the Snaperz permutation with a standard tree operator.

The spatial density of these certified separators is

    lambda=1/E_sep(M+1)=(1-2q)/(1-q)=1-rho.           (3)

Some blocks can contain further permanently zero cells. Equation (3)
counts the record separators, not all cells whose histories are zero.

## 3. The block at a typical cell is size-biased

Let x be the block containing spatial coordinate zero and let j be
the offset of that cell in x||0, including `j=m` for its separator.
The stationary renewal formula gives the exact joint probability

    P_cell(x,j)=lambda P_sep(x)=(1-2q)z^m,
    x in C_m,  0<=j<=m.                              (4)

Indeed a given block occurs at density lambda times its probability
at a separator, and has exactly one cell at each of its offsets.
Summing (4) over x and j gives

    Pr_cell(M=m)=(1-2q)(m+1)C_m z^m
                =(1-2q) binom(2m,m) z^m.             (5)

The central-binomial generating function normalizes (5), since
`sqrt(1-4z)=1-2q`. Differentiating it yields

    E_cell M=2q(1-q)/(1-2q)^2,                       (6)
    E_sep M=q/(1-2q).

For example q=49/100 has mean block width 24.5 at a separator but
1249.5 at a typical cell. Sampling the two ensembles interchangeably
would substantially change the trajectory examples near density one.
Conditional on M, x is uniform Catalan and j is uniform on 0,...,M.
Neither distribution is a uniform sample of canonical phases.

A simple all-width tail bound, useful for finite audits, is

    Pr_cell(M>K) <= min(1,
        (1-2q)(4z)^(K+1)/(1-4z)).                    (7)

It follows just from `binom(2m,m)<=4^m`. No finite cutoff is used by
the exact sampler below.

## 4. Exact sampling without enumerating shapes

The marked vertex has a spine from the tree root. Sample its depth
D with `Pr(D=d)=(1-rho)rho^d`. At each of its d strict ancestors:

1. Sample offspring K from the size-biased geometric law
   `Pr(K=k)=k(1-q)^2 q^(k-1)`, k>=1.
2. Choose the next spine child uniformly among those k children.
3. Give every other child an ordinary independent geometric-offspring
   Galton--Watson tree.

At the marked vertex and its descendants, use ordinary offspring.
An exact way to sample the size-biased K is `1+Geom(q)+Geom(q)`.
The implementation uses an explicit stack, rational Bernoulli draws,
and rejection for uniform bounded integers; it does not use floating
point inverse distribution functions.

For a specified marked tree with marked depth d, the probability is

    (1-rho)rho^d
      product_spine (k p_k/rho)(1/k) product_others p_k
    = (1-rho) product_all_vertices p_k
    = (1-2q)z^m.

This proves exactly (4). Subcritical offspring and a finite spine
give almost-sure termination. Its expected generated vertex count is
`1+2q(1-q)/(1-2q)^2`. At fixed rational q<1/2 its expected coordinate
and random-bit work are finite and proportional to that count, with
constants depending on q and the denominator used for Bernoulli draws.
The sampler includes large blocks with their correct probabilities.

This is a generative construction of a typical cell's finite component.
It is not a finite-read algorithm certifying record separators in an
arbitrary externally supplied infinite line: the record definition
compares the entire past. Once the block and offset are supplied, its
whole local history is given by the ordinary finite Snaperz dynamics.
Computing that block's period may still be expensive.

## 5. Where this decomposition stops

There is no translation-invariant partition of an i.i.d. geometric
line at `q>=1/2` into finite Catalan-plus-zero blocks. Here a partition
is required to cover every cell by such finite intervals.

To prove this, any stationary nonempty set of interval endpoints has
strictly positive intensity lambda: if the probability of an endpoint
at zero were zero, the countable union over sites would give no
endpoints anywhere. A stationary partition into finite intervals has
mean interval length `1/lambda` at an endpoint. Each interval contains
exactly one less unit of mass than its length. Summing this identity
per unit spatial length (or by the stationary mass-transport identity)
forces `rho=1-lambda<1`, contradicting `q>=1/2`.

This rules out that particular stationary finite-block representation
at and above density one. It does not prove nonperiodicity or positive
entropy there. The geometric product law remains invariant at every
q<1, and its mean mass flux remains zero. The critical system and its
relation to long finite canonical cycles are open questions here.

## Verification and research use

The tests verify the full marked-tree probability product on every
pointed Catalan state through width seven at three rational parameters,
check the exact degree enumerator through width nine, and validate
sampled shapes and marked depths including q=49/100. Independent
forward and inverse gates check separator autonomy on all small block
pairs. The all-width renewal statement follows from the record and
mass-balance arguments, rather than an extrapolated simulation.

The saved [audit](results/bulk-stationary-law.json) extends the exact
marked-tree checks to 52,731 certificates through width eight, involving
455,157 vertex probability factors. Degree enumeration through width ten
checks 250,952 marked vertices. It also generates 2,200 uncapped samples:
1,000 each at q=1/4 and 2/5, and 200 at q=49/100. Their largest widths
are 29, 115, and 9,425, respectively. All generated shapes and marked
depths pass; 384 local histories are checked against independent finite
gate cones and forward sweeps. No sampled block is dropped for being
large. Generator work, independent reference work, and source hashes
are recorded separately. All ten bulk/renewal tests pass.

This yields another exact source of trajectory examples for conjecture
discovery. It also explains why random bulk behavior below density one
can look simple: every observation is confined to finite independent
cycles. The finite canonical system has total mass equal to width;
the above subcritical separator argument does not cover it. No faster
canonical counter follows from this detour.
