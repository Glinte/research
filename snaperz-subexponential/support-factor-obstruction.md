# No nonconstant autonomous model of occupancy support

Let C_n be the Catalan states of width n, A their ordinary sweep, E_n
the erodible states, and D_n=E_n intersect {chi=eta=0}. Write

    s(x)_i = [x_i>0],
    ell(s) = length of the initial run of ones.

**Theorem.** Suppose a state representation retains only current support:

    pi(x)=phi(s(x)),                 pi(Ax)=F(pi(x)).            (1)

The encoding phi and update F may be arbitrary functions, may depend on
width, and need not be linear, polynomial, continuous, or finite-dimensional.
If (1) holds on E_n for n>=3, pi is constant. If it holds only on D_n,
the same conclusion holds for n>=5. The thresholds are sharp: E_2 and
D_4 admit nonconstant two-cycle factors. Every support-only invariant is
already constant on E_n for all n>=1, and on D_n for all n>=4.

The conclusions also apply to all of C_n, or to its joint-root-color
restriction, respectively: the smaller erodible domains used in the
proof realize every relevant support mask. No orbit-length growth or
complexity hypothesis is used.

Thus exact learned autonomous models and invariant searches cannot
discard all occupancy magnitudes on these domains. In particular such
a factor cannot decode the root marker, which is nonconstant on D_n.
The result is about the representation, not a running-time lower bound
for the canonical scalar count. It does not rule out static predictors,
approximate models, histories, occupancy-dependent encodings, or a model
required to work only on the canonical cycle. The proof uses several
erodible cycles and does not show that all witnesses are canonical.

The later [support-history theorem](support-history.md) gives a concrete
escape: O(n) consecutive masks recover the full state in polynomial work.
It also rules out an asymptotic improvement from compiling the complete
mask trajectory into an ordinary grammar. This does not exclude a
different arithmetic long-time rule on the recovered state.

The separate [histogram obstruction](histogram-obstruction.md) concerns
the opposite information loss: all magnitudes are retained but their
positions are forgotten. It bounds autonomous factors even on the
canonical cycle and gives explicit scalar-clock collisions. The two
representation classes are incomparable; the canonical conclusion there
does not extend this support theorem to a canonical-only domain.

## 1. Every support has an erodible completion with a controlled step

Take any nonempty binary mask s with s_1=1. If s is all ones, set
C(s)=1^n. Otherwise let ell=ell(s) and let g>=1 be the following zero-run
length. Complete the initial block 1^ell 0^g by

    (g+1, 1^(ell-1), 0^g) = A^(ell-1) R_(ell+g),            (2)

where R_j=(j,0^(j-1)). Complete each remaining block 10^(h-1) by R_h.
The result is Catalan, has width and mass n, and has support s.

The first block is erodible because it lies on a root cycle. Every later
block is appended as a root, so the
[root-append identity](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core)
proves that C(s) is erodible. This is a linear-time constructor; it does
not decide membership by following a possibly long erasure trajectory.

The head g+1>=2 supplies one unit through the first ell cells. Their
occupancies remain positive, and the first zero becomes positive. If
another cell follows, its gate has left input one and resets that next
cell to zero. Later gates leave that zero unchanged. Consequently

    ell(s(A C(s))) = ell(s)+1             if ell(s)<n.       (3)

Repeatedly complete the current mask, sweep once, and retain the new
mask. Equation (3) reaches all ones in exactly n-ell(s) transitions.
This is a path in the **support transition graph**. It resamples masses
between transitions and is not a trajectory of the physical system.
It supplies valid constraints on phi, not a fast-forward rule.

## 2. The same construction stays in both root colors

The [joint-color characterization](cubic-boolean-invariants.md) gives six
possible first-four occupancy patterns, with the indicated inequalities:

    (a>=4, 0, 0, 0)       (a>=3, 1, 0, 0)
    (a>=2, 1, 1, 0)       (a>=1, 1, 1, d>=1)
    (2, 0, c>=2, 0)       (1, b>=3, 0, 0).

Their support prefixes are exactly

    1000, 1100, 1110, 1111, 1010.                           (4)

For every mask with one of these prefixes, C(s) has both colors zero:

* Prefix 1000 has ell=1, g>=3 and head g+1>=4.
* Prefix 1100 has ell=2, g>=2 and head g+1>=3.
* Prefix 1110 has ell=3, g>=1 and head g+1>=2.
* Prefix 1111 has at least four leading ones. Its first four completed
  cells are (g+1,1,1,1), or all ones if there is no zero.
* Prefix 1010 has ell=g=1. The next root block has width h>=2, giving
  (2,0,h,0).

Hence the support image of D_n is exactly the five prefixes (4) followed
by arbitrary bits: 5*2^(n-4) masks. Both colors are A-invariant, so the
controlled path stays in this set. No membership assumption about an
arbitrary Catalan concatenation is needed; only root appending is used.

## 3. Invariants collapse, and factors reduce to one latent cycle

For an invariant phi(s(Ax))=phi(s(x)), each controlled path equates its
starting value with the all-one value. This proves the invariant claim
directly, including the small widths.

For (1), let Q be the finite image of pi on the chosen domain. A permutes
the domain: erodibility and the two colors are invariant. Every element
pi(x) has an F-preimage pi(A^-1 x), so F maps Q onto Q and is a permutation
of Q. Negative powers of F are therefore defined on Q, regardless of
the ambient target set or its dimension.

Put q=phi(1^n). The length of the controlled path gives

    F^(n-ell(s)) phi(s)=q,
    phi(s)=F^(ell(s)-n) q.                                  (5)

Thus every latent value lies on the same F-cycle and depends only on
the leading-run length. The remaining constraints collapse that cycle.

## 4. Coprime constraints force the cycle to be a fixed point

For any n>=m, define the erodible root concatenation

    w_m = 1^(m-1) || R_(n-m+1).

For m>=2 its leading run is m, and the first gate of A makes its second
cell zero. Thus ell(s(A w_m))=1. Substitution into (1) and (5) gives

    F^(1-n) q = F^(m+1-n) q,       hence F^m q=q.             (6)

On E_n with n>=3, use w_2 and w_3. Their coprime constraints F^2 q=q and
F^3 q=q force Fq=q. Equation (5) makes every value equal to q.

On D_n with n>=5, w_2=(1,n-1,0,0,...) has both colors zero, as does
w_5=(1,1,1,1,n-4,0,...). Use m=2 and m=5 in (6). Again Fq=q, so every
value is equal. This proof also covers n=5, when w_5 is all ones.

For E_2 the two states form a two-cycle. For D_4 the complete domain is
the six-cycle

    4000 -> 3100 -> 2110 -> 1111 -> 2020 -> 1300 -> 4000.

In both cases ell(s) modulo two toggles at every step and is nonconstant.
This verifies that the autonomous-factor thresholds cannot be lowered.
It does not contradict the invariant statement: the parity changes.

## 5. Implication for the current research directions

This rules out arbitrary functions of support as additional exact
invariants on the root domain, and even nonlinear autonomous latent
dynamics based only on that support. Increasing the capacity of such
a learned model cannot repair the missing information. Root support
alone recognizes the root, but cannot be evolved autonomously through
an informative exact factor.

A useful replacement must retain more information, change the domain,
or relax the autonomous exactness requirement. For counting, the saved
long scalar fibres remain a concrete test: a proposed occupancy or
history-based rule should compute their clocks with charged work and
an exact endpoint or aggregate counting interface. High one-step
accuracy does not supply that mechanism. The present proof establishes
no lower bound for a direct scalar clock predictor or for counting from n.

The constructor, forcing witnesses, and independent gate/erasure tests
are in `support_factor_obstruction.py` and
`test_support_factor_obstruction.py`.

## 6. Independent exhaustive audit and charged work

`support_factor_audit.py` writes
[`results/support-factor-obstruction.json`](results/support-factor-obstruction.json).
The saved audit checks every support mask through width twelve: 4095
completions, 4083 controlled edges, and the five-prefix characterization
of the joint-color promise. Independent literal erasure verification uses
28404 sweeps and 289547 gates; the one-step checks use another 4083
sweeps and 40896 gates. These verification costs are not part of the
linear-time constructor supplied by the closure proof.

Separately, it enumerates all 290511 Catalan states of widths one through
twelve, classifies erodibility, and builds the **actual** support graphs
of E_n and D_n. All are strongly connected. Their cycle-length gcds are
one except for E_2 and D_4, where they are two. This independently checks
the absence of informative autonomous factors, including arbitrary
nonlinear ones: a permutation factor of a strongly connected directed
graph is a cycle whose length divides every directed cycle length.
The proof above establishes the statement at all widths without this
enumeration.

At width twelve there are 46082 erodible states and 15182 joint-color
erodible states. Their graphs have respectively 2048 and 1280 masks.
The entire enumeration uses 290511 erasure-classification sweeps and
68630 separate ordinary sweeps for the support edges; all gate counts
are saved. No claim of cheap membership evaluation is made. Individual
joint-color forcing witnesses are also checked through width 1000 with
only one sweep per witness; their erodibility follows from root closure.

The six focused tests cover constructor membership, controlled paths,
joint-color preservation, coprime witnesses, both sharp exceptions,
and independent finite graph periods. Reproduce with:

```sh
python -m unittest test_support_factor_obstruction
python support_factor_audit.py results/support-factor-obstruction.json
```
