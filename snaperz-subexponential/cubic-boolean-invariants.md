# Exact cubic discovery recovers the known tower restriction

**Outcome.** Exact feature-space learning recovers a second conserved bit
with an explicit four-cell formula. Together with the existing color chi,
its root level set is exactly the already-known three-coordinate tower
restriction K_n. The new formula simplifies recognition of that domain;
it does not remove any additional states or improve the counting exponent.

The two bits admit an explicit 24x24 invertible matrix-product encoding
with conserved spectrum. Thus the spectral embedding approach passes a
stronger recovery control. It still supplies no new invariant information
inside K_n and no subexponential counter.

## 1. Feature search and finite exhaustion

For each width n, use all square-free monomials of degree at most three in
the one-cell indicators `[x_i=0]`, `[x_i=1]`, `[x_i=2]`, over F_2. Terms
never use two different indicators from the same position, since those
products vanish. This includes long-range interactions between arbitrary
positions, not only local windows. Occupancies at least three share the
baseline category; its indicator is one plus the other three indicators.

Let E be the feature-evaluation matrix over every x in C_n and let D have
rows `features(Ax)-features(x)`. The dimension of the represented invariant
**functions** is

    rank(E) - rank(D),

because ker(E) is contained in ker(D). Counting coefficient solutions
instead would wrongly include many zero functions caused by Catalan
constraints and redundant indicators. Bit-exact elimination gives:

| n | States | Features | rank(E) | rank(D) | Invariant functions |
| --- | ---: | ---: | ---: | ---: | ---: |
| 5 | 42 | 376 | 42 | 36 | 6 |
| 6 | 132 | 694 | 132 | 118 | 14 |
| 7 | 429 | 1,156 | 374 | 370 | 4 |
| 8 | 1,430 | 1,789 | 775 | 771 | 4 |
| 9 | 4,862 | 2,620 | 1,336 | 1,332 | 4 |
| 10 | 16,796 | 3,676 | 2,076 | 2,072 | 4 |
| 11 | 58,786 | 4,984 | 3,027 | 3,023 | 4 |

At every listed width from 7 through 11 the whole space is

    span_F2 {1, chi, eta, chi*(1-eta)}.

The [saved normal forms](results/cubic-boolean-invariants.json) express all
four as degree-at-most-three functions on Catalan states, and their value
vectors have rank four. Thus the rank comparison exhausts this feature
class at those widths. It does **not** prove the same exhaustion for all n.
At widths 5 and 6 the feature evaluations span every function, explaining
why those small cases expose more cycle-specific invariants.

The first extraction at n=9 produced terms involving the final two cells.
Catalan constraints imply `x_(n-1)<=1` and
`x_(n-2)+x_(n-1)<=2`; these simplify the apparent terminal dependence to
tautologies. What remains is the four-cell formula below. This illustrates
why an algebraic interpretation is needed after feature fitting.

## 2. The uniform conserved bit

For x=(a,b,c,d,...) in C_n, n>=4, define

    eta(x) = 0 if (c=1 and b>0) or (d=0 and (b=0 or c=0));
             1 otherwise.

The two conditions on the first line are disjoint. Equivalently, over F_2,
writing Z_i=[x_i=0], O_i=[x_i=1],

    eta = 1 + O_2 + Z_1 O_2 + Z_1 Z_3 + Z_2 Z_3 + Z_1 Z_2 Z_3.

**Invariant certificate.** Eta depends on the output fourth cell only
through whether it is zero. A gate's left output is zero exactly when its
left input is zero, regardless of the right input. Therefore the fifth
input cannot affect eta(Ax); at width four the missing final gate gives
the same zero/nonzero test.

For the first four inputs, the five categories `0,1,2,3,>=4` determine all
zero/one tests used before and after the first three gates. Replacing an
entry at least four by four also preserves the four prefix-admissibility
conditions, since those require sums only up to four. The finite certificate
checks all 460 admissible category tuples, using representative four for
the last category and arbitrary fifth input replaced by zero. In every
case eta(Ax)=eta(x). The category argument makes this a uniform proof for
all lengths and occupancies, rather than extrapolation from C_11.

The same table verifies the cubic normal forms for chi and chi*(1-eta).
Tests also expand the >=4 category to 7 and 1000 and vary the right neighbor
as implementation checks; the proof does not depend on those samples.

## 3. The common root level set is already known

Both bits vanish at R_n. Their common zero set consists of the following
six disjoint prefix patterns, with an arbitrary admissible remaining tail:

    (a>=4, 0,    0,    0)
    (a>=3, 1,    0,    0)
    (a>=2, 1,    1,    0)
    (a>=1, 1,    1,    d>=1)
    (2,    0,    c>=2, 0)
    (1,    b>=3, 0,    0).

The fourth family is in bijection with C_(n-2) states whose second cell
is positive: delete the two middle ones. It has size
`C_(n-2)-C_(n-3)`. Each other family is in bijection with C_(n-3), by
deleting the three fixed cells and subtracting the appropriate surplus
from the retained head. Their total is therefore

    C_(n-2) + 4 C_(n-3).

To identify the set, recall the existing tower construction

    Y_n = B^2(C_(n-3)) union C B(C_(n-3)),
    K_n = {D(y,t): y in Y_n, 0<=t<=y_0}.

Its base points D(y,0)=B(y) have the first or fifth pattern above, so both
conserved bits vanish there. Invariance places their whole towers inside
the common zero set. The already-proved formula for |K_n| is the same
cardinality, hence these finite sets are equal for every n>=4.

The [independent tower decoder](canonical_tower_restriction.py) agrees on
all Catalan states through n=9. This also recovers the initial restriction
to 300 states at n=8 in the older selective-window experiment. It must not
be advertised as a new restriction or a deeper return reduction.

For a valid Catalan input, the formula gives a constant-number-of-coordinates
membership test for K_n;
the full tower coordinates still carry more information. At n=6 the
common zero set has 34 states, while the root period is 14. Its asymptotic
fraction is 1/8 of C_n, so it remains exponential and contains other cycles.

## 4. A joint spectral representation

Eta can also be written as the sum of three mutually exclusive products:

    [b=0][d>0] + [b>0][c=0][d>0] + [b>0][c>=2].

Apply the [4x4 spectral block](spectral-matrix-embeddings.md#2-a-spectral-encoding-of-the-known-color)
to these triples, scaling their first factors by two. The three blocks
contribute characteristic polynomial `F^2(F-2 eta lambda^3)`, where
F=(lambda-1)^4. Their factors read positions 1,2,3 and close at the last
cell, exactly as the chi construction reads positions 0,1,2.

Combine these blocks with the three chi blocks. The resulting invertible
24x24 ordered product Q(x) has

    trace(Q(x)) = 24 + chi(x) + 2 eta(x),
    det(lambda I-Q(x)) = F^4 (F-chi lambda^3)(F-2 eta lambda^3).

Over the rationals the four joint colors have distinct traces, and the
root spectral level set is exactly K_n. The factorization supplies an
explicit construction from one-cell predicates; no orbit labels are stored
in the factors. It is a positive test of the representation language, not
a fast iterator or an additional invariant on the reduced root domain.

## 5. Next target and reproduction

The full-domain cubic search has recovered established structure. The next
invariant search should operate on the already-certified 16-zero return
map F_(31,435), where an invariant beyond the known reductions could matter.
Keep exact checks on complete small domains and on canonical samples, and
require a new invariant to support counting or further return composition.
Increasing polynomial degree on the original domain without that accounting
would risk repeatedly rediscovering the existing tower hierarchy.

```sh
python -m unittest test_cubic_boolean_invariants -v
python cubic_boolean_invariants.py results/cubic-boolean-invariants.json
```

The rank and kernel-discovery ledgers record enumerated states, literal
sweeps and gates, feature evaluations, and the respective elimination work.
The category proof and independent tower comparisons report their checked
inputs separately. These experiments enumerate exponential domains; they
are discovery/verification work, not a fast counting constructor. The
original subexponential counting goal remains open.
