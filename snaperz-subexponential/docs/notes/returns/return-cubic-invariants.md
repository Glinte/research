# Cubic invariants after the sixteen-cell reduction

The exact feature search now acts directly on the certified return map

    F = P^31 A^435 E,       elapsed physical sweeps = input head + 466.

This removes the known sixteen-cell template before asking for more
invariants. The search does not find a useful new root restriction. At
residual widths 10 and 11, every invariant in the tested class is constant.
This is a finite exhaustion result, not an all-width theorem.

## Feature class and exact ranks

Use square-free polynomials of degree at most three over F_2 in the
indicators `[x_i=0]`, `[x_i=1]`, and `[x_i=2]`, at all positions. Products
of two distinct indicators at the same position vanish and are omitted.
Occupancies at least three form the baseline category.

Let E be the feature evaluation matrix over the entire Catalan domain and
D have rows `E(x) + E(F(x))`. The invariant **function** dimension is
`rank(E) - rank(D)`: coefficient nullity also includes zero functions.

| Residual width | Catalan states | Features | rank(E) | rank(D) | Invariant dimension |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 5 | 64 | 5 | 2 | 3 |
| 4 | 14 | 175 | 14 | 7 | 7 |
| 5 | 42 | 376 | 42 | 28 | 14 |
| 6 | 132 | 694 | 132 | 97 | 35 |
| 7 | 429 | 1156 | 374 | 352 | 22 |
| 8 | 1430 | 1789 | 775 | 772 | 3 |
| 9 | 4862 | 2620 | 1336 | 1333 | 3 |
| 10 | 16796 | 3676 | 2076 | 2075 | 1 |
| 11 | 58786 | 4984 | 3027 | 3026 | 1 |

At each of widths 8 and 9, the two nonconstant basis functions are
indicators of individual fixed points. At width 8 these points are
`(4,0,0,2,0,0,2,0)` and `(2,1,1,0,1,3,0,0)`; at width 9 they are
`(4,0,0,2,0,0,3,0,0)` and `(3,0,0,3,3,0,0,0,0)`.
Their common root fibers retain 1428/1430 and 4860/4862 states. The actual
root return cycles have only 2 and 8 states, respectively.

The old ordinary-sweep colors do not transfer to this map: at width 9,
chi changes on 1818 inputs and eta changes on 1598. The discovery is
therefore performed from the actual return-map equations, without
assuming those colors remain conserved.

## Construction, verification, and limits

The evaluator first constructs complete A and P cycle tables on C_m,
charging one ordinary and one tail sweep for every state. Those tables
answer the fixed power queries; exchange injections are charged separately.
This is exponential domain enumeration, not an efficient power oracle.
The result records table construction, gate evaluations, feature evaluations,
elimination XORs, and kernel extraction work.

Every table is checked to be a permutation. A separate literal evaluator
executes all 435 ordinary and 31 tail sweeps on every input through m=6
and on 17 evenly spaced inputs at each larger width. Independently,
the physical streaming counter at widths 19--27 agrees with the sum of
return clocks around each root cycle. Extracted functions are evaluated
on every input, checked against F, and reduced to an independent function
basis. The saved artifact contains their full coefficient expressions.

Run from this directory:

```sh
python return_cubic_invariants.py results/return-cubic-invariants.json
python -m unittest test_return_cubic_invariants
```

The absence claim covers only the stated feature class, field, and widths.
It says nothing about higher degree, other fields, or different coordinates.
In particular, a rank calculation over F_2 does not automatically exclude
rational invariants with these features. Increasing the model size is
justified only by a new structural hypothesis; these results supply no
counting shortcut and no asymptotic lower bound.
