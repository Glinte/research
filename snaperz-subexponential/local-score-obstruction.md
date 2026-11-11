# Robust membership scores need extensive interactions or global features

**Theorem.** Let n=2m>=6 and r=m-2. A score formed by summing arbitrary
real functions of at most k augmented cells cannot satisfy the
[robust canonical certificate](robust-root-isolation.md) unless

    2^-r sum_(j=k+1)^r binom(r,j) <= 1/16.                 (1)

An augmented cell is (x_i, sum_(j<i) x_j); positions may be arbitrarily
distant, and functions, coefficients, and their number are unrestricted.
In particular k<=floor(r/2) is impossible. Consequently k=o(n) cannot
work uniformly, even with an unrestricted clock potential.

The obstruction already lies inside the erodible domain with both known
three- and four-cell root colors zero. It excludes **additive local
score architectures**, including sublinear interaction order, rather
than all compact scores. A small automaton for a global sector filter
escapes the proof. There is no lower bound here on arbitrary weighted
automata, threshold classifiers, or general counting algorithms.

## 1. A cube with exactly one canonical vertex

For b in {0,1}^r, form x(b) by beginning with four ones, followed by
r independently chosen pairs:

    P_0=(1,1),       P_1=(2,0),
    x(b)=(1,1,1,1) || P_(b_1) || ... || P_(b_r).       (2)

Every state is Catalan, since each pair is Catalan with mass two.
Each is a concatenation of roots R_1 and R_2. The proved
[root-append identity](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core)
c(u||R_j)=c(u) makes every such state erodible. This uses root suffixes,
not an assumed closure under arbitrary erodible concatenation. Their
first four occupancies are identical to the all-one canonical state,
so both known prefix colors are zero.

The canonical indicator on this cube is exactly

    f(x(b)) = [b=0^r].                                  (3)

To prove this, use the alternating sectors at even width. Call a pair
good if it has the form (0,2a) or (2a+1,2b+1), with a,b>=0. Define

* S0: every aligned pair (x_0,x_1), (x_2,x_3), ... is good;
* S1: x_0 is positive even, x_(n-1)=0, and the intervening
  staggered pairs (x_1,x_2), (x_3,x_4), ... are good.

One sweep exchanges S0 and S1. The root belongs to S1, so every
canonical state belongs to their union. In (2), the first occupancy is
one, excluding S1. An aligned P_1=(2,0) is not good, so S0 contains
only the all-zero vertex. That vertex is 1^n=A^(n-1)R and is canonical.

For completeness, the sector preservation has a local proof. Let c be
an even carry and (a,b) a good pair. Applying the two gates to (c,a,b)
produces a good output pair (u,v) and another even carry d:

| Case | (u,v) | d |
| --- | --- | --- |
| c=0, a=0 | (0,0) | b |
| c=0, a=1 | (0,b+1) | 0 |
| c=0, a>=3 odd | (0,a-1) | b+1 |
| c>=2 even, a=0 | (c-1,b+1) | 0 |
| c>=2 even, a odd | (c-1,a) | b+1 |

Starting in S0, the first gate emits a positive even head and leaves
an even carry. Apply the table to the remaining good pairs. The final
carry is even and, by Catalan preservation, at most one, hence zero.
Starting in S1, apply the table from its even head through the good
staggered pairs. The final gate against zero emits either (0,0) or
(c-1,1), both good. This proves both directions without enumerating a
canonical cycle.

## 2. Local augmented features restrict to low-degree polynomials

Within pair number j, counted from zero in the complete state,

    z_(2j)   = (1+b_j, 2j),
    z_(2j+1) = (1-b_j, 2j+1+b_j),                       (4)

where the first two bits are fixed to zero. In particular, prefix mass
does not introduce dependence on other bits: every preceding pair has
the fixed mass two. A function of k augmented cells therefore depends
on at most k free bits. Every function on those Boolean bits has a
multilinear polynomial of degree at most k. Arbitrary sums retain that
degree bound.

Adding any function of width, total mass, erasure core, or the two known
prefix colors does not help: those quantities are constant on (2).
Arbitrary new global features need not be constant and are outside the
excluded class.

## 3. An exact total-error lower bound

For T subset {1,...,r}, let chi_T(b)=(-1)^(sum_(i in T) b_i).
These characters are orthogonal under the uniform cube average. The
singleton indicator delta_0 has coefficient 2^-r on every character.
A degree-k polynomial has no characters with |T|>k. Orthogonal
projection therefore gives, for every score in the excluded class,

    sum_(x in C_n) (s(x)-f(x))^2
      >= sum_b (s(x(b))-delta_0(b))^2
      >= 2^-r sum_(j=k+1)^r binom(r,j).                 (5)

This is a bound on the **unnormalized** squared error. The final lower
bound is sharp on the cube, attained by the truncated character sum.
Sharpness on this restriction supplies no global canonical score.
The first inequality also holds if its domain is restricted to erodible
states with the two known colors zero, since it still contains the cube.

For k<=floor(r/2), the last expression is at least 1/4. At odd r the
central binomial tail is 1/2. At even r>=2 it is
(1-2^-r binom(r,r/2))/2>=1/4; the central probability is at most 1/2,
as follows from its decreasing ratio at successive even r. The case
r=1 is immediate. More generally, if k=o(r), the lower bound tends to
one, because sum_(j<=k) binom(r,j)=2^o(r).

The robust certificate implies f=[s>1/2] is canonical and

    sum_(x in C_n) (s(x)-f(x))^2 <= (16/9)B <= 1/16.

Combining this with (5) proves (1). The clock is unrestricted throughout.
Increasing the number of local features, learning different coefficients,
or fitting the clock more accurately cannot overcome this obstruction.

For a polynomial of degree d in features each inspecting at most k
augmented cells, the same argument uses interaction order at most dk.
It yields a necessary lower bound on that product. It does not cover an
arbitrary nonlinear decoder of the feature vector.

## 4. The escape is a countable global feature

The indicator of S0 union S1 agrees with delta_0 on (2). It can be
represented by a 21-state binary weighted automaton, independently of n:
remember the current occupancy category (zero, odd, positive even) and
which half of a good pair is expected. Separate initial/final conditions
recognize the aligned and staggered sectors; they are disjoint on the
Catalan domain. The implementation supplies this model explicitly.

This is an inexpensive counterexample to extending (5) to all compact
automata. Multiplying compatible local tests, or putting a global filter
inside a single score feature, can also escape the additive class. Such
features must still support efficient exact moments and correlations.
The sector indicator accepts foreign cycles in general and is not a
uniform canonical-membership construction.

The next constructive target is therefore a small number of global,
countable score features, followed by exact clock elimination. Raw sums
of sublinear-scope occupancy or prefix-mass features cannot satisfy the
current robust certificate on all widths.

The complementary [invariant-score counter](invariant-score-counting.md)
keeps exact invariance and root normalization, drops Booleanity, and
floors second moments when J<1. The cube also excludes sublinear local
interaction order there. Normalization gives the stronger bound
J>=2^r/(sum_(j<=k) binom(r,j))-1, which grows as 2^(n/2-o(n)) when
k=o(n). This uses the fixed value at the canonical vertex; it is not
an unsupported transfer of the earlier Booleanity budget.

## 5. Reproduction

[local_score_obstruction.py](local_score_obstruction.py) constructs the
cube, computes the exact binomial-tail obstruction in polynomial work,
evaluates its optimal restricted approximation, and supplies the global
sector automaton. Literal verification and the saved audit accompany
the construction. No large canonical orbit is an input to the theorem
or its binomial-tail calculator.

The [audit](results/local-score-obstruction.json) checks the sector
automaton on all 6,917 Catalan states through width nine and 1,406 cube
vertices against explicitly paid complete canonical cycles. Literal
erasure checks through width sixteen use 2,709 sweeps. Forty-four
restricted projection problems attain the stated bound and satisfy
all their normal equations, including nonsymmetric character directions.

| Width n | Free bits r | Minimum interaction order not excluded by (1) |
| ---: | ---: | ---: |
| 16 | 6 | 5 |
| 32 | 14 | 10 |
| 64 | 30 | 19 |
| 128 | 62 | 37 |
| 256 | 126 | 72 |
| 1024 | 510 | 272 |
| 10000 | 4998 | 2553 |

These are necessary bounds, not successful model constructions. The
large-width calculations use exact binomial sums and no orbit sweeps.
At equality in (1), this squared-error argument is inconclusive.

The uniform sector model and unary-clock synthesis certify p_4=6,
v_4=1 with J=10/17 and no orbit-derived features or training labels.
At width six the same clock family fails, and the sector itself already
contains ten foreign states. Exact aggregation through width 64 checks
Booleanity and invariance of this global feature; it does not certify
canonical membership there.

```sh
python local_score_audit.py results/local-score-obstruction.json
python -m unittest test_local_score_obstruction test_robust_root_isolation test_amplified_potential test_approximate_potential test_potential_counter test_algebraic_membership test_binary_power_rank
```

All 51 focused tests pass. Resource caps raise an inconclusive exception;
they never produce a certificate or an exclusion.
