# Omitting the first two cells collapses every exact autonomous suffix factor

**Theorem.** Let n>=2, and suppose a representation of every Catalan
state of width n has the form

    pi(x)=phi(x_2,...,x_(n-1)),       pi(Ax)=F(pi(x)).

Then pi is constant. The functions phi and F are arbitrary: the result
has no linearity, degree, dimension, continuity, or finite-precision
assumption. In particular, every conserved quantity determined by only
the final n-2 occupancies is constant on the full Catalan domain.

The threshold is sharp as an information statement. The final n-1
occupancies determine the missing head from the known total mass n, so
that projection is lossless and supports the full dynamics. Omitting
the first two cells hides at most n possibilities for their split,
only O(log n) bits, but no nonconstant exact autonomous factor of the
remaining suffix exists on the full domain.

This is a theorem about **all C_n**. Its completion pairs need not both
be erodible or have the same known root colors. The corresponding
all-width claim on the erodible joint-color domain is not proved here.
A separate elementary argument below covers the canonical cycle alone.
No counting-time or scalar-clock lower bound follows.

## 1. The suffix domain and its local sweep

Let T_k consist of nonnegative words z of length k whose every terminal
segment has mass at most its length. The empty word is T_0. There is a
bijection

    z in T_k  <->  (k+1-sum(z),z) in C_(k+1).

In particular, T_k is finite, has C_(k+1) elements, and sum(z)<=k.
The possible final n-2 coordinates of C_n are exactly T_(n-2).

Write A_k for the usual sweep applied just inside a length-k word.
It permutes T_k. One way to see this is to embed z by the displayed
bijection: each of the local gates acting strictly after its head
permutes the Catalan domain and leaves that head fixed.

The image Q=pi(C_n) is finite even when the ambient latent space is not.
Since A permutes C_n and pi intertwines A with F, every q in Q has an
F-preimage in Q. Therefore F restricts to a permutation of Q. In
particular, equality of two next latent values implies equality of
their current values. This injectivity is essential for autonomous
factors; an invariant uses F equal to the identity directly.

## 2. Explicit completions erase dependence on the first observed cell

Put k=n-2 and s=n-sum(z)>=2. The Catalan completion

    x=(1,s-1,z)

satisfies

    Ax=(s,0,A_k z).

The first gate clears the second cell, so the remaining suffix sweeps
independently. Hence

    F(phi(z))=phi(A_k z)                    for every z in T_k.  (1)

Now suppose k>=1 and sum(z)<=k-1, so s>=3 and z+e_0 belongs to T_k.
Consider the two valid Catalan inputs

    u=(s-1,1,z),           v=(1,s-2,z+e_0).

Their output suffixes are identical:

    Au=(s-2,1,A_k(z+e_0)),
    Av=(s-1,0,A_k(z+e_0)).

Thus F(phi(z))=F(phi(z+e_0)), and injectivity on Q gives

    phi(z)=phi(z+e_0).                                      (2)

For any fixed remaining suffix, incrementing its first coordinate from
zero to any allowed value uses only pairs covered by (2). Therefore
phi is independent of its first observed coordinate. This conclusion
does not come from a guessed formula or from a sampled neural output.

## 3. Independence propagates through the entire suffix

Suppose h on T_r satisfies

    F(h(w))=h(A_r w)

and is independent of w_0. Write h(a,y)=g(y), where y ranges over
T_(r-1). Taking a=0 shows

    F(g(y))=g(A_(r-1) y).                                  (3)

For sum(y)<=r-2, both (2,y) and (0,y+e_0) lie in T_r. Their
sweeps are

    A_r(2,y)=(1,A_(r-1)(y+e_0)),
    A_r(0,y+e_0)=(0,A_(r-1)(y+e_0)).

After the already-ignored first coordinate is discarded, these outputs
agree. Injectivity of F gives g(y)=g(y+e_0). As before, g is independent
of its first coordinate. Equation (3) retains the same intertwining
identity on a suffix shorter by one.

Starting with (1)--(2), repeat until T_0 remains. The representation is
constant, and its sole value is fixed by F. This proves the theorem for
every n; n=2 already has an empty observed suffix.

These completion comparisons are algebraic constraints between different
physical trajectories. They are not a way of advancing one trajectory
or computing a long return clock.

## 4. Canonical scope, domain control, and escapes

On the canonical cycle alone, the factor conclusion is even simpler:

    R_n=(n,0,0,...),       A R_n=(n-1,1,0,...)

have the same final n-2 coordinates. Their latent values coincide at
consecutive times, so that value is fixed by F. Every canonical phase
therefore has that same value. Adding conserved side information does
not repair this canonical alias, because that information agrees at all
phases of the cycle.

This canonical argument says nothing about other cycles. Conversely,
the full-domain proof above cannot simply be restricted to erodible
states. Its smallest separating control is z=(0,0), n=4:

    u=3100,       v=1210,
    Au=2110,      Av=1210.

The output suffixes both equal 10. But u is erodible and v lies on a
shielded cycle, so v is not in E_4. The proof's comparison really uses
the larger domain. The constructor tests explicitly retain this control.

The result permits representations retaining extra head information,
histories, a time or driver input, conditional representations, and
direct clock predictors without an autonomous update. A learned model
using all occupancies is not excluded. A nonconstant approximate suffix
score may still be useful for intuition; it is not a conserved quantity
or a closed exact latent state.

## 5. Independent checks

Five tests check the suffix domain and its permutation property,
Catalan validity and exact output equality of the forcing pairs,
the recursive identities, the one-cell-lossless control, and the
erodibility counterexample. The separate
[audit](results/suffix-factor-obstruction.json) verifies 16,795 forcing
pairs and the same number of recursive pairs through suffix width nine.
Those checks use 67,180 sweeps and 610,578 local gates.

It also constructs the complete projected graphs at physical widths
2 through 11, using 82,498 states/sweeps and 791,386 gates. Every graph
omitting two head cells is connected and has a self-loop. Each edge lies
on a projected physical cycle, so its connected components are strongly
connected. A permutation factor of a strongly connected graph is a
cycle; a self-loop forces that cycle to have length one. This provides
an independent finite check of the autonomous-factor conclusion.

The projection omitting just one cell has exactly as many observed
values as physical states and exactly as many components as physical
cycles, verifying the lossless control. The all-width result follows
from the preceding proof, not this finite graph computation.

```sh
python -m unittest test_suffix_factor_obstruction
python suffix_factor_obstruction.py results/suffix-factor-obstruction.json
```
