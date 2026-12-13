# A clock invariant excludes every straight-line A/P/E return program

**Result.** The physical first return to the five-zero section cannot be
represented on all reduced Catalan inputs by any straight-line word in
A, P, E and their inverses with their natural signed clocks. The same
holds for the seventeen-zero section. There is no bound on word length,
integer exponents, nesting of composition, or binary powering. The word
may even be chosen separately at each width: both failures already occur
at reduced dimension four.

The witness is a total-clock congruence, so it survives arbitrary
bijective coordinate changes and changes of time origin by a state
potential. It also survives adding any number of arbitrary zero-clock
permutations as new primitives. This rules out repairing the current
weighted operator language merely by adding more exchanges or signed
cancellations, even with a perfect endpoint search.

The result concerns these specified all-input return maps and their
physical clocks. It does not exclude endpoint-only words, independent
clock formulas, input-dependent program choices, different sections,
or a program valid only on the canonical root orbit. It is not a lower
bound for the original pulse count.

## 1. Total clock is a group homomorphism

On a finite domain X, write a weighted bijection as (f,c), with f a
permutation and c:X->Z its signed clock. Executing (f,c) then (g,d) gives

    (g o f, c + d o f).

Define T(f,c)=sum_(x in X) c(x). Since f permutes X,

    T((g,d)(f,c)) = T(f,c)+T(g,d),
    T((f,c)^-1) = -T(f,c).

It follows that every composition/inversion/integer-power circuit has
total clock in the integer span of the primitive totals, regardless of
the expanded word's size. This includes shared subprograms and nested
binary exponentiation; no syntactic size assumption is used.

For X=C_m, write N_m=|C_m| and H_m=sum_x head(x). The natural clocks in
[boundary-word induction](../../../boundary-word-induction.md) give

    T(A)=T(P)=N_m,       T(E)=H_m.

Here E^-1 has clock minus the recovered preimage head, as required for
the weighted inverse. The full sweep tower partitions C_(m+1) into
columns of size head(x)+1, proving

    H_m=C_(m+1)-C_m = (3m/(m+2)) C_m.

Consequently every A/P/E program satisfies

    T(W)=u N_m + v H_m,
    T(W) is divisible by g_m=gcd(N_m,H_m)
                              = C_m gcd(m+2,6)/(m+2),

where u is the total signed A/P exponent and v is the total signed
exchange exponent. These formulas allow arbitrarily large exponents.

### Coordinate changes and potentials do not help

A weighted conjugacy has total T(K^-1 W K)=T(W). More generally,
replacing c(x) by c(x)+b(x)-b(f(x)) leaves its total unchanged, since
the potential terms sum to zero. This holds even for an arbitrary
real-valued potential. An arbitrary additional zero-clock permutation
also has zero total and cannot enlarge the clock lattice.

Thus the obstruction is stronger than failure of one normal form or
the current primitive boundary compiler. It grants arbitrary endpoint
coordinate permutations for free.

## 2. Literal physical witnesses at reduced width four

For R>=1, normalize the R-zero section by

    D_R(a,z) = (a+R, 0^R, A_tail^(-(R-1)) z).

Let F_R be the physical first return to this section, expressed in its
reduced coordinates, and let w_R be the number of original sweeps taken.
The section is in bijection with C_m, and first return is a permutation
of it. At m=4 there are fourteen inputs and H_4=28, so every permitted
straight-line program has total clock divisible by fourteen.

The [literal checker](../../../return_clock_lattice.py) starts from each D_R(x),
executes the original physical sweep, checks the section after every
sweep, and normalizes the first endpoint. Independently, the certified
F_(7,5) and F_(31,435) families compute the same returns. All endpoints
and all durations agree.

| Reduced input | Five-zero duration | Seventeen-zero duration |
| --- | ---: | ---: |
| (1,1,1,1) | 40 | 468 |
| (1,1,2,0) | 80 | 935 |
| (1,2,0,1) | 14 | 1871 |
| (1,2,1,0) | 14 | 935 |
| (1,3,0,0) | 27 | 468 |
| (2,0,1,1) | 56 | 936 |
| (2,0,2,0) | 41 | 936 |
| (2,1,0,1) | 29 | 2806 |
| (2,1,1,0) | 56 | 1403 |
| (2,2,0,0) | 15 | 469 |
| (3,0,0,1) | 31 | 2342 |
| (3,0,1,0) | 29 | 470 |
| (3,1,0,0) | 31 | 470 |
| (4,0,0,0) | 31 | 938 |
| **Sum** | **494** | **15447** |

But 494 is 4 modulo 14, and 15447 is 5 modulo 14. Neither weighted
return belongs to the generated group. The five-zero witness is at
physical width nine; the seventeen-zero witness is at physical width
twenty-one. No extrapolation to larger states or word lengths is involved:
the invariant excludes every finite program at each of those widths.

The checker also verifies that the fourteen target endpoints form the
whole reduced domain. It explicitly checks disjointness of all physical
return towers in these two witnesses. Their total durations are the
sizes of the unions of physical cycles that meet their sections: 494
and 15447, respectively. These are not claimed to be canonical root
periods; the sums include returns from every section state.

### A second obstruction to one width-uniform word

For R=5 the total clocks at m=1,2,3 are 14,55,167. A word uniform in
width would have fixed integers u,v satisfying

    u+v=14,    2u+3v=55,

so u=-13 and v=27. At m=3 it would have total 5u+9v=178, contrary to
167. The dimension-four congruence is stronger because it does not even
require the same word at different widths.

## 3. The lattice is exact when zero-clock permutations are free

In the enriched language granting all zero-clock permutations, this
total-clock condition is also sufficient for an arbitrary integer clock
function on a fixed domain C_m. This is a characterization of the
enriched algebra, not an efficient constructor.

First E followed by a zero-clock copy of its inverse produces the pure
clock (id,head). A followed by a zero-clock copy of its inverse produces
(id,1). For m>=2 the domain contains states with heads one and two.
Permute their locations to any two chosen domain indices i,j, then
subtract the clock obtained by interchanging those indices. The result
is a pure clock equal to one at i, minus one at j, and zero elsewhere.
These clocks generate every zero-sum integer function.

If c has total in g_m Z, Bezout's identity supplies integers u,v with
sum c=u N_m+v H_m. Subtract the pure clock u+v head from c; its remaining
sum is zero and is generated as above. Finally attach any desired
zero-clock endpoint permutation. At m=1 the constant clock already
generates every integer clock. Thus no further endpoint ingenuity can
repair the two failed congruences, even in this larger algebra.

The proof may use an explicit domain catalogue and arbitrary permutations
of it. It is not offered as a subexponential construction.

## 4. An unrestricted integer-polynomial head clock still fails at R=17

At m=4 the head multiplicities at values 1,2,3,4 are respectively

    5, 5, 3, 1.

There are eight states with odd head and six with even head. For any
integer-coefficient polynomial f, its value modulo two depends only on
the head modulo two. Therefore sum_x f(head(x)) is even.

The total-clock homomorphism now shows that the seventeen-zero return
cannot be composed even from primitives whose clocks are arbitrary
integer-coefficient polynomials of their current head. The degree is
unbounded, the polynomials may differ between primitives, endpoints may
be arbitrary permutations, and inversion and powering remain allowed.
Its total 15447 is odd.

This does not cover joint polynomials of several independently sampled
heads, arbitrary integer-valued rational polynomials, or conditional
clocks. For example floor(head/4) is one only at the unique head-four
state and has total one. The rational polynomial binom(head-1,3) has
the same values on this domain. Either is an algebraic escape from the
congruence if admitted as an independent pure-clock primitive. Neither
has been shown to provide the physical elapsed time or a fast counter.

## 5. Consequence for the next constructor

Stop searching for a universally valid further return solely inside
the natural-clock A/P/E group, including arbitrarily long signed words
and deeply nested powers. The known 2/3/4/8/16-coordinate families pass
the invariant; the new witnesses show that the desired next returns
need a richer weighted language.

A surviving approach must provide a new independently justified clock
primitive, use input-dependent control, choose another section, or
exploit a canonical-only restriction with its own proof. Allowing an
independent elapsed-time expression was already necessary for fitted
endpoint shortcuts; the present result proves that necessity for the
entire all-input straight-line language at these two sections.

Passing the lattice test is only a necessary condition in the original
A/P/E language. It does not certify an endpoint identity, midpoint
access, closure under further induction, or a construction-cost bound.
The main subexponential counting question remains open.

## Verification

Eight focused tests verify signed clocks against explicit weighted
permutations through dimension six, including 10^40-sized binary powers;
check coordinate conjugacy and potential cancellation; compare physical
returns with certified seeds; verify the two complete disjoint tower
witnesses; check the integer-polynomial extension and its rational escape;
and ensure a capped calculation stays explicitly incomplete.

The [audit](../../../return_clock_audit.py) covers every removed width R=1,...,20
at reduced dimension four, plus the three smaller five-zero cases.
It rejects R=5,6,9,...,15,17,...,20 by nonzero clock residue. The known
1/2/3/4/8/16 seeds pass. R=7 also passes this necessary test; that is not
a weighted-word certificate. The [saved records](../../../results/return-clock-lattice.json)
include every input, endpoint, duration, and work count: 149819 literal
physical sweeps, 3057972 physical gates, 10680 normalization gates, and
908624 gates in the independent arithmetic-family checks.

```sh
python -m unittest test_return_clock_lattice -v
python return_clock_audit.py --output results/return-clock-lattice.json
```
