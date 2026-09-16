# Round 45: what an infinite-family extension would require

Date: 2026-09-14.

**Conclusion:** Round 44 does not establish an infinite family of short
canonical orbits, or of fast pulse-count computations. Its 16-cell identity
is uniform in length, and its reflection argument gives a uniform criterion
for a return. Neither supplies the long-time computation needed by that
criterion. The direct extension obtained by keeping the 56-cell prefix and
appending longer tails is false in general.

## 1. The exact statement that already holds at every length

For r >= 1, let R_r be the tail first-return map from Round 44, with weight

    w_r(y) = 466 + (A_r^435(y))_0.

It is a permutation of the r-cell Catalan states: the sweep permutes the
finite full state space, and its first-return map permutes the section
E_16 || C_r. Let M_r be the least positive return time of E_r under R_r.
Then

    p_(16+r) = sum_{j=0}^{M_r-1} w_r(R_r^j(E_r)),             (1)
    467 M_r <= p_(16+r) <= (466+r) M_r.                      (2)

For (1), consecutive section visits are first returns by the proved
16-cell identity. Their accumulated weight first reaches E_(16+r) exactly
when the tail first reaches E_r. For (2), the first entry of any r-cell
Catalan state is between 1 and r.

This is an infinite family of exact identities. It was already stated in
the earlier simulator ledger; Round 44 supplied an independent parametric
certificate. It is not a new asymptotic reduction. In particular,

    log M_r = o(r)  iff  log p_(16+r) = o(r).

Counting these returns explicitly does not turn an exponential canonical
period into a subexponential computation. The state-space bound
M_r <= Catalan(r) yields only (466+r) Catalan(r), still exponential.

Nor can we apply the same reduction recursively: the new evolution is R_r,
not A_r. Even its initial image need not have another E_16 prefix. For
example, the exact first-return calculation gives

    R_17(E_17) = (1,3,0,4,0,0,0,0,4,0,0,0,2,0,3,0,0),
    w_17(E_17) = 468.

This is a concrete instance of the previously recorded failure of recursive
16-cell peeling, not a newly proposed approach.

## 2. A counterexample to extending the fixed reflection prefix

Let P be the 56-cell checkpoint prefix saved in Round 44. A direct padding
generalization would assert, for all r and Q in C_r,

    A_(56+r)^93 K_(56+r)(P || Q)
      = A_56^(93-r) K_56(P) || A_r^93 K_r(Q).                (3)

Round 44 proves (3) for r=13. It is **false** for r=388 and Q=E_388.
At total length 444 the left-hand prefix has mass 57, whereas the right-hand
prefix has mass 56. In fact, the complete states differ at just two
coordinates (indices start at zero):

| Index | Left side | Right side |
| --- | --- | --- |
| 55 | 1 | 0 |
| 56 | 5 | 6 |

The prefix certificate first encounters a nonzero inverse boundary at
j=294. That certificate failure alone would not disprove (3): for example,
the 93 forward sweeps repair the coupling for Q=E_295. The length-444
calculation above compares the actual endpoints and therefore disproves
the proposed identity itself, rather than just its sufficient certificate.

This excludes this all-length padding claim. It does not exclude a selected
infinite subsequence, a varying prefix, or a different reflection shift.

Reproduce both finite witnesses from this repository:

```sh
.venv/bin/python - <<'PY'
import json
from cut_reflection import inverse_sweep, reflection
from sixteen_section import advance, return16

tail, weight = return16((1,) * 17)
assert weight == 468
assert tail == (1,3,0,4,0,0,0,0,4,0,0,0,2,0,3,0,0)

with open('results/round44-phase69.summary.json') as f:
    prefix = tuple(json.load(f)['prefix'])
r, d = 388, 93
tail = (1,) * r
predicted_prefix = reflection(prefix)
for _ in range(r - d):
    predicted_prefix = inverse_sweep(predicted_prefix)
left = advance(reflection(prefix + tail), d)
right = predicted_prefix + advance(reflection(tail), d)
differences = [(i, a, b) for i, (a, b) in enumerate(zip(left, right)) if a != b]
assert differences == [(55, 1, 0), (56, 5, 6)]
assert sum(left[:56]) == 57 and sum(right[:56]) == 56
print('Both extension counterexamples verified.')
PY
```

## 3. The general reflection criterion, and its missing input

Here is precisely how the successful length-69 return proof could apply
at other lengths. Let A=A_n and E=E_n. Suppose an explicitly constructed
operator K satisfies K A=A^-1 K and K(R_n)=R_n. The operator of Round 44
provides the conjugacy; root anchoring can be checked directly at each
proposed length without traversing its canonical orbit.

Suppose we prove, with nonnegative a,b,d,

    X = A^a E,       A^b X = A^d K(X).                       (4)

Since E=A^(n-1) R_n, we have K(E)=A^(-2(n-1)) E. Consequently

    A^(a+b) E = A^(d-a-2(n-1)) E,
    A^N E = E,       N = 2a+b+2(n-1)-d.                     (5)

If N>0, the primitive period divides N. A separate first-return argument
or non-return witnesses must exclude proper divisors. Factoring N and
evaluating such witnesses must also fit any claimed runtime budget; their
small cost at length 69 is not a uniform theorem. An even primitive period
additionally requires the physical midpoint bit to determine the pulse
count.

For n=69, (a,b,d)=(366482,392004,93), so (5) recovers 1125011.
The formula holds at arbitrary n under (4); the difficulty is obtaining
and proving (4) without computing the long paths that define a and b.

An infinite-family extension of this method therefore needs:

1. An explicit unbounded sequence of lengths n_k and a rule constructing
   the corresponding checkpoints X_k from k.
2. Uniform proofs of both reachability and the reflection bridge (4),
   including their exact elapsed weights, and of primitivity and the
   midpoint bit when needed.
3. A bound of exp(o(n_k)) on the **construction and evaluation** of those
   proofs and weights. A proof for each fixed k obtained by simulation
   does not supply that bound.

For computing the canonical period, it is enough to establish (4) for the
checkpoint actually reached from E. Uniqueness among every substituted
tail phase is stronger than needed. Exhausting p_r candidate phases can
itself cost exponential time, even if each phase has a simple formula.

No sequence n_k or induction rule satisfying these requirements has been
established. In particular, neither 69=64+5 nor the observed 20-pair
excursion word supplies one. Merely solving the fixed 834-return map would
still leave this separate uniformity problem.

## 4. Relation to the existing research priorities

The missing uniform construction overlaps the earlier failed boundary
hierarchies and the open weighted-composition problem. Calling it a
renormalization or writing a desirable runtime recurrence does not provide
a new ingredient. Round 44 supplies a concrete algebraic reflection
identity on one useful cut; it does not prove that such cuts and bridges
recur at growing scales. That recurrence, if found with exact construction
and size bounds, would be the new ingredient.

Thus the justified status is a finite case with an algebraic component,
an all-length first-return identity already known from the ledger, and
an explicit obstruction to their simplest combination. There is currently
no established infinite-family subexponential breakthrough.

Validation: the two finite counterexamples above were reproduced directly.
The weighted identity (1) was also checked against independent scalar
period computations for lengths 17 through 26; its all-length justification
is the first-return argument, not that finite check.
