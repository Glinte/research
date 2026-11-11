# Time reversal cannot uniformly negate the return-family parameters

The negative-exponent padding identity in
[the exploratory calculation](exploratory-leads.md#4-inverse-powers-admit-variable-width-cancellation)
gives a real size reduction, but the canonical return families have positive
exponents. This attempt asks whether a change of coordinates can transfer
them to the negative-exponent side by reversing the primitive operations.

**Theorem.** For every n>=4 there is no bijection C of the Catalan states
such that both

    C A C^-1 = A^-1,       C P C^-1 = P^-1.                 (1)

Here A is the full sweep and P the tail sweep, omitting gate zero.
There is also no common reversor for the first two local gates. No
computational, algebraic, locality, or description-size restriction is
placed on C; it need not be an involution or fix the root.

Thus a *shared* coordinate change cannot negate the two sweep exponents
uniformly, even with arbitrary fixed transformations before and after
the resulting program. Reversing a single return map, changing the
coordinate map with its parameters, or transforming only its canonical
orbit is outside this theorem. It is not a lower bound for computing p_n.

## 1. A uniquely identifiable local cycle

Write g for gate zero. With composition from right to left, A=P g.
Every g-cycle has the form

    (a, s-a, z),       1<=a<=s,

for fixed z and pair mass s. Its length is s: g decrements a cyclically
through 1,...,s. The Catalan inequalities allow the whole fibre whenever
they allow one of its points. Since total mass is n, g has exactly one
cycle of length n:

    U={x_b : 0<=b<n},     x_b=(n-b,b,0^(n-2)).

The action is g(x_b)=x_(b+1 mod n). This cycle can therefore be recognized
from the permutation g alone, with no chosen root or external labels.

Let Q be either P or the next local gate g_1. For n>=3, the points of U
fixed by Q are exactly x_0 and x_1. At b=0 or 1 the tail is fixed. At
b>=2 the next gate transfers a unit right; for P, the new singleton
cannot move farther through the zero suffix during that sweep.

## 2. Reversing the cycle forces an impossible exchange

Suppose D g D^-1=g^-1 and D Q D^-1=Q^-1. D must preserve U and act there
as a reflection of its cyclic order:

    D(x_b)=x_(c-b mod n).

It must also preserve the Q-fixed subset {x_0,x_1}. For n>=3 this forces
c=1. In particular,

    D(x_0)=x_1,       D(x_2)=x_(n-1).                      (2)

But Q^2 fixes x_2 and does not fix x_(n-1) when n>=4. For the tail sweep,
the two literal computations are

    P^2(n-2,2,0^(n-2)) = (n-2,2,0^(n-2)),
    P^2(1,n-1,0^(n-2)) = (1,n-3,1,1,0^(n-4)).            (3)

For Q=g_1, the second output is instead (1,n-3,2,0^(n-3)), also different
from its input. Conjugating Q^2 to Q^-2 must preserve its fixed points,
contradicting (2)--(3). This proves the common-reversal obstruction for
both (g,P) and (g,g_1).

Equivalently, x_2 has Q-period two, whereas its forced partner has
Q-period greater than two. For Q=P the latter period is p_(n-1), but
the proof does not compute it, use a growth assumption, or even need
the known period lower bound: two explicit sweeps suffice.

## 3. Transfer to the full and tail sweeps

A bijection C satisfies (1) if and only if D=P^-1 C reverses g and P.
Indeed, from g=P^-1 A,

    C g C^-1=P g^-1 P^-1,

so conjugating further by P^-1 gives the claimed equations for D.
The converse follows by taking C=P D. Section 2 therefore proves (1)
impossible for every n>=4.

Even at n=3, (2) forces C(R_n)=P(x_1)=x_1=A(R_n). Hence a common
reversor fixing the root is impossible for every n>=3. This distinction
is real: at n=3 a common reversor of A and P exists if moving the root
is allowed. The small-domain audit checks it explicitly. At n=2, P is
the identity and A an involution, so the identity is a common reversor.

## 4. Arbitrary fixed wrappers do not rescue uniform sign reversal

Let E be the exchange map and F_(d,q)=P^d A^q E. Allow arbitrary
bijections C_out,C_in,L,H of C_n, depending on n but not on d or q.
Consider the proposed identities

    C_out F_(d,q) C_in = L P^(-d) A^(-q) H.               (4)

They cannot hold even for all three parameter pairs (0,0),(1,0),(0,1)
when n>=4. Divide the equation for (1,0) by that for (0,0) on the right:

    C_out P C_out^-1 = L P^-1 L^-1.

The same comparison with (0,1) gives

    C_out A C_out^-1 = L A^-1 L^-1.

Thus L^-1 C_out would satisfy (1), a contradiction. The argument allows
any replacement for the exchange factor H, any input transformation,
and fixed parameter offsets absorbable into L,H. It fails already at
the endpoint requirement, before clocks or terminal parity are imposed.
Any faithful encoding with a common reversal that preserves its encoded
copy pulls back to the same impossible bijection on C_n.

The same conclusion holds for the three corners (d,q),(d+1,q),(d,q+1)
at any integer base parameters. Put R=L^-1 C_out. The d increment forces
R P R^-1=P^-1. The q increment then forces

    R P^d A P^-d R^-1 = P^-d A^-1 P^d,

which, using the first equality, reduces to R A R^-1=A^-1. Thus the
argument also applies to a neighborhood of the actual canonical family
parameters, without requiring an identity at (0,0).

This statement concerns a uniform family transformation. It does not
exclude a map constructed for the single canonical parameter pair, a
return-section restriction, or a different family with reversed factor
order. Those are substantive changes of interface, not consequences
of a reversor for A alone.

## 5. What actual time reversal still permits

Inverting a word is always legitimate:

    F_(d,q)^-1 = E^-1 A^(-q) P^(-d).                      (5)

The order reverses and the exchange is inverted. This is not the
negative-exponent family P^d A^(-r) E to which the padding theorem
applies. Inverting that theorem merely proves the inverse conjugacy
on the same invariant embedded set; it does not extend its parameter
domain. For a finite permutation, a subset is forward invariant if
and only if it is backward invariant, so reversing time alone cannot
repair the failed positive-power padding image.

Physical clocks and terminal parity do survive reversal with their
proper endpoint correction. If an actual forward excursion goes from
x to x'=A^t x and V sums the terminal bits at its t input states, the
reverse excursion from x' has

    reverse duration=t,
    V_reverse=V+x'_last-x_last.                            (6)

The correction telescopes around a complete return cycle. For an induced
map with forward clock w(x), the reverse clock at x' is w(F^-1 x'),
not the negative of the forward clock evaluated at x'. These identities
preserve a correctly constructed return problem; they do not evaluate
its inverse powers or discover its elapsed clock cheaply.

There is also a simple escape from a common-reversor obstruction if a
second encoded copy is allowed. For each permutation U, define

    U_tilde(x,s)=(U^s(x),s),    s in {+1,-1},
    J(x,s)=(x,-s).

Then J U_tilde J=U_tilde^-1 simultaneously for all U. J changes copies;
it does not preserve the original encoded domain. Constructing this
one-bit extension costs little but has supplied no new long-power rule.
The audit includes it to keep the same-domain hypothesis explicit.

## 6. Research decision

This bounded attempt produces no shortened canonical return computation.
It closes the proposed uniform sign-negation bridge by an all-width,
representation-independent endpoint obstruction. Do not search for a
more elaborate common reversor of A and P on the same Catalan domain.

A surviving reversal-based reduction must depend on the actual family
parameters or return section, or operate in a genuinely different
family whose composition and clock can be evaluated nonliterally.
Neither that construction nor a subexponential canonical counter is
obtained here.

## 7. Reproduction and verification limits

```sh
python -m unittest test_common_reversal -v
python common_reversal_audit.py results/common-reversal-obstruction.json
```

Six tests pass. The [saved audit](results/common-reversal-obstruction.json)
constructs all 2,054 Catalan states at widths two through eight and checks
20 transitive actions. For the full/tail and first-gate/tail pairs it tries
every possible image of a root, propagating all forced entries of a
reversing bijection. For the adjacent-gate pair it restricts to the
component containing the unique maximum-length first-gate cycle, which
every putative global reversor would have to preserve. The searches find
the allowed small-width reversors and none at widths four through eight.
The graph search is independently compared with all 576 candidate
bijections across 24 four-point permutation actions.

Separate literal calculations check 16,506 fixed-point cases and 500
two-step witness statements through width 128, using 748,012 pair-gate
evaluations. The all-width theorem follows from the proof, not this
finite range. Compact certificates at width 10^100 retain at most four
nonzero-prefix coordinates and never construct a state space or period.

Scope checks verify the known reversor for A alone on all 2,054 states,
8,216 identities for the two-copy extension, and 6,162 reversed physical
excursions. Of the latter, 1,038 have a nonzero endpoint correction; the
audit does not silently equate the two local terminal counts. These
excursions charge 215,456 literal pair-gate evaluations. No shortened
canonical computation is claimed by any of these checks.
