# Cycle and clock parities of every arithmetic return family

The ordinary sweep sign was already proved by
[contracting tree edges](gate-contraction-sign.md). This result extends
that theorem to every integer-parameter map F_(d,q)=P^d A^q E, including
the induced families used by canonical counting. It determines the
parity of the number of **all** cycles in time linear in the input bit
length, without constructing Catalan numbers, fixed sets or orbits.

For n>=2, let

    alpha_n = [n is a power of two],
    beta_n  = [n+1 is a power of two],
    gamma_n = [n+2 is a power of two].

Then the complete cycle count K_n(d,q) satisfies

    K_n(d,q) = q alpha_n + d beta_n + gamma_n  (mod 2).  (1)

Let e count cycles with an even number of F-steps, and let o count cycles
whose total weight head+d+q is odd. Then

    e = q alpha_n + (d+1) beta_n + gamma_n      (mod 2),
    o = gamma_n + (d+q-1) beta_n               (mod 2).  (2)

For nonnegative d,q the weight is the family's elapsed-sweep clock.
For signed parameters (2) refers to a formal integer weight; it does
not assert a physical return with negative duration. At n=1 there is
one fixed state, so K=1, e=0 and o=1+d+q modulo two.

These are aggregate identities. They do not decide the length, clock
or terminal-one parity of the distinguished canonical cycle.

Implementation: [family_cycle_parity.py](family_cycle_parity.py).

## 1. An induced-map identity gives the head sum

Every A_(n+1) cycle meets the leading-one section. While the head exceeds
one, each sweep decreases it by one, so a visit occurs in finite time.
Starting from (1,a,z), the first sweep gives (a+1,0,A z). The next a
sweeps decrease the head and inject into the tail. Consequently the
first return is

    A_(n+1)^(a+1)(1,a,z) = (1, E P(a,z)),                (3)

where P acts by A on the tail and E(a,z)=J^a(0,z). The return is first
because all intervening heads exceed one. This is the existing
leading-one tower, not a new dynamical reduction.

The section is in bijection with C_n. Its return towers partition the
whole C_(n+1) domain, so

    sum_(x in C_n) (head(x)+1) = C_(n+1),
    sum_(x in C_n) head(x) = C_(n+1)-C_n.                (4)

Also every ordinary cycle gives exactly one EP-cycle. Thus their total
cycle counts agree exactly, not just modulo two.

## 2. Signs of P and E

The contraction theorem gives, for a gate at position i,

    det(g_i on C_n) = (-1)^(sum_(y in C_(n-1)) y_i).

P uses precisely the gates at positions 1,...,n-2. With (4), its sign
exponent is

    (n-1) C_(n-1) - (C_n-C_(n-1))
      = n C_(n-1)-C_n.                                 (5)

For n>=2 the first term is even: if C_(n-1) is odd, n is a power of
two and hence even. Catalan parity C_n=beta_n modulo two therefore gives

    det(P_n)=(-1)^beta_n.                               (6)

For a permutation of N states with K cycles, its sign is (-1)^(N-K).
Apply this to the cycle bijection in (3):

    det(EP on C_n)
      = (-1)^(C_n+C_(n+1)) det(A_(n+1)).                (7)

The known ordinary sign exponent is [n+1 is a power of two], which
equals C_n modulo two and cancels it in (7). Hence, for all n>=1,

    det(EP)=(-1)^[n+2 is a power of two].                (8)

Combining (6) and (8), at n>=2,

    det(E_n)=(-1)^(beta_n+gamma_n).                      (9)

At n=1, A,P,E are all identity. This exception matters when using the
power-of-two indicators, since beta_1=1.

## 3. The family cycle formula

Signs multiply, and the sign of an inverse equals the original sign.
The existing det(A_n)=(-1)^alpha_n for n>=2, together with (6) and (9),
gives for every pair of integers d,q

    det(F_(d,q)) = (-1)^(q alpha_n+(d+1) beta_n+gamma_n). (10)

This is the parity of its number e of even-step cycles. Since C_n has
parity beta_n, the identity K=C_n+e modulo two proves (1).
For example, away from widths one or two below a power of two and the
powers themselves, every F_(d,q) has an even total number of cycles,
regardless of its parameters. At n=2 the alpha and gamma terms both
occur; one must add modulo two rather than take their union.

The [reflection census](reflection-fixed-points.md) counts only cycles
preserved by C_d. Every other cycle is exchanged with another cycle,
so that census has the same parity as the total. Equations (1) and (10)
therefore also prove, for n>=2, the congruence

    |Fix(C_d)|+|Fix(A^q D)|
       = 2(q alpha_n+d beta_n+gamma_n)             (mod 4). (11)

This supplies a binary-width evaluation of that particular combination
of the algebraic fixed-point sequences. It does not evaluate their
individual large counts or pair their endpoints.

## 4. A cancellation in the clock-signed determinant

By (4), the sum of all family weights is exactly

    sum_(x in C_n) (head(x)+d+q)
       = C_(n+1)+(d+q-1) C_n.                          (12)

Partitioning this sum into cycles proves the second line of (2).
Let W e_x=(-1)^(head(x)+d+q) e_(F x). Its determinant is the ordinary
permutation sign times (-1) to the total weight. For n>=2, all d and
gamma terms cancel:

    det(W) = (-1)^(q(alpha_n+beta_n)).                   (13)

Thus this signed determinant is independent of d, and is always +1
when q is even. At n=1 it is (-1)^(1+d+q). The cancellation uses the
specific head clock; it does not apply to arbitrary observables.

## 5. Cost and limitation

The implementation uses a constant number of additions, bit operations
and parity tests on the supplied binary integers. Its bit work is
O(log(n+1)+log(1+|d|)+log(1+|q|)). It does not build an exponentially
large permutation or even an O(n)-bit Catalan number. The separate exact
total-weight function does construct Catalan numbers, as its output can
have O(n) bits.

These identities give exact global checks for induced-map calculations
and connect the return-clock family to the old tree-contraction theorem.
They do not select a component: many cycles can contribute the same
aggregate bits. The canonical period and its pulse count remain open.

## 6. Verification

Six dedicated tests compare the formulas with complete signed-parameter
family permutations, literal leading-one returns, the independent
reflection census, width-one and width-two exceptions, and supplied
binary widths near 2^10000. The
[audit](family_cycle_parity_audit.py) records
[130 complete permutations](results/family-cycle-parity.json) through
width ten, with 308269 state visits and exact cycle-weight sums. Its
parameters include all five canonical families, negative values, and
large binary values. The finite audit composes explicitly constructed
permutation tables; that construction is recorded and is not part of the
binary-width formula.

The independent algebraic fixed-point arrays verify congruence (11) in
1600 parameter/width cases through width 400. All seven source hashes
match. Run from this project directory:

```sh
python -m unittest test_family_cycle_parity test_gate_contraction_sign -q
python family_cycle_parity_audit.py
```
