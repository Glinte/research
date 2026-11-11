# Exact linear models of the canonical orbit have large dimension requirements

**Result.** An exact linear latent dynamics with a linear root-visit
readout needs at least p_n features, even when it is required to work
only on the canonical root cycle. Allowing a polynomial root readout of
fixed total degree D still requires

    binom(d+D,D) >= p_n,

where d is the number of latent variables. Consequently this class
cannot have subexponential explicit dimension unless direct simulation
already takes subexponential time. The result allows arbitrary learned
encoders, exact coefficients, and feature choices; it does not assume
ETH or an exponential lower bound on p_n.

Two further bounds apply without a polynomial root readout. Over
characteristic zero, linearly reconstructing the integer head sequence
requires cyclotomic modes determined by its primitive period. Over F_2,
even an arbitrary nonlinear state decoder cannot avoid multiplicative
order bounds. At the independently replayed width 35, p_35=201661 is
prime: an exact linear head model needs at least 201661 features, and a
faithful binary linear state model needs at least 201660 bits.

These are lower bounds on specified linear representations, not on the
original pulse-counting problem. A formula for the period alone, nonlinear
latent dynamics, unrestricted nonlinear decoding, implicit algebraic
representations, and growing-degree decoders remain outside the main
obstruction. No new subexponential canonical counter is supplied.

## 1. Model and scope

Let x_t=A_n^t R_n, with primitive period p=p_n. A homogeneous linear model
has a latent vector z_t in K^d, a matrix M over a field K, and

    z_(t+1) = M z_t.

The encoder may be an arbitrary nonlinear function of the physical state.
The theorem only uses the stated evolution and readout identities along
this one cycle. It does not ask the model to handle other Catalan states.
When the output is linear, a constant coordinate is included in the
feature count if needed. An affine update can always be homogenized by
adding that coordinate. The polynomial theorem below instead counts the
original d variables and directly allows affine updates.

This includes exact finite observable-space models often discussed in
the [Koopman framework](https://journals.plos.org/plosone/article?id=10.1371/journal.pone.0150171).
Approximate prediction can still provide useful conjectures. None of
the bounds says that an approximate model with a nonlinear final decision
cannot be useful; exactness and the specified readout matter.

## 2. Root visits force rank p over every field

Define m_t=1 when x_t=R_n, and zero otherwise. On the root cycle,
m_t=1 exactly when p divides t. Suppose m_t=c z_t is a linear output.
For 0<=i,j<p form

    H_(i,j) = m_(i+j+1).

The indices range from one through 2p-1, so H is the anti-identity
matrix: its only nonzero entries have i+j=p-1. Its rank is p over every
field, including fields whose characteristic divides p. But

    H_(i,j) = (c M^i) (M^(j+1) z_0),

so H factors through K^d and has rank at most d. Therefore d>=p.
No finite-precision argument or restriction on the encoder was used.

This strengthens the earlier unique-marker no-merging argument.
That argument required p distinguishable latent *states*, compatible
with only O(log p) bits. This one requires p independent *linear
features* when the marker itself is a linear readout.

### Polynomial readouts and cumulative counts

Allow z_(t+1)=M z_t+b and a polynomial marker g(z_t) of total degree at
most D. The vector of all monomials of degree at most D has dimension
binom(d+D,D), evolves linearly under this affine substitution, and has
g as a linear output. Applying the preceding rank argument proves

    binom(d+D,D) >= p.

The polynomial may be factored or represented by a shared arithmetic
circuit; no expanded monomial representation is assumed. The argument
uses the dimension of the containing function space. Over finite fields,
relations between monomials can only reduce that dimension.

The same bound holds if the readout gives the cumulative number of root
visits C_t=sum_(0<=s<t) m_s. Its difference g(Mz+b)-g(z) has degree at
most D and equals m_t. Thus changing from a marker to its cumulative
count does not remove the obstruction.

For fixed D, p<=binom(d+D,D)<= (d+D)^D. If an explicit model has
d=exp(o(n)), then p_n=exp(o(n)); literal O(n p_n) gate simulation,
including the midpoint replay, is already subexponential. This is a
no-asymptotic-advantage theorem for this model class. It does not prove
that p_n is exponential, or exclude polynomial-factor speedups.

## 3. Even the head readout has a cyclotomic bound

The head h_t=(x_t)_0 is a positive integer. Since total mass is n,
h_t=n if and only if x_t=R_n. Hence the scalar head sequence has
primitive period exactly p, and has nonzero mean.

For any rational sequence of primitive period p, its minimal linear
recurrence polynomial divides X^p-1. In characteristic zero the latter
is square-free and factors into cyclotomic polynomials Phi_r(X), of
degree phi(r). The factors are irreducible over Q; see
[UCSD algebra notes, Theorem 21.3.1](https://mathweb.ucsd.edu/~asalehig/math100c-21-s-lecturenotes.pdf).
The orders r of the factors present have lcm p. Nonzero mean additionally
requires Phi_1=X-1.

These statements also follow by writing

    H(X) = sum_(t=0)^(p-1) h_t X^t,
    minimal recurrence = (X^p-1) / gcd(H(X),X^p-1).

Its degree is the cyclic Hankel rank. Because the Hankel entries are
rational, its rank is the same over Q, R, or C. Thus arbitrary real or
complex coefficients in the latent model do not weaken the bound when
the head is reconstructed linearly.

Write p=product q_i^a_i. The least possible nonconstant cyclotomic
degree with lcm of orders p is

    mu(1) = 0,
    mu(2) = 1,
    mu(p) = sum phi(q_i^a_i),

except that the term phi(2)=1 is omitted when p is twice an odd integer
greater than one. Consequently a linear head model, counting its
constant feature, satisfies

    d >= 1 + mu(p).

**Proof of the minimum.** Every full prime power q_i^a_i must divide
at least one selected order. Assign each prime power to one such order.
Except for a lone factor two, its totient weight is at least two.
The totient of an order covering a group of these prime powers is at
least the product of their weights, which is at least their sum.
Adding these inequalities gives the lower bound. It is attained by
selecting the individual prime-power orders. A lone factor two can be
attached to any odd order at no extra totient cost. If p=2 it instead
requires its own degree-one factor. This proves the formula.

In particular, for prime p the bound is d>=p. For composite periods it
need not be p: the positive integer sequence (5,4,2,1,2,4) has primitive
period six, a unique maximum, and linear rank three. A claim that a unique
head maximum alone always forces full rank would be false.

## 4. Binary linear dynamics with an unrestricted state decoder

Suppose z_t lies in F_2^d, evolves linearly, and an arbitrary deterministic
decoder recovers x_t. If z_t is a function of x_t, the latent orbit has
the same primitive period p. No polynomial decoder is required here.

For each odd prime power q^a dividing p, an eigenvalue of the cyclic
module generated by z_0 must have multiplicative order divisible by q^a.
An irreducible factor of degree k places that eigenvalue in F_(2^k),
so q^a divides 2^k-1. It follows that

    d >= ord_(q^a)(2).

If 2^a divides p exactly, with a>=1, the unipotent part must have a
Jordan block of size greater than 2^(a-1), giving additionally

    d >= 2^(a-1)+1.

Take the maximum of these lower bounds. It is a sound bound, not a
claimed exact minimum for every composite p. At an odd period an affine
binary model has the same bound: the sum of its p orbit points is an
affine fixed point, and subtracting it makes the dynamics homogeneous.
At even periods, augmenting by one constant coordinate gives the safe
affine bound d+1 at least the stated homogeneous bound.

At width 35, deterministic factorization proves p=201661 is prime, and
exact modular exponentiation certifies ord_p(2)=201660. For an order
candidate k the certificate checks 2^k=1 modulo p and
2^(k/r)!=1 modulo p for each prime divisor r of k. These tests prove
minimality. The result also excludes hiding a small dimension in an
extension field F_(2^s): expansion to binary coordinates costs s bits
per scalar and is again an F_2-linear model.

## 5. Escape controls and consequences for learning

Growing-degree decoders are a real escape. The binary recurrence

    (a,b,c) -> (b,c,a+b)

has a seven-cycle through (1,0,0). Its root marker is the degree-three
polynomial a(1-b)(1-c). More generally, a primitive degree-d binary
linear-feedback recurrence has period 2^d-1 and a degree-d point marker.
This is consistent with the binomial bound and shows why fixed degree
must be stated. The test uses the displayed three-variable example and
checks every phase directly.

An unrestricted nonlinear decoder over C can likewise distinguish the
phases of the one-dimensional rotation z -> exp(2*pi*i/p) z. This
description supplies p, and does not construct an exact Snaperz phase
coordinate or its decoder. Nevertheless it prevents extending the
theorem to all nonlinear decoders over arbitrary fields.

The useful learning target remains new nonlinear composition identities
with exact clocks and a charged constructor. A small exact linear model
with a fixed-degree root/count readout cannot supply the desired
asymptotic shortcut. Linear prediction can still serve as a heuristic;
a low training error should not be promoted to an exact counting model.

## Verification

[Implementation](linear_orbit_obstruction.py) and
[tests](test_linear_orbit_obstruction.py) use integer arithmetic only.
Trial division proves every reported factor prime. The cyclotomic-degree
formula is checked against an independent minimum-cost lcm-cover dynamic
program through period 160. Multiplicative orders are checked against
literal modular cycles, and cyclic polynomial-gcd ranks against matrix
elimination over several finite fields, including characteristics dividing
the period. Prime and composite controls prevent overclaiming full head
rank or excluding growing-degree decoders.
