# What determinant cancellation does and does not buy

The even peak contraction gives a signed determinant ratio

    Q(z)=(1-sigma*z^ell)/(1+sigma*z^ell),

where ell=p_n-1 and sigma=(-1)^epsilon_n. This note makes two
distinctions needed before treating that identity as a counting route.

* The cancellation mechanism is generic: a two-phase lift and one root
  contraction give it for every finite permutation, including odd-width
  Snaperz. It is algebraically equivalent to the root resolvent.
* The readout can nevertheless be made inexpensive. Two determinant
  values and first derivatives over an explicitly constructed finite
  ring suffice, with polynomially many bits in log of the state bound.
  Enormous orders of vanishing and individual Taylor coefficients need
  not be computed. This is a conditional arithmetic reduction; the
  implicit Snaperz determinant evaluator is still missing.

## 1. A construction for every permutation

Let F permute a finite set X, with distinguished r and binary observable
q(x). Its root period is p and its root-cycle sign is
sigma=(-1)^(sum q). On X times {0,1}, define

    H(x,0)=(x,1),       edge sign +1;
    H(x,1)=(F(x),0),    edge sign (-1)^q(x).

Every original k-cycle becomes one cycle of length 2k, with the same
sign product. Remove (r,0) and connect its predecessor directly to its
successor, multiplying the two edge signs. Call the resulting signed
permutation matrix M. It has dimension 2|X|-1. Exactly one cycle is odd:
the root cycle, of length ell=2p-1 and sign sigma. Therefore

    det(I-zM)/det(I+zM)
      = (1-sigma*z^(2p-1))/(1+sigma*z^(2p-1)).          (1)

The construction does not need p or any root-cycle labels. Its implicit
successor needs at most one F call, a phase bit, and an equality test
against r. Explicitly materializing its matrix still costs at least |X|.
For Snaperz n>=2, use q(x)=x_last. Extracting ell and sigma gives
p_n=(ell+1)/2 and epsilon_n=[sigma=-1]. Handle n=1 separately.

## 2. Exact equivalence with the root resolvent

Write T for the signed permutation matrix of F, with
T_(F(x),x)=(-1)^q(x). Put

    a(z)=det(I-z^2 T),
    d(z)=det((I-z^2 T) with row and column r deleted),
    R(z)=d(z)/a(z)=((I-z^2 T)^(-1))_(r,r).

The empty minor has determinant one. With f=det(I-zM) and
g=det(I+zM), block elimination of the two phase copies gives

    z*f(z)=a(z)-(1-z)*d(z),
    z*g(z)=(1+z)*d(z)-a(z).                           (2)

For example, in the phase-one block the shortcut replaces exactly the
root row's two-step contribution z^2 T by z T. The Schur complement is
I-z^2 T-z(1-z)e_r e_r^T T. The determinant lemma and
z^2 e_r^T T(I-z^2 T)^(-1)e_r=R(z)-1 yield the first identity;
changing z to -z yields the second. These are polynomial identities,
including z=0 by cancellation of the displayed factor z.

Consequently

    Q = (1-(1-z)R)/((1+z)R-1),
    R = (1+Q)/((1-z)+(1+z)Q).                         (3)

There is no new temporal information in Q compared with the root
resolvent. For a signed permutation, R=1/(1-sigma*z^(2p)), recovering
(1). These identities are a reason not to infer efficient determinant
evaluation merely from the foreign-cycle cancellation.

## 3. A first-derivative readout away from singular points

Differentiate Q=(1-u)/(1+u), u=sigma*z^ell. Whenever the denominators
are invertible,

    ell = -2z Q'(z)/(1-Q(z)^2),
    sigma = (1-Q(z))/(1+Q(z)) * z^(-ell).              (4)

Thus neither a discrete logarithm nor an order-of-vanishing computation
is needed. Exact evaluation over the rationals at z=2 is still a bad
choice: the output Q itself has Theta(ell) bits. We instead use a finite
ring large enough to recover ell but with small residue arithmetic.

Let D>=ell bound the degrees of f and g as well as the relevant matrix
dimension. Set K to the least positive integer with 5^K>D. Choose a
power of two d with 5^d>8D+4. Use

    A = (Z/5^K Z)[u]/(u^d-2).                         (5)

Elements require d coefficients of K log2(5) bits, altogether
O((log(D+1))^2) bits.

### The residue polynomial is explicitly irreducible

Over F_5, a root alpha of u^d-2 has multiplicative order exactly 4d:
alpha^(4d)=1 and alpha^(2d)=-1, while 4d is a power of two.
The order of 5 modulo 4d is d. Indeed
v_2(5^(2^j)-1)=j+2, by factoring successive squares; an odd multiplier
in the exponent does not change this valuation. The Frobenius orbit
of alpha therefore has size d. Its minimal polynomial has degree d,
so u^d-2 is irreducible. This also covers d=1 directly.

Hence A/5A is the field F_(5^d). An element of A is a unit precisely
when its reduction modulo five is nonzero. One can invert that residue
by exponentiation to 5^d-2, then lift the inverse by
b <- b*(2-a*b), doubling the five-adic precision each time. All these
operations cost polynomially many bit operations in log(D+1).

### A good evaluation point has constant success probability

Choose z uniformly from the 5^d coefficient vectors over F_5 and lift
its coefficients to {0,...,4} in A. Reject z=0 or a point where f(z)
or g(z) is not a unit. The reduced determinant polynomials are nonzero
because their constant terms are one. Together they have at most 2D
roots in F_(5^d). Thus rejection probability is at most
(2D+1)/5^d<1/4. Expected trials are less than 4/3. A finite attempt cap
must report inconclusive rather than a count.

At an accepted point, z, f(z), and g(z) are units. Identity (1) then
implies 1-Q^2=4*sigma*z^ell/(1+sigma*z^ell)^2 is a unit as well.
The same holds for 1+Q. Formula (4) is therefore valid in A, even if
ell is divisible by five. Its first output is the constant element
ell modulo 5^K. Since 0<ell<=D<5^K, that residue is the exact integer.
Its second output is precisely +1 or -1.

To obtain the derivatives in the same evaluations, run the determinant
oracle over the dual-number ring A[e]/(e^2), replacing z by z+e.
Each result is f(z)+e*f'(z), or g(z)+e*g'(z). The dual extension only
doubles the element representation. It does not expand powers or
increase precision with the multiplicity of a common zero at z=1.

## 4. Complexity statement and the remaining requirement

Given a proved identity of form (1), the degree bound D, and an exact
determinant evaluator over the specified dual-number ring, (4)--(5)
extract ell and sigma with expected O(1) pairs of evaluations and
poly(log(D+1)) additional bit operations. Checking the sampled scalar
outputs does not prove the identity for an arbitrary oracle.

For the all-width Snaperz construction, D=2*C_n-1<2*4^n. Therefore the
ring elements have O(n^2) bits, and the arithmetic overhead is polynomial
in n. A uniformly constructible exp(o(n))-time evaluator for these
particular implicit determinants would suffice for the complete pulse
count. The even-width contracted map can use its smaller dimension and
the same readout, with p_n=ell+1 instead.

No such implicit evaluator is constructed here. Ordinary Gaussian
elimination on an explicitly built matrix is exponential in n. Equations
(2)--(3) also explain why merely naming a determinant oracle supplies no
escape from root-return computation. The useful gain is the removal of
a separate precision and output-size obstacle, not a solved determinant
or a proved subexponential counting algorithm.

## 5. Implementation and checked controls

`modular_determinant_readout.py` implements the explicit extension ring,
Newton inverse lifting, dual-number evaluation, the two-phase root
contraction, and (4). Its reference matrix evaluator charges every
allocated matrix entry and elimination update, and refuses matrices
larger than its explicit cap. The readout reports extraction **under
the supplied identity**, not certification of a sampled oracle.

The audit `modular_determinant_audit.py` contains:

* Eight complete Snaperz matrix controls: the all-width construction at
  n=2,3,4,5, and the even contraction at n=2,4,6,8. Physical period and
  midpoint counters independently agree with every output. The next
  cases n=6 and even n=10 are refused before enumeration by the 128-state
  explicit-matrix cap.
* Thirty-two arbitrary signed permutations with separately followed
  root cycles, checking the generic construction rather than assuming
  that Snaperz supplies a special cancellation property.
* Two supplied factorizations with odd length
  11529215046068469765 and opposite signs, each multiplied by
  (1-z^2)^(2^80) and seven negative four-cycle factors. Both are decoded
  in one determinant-pair evaluation, with at most 5,248 bits per ring
  element (twice that per dual number). No phases or Taylor coefficients
  are expanded. These supplied polynomial programs test arithmetic
  compression; their odd length is not discovered from a Snaperz input.
* Explicit full-domain root fibres at reduced widths through 1001,
  confirming the next deletion's growing integer coordinate without
  executing any orbit.

Twenty focused tests also check the Schur identities in both value and
derivative by actual matrix elimination; inverses over residue fields
and lifted rings; periods divisible by five; singular-point rejection;
and resource caps. At z=2 modulo 25, lengths 1 and 21 have the same
ratio value but different derivatives, and (4) correctly separates them.

Reproduce with:

```sh
python modular_determinant_audit.py
python -m unittest test_modular_determinant_readout test_even_peak_contraction
```

The saved artifact is `results/modular-determinant-readout.json`, with
eight implementation and test source hashes. Fixed random seeds make
the finite experiments reproducible; the probability bound in section
3 concerns independent uniform choices of evaluation points.
