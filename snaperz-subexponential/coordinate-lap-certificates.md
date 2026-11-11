# Probabilistic verification of separately compressed coordinate laps

This is a verifier, not a subexponential constructor. A proposed canonical
lap and auxiliary histories can be checked in expected time polynomial in
their total grammar size, n, and the requested error exponent. The verifier
does not build the joint support word. Correct certificates are always
accepted when verification completes; an incorrect fixed certificate is
accepted with probability at most 2^(-lambda). A resource cap is inconclusive.

The unresolved construction problem includes **all auxiliary grammars**.
Compressing a known explicit lap is only an implementation audit. Neither
short certificates nor fast synthesis from n have been proved.

## Certificate and local equations

For a proposed duration 1 <= T <= C_n, supply a separate straight-line
concatenation grammar for each coordinate word x_i(0),...,x_i(T-1).
Grammars may share nodes. Every additional stream below also has length T.
All alphabets are bounded nonnegative integers, checked exactly by grammar
minimum/maximum dynamic programming. Coordinate values are in [0,n].

At gate i, let u be its occupancy immediately before that gate, b=x_(i+1)
the untouched right neighbor, f the mass sent right, and F=f+n. Supply
u in [0,n], F in [0,n+1], and bits z,r,p with z+r+p=1. These designate
the zero, reset, and push branches. Supply the following nine slack words:

| Slack | Required linear expression | Allowed range |
| --- | --- | --- |
| branch_lower | u-2p | [0,n] |
| zero_occupancy | n(1-z)-u | [0,n] |
| reset_upper | n-(n-1)r-u | [0,n] |
| reset_lower | u-r | [0,n] |
| zero_flux_upper | n+1-z-F | [0,n+1] |
| zero_flux_lower | F-nz | [0,n+1] |
| push_flux | F-(n+1)p | [0,n+1] |
| reset_flux_minus | 2n+1-(n+1)r-F-b | [0,2n+2] |
| reset_flux_plus | 1-(n+1)r+F+b | [0,2n+2] |

These are exact, not a relaxation of the gate rule. If z=1, the bounds
force u=0 and F=n. If r=1, they force u=1 and F+b=n. If p=1, they force
u>=2 and F=n+1. Conversely every valid gate with u+b<=n has all these
slacks in range. Thus the represented flow is respectively 0,-b,1.

Let sh denote cyclic left shift in time. The remaining linear identities
are

```
u_0 = x_0
u_i = x_i + F_(i-1) - n                 (i>0)
sh(x_i) = u_i - F_i + n                (i<n-1)
sh(x_(n-1)) = x_(n-1) + F_(n-2) - n.
```

There are 15n-14 streams and 12(n-1)+1 identities for n>=2. At n=1,
use just x_0 and sh(x_0)=x_0. Initial coordinates must equal R_n.
The number of occurrences of symbol n in x_0 must be exactly one.
Both checks are exact grammar computations. We can also impose x_0>=1
and x_(n-1)<=1 without excluding any canonical lap (handle n=1 separately).

If all identities hold over the integers, induction gives the actual
trajectory from R_n, including its closing sweep. Mass and the Catalan
inequalities then follow from the known dynamics. A state of mass n is
R_n exactly when its head is n. The unique head-n occurrence therefore
proves T=p_n, rather than a multiple of the primitive period.

Counting ones in the terminal grammar gives v_n exactly. For n>=2 the
section-parity theorem yields epsilon=v_n mod 2 and the physical count
(1+epsilon)T-n+1. At n=1 the answer is p=1, epsilon=0, pulses=1.

## Checking every time position without expansion

Encode a word a by P_a(Z)=sum_(t<T) a(t) Z^t. For concatenation LR,

```
P_LR(z) = P_L(z) + z^(length(L)) P_R(z).
```

A DAG evaluation computes all fingerprints without expanding any word.
For z!=0, the cyclic shift uses

```
P_sh(a)(z) = (P_a(z)-a(0))/z + a(0) z^(T-1).
```

The constant c in a timewise identity contributes c G_T(z), where
G_T(z)=1+z+...+z^(T-1). Binary powering computes G_T, including at z=1.
In particular, constant terms must not be treated as a single coefficient.

Compute an integer bound B on the absolute value of every identity's
coefficient using the declared stream ranges. Choose a prime q>B and
a finite extension F_(q^m) with

```
q^m - 1 >= (T-1) 2^lambda.
```

Freeze the certificate, then sample z uniformly from the nonzero elements.
Any violated identity is a nonzero integer polynomial of degree at most
T-1. Since q>B, its reduction remains nonzero. It has at most T-1 roots,
so it passes with probability at most 2^(-lambda). If several identities
fail, simultaneous acceptance is contained in the acceptance event for
any one fixed failed identity: **no factor for the number of identities
is needed**. This is the elementary univariate version of
[polynomial identity testing](https://doi.org/10.1145/322217.322225).

The characteristic bound matters: reducing even errors modulo two would
make some false identities identically zero in every binary extension.
The fresh randomness matters too: a public fixed evaluation point is not
a sound adversarial filter. Reproducible seeded audits test code, while
the probability guarantee uses independent private random choices after
each candidate has been fixed. For K attempts a union bound gives at most
K 2^(-lambda) total false-acceptance probability.

## Field construction and cost

B=O(n) for this schema. Trial division finds a prime q>B in polynomial
time in n. Choose the least sufficient extension degree m>=1. For m>1,
sample monic degree-m polynomials and test irreducibility exactly using

```
X^(q^m) = X mod h,
gcd(h, X^(q^(m/l))-X) = 1 for every prime divisor l of m.
```

These conditions characterize irreducibility: the first makes h a
squarefree product of irreducibles of degrees dividing m; the gcd checks
exclude every proper divisor degree. At least q^m/(2m) monic degree-m
polynomials are irreducible for m>=2. Indeed the elements of F_(q^m)
lying in proper subfields number at most sum_(d=1)^floor(m/2) q^d
<=q^m/2; each degree-m irreducible accounts for m remaining elements.
Thus uniform trials take O(m) attempts in expectation. Rejecting zero
constant terms only improves the success proportion. This is the standard
[finite-field construction approach](https://doi.org/10.1137/0209024);
no probable-prime oracle or unverified modulus is needed.

Write g for the total supplied DAG size, including all auxiliary streams.
The grammar scan and exact symbol counts cost polynomial work in g,n.
Fingerprinting needs O(g log T+n+log T+log(q^m)) field multiplications
with naive cached powering, plus polynomial expected field-construction
work. All field operands have O(log T+lambda+log n) bits, and log T=O(n).
This proves expected poly(g,n,lambda) bit complexity. The implementation
must charge allocated nodes and construction work as well as evaluation;
failed budgets must never produce an accepted partial count.

Consequently, a constructor that produces such certificates in exp(o(n))
work with g=exp(o(n)) would give a randomized subexponential counter with
controllable error. This does not establish an always-correct exact
algorithm, nor the required constructor. Slack sequences are not assumed
to be cheaply obtainable by pointwise operations on compressed words.

This route avoids the [joint support annotation bound](annotated-circuit-obstruction.md)
by keeping all streams separate. It is a suitable target for candidate
generation, including learned proposals, because each rejected candidate
has a definite violated equation and acceptance has a proved error bound.
