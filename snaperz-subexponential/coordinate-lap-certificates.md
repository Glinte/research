# Probabilistic verification of separately compressed coordinate laps

This is a verifier, not a subexponential constructor. A proposed canonical
lap and auxiliary histories can be checked in expected time polynomial in
their total grammar size, n, and the requested error exponent. The verifier
does not build the joint support word. Correct certificates are always
accepted when verification completes; an incorrect fixed certificate is
accepted with probability at most 2^(-lambda). A resource cap is inconclusive.

The [later local history counter](local-history.md) solves a construction
problem left open here. On a genuine packed lap it builds the individual
histories from n in time polynomial in n and the size of separate
occupancy grammars. It uses inverse sweeps to avoid requiring the
auxiliary grammars of this verifier. A subexponential size bound on the
occupancy grammars remains open.

The later [flow grammar obstruction](flow-grammar-obstruction.md) makes
this limitation concrete: short coordinate and pre-gate grammars can
require exponentially large ordinary flow grammars, even when the swept
coordinates are also short. Those examples are not temporal trajectories,
so the canonical promise remains open. An [exact modular arithmetic
filter](modular-pulse-filters.md) checks that example without materializing
its flow word and supplies a different construction target.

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

Once an identity's fingerprint is nonzero, a second useful operation is
available: locate an actual defective time. A substring of an SLP word
is a concatenation of O(g) existing subwords along its two boundary paths,
so its normalized fingerprint is computable without expansion. Bisect the
failed interval. If its left fingerprint is nonzero, retain the left half;
otherwise the right half must be nonzero, since z!=0 and the whole interval
was nonzero. After O(log T) divisions, evaluate the indicated operands at
that one time using exact grammar access. Their integer residual is nonzero.
This is an exact rejection witness; collisions can conceal a failure but
cannot fabricate one. Cyclic-shift intervals explicitly include the wrapped
initial symbol. A cap during this optional diagnosis preserves an already
established rejection, while a cap before deciding is inconclusive.

Write g for the total supplied DAG size, including all auxiliary streams.
The grammar scan and exact symbol counts cost polynomial work in g,n.
Fingerprinting needs O(g log T+n+log T+log(q^m)) field multiplications
with naive cached powering, plus polynomial expected field-construction
work. All field operands have O(log T+lambda+log n) bits, and log T=O(n).
This proves expected poly(g,n,lambda) bit complexity. The implementation
must charge allocated nodes and construction work as well as evaluation;
failed budgets must never produce an accepted partial count.
Optional defect localization also takes polynomial time in g,n,lambda.

Consequently, a constructor that produces such certificates in exp(o(n))
work with g=exp(o(n)) would give a randomized subexponential counter with
controllable error. This does not establish an always-correct exact
algorithm, nor the required constructor. Slack sequences are not assumed
to be cheaply obtainable by pointwise operations on compressed words.

This route avoids the [joint support annotation bound](annotated-circuit-obstruction.md)
by keeping all streams separate. It is a suitable target for candidate
generation, including learned proposals, because each rejected candidate
has a definite violated equation and acceptance has a proved error bound.

## Implementation and finite audit

The verifier is in [coordinate_lap_certificates.py](coordinate_lap_certificates.py).
The [audit](coordinate_lap_audit.py) writes
[reproducible results](results/coordinate-lap-certificates.json), including
seeds, finite-field moduli, allocated nodes, construction work, and source
hashes. Eight focused tests cover finite-field arithmetic and irreducible
counts, exhaustive small gate encodings, every stream's participation,
primitivity, malformed DAGs, budgets, and exact defect localization.
The combined related suite has 56 passing tests.

Canonical certificates agree with independent midpoint counts at widths
1--12,16,20. Selected allocated grammar sizes are:

| Width | Primitive period | All coordinate and auxiliary grammar nodes |
| ---: | ---: | ---: |
| 4 | 6 | 117 |
| 8 | 30 | 898 |
| 12 | 34 | 1,297 |
| 16 | 466 | 12,407 |
| 20 | 470 | 13,327 |

These certificates are obtained by a complete paid lap followed by balanced
word construction. They establish neither good compression nor faster
canonical synthesis.

A more demanding false-positive control uses the actual width-sixteen
canonical lap C and the foreign 132-cycle D starting at

```
(1,1,1,1,3,1,0,0,3,1,0,2,0,2,0,0).
```

Every prefix surplus attains zero on D, verifying its erodibility through
the [contact theorem](periodic-contact-transfer.md). Its head never exceeds
fourteen. Construct the proposed lap C D^267857, including the valid local
gate/slack streams for every row. Its length is 35,357,590 <= C_16, it starts
at R_16, and its head equals sixteen exactly once. It consists entirely of
Catalan erodible states. All local branch equations hold. There are exactly
two incorrect sweep transitions, at zero-based times 465 and 35,357,589.

Only 598 source sweeps and 135,148 explicit signal values are read; the
rest is built by grammar powering. The resulting certificate has 20,940
allocated nodes for 226 streams. Three recorded random checks reject it,
each locating time 465 with the exact head-advance residual -15. For the
first seed, verification plus localization uses 24,432 extension-field
multiplications, with field construction separately charged. No 35-million-
frame expansion occurs. One uniformly sampled transition would detect a
failure with probability only 2/35,357,590.

An intentional negative control forces z=1. It accepts this invalid lap:
the two join defects cancel in every aggregate over time. This illustrates
why totals alone and public fixed fingerprints are insufficient, while
remaining fully consistent with the fresh-random-point error theorem.
The actual characteristic is 53 and extension degree 16 at security 64;
the bound is below 2^(-64) for any one fixed incorrect certificate.

## An asymptotic separation from uniformly sampling transitions

There is also an explicit polynomial-size false-certificate family that
needs no complete reference lap. For n divisible by four, take the known
n-row root-expansion prefix

```
P_n(t) = (n-t, 1^t, 0^(n-t-1)),     0 <= t < n,
```

and the three-cycle D_n starting at (1,2,1,0)^(n/4). Each four-cell block
ends in zero at all three phases, so its boundary gate transmits nothing
and the blocks evolve independently. Set

```
r = floor((C_n-n)/3),       W_n = P_n D_n^r,       T = n+3r.
```

Here C_n-2 <= T <= C_n. The only bad sweep edges are at times n-1 and
T-1: the first would require a head of two but gets one; the closing
edge would require a head of one but gets n. All other edges follow the
physical rule. The initial root and unique head-n tests pass. All rows
are Catalan, and every prefix surplus attains zero somewhere in the
proposed word, since the root-expansion prefix contains the all-ones row.
The foreign rows are nonerodible; the erodible example above is a separate,
stronger finite control. The unclosed prefix also lets aggregate tests
reject this family. No obstruction to all cheap filters is claimed.

Building every coordinate and auxiliary stream from the n+3 explicit
source rows costs O(n^2) symbols. Each of O(n) streams adds O(log r)=O(n)
grammar nodes for the repeated block, so the entire certificate has
O(n^2) nodes and polynomial construction bit cost. Fingerprint verification
and exact defect localization therefore take polynomial time in n and
lambda for this family, despite T=Theta(C_n).

By contrast, s independent uniformly sampled transitions see one of the
two faults with probability at most 2s/T. Constant rejection probability
requires Omega(C_n) such samples. This comparison is restricted to uniform
time sampling, not adaptive tests that target the visible joins.

The audit includes widths 4,16,32,64. At width 64 there are 9,488 grammar
nodes and T=368479169875816659479009042713546948 frames. The checker finds
the defect at time 63 without expanding the word. This is an asymptotic
verification benefit for explicit false histories, not a construction
of the true canonical history.
