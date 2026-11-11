# Scalar clock obstructions inside the erodible root domain

Write I=A^-1 and let tau(x) be the first positive inverse terminal-one
time. For a section target y ending in one, q(y)=tau(y) is its endpoint
fibre cardinality. Let D_n be the erodible Catalan states with chi=eta=0.

**Section-clock theorem.** At every width n>=7, two section targets in
D_n are coordinatewise congruent modulo two but have opposite clock
parities. Therefore no exact q formula on this domain can be an
integer-coefficient polynomial, of any degree. More generally it cannot
be an arithmetic circuit built from integer constants, addition,
subtraction, and multiplication, of any size or depth. Constants and
programs may depend on width. The obstruction also applies to rational
expressions N/D with integer coefficients and D odd on both witnesses.

This concerns the **scalar clock itself**, independently of endpoint
representation bounds. It uses only erodible inputs, unlike the earlier
[ordinary real polynomial degree bound](scalar-fibre-polynomial.md).
The formula classes are different: arbitrary rational coefficients,
integer-valued rational polynomials, division by even numbers, tests,
floors, and general piecewise formulas are not excluded by this theorem.
It is not an arithmetic-circuit size bound or a counting-time lower bound.

**Interior-wait theorem.** For any m>=2 and n>=m+5 there are x,z in D_n
with x=z modulo m but tau(x)=m and tau(z)=m-1. Thus even an arbitrary
nonlinear function of the occupancy residues modulo m cannot recover
the inverse wait modulo m on this domain.

As a further consequence, for n>=9 a rational polynomial that is
integer-valued on the entire nonnegative integer lattice and equals tau
on D_n must have total degree at least the largest power of two not
exceeding n-5. This is greater than (n-5)/2. The global integer-valued
assumption is essential; this is not a degree theorem for arbitrary
real or rational polynomials on D_n alone.

All three statements grant domain membership. The witnesses are root
concatenations and have known short clocks. None proves that long
canonical clocks are intrinsically hard, or excludes a canonical-only
formula. No exponential-period hypothesis is used.

## 1. A short section witness and an exact positive control

The width-seven targets

    a=(4,0,0,0,1,1,1),       q(a)=4,
    b=(2,0,2,0,1,1,1),       q(b)=13                         (1)

are congruent modulo two. Both are concatenations of roots, hence
erodible by [root-append closure](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core),
and both satisfy the known root colors. The minimum-clock theorem gives
q(a)=4. The other clock belongs to an all-length positive control:

    q(R_2 || R_2 || 1^L) = 2L+7,       L>=3.                (2)

Here R_j=(j,0^(j-1)). The following direct identities prove (2). For
1<=t<=L-1, the inverse iterate is

    (t,1,1,1,2,1^(L-1-t),0^t).

At t=L+j, for 0<=j<=3, it is

    (L+j,1^(3-j),0^(j+1),1,0^(L-2)).

Put N=L+4. At time L+3 the state is

    z_0=(N-1,0,0,0,0,1,0^(N-6)).

Five further inverse sweeps give the following first six cells; all
remaining coordinates are zero:

| Step | First six cells |
| ---: | --- |
| 0 | N-1, 0, 0, 0, 0, 1 |
| 1 | 1, N-2, 0, 0, 0, 1 |
| 2 | 2, 0, N-3, 0, 0, 1 |
| 3 | 1, 1, 1, N-4, 0, 1 |
| 4 | 2, 1, 1, 0, N-5, 1 |
| 5 | 3, 1, 0, 0, N-4, 0 |

Every displayed positive-time state has last coordinate zero because
N>=7. The last state is (3,1,0,0)||R_L. The root-append inverse identity

    I^j(u||R_h)=B^j(u)||R_(h-j),       B(u)=I(u||1),

gives its first terminal one after exactly L-1 further sweeps. The total
is (L+3)+5+(L-1)=2L+7. This proves (1) at L=3 as well.

Equation (2) is a useful closed scalar rule and a verification control.
Its clock is only linear in width. Adding it as a traversal leaf cannot
by itself overcome the [clock-conservation obstruction](inverse-silence-counting.md).

## 2. Padding preserves the conflicting clocks

For n>=15 put K=n-7>=8 and prepend the same root R_K to a and b.
Root concatenation again proves erodibility, and the first four cells
are inside chi=eta=0. The inputs remain congruent modulo two.

Until time K-1, the isolated prefix R_K ends in zero except at its
final time K-1. Since the inverse sweep processes the boundary before
the prefix, the first boundary interaction with the suffix can occur
only on step K. It first changes the first suffix cell. The inverse
sweep's [radius-one local rule](physical-power-rank.md) propagates that
change at most one suffix cell to the right per later step. The last
cell of this width-seven suffix cannot differ before step K+6>=14.
Both first hits, at 4 and 13, are therefore preserved exactly.

For 7<=n<=14, use the two targets

    v || R_4 || 1^L,       v || R_2 || R_2 || 1^L.

The following small gate certificates fill the remaining widths. Each
listed v is itself a root concatenation; both complete targets have
chi=eta=0. The audit checks every step before each first hit, not just
the displayed terminal values.

| n | Common prefix v | L | First clock | Second clock |
| ---: | --- | ---: | ---: | ---: |
| 7 | empty | 3 | 4 | 13 |
| 8 | empty | 4 | 6 | 15 |
| 9 | 20 | 3 | 4 | 17 |
| 10 | 20 | 4 | 6 | 19 |
| 11 | 111 | 4 | 6 | 13 |
| 12 | 2020 | 4 | 6 | 23 |
| 13 | 600000 | 3 | 4 | 21 |
| 14 | 111120 | 4 | 6 | 17 |

Reduction modulo two commutes with integer addition and multiplication,
so any integer polynomial or such straight-line circuit has congruent
outputs at these congruent inputs. This contradicts the clock parities.
For N/D with D odd, reduction and division also commute modulo two, so
the same contradiction applies. There is no degree or size assumption.

Division by two is a real escape: on the padded pair alone,
22-9*x_(K+1)/2 fits the two clocks exactly. This is not a universal clock
formula, but prevents extending the obstruction to arbitrary rational
coefficients or to integer-valued functions merely because their
outputs on the promised domain are integers.

## 3. Every fixed residue alphabet loses interior wait information

For n>=m+5 let k=n-m-1>=4 and set

    x=R_k || R_(m+1),
    z=R_k || R_1 || R_m.                                    (3)

Both are root concatenations with the joint root colors zero. Their only
differences are +m and -m in the first two cells of the last m+1 cells,
so their occupancy vectors agree modulo m. Their inverse waits are
respectively m and m-1: the root-append identity gives the first inverse
terminal-one time of any u||R_h as h-1 when h>=2. This directly applies
to both states, with no membership traversal or period computation.

The residues of the clocks are 0 and m-1. This proves the interior-wait
theorem for arbitrary nonlinear residue decoders as well as arithmetic
formulas. It does not apply to decoders retaining quotients, full
occupancies, history, or a modulus growing enough to distinguish the
coordinates.

## 4. A degree obstruction for globally integer-valued polynomials

Let P in Q[X_1,...,X_n] have total degree d and take integer values at
every point of the nonnegative integer lattice. Its multivariate Newton
expansion has the form

    P(X)=sum_(|alpha|<=d) c_alpha product_i binom(X_i,alpha_i),
    c_alpha=(Delta_1^alpha_1 ... Delta_n^alpha_n P)(0) in Z.

Integer finite differences give the stated integral coefficients;
the binomial basis is triangular by degree, so this expansion has the
same total degree bound. For M=2^r and 0<=j<M,

    binom(a+M,j)=binom(a,j) modulo two.                      (4)

Indeed (1+T)^M=1+T^M over F_2; comparing coefficients below degree M in
(1+T)^(a+M) proves (4). Repeating it shows that binom(a,j) modulo two
depends only on a modulo M for nonnegative a. Thus if d<M, the entire
Newton expansion is congruence-preserving from coordinate residues
modulo M to the output modulo two.

Choose M as the largest power of two <=n-5 and apply (3) with m=M.
The inputs agree modulo M, but their clocks M and M-1 have opposite
parity. Therefore d>=M>(n-5)/2. A globally integer-valued polynomial
decoder of degree d in
globally integer-valued polynomial features of degree at most e is
itself globally integer-valued with degree at most de; it requires
de>=M under the same exactness assumption.

This proves neither exponential sparse circuit size nor an ordinary
real-polynomial degree bound on the erodible promise. Low-degree
polynomials with arbitrary rational coefficients need not satisfy the
global integer-valued hypothesis. The earlier full-Catalan degree bound
and the present erodible-domain statement must be kept separate.

## 5. Research consequence

The direct scalar interface escapes the endpoint rank barriers, but it
still needs enough arithmetic expressiveness to distinguish these
erodible witnesses. Increasing the degree or depth of a congruence-
preserving integer formula cannot repair it. Exact division, piecewise
rules, richer features, or a narrower proved domain remain candidates.
The goal remains a long-time rule or aggregate count on the actual
canonical-derived waits; the short witnesses do not establish its
impossibility.

Constructors are in `scalar_clock_congruence.py`. The focused tests check
literal first hits with independent forward-gate inversion, joint colors,
small-domain erasure membership, the all-L positive control, and the
binomial congruence, including its failure at degree M.

```sh
python -m unittest test_scalar_clock_congruence
```

## 6. Reproducible certificates and charged work

[`scalar_clock_congruence_audit.py`](scalar_clock_congruence_audit.py)
writes [`results/scalar-clock-congruence.json`](results/scalar-clock-congruence.json).
It verifies 61 section pairs through width 1000, nine interior pairs
through width 1000, and 64 instances of (2) through L=1000. The small
certificates retain their complete inputs, endpoints, and positive-time
terminal words. Larger certificates retain constructor parameters and
hashes, so their size does not scale with every state visited.

The audit charges 9258 inverse sweeps and 3350706 inverse gates. Every
inverse step is independently checked by one forward sweep, charged
separately with the same totals. Small-domain erasure checks consume
another 699 sweeps and 7066 gates. Large-input membership is supplied by
the root-concatenation proof and checked syntactically, with no uncharged
membership search. All first hits are at most linear in the audited
width; no long canonical label is claimed to have been computed.

Six focused tests pass, including exact accounting and the first-hit
terminal words in the small certificate. Reproduce the artifact with:

```sh
python scalar_clock_congruence_audit.py results/scalar-clock-congruence.json
```
