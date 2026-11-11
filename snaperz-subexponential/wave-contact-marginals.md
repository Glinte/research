# Wave contacts reduce to consistent signed marginals

**Theorem.** Take any collection of the explicit occupancy-four waves,
and for each chosen wave concatenate one copy at every temporal phase.
The resulting ordinary Snaperz cycle has a saturated contact lattice,
even when the component periods have arbitrary common factors. Its entire
integer lattice is given by residue-class equations involving pairwise
gcds. Its rank also has a gcd formula, with no product-orbit traversal.

This extends the [coprime product result](contact-product-lattices.md)
on a particular unbounded-period family. The mathematical connection is
to **compatible signed integer marginals** on a Chinese-remainder product
space. Negative coefficients are permitted because the object is a row
lattice, not a probability distribution or a nonnegative semigroup.

These wave products are silent and nonerodible. The theorem neither proves
the general erodible contact conjecture nor computes canonical periods.
Their periods are already supplied by the proved wave formula. This is
a constructive mathematical detour, not a new subexponential counter.

## 1. The family and its contact coordinates

Let X_w(t) be the [proved wave](bounded-four-waves.md) of width w>=5.
Its primitive period is

    p = 3w-8 = 3r+1,       r=w-3.

Its only possible proper balanced prefix has length one; its terminal
cell is always zero. Inspecting the exact wave formula gives

    h_p(t) = [X_w(t)_0=1]
           = [the representative t mod p belongs to {2,5,...,p-2}]. (1)

The outgoing part and the returning packet both leave the head in the
background phase t-1. The sole correction at the final phase raises the
head from three to four, changing neither side of (1). The contact row
is therefore e_w+h_p(t)e_1, as in the earlier wave-contact lemma.

For widths w_1,...,w_b, put p_i=3w_i-8 and form

    Y = concatenation over i of
        X_(w_i)(0) || X_(w_i)(1) || ... || X_(w_i)(p_i-1). (2)

Repeated widths are allowed. Every block is balanced and silent, so
all block boundaries are inert. The width and primitive period are

    N = sum_i w_i p_i,       P = lcm_i p_i.               (3)

Since every p_i is coprime to three, P is too. The contact row at time t
has a common endpoint indicator E and one head coordinate per block:

    R_t = E + sum_i sum_(j=0..p_i-1) h_(p_i)(t+j) H_(i,j). (4)

The supports of E and all H_(i,j) are disjoint and primitive. Their span
is a primitive direct summand of Z^N. Inside it, denote an arbitrary
integer vector by endpoint coordinate a and head arrays z_(i,j).
All other physical coordinates must vanish, and all block endpoint
coordinates must equal a.

## 2. Exact integer membership and rank

**Membership theorem.** A vector with the physical zero/equal-endpoint
constraints just specified belongs to the contact row lattice L(Y)
if and only if both of these hold:

    sum_j z_(i,j) = ((p_i-1)/3) a                 for each i;       (5)

    sum_(j=c mod g) z_(i,j) - sum_(j=c mod g) z_(k,j)
        = ((p_i-p_k)/(3g)) a,
        g=gcd(p_i,p_k), 0<=c<g,                  for each pair i,k. (6)

The coefficient in (6) is an integer: p_i-p_k is divisible by three
and by g, and g is coprime to three. These are exact integer equalities,
not modular necessary tests. In particular their common kernel is
saturated, so L(Y) is saturated in Z^N.

Its rank is

    rank L(Y) = sum_(d divides at least one p_i) phi(d)
              = sum_(nonempty J subset {1,...,b})
                  (-1)^(|J|+1) gcd(p_j : j in J).        (7)

Consequently

    Z^N / L(Y) = Z^(N-rank L(Y)).                        (8)

There is no torsion. With one complete phase group the rank is p. With
two groups it is p+q-gcd(p,q), including the equal-period case.
Equation (7) is used as an identity; the implementation merges equal
gcds instead of enumerating every subset.

## 3. A three-time filter is unimodular on zero-sum coefficients

Let S cyclically shift a temporal word of length P, where gcd(P,3)=1,
and let U=I+S+S^2. On the integer lattice

    I_P = {lambda in Z^P : sum_t lambda_t=0},

U is an automorphism over the integers.

Here is an elementary constructive proof. Given a zero-sum word mu,
solve U lambda=mu in the convention

    lambda_t+lambda_(t-1)+lambda_(t-2)=mu_t.

Subtracting adjacent equations gives

    lambda_t-lambda_(t-3)=mu_t-mu_(t-1).                  (9)

Starting with lambda_0=0, the step-three tour visits every index exactly
once. It defines integer provisional values satisfying (9), including
the closing equation because the right sides sum to zero. The residual
U lambda-mu is therefore a constant integer c. If T=sum lambda, then
Pc=3T. Coprimality forces P|T. Subtracting T/P from every provisional
value gives an integer zero-sum solution. Uniqueness follows from (9):
a homogeneous solution is constant, hence zero on I_P.

This inverse is O(P) if expanded. The implementation includes it only
as an explicit verification helper. The lattice constructor below does
not expand the product period or call this inverse.

The special wave word satisfies the stronger local identity

    h_p(t)+h_p(t+1)+h_p(t+2) = 1-[t=p-1 mod p].          (10)

Its ones have consecutive gaps three, with one closing gap four, proving
(10). It remains valid when lifted to any multiple P of p.

Let D_h be the integer lattice generated by differences of the reduced
head rows in (4), and D_delta the corresponding difference lattice of
the residue-incidence rows

    delta_(i,j)(t) = [t+j=p_i-1 mod p_i].

Differences are exactly combinations with coefficient word in I_P.
Applying (10) to such a word kills the constant term. Since U maps I_P
onto itself, it proves

    D_h = D_delta.                                      (11)

The minus sign from (10) does not change an integer lattice. This is
an equality of integer lattices, not just of rational spans or sampled
ranks in finite characteristics.

The constant endpoint coordinate in (4) matters. With h(0) denoting the
full head row at time zero, the reduced contact lattice is exactly

    {(a, a h(0)+v) : a in Z, v in D_delta}.              (12)

For a single complete wave group, its head-only circulant has index r:
its row differences span all zero-sum integer vectors, and each row has
sum r. Hence its integer span is exactly the vectors of sum divisible by r.
The endpoint coordinate retains the relation sum_j z_j=r a and removes
that apparent torsion from the full contact lattice. Discarding that
coordinate would give the wrong conclusion.

## 4. Consistent integer marginals have an integer extension

Reindex time by s=-1-t modulo P. A residue-incidence row now records the
single residue s mod p_i in each group. Thus a coefficient word lambda
of total zero gives arrays v_i consisting of its marginals modulo p_i.
Necessarily every array has total zero, and for every pair their marginals
modulo gcd(p_i,p_k) agree.

These necessary conditions are also sufficient over the integers.
Factor P into prime powers and use CRT to write its residues as a product
of prime-power digit coordinates. Reduction modulo a divisor p observes
the initial digits for each prime. Define E_p to extend an array modulo p
to this full product by putting every missing digit at zero. It is an
integer linear map and reduction M_p satisfies M_p E_p=I. For g=gcd(p,q),

    M_q E_p = E_(g to q) M_(p to g).                    (13)

Both sides retain just the common digits and put the other q-digits at
zero. This proves (13) without a choice of real or rational weights.

Construct a joint signed array inductively. Start with lambda=0. When
adding a required marginal v_p, let d=v_p-M_p lambda and update

    lambda <- lambda + E_p d.                           (14)

This sets its p-marginal correctly. If a q-marginal was already correct,
compatibility makes the marginal of d at gcd(p,q) zero. Equation (13)
then shows that (14) leaves that q-marginal unchanged. Total mass remains
zero. Induction gives the required integer extension for arbitrarily
many overlapping moduli, including cycles of overlaps.

This is a proof of existence; expanding lambda may cost P coordinates.
The membership algorithm only checks the marginals and never constructs
that P-entry extension. Nonnegative extensions need not exist; no such
condition is required for an integer row lattice.

Therefore D_delta is exactly the zero-total, compatible-marginal lattice.
Substitute v_i=z_i-a h_(p_i)(0) in (12). Each h_(p_i)(0) has total
(p_i-1)/3. For any common divisor g of p and q,

    sum_(j=c mod g) h_p(j) - sum_(j=c mod g) h_q(j)
        = (p-q)/(3g),                                  (15)

independently of c. To see this, extend the shorter index interval to
the longer. Its length |p-q| is a multiple of 3g, and each block of 3g
consecutive indices contains exactly one index satisfying j=c modulo g
and j=2 modulo three. Equations (5)--(6) now follow, proving sufficiency
and necessity.

## 5. Why the rank is a union of divisor sets

The row rank of the residue-incidence matrix equals the dimension of
the sum of the spaces of p_i-periodic functions on Z/PZ. Over the complex
numbers, that space has as a basis exactly the characters whose orders
divide at least one p_i. There are phi(d) characters of order d. This
gives the first expression in (7), and inclusion-exclusion gives the
second, since the number with order dividing every p_j in a subset is
their gcd. Complex and rational ranks agree for this integer matrix.

Taking differences removes its common constant direction, reducing rank
by one. Equation (12) restores exactly one direction through the endpoint
coordinate. This proves (7) for the physical contact matrix. Saturation
also implies this rank over **every** field, including characteristics
dividing one or more of the periods; no Fourier argument in those
characteristics is needed.

### Arbitrary phases at one width

There is a useful corollary without the complete-phase requirement.
Take any nonempty product of waves of the same width, at arbitrary
phases, and let s be the number of distinct phases represented. Its
contact lattice is saturated with rank min(s+1,p).

Equal phase copies have equal head coordinates. If all p phases occur,
the remaining condition is sum over distinct head coordinates = r a.
If fewer phases occur, those distinct head coordinates are free. Indeed
the selected residue-incidence rows include each coordinate vector and,
when a phase is omitted, also zero. Their differences then span Z^s.
When all phases occur their differences instead have total zero. Apply
(11)--(12) and restore the duplicated columns.

This does not assert saturation for arbitrary partial phase selections
at several different widths. The complete-group proof uses all entries
of each marginal. Nor does it contradict the previous native torsion
families, whose head words do not satisfy the wave identity (10).

## 6. Constructor and finite verification

[CompletePhaseWaves](wave_contact_marginals.py) computes N, P, the rank,
and the exact integer membership test. It accepts arbitrary integer
phases for contact-coordinate queries, and has explicit caps for full
physical or reduced-row materialization. Symbolic metadata requires no
ordinary sweep and no factorization of the periods.

Let M=sum_i p_i, and let D be the number of gcd values retained during
rank construction. Merging the inclusion-exclusion coefficients takes
O(bD) gcd/dictionary operations, with D at most the sum of the input
divisor counts. The coefficients have O(b) bits. Exact membership uses
O(bM) integer additions/comparisons and O(b^2) gcds on the explicit
head arrays. Integer bit costs are additional; there is no unit-cost
claim for unbounded coordinates. Contact-coordinate access costs O(b)
arithmetic operations, and full state output costs O(N) coordinate work.
Operation and gcd-record caps are explicit and never produce a guessed
answer when exceeded.

Twenty-five related tests pass. The [audit](wave_contact_marginal_audit.py) independently checks:

* all component cycles at widths 5 through 75, including their contact
  words, distinct phases, silence and occupancy cap;
* ten complete physical products, including noncoprime periods 10/16,
  nested periods 7/28/49, repeated widths, and the overlapping triple
  10/22/55;
* 1,600 signed membership cases against independently constructed
  Euclidean integer bases, and ranks modulo 2,3,5,7,11;
* 1,080 integer inverse-filter words through period eighty;
* large symbolic products and capped materialization.

The overlapping triple 10/22/55 has rank seventy. Its gcd overlaps
2,5,11 form a triangle, so pairwise-coprime or tree-shaped gluing is not
being silently assumed. The signed extension proof is needed here.

Independent component checking costs 7,952 sweeps and 399,588 gates;
product checking costs 1,480 sweeps and 643,225 gates. There are 1,052,245
contact-coordinate scans. Integer elimination, modular ranks, constructor
work and inverse-filter checks have separate ledgers in the
[artifact](results/wave-contact-marginals.json), with ten source hashes.

### A large overlapping product without its orbit

Choose prime CRT axes 2,5,11,17,23,29,41,47 and use all 28 pair products
as wave periods. Every such period is one modulo three. The resulting
complete-phase product has

    physical width N = 3,981,107;
    primitive period P = 2,403,527,830;
    head coordinates M = 12,463;
    contact rank = 11,434;
    contact quotient = Z^3,969,673.

The independent rank calculation is

    1 + sum_i (q_i-1) + sum_(i<j) (q_i-1)(q_j-1),

the constant, single-axis and pair-interaction dimensions of these
marginals. It agrees with the gcd constructor. A signed combination of
four directly constructed contact rows passes exact membership, and
112 coordinate queries check symbolic access. This control uses 406,430
selected operations for metadata, those rows, membership and coordinate
queries, with zero physical sweeps or literal orbit phases traversed.
The four formula-derived rows are charged; no complete orbit table is built.
The ten small physical controls separately validate the formula.

A second symbolic control has input widths above 10^100 and constructs
only metadata and one contact coordinate. The explicit inverse-filter
helper is not used in either large control.

## 7. Scope and continuation

This proves a broad positive closure theorem for a supplied physical
family, despite noncoprime synchronization. It explains why those wave
products remain saturated while the different native head profiles can
create torsion. The general erodible contact conjecture remains open:
these products retain silent prefixes and missing contact columns.

The subsequent [odd-cycle selection theorem](odd-cycle-wave-contacts.md)
settles a different question: selected phases from multiple groups can
have torsion (Z/2)^k for arbitrary k, already at occupancy cap four.
Its exact obstruction is an even head sum for each odd graph cycle.
This does not contradict the complete-phase result here: projection to
selected phase columns need not preserve saturation of an integer lattice.
The new families remain nonerodible and have no native-sector promise.

The canonical counting target remains the construction of compressed
controller returns with feedback, exact time and terminal parity. The
new gcd/marginal calculation requires the wave structure already proved;
it is not a reason to assume that canonical contact histories have that
structure. Retain it as a mathematical result and a tool for studying
specific periodic backgrounds, without enlarging wave catalogues as a
substitute for the missing canonical transformation.

```sh
python -m unittest test_wave_contact_marginals test_contact_lattice \
  test_contact_product_lattice test_phase_contact_torsion test_bounded_four_wave
python wave_contact_marginal_audit.py
```
