# Universal exchange and section transitions need exponential interfaces

**Result.** The full Catalan transition relation for exchange E, and for
every fixed map F=P^d A^q E, has exponential rank across some cut of
**every ordering of individual positional-binary input/output bits**.
Every binary tree over those bits has such a cut too. This includes the
actual sixteen-zero section map F=P^31 A^435 E.

The obstruction applies to explicit universal matrix-product tables,
weighted read-once representations, tree tensor networks, and exact
deterministic or nondeterministic read-once recognizers. The existing
cut-capacity argument extends it to dense universal contraction
interfaces in general tensor networks. All witness inputs have the
same head and the same supplied step duration.

This addresses the missing universal exchange interface in the
[joint-history compiler](joint-history-constructor.md). It does not
exclude canonical-only or erodible-only representations, counting over
a restricted domain, nonlinear implicit evaluation, different global
encodings, or scalar counting. Erodibility of the witnesses is **not
proved**. Every individual transition used here is polynomial-time
evaluable. No exponential canonical-period assumption or ETH is used.

## 1. Exchange contains an ordinary sweep power

Use zero-based coordinates. Let A_L be one left-to-right sweep on L
cells, R_a=(a,0^(a-1)), and J(x)=A(x+e_0). The exchange map is

    E(a,z)=J^a(0,z).

For every y in C_L and k>=0, there is an exact identity

    E(R_(k+1) || y) = 1^k || A_(L+1)(1 || A_L^k y).       (1)

Here repeated symbols denote cells, and || is concatenation. Input and
output both have width L+k+1.

To prove (1), zero the head of R_(k+1)||y. For 0<=t<=k,

    J^t(0^(k+1) || y) = 1^t || 0^(k+1-t) || A_L^t y.     (2)

An injection pushes through the leading ones, freezes one more one, and
leaves at least one separating zero for each of these first k steps.
The suffix therefore undergoes exactly one independent sweep per step.
At the final injection the remaining zero receives one unit, so the
suffix update is precisely A_(L+1)(1||A_L^k y). This proves (1), including
k=0. The input is Catalan by concatenation; the right side is Catalan
because 1||A_L^k y is Catalan and the leading ones are balanced.

This is an embedding identity, not a speedup for computing A^k y.

## 2. A positive buffer survives fixed post-sweeps

Let [p,r] be an interior interval of a state, with

    2<=p<=r<=N-2,

whose occupancies are all at least two. One ordinary sweep A, or one
tail sweep P that omits the first gate, leaves [p+2,r] unchanged.
Empty intervals make no assertion. At the gate immediately to the
left of p there are three possibilities:

- A positive push gives cell p one unit. Every cell in the interval
  then receives and emits one unit, leaving its original occupancy.
- A zero leaves p alone. Cell p emits one unit and decreases by one;
  every later cell receives and emits one.
- A singleton pulls cell p left, leaving zero at p. Cell p+1 then
  emits one unit without receiving one; all cells from p+2 onward
  receive and emit one.

The upper bound r<=N-2 ensures that each protected cell has an outgoing
gate. The argument applies to P as well because p>=2 puts the required
incoming gate inside that sweep.

Now take a family identical outside a data interval [s,r], with data
values two or three, and a common positive buffer [p,s-1]. If

    s>=p+2T,

then any fixed word of at most T ordinary/tail sweeps preserves every
data value and leaves all other coordinates independent of the data
signature. Induct using the protected interval [p+2t,r] after t steps.
At a protected data cell of original value v, the carrier is v+1>=3;
its gate emits v and passes exactly one unit right. Consequently no
signature dependence leaks into the cells following the data interval.
Left-to-right causality prevents dependence in the preceding cells.

## 3. Transport witnesses inside exchange

We reuse the proved separated-hole transport family from
[the layout-independent power theorem](layout-independent-rank.md#2-realizing-all-translations-at-one-fixed-power-and-width).
Fix a corridor length m>=1, a power k>=5m+1, and inner width

    L=4k+11m+16+padding,      padding>=0.

For a shift 1<=H<=2m-1 and e selected positions in a length-m data
word, put two or three at the selected sites, with exactly floor(e/2)
threes. All unselected sites contain two. There are

    B=binomial(e,floor(e/2)) >= 2^e/(e+1)                  (3)

signatures. The source u_sigma starts with

    R_4 || 2^(k+3) || D_sigma || (2,2,0)^H || 2^(k+3),

then has the mass-balancing zero completion and padding ones specified
in the earlier theorem. Let b=k+7 be the data start and set
v_sigma=A_L^(-k) u_sigma. Both states are Catalan. The transport theorem
gives:

- u_sigma varies only at the selected positions b+i;
- v_sigma varies only at positions b+i+H;
- the length-m data word in v_sigma is exactly D_sigma at b+H;
- every other coordinate is constant across the signatures.

The fixed signature weight is essential: it keeps the zero completion
and padding independent of sigma.

Set a=k+1 and use (1):

    X_sigma = R_a || v_sigma,
    Z_sigma = E(X_sigma) = 1^k || A_(L+1)(1 || u_sigma).   (4)

The one extra sweep in (4) preserves D_sigma and its localization.
Indeed, the R_4 prefix and the first two in the following buffer absorb
the initial disturbance. Starting at physical coordinate a+5, all cells
through the end of D_sigma are at least two; the data start at

    s=a+b=2k+8,        s-(a+5)=k+2.                      (5)

All variation in Z_sigma is at s+i. All variation in X_sigma is at
s+i+H. Both are Catalan. For exchange alone both endpoints also have
the known root colors chi=eta=0. We do not impose those colors on the
output after arbitrary post-sweeps.

Let T=d+q. Choose

    k=5m+2T+1.

The buffer in (5) is longer than 2T. Section 2 therefore applies to
the q ordinary sweeps followed by d tail sweeps. In

    Y_sigma = P^d A^q Z_sigma = F_(d,q)(X_sigma),          (6)

the same data word remains at s, and all other coordinates are
signature-independent. All input/output words have width

    N=L+a=36m+10T+22+padding.                             (7)

Every X_sigma has head a; its family step duration is a+T. Thus even
conditioning the relation on that head or supplying its exact duration
leaves the witness family intact.

## 4. An identity minor across every balanced bit cut

Encode each occupancy using ceil(log2(N+1)) positional-binary bits,
with separate variables for input and output. Before any cut or shift
is chosen, designate these 2m variables:

    output LSB at s+i,       0<=i<m;
    input  LSB at s+j,       m<=j<2m.                    (8)

Let S be any subset of all bit variables containing between 2m/3 and
4m/3 of these marks. If l marks from the first group and r from the
second lie in S, the number of opposite-side pairs is

    l(m-r)+(m-l)r >= 4m^2/9.

Group by the displacement H=j-i and by the side containing the output
mark. There are at most 2(2m-1) groups, so one has e>m/9 pairs. Use its
shift and selected positions in section 3. This is exactly the earlier
combinatorial selector; k, N, s and all marked variables were fixed
before choosing the cut.

The binary encodings of two and three differ only in their least
significant bit. Every varying input bit is therefore on one side of S,
and every varying output bit is on the other. All remaining bits are
constant across the signature family, regardless of how S splits the
higher bits of any occupancy.

Splicing the S assignment from diagonal witness sigma with the
complementary assignment from diagonal witness tau gives exactly
(X_sigma,Y_tau), or the reverse signature assignment. Both words are
complete Catalan witnesses; no invalid occupancy or invalid mass is
introduced. By (6) the pair satisfies the transition relation exactly
when sigma=tau, since the preserved data distinguish all outputs.
Thus the cut matrix contains an identity submatrix of size

    B >= 2^(m/9)/(m+1).                                  (9)

Its rank is B over every field. The conclusion holds for every extension
of the relation to invalid binary inputs, because every entry of this
minor lies inside the promised Catalan input/output domain.

For the natural paired-column cut immediately after the first m cells
of the marked corridor, all first-group marks are on one side and all
second-group marks on the other. The shift H=m gives e=m, hence the
stronger bound B=binomial(m,floor(m/2)) there.

## 5. Representation consequences and their scope

Every linear order of the individual bits has a cut immediately after
m marked variables. Every binary tree over the bits has an edge with
between one third and two thirds of the marked leaves on each side,
by the weighted-centroid argument. Apply (9) at those cuts.

An exact linear matrix-product or tree representation factors the cut
matrix through its bond space, so that space has dimension at least B.
This includes position-dependent factors and signed coefficients.
An exact nondeterministic read-once recognizer needs at least B cut
states: choose one accepting path for each diagonal witness; sharing a
cut state would allow splicing two paths to accept a valid off-diagonal
input. Ambiguous acceptance does not avoid the argument. Deterministic
ordered decision diagrams are included.

For fixed d,q and any sufficiently large N, choose

    m=floor((N-10T-22)/36)

and use the remaining width as padding. Every bit order and binary tree
therefore has a lower bound

    B >= 2^(N/324-O(log N)).                              (10)

The constant hidden in (10) can depend on fixed T. The natural paired
column cut instead gives 2^(N/36-O(log N)). For E, the width in (7) is
36m+22+padding. For the actual F_(31,435), it is 36m+4682+padding.
Physical section states have sixteen additional cells; this fixed
offset does not change exponential growth in physical width.

The [general-network cut-capacity proof](bit-layout-rank.md#3-general-tensor-networks-a-cut-capacity-bound)
also applies verbatim: with each bit supplied at a selector tensor,
any network partition having a balanced set of marks must have the
product of crossing bond dimensions at least B. Every binary contraction
plan exposes such an interface, so some dense intermediate array, or
explicit universal list of boundary-response functions, has at least B
entries. A network can still have a polynomial graph description.
This does not bound sparsity after fixing one particular input,
value-dependent rewrites, or implicitly represented response functions.

The quantifier is **universal over the full Catalan residual domain**.
The witnesses need not lie on the canonical cycle, and their erodibility
is not established. Prepending R_a is not in general an operation that
preserves erodibility, so (4) must not be used to claim that promise.
The theorem also does not cover a different global encoding, a
canonical-only compiler, a scalar count, or the weaker relation needed
only for a particular filter projection. Those are substantive escapes.

In particular, the result is not a lower bound for the cost of evaluating
E or F on a single input. Each has O(N^2+TN) straightforward gate work,
and constructing any one witness here is polynomial as well.

## 6. Finite verification and work accounting

The [audit](results/section-transition-rank.json) independently evaluates
(1) for every Catalan state of widths 1..8 and powers 0,1,2,5,9:
10,275 checks. Literal exchange uses 45,210 injection sweeps and 604,502
gates; evaluating the right side separately uses 306,527 gates.

Transition-minor checks comprise:

| Family | Cuts | Signatures evaluated | Valid cross pairs |
| --- | ---: | ---: | ---: |
| Exchange, natural cuts m=1..8 | 8 | 147 | 6,675 |
| Exchange and F_(2,3), all balanced six-marker cuts | 100 | 152 | 264 |
| Actual F_(31,435), natural and shuffled bit/tree cuts | 6 | 16 | 56 |

All signature families in the first two rows are enumerated completely.
For the actual map, m=4 is complete; the larger cuts check two signatures
each. At N=6993 and m=64, the proof gives a natural-cut identity minor
of size 1,832,624,140,942,590,534; only two signatures and four cross
pairs are evaluated. The audit does not claim to enumerate that minor.

Across the 315 transition signatures, constructors use 25,052 inverse
sweeps (76,222,560 flux evaluations), 125,205 wrapper-sweep gates, and
40,746,376 post-sweep gates. Separate literal Family.step verification
uses 134,896,323 gates. For each cross, the audit decodes the spliced
bits, checks Catalan validity and exact equality to the appropriate
complete witness endpoints, then compares with the independently
verified image. It does not rerun the transition for each off-diagonal
cross. These are counted categories, not a complete runtime model.

Seven focused tests also check (1), every small balanced marker cut,
the natural-cut minor, the actual map and common clock, a shuffled bit
order and tree, width parameters, and the positive-buffer lemma under
mixed A/P words. All seven passed. The JSON records seven source hashes,
per-signature work, layout hashes and full-versus-sampled audit status.

~~~sh
python -m unittest test_section_transition_rank
python section_transition_rank_audit.py results/section-transition-rank.json
~~~

The resulting research priority is to prove a small joint patch-area
bound for the ordinary-sweep constructor, or to give a restricted-domain
section compiler with an explicit construction and aggregation bound.
A short point evaluator or a supplied step clock does not provide the
missing universal interface. Unrestricted subexponential counting
remains open.

