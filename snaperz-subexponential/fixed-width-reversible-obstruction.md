# Reversible finite features collapse even with a decoder fitted at each width

For false-positive filters, the later
[balanced-block theorem](balanced-block-filter-obstruction.md) gives a
stronger growing-size result: q=o(sqrt(n)) reversible deterministic
automata retain 4^(n-o(n)) foreign states if they accept O_n. It also
handles singular models satisfying a finite graph condition. The
oscillation theorem below remains useful for arbitrary real readouts
and quantitative total invariance error, a different conclusion.

The [uniform invertible-score theorem](uniform-invertible-score-obstruction.md)
required one readout across widths. For a **finite group**, that restriction
can be removed. The result below permits arbitrary readouts, arbitrary
training, and even a different pair of generators at each width when the
group has bounded size. It concerns invariance on the full Catalan domain.

**Theorem.** Fix a finite group G of order m and U,V in G. Write

    P(x)=U^(x_0) V ... U^(x_(n-1)) V,
    s_n(x)=f_n(P(x)),
    I_n=sum_(x in C_n) (s_n(Ax)-s_n(x))^2.

The readout f_n:G->R may depend arbitrarily on n. There are effectively
computable constants B,M,c,D such that, whenever n>=B+cM, putting

    t=floor((n-B-cM)/D),

gives the oscillation bound

    max_(x,y in C_n) |s_n(x)-s_n(y)|^2
        <= (m-1) I_n / 2^t.                           (1)

In particular, exact invariance at this **one width** forces a constant
score on C_n. For fixed generators, even subexponential total invariance
loss forces the oscillation to decay exponentially. No common readout
across widths is assumed.

One explicit choice is

    M=3*lcm(ord(U),ord(V)),
    C=U^-1 V U V^-1,       c=ord(C),
    q=max(2,c),             D=M(q+1),
    B=2^(16 m^2 M) <= 2^(48 m^3).                    (2)

The universal B is deliberately conservative. A finite certificate can
replace it by the maximum width of its saved witness edges, often much
smaller. This is an obstruction to scores and filters implemented by
finite reversible features, not a lower bound for general counting.

## 1. Keep the width residue in the sweep-constraint graph

For each r modulo M, form a graph with vertex set G. Every actual sweep
edge x->Ax at a width congruent to r contributes an undirected edge
between P(x) and P(Ax). Choose a spanning forest E_r of this graph,
retaining one literal Catalan witness for each forest edge. There are at
most m-1 edges per residue.

Every P(x), x in C_n with n congruent to r, is in the same component as
(UV)^n. To prove this, apply the arbitrary-readout finite-group version
of the uniform theorem to G times Z/M, with generators (U,0),(V,1).
The function assigning each (g,r) its component in the graph above is
uniformly sweep invariant. The theorem equates its values at
(P(x),n mod M) and ((UV)^n,n mod M). This argument uses the uniform
theorem on a graph-component label; it does not assume that f_n is
uniform or invariant at any other width.

Thus all products from any one C_n lie in a single component of E_r.
Let B be the largest width of the retained witnesses across all residues.
Empty forests need no witnesses and have maximum width zero.

## 2. Move every witness to the same supplied width

For any a>=1 the root R_(aM) has group product identity before its sweep
and product C afterward. Its swept last cell is zero. Therefore a prefix
consisting of c roots R_(a_i M), a_i>=1, has identity product before and
after the sweep, and its boundary with any following state is inert.

Such a prefix exists at every width kM with k>=c: take c-1 roots of
width M and one root of width (k-c+1)M. It lifts a witnessed edge of
width b to every n with n-b divisible by M and n-b>=cM, preserving both
group products. Consequently every edge of E_(n mod M) can be enforced
at width n once n>=B+cM. Exact invariance at that width alone makes
f_n constant on every component, proving the exact part of the theorem.

## 3. Replicate all forest constraints at one width

Use the two distinct neutral prefixes from the preceding theorem:

    B_0=R_M || R_(2M) || (R_M)^(q-2),
    B_1=R_(2M) || R_M || (R_M)^(q-2).

Both have width D, identity product before and after the sweep, and an
inert final boundary. For a forest witness x of width b, prepend t
independent choices of B_0 or B_1 and then a neutral c-root filler of
width n-b-tD. This filler exists because that width is a multiple of M
and is at least cM by the definition of t.

There are 2^t distinct width-n states for each forest edge. Families
belonging to distinct forest edges are disjoint: their ordered pairs of
input and output group products differ. A forest contains no repeated
unordered edge, so even opposite orientations cannot cause a collision.
Writing delta_e=f_n(P(Ax_e))-f_n(P(x_e)), this proves

    I_n >= 2^t sum_(e in E_(n mod M)) delta_e^2.        (3)

For two products from C_n, their unique forest path has length at most
m-1. Telescoping along it and applying Cauchy--Schwarz proves (1).
This controls total squared loss; sampled or average losses do not
satisfy (3) without accounting for the size of the domain.

## 4. An explicit finite bound and an orbit-free certificate search

The four-state binary sweep transducer supplies a finite construction of
all graph edges. A Dyck-word summary records

    (initial transducer state, final transducer state,
     input group product, emitted-output group product, width mod M).

There are at most K=16 m^2 M summaries. Empty words give identity
summaries. Concatenation multiplies the two group products and joins
matching transducer states. Wrapping a Dyck word as 1 w 0 uses the
corresponding two transducer transitions, multiplies the input product
by U and V, and increments the width residue. These operations generate
exactly the summaries of Dyck words.

For summaries starting in the initial state N, append the transducer's
terminal output to obtain P(Ax). Thus saturation computes the entire
finite graph without enumerating Catalan domains or canonical orbits.
The complete range of (P(x),(UV)^n,n mod M) is also finite: it is the
subgroup generated by

    (U^j (UV) U^-j, UV, 1),   0<=j<ord(U).

One may stop as soon as the witnessed forest joins every pair in this
range at its recorded residue. Incomplete searches remain inconclusive.

The implementation also accelerates a partial forest with inert root
prefixes R_L, 3<=L<=M+2. A witness with products (a,b) then supplies
products (U^L V^L a, U^(L-1) V U V^(L-1) b) at width increased by L.
Every retained edge is checked by a literal sweep. A bounded number of
these extensions is not assumed complete: the independent full-range
test must still pass before the certificate is accepted.

For the universal width bound, choose a derivation of a reachable summary
with minimum width and then minimum number of nodes. A root-to-leaf path
cannot repeat a summary: replacing the outer occurrence by the inner
one preserves the summary and decreases width or node count. The height
is at most K. Derivation nodes have at most two children; wrapping nodes
each contribute one to the width. Hence a witness of width at most 2^K
exists for every summary. Choose the forest witnesses from these, giving
B in (2). Each element order divides m, so M<=3m.

The certificate construction can be expensive. It proves an obstruction;
it is not proposed as a subexponential counter.

## 5. Consequences for exact and relaxed counting certificates

For exact invariant normalized scores, (1) forces s_n=1 throughout C_n
at large widths. The closed foreign prefix cycle through (1,2,1,0),
appended with ones, then forces the off-root clock loss J>=3 for every
clock. Thus it cannot meet J<1.

For the fully approximate certificate, assume B_score<=9/256,
s_n(R_n)>1/2, and I_n<1/2. The Booleanity bound at the root gives
s_n(R_n)>=3/4. Once 2^t>=32(m-1), equation (1) makes every score at
least 5/8. The same foreign cycle forces

    J >= 3*(5/8)^2 = 75/64 > 9/8,

contradicting the robust clock budget. This permits arbitrary clocks,
including clocks that vary with n or have unrestricted representations.
Indeed the clock differences telescope on the foreign cycle; its
residual sum is minus the sum of the scores, and Cauchy--Schwarz bounds
its squared residuals below by the cycle length times (5/8)^2. Score
invariance is not needed for this last step.
For m=1 the score is already constant and the same exclusion is direct.

The bounds are uniform over generator choices in a group of bounded
order, so refitting the generators as well as the readout does not help
a bounded architecture. They also give modest growing-size exclusions:

* Over a fixed finite field, invertible d(n)-dimensional letter matrices
  with d(n)=o(sqrt(log log n)) cannot supply either certificate at all
  sufficiently large widths, even with arbitrary n-dependent readouts.
* A reversible automaton on k(n) states with
  k(n)=o(log log n / log log log n) likewise cannot supply them.

Indeed the respective generated groups have order at most
|F|^(d(n)^2) and k(n)!, hence m=(log n)^o(1). Then B<=2^(48m^3)=n^o(1),
cM and D are (log n)^o(1), and t grows faster than log m. Both exclusions
follow from the bounds above. No period-growth hypothesis enters them.

These are not bounds for general weighted automata: singular transitions,
position-dependent transitions, larger growing models, and invariance
only on an erodible or canonical promised domain remain outside.

## 6. Sound Boolean filters retain exponentially many false positives

The oscillation theorem also gives a direct counting obstruction without
assuming that the filter is invariant or satisfies a clock certificate.
Let a Boolean readout f_n:G->{0,1} accept every state on the canonical
cycle. Write F_n for its number of accepted noncanonical states. For
n>=max(4,B+cM) and m>1, the same t as in (1) gives

    F_n >= min(3*C_(n-4), 2^(t-1)/(m-1)),              (4)

where C_k is the kth Catalan number. For m=1 the filter accepts every
state, so the first bound alone applies.

To prove this, on a foreign cycle the number of edges crossing between
scores zero and one is at most twice the number of accepted vertices.
There are no crossings on the canonical cycle. Since the scores are
Boolean, their total squared invariance loss therefore satisfies

    I_n <= 2 F_n.                                     (5)

If the filter rejects any state, its oscillation is one. Equations
(1) and (5) imply the second bound in (4). If it rejects none, consider
the three-state closed prefix cycle at width four. Concatenating any
of its three states with any Catalan suffix of width n-4 produces a
noncanonical state: the prefix keeps cycling independently, with first
coordinate at most three, and can never reach R_n. These 3*C_(n-4)
states are distinct, proving the first bound. The empty suffix at n=4
is permitted.

For fixed G,U,V, the lower bound in (4) is exp(Omega(n)). Indeed t grows
linearly in n, and C_k>=2^floor(k/2), by independently choosing each
two-cell Catalan block as (1,1) or (2,0) and appending (1) when needed.
The constants can be made uniform over all groups of bounded order and
all generator choices, using (2).

Consequently **a bounded reversible finite-state filter followed by
explicit enumeration of its survivors cannot count in exp(o(n)) time**.
This includes a fixed finite cascade of such filters: take the product
of their finite groups and use conjunction as the decoder. The decoder,
generators, and acceptance criteria may be refitted at each width.
Random selection of these models does not bypass the bound when every
realization is sound, because the bound holds for each realization.

This does not exclude counting an enormous survivor set symbolically,
then correcting its count without enumerating it. It also does not
exclude growing cascades, singular transitions, or procedures allowed
to discard canonical states with positive probability. No growth
assumption on p_n is used in (4).

## 7. Reproducible certificates and scope controls

[fixed_width_reversible.py](fixed_width_reversible.py) implements the
residue-range calculation, capped grammar search, inert-root acceleration,
independent certificate verifier, and literal fixed-width lifting.
The [saved audit](results/fixed-width-reversible-obstruction.json) contains:

* Certificates for all 36 ordered pairs in GL(2,F_2), using 11 simultaneous
  conjugacy classes. Their 84 forest witnesses establish exact collapse
  from width at most 74 and robust-certificate exclusion from width at
  most 650. These are sufficient bounds, not claimed sharp thresholds.
* An independent Dyck-grammar check of every finite range, and 22,605
  literal model/state comparisons at widths one through eight. These
  finite domain checks are controls, not the source of the all-width
  claim.
* 336 distinct literal states verifying disjoint error replication at
  a fixed width and the forest-energy oscillation bound, with readouts
  allowed to change with width.
* All 256 sound Boolean filters at width four verify I<=2F; 591 literal
  states check the independent foreign-prefix families at widths four
  through ten. A symbolic certificate for one GL(2,F_2) pair forces at
  least 104,858 false positives at width 1,514, without traversing its
  canonical orbit or enumerating that domain.
* A pair in GL(3,F_2) generating a subgroup of order 24. Its 396 forest
  witnesses have widths at most 49 and certify exact collapse at every
  width n>=157. The constructor uses 100 finalized grammar summaries
  followed by two rounds of inert root contexts; it enumerates no full
  Catalan domain or canonical orbit to build this certificate.

The last model has a nonconstant exactly invariant readout at width four:
eleven of fourteen states have score one. A saved lifted sweep at width
182 explicitly breaks that same readout's invariance. This verifies that
the large-width qualifier has content; a finite-width invariant is not
incorrect merely because it cannot extend indefinitely. The theorem
also excludes replacing it by any other nonconstant invariant decoder
at widths n>=157, not just preserving the saved width-four decoder.

```sh
python fixed_width_reversible_audit.py results/fixed-width-reversible-obstruction.json
python -m unittest test_fixed_width_reversible test_invertible_score_obstruction test_uniform_spectral_obstruction test_invariant_score_counter test_local_score_obstruction
```

All 45 focused tests pass, including rejection of capped and corrupted
certificates. The general theorem and growing-size bounds follow from
the arguments above, not extrapolation from the finite groups audited.
