# Exact ancestry and a normal form for decreasing boundary states

Round 56. The canonical three-cell barrier remains open. The results below
give a general boundary classification in a specified bulk sector and an
exact way to distinguish the canonical seed from other coherent histories.
They do not establish that every future canonical three-cell state lies in
that sector.

Use the normalized admissible lassos c=u||C^infinity, cap K=u 0^h,
inverse sweep F, and driver map M_C from
[the cap proof](cap_cancellation.md). Thus b=|u|, rho=|C|,
h=sum(u)-b=depth(C), and 0<=h<rho.

## 1. A unique admissible predecessor

**Theorem.** Every admissible lasso whose cycle is not (1) has exactly
one admissible predecessor under F. The lassos with no predecessor are
precisely P||1^infinity, where P is a finite Catalan word, normalized by
removing its trailing ones. The empty P is the canonical seed.

**Construction and uniqueness.** Write d for the output and a_t for the
carry just before emitting d_t. If ell is the number of consecutive ones
starting at t, the first following non-one output determines

    a_t = ell + max(d_(t+ell)-1, 0).

Equivalently, a_t=a_(t+1)+1 at a one, a_t=0 at a zero, and a_t=d_t-1
at an output at least two. A non-one cycle has such an anchor at every
phase within one lap. Recover the input by

    c_0 = a_0,
    c_(t+1) = 0          if d_t=1;
              a_(t+1)  if d_t=0;
              a_(t+1)+1 if d_t>=2.

These formulas satisfy the inverse pair gate in every case and force every
input coordinate. They also show that the recovered lasso has preperiod
at most |u|+1 and a period dividing rho.

**Admissibility.** Gate conservation gives

    H_c(t+1) = H_d(t) + a_t - 1.

If d_t=0, admissibility of d forces H_d(t)>=1. Otherwise a_t>=1.
Thus all input heights are nonnegative. At sufficiently late contacts
reached by a zero output, H_d(t)=1 and a_t=0, so H_c(t+1)=0. Such contacts
occur infinitely often: a nonconstant mean-one periodic tail has zeros,
and a contact preceded only by ones can be traced backwards through those
ones to a zero. Conservation over a periodic carry lap gives mean one
for the recovered input cycle. Hence c is admissible.

An output tail of all ones is impossible: each one requires a zero input
and consumes one unit of a finite nonnegative carry. Conversely, an
admissible eventually-all-ones stream has zero height on its tail, so its
finite prefix is Catalan. This proves the seed characterization.

## 2. Canonical reachability and its limits

Apply the predecessor repeatedly. Reaching the empty seed after exactly
m steps proves c=F^m(1^infinity). Reaching a nonempty seed, or a repeated
state, excludes canonical membership. A finite budget expiring proves
neither membership nor nonmembership. Some admissible streams are cycles;
there is no claim that every ancestry terminates at a seed.

The canonical trajectory has no repeated state. If c^(i)=c^(j), i<j,
inverse uniqueness cancels i steps and gives a positive-length predecessor
history for the empty all-ones seed, which has no predecessor.

This also gives a qualitative all-width consequence: if the canonical
bulk period is bounded, then mu_m tends to infinity. Indeed for fixed
b and R there are only finitely many admissible lassos with mu<=b and
rho<=R. Their prefixes have mass mu+h<=b+R-1 and their cycles have mass
rho. No such state can recur. This is conditional on a period bound; it
does not prove permanence starting at width 436 or bound the last small
front. The bounded-period conditional statement is new here; injectivity
and the local inverse formulas already underlie Round 54's observability.

## 3. A bulk sector with one periodic carry

Consider the following explicit conditions on the **actual rooted** cycle:

    C[-1] = h+1,
    M_C(h) = M_C(h+1) = h+1.                         (S)

The final positive symbol implies that every one-lap image is in
{h,h+1}. The second condition sends both values to h+1. Therefore

    M_C^2(a)=a  iff  a=h+1.

This works for every period; no power-of-two assumption is needed.

## 4. Complete decreasing-cap normal form under (S)

**Theorem.** Fix an admissible normalized positive-front lasso whose
rooted bulk satisfies (S).

* For b=1 no normalized admissible lasso has a bulk satisfying (S).
* For b>=2 the front decreases if and only if

      K = F^(-1)(w || 1^(h+2))  for some w in C_(b-2),

  where C_0 consists of the empty word and the inverse on the right is
  the finite opposite sweep. There are exactly Catalan(b-2) such caps
  at this b and h.

**Proof.** By the two-lap criterion and (S), decrease is equivalent to
a=h+1. The cap transition then reads

    F(K) = v || 1^(h+1),

where v has length b-1 and mass b-1, so v is Catalan.

If b=1, this says K=F^(-1)(1^(h+1))=R_(h+1). Its one-symbol transient
equals C[-1], contradicting normalization.

For b>=2, v ends in either zero or one. Reverse the finite gates, starting
by collapsing the final h+1 ones to (h+1) 0^h. If v ends in zero, its
boundary gate fixes (0,h+1). The recovered transient consequently ends
in h+1=C[-1], again contradicting normalization. Thus v=w||1 with
w in C_(b-2), proving necessity.

Conversely, start with any such w and invert w||1^(h+2). The final h+2
ones collapse to (h+2) 0^(h+1); all remaining gates are farther left.
The resulting Catalan cap has at least h+1 final zeros. Its b-symbol
transient therefore ends in zero, so it is normalized against C[-1]>0.
The cap mass and depth match C, making the whole stream admissible.
Applying F recovers v||1^(h+1), so the entry carry is h+1 and decrease
follows. Invertibility makes the construction injective in w. QED.

### The three-cell case

Since C_1 contains only (1), at b=3 this becomes

    front decreases  iff  K=R_(h+3)
                     iff  u=(h+3,0,0).             (under S)

Both known canonical boundary states satisfy (S):

| Width | h | Transient | M_C(h), M_C(h+1) |
| --- | --- | --- | --- |
| 436 | 2 | (1,2,2) | 3,3 |
| 437 | 3 | (2,2,2) | 4,4 |

Their non-root caps therefore cannot decrease. This explains those cases
as instances of an all-period theorem, rather than just comparing two
numerically computed carries.

## 5. Same-bulk counterexamples and exact seed certificates

Keep the entire rooted cycle at width 436 and replace its transient with
(5,0,0). This is an admissible normalized three-cell lasso. Under F its
preperiod drops to two. Inverting exactly 436 steps reaches the nonempty
32-cell Catalan seed

    (2,0,1,1,10,0,2,0,2,3,0,1,0,0,0,0,
     0,0,0,0,0,3,1,0,0,0,1,2,1,1,1,0).

At width 437, keep that width's rooted cycle and use transient (6,0,0).
It also decreases from three to two and has only even symbols. Exactly
437 inverse steps reach the different nonempty seed

    (9,2,1,0,0,0,0,0,0,0,0,0,5,1,3,1,
     1,1,1,1,0,0,0,0,0,0,1,2,1,1,1,0).

Both certificates replay forward without replacing any tail. Thus even
the actual rooted canonical bulk at these widths does not protect every
admissible cap. The second example also passes the all-even symbol filter.
This does not exclude a joint predicate of cap and bulk: these examples
have different caps, and their full states determine their different
ancestries. It does not show that their intermediate bulk phases match
the canonical phases at every earlier width.

The stronger envelope-only proposal also needs care. At width 436,
transient (1,4,0) enters with carry h=2, inside {2,3}, but M_C sends it
to 3 and it does not decrease. Membership in the two-value image envelope
is a necessary condition for decrease, not a sufficient one.

## 6. What remains to prove

A sufficient refinement of the three-cell barrier is now:

1. Every future canonical b=3 boundary has its rooted bulk in sector (S).
2. No such canonical boundary has the root cap R_(h+3).

Neither assertion has been proved. The sector is not an invariant of all
canonical widths: the canonical four-cell state at width 441 is already
outside it. A proof must therefore control returns to the boundary, or
use a broader predicate which also handles states outside (S).

Exact ancestry can test proposed boundary states and supplies short input
descriptions with independently replayable finite histories. It does not
compress an unbounded canonical history or establish closure of a finite
boundary summary. Subexponential physical pulse counting remains open.

## 7. Verification

The finite audit enumerates all 8,734 primitive rooted mean-one cycles
through period eight, including periods which are not powers of two.
Of these, 1,296 satisfy (S). Across all their 12,876 admissible normalized
three-cell lassos, exactly 1,296 decrease: one root cap per cycle, as the
theorem states. The test suite also checks the general b-cell necessity
on the existing exhaustive small lasso catalog and constructs every
predicted cap through b=6 and bulk period seven.

For the two same-bulk counterexamples, the saved 32-cell seeds replay to
the full target lassos. A separate finite-gate implementation checks 35
output symbols after each 436- or 437-step history, using a finite initial
dependency cone. The canonical scan through width 5,000 finds only the
two previously known three-cell states; this finite range is not used to
assert an all-width classification.

Reproduce:

```sh
python3 boundary_ancestry_audit.py > results/round56-ancestry.json
.venv/bin/python -m pytest -q test_boundary_ancestry.py test_contact_obstruction.py test_transposed_caps.py test_cap_boundary.py -W error
```

The focused suite passes 81 tests. These checks support the written
arguments; neither they nor the proofs have received external expert
review or proof-assistant verification.
