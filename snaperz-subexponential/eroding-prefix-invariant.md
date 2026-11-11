# A global invariant from an eroding Catalan prefix

Define G on nonempty Catalan states by taking one ordinary sweep and
deleting its final coordinate if that coordinate is one. Set G(empty)=empty.
Deleting that terminal one preserves the Catalan conditions and reduces
both mass and width by one. Otherwise the width is unchanged.

**Theorem.** The eventual width

    c(x) = lim_(t -> infinity) length(G^t x)

is an invariant of the ordinary closed sweep A. It also satisfies
`c(x || 1)=c(x)`. Every state on a canonical root cycle has c=0.

This is a new global invariant, with a direct prefix-coupling proof. Its
zero fiber is smaller than the old three-cell root color from width 6
onward in the audited range, and further reduces the joint four-cell
root restriction. Pulling it back to F_(31,435) gives additional invariant
information after the known sixteen-cell reduction.

There is still no fast membership constructor or counting algorithm.
Indeed, the zero fiber remains exponentially large even inside the known
joint root-color domain; an explicit construction below proves this.

## 1. Why the binary model suggests G

Use the [four-state transducer](binary-sweep-transducer.md) to act on
`W(x) 1^infinity`, where W is the binary Dyck encoding. On a complete
Dyck word the raw terminal state is N or R. In N, the ordinary output is
already complete. In R, the missing terminal output is zero and the
ordinary image ends in `10`, corresponding to a final coordinate one.
Replacing the right boundary by infinitely many ones removes that `10`
from the canonical finite prefix. Therefore

    F_infinity(W(x) 1^infinity) = W(G(x)) 1^infinity.

The eventual S/R state records whether G kept or deleted a coordinate.
This interpretation is exact; it does not identify the open-boundary
process with the original closed pulse count.

## 2. Prefix coupling

Say u is a balanced prefix of v when both are Catalan and u is an ordinary
coordinate prefix of v. The empty state is allowed. Then

    G(u) is a balanced prefix of both A(v) and G(v).             (1)

To prove this, run the common internal gates of u and v. The final
coordinate of A(u) is either zero or one. If zero, the next gate against
the first cell outside u leaves that zero unchanged, so all of A(u)
survives as a prefix. If one, that boundary gate can alter the final
coordinate, but all preceding coordinates are unchanged; these are
exactly G(u). Erasing the final coordinate of the larger state cannot
remove any of this shorter prefix. The case u=v is immediate.

In particular, G is monotone for balanced-prefix inclusion. This coupling
uses the actual boundary gate with arbitrary right input, not a numerical
check of finitely many suffixes.

## 3. The all-width invariant

Lengths under G are nonincreasing nonnegative integers, so c exists.
The remaining dynamics at its eventual width is a finite cycle, possibly
the empty fixed point. Since G(x) is a balanced prefix of A(x), (1) gives

    G^(t+1)(x) is a balanced prefix of G^t(A(x)).

Passing to eventual widths yields `c(A(x)) >= c(x)`. But A permutes the
finite Catalan domain. Around its cycle these inequalities must all be
equalities. Thus **c(A(x))=c(x)**, without assuming an erasure-time or
ordinary-period bound.

For any y, put x=A^-1(y || 1). Then G(x)=y. Consequently

    c(y || 1) = c(x) = c(G(x)) = c(y).                          (2)

The empty state has c=0. Equation (2) makes every all-one state erodible;
each root lies in its ordinary sweep cycle. Hence every canonical phase
has c=0. This also proves termination for the root erasure experiments,
without extrapolating their finite results.

There is an equivalent intrinsic description. Call a balanced prefix
shielded if its entire ordinary sweep cycle has terminal coordinate zero.
Then c(x) is the length of the longest shielded balanced prefix of x,
or zero when there is none. Any such prefix survives forever by (1), so
its length is at most c(x). Conversely, (1) gives G^t(x) as a prefix of
A^t(x). At a sufficiently large multiple of the finite A-cycle period,
G has stabilized at width c and A^t(x)=x. The resulting prefix of x is
on a cycle with no further deletion, hence is shielded.

The later [root-append identity](erodible-power-rank.md#1-appending-a-root-preserves-the-erasure-core)
extends append-one closure to every root suffix. With B(x)=A^-1(x||1),
right-to-left gates give

    A^-j(x||R_k)=B^j(x)||R_(k-j),  0<=j<=k,
    c(x||R_k)=c(x).

The second equality follows at j=k by inverse-sweep and append-one
invariance. This preserves a shielded parent's core too; it is not an
erodibility claim for arbitrary root-suffixed inputs. Arbitrary Catalan
suffixes do not have this property, as `(1)||(2,1,0)` demonstrates.

## 4. The erodible domain and a root-period lower bound

Let E_n={x in C_n : c(x)=0}. Across all widths, E is the smallest family
containing the empty state and closed under appending one and ordinary
forward/inverse sweeps. Closure follows from the theorem. Conversely,
reverse a finite G path to the empty state: each reverse step is either
an inverse sweep or an appended one followed by an inverse sweep.

E_n is generally much larger than the canonical cycle. It is contained
in the old chi=0 domain for n>=3: chi survives every sweep and every
terminal deletion down to width three, where all states have chi=0.
The inclusion becomes strict at width six; `(1,1,1,2,1,0)` has chi=eta=0
but c=6. The older joint color restriction therefore does not already
contain this information.

For erodible x let H(x) be its time to empty under G. Balanced-prefix
monotonicity implies `H(u)<=H(v)` when u is a balanced prefix of v.
For the root R_n, n>=2, its known first n-1 sweeps give

    H(R_n) = n-1 + H(1^(n-1)).                                 (3)

Also **H(R_n)<=p_n**. By (1), G^t(R_n) is a balanced prefix of
A^t(R_n). A terminal deletion has occurred by time n-1, so at time p_n
the remaining prefix is shorter than n. The root R_n has no nonempty
proper balanced prefix; consequently that remaining prefix is empty.
The case n=1 is immediate.

Thus H(R_n) is an independently computable lower bound on the canonical
period, and `H(R_n)-n+1` is nondecreasing for n>=2 by (3). This is not
an exponential lower-bound theorem. Nor does H determine the pulse count.
For example H(R_33)=2355 whereas p_33=36536.

The streaming samples give H(R_17)=467, H(R_33)=2355,
H(R_65)=439837, H(R_66)=439838, H(R_96)=439868, and H(R_128)=439900.
The apparent dyadic-band formula is now
[refuted at width 224](erasure-front-counterexample.md); asymptotic
growth remains unproved. The same follow-up proves T_n>=H(O_n) at every
width and the stronger same-width bound p_n>=n-1+H(O_n) outside n=2,4.
The later [all-width plateau theorem](all-one-erasure-plateaus.md) does
prove the uniform weaker identity H(O_n)=H(O_(32 floor(n/32))) for every
n>=32. It uses exact trajectory coalescence after 475 erasure steps,
with a finite certificate valid at arbitrary width. It does not compute
the remaining values at multiples of 32.

## 5. A genuine new reduction, including on the return map

The exact full-domain audit finds:

| n | E_n size | E_n intersect chi=eta=0 |
| ---: | ---: | ---: |
| 4 | 11 | 6 |
| 5 | 29 | 13 |
| 6 | 71 | 27 |
| 7 | 193 | 69 |
| 8 | 558 | 167 |
| 9 | 1574 | 519 |
| 10 | 5017 | 1483 |
| 11 | 15087 | 4748 |
| 12 | 46082 | 15182 |
| 13 | 149018 | 48847 |

For comparison, the old joint root level has 300 states at n=8 and
125970 at n=13. This is additional invariant information, not another
description of that same level set.

On the reduced return map define `c_16(x)=c(D_16(x))`, using the certified
physical decoding. Since D_16(F(x)) is an ordinary sweep power of D_16(x),
c_16 is an invariant of F_(31,435) on every certified input. Its root
level is zero. The finite audit gives:

| Residual width | Full domain | c_16=0 states | Return cycles retained |
| ---: | ---: | ---: | ---: |
| 3 | 5 | 5 | 3 |
| 4 | 14 | 13 | 6 |
| 5 | 42 | 38 | 11 |
| 6 | 132 | 107 | 24 |
| 7 | 429 | 359 | 52 |
| 8 | 1430 | 1161 | 120 |
| 9 | 4862 | 3997 | 287 |

For example residual `(2,1,1,0)` decodes to `(18,0^16,2,0,0)` at physical
width 20. It is a shielded state with c=20, while the physical root has
c=0. At residual width 9 this invariant retains 3997 states; the preceding
cubic invariant search retained 4860. Both still contain many non-root
cycles.

## 6. Explicit enumeration of this invariant fiber remains exponential

For any erodible x, define two branches which add two coordinates:

    B_0(x) = x || 1 || 1,
    B_1(x) = A^-1(x || 1 || 1).

Both are erodible by (2) and A-invariance. Both are injective. Their
ranges are disjoint: B_0 ends in one, while the first inverse gate on the
last `(1,1)` in B_1 changes it to `(2,0)`, after which no gate changes the
final zero. The last coordinate therefore recovers the branch. If it is
zero, apply A; then remove the last two ones to recover the parent.

Every r-bit branch word yields a distinct state after adding 2r cells.
Starting from R_4, appending ones preserves the first four coordinates,
and inverse sweeps preserve chi and eta. Thus all these states remain
inside **E_n intersect {chi=eta=0}**. An extra appended one handles odd
widths, proving for every n>=4

    |E_n intersect {chi=eta=0}| >= 2^floor((n-4)/2).

Each individual witness and its decoder take polynomial work. This is an
all-width construction, not a fit to the table above. It rules out a
subexponential counter that first enumerates this entire refined domain.
Symbolic membership, further invariants, a smaller canonical restriction,
and aggregate-only counting are not excluded.

The later root-append theorem gives a stronger elementary size bound:
append an arbitrary root composition of width n-4 to (1,1,1,1). Its
unique root factorization gives 2^(n-5) distinct states in the same
erodible joint-color domain for every n>=5. At even n>=8, instead fix
the six-cell prefix (1,1,1,1,2,0); it violates the canonical sectors, so
all 2^(n-7) root-composition completions are explicitly noncanonical.
The [block-repair follow-up](erodible-block-filter-obstruction.md) further
forces 2^(n-o(n)) such promised-domain false positives through any
reversible q=o(sqrt(n))-state filter accepting O_n. Adding the sector
filter rejects that particular family; no all-width bound inside the
full combined promise is inferred.

The later [power-transducer theorem](erodible-power-obstruction.md) goes
beyond enumeration size. A different reverse-erasure family gives two
common erodible completions for every encoded prefix and proves that
exact deterministic power tables need exponentially many states even
inside c=chi=eta=0. The proof allows arbitrary output delays and reaches
dyadic exponents of linear size. This still does not exclude implicit
composition or a smaller domain proved sufficient for the actual counter.
The [spatial linear extension](erodible-power-rank.md) now uses root
suffixes to prove exponential rank on pairs whose input and output are
both in the same erodible joint-color domain. Cancellation does not
avoid that representation bound either.

## 7. What was checked and what remains

The [classifier](eroding_prefix.py) follows the exact G functional graph,
memoizing eventual width and, for zero core, time to empty. The full audit
through n=13 checks 1033411 nonempty states and charges 11994318 local
gates. It checks c-invariance on every ordinary edge and the append-one
identity wherever the appended state lies in the audited domain. The
binary-boundary identity and arbitrary balanced-prefix coupling have
separate exhaustive small-instance tests.

The [return audit](return_erasure_invariant.py) constructs complete charged
A/P power tables, classifies a representative of every F cycle, and uses
the proved invariant to propagate its label. It directly checks every
return edge through residual width six and 17 sampled edges at each
larger width. The physical classifier stores 485333 states and executes
485332 erasure sweeps, plus separately charged inverse decoding gates.
This cost is part of the experiment, not an uncharged membership oracle.

```sh
python eroding_prefix.py results/eroding-prefix.json --max-width 13
python return_erasure_invariant.py results/return-erasure-invariant.json
python -m unittest test_eroding_prefix
```

The useful next obligation is a compact, constructive description of
the erodible domain or its deletion-time coordinates on a smaller
canonical restriction. The invariant proof alone supplies neither fast
membership nor composable closed-sweep dynamics. Its stopping time is a
lower bound, and its whole fiber is still exponential. The original
subexponential pulse-counting objective remains open.

## 8. Reflection does not supply a second core invariant

Let K be the explicit root-anchored reversor from
[the transported reflection theorem](round46.md). Then

    c(Kx) = c(x)                                             (4)

at every width. Thus intersecting the erodible domain with its reflected
copy does not yield another restriction.

First, the transported cut identity with a one-cell tail gives

    K_(m+1)(y || 1) = A_m^-1 K_m(y) || 1.                    (5)

The right-hand prefix ranges over all C_m, so K maps the terminal-one
section bijectively onto itself. Since a Catalan terminal coordinate is
zero or one, K preserves that coordinate on the whole domain. Together
with `K A=A^-1 K`, this shows that K preserves shielded ordinary cycles.

If x=u||v has a shielded prefix u of width k, with 0<k<n and r=|v|,
the full transported identity gives

    A_n^(r-1) K_n(x)
      = A_k^-1 K_k(u) || A_r^(r-1) K_r(v).

Its displayed prefix is shielded and still has width k. The longest
shielded-prefix characterization and A-invariance therefore imply
`c(Kx)>=c(x)`. The cases c(x)=0 and c(x)=n follow respectively trivially
and from preservation of shielded cycles. As K is a permutation on the
finite C_n, iterating this inequality around a K-cycle forces equality.
This argument does not need to assume K is an involution.

There is also an exact interpretation of the reflected first-deletion
time. Before the first deletion, G agrees with A. Since K preserves
the terminal coordinate and reverses A,

    first deletion time of Kx under G
      = min {t>=1 : (A^-t x)_last=1},                       (6)

with both sides infinite when the cycle is shielded. It measures the
previous terminal event along the original orbit. On a cycle meeting
the terminal-one section, a state outside that section has forward and
backward waiting times that add
to the length of the terminal-free gap containing it. Reversal does
not itself compute that gap or turn it into a new invariant.

Two additional tests verify (4)--(5) on all Catalan states through width
nine (the appended cases remain in that domain), and compare the two
literal waits in (6) through width eight. The all-width statements follow
from the displayed identities, not from those finite checks.

The subsequent [terminal-observation audit](terminal-observation.md)
shows that deleting the maximal shielded prefix gives an erodible tail
with the same terminal history. Its converse fails: at width twelve,
distinct erodible cycles have identical infinite terminal words, and an
erodible state cycle can have twice its terminal-word period. Those
counterexamples have eta=1, so they do not prove failure on the joint
canonical root-color restriction.

The [stronger follow-up](root-terminal-observation.md) does close that
escape: erodible width-fourteen states with chi=eta=0 have identical
infinite terminal histories and different first-deletion endpoints.
Aliases also occur in the sixteen-zero invariant suspension. Its erodible
width-27 section input with state period 468 and terminal period 234
refutes identifying those two periods. These are still supersets of the
canonical cycle; no canonical-only nonobservability theorem follows.
