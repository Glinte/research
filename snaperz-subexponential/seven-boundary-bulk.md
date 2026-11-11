# Exact bulk passages for the seven-cell boundary

The same bulk formulas now apply for b,a,c>=18; see the
[threshold-eighteen extension](seven-boundary-threshold.md). This document
records the threshold-64 guards and construction, still the API default.

Write Q(b,a,c)=(1,1,b,1,a,c,1), with mass M=b+a+c+4. There is now an
exact algorithm, polynomial in log(M+2), which starts at any Q(b,a,c)
with b,a,c>=64 and returns one of:

* the first Q visit at which one of the three parameters is below 64;
* the primitive ordinary period, if every Q visit stays in this region.

Both answers include the endpoint, ordinary elapsed time, terminal-one
visit count, head-one return count, and Q return count. Bulk membership
is tested at Q visits; intermediate ordinary states need not have Q shape.
An exit answer does not count the rest of the orbit.

The construction uses 64 unbounded residue rules modulo four. Their
endpoint maps are parameter permutations plus constant shifts. The
finite residue control has 38 periodic classes and 26 drifting classes.
This replaces arbitrarily long runs of bulk boundary returns by bounded
binary arithmetic. The remaining small-coordinate dynamics are not yet
closed, and the growing-width canonical counting problem remains open.

Code: [rule and controller certificate](seven_boundary_bulk.py),
[passage counter](seven_boundary_bulk_passage.py).

## 1. Complete first-return rules

For each r=(b,a,c) modulo four, the symbolic constructor starts with the
entire unbounded box b,a,c>=64 in that residue class. It uses native
positive first head-one returns and the proved arithmetic drifts. Only
the wide drift is actually needed in these 64 compilations. Every
compressed passage avoids Q until its prescribed endpoint.

Each initial residue box has exactly one final rule, of the form

    F_r(x)_i = x_{pi_r(i)} + d_{r,i},     x=(b,a,c),
    sum_i d_{r,i}=0.                                      (1)

The ordinary clock is a rational polynomial of degree at most two;
the terminal count and head-one return count have degree at most one.
These polynomials are integer-valued on their residue domains.

The complete proof construction checks 4387 symbolic pre-states and
205 wide-jump domains. No branch needs more than 150 operations or six
arithmetic jumps. Exact disjoint geometric coverage is checked on each
unbounded source box. The operation cap is a verified termination
assertion, not a finite cutoff on the input parameters.

Thus (1) is the positive first Q return in ordinary dynamics. There are
no Q visits hidden inside an omitted head-one or arithmetic passage.

## 2. The finite residue controller

Reducing (1) modulo four gives a permutation of the 64 residue triples.
It has 26 cycles, each of length at most four. Compose the full affine
maps around a residue cycle until their parameter permutation is also
the identity. This takes at most twelve Q returns. For each starting
residue, the resulting controller has the form

    x -> x + Delta.                                      (2)

The exact construction checks every composition. There are two cases:

* On 38 residues, Delta=0. They belong to eighteen residue cycles.
* On 26 residues, Delta has one positive and one negative coordinate.
  These belong to eight residue cycles. The parameter permutation is
  already the identity after one primitive residue cycle.

Representatives of the eight drifting residue cycles are:

| Starting residue | Q returns | Delta |
| --- | ---: | --- |
| (0,1,0) | 4 | (-8,0,8) |
| (0,1,3) | 2 | (0,-12,12) |
| (1,0,0) | 2 | (0,-8,8) |
| (2,0,j), for each j=0,1,2,3 | 4 | (0,-20,20) |
| (3,1,3) | 2 | (0,-8,8) |

Starting at another phase of the same residue cycle can permute which
coordinate loses mass. The certificate retains the map at every phase.

The parameter permutations are composed algebraically, without guessing
a numerical cycle length. Every nonidentity parameter permutation after
one completed residue cycle has order three.

## 3. Guards include every intermediate Q state

Let G_j(x) be the affine prefix map before the j-th Q return of a
controller, j=0,...,L-1. Each coordinate of G_j is an original coordinate
plus a constant. Define

    g_k = max(64, 64-d : x_k+d occurs in any G_j).          (3)

Then x_k>=g_k for every k is exactly the condition that all L pre-return
Q states satisfy the bulk guard. The maximum g_k over all controllers
is 79. The final endpoint is allowed to leave the bulk; it is not a
pre-return state of this controller.

Checking just (2) would be insufficient. A zero-shift controller can
have an intermediate Q state outside the bulk when the source is close
to 64. The algorithm checks each positive Q return in this situation.

If Delta=0, at most L<=12 first-Q-return evaluations either encounter an
exit or return to the source. The first source return is used, which can
precede the full controller closure on special parameter equalities.
Since the source belongs to Q, this is its primitive ordinary period.
In particular, every periodic-residue input with b,a,c>=79 gives a
complete period by this case.

## 4. Summing all drift repetitions

Suppose Delta!=0 and x satisfies (3). The exact number of complete
controllers whose pre-return states stay in the bulk is

    r = 1 + min_{Delta_k<0} floor((x_k-g_k)/(-Delta_k)).    (4)

There is just one decreasing coordinate here. For every earlier
controller the full prefix guard holds. At x+r Delta, either the
endpoint is already a small Q state, or a prefix of the next controller
leaves the bulk. Evaluating at most L further Q returns finds that exit.
If the initial guard (3) failed, the same bounded prefix check finds it.

Let W(x) be any of the three summed controller weights: clock, terminal
count, or head-one count. The certificate checks the polynomial identity

    W(x+Delta)=W(x).                                     (5)

Consequently the r controllers contribute exactly r W(x). No traversal
of their Q returns or their ordinary sweeps is needed. The Q return
count is rL. All intermediate guards, the endpoint, and every weight
are preserved.

No earlier source return is skipped. For a drifting controller, L is
the primitive residue period. A source return could only occur at a
multiple of L, but those states are x+t Delta with Delta!=0. The proved
first exit also makes its endpoint a first-visit checkpoint from x.

The complete query performs at most twelve explicit Q return evaluations
and one summed drift. Construction is finite and independent of M, and
all weights have fixed degree and bounded rational coefficient sizes.
Thus the bit cost is polynomial in log(M+2), including construction.
The uncompressed passage has O(M) Q returns and O(M^3) ordinary sweeps;
cycles staying wholly in the bulk have O(M^2) ordinary period.

## 5. Checks and examples

Eleven new tests pass: five for the first-return rules and controller
identities, and six for complete passages. They include intermediate
guard failures and primitive returns earlier than controller closure.

The [rule audit](results/seven-boundary-bulk.json) checks 128 independent
ordinary first returns over 1656228 sweeps. Its 64 binary controls use
parameters up to 1004 bits and clocks up to 2009 bits.
The [passage audit](results/seven-boundary-bulk-passages.json) checks 128
complete ordinary passages, comprising 90 exits and 38 cycles over
13753337 sweeps. All 64 residue classes also have binary queries; 38
periodic cases are compared with a separate numerical execution of
proved jumps, and sixteen drifting cases with the earlier q-drift formula.
The largest binary passage clock has 3010 bits. The two audits record
fourteen and fifteen source hashes, respectively.

For example, Q(80,84,90) has primitive period 197978, terminal count
3721 and twelve Q returns. Q(64,68,65) returns to itself after a single
Q return and 22022 ordinary sweeps; multiplying by its three-return
controller length would overcount its period.

From Q(1000000,1000001,1000000), the first small Q state is
Q(1999940,63,999998), reached after 1499919999129372640 ordinary sweeps.
The algorithm sums 124992 controllers and evaluates one final Q return.
This example is evaluated from proved formulas, not literal ordinary
replay. It is not a canonical-orbit claim.

## 6. Counting and the delayed-checkpoint suggestion

For a distinct state S_n on the canonical orbit, define

    h_n = min{t>=0 : A_n^t R_n=S_n}.

Then 1<=h_n<p_n. Therefore h_n>=exp(cn) would prove
p_n>=exp(cn)+1, provided both canonical reachability and the first-visit
lower bound are established. A first passage between any two distinct
proved canonical states suffices as well. An occurrence at a large time
alone may include earlier laps.

The present passages supply neither exponential growth in canonical
width nor canonical reachability. They instead illustrate why a long
first passage need not require equally long counting work. A period
lower bound does not, by itself, exclude a fast exact counting formula.

The constructive next step is to complete the small-parameter Q faces,
including a=2 outside the old b=2 mod 4 family, and compose their returns
with this bulk passage. A closed section and a compact full-orbit counter
are still needed. An interval-counting application must prove that its
induced maps and weights fit that interface; affine bulk endpoints alone
do not establish the required global interval representation.

```sh
python seven_boundary_bulk_audit.py
python seven_boundary_bulk_passage_audit.py
python -m unittest test_seven_boundary_bulk test_seven_boundary_bulk_passage -q
```
