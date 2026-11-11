# Hidden ECO fibres contain independent future decisions

**Result:** at retained width m and deleted width k, a single ECO fibre
contains 2^r fixed Catalan completions realizing all r-bit future control
words, where r=min(k,m-2). They have the same initial projection and exact
physical head. This gives an unconditional r-bit information lower bound
for a uniform exact predictive interface, including nonlinear controllers
with access to the entire observed history. A bounded-error version still
requires a linear number of bits.

This strengthens the [memoryless closure obstruction](mass-prefix-obstruction.md):
the choices below occur along actual trajectories, without choosing a new
completion at each step. It does **not** establish a time lower bound for
the original count. A packed representation attains the information bound
and evaluates this short excursion in polynomial time. Canonical-only and
aggregate-only algorithms remain outside the obstruction.

The subsequent [compatibility-rank theorem](fibre-compatibility-rank.md)
uses these trajectories to exclude small separated linear interfaces over
any field, even with arbitrary basis functions and scalar precision. Its
compact product decoder also shows explicitly why nonlinear constraints
can avoid an exponential linear representation.

## 1. A fixed physical completion for every word

Write A_N for the ordinary sweep and pi_m for clipping cumulative mass to
m. Write P_m for the partial sweep stopping before the last positive cell.
Let m>=3, k>=1, N=m+k, and r=min(k,m-2).

Encode a word B=(B_0,...,B_(r-1)) as a composition c(B) of r+1. Start with
the part (1). Each zero increments the last part; each one appends a new
part equal to one. This is a bijection: the bits record the separators
between consecutive units. Set

    v(B) = c(B) concatenated with 1^(k-r),
    X_B  = (m-1, v(B), 0^(N-1-length(v(B)))).

All 2^r states X_B are distinct Catalan states of mass and width N. Their
positive cells form an initial segment, so every prefix before its end
has mass at least its length; after its end the mass is already N. Each
has the same head m-1 and the same projection

    pi_m(X_B) = (m-1,1,0^(m-2)).

The word is hidden by the clipping operation, even though some of its
physical cells lie within the first m coordinate positions. This is a
mass projection, not a claim about discarding a contiguous coordinate tail.

## 2. Exact physical readout

For every 0<=t<=r, the full trajectory is

    A_N^t X_B =
      (m-1-t, v(B), 1^t, 0^(N-1-length(v(B))-t)).                 (1)

Before each of these r sweeps the head is at least two. It emits one
unit, which passes through the existing positive suffix without changing
it and occupies the next zero. There is room: length(v(B))<=k+1 and
t<=m-2. This proves (1) directly by induction using the local gate rule.

After clipping to mass m, exactly t+1 units remain beyond the head. They
are the first t+1 units of c(B); the padding and newly emitted ones have
not entered the projection. Thus

    Y_B(t) := pi_m(A_N^t X_B)
            = (m-1-t, c(B_0,...,B_(t-1)), zeros to width m).       (2)

For t<r the two possible smaller successors are distinct, and

    Y_B(t+1) = A_m Y_B(t)  if B_t=1,
    Y_B(t+1) = P_m Y_B(t)  if B_t=0.

Indeed, A_m appends a one to the positive suffix, while P_m increments
its last part. Both lower the head by one. Every possible r-bit control
word therefore occurs during r literal physical sweeps at the same width
N, with one fixed initial completion for that entire trajectory.

This is more than local successor feasibility. For example, take m=6,
k=4. The words 0000 and 0001 give

    X_0000 = (5,5,0,0,0,0,0,0,0,0),
    X_0001 = (5,4,1,0,0,0,0,0,0,0).

Their projections and exact heads agree through time three, when the
projection is (2,4,0,0,0,0). Their next projections are respectively
(1,5,0,0,0,0) and (1,4,1,0,0,0).

## 3. Histories and exact information requirements

At time ell, an observed history consists of the physical heads and
projected states from time zero through ell. By (2), two words have the
same history exactly when their first ell bits agree. There are 2^ell
different histories, each compatible with 2^(r-ell) fixed initial
completions. If ell<r, both next choices remain possible for every such
history. The entire observed past cannot determine an unread bit.

Consider a uniform deterministic interface initialized from X_B. It keeps
the common initial projection and head, together with an auxiliary profile
S(X_B), and must predict the future choices or the projected endpoint at
time r. It may update its profile nonlinearly and retain its entire output
history, but cannot reread the discarded input or receive fresh hidden
information. Then

    number of possible initial profiles >= 2^r,
    worst-case profile size >= r bits.                            (3)

If two different words shared a profile, the interface would have identical
initial data and produce identical outputs. Their true control sequences
and final projected states are different, a contradiction. The same
argument works at time ell after fixing any observed history: predicting
the remaining suffix requires 2^(r-ell) distinguishable auxiliary profiles.
If fresh access or communication is allowed, this is instead a requirement
on the retained or subsequently supplied hidden information.

Consequences for a balanced split, m,k=Theta(N):

* A uniform exact interface storing o(N) hidden bits is impossible.
* An explicit catalogue of all predictive profiles has exp(Omega(N)) entries.
* If each of q registers takes values in {0,...,floor(N^C)} for fixed C>0,
  then q>=r/log2(floor(N^C)+1)=Omega(N/log N).

An unbounded integer is not a constant-bit register. Nor does (3) bound the
size of a symbolic set of possible completions: the whole family above
has a short description. The theorem concerns prediction of the specified
completion, not nondeterministically retaining all answers.

## 4. Bounded-error profiles also need linear information

Suppose a randomized profile has at most K possible values and, given an
index i, predicts B_i with error at most epsilon<=1/2. The requirement may
be worst-case per input and query, or average over uniform B for each
query. Let R expose all encoder and decoder random coins, independent of
B. Let S be the stored profile. For the decoder's error bit E_i,

    H(B_i | S,R) = H(E_i | S,R) <= H_2(epsilon).

Conditional subadditivity and independence of B and R give

    log2(K) >= H(S | R) >= I(B;S | R)
            = r - H(B | S,R)
            >= r * (1-H_2(epsilon)).                              (4)

This proof does not require successful simultaneous recovery of all bits.
At error 1/3, H_2(1/3)=log2(3)-2/3<12/13: the strict inequality follows
from the exact integer certificate 3^39<2^62. Therefore log2(K)>r/13, and
a fixed-length profile needs at least floor(r/13)+1 bits. Randomized
endpoint recovery with error at most 1/3 also implies this bound, since
the endpoint determines every bit. It remains a uniform query bound, not
a randomized lower bound for the canonical pulse count.

## 5. Sharpness and the canonical restriction

[PackedFibre](fibre_readout.py) stores B in an r-bit integer. It answers
control queries and constructs either state in (1) or (2) directly,
without enumerating a profile catalogue or replaying the physical sweep.
The profile uses r+O(log N) bits including its dimensions. State evaluation
has polynomial bit cost; big-integer shifts and output construction are
not counted as unit-cost operations. Thus the deterministic information
bound is sharp on this family and does not imply exponential running time.
The closed formulas are certified only for 0<=t<=r, not for a full orbit.

The all-one word is a genuine checkpoint on the canonical root trajectory:

    X_(1,...,1) = (m-1,1^(k+1),0^(m-2)) = A_N^(k+1) R_N.

No claim is made that the other completions occur on that root cycle.
Knowing the actual canonical prehistory singles out the all-one word at
this checkpoint. The generic ambiguity cannot be substituted for entropy
along a prescribed canonical orbit.

All witnesses have the same readout duration r. Distinct control words or
endpoints do not establish distinct primitive periods or physical pulse
counts. The new result rules out sublinear-information uniform predictive
interfaces and exponential explicit catalogues; an O(N)-bit implicit
algorithm is still entirely consistent with a subexponential counter.

The remaining useful question is whether a compact hidden-state description
admits *long-time weighted composition*, with enough information for the
first return and midpoint. The packed construction shows short excursions
can be handled; it provides no closure through their subsequent resets.
A canonical restriction or aggregate-only summary could also avoid the
uniform predictive requirement, but each needs its own proved identity.

## 6. Verification

Eight focused tests check the separator bijection, all bit words for
3<=m<=11 and 1<=k<=9 against literal physical sweeps, the complete-history
multiplicities, endpoint injectivity, canonical all-one checkpoints, and
the exact integer entropy certificate. A 1,022-bit packed sample checks
the formulas without enumerating the 2^1022-profile family.

The [reproducible audit](fibre_readout_audit.py) enumerates all 1,022
witnesses with r=1,...,9 and records the exact history multiplicities.
Five packed samples include unbalanced splits and a physical width of
2,046. Every readout step is compared with a literal sweep; canonical
all-one checkpoints are checked separately. No complete orbit or large
profile catalogue is enumerated. See the
[raw operation counts and certificates](results/fibre-readout-obstruction.json).

Run:

```sh
python3 -m unittest -v test_fibre_readout.py
python3 fibre_readout_audit.py > results/fibre-readout-obstruction.json
```
