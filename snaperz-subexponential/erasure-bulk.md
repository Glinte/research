# Every dyadic spatial period occurs

Fix a sweep count t. Let D_t(n) be the t deletion bits of the all-one
eroder starting at width n, padded with zeroes after extinction. Let
X_t be the result of t ordinary sweeps of the right-infinite all-one
word with the usual left boundary. Denote the least eventual spatial
period of X_t by d_t.

**Theorem.** As n increases from zero, the record D_t(n) has least
eventual period exactly d_t. The first repeat starts a cycle. We have
d_0=1 and d_(t+1) is d_t or 2d_t. Every power of two occurs, and

    t+1 <= N(d_t) < (27/4)^(d_t/2),                     (1)

where N(1)=1 and, for d=2m a power of two,

    N(2m) = (1/m) sum_(k divides m) phi(m/k) binom(3k-1,k).

In particular, every fixed-width background eventually doubles, even
if the transient front keeps growing. The logarithmic lower bound on
d_t is independent of measurements of the first few doublings.

This gives a direct one-row-at-a-time algorithm for the *minimal*
deletion-record cycle and its starting index. Its time variable is
the prescribed erasure horizon t. There is no bound here that makes
the full physical period computation subexponential in piston count.

## 1. One deletion bit is the interface

With A the ordinary sweep, b(x) its last output (zero on the empty
state), set G(x) to A(x) with that final coordinate removed if it is
one. The [tail composition rule](deletion-code-counting.md) reads

    G(u || v) = G(u) || G(1^b(u) || v).                  (2)

The new deletion bit is the bit from the right-hand factor. These
statements also hold for empty factors. Applying (2) with v=(1)
shows that D_t(n+1) is a deterministic function of D_t(n). There are
only finitely many t-bit words. Write k,d for the first index and
length of the cycle of records, and let

    U = G^t(O_k),    U || V = G^t(O_(k+d)).

The prefix relation follows from (2). Equal records lose the same
number of cells, so |V|=d. For 0<=r<d let z_r be the extra length of
G^t(O_(k+r)) beyond U. Then for j>=0,

    G^t(O_(k+jd+r)) = U || V^j || V[:z_r].               (3)

Indeed at every earlier tick the boundaries after k, k+d, k+2d, ...
initial cells have identical deletion signals. Each intervening
d-block begins as O_d and sees identical input in (2). The residual
r cells evolve from O_r with the same input. By prefix coupling their
endpoint is the indicated prefix of V. All marked cuts are balanced.
Since |G^t(O_n)|>=n-t and the eroder remains a prefix of X_t, (3)
also gives X_t=U || V^infinity.

## 2. Minimal period and exact update

Inductively assume V is primitive, starting at t=0 with k=0, V=(1).
Compute a=b(U). Feed a to the tile, obtaining

    P = G(1^a || V),     b = b(1^a || V).

Hereafter b without an argument denotes this bit. If b=a the same
record repeats at k and k+d after the next tick. The old records are
prefixes of the new ones, so neither the preperiod nor the period can
decrease. The new head and tile are G(U) and P.

Otherwise send b through the tile a second time, obtaining Q and c.
There are two cases.

* If c=a then the bits alternate. The new period is 2d, with the
  same start k and tile P || Q.
* If c=b then the bits have synchronized. The period is d and the
  start is k+r, where r is the first offset in 0,...,d at which
  the two new bits at widths k+r and k+d+r agree. The new head is
  G(U) followed by the corresponding prefix of P. Read the next
  d cells of P || Q for the new tile.

For any residual cut z the updated extra length under input a is

    z+a-[z+a>0 and A(1^a || V)[z+a-1]>0].

This identifies the new bit too. Thus two tile sweeps and one head
sweep suffice, even when the start moves. The
[implementation](erasure_bulk.py) also reindexes all residual cuts.

To see that no new tile hides a shorter spatial period, the inverse
radius-one [ring rule](ring-predecessors.md) F maps the new periodic
bulk onto the old one, up to rotation. Apply the local inverse far
enough from the initial boundary. Hence the old primitive period d
divides the new spatial period. In the alternating case the two
corresponding old contact boundaries spaced d apart have different
isolated terminal bits. The new occupancies immediately to the left
of these old cuts are respectively zero and positive. The boundary
gate leaves a zero alone and changes a one to a positive number.
This works arbitrarily far out in the tail. Period d is impossible.
In the other two cases (3) already gives a period d. This proves
primitivity and the equality of the two periods by induction.

After s rows, k is at most the sum of the earlier d_i. Processing
row s takes O(k+d_s) coordinate work and space. This also accounts
for constructing the head. All widths n>=k can then be queried in
the compact form (3) by division. The construction still pays for
each of the t rows.

## 3. Why the background cannot stay at any fixed width

Put all the bulk words through time t on a common ring of width
d=d_t by repetition. Their rotation classes map to the preceding
ones under F. The time-zero class is fixed by F. At time one the
class is (2,0) repeated, distinct from all ones. It follows that
the class at time s reaches all ones **for the first time at s**.
No two of these t+1 classes can be equal. Merely counting all weak
compositions of d into d cells already gives t+1<=binom(2d-1,d).

For the sharper count use the [even sectors](paired-layers.md). At
every fixed time s the infinite word is the coordinatewise limit
of arbitrarily wide even all-one sweeps. Thus with one of the two
alignments, adjacent pairs in its periodic part have the form

    (0,2v)  or  (2u-1,2v+1) with u>=1.

For d=2m, take the rotation starting at the first cell of such a
pair. Replace each pair by (u,v), with u=0 in the first case. This
gives a composition of m into 2m nonnegative parts. Rotation by
whole pairs is allowed. The encoding is invertible before taking
rotations, so the number of these necklaces bounds the possible
bulk classes from above. A rotation by j pairs fixes exactly
binom(3k-1,k) words for k=gcd(j,m). Averaging the fixed counts gives
N(2m). Finally N(2m)<=binom(3m-1,m)<(27/4)^m, the last inequality
following from the term of degree m in (1+1/2)^(3m). The d=1 case
is immediate.

The proof also bounds every tower of such rotation classes with
the same initial two levels and pair constraint. It does not bound
the duration of an ordinary finite orbit by a logarithm. The inverse
on a finite interval has a different boundary from F.

## 4. Checks

The tests compare exact first repeats and all covered endpoints with
129 independent eroders through time 520. Through time 5,000 they
check the ring ancestor at every step, primitivity, the necklace
bound and agreement with the separately constructed opposite
[carrier lassos](transposed_caps.py). The starting index increases
to 16 at t=436 and 32 at 444. The period rises to 32 at 452. The
preperiod of the deletion record is distinct from the minimal
preperiod of the coordinate word X_t.

    python -m unittest test_erasure_bulk
