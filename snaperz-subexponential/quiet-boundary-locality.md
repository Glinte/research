# Bounded input cannot propagate through an arbitrarily long quiet block

A block fixed by the ordinary sweep can store a changing state between
input pulses. The five-sweep input `(1,1,0,0,-2)` exchanges `(0,0,1)` and
`(0,1,0)`. Arbitrarily many idle sweeps can separate successive pulses.
This is an exact driven toggle, but it cannot be cascaded merely by
putting more fixed cells on its right.

The obstruction is spatial and independent of the pulse timing. Starting
at a fixed word with zero head, a cumulative input bounded above by d
can change at most its first 2d cells. More generally, a suffix-capacity
condition certifies a permanently inactive cut under bounded input.
For a zero-net pulse returning to a fixed word with zero head, the number
of possible memory states is at most binomial(d, floor(d/2)). Neither
bound grows with the background width or the idle time.

These are driven-block results. They do not construct a canonical input
history or imply a bound on the canonical period.

## 1. A capacity barrier with a changing mass

For a k-word define

    D_k = {u >= 0 : sum(u[i:]) <= k-i for 0 <= i < k}.

Include D_0={()}. Its fixed-mass slices are the deficit domains already
used in the [wave/suffix reduction](wave-suffix-return.md). The new use
here allows mass to change through a prescribed incoming boundary.

Every ordinary gate preserves D_k. Only the suffix beginning immediately
to its right can change. A pull makes that suffix smaller. A push can
occur only when the left occupancy is at least two; the bound on the
suffix including that cell leaves at least one unused place in the
suffix to its right. Sending one unit therefore preserves its bound.
In particular the final occupancy of every state in D_k is at most one.

Start the full word at

    x = u || 0 || z,       u in D_k.

Before sweep t add f_t to its head. Require the resulting head to be
nonnegative, and put c_t=sum(f_0,...,f_(t-1)), with c_0=0. Suppose

    c_t <= k - sum(u)                                      (1)

for every prefix of the input history, including the last one. Then

    x(t) = u(t) || 0 || A^t(z),                            (2)

where u(t) is evaluated using only the k-cell driven block. The zero is
never changed, and no mass crosses either of its adjacent cuts.

To prove this, induct on t. Adding at the head changes only the bound
for the whole prefix, whose mass becomes sum(u)+c_(t+1)<=k. Removing
units cannot spoil any suffix bound. The ordinary prefix sweep preserves
D_k and leaves its terminal at most one. Its next gate against the zero
is therefore inactive, as is the gate with zero on its left. This proves
both (2) and the induction. The assertion for k=0 means that the only
legal input into the separating zero is zero.

The bound concerns the **maximum cumulative input**, not the sum of all
positive inputs. It permits arbitrarily many zero-net pulses and allows
negative cumulative input. Nonnegativity still has to hold at every
actual input step. Physical negative fluxes additionally require that
the entire head be drained; the theorem remains valid with that stricter
interface. A zero-flux reset must likewise retain its head-zero demand.

## 2. A fixed background gives a barrier within 2d cells

A nonnegative word q is fixed by A exactly when every nonterminal cell
is zero or one, and each nonterminal one is followed by zero. Indeed,
the first coordinate can be unchanged only if its gate is inactive;
induction gives the same assertion for all later gates. The final cell
may have arbitrary occupancy if its predecessor is zero.

Assume q_0=0. Locate its (d+1)-st zero, at zero-based position k, before
any exceptional final cell. The prefix u=q[:k] contains d zeros and
m=k-d ones. It belongs to D_k and has capacity k-sum(u)=d. By (1), any
legal input history with maximum cumulative input at most d leaves the
whole suffix q[k:] unchanged.

Because nonterminal ones are isolated and q starts with zero,

    k <= 2d.                                              (3)

The required zero is guaranteed to exist when the width is at least
2d+2, even if the final cell is large. For a binary fixed word it is
enough that the (d+1)-st zero exists; when it does not, the theorem makes
no cut claim. Small words can of course be evaluated in their entirety.

The prefix u(t) need not be fixed during a pulse, and the pulse duration
can be arbitrarily long. No periodicity or upper bound on individual
occupancies during the pulse is assumed. Nor is a lower bound of zero
on cumulative input needed.

## 3. The finite memory at quiet returns

Now let one fixed, supplied pulse word have net input zero and maximum
cumulative input d. Consider cycles of its return map through states
that are fixed under A and have head zero at every pulse boundary.
The preceding barrier remains
in place after every repetition, since the cumulative budget repeats.
All changes are in the prefix of length k=d+m, of unchanged mass m.

A possible quiet prefix is binary, starts with zero, and has no adjacent
ones. Its m occupied positions p_1<...<p_m lie in {1,...,k-1} and differ
by at least two. The substitution b_j=p_j-j+1 identifies these choices
with the m-element subsets of {1,...,d}. Consequently

    number of possible quiet prefix states = binomial(d,m),
    primitive return period <= binomial(d,m)
                            <= binomial(d,floor(d/2)).     (4)

This counts possible states, not necessarily reachable states. No
claim that the upper bound is attained for every d is made. The full
suffix must be fixed at each quiet return, as assumed; (2) gives the
more general factorization when its dynamics is not fixed.

For d=1, every such return is the identity. For d=2 the only possible
nontrivial quiet cycle exchanges the first-three-cell words `001` and
`010`, with an unchanged zero and fixed suffix after them. Other
initial cases have a unique quiet prefix of the required mass. This
classifies the possible nontrivial memory action for **every** legal
two-unit pulse, without restricting its duration or the number of
injections and withdrawals.

## 4. Constructive toggles and arbitrary idle padding

Here is the complete calculation for U=(1,1,0,0,-2). Each row is the
state after the named incoming flux and one ordinary sweep.

| Input | First lift | Second lift |
| --- | --- | --- |
| initial | 001 | 010 |
| +1 | 101 | 200 |
| +1 | 120 | 210 |
| 0 | 300 | 111 |
| 0 | 210 | 201 |
| -2 | 010 | 001 |

Both drains require and encounter head two. Both endpoints are fixed.
For every P>=5, repeating U followed by P-5 zeros therefore gives a
driven state together with input phase of primitive period 2P. The
input word itself has primitive period P because it has just one
negative symbol. Any full state-and-phase return must thus occur after
an integer number of pulses, and one pulse exchanges the endpoints.

A larger exact example uses the 37-sweep word

    W = (1,1,0,1,0,1, 0^30, -4).

On five-cell quiet words it acts as

    00001 -> 01000 -> 00100 -> 00001,       00010 -> 00010.

Every displayed drain encounters head four. These finite identities are
checked with the independent scalar sweep in the tests. Padding W with
arbitrary zeros therefore gives a quiet return cycle of length three.
This does not claim optimality for budget four or attainability of the
general binomial bound.

A zero can be appended to the three-cell block, followed by any fixed
suffix beginning after that zero. The barrier theorem then proves that
the appended part never changes. The toggle is a driven memory element,
not an autonomous divider with a proved reusable output interface.

## 5. What can actually be evaluated cheaply

The state space D_k has Catalan number C_(k+1) elements: the map

    u -> (k+1-sum(u), u)

is a bijection to the Catalan states of width k+1. A supplied compressed
input word can therefore be evaluated by composing partial maps on at
most C_(2d+1) states, independent of the full background width. Add
elapsed time and any additive observation to the map values to retain
exact clocks and counts. Invalid inputs, head-drain demands, and
intermediate capacity violations must produce undefined entries.

For an acyclic binary concatenation grammar with g nodes, straightforward
full-table evaluation costs O(g k C_(k+1)) elementary coordinate work,
plus integer arithmetic for clocks and counts. Repetitions can be
expanded into O(log r) concatenation nodes. The maximum cumulative
input is computed from the grammar by the usual total/maximum-prefix
composition. Reading and validating the whole background is additional
linear work. This is a supplied-input upper bound, not a construction
of that input grammar.

An entire canonical state has positive head, so the quiet zero-head
hypothesis does not apply to it. An internal canonical block might
satisfy the spatial hypothesis, but using the result there also needs
a certified incoming history and its cumulative bound. That unresolved
construction must not be replaced by a free boundary oracle.

## 6. Implementation and verification

[quiet_boundary.py](quiet_boundary.py) validates the whole fixed input,
locates the capacity barrier, computes the input grammar's exact prefix
extrema, and uses the existing partial-map evaluator with D_k as its
domain. It returns the full endpoint, elapsed clock, full terminal-one
count, and the changing prefix terminal count. Physical drain and
zero-reset requirements are retained. Missing barriers are domain errors;
illegal input words return an undefined result. A construction budget
raises an explicit exception instead of returning an unverified answer.

Six focused tests and the nine existing terminal-cap tests pass. The
[fresh audit](results/quiet-boundary-locality.json), produced by
[quiet_boundary_audit.py](quiet_boundary_audit.py), checks:

- 6,916 suffix-capacity states through width eight and 133,360 exact
  one-step factorizations, including arbitrary-mass, nonfixed right tails;
- all 3,906 input words of length at most five over unit input, drains
  one/two, free idle, and a head-zero reset, on 34 fixed backgrounds;
  12,304 cases are legal and 120,500 are correctly rejected;
- a 10,004-cell word receiving 10^100+1 toggles, each followed by 10^100
  idle sweeps. Its exact elapsed time is (10^100+5)(10^100+1).

The last constructor processes 882 grammar nodes, creates 1,331 cached
summaries, and uses twelve three-cell sweeps (24 gates). It also charges
the full background validation and endpoint reconstruction. Its changing
prefix terminal count is independently checked from the two-phase toggle
formula; its full terminal stays one. The finite scalar controls cost
447,250 sweeps and 3,728,348 gates in total, separately from construction.
These counts cover the fresh audit, not exploratory pulse searches.

This closes the proposed cascade through arbitrarily long **fixed**
backgrounds at bounded cumulative input. Oscillating backgrounds, growing
input budgets, and supplied interacting boundary programs remain outside
the result. The canonical counting problem is still open.
