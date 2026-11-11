# Count compressed boundary families from the remaining suffix

**Constructive result.** A supplied compressed temporal boundary can be
completed in time exponential in the number w of *remaining spatial
cells*, rather than in its temporal period T. This extends to sums of
boundary words: the algorithm counts compatible suffixes for an entire
family without materializing its individual profiles.

For a binary concatenation/addition circuit with g nodes and equal word
length T, the modular counting cost is

    exp(O(w)) poly(g, w, log(T+1), log M).                 (1)

It computes both parity classes of the number of terminal-one visits.
When the family describes distinct valid temporal prefixes with a common
initial prefix, a proved uniqueness bound makes a modulus with O(w) bits
sufficient for exact counts. This avoids enormous intermediate integers
even when almost every boundary word is eventually rejected.

The circuit and its prefix-validity promise are inputs. Their efficient
construction for the unknown canonical trajectory is still missing.
This is not a subexponential canonical pulse counter.

## 1. Only Catalan-many suffix configurations are needed

Suppose k prefix cells have been specified and w>=1 cells remain. At a
given phase let q=(q_0,...,q_(w-1)) be the suffix and H the surplus of
the specified prefix. Total mass and width give

    H = w - sum(q).

The remaining Catalan inequalities are equivalent to

    sum(q_j,...,q_(w-1)) <= w-j,          0<=j<w.          (2)

Let Q_w be this set of nonnegative integer vectors. There is a bijection

    q |-> (1+w-sum(q), q) in C_(w+1),

so |Q_w|=C_(w+1). This bound is independent of k, the original total
width, and T. In particular, mass in the suffix is at most w, not n.

For q in Q_w define its contact mask

    c(q)_j = [sum(q_j,...,q_(w-1)) = w-j],    0<=j<w.     (3)

Bit j is exactly contact at the cut after k+j cells. Bit zero records
the incoming boundary itself. The terminal occupancy q_(w-1) is zero
or one.

## 2. A boundary letter acts by a deterministic partial injection

A boundary letter is (f,e), where f is flux sent into the suffix and
e is its required first occupancy, with -1 meaning unspecified. Legal
letters are

    (1,-1), (0,-1), or (-b,b) for b>=0.

From q, require q_0=e when e>=0, add f to q_0, and apply the ordinary
sweep to the w-cell suffix. Reject if the addition makes an occupancy
negative or the result is outside Q_w. Denote the resulting partial map
by B_(f,e).

These are the actual remaining gates, including the physical endpoint;
there is no unconstrained right boundary. The map is injective on its
domain: addition by a fixed f is injective, and each ordinary pair gate
is a permutation on nonnegative occupancies. Restrictions preserve
injectivity.

A closed run over a word supplies all remaining local equations. Its
surplus H is nonnegative by (2). Requiring the union of contact masks to
contain every bit makes the incoming cut contact-normalized and makes
every subsequent cut touch zero. Given an actual prefix whose earlier
cuts also touch zero, the [contact theorem](periodic-contact-transfer.md)
then says the complete periodic state is erodible.

The input-boundary contact is essential. Without it, a flux word could
be realized at a strictly larger height than its normalized height.
The initial height may also be prescribed: retain starting states with
sum(q)=w-H_0. This enforces a common initial physical prefix when known.

## 3. Count a family using finite matrices and inclusion-exclusion

For a forbidden set J of contact bits and sigma in {+1,-1}, form a
|Q_w|-square matrix for each letter. It has at most one nonzero entry
per row. Keep a transition q->q' only when c(q) is disjoint from J,
and give it weight

    sigma^(q_(w-1)).

Concatenation of words is matrix multiplication; addition of words is
matrix addition. Thus the whole circuit can be evaluated without
expanding any word or enumerating any choice sequence. The empty word
is the identity matrix. Addition preserves multiplicities: if a circuit
derives a word twice, it counts twice. Distinct-word counting therefore
requires an unambiguous circuit, or a separately justified multiplicity
correction. All words at an addition node have the same length.

Take the trace of the final matrix, restricting its diagonal to the
prescribed initial height if supplied. Sum these traces with coefficient
(-1)^|J| over all J. Inclusion-exclusion rejects precisely those closed
runs that miss any required contact. Call the two results N_+ and N_-.
Then

    even = (N_+ + N_-)/2,     odd = (N_+ - N_-)/2.         (4)

They count pairs (boundary word, initial suffix) by terminal-visit parity.
Counts are of phase-zero states, not temporal rotation classes or cycles.
The visit count is over the supplied word length T, which may be a
multiple of the primitive physical period. Only after that primitive
period is established may its parity be used as epsilon_n.

There are 2^w forbidden sets, two signs, and C_(w+1) states. Ordinary
matrix multiplication costs O(C_(w+1)^3) scalar operations per node;
the implementation can use sparsity. This proves (1). Processing one
forbidden set/sign at a time uses O(g C_(w+1)^2) matrix storage. No
temporal profile or contact-mask history is enumerated.

## 4. Exact modular recovery needs a proved final-count bound

Exact integer evaluation can still cost Omega(T) bits even when g is
O(log T). For example, on a one-cell suffix, both (0,-1) and (0,0) fix
the zero state. Their r-fold choice family creates an intermediate
weight 2^r. That state never attains the incoming contact, so all those
runs disappear under inclusion-exclusion. The only accepted run is the
all-(0,-1) word on suffix (1), with terminal parity r mod 2.

Evaluate instead modulo an odd M. Division by two in (4) uses its
modular inverse. If a proved bound B<M holds for each final parity count,
their residues in [0,M) are the exact counts. M need not be prime.
Intermediate values need not satisfy B and are never expanded.

There is a useful source of such a bound. Suppose the family is
unambiguous and each of its words is certified by an actual k-cell
temporal prefix with the same time-zero prefix u. Fix an initial suffix
q. The full initial state (u,q) has one deterministic trajectory, hence
at most one compatible boundary word of length T. Therefore each parity
count is at most |Q_w|=C_(w+1). Taking

    M = 2 C_(w+1)+1

suffices and has O(w) bits. All prefix gates, the common initial prefix,
and unambiguity are substantive promises; a short circuit alone does
not certify them. A generic modular result is only a residue until a
valid count bound is supplied. The explicit one-cell example above has
its own direct bound of one.

## 5. What this changes, and what is still required

The [fixed-lookahead obstruction](fixed-lookahead-obstruction.md) applies
to retaining individual surviving profiles. Here an entire boundary
family is contracted against the actual endpoint equations, using the
remaining physical suffix as the state space. Exponential family size
alone therefore causes no enumeration cost.

For a supplied fixed boundary word this is a general replacement for
motif-specific completion rules at a specified remaining width. For
word families, it supplies a concrete algebra in which concatenation,
independent choices, contact conditions, and terminal parity all compose.
It does not yet prove closure of a small family description when an
additional unspecified spatial column is eliminated.

A useful sufficient target is now explicit: construct, in exp(o(n))
work, an unambiguous circuit of size exp(o(n)) for the needed temporal
prefix family, leave w=o(n) suffix cells, and prove its prefix-validity
and common-initial-state promises. The suffix counts then cost exp(o(n)),
provided log T=O(n). A canonical algorithm must still obtain the primitive
period, or reduce its determination to sufficiently few such counts.
Supplying a full canonical lap and compressing it afterwards does not
meet that requirement. Neither fixed-period counts nor this conditional
suffix algorithm alone determine p_n.
