# Why a firewall proof must retain the actual bulk state

Written argument, 14 September 2026. This complements the positive
[cap-cancellation theorem](cap_cancellation.md). It does not refute the
canonical permanent-front conjecture.

## 1. A precise distinction between two kinds of contact

Let P be a finite Catalan state whose entire F-cycle has final coordinate
zero, where F is the opposite inverse sweep. For any infinite continuation
c, the prefix P of the actual infinite stream evolves autonomously:

    F(P || c) = F(P) || F(c).

Indeed, after the internal gates of P the boundary carry is F(P)'s last
coordinate, zero. The boundary gate fixes that zero and starts the next
piece with c_0. Repeating this proves autonomous evolution for all time.

This does **not** imply that the completed transient cap contains P.
Some of P may already lie in the stream's periodic part, whereas the
cap replaces the suffix after its transient by completing zeros.

For example, P=1300 has the zero-terminal F-cycle

    1300 -> 2110 -> 3010 -> 1300.

Starting from the genuine lasso 1300 || 111..., the next two minimal lassos
have caps 2110 and 300. The actual infinite stream still begins with
3010 after two steps, but its cap has size three and has lost contact 4.
Thus zero-terminal cycle membership alone is insufficient to preserve
that right-hand cap contact. This example is not the canonical stream
and makes no claim that its front vanishes.

## 2. A cap-only robustness theorem is too strong

Consider the following deliberately enlarged transition relation on caps:
given K, choose **any** admissible mean-one lasso with cap K and with
power-of-two minimal period, then take the cap of its F-image.

The choice can change both the periodic word and where the transient
ends within K's trailing zeros. It does not preserve the canonical bulk
history. This is exactly the information discarded by retaining only K
and demanding a theorem uniform over all its admissible realizations.

**Theorem.** Every nonempty Catalan cap can reach the empty cap in at most
2|K| steps of this enlarged relation. Therefore no subset of caps that
contains a nonempty cap, excludes the empty cap, and is closed under all
these transitions exists.

### Constructing one admissible synchronization

Let h be the number of trailing zeros of K, and write K=u 0^h with u
ending in a positive symbol. Scan u to obtain the usual common output v
and carry a. The cap identity gives

    F(K)=v 1^a 0^(h-a+1),    0<=a<=h+1.

Choose a power of two q>=h+5. We construct a cycle C of length q,
mean one, completion depth h, ending in zero, such that a is already
on a periodic carry trajectory driven by C. Consequently lambda=0.

If 0<=a<=h, set b=h-a+1 and d=q-h-3>=2. Choose a filler B of length d:

    B=1^d                  if d is even;
    B=201 1^(d-3)          if d is odd.

Both 11 and 201 carry positive input carry to positive output carry;
each has mean one and nonnegative internal mass excess. Set

    C=0^h b B (a+2) 0.

Starting at a, the first h zeros drain to zero; b loads a positive carry;
B keeps it positive; a+2 changes it to a+1; the final zero changes it
back to a. Thus the carry is periodic after one driver lap. The total
mass is q and the greatest prefix deficit is h.

If a=h+1, set

    C=0^h 1^(q-h-2) (h+2) 0.

One lap permutes the two starting carries h and h+1. After the first h
zeros they become 0 and 1; each input 1 swaps those values; the last
two inputs map them back bijectively to h+1 and h. Thus a is periodic
after one or two laps. Again the cycle has mass q and depth h.

The primitive period of either word divides q, so it is a power of two.
Because u ends positively and C ends in zero, u cannot be shortened by
absorbing its final symbol into the periodic cycle. Thus u || C^infinity
has exactly cap K and the claimed positive minimal preperiod. It is
admissible: u has nonnegative height, ends at height h, and the cycle's
minimum relative height is -h.

The carry starts periodically, so synchronization is immediate. The
child cap has size n-a and is v 0^(h-a+1), by the cancellation theorem.

### Why the construction eventually erodes every cap

If a>0 the size strictly decreases. If a=0 the size stays fixed and the
child is F(K). But in this case u has at least two symbols. Its final
positive input can yield zero carry only by being 1 with a positive
previous carry. The last positive emitted symbol is consequently at
least 2. Therefore F(K)'s last positive coordinate is at least 2.

At the next constructed step, scanning through that coordinate leaves
carry at least one, whether the preceding carry is zero or positive.
The size then strictly decreases. Hence there is a decrease at least
once in every two steps, proving the 2n bound. QED.

## 3. Consequence for the actual research target

This theorem rejects a particular overapproximation, not the canonical
front. The canonical periodic word evolves together with the transient;
it cannot be replaced by the manufactured words at each step. Even the
location of its minimal split carries information omitted by the cap alone.

A useful invariant should therefore be stated on the joint cap/bulk state,
for example I(K,C), with C rooted at the actual synchronization phase.
The three obligations are initialization, preservation under the **same
exact width-extension map**, and exclusion of K=(). No permanent-front
invariant satisfying all three has yet been supplied.

The original 46-cell factor has been recovered from the reconstructed cap
at width 250,000, between contacts 4026 and 4072. Its full cycle closes at
304,508; its final coordinate is always zero, and its last positive
coordinate is 1 at 152,254 phases. This reproduces the stated cycle
evidence, while the argument above explains why that information alone
does not establish a cap-only robustness theorem.

## Reproduction

```sh
python3 cap_boundary.py > results/round54-boundary.json
.venv/bin/python -m pytest -q test_transposed_caps.py test_cap_boundary.py -W error
```

The boundary audit checks every one of the 2,055 nonempty Catalan caps
through size eight and records the constructed erosion of the recovered
46-cell factor. Its arbitrary choices are labelled explicitly in both
the code and results. They are not counterexamples to canonical evolution.
