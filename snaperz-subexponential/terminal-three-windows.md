# Closed three-periodic window laws and unique extremizers

Let C_j=0 for j<0 and C_0=1. For phase c in {0,1,2}, put

    beta_c(t)=1-[t+c=0 mod 3].

Thus these are the three rotations of 011011..., with two ones per
period. Let N_(c,k)(n) count width-n Catalan states whose first k terminal
observations, including time zero, equal beta_c. Define

    h=[k=c+1 mod 3].

**Theorem.** For every k>=1 and n>=0,

    N_(c,k)(n) = C_(n-k),                    h=0;
                 C_(n-k+1)-C_(n-k),         h=1.       (1)

The empty state has constant observation zero, as in the Boltzmann law.
The corresponding window polynomial is simply

    Q_(c,k)(z)=z^k                         if h=0,
               z^(k-1)(1-z)               if h=1.     (2)

No growing suffix catalogue is needed. The proof classifies the unique
inverse-cone suffix at every horizon and gives an endpoint bijection
with a smaller Catalan domain. It also proves that the previously
constructed sharp witness x_n is the **only** width-n state attaining
n+1 observations of a two-one three-periodic word.

For all nonconstant three-periodic words, including the one-one words,
the extremizer is still unique except at widths two and four, where
there are exactly two. This strengthens the earlier existence and
[finite barrier theorem](terminal-three-barrier.md).

These are full-domain counts and interval identities, not canonical
orbit frequencies or a subexponential period algorithm. The ordinary
intervals below have duration at most n.

## 1. The inverse frontier has one admissible branch

Read a ballot suffix from right to left. Its current deficit is
h=k-sum(s), so its next occupancy a can be any integer 0<=a<=h+1.
The [inverse-frontier compiler](terminal-boltzmann-law.md) passes a
through the carriers of the already initialized inverse-sweep layers.
At each layer use the inverse pair gate J(a,b): keep its left output
as the new carrier and pass its right output to the next layer. The
last propagated value is the newly exposed inverse terminal bit.

For an inverse-time phase sigma, require bits

    b_j=1-[j+sigma=0 mod 3], j=0,1,... .

There is exactly one accepted frontier at every positive depth. Here
q>=0 and concatenation is implicit:

| sigma | Depth | Frontier | Deficit | Unique next input a |
| --- | --- | --- | --- | --- |
| 0 | 3q | (201)^q | 0 | 0 |
| 0 | 3q+1 | 0(120)^q | 1 | 2 |
| 0 | 3q+2 | (120)^q11 | 0 | 1 |
| 1 | 3q | (120)^q | 0 | 1 |
| 1 | 3q+1 | (201)^q1 | 0 | 0 |
| 1 | 3q+2 | 0(120)^q1 | 1 | 2 |
| 2 | 3q+1 | (120)^q1 | 0 | 1 |
| 2 | 3q+2 | (201)^q20 | 0 | 0 |
| 2 | 3q+3 | 0(120)^q11 | 1 | 2 |

For sigma=2, initialize the depth-one frontier with the forced input
one. The depth-zero rows for sigma=0,1 are the empty frontier.

This is an all-q transition table, not a fitted pattern. The bulk
checks reduce to four fixed carrier identities, before appending the
final propagated value:

| Block | Incoming carrier | Emitted carrier block | Outgoing carrier |
| --- | --- | --- | --- |
| 120 | 0 | 021 | 0 |
| 120 | 1 | 201 | 1 |
| 201 | 0 | 012 | 0 |
| 201 | 1 | 210 | 1 |

The outgoing carrier equals the incoming one, so each row holds for
arbitrarily many block copies. A leading zero sends the possible
incoming values 0,1,2 to propagated values 0,0,1 respectively. Applying
the remaining one- or two-cell tails proves every frontier row. At
deficit zero, the other input in {0,1} gives the wrong bit. At deficit
one, inputs zero and one both give the wrong bit, while input two
gives the required bit. Thus every alternative branch is rejected.
The identities (012)^q0=0(120)^q and 1(201)^q=(120)^q1 account for
the displayed rotations at row boundaries.

The audit gives a small exact certificate for this all-q statement.
Once a block returns its carrier unchanged, each output is a word
U A^q V. Equality with a proposed child X B^q Y can be certified by
checking only q=0 and q=1. To prove sufficiency, suppose |U|<=|X|.
The q=0 equality forces X=UP and V=PY for some P. Cancelling the q=1
equality gives AP=PB, hence A^qP=PB^q for every q. The other prefix
length order is symmetric. Thus the two checks prove a word identity;
they are not an extrapolation from two samples.

The forced original occupancies, in right-to-left reading order, are:

    sigma=0: 0,2,1,0,2,1,...
    sigma=1: 1,0,2,1,0,2,...
    sigma=2: 1,1,0,2,1,0,2,... .                       (3)

Their reversals give the unique accepted suffix s_(sigma,k). Its
deficit is one exactly when k=sigma+1 modulo three, and zero otherwise.
When the deficit is one its first coordinate is zero; removing that
coordinate leaves a Catalan state. At deficit zero the whole suffix
is Catalan. All these words consist of powers of 120 or 201 with
bounded prefixes and endings, so coordinate access is constant-size
integer arithmetic even for a binary-supplied enormous k.

## 2. Chronological windows and the endpoint bijection

Reverse a chronological beta_c window of length k. Its inverse phase
is

    sigma=1-k-c mod 3.

Substitution in the preceding deficit rule gives precisely
h=[k=c+1 mod 3]. Let s be its unique suffix, and put T=s when h=0,
or T=s with its leading zero removed when h=1. The complete class of
ordinary intervals with this terminal window is

    x=I_n^(k-1)(u||T),
    A_n^(k-1)x=u||T,                                  (4)

with the following exact domains:

* If h=0, u is any Catalan state of width n-k.
* If h=1, u is a Catalan state of width n-k+1 ending in zero, or is
  empty. The empty option applies at n=k-1.

For n>=k, this follows from the finite inverse light cone and its
unique suffix. In the deficit-one case, the leading zero of s belongs
to u; the remainder T is balanced. Conversely every indicated u||T
is Catalan and has the required inverse cone.

For n<k, prepend k-n zeros to the endpoint. Inverse gates satisfy
I(0^r||y)=0^r||I(y), so the same cone proof applies. Its mass is n,
while the unique suffix has mass k or k-1. Thus no widths below k-1
are possible, and at width k-1 the sole endpoint is T with h=1.
This proves the small-width part of the classification as well.

The inverse sweep is a bijection. There are C_(n-k) prefixes in the
first case. In the second, the number is C_(n-k+1)-C_(n-k), since
removing a terminal one bijects terminal-one states with the smaller
Catalan domain. The empty convention gives one at n=k-1. This proves
(1) directly, without a probabilistic assumption.

The ordinary interval clock and post-sweep terminal count are

    clock = k-1,
    visits at times 1,...,k-1 = k-1-floor((k-1+c)/3).   (5)

Thus the endpoint, clock, and visit parity are all explicit for this
parameterized family. Source reconstruction in the implementation
still performs k-1 literal inverse sweeps and charges their gates.
No cheap recognition of a source on an unknown canonical orbit, or
free construction of that source, is assumed.

## 3. Unique extremizers and exact run lengths

For k>=2 the three phase words are distinct. Exactly one phase has
deficit one, so the total number of states matching some beta phase is

    E_k(n)=C_(n-k+1)+C_(n-k).                          (6)

At k=n+1 this is exactly one, with c=n modulo three. The endpoint T
in (4) is then

    (120)^floor(n/3) || 1^(n mod 3).

This is the known diagonal endpoint A_n^n x_n. Hence the previously
constructed erodible witness x_n is the unique extremizer among **all**
Catalan states, not only among the known erodible family. The statement
does not say that x_n lies on the canonical root cycle.

Let L be the longest initial match to any of the three beta phases.
Then every nonempty state has 1<=L<=n+1, and

    #{L=1}=C_n-C_(n-1)-C_(n-2),
    #{L=ell}=C_(n-ell+1)-C_(n-ell-1),  ell>=2.        (7)

These formulas follow by subtracting E_(ell+1) from E_ell, with E_1=C_n.
They give the complete distribution at every width without traversing
the width-n state space or any ordinary cycle.

For the Boltzmann law at 0<z<=1/4, or for the uniform-large-width limit
at z=1/4, (6) gives

    Pr_z(L>=k)=z^(k-1)(1+z),             k>=2;
    Pr_z(L>=k | L>=2)=z^(k-2).                         (8)

Thus the additional matching length after the first two observations
has a geometric distribution, with continuation probability z. The
mean is (1+z^2)/(1-z), equal to 17/12 at criticality. In particular

    Pr(L>=k)=5/4^k,  k>=2.                            (9)

This also gives an exact quantitative reconciliation with the absence
of infinite period-three histories: every finite prefix is possible,
while the probability of following it forever is zero. These are
ensemble probabilities, not canonical-cycle frequencies.

## 4. Include the other three nonconstant phases

Write gamma_c(t)=[t+c=0 mod 3] for the one-one rotations. Every such
word of length six contains 1001, the universally forbidden section
gap of three. Hence these runs have length at most five at every width.
Their only nonzero longer short-window polynomials are

    Q_100=Q_001=z^3,       Q_010=z^2-z^3,
    Q_0010=Q_0100=z^4,     Q_00100=z^4-z^5.            (10)

The complete finite-cone certificate through length five proves these
short formulas at all widths. At most C_6=132 suffixes are required;
this finite check is separate from the all-horizon induction above.

The union over **all six** nonconstant phases therefore has polynomial

    length 1 or 2: 1;
    length 3:      2z^2(1+z);
    length 4:      z^3(1+3z);
    length 5:      2z^4;
    length k>=6:   z^(k-1)(1+z).                       (11)

The first two rows handle duplicate short words rather than counting
phases with multiplicity. Multiplying by C(z) gives exact all-width
counts; subtracting consecutive rows gives the longest-run counts.

For nonempty width n, (11) proves that the full n+1 barrier is attained
by exactly one state except at n=2 and n=4, where it is attained by
two. At n=2 the additional state is (2,0), with word 010. At n=4 the
additional state is (3,1,0,0), with word 00100. At all n>=5 the unique extremizer is
x_n, since every one-one phase has already failed by length six.

## 5. Implementation and scope

[terminal_three_windows.py](terminal_three_windows.py) evaluates (1),
(2), (7), and (11) with a constant number of Catalan terms. It retains
sparse exponents, compressed endpoints, and probabilities in the form
numerator/4^k. Explicit word, state, probability-denominator, and
Catalan-number outputs have caps; a cap failure is not a negative
mathematical result. Exact integer counts must pay for their output
bits. A length such as 10^100+18 remains usable symbolically.

The interval constructor validates its prefix domain and explicitly
charges inverse source construction. These intervals last at most n
sweeps. Thus this is a genuine closed family with endpoint and parity
readout, but it does not skip an unknown long canonical clock or prove
subexponential counting. No general closed recursion for arbitrary
terminal words is supplied.

Seven tests compare the formulas against the full polynomial compiler,
all prescribed prefix intervals, the earlier sharp witnesses, exact
longest-run distributions, and compressed enormous-length controls.
The [independent audit](terminal_three_windows_audit.py) and
[saved results](results/terminal-three-windows.json) include:

* The complete nine-row all-q certificate: 93 local gate checks and
  18 word-cancellation checks. Every legal input is tested, including
  the rejected inputs; every bulk carrier is proved fixed.
* All 23,714 Catalan states through width ten, including empty, using
  274,667 independent forward sweeps and 2,371,856 gates. All phase
  counts, longest-run distributions, and extremizer lists agree.
* 2,064 explicit prefix intervals, checking source, endpoint, clock,
  and post-sweep terminal count. Source construction uses 11,352
  inverse sweeps and 134,354 gates; forward verification pays the
  same amounts separately.
* Generic pruned-frontier controls at horizons 16,64,127. At horizon
  127 they still use 18,627--18,711 gates; the closed law supplies its
  one- or two-term polynomial directly. These are construction costs,
  not a claimed speedup on a complete canonical orbit.
* A symbolic width 10^100+17 extremizer query, with count one and
  independent checks against the old diagonal endpoint and visit
  formula. Its huge word, state, probability denominator, and unrelated
  huge Catalan-number output all remain capped.

    python -m unittest test_terminal_three_windows -v
    python terminal_three_windows_audit.py
