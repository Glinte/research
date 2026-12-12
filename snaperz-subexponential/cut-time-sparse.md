# Counting long-tail returns at a fixed reverse-erasure cost

Let m,s be nonnegative integers. Count all Catalan prefixes u of
width m whose [reverse erasure](reverse-erasure.md) costs s inverse
sweeps. Call their number N. For any L>=s+2 put y=u || 1^L and
n=m+L. Its first positive inverse terminal wait g satisfies

    g >= 2n+s-2.

Partition the N prefixes into three classes.

* **Failures** have strict inequality. Write B for their number.
* **Fixed** prefixes give equality and F I^g y=y, where F is the
  contact reflection.
* **Paired** prefixes give equality and F I^g y differs from y.
  Write C for their number. The reflected partner can have fewer
  than L trailing ones, so C need not be even.

These classes are independent of L in the stated range. The
[algorithm](cut_time_sparse.py) computes N, N-B and N-B-C in

    exp(O(s)) poly(log(m+2)) bit work,

including preprocessing. Each count is eventually quasipolynomial
in m for fixed s. Write P_r(m)=(m/2)^r/r!. For s>=3 and
s=o(sqrt(m)), uniformly,

    N = P_s(m)                         (1+O(s²/m)),
    B = floor((s-1)/2) P_(s-1)(m)      (1+O(s²/m)),
    C = P_(s-2)(m) / 5                 (1+O(s²/m)).            (1)

For s<=2 all prefixes are fixed.

There is a strong distinction between this count and canonical
membership. At a given physical width n, **at most one** fixed
extension with s>0, across all such m and s, can be on the packed
root cycle. Thus for s>=3 the number of canonical extensions with
equality is at most 1+C. These are counts
of a particular class of terminal returns. They do not bound how many
other events occur in the canonical lap.

## 1. Packet positions and simultaneous validity

Use the [peak schedules](cut-time-peaks.md). The inverse waits of u,
listed by increasing width, form a word q of length m and mass s.
Exactly the valid q arise, with u=U((),q) uniquely. Put p=q || 0^L.
Then p is admissible and y=U((),p). By the
[direct gap test](cut-time-peaks.md#6-direct-tests-for-terminal-gaps),
equality holds exactly when rho(p) is valid too. The reflected
endpoint is U((),rho(p)). It equals y exactly when rho(p)=p.

Factor p from the left into packets x || 0 where x is Catalan,
possibly empty. Stop each packet at the first strict prefix deficit.
There is enough padding to finish all of them. Write
x_1,...,x_l for the nonempty Catalan words, with r_i=|x_i|, so
sum r_i=s. Let e_i count the empty packets immediately before x_i.
Trailing zeros are implicit. At s=0 the only word is all zeros.
Otherwise, with j the zero-based last positive index in x_l,
the e_i are arbitrary nonnegative integers satisfying

    sum e_i <= M = m-1-j-sum_(i<l)(r_i+1).                    (2)

Indeed this says precisely that the last positive lies inside q.
All later zeros, including the rest of the final packet, fit by
L>=s+2. This construction is bijective. By the separator rule (12)
of the peak calculation, rho acts on x_i by rho_d with

    d = 1 + sum_(k<i)(3r_k+2) + 2 sum_(k<=i) e_k.             (3)

All intervening zeros remain in the same places. This also proves
the independence of L.

To check validity, keep the first R bits of the ordinary forward
deletion stream of the prefix constructed so far, where R is the
total remaining wait. The initial stream is 0^s. For one next
coordinate a, apply the [single-cell queue](queue-cycles.md)
P to the stream. Its output is the deletion stream after appending
a one by [driven composition](lazy-deletion-counting.md). Require
the first a bits to be zero and discard them. Exactly then, a
ordinary sweeps take place without a deletion, and the remaining
bits are correct for the next test. In particular P complements
the first bit. Run this procedure simultaneously on p and rho(p).
At each packet boundary their remaining R agree, even if they
differed inside the packet.

## 2. A finite count with binary width

Enumerate the ordered lists of nonempty packets of total mass s.
There are at most 2^s 4^s lists by compositions and Catalan counts.
For each, compute the ordinary periods of D K(x_i) by literal
iteration. Their least common multiple D0 is at most their product,
at most 4^s. Thus (3) need only be accumulated modulo D0.

A finite graph keeps the next packet index, d modulo D0, the two
deletion streams above, and one bit for whether the packets have
all matched. A rejected original stream is discarded. A rejected
reflected stream is marked invalid, so the original still counts
towards N. Start at the first packet, d=1. There are two kinds
of edge.

* Spend one unit from (2) to append an empty packet, applying P
  to both streams and adding two to d. After all packets are used,
  remaining units give a unique self-loop path.
* Spend no units to process the next packet x_i || 0 and its
  transform rho_d(x_i) || 0. Increase d by 3r_i+2.

The second edges form a deterministic acyclic graph. Take their
closure once initially and once after each unit edge, allowing
every stopping level. Raise this unit transition matrix to M by
squaring and sum at the completed level by class. A negative M
contributes nothing. Closure positions encode the e_i exactly,
so there is no multiplicity from timing the packets.

There are exp(O(s)) states. Powers up to M count paths with at most
s packet choices and otherwise deterministic unit transitions.
Their entries are bounded by binom(M+s,s), since a partial path
is specified by the nondecreasing times of its packets, with any
unused final choices accounted for by the terminal slack. More
explicitly, an entry between fixed levels with k packet transitions
is bounded by binom(M+k,k) even with an initial closure. Thus the
matrix entries and the accumulated sums have O(s log(m+s+2)+1)
bits. Ordinary matrix multiplication and binary powering give the
claimed bound.

For fixed s, each run of empty packets evolves deterministically
on a finite set and hence is eventually periodic. Split each run
into finitely many exceptional lengths and arithmetic progressions
of lengths with the same destination. For a fixed sequence of
choices the generating function in the budget M has a monomial
numerator and a product of factors 1-z^d in its denominator,
including 1-z for terminal slack. Replacing the periods by a
common multiple gives eventual quasipolynomial coefficients of
degree at most l. Summing over the finite lists proves the claim.

## 3. Large widths and small costs

Consider first a list of l singleton packets. Before each packet
exactly one parity of e_i makes the next wait valid, because P
complements the first bit. This parity may depend on the previous
choices. Choose the integer parts floor(e_i/2) freely and recover
the parities successively. Condition (2) sandwiches their allowed
total between m/2-O(l) and m/2. Hence for l=o(sqrt(m)) their
number is

    P_l(m) (1+O(l²/m)).                                       (4)

This follows by counting nonnegative l-tuples of sum at most D
as binom(D+l,l) and bounding each of the l factors by m/2+O(l).
All singleton packets are fixed under every rho_d.

The same parity is necessary at the first wait of **any** nonempty
packet, so a specified list of l words gives at most
binom(floor(m/2)+l,l) choices. Put h=s-l. There are at most

    4^h binom(s-1,h)

lists at that level, since the r-th Catalan number is at most
4^(r-1) for r>=1. Relative to P_s(m) the total contribution of
level h is bounded by

    exp(O(s²/m)) (8s²/m)^h / h!.

This proves the first line of (1). Levels h>=2 contribute only
O(P_s(m) s^4/m²).

At h=1 exactly one packet has mass two. Its possibilities 11 and
20 are both fixed for odd d and interchanged for even d. Given
the first-bit parity above, exactly one of them passes. Indeed if
P of the current stream starts with 00 then 20 passes. If it
starts with 01 then 11 passes, by the next complement. Thus a
failure occurs just when d is even, meaning an odd number of
singleton packets preceded this one. This gives floor((s-1)/2)
choices of its position. The packet word is then forced at that
position, with either last-positive offset affecting the budget by
at most one. Count parities as in (4), and use the h>=2 estimate
to obtain the second line of (1). No paired solution occurs here.

For paired solutions consider the first packet differing from its
reflection. Mass two is excluded by the preceding argument. At
mass three the complete rule is

    d = 1 mod 5,     201 <-> 300,     incoming stream starts 11. (5)

Both choices pass. If any wait remains after this packet, their
outgoing streams have opposite first bits. Thus no later packet
can pass on both sides, since the empty packets toggle both bits.
For a direct verification of (5), the five Catalan words are

    111, 120, 201, 210, 300.

They form one ordinary sweep cycle. The admissible three input
bits for the five words in this order are respectively

    101, 100, {110,111}, none, {110,111}.

Thus only the indicated pair can differ and both pass. Direct
triangle evaluation gives rho_1(201)=300. The images run through
five distinct words with d since the sweep cycle has length five.
For the outgoing first bit, on either input 11ab, the streams
after packets 2010 and 3000 have opposite heads. This last finite
check takes four inputs. All these checks are also in the tests.

At h=2 this leaves exactly a final mass-three packet after s-3
singletons. The empty-packet action on two bits is the four-cycle
00,10,01,11. Thus the last e_i must take one residue modulo four
to give 11. Formula (3) fixes one residue modulo five independently.
There are two choices of the final packet. Counting as in (4)
gives the factor 2 times 2/20, or 1/5, relative to P_(s-2)(m).
In detail the final coordinate has form 20k+e with 0<=e<20.
After dividing the total budget by two it contributes 10k+O(1).
Allowing a free remainder from zero to nine multiplies the count
by ten and changes the budget bounds by at most nine.

For h>=3 a paired list must have either a final mass-three packet
or some packet of mass at least four. Thus its list bound improves to

    4^h [binom(s-3,h-2) + l binom(s-4,h-3)].

Indeed reserve two excess units at the last packet, or three at
any chosen packet, before distributing the rest. Relative to
P_(s-2)(m), summing these levels now costs O(s²/m). For example,
use (s-2)!/(s-h)! <= s^(h-2), and bound the bracket by
2 s^(h-2)/(h-3)!. This proves the final line of (1).

## 4. Canonical consequence and checks

In the [peak section](cut-time-peaks.md) the preceding peak is
P((),p) on every one of these extensions. It is fixed under J
exactly for the fixed class. The packed root already gives one
J-fixed vertex and a reversed cycle has at most two. Distinct p
at the same physical width give distinct peaks. Thus at most one
fixed extension with s>0 can lie on the canonical cycle. If it
occurs, (10) of the peak counter also forces epsilon=0 and the
period to have the parity of s.

Run `python -m unittest test_cut_time_sparse` for direct comparison
against all Catalan words through width nine and s<=4, the small
packet tables, and binary widths up to 10^100. For instance
`python cut_time_sparse.py 20 5` gives 1,222 total prefixes,
461 exact extensions, and 429 fixed ones.
