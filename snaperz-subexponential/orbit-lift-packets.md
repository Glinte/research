# Independent concatenations at a reflection phase

Here A is the ordinary sweep and K is the root-anchored reflection.
A rank contacts zero when its zero-based position equals its zero-based
rank. At width b call a word eligible when it satisfies all of the
following.

* It is Catalan, belongs to the staggered even sector, and K fixes it.
* Every rank contacts zero somewhere in its first b states under A,
  including the initial state.

The [contact criterion](periodic-contact-transfer.md) implies
erodibility. For b a positive multiple of 24, the
[constructor](orbit_lift_packets.py) gives distinct prefixes E_b(u)
of width 3b indexed by arbitrary strings u of b/4-2 bits. For **every**
eligible z of width b,

    E_b(u) || z is eligible at width 4b.                     (1)

The first terminal one in the isolated E_b(u) occurs at exactly b+3.
Thus (1) can be used repeatedly, starting at an arbitrary eligible
word such as R_b. At width B=4^j b this gives

    2^((B-b)/12-2j)

independent words using only ordinary spatial concatenation. Their
reflection relation has no unknown phase shift. This strengthens the
[isolated endpoint family](orbit-lift-endpoints.md) by permitting
exact cutting and pasting. It does not evaluate a canonical period.

## 1. A contact moving at one mark per alternating round

Use [paired layers](paired-layers.md) with initial phase 1. Write D_j
for the depth 3j-s_j of mark j, numbering marks from zero. The first
rank of pair j has depth D_j. The second has depth

    D_j+1-[g'>1][s_j differs from L modulo 2],

where L is the current phase and g'=3+D_j-D_(j+1). The sentinel
D_m=0 is used beyond the last mark. Put g=3+D_(j-1)-D_j. The row
update, computed on the old data, decreases D_j by one for s_j=L
modulo two, g<=2 and g'>1. It increases D_j by one for opposite
parity and 2<=g<=3. All other marks retain their depths, including
the fixed mark zero. The phase flips each row.

Take the following initial list of depths. Digits stand for single
entries. There are k arbitrary binary choices in the prefix.

    P = 0202 || k choices of 0202 or 1024 || 0202,
    W = 021002,
    D = P || W^l,            p=length(P)=8+4k,  l>=1.

The depth inequalities are immediate at every join. As in the
[endpoint construction](orbit-lift-endpoints.md), lift at phase 1
to an alternating gap state Z. Let B=VU denote one full alternating
round with odd one-based gates U acting first.

The following claims hold on every length.

1. V fixes Z.
2. All ranks in P contact zero by round eight.
3. All ranks in the repeated W portion contact zero by round
   T=6l+3. This is the **first** contact of the final rank.

For the first two claims the earlier endpoint certificate applies to
prefix targets whose dependencies avoid W entirely. A target mark i
needs only entries i-8 through i+9 for eight rounds and rank decoding.
If i<p and its dependencies reach W, its leftmost dependency is at
least p-17, and it needs at most two copies of W. Retain the final
five four-mark blocks and prepend the mandatory 0202 when trimming
a longer prefix. This preserves all parities and dependencies. For V
it suffices to check a single row at phase zero, covered by the same
short tests, including the W-to-W join and true end. The routine
`prefix_certificate()` uses the actual gap toggles on the 62 words
with k from zero through four and l=1,2. It also checks that the
last mark of P has depths 2,1,0,0 at times 0,1,2,3.

Here is the complete propagation rule for claim 3. For the mark at
index p+j, let i=j mod 6. Its depth at time t for t<=j+4 is entry i
of the indicated row, starting with entry zero on the left.

| Time | Six entries |
| --- | --- |
| t<=j+2, t mod 6 = 0 or 5 | 021002 |
| t<=j+2, t mod 6 = 1 or 4 | 011011 |
| t<=j+2, t mod 6 = 2 or 3 | 002021 |
| t=j+3 | 100100 |
| t=j+4 | 200200 |

For verification let Q_t be the appropriate one of the first three
rows extended periodically, and F,G be the last two rows. Before
t=j+2 the three arguments of the mark update are from Q_t. On that
periodic background one row sends Q_t to Q_(t+1) by the displayed
gap tests. At t=j+2 the arguments, indexing rows cyclically, are

    F[i-1], Q_(i+2)[i], Q_(i+2)[i+1].

At t=j+3 they are

    G[i-1], F[i], Q_(i+3)[i+1].

Substitution for i=0,...,5 gives respectively F[i] and G[i]. At j=0
the left input is exactly the certified 2,1,0,0. At the final mark
the right input is always the required zero. These checks give the
table by induction in t.

In copy h numbered from zero the following pairs of times witness
the first and second rank contacts. They follow by substituting the
table in the pair decoding. The right neighbor for t=j+4 is still
covered by its own t=(j+1)+3 row.

| i | First rank | Second rank |
| --- | ---: | ---: |
| 0 | 0 | 2 |
| 1 | 2 | 6h+5 |
| 2 | 6h+5 | 6h+6 |
| 3 | 0 | 1 |
| 4 | 0 | 6h+8 |
| 5 | 6h+8 | 6h+9 |

At j=6l-1 the mark depth stays positive through 6l+1. At 6l+2 its
depth is zero but the second rank has depth one by the phase test.
Its first contact is at 6l+3, as claimed.

## 2. Ordinary coordinates and the delayed prefix

Choose p=b, l=b/12 and k=b/4-2. The ordinary width of Z is d=3b.
Write rho for the retiming to B and Y=rho^(-1) Z. By V-fixity and
the [reflection calculation](orbit-lift-endpoints.md), K Y=Y. The
ordinary Y is staggered, since the mark count d/2 is even. For rank
i numbered from **one**, the offsets are

    a_(2j+1)=d/2-j,         a_(2j+2)=d/2-j-1.

A contact at B-time s occurs in Y at ordinary time s+a_i. In
particular, by the zero final offset the first terminal contact is
T=b/2+3. K reverses time and preserves the terminal coordinate.
Consequently Y has no terminal contact at times strictly between
-T and T. Put

    x=E_b(u)=A^(-b/2) Y.

This preserves the staggered sector because b/2 is even. Its first
terminal contact is t_*=b+3. We also have K x=A^b x. The map from
the bits to x is injective by the paired lift and the bijective
retiming and sweep.

The routine `reflected_sample` computes x without any inverse
retiming oracle. Rank i at ordinary time -b/2 in Y has the same
position as at time d-i+b/2 by K-fixity. Subtracting a_i gives
the same B-time d/2-j-1+b/2 for both ranks of pair j. These samples
take O(b^2) small-integer operations.

## 3. Proof of the concatenation

Let z be eligible of width b. Until t=t_*-1 inclusive the full
ordinary sweep factors on x||z. At t=t_* the newly formed terminal
one may take particles from z, but the first d ranks still occupy
exactly their sites in the isolated A^(t_*) x.

At later times rank i<=d continues to agree through t_*+d-i.
Indeed the next position of rank i<d depends only on the old
positions of ranks 1 through i+1, by the left-to-right
[rank gates](facilitated-sweep.md). Each further sweep can lose
agreement on at most the last remaining rank.

The word x||z is staggered because x ends with zero and z has even
head. For its K reflection sample rank i at time d+b-i by the
[diagonal formula](reflection-bridge.md). For i<=d this sample
still agrees with x alone. It equals the same rank in K A^b x=x.
For i=d+j the sample time b-j occurs during independent evolution
and gives the site in K z=z with offset d. This proves K-fixity.

For contacts, all ranks in z receive their original witnesses
during the first b states. A rank i in x has an isolated witness

    b/2+s+a_i <= t_*+d-i

since s<=T and a_i<=d-i. Hence that witness also holds in x||z.
It occurs by t_*+d/2<=d+b-1. Thus (1) follows. The count in the
introduction sums b' /4-2 over b'=b,4b,...,B/4.

Run `python -m unittest test_orbit_lift_packets` for the local
certificate, the propagation table on long words, all first packets
at b=24, and independent ordinary contact and reflection checks on
two concatenations through width 768.
