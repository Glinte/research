# Short site histories with superpolynomially many rank joins

There are genuine Catalan laps, of unbounded widths n, on which

\[
     D=O(\sqrt n),\qquad J\ \ge\ 2^{\Omega(\sqrt n)}.
\]

Use the [individual occupancy ratios](local-history.md) and
[distinct rank contact endpoints](rank-merge.md) on the first lap
of the specified state. The bounds also hold with cyclic factors in
D or the initial phase omitted. Every rank cut has a contact in
every O(n) consecutive sweeps. Thus even a polynomial bound on J
in terms of n and D fails for general inputs. The examples have a
permanently empty tail and are outside the packed orbit. Their J
lower bound is still subexponential in n.

The [silent products](local-history-products.md) have a permanent
rank gap at each join. Here each left block periodically exchanges
mass with the next one. After three sweeps it has restored the
independently predicted trajectory. This suffices to make the rank
counter record a large fraction of a long joint lap.

## 1. A scanner with a marker and r instructions

Use the [ordinary scanner](frontier-unary.md#2-a-finite-ordinary-implementation)
with spacing 541 and base price 1627. We give its parameters for
reproducibility. A tape x of length \(L=m+1\) and mass C, with
register Z of mass eight, has the section code

    w = (2+x_0,1^541, ..., 2+x_(m-1),1^541, 0,x_m,K^(-1) Z).

Here K is the [tail triangle](frontier-rotation.md), and Z is padded
to length \(m+C+7\). The decoded row is
\((1,w_0+1,I K(w[1:]))\), where I is inverse sweep. With
\(i=542m\), this has width and mass \(N=i+m+C+10\).
The code prefixes through the fixed zero at i have surplus at least
zero. The register is Catalan on its mass before padding, and K and
its inverse preserve these prefix bounds. Thus the code's maximum
deficit is one at its end, covered by the extra mass in decoding.

A scan pops letter a and takes \(1627+a\) sweeps. Write A for ordinary
sweep and B for adding one at the head and then sweeping. Form

    Y = A^1626 B^a (0 || Z).

Append the first letter of Y to the tape and set the new register
to \(A(Y[1:])\). In particular zero appends zero and takes Z to
\(A^{1627}Z\). These identities are the positive passage and first
zero calculation of the scanner. Each scan starts on a head-one
section with code head at least two. The next 541 section visits
have code head one.

Use the following [finite certificate](local_history_seams.py).
Register states 0 and 1 are 2031101 and 112202, with trailing zeros
suppressed. Even indices in each tape word count zeros, and odd
indices are literal positive letters.

    M    = (0,4,808)
    E(b) = (849,1,3001,2,138,1+b,9108,2-b,225,2,338,1,1270,1,318)
    F    = (7271,1,784,2,604,2,34,2,3356,2,1802,1,1397)

For either initial register bit a, M and F output themselves and
restore a. E(b) emits E(a) and sets the register to b. The lengths
and masses of M, E, F are respectively (809,4), (15254,10),
(15254,10). Verify these eight cases by the scan formula, iterating
each positive letter on at most twelve sites. For a run of zeros
the padded register is Catalan on its mass at most nine. Its first
return within 500 sweeps allows reduction of the run exponent.

For \(1\le j\le r\), start scanner j with register one and tape

    M E(0)^j F^(r-j).

All scanners have \(L=809+15254r\), \(C=4+10r\) and common tape
turn time \(T=1627L+C\). Each turn rotates one bit around the
register and the j exchanges. Exactly once every j+1 turns the
register at M is one. The primitive physical period is \((j+1)T\).
Indeed a return requires a scan boundary, and the unique letter
four forces a whole tape turn. The code at that boundary identifies
the register and all j bits.

## 2. Timing the last occupied site

The following keeps track of order in the
[observable shortening](frontier-boxes.md#3-moving-the-terminal-observable-to-three-cells).
At a section with code w, code head h and time t, fix
\(2\le u\le i\). The physical suffix from site u, at times
\(t+u\) through \(t+u+h+1\) inclusive, is the following list
in order, with \(v=w[u:]\).

    B^s (0 || K v),  s=0,...,h,       A B^h (0 || K v).

For u=2, the first injection into the suffix one site earlier
produces \((w_1+1,0,Kv)\). The remaining injections act beyond
that positive head. The last two samples are the first two samples
of the next section, since its tail code R satisfies
\(KR=A B^h(0\Vert Kv)\). To advance from u to u+1, the leading
letter of v is positive. Drop the first sample, apply the same
injection identity to samples 1 through h, and use positive passage
in the last sample. The initial sample at the next section supplies
the new last one. This shifts the time by exactly one.

At u=i, start a scan at time t with letter a and register Z.
From site i+2 the physical sample at \(t+i+2\) is \((0,Z)\).
The samples starting at \(t+i+3\) are

    B^s (0 || Z), s=1,...,a,       A^s B^a (0 || Z), s=1,...,1626.

Indeed the first list above with \(h=2+a\) gives the injections
and the first A. Each following section with code head one
gives three successive A steps, and the next scan contributes
the final two. The next sample is again \((0,Z')\) for the new
register. This accounts for every physical time.

The same eight certificate calculations test the second list.
Every site beyond i+12 is always zero. Site i+12 is zero except
when the marker letter four starts with register zero. For that
letter the hits are exactly ones at times

\[
       t+i+13+111h+v,\quad 0\le h<15,\quad 0\le v<48.
\]

All eleven sites i+2 through i+12 occur positively during this
one scan. Sites i and i+1 occur positively in the second injection
of the first list. Each earlier site from 2 through i−1 is positive
at its own first injection since its code letter is positive.
Both head sites are positive at each marker start. Thus all sites
through i+12 are used within one scanner period. We can drop the
permanent zeros, keeping \(w_*=i+13\) sites. The outgoing gate
against the first dropped zero is always idle because the retained
last site is zero or one.

## 3. Active joins

For any tail V the following exact three-sweep identity holds.

\[
   A^3(1\Vert 2,2,0,V)=1\Vert A^3(2,2,0,V).
\]

Compare the first three sites under coupled and separate evolution.
The first outputs are 301 and 112, the second outputs 220 and 130.
In both cases the remaining suffix agrees, and on the third tick
the whole words agree. Each temporary change only raises prefix
masses.

Set successive marker start times \(t_{j+1}=t_j+i+2\), with \(t_1=0\),
repeating every T. For scanner j+1 the letter four takes eight
sweeps to reach its first inactive section. Whenever the code starts
with two ones the physical row two sweeps later starts with 220 by
direct decoding. Thus the receiving scanner has this header at

    t_(j+1) + 10 + 3u,       0 <= u < 540.

The first active gate at a join uses the right row one sweep
**before** the indicated left output one. This is precisely time
\(t_{j+1}+10+111h\). Each run of 48 ticks splits into sixteen
three-tick interactions, all at the prescribed header phases.

While the isolated left last site stays one, the gate immediately
before it must have left input zero. Either positive branch would
change its value. This permits exactly the three-tick computation
above even when the last site temporarily differs from one. The
perturbation never changes the right block after its first two
sites. Thus different joins may operate simultaneously. On ticks
without a prescribed interaction the gate sees left input zero.

Concatenate the r retained scanner words at these phases and
append \(r(N-w_*)\) zeros. At a time inside an interaction use
the indicated coupled triple. This specifies a full trajectory
at width \(n=rN=\Theta(r^2)\). Each trimmed scanner has mass N
and satisfies its own prefix bounds. The padding uses exactly the
combined surplus. The triple changes preserve mass and the prefix
bounds. Hence the trajectory is Catalan.

Its primitive period is

\[
     p=T\operatorname{lcm}(2,3,\ldots,r+1)\ge T\,2^r
\]

by the [elementary lcm estimate](period-spectrum.md#3-order-and-linear-representations).
The displayed common period works by the construction. Conversely,
clipping a modified last site to at most one recovers its isolated
value. Thus any period restores scanner 1. Inductively it preserves
the incoming interaction schedule at scanner j. At a time without
that interaction one recovers scanner j by the same clipping, so
its isolated period must divide the proposed period too.

## 4. Counting the two statistics

Each of the first \(rw_*\) sites is occupied somewhere in every
\(H=(r+1)T\) consecutive output rows. The incoming perturbation of
the first two sites leaves the marker start itself untouched, and
the modified last site stays positive at each isolated hit.
If a rank cut remained free throughout such an interval, the
particle just to its right would stay fixed by the rank rule.
The site immediately to that particle's left would stay empty,
a contradiction. Divide the lap into disjoint H-tick intervals.
Each gives a full-width endpoint at the first time all cuts
have seen contact. These endpoints are distinct by primitivity,
and normalization does nothing since the first particle is at
site zero. Hence \(J\ge\lfloor p/H\rfloor\).

For D, first consider any site of one isolated scanner j. Each tape
turn is a bounded number of runs of identical instructions with
identical entering register. There is only one distinguished bit,
and it changes the register during at most two exchanges per turn.
Each instruction has fixed bounded length, independently of r.
For sites at or after i+2 the second timing list therefore gives
only a bounded number of repetitions of fixed words per turn.
The same holds at i and i+1 by the first list, since the incoming
last tape letter is just the previous emitted letter.

For a site u strictly between 1 and i, the first timing list at
that site is

    0, then h copies of w_u+1, then w_u.

The current code letter \(w_u\) is the code head u section visits
later by positive passage. The stream of code heads is a bounded
number of periodic pieces per turn with bounded component periods.
Overlaying this stream with its shift splits at the boundaries
of either stream. On each resulting piece the pair has bounded
period, so replacing each pair by its displayed list preserves
this property, allowing two short end pieces. The first two sites
use only the code head and the next code letter by the section
formula. Altogether each isolated site has \(O(j+1)\) periodic
pieces per lap, with bounded periods. At any length k, factors
wholly within pieces have \(O(j+1)\) possibilities. Those crossing
a boundary have \(O(k(j+1))\).

The outgoing modification of the last site changes a bounded
number of translated marker offsets per turn and keeps this
bound. The first two
sites of scanner j for \(j>1\) also see a mask from scanner j−1
saying which turns have incoming pulses. This mask has period j
with one missing turn. A length-k interval sees at most
\(2+\lfloor k/T\rfloor\) turns. For \(k\ge T\), specify the
starting turn modulo j+1, the offset within T and the mask on
these turns. A length-l mask has at most l+1 possibilities.
This gives \(O(k(j+1))\) choices. For \(k<T\) count unmodified
factors as above. To encounter a modification the start must
be within k ticks of one of a bounded number of prescribed
offsets modulo T. There are \(O(k)\) such offsets, j+1 isolated
turn phases and at most four two-turn masks. Thus \(D=O(r)\).

Run the [checks](test_local_history_seams.py) with

    python3 -m unittest test_local_history_seams

They include literal coupled sweeps for the four combinations of
register states on two-letter test tapes. No complete large lap
is used in the proof or tests.
