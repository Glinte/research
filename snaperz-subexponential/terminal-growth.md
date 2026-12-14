# Midpoints at an arbitrary pair of ranks

The [two-endpoint test](carry-return-centers.md) can be used
even when the left part contains **more particles than sites**.
One can choose any rank cut in advance. Each search concerns
the first visit of a smaller system's last particle to a specified
tail of sites. There is no backward search. The other part
needs an ordinary power on a parked word.

At width 146 this reveals two overlapping intervals of independent
motion after the [394th terminal visit](rank-shadow-gap.md).
The right groups have periods 6 and 174. The second group rules
out a midpoint in its interval. The resulting lower bounds are
\(p_{146}\ge 7280178112\) and \(p_{152}\ge 7280178126\).
The exact terminal count at width 146 remains open.

## One gap between contacts

Use one-based ranks, zero-based sites, and the ordinary sweep A.
Fix \(1\le k<n\). At any row x where ranks \(k,k+1\)
occupy **adjacent** sites \(q-1,q\), take

* z equal to the first q sites padded to width k with zeros,
* v equal to the remaining sites, with site q now numbered zero.

Then \(q\le k\), z is Catalan, and v has positive head and
mass \(n-k\). Every suffix of v has mass at most its width.
Let L be the first positive time the last particle in the
isolated z reaches **at least** \(q-1\). This is a return to
one of the last \(k-q+1\) sites. It exists since z is a
permutation state currently in that set.

Until step L the two groups independently perform A. Indeed the
left output at the boundary stays zero and v keeps its positive
head. If \(L>1\), on step L the left last particle advances
from \(q-2\) to \(q-1\), leaving a singleton there in the
isolated output. Its boundary gate then pulls the right head
into that site. With \(Z=A_k^L z,\ V=A^{L-1}v\), the actual
row is
\[
                Z[:q-1]\ \Vert\ A(1\Vert V).
\]
At \(L=1\) simply sweep x directly. An immediate advance by
rank k into site q is possible in that case.

**Midpoint theorem.** Write D for particle reflection and
\(K_k=D_k A_k^{k-1}\) for contact reflection. For
\(0\le d\le 2L-2\),
\[
 D_n A_n^{k+d} x=x
 \quad\Longleftrightarrow\quad
 d=L-1,\qquad K_k Z=z,\qquad V=Dv.
\]

To prove the split at \(d=0\), use the [shared rank
identity](peak-gap-reflect.md#two-words-sharing-one-particle)
at rank \(k+1\). The right group becomes \(Dv\), in the
same coordinates from q. The first k ranks give \(D_k A_k^k z\).
Indeed they are sampled at forward times \(k+1-i\) for
\(1\le i\le k\). The first forward sweep agrees on all
k positions with the isolated left sweep because rank
\(k+1\) is strictly farther right than k. Each further step
can lose at most the last matched rank by the
[particle rule](rank-history.md). Compare positions by rank
even if the two parts of the reflected output touch at q.
This split works also when the first k positions are strictly
below \(q-1\), with rank \(k+1\) still at q.

Write \(d=2j+c\) with \(c=0,1\). The equation to test is
\[
                 D_n A_n^k(A_n^{j+c}x)=A_n^j x.
\]
Both arguments are in the independent interval. Applying the
split and reversing powers gives
\(K_k A_k^{d+1} z=z\) and \(D A^d v=v\).
The first condition reflects the last particle's threshold visits
at times t into visits at \(d+1-t\), since \(K_k\) preserves
its position. Time zero is a visit, so \(d+1\ge L\).
If strict, L reflects into \(1,\ldots,L-1\), a contradiction.
This proves the equivalence.

## A counter at fixed rank

Use all-one time zero, writing \(x=A_n^t O_n\). The first
positive h with \(D_n A_n^h O_n=O_n\) is \(p_n-n+1\).
At date t this tests \(D_n A_n^{h-2t}x=x\).
Initially \(h\ge n-1\ge k\), since the last particle must
travel from \(n-1\) back to zero. The initial ranks are adjacent.

1. For adjacent ranks, test the range from \(2t+k\) to
   \(2t+k+2L-2\) by the theorem. On failure advance by L
   using the endpoint formula.
2. At the new date t first test \(2t+k-1\) directly. If
   the ranks are tied, also test \(2t+k\) directly, advance
   one step, and repeat step 2. If adjacent, resume step 1.

These are consecutive ranges. On a threshold hit the ranks
are tied or adjacent, and the same holds after a step from
a tie. A tie lasts at most \(n-1\) steps. While tied, rank k
can only stay or fall to the left. On a fall every rank tied
to it follows, and ranks farther right cannot join. On a stay
the last rank of the pile advances, so the part of the pile
strictly after rank k loses at least one particle. There are
at most \(k-1\) falls and \(n-k\) such stays before separation.

On success put \(p=h+n-1\). For even p the midpoint lies at
offset \((h-2t-n+1)/2\) from x. A positive offset is within
the independent interval, so use the last site of the right
power. Otherwise rewind at most n steps from x. This gives
the [physical count](counting-results.md).

The [implementation](terminal-growth.py) uses a literal reference
for left queries and finds independent cycles within the right
power as described below. With N adjacent starts one bound on
the work outside left queries is
\[
          \operatorname{poly}(n)\,N\binom{2n-k-q_*}{n-k},
\]
where \(q_*\) is the smallest q used. This binomial upper bounds
the number of words with mass \(n-k\) on at most \(n-q_*\)
sites by stars and bars. It is subexponential for \(n-k=o(n)\).
The number N and the construction of the threshold answers
still need bounds. The [small checks](terminal-growth-check.py)
compare every adjacent split through width eight to direct
reflection at every candidate offset, and every fixed rank
through width 22 to the scalar packed count.

    python3 terminal-growth-check.py
    python3 -c "import runpy; print(runpy.run_path('terminal-growth.py')['CounterAtRank']().packed(21, 17))"

## Discovering independent cycles within a power

Take any nonnegative word v of positive width, including a
word with mass different from its width. Partition it into
consecutive nonempty blocks. Require that **every block
except the last** has a permanently empty last site on its
isolated cycle. Call \(P(v)\) the minimum possible largest
block period. One block is always allowed.

**Theorem.** One can compute \(A^T v\) in
\(\operatorname{poly}(n)(1+\min(T,P(v)))\) bit work for
mass and width at most n and \(\log(T+1)=O(n)\). If
\(T\ge P(v)\) the algorithm also returns an optimal partition
and its block periods. In particular the work on right
powers in the rank counter is at most
\[
        \operatorname{poly}(n)\sum_{\text{starts}}(1+\min(L,P(v))).
\]
There is no need for a proposed partition or a period bound.

Sweep v until the first time a nonempty prefix equals its
initial state and has had zero last site on **every output**
so far. For the entire word omit this last-site test.
Cut at the longest successful prefix, save its period and
start over on the initial suffix. At a search reaching T
without success, use the actual T-step result on that entire
remaining suffix. At each successful cut, reduce T modulo
the period for the power on the removed part.

For correctness, zero on a boundary site in the full output
implies zero just before the boundary gate, since that gate
preserves positivity of its left entry. Thus the successful
prefix has gone through its isolated cycle, with exactly
the detected period. The last site is zero forever at a
proper cut, so both new parts are independent. If the
period were smaller, the cut would already have succeeded.

For optimality let P be the optimum for the current word.
In an optimal partition the first block will trigger the
test within P steps. Any successful cut also leaves a suffix
of optimum at most P. Indeed keep the optimal block
boundaries beyond the new cut. When it cuts an optimal
block internally, that block's surviving part evolves
independently, being insulated on both sides or ending
the word. Its period divides the original block's period
and its last-site test is inherited. Induction therefore
gives a partition with maximum period at most P. There
are at most n searches and each needs at most one more
replay of the removed part. The [checks](terminal-growth-check.py)
compare with dynamic programming over all cuts on words
of length through six with entries 0, 1, 2.

### Excluding midpoints inside a quiet interval

The test can start **after** the last contact, without knowing
when it occurred. Suppose that at all-one date t the right
group starts at site q with word v and the first k particles
stay strictly below site \(q-1\) at dates t through \(B-1\).
In particular v evolves independently on this interval. At
each of the candidate values
\[
 h=2t+k+d,\qquad 0\le d\le 2(B-t)-2,
\]
the return equation requires \(A^d v=Dv\). Indeed in the
midpoint proof both dates \(t+\lfloor d/2\rfloor\) and
\(t+\lceil d/2\rceil\) lie inside the interval. The split
on the right uses just the gap between the groups. No initial
visit on the left is required for this implication.

The [implementation](terminal-growth.py) finds **all** d
passing this necessary test, as an arithmetic progression or
the empty set. Call `CounterAtRank().reflection_phase(v)`.
Discover the independent blocks as above and compute the one
target word \(Dv\). At each block compare the corresponding
target slice against one full local cycle. A miss excludes
every d. Otherwise combine the unique residues using the
[generalized Chinese remainder algorithm](reflection-products.md).
The bit work is \(\operatorname{poly}(n)(1+P(v))\), even
when the combined period greatly exceeds \(P(v)\). No mass
correction is needed when slicing the global target. The
[tests](terminal-growth-check.py) check these residues against
whole cycles and the exclusion on quiet intervals of Catalan
rows through width nine.

When there is no compatible phase and \(p_m-m+1\ge2t+k\),
the lower bound is
\[
                p_m\ge2(m-1+B)-(m-k).
\]
In particular one can establish B with a small left subsystem
and apply the test **farther right**, increasing k while
retaining the same horizon.

## Long independent intervals in the six-particle family

For these applications set \(m=n\) in the preceding rank test,
so that \(m+6\) is the larger width in the
[extension formula](rank-shadow-gap.md#the-six-particle-formula).
The following rows start at all-one date t. Write b for
the next threshold date \(t+L\), and a for the index of
\(Dv\) on the cycle starting at v. A dash means \(Dv\) never
occurs. All four right cycles avoid their last site.

| m | k | q | t | b | Cycle length | a |
|---:|---:|---:|---:|---:|---:|---:|
| 146 | 142 | 140 | 9120 | greater than 1141754911 | 6 | 1 |
| 146 | 130 | 127 | 1141754911 | 3640088919 | 174 | 41 |
| 178 | 136 | 132 | 299476 | greater than 3000300000 | 2100 | – |
| 210 | 168 | 168 | 8016 | greater than 3000009000 | 2100 | – |

The [replay](terminal-growth-verify.py) starts each width
at all-one date 3618. It verifies the absence of terminal
hits through the first t and checks each complete right cycle.
To reach the second width-146 start it combines the capped
left endpoint in the first row with a power on its six-step
cycle. All the long scans use the smaller left state in the
[event clock](event-clock.md), still paying for the elapsed
time. The short run omits the second width-146 row and the
long left queries.

    g++ -std=c++17 -O3 -march=native event_clock.cpp -o /tmp/events
    python3 terminal-growth-verify.py /tmp/events
    python3 terminal-growth-verify.py /tmp/events --long

Use the final tested interval for each width and let B denote
the certified lower bound on b, adding one to any strict bound.
The next terminal visit after date 3618 occurs no earlier
than B by independence. Pairing that visit range by terminal
reflection gives \(p_m\ge 2(m-1)+3618+B\), so in particular
\(p_m-m+1\ge 2t+k\) in each example.

At 146 the actual \(L-1\) is 73 modulo 174, missing phase
41. At the other two widths there is no suitable phase.
The midpoint theorem therefore gives
\[
 p_m\ge P=2(m-1+B)-(m-k).
\]
At width \(m+6\) a return centered in the terminal gap from
3618 would have \(p_{m+6}=p_m+6\) with \(p_m\equiv 2m\bmod14\).
Otherwise \(p_{m+6}\ge2(m-1+B)+6\) by the extension formula.
Rounding P up to the required residue in the first case
and taking the smaller bound gives

| m | \(p_m\) at least | \(p_{m+6}\) at least |
|---:|---:|---:|
| 146 | 7280178112 | 7280178126 |
| 178 | 6000600314 | 6000600324 |
| 210 | 6000018378 | 6000018394 |

These exclusions concern which gaps can contain a midpoint.
The terminal gap beginning at date 3618 could still extend
far beyond the rank gaps used here. The smaller left queries
[below](#using-two-cuts-on-the-same-interval) strengthen the
last two rows.

## Detecting 788 visits by counting completions

Write \(X_m(u)=A_m^u R_m\), now in **packed** time u, and let
\[
 f_m(u)=u+H(X_m(u)), \qquad h_m=f_m(0).
\]
Here H is the erasure time under G, which sweeps and deletes
a final singleton if present. The [completion map](erasure-completion-counter.md)
sends \(X_m(u)\) to \(X_m(f_m(u))\). Denote its cycle length
on the packed lap by \(q_m\). Write \(V_m\) for the number
of terminal visits per ordinary lap.

**Theorem, computer assisted.** For \(m=146,178\),
\[
 \begin{aligned}
 V_m=788
     &\iff q_m=2,\\
 V_m=788 \text{ and }p_m\equiv 2m\pmod{14}
     &\iff q_m=q_{m+6}=2.
 \end{aligned}
\]
In these tests one can equivalently count the positive
[erasure marginals](erasure-marginal-clock.md) at the indicated
widths. The proof also gives a shared weight at every
\(m=114+32j,\ j\ge0\). The two clocks can still be expensive
to evaluate.

### A common jump across six extra particles

The function f is nondecreasing. Its jumps
\(\omega_m(u)=f_m(u)-f_m(u-1)\) occur only at terminal visits.
Put
\[
 n=m+6,\quad S=m-1+3618,\quad U=n-1+3502.
\]
For the entire family,
\[
        \omega_n(U)=\omega_m(S), \qquad
        f_n(U)= f_m(S)+6.
\]
Indeed a marker starting at full width at a specified date
follows the length of the eroding prefix. Its first arrival
at zero occurs at f of that date. A marker of length a loses
one on a step exactly when the output at site \(a-1\) is
positive. The marker from the packed root has length one
less than full width at all-one date zero.

At m the marker from \(S-1\) coalesces with the root marker
by all-one date 3659, when both have length \(m-26\).
At n the marker from \(U-1\) coalesces by all-one date 3563,
also at length \(m-26\). There are no larger terminal visits
on dates 3503 through 3618. Check \(m=114,146\) directly.
For \(m\ge146\) the [eroder certificate](rank-shadow.md#why-the-finite-comparison-suffices)
at 128 and 160 transfers all checks upon increasing both
widths by 32. The later marker stays at least as large as
the root marker, which itself contains the retained eroder
from the initial 128 sites by prefix coupling. Thus any
marker beyond that retained prefix sees the same outputs
in the shifted suffix. One at the prefix boundary follows
the common erasure bits.

Consequently \(f_m(S-1)=h_m\) and \(f_n(U-1)=h_n\).
The [32-cell plateau](all-one-erasure-plateaus.md) and
\(h_m=m-1+H(O_{m-1})\) give \(h_n=h_m+6\).
At \(S+6\) the larger row is \(X_m(S)\Vert(5,1,0,0,0,0)\).
The right word erases in 13 sweeps while the left word is
terminal-free after the split for at least 1499 sweeps.
Thus erasing the concatenation takes exactly the same time
as erasing \(X_m(S)\). This proves both formulas.

At \(m=146,178,210\), the common all-one date of \(h_m,h_n\)
is 439773. At m no further terminal visit occurs after 3618
through date 439792. Every phase of the 14-step suffix cycle
erases within 19 sweeps. Hence
\[
       f_n(h_n)= f_n(U)=f_m(S)+6=f_m(h_m)+6.
\]
For each of these six widths j the root belongs to the
[completion cycle](clock-lift.md#5-two-larger-windows),
and \(p_j>h_j\). Therefore \(q_j=2\) exactly when
\(f_j(h_j)=p_j\). In that event the only positive jumps
are the indicated one at S or U and the distinguished jump
at \(p_j-j+1\). Indeed \(f_j(p_j-j)=p_j\) by minimum
erasure, and the next jump has weight \(h_j\). Conversely
two positive jumps imply two completions by the
[support bound](mass-kernel-groups.md).

### How the first additional visit loses the initial age

On the trajectory from \(O_m\), retain the earliest positive
balanced cut whose [reverse erasure age](prefix-ages.md)
equals the elapsed all-one time. This cut moves right when
its prefix sweeps to a terminal one, absorbing exactly the
first prime of the remaining suffix. When only the full
cut retains that age, the next terminal hit destroys it.

At 146 the earliest cut reaches full width at date 368556
before the next terminal visit. At 178 there is a reduction
to width **102**. At date 366846 the earliest cut is 102,
and the row is \(z\Vert w\Vert v\) with the following
properties. The second row gives a similar reduction at 210.

| m | Date | Width of z | Width and mass of w | Period of w | Width and mass of v | Period of v |
|---:|---:|---:|:---:|---:|:---:|---:|
| 178 | 366846 | 102 | 30, 34 | 10292 | 46, 42 | 2100 |
| 210 | 367172 | 116 | 52, 52 | 103152 | 42, 42 | 2100 |

Both w and v avoid their last site throughout their cycles.
Until the first positive terminal time L on z, the three
parts are independent. In particular a power on the entire
suffix needs only reductions modulo the two periods. At 178
the suffix period is 5403300 and at 210 it is 2578800.
The [checker](terminal-growth-ages.py) confirms both z waits
exceed three billion sweeps in its optional long run.

Applying the optimal partition to \(w\Vert v\) gives the
following smaller blocks. For each block u let \(M\) be
the mass of all earlier blocks. The last column gives
\(M+c\) modulo the indicated period, where \(Du=A^c u\).

| m | Width | Mass | Period | Shift |
|---:|---:|---:|---:|---:|
| 178 | 15 | 18 | 124 | 73 |
| 178 | 15 | 16 | 332 | 19 |
| 178 | 9 | 8 | 30 | 11 |
| 178 | 7 | 8 | 4 | 1 |
| 178 | 15 | 12 | 14 | 1 |
| 178 | 15 | 14 | 100 | 5 |
| 210 | 42 | 42 | 12894 | 4905 |
| 210 | 10 | 10 | 16 | 7 |
| 210 | 27 | 28 | 210 | 147 |
| 210 | 15 | 14 | 100 | 71 |

Thus at 178 the 5403300-step cycle uses only **604 discovery
sweeps** over successively shorter words. Although each
block has its reflected row on its own cycle, their shifts
are incompatible. At 178 the first two differ modulo four.
At 210 the last two differ modulo ten. By the
[reflection product formula](reflection-products.md), the
whole suffix cannot match its reflection at any phase.
The mass offset formula holds on these blocks of varying
surplus since their product is independent in both time
directions and D samples each rank at its prescribed inverse
time.

At 178 every odd phase of \(w\Vert v\) is prime, meaning
there is no nonempty proper balanced prefix. To check this
without their joint cycle, each odd phase of w has strictly
positive surplus on every nonempty prefix. Each odd phase
of v has strictly positive surplus on proper prefixes after
adding the four units from w. By even-sector parity L is
even, so at \(L-1\) the suffix is prime. The next step
advances the earliest cut directly from 102 to 178, with
terminal zero by prime absorption. This argument does not
give the same conclusion at 210. Already after one sweep
there the suffix has a first prime of length eight.

### Proof of the equivalences

For \(m=146,178\) let w here denote the reverse erasure age
of the full row. [Reverse erasure](reverse-erasure.md)
and packed reflection give
\[
        f_m(p_m-1-u)=p_m-1-u+m+w(X_m(u)).
\]
Indeed the erasure reflection \(D_m A_m^m\) sends packed
time u to \(-1-u\). At S the age is \(S-m+1\) by the
earliest cut calculation, so \(f_m(p_m-1-S)=p_m\).

Exactly 394 visits occur through S. Thus \(V_m=788\)
means there are no visits strictly between S and its
partner \(p_m-S\). In that case \(f_m(S)=p_m\), giving
two completions. Conversely suppose \(f_m(S)=p_m\)
and there is an intervening visit u. At the first such
visit the full cut has lost the initial age, as proved
above. This contradicts the displayed formula, since
monotonicity gives \(f_m(p_m-1-u)=p_m\) and hence
\(w(X_m(u))=u-m+1\).

Finally when \(q_m=2\), the common jump gives
\(f_n(h_n)=p_m+6\). Thus \(q_n=2\) exactly when
\(p_n=p_m+6\). With \(V_m=788\) this is precisely
the congruence in the [six-particle formula](rank-shadow-gap.md#the-six-particle-formula),
since the alternative bound is strictly larger.

    python3 terminal-growth-ages.py
    python3 terminal-growth-ages.py --long /tmp/events

### Using two cuts on the same interval

At 178 and 210 take the decomposition \(z\Vert w\Vert v\)
above. Let t be its start date and L the first positive
terminal hit in z. On that step the last particle of z
reaches its terminal site in the full row too. Any pull of
the w head on this step leaves that particle in place. Thus
\(t+L\) is even. Indeed the width of z is even, and on an
odd all-one date its prefix excluding the last site has
even mass by the [alternating sectors](native-arch.md).
A terminal visit by that rank would require odd mass there.

The long checks give \(L>3000000000\) in each case, so
\(B=t+3000000002\) is available. The final site of w stays
zero and v has no reflection phase, as checked directly by
the [replay](terminal-growth-ages.py). Consequently the
[quiet interval test](#excluding-midpoints-inside-a-quiet-interval)
applies to the cut **after w** through date \(B-1\), even
though only z needs the long search. The earlier period bounds
already put \(p_m-m+1\) above \(2t+k\). Apply the same
six-particle rounding as before, since the rightmost site of v
also stays empty.

| m | Width searched | k | B | \(p_m\) at least | \(p_{m+6}\) at least |
|---:|---:|---:|---:|---:|---:|
| 178 | 102 | 136 | 3000366848 | 6000734008 | 6000734024 |
| 210 | 116 | 168 | 3000367174 | 6000734724 | 6000734732 |
