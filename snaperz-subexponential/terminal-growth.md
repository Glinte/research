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
for left queries and stops a right power at its first cycle.
With N adjacent starts the work outside left queries is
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
far beyond the rank gaps used here.
